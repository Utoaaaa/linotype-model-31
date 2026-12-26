"""由成品檔量出拆解過程：每件的位移曲線、每一步動了誰，以及逐步的互穿掃描。供 bl_disassembly.py 與 teardown_worker.py 使用。

只讀 .blend 裡的 delta_location 驅動曲線，不讀 linotype/explode.json；曲線的形狀也自己驗證（和 Blender 求值比對）。
拆解中只有平移：同一段時間位移相同的零件彼此不會互穿，只需要檢查「有相對位移」的配對，
沿相對位移每 STEP mm 取一個位置，兩件各內縮後求交集（容許值與運轉時的檢查相同：未宣告 .02 mm，宣告過的接觸依宣告的深度）。
"""
import math

import numpy as np

from linotype import collide

from .registry import TOL

MM = 25.4
STEP = TOL["disassembly_step_mm"]
BASE = "FR_Base"


def ease(u):
    u = np.clip(u, 0.0, 1.0)
    return u * u * (3 - 2 * u)


class Teardown:
    def __init__(self, M):
        self.M = M
        self.zero = {"cam": 0.0, "kbd": 0.0, "dist": 0.0, "drive": 0.0, "disasm": 0.0}
        self.names = [n for n, it in M.items.items() if not it.empty and it.part and it.final is not None and not M.hidden(n, self.zero)]
        self.bad = []           # 曲線不是「一段一段平移」的物件
        # 示意的熔鉛（鑄字鉛材質、schematic＝1）不是可拆的零件：拆鍋前先舀乾，拆解全程必須隱藏，否則仍當零件檢查
        self.fluid = [n for n in self.names if M.items[n].props.get("schematic") and M.items[n].part.startswith("CA_Metal")
                      and all(M.hidden(n, {**self.zero, "disasm": s}) for s in (.001, .1, .5, .9, 1.0))]
        self.names = [n for n in self.names if n not in self.fluid]
        self.no = {n: i for i, n in enumerate(self.names)}
        self.pose = M.fk(self.zero)
        self.W = collide.World(M, set(self.names))
        self._curves()
        self._events()
        # 拆解中會變形的零件：{物件: [(形狀鍵, 驅動)]}——撐開的彈性夾（open）、沿中線抽出的軟管（pull001…）
        self.forms = {n: q for n in self.names if (q := sorted((k[4:], d) for k, d in M.items[n].drv.items() if k.startswith("key:") and d[0] == "disasm"))}
        lo, hi = [], []
        self._small, self._tr, self._form = {}, {}, {}
        for n in self.names:
            v = self.verts(n)
            lo.append(v.min(0))
            hi.append(v.max(0))
        self.lo, self.hi = np.array(lo), np.array(hi)
        # 連同全部變形後的形狀一起包住的盒子，篩選「誰可能碰到誰」用
        self.wlo, self.whi = self.lo.copy(), self.hi.copy()
        for n, q in self.forms.items():
            R, t = self.pose[n]
            for k, _ in q:
                v = M.items[n].keys[k] @ R.T + t
                i = self.no[n]
                self.wlo[i], self.whi[i] = np.minimum(self.wlo[i], v.min(0)), np.maximum(self.whi[i], v.max(0))

    # ── 位移曲線 ──────────────────────────────────────────
    def _own(self, it):
        """自己的驅動（父座標）：[(起, 訖, 位移向量)]，每段都驗證是同一條緩動曲線。"""
        cv = [(k, it.drv["d" + a]) for k, a in enumerate("xyz") if "d" + a in it.drv]
        if not cv:
            return []
        if any(d[0] != "disasm" for _, d in cv):
            self.bad.append(f"{it.name}：拆解位移不是由 disasm 驅動")
            return []
        xs = sorted({round(p.co.x / d[2], 7) for _, d in cv for p in d[1].keyframe_points})
        at = lambda s: [next((d[1].evaluate(s * d[2]) / MM for k, d in cv if k == j), 0.0) for j in range(3)]
        if max(map(abs, at(xs[0]))) > 1e-6:
            self.bad.append(f"{it.name}：disasm＝0 時就有位移")
        return [(a, b, np.array([at(a + (b - a) * u) for u in (0, 1 / 3, 2 / 3, 1)])) for a, b in zip(xs, xs[1:])]

    def _curves(self):
        """世界座標的分段位移：把父子鏈上每件自己的曲線在共同的節點上相加，再切成一段段直線緩動。

        父子的段落在時間上可以重疊（螺絲先退出、再跟著機件走），所以不能逐段相消，要先加總再切。
        相加之後切不出直線緩動的，記進 self.bad，D02 不會放行。
        """
        M, self.legs = self.M, {}
        own = {n: self._own(it) for n, it in M.items.items()}
        # 同一時刻在不同曲線裡有單精度捨入差：全機的節點先歸併
        snap, last = {}, None
        for x in sorted({x for L in own.values() for a, b, _ in L for x in (a, b)}):
            last = x if last is None or x - last > 3e-7 else last
            snap[x] = last
        basis = np.linalg.inv(np.vander([0, 1 / 3, 2 / 3, 1], 4, increasing=True))
        poly = {n: (np.array([snap[a] for a, *_ in L]), np.array([snap[b] for _, b, _ in L]), np.array([basis @ q for *_, q in L])) for n, L in own.items() if L}

        def moved(n, s):
            """n 自己的曲線在 s（陣列）的位移，父座標。"""
            a, b, c = poly[n]
            k = np.clip(np.searchsorted(a, s, "right") - 1, 0, len(a) - 1)
            u = np.clip((s - a[k]) / (b[k] - a[k]), 0, 1)
            return np.einsum("ik,ikj->ij", u[:, None] ** np.arange(4), c[k])
        for n in self.names:
            chain, m = [], n
            while m:
                if m in poly:
                    up = M.items[m].parent
                    chain.append((m, self.pose[up][0] if up else np.eye(3)))
                m = M.items[m].parent
            L = self.legs[n] = []
            if not chain:
                continue
            X = np.unique(np.concatenate([poly[m][i] for m, _ in chain for i in (0, 1)]))
            s = np.append((X[:-1, None] + np.diff(X)[:, None] * [0, .25, .5, .75]).ravel(), X[-1])
            W = sum(moved(m, s) @ R.T for m, R in chain)
            i, end = 0, len(X) - 1
            while i < end:
                p = W[4 * i]
                if np.abs(W[4 * i:4 * i + 5] - p).max() < 5e-5:         # 這一段沒有動
                    i += 1
                    continue
                for j in range(min(end, i + 24), i, -1):                # 父件的節點可能落在一段的中間：由長到短找
                    d = W[4 * j] - p
                    q = slice(4 * i, 4 * j + 1)
                    if np.abs(W[q] - p - d * ease((s[q] - X[i]) / (X[j] - X[i]))[:, None]).max() < 2e-4:
                        break
                else:
                    self.bad.append(f"{n}：disasm {X[i]:.5f}–{X[i + 1]:.5f} 的位移不是直線緩動")
                L.append((float(X[i]), float(X[j]), d))
                i = j
        I, A, B, D = [], [], [], []
        for n, L in self.legs.items():
            for a, b, d in L:
                I.append(self.no[n])
                A.append(a)
                B.append(b)
                D.append(d)
        self.I, self.A, self.B, self.D = np.array(I, int), np.array(A, float), np.array(B, float), np.array(D, float).reshape(-1, 3)

    def at(self, s):
        """全部物件在 disasm＝s 的世界位移（N×3）。"""
        P = np.zeros((len(self.names), 3))
        if len(self.I):
            np.add.at(P, self.I, self.D * ease((s - self.A) / (self.B - self.A))[:, None])
        return P

    def _events(self):
        """一步＝同一段時間、同一個位移的全部物件。"""
        ev = {}
        for i, a, b, d in zip(self.I.tolist(), self.A.tolist(), self.B.tolist(), self.D):
            ev.setdefault((round(a, 6), round(b, 6), *np.round(d, 3).tolist()), []).append(i)
        self.events = [(k[0], k[1], np.array(k[2:]), v) for k, v in sorted(ev.items())]

    # ── 形狀 ─────────────────────────────────────────────
    def verts(self, n, e=collide.EPS, form=()):
        """原位（拆解位移為 0）的世界座標頂點，內縮 e；會變形的零件用當下的形狀（form_at）。"""
        k = n, round(e, 9), form
        v = self._small.get(k)
        if v is None:
            R, t = self.pose[n]
            it = self.M.items[n]
            if form:
                q = it.final.v + sum(w * (it.keys[key] - it.final.v) for key, w in form)
                v = self.W.solid(n).shrink(q, e)
            else:
                v = self.W.small(n, self.zero, e)
            v = v @ R.T + t
            if e == collide.EPS:
                if len(self._small) > 9000:
                    self._small.clear()
                self._small[k] = v
        return v

    def form_at(self, n, s):
        """disasm＝s 時的形狀：((形狀鍵, 權重), …)，沒有變形就是空的。直接讀檔案裡的驅動曲線。"""
        q = self.forms.get(n)
        if not q:
            return ()
        k = n, round(s, 9)
        if k not in self._form:
            self._form[k] = tuple((key, w) for key, d in q if (w := round(float(d[1].evaluate(s * d[2])), 4)))
        return self._form[k]

    def tree(self, n, e=collide.EPS, form=(), off=None):
        k = n, round(e, 9), form, None if off is None else tuple(np.round(off, 7))
        if k not in self._tr:
            if len(self._tr) > 6000:
                self._tr.clear()
            v = self.verts(n, e, form)
            self._tr[k] = collide._tree(v if off is None else v + off, self.W.solid(n).f)
        return self._tr[k]

    def eps(self, a, b):
        """兩件各自的內縮量：宣告過的接觸依宣告的深度。"""
        q = self.W.decl.get(frozenset((a, b)))
        if q is None:
            pa, pb = self.M.items[a].part, self.M.items[b].part
            q = next((self.W.decl[k] for k in (frozenset((pa, pb)), frozenset((pa, b)), frozenset((a, pb))) if k in self.W.decl), None)
        return collide.EPS if q is None else max(collide.EPS, (q[1] / 2 + .005) / MM)

    def meet(self, a, b, da, db, s):
        """a、b 各自位移 da、db 時是否互穿。"""
        e = self.eps(a, b)
        oa, ob = self.form_at(a, s), self.form_at(b, s)
        rel = da - db
        va, vb = self.verts(a, e, oa) + rel, self.verts(b, e, ob)
        la, ha, lb, hb = va.min(0), va.max(0), vb.min(0), vb.max(0)
        if (la > hb).any() or (ha < lb).any():
            return False
        return self.W._hit(self.tree(a, e, oa, rel), self.tree(b, e, ob), va, vb, la, ha, lb, hb)

    # ── 逐步掃描 ──────────────────────────────────────────
    def scan(self, part=0, of=1):
        """第 part/of 份的步驟：回傳 ({(a, b): [disasm…]}, 取樣數)。"""
        out, count = {}, 0
        N = len(self.names)
        for k, (a, b, d, S) in enumerate(self.events):
            if k % of != part:
                continue
            P = self.at(a)
            S = np.array(S)
            inS = np.zeros(N, bool)
            inS[S] = True
            # 同一段時間也在動的其他件：和更前面的步驟配對過就不重複
            moving = np.zeros(N, bool)
            other = np.zeros(N, bool)
            for j, (c, e, _, T) in enumerate(self.events):
                if j != k and c < b - 1e-9 and e > a + 1e-9:
                    other[T] = True
                    if j < k:
                        moving[T] = True
            still = ~inS & ~other
            lo, hi = self.wlo + P, self.whi + P
            L = float(np.linalg.norm(d))
            n = max(1, math.ceil(L * MM / STEP))
            u = np.arange(1, n + 1) / n
            # 對靜止件：等距離取樣
            idx = np.flatnonzero(still & np.all(lo <= np.maximum(hi[S].max(0), hi[S].max(0) + d), axis=1) & np.all(hi >= np.minimum(lo[S].min(0), lo[S].min(0) + d), axis=1))
            for i in S.tolist() if len(idx) else ():
                q = idx[np.all(lo[idx] <= np.maximum(hi[i], hi[i] + d), axis=1) & np.all(hi[idx] >= np.minimum(lo[i], lo[i] + d), axis=1)]
                if not len(q):
                    continue
                O = u[:, None] * d
                near = np.all((lo[i] + O)[:, None] <= hi[q][None], axis=2) & np.all((hi[i] + O)[:, None] >= lo[q][None], axis=2)
                for t, j in zip(*np.nonzero(near)):
                    count += 1
                    m, w = self.names[i], self.names[q[j]]
                    if self.meet(m, w, P[i] + O[t], P[q[j]], b if t == n - 1 else a + (b - a) * _inv(u[t])):
                        out.setdefault(tuple(sorted((m, w))), []).append(round(a + (b - a) * _inv(u[t]), 6))
            # 對同時在動的件：依時間取樣，步距用兩者速度的上限（緩動曲線的最高速度是平均的 1.5 倍）
            both = np.flatnonzero(other & ~moving & ~inS)
            if len(both):
                far = max((float(np.linalg.norm(self.events[j][2])) * (b - a) / (self.events[j][1] - self.events[j][0]) for j in range(len(self.events))
                           if j != k and self.events[j][0] < b - 1e-9 and self.events[j][1] > a + 1e-9), default=0.0)
                n = max(1, math.ceil(1.5 * (L + far) * MM / STEP))
                for s in a + (b - a) * np.arange(1, n + 1) / n:
                    Q = self.at(s)
                    l, h = self.wlo + Q, self.whi + Q
                    q = both[np.all(l[both] <= h[S].max(0), axis=1) & np.all(h[both] >= l[S].min(0), axis=1)]
                    for j in q.tolist():
                        for i in S[np.all(l[S] <= h[j], axis=1) & np.all(h[S] >= l[j], axis=1)].tolist():
                            count += 1
                            if self.meet(self.names[i], self.names[j], Q[i], Q[j], s):
                                out.setdefault(tuple(sorted((self.names[i], self.names[j]))), []).append(round(float(s), 6))
        # 彈性夾撐開與彈回、軟管沿中線抽出時本身的變形也要掃過：表面任何一點每走 STEP mm 至少取一個位置（每段至少七個）
        todo = [(n, a, b) for n, q in sorted(self.forms.items()) for xs in [sorted({round(p.co.x / d[2], 9) for _, d in q for p in d[1].keyframe_points})] for a, b in zip(xs, xs[1:])]
        for k, (n, a, b) in enumerate(todo):
            if k % of != part:
                continue
            i = self.no[n]
            va, vm, vb = (self.verts(n, form=self.form_at(n, s)) for s in (a, (a + b) / 2, b))
            far = float(max(np.linalg.norm(vm - va, axis=1).max(), np.linalg.norm(vb - va, axis=1).max())) * MM
            if far < 1e-5:
                continue
            for s in np.linspace(a, b, max(7, math.ceil(1.5 * far / STEP) + 1)):
                Q = self.at(s)
                v = self.verts(n, form=self.form_at(n, s)) + Q[i]
                box = [(p.min(0), p.max(0)) for p in np.array_split(v, max(1, min(40, len(v) // 40)))]     # 長軟管切段比盒子，才不會把半台機器都算進來
                near = np.any([np.all(self.wlo + Q <= h, axis=1) & np.all(self.whi + Q >= l, axis=1) for l, h in box], axis=0)
                for j in np.flatnonzero(near).tolist():
                    if j != i:
                        count += 1
                        if self.meet(n, self.names[j], Q[i], Q[j], s):
                            out.setdefault(tuple(sorted((n, self.names[j]))), []).append(round(float(s), 6))
        return out, count


def _inv(y):
    """緩動曲線的反函數：走完比例 y 的時刻。"""
    return .5 - math.sin(math.asin(1 - 2 * min(1.0, max(0.0, y))) / 3)
