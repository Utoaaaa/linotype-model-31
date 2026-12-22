"""逐格干涉掃描：判定方法與 linotype.collide.World 相同，但只重算和前一個姿態不同的物件，適合掃完整支動畫。

- 每一格：全部可見物件兩兩檢查。
- 兩格之間：位移超過 STEP 的物件（落下的字模、按鍵、拉桿…）再細分取樣，避免在一格之內穿過薄件而沒被看到。
- 已宣告的接觸：重疊超過宣告深度才算違規；沒有宣告的：重疊超過 .02 mm 就算違規。
"""
import math

import numpy as np

from linotype import collide
from linotype.collide import EPS, MM, _tree

STEP = .20          # 吋：取樣之間任何動作件允許的最大位移
SUB = 32            # 一格最多細分幾次


class Scanner(collide.World):
    def __init__(self, M):
        super().__init__(M)
        self.M = M
        n = len(self.names)
        self.items = [M.items[q] for q in self.names]
        self.bod = [self.body[q] for q in self.names]
        self.key = [it for it in range(n) if self.items[it].keys]
        self.hide = [i for i in range(n) if "hide" in self.items[i].drv]
        self.vis = np.array([not it.ob.hide_render for it in self.items])
        self.rad = np.array([np.linalg.norm(it.final.v, axis=1).max() for it in self.items])
        self.R, self.t = np.full((n, 3, 3), np.nan), np.full((n, 3), np.nan)
        self.V, self.T, self.deep = [None] * n, [None] * n, {}
        self.lo, self.hi = np.full((n, 3), np.inf), np.full((n, 3), -np.inf)
        self.live, self.same = {}, {}
        # 只由連續運轉（drive）帶動的物件繞自己的軸轉，不需要細分
        tie = {}
        for q, it in M.items.items():
            own = {d[0] for c, d in it.drv.items() if c != "hide"}
            tie[q] = own | (tie[it.parent] if it.parent else set())
        self.fast = np.array([bool(tie[q] - {"drive", None}) for q in self.names])

    # ── 更新姿態 ─────────────────────────────────────────
    def _put(self, i, R, t, s):
        n = self.names[i]
        self.R[i], self.t[i] = R, t
        v = self.small(n, s) @ R.T + t
        self.V[i], self.T[i] = v, None
        self.lo[i], self.hi[i] = v.min(0), v.max(0)
        self.deep.pop(i, None)

    def _tree(self, i):
        if self.T[i] is None:
            self.T[i] = _tree(self.V[i], self.solid(self.names[i]).f)
        return self.T[i]

    def _limit(self, i, j):
        """宣告的 (理由, 深度)；沒有宣告回傳 None。"""
        return self.decl.get(frozenset((self.part(self.names[i]), self.part(self.names[j]))))

    def _over(self, i, j, dep, s):
        """往內縮到宣告深度後仍相交＝超過宣告深度。"""
        e = max(EPS, (dep / 2 + 5e-4) / MM)
        out = []
        for k in (i, j):
            q = self.deep.setdefault(k, {})
            if e not in q:
                v = self.small(self.names[k], s, e) @ self.R[k].T + self.t[k]
                q[e] = v, _tree(v, self.solid(self.names[k]).f)
            out.append(q[e])
        (va, ta), (vb, tb) = out
        return self._hit(ta, tb, va, vb, va.min(0), va.max(0), vb.min(0), vb.max(0))

    def _test(self, i, j, s):
        """None＝沒有重疊；0＝已宣告且在容許深度內；1＝沒有宣告；2＝超過宣告深度。"""
        same = self.bod[i] == self.bod[j]
        if same and (i, j) in self.same:
            return self.same[i, j]
        r = None
        if self._hit(self._tree(i), self._tree(j), self.V[i], self.V[j], self.lo[i], self.hi[i], self.lo[j], self.hi[j]):
            d = self._limit(i, j)
            r = 1 if d is None else 2 if self._over(i, j, d[1], s) else 0
        if same:
            self.same[i, j] = r
        return r

    def _near(self, i, pad=0.0):
        ok = np.all(self.lo <= self.hi[i] + pad, axis=1) & np.all(self.hi >= self.lo[i] - pad, axis=1) & self.vis
        ok[i] = False
        return np.nonzero(ok)[0]

    # ── 一個姿態 ─────────────────────────────────────────
    def step(self, s):
        """更新到狀態 s，檢查全部可見物件；回傳 {(i, j): 判定}。"""
        R, t = self.M.matrices(s, self.names)
        with np.errstate(invalid="ignore"):
            new = ~((np.abs(R - self.R).max((1, 2)) < 1e-7) & (np.abs(t - self.t).max(1) < 1e-6))
        new[self.key] = True
        for i in self.hide:
            v = not self.M.hidden(self.names[i], s)
            if v != self.vis[i]:
                self.vis[i], new[i] = v, True
        ch = np.nonzero(new)[0]
        for i in ch:
            self._put(i, R[i], t[i], s)
        for k in [k for k in self.live if new[k[0]] or new[k[1]]]:
            del self.live[k]
        for i in ch:
            if self.vis[i]:
                for j in self._near(i):
                    if new[j] and j < i:
                        continue
                    k = (i, int(j)) if i < j else (int(j), i)
                    r = self._test(*k, s)
                    if r is not None:
                        self.live[k] = r
        return self.live

    def between(self, s0, s1, at):
        """兩格之間的細分取樣：at(u) 給出 u（0–1）處的狀態。回傳 [(u, {(i, j): 判定})]。"""
        R0, t0 = self.M.matrices(s0, self.names)
        R1, t1 = self.M.matrices(s1, self.names)
        d = np.linalg.norm(t1 - t0, axis=1) + self.rad * np.abs(R1 - R0).max((1, 2))
        go = np.nonzero((d > STEP) & self.fast & self.vis)[0]
        n = min(SUB, math.ceil(float(d[go].max()) / STEP)) if len(go) else 1
        out, moved = [], set()
        for k in range(1, n):
            s = at(k / n)
            R, t = self.M.matrices(s, self.names)
            hit, fresh = {}, set()

            def put(i):
                if i not in fresh:
                    fresh.add(i)
                    if self.items[i].keys or np.abs(R[i] - self.R[i]).max() > 1e-7 or np.abs(t[i] - self.t[i]).max() > 1e-6:
                        moved.add(i)
                        self._put(i, R[i], t[i], s)
                        for q in [q for q in self.live if i in q]:
                            del self.live[q]
            for i in go:
                put(int(i))
            for i in go:
                i = int(i)
                for j in self._near(i, .5):
                    put(int(j))
                for j in self._near(i):
                    q = (i, int(j)) if i < j else (int(j), i)
                    if q not in hit:
                        r = self._test(*q, s)
                        if r is not None:
                            hit[q] = r
            out.append((k / n, hit))
        self.R[list(moved)] = np.nan        # 停在中途的物件，下一格一定重新計算
        return out


def sweep(M, frames, at, progress=None):
    """掃過連續的格。frames：[(格, 狀態)]；at(格)：帶小數的格的狀態。

    回傳 (取樣數, {(零件 a, 零件 b): {"bad": 0／1／2, "n": 重疊的格數, "deep": …, "ex": [(物件 a, 物件 b, 格)…]}})。
    """
    W = Scanner(M)
    rec, count = {}, 0

    def note(hits, f):
        for (i, j), r in hits.items():
            a, b = W.names[i], W.names[j]
            k = tuple(sorted((W.part(a), W.part(b))))
            q = rec.setdefault(k, {"bad": 0, "frames": set(), "ex": []})
            q["frames"].add(int(f))
            if r > q["bad"]:
                q["bad"], q["ex"] = r, []
            if r == q["bad"] and len(q["ex"]) < 400:
                q["ex"].append((a, b, round(float(f), 4)))
    last = None
    for f, s in frames:
        if last and f == last[0] + 1:
            for u, hits in W.between(last[1], s, lambda u: at(last[0] + u)):
                note(hits, last[0] + u)
                count += 1
        note(W.step(s), f)
        count += 1
        last = f, s
        if progress:
            progress(f)
    return count, rec, W
