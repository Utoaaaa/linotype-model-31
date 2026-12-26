"""拆解規劃：由零件的真實形狀推出「先拆誰、往哪裡抽、抽多遠」。

判斷「抽不抽得出來」只看幾何，不靠人指定：
- 一組零件沿方向 d 平移時會不會被擋，用射線判斷：從自己的表面往 d 射、也從別人的表面往 −d 射回來，
  任一條射線從正面碰到對方就是被擋。網格先內縮 .055 mm，貼合面沿著面滑動不算擋住。
- 反覆剝除：每一輪找出沒有被剩下的零件擋住的件，螺絲與銷優先，一起移走；直到只剩底座件。
- 剝不動時依序嘗試：兩段路徑（先讓開一小段、再抽出）→ 必須一起移動的最小子集合（組合件，移出後再拆）。
  都不行的列為「卡死」：代表這件在真機上也裝不進去，是設計錯誤。
- 停放距離由後往前推：後拆的先放好，先拆的停在它們的行程之外，所以每件移動時路上一定是空的。

規劃結果存成 linotype/explode.json，build.py 由 apply() 寫成 delta_location 驅動（主控 disasm）。
最後能不能真的不互穿，由 checks/bl_disassembly.py 對成品檔逐步掃描判定，不採信這裡的結果。
"""
import math
import re
from collections import OrderedDict

import numpy as np

MM = 25.4
SHR = .055 / MM         # 內縮量（吋）：兩件合計 .11 mm，大於剛性件宣告接觸的上限 .10 mm
SOFT = .33 / MM         # 皮帶、橡膠、皮革件的內縮量：彈性件宣告接觸的上限是 .60 mm
GAP = .45               # 停放時與鄰件的間距（吋）
CELL = .045             # 射線在側向平面上的格距（吋）
FAST = re.compile(r"Screw|Bolt|Nut|Pin(?!ion)|Dowel|Cotter|Washer|Stud|Key$|Woodruff|Clip|Rivet|Ring$")
AXES = [(0, -1, 0), (0, 0, 1), (1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, 0, -1)]


def unit(v):
    v = np.asarray(v, float)
    return v / np.linalg.norm(v)


def frame(d):
    """以 d 為第三軸的正交基底（欄向量 e1、e2、d）。只由 key(d) 決定：快取以 key 為索引，浮點雜訊不可以讓側向軸換一組。"""
    d = unit(key(d))
    a = np.eye(3)[int(np.argmin(np.abs(d)))]
    e1 = unit(np.cross(a, d))
    return np.stack([e1, np.cross(d, e1), d], 1)


def key(d):
    return tuple(int(round(float(c) * 1e6)) for c in d)


def topology(f):
    """網格的邊（不重複，由小到大）與扇形切開的三角形：(邊 N×2, 三角形 M×3) 的頂點編號。"""
    ln = np.fromiter(map(len, f), np.int64, len(f))
    idx = np.fromiter((i for p in f for i in p), np.int64, int(ln.sum()))
    st = np.cumsum(ln) - ln
    nxt = np.roll(idx, -1)
    nxt[st + ln - 1] = idx[st]
    m = int(idx.max()) + 1
    u = np.unique(np.minimum(idx, nxt) * m + np.maximum(idx, nxt))
    n = ln - 2
    k = np.repeat(np.arange(len(f)), n)
    i = np.arange(int(n.sum())) - (np.cumsum(n) - n)[k] + 1
    return np.stack([u // m, u % m], 1), np.stack([idx[st[k]], idx[st[k] + i], idx[st[k] + i + 1]], 1)


def cloud(v, f, step=.45, topo=None):
    """表面取樣點：頂點、長邊的分點、大面的內點。topo：同一個網格算過的 topology(f)。"""
    out = [v]
    e, t = topo or topology(f)
    a, b = v[e[:, 0]], v[e[:, 1]]
    n = np.ceil(np.linalg.norm(b - a, axis=1) / step).astype(int)
    for k in np.unique(n[n > 1]).tolist():
        q = n == k
        i = np.arange(1, k)[:, None, None]
        out.append((a[q] + (b[q] - a[q]) * i / k).reshape(-1, 3))
    a, b, c = v[t[:, 0]], v[t[:, 1]], v[t[:, 2]]
    big = np.max([np.linalg.norm(b - a, axis=1), np.linalg.norm(c - b, axis=1), np.linalg.norm(a - c, axis=1)], axis=0)
    area = np.linalg.norm(np.cross(b - a, c - a), axis=1) / 2
    n = np.minimum(np.ceil(big / step).astype(int), 60)
    n[area < step * step * .3] = 1
    for k in np.unique(n[n > 2]).tolist():
        q = n == k
        i, j = (np.array(s)[:, None, None] for s in zip(*[(i, j) for i in range(1, k) for j in range(1, k - i)]))
        out.append((a[q] + (b[q] - a[q]) * i / k + (c[q] - a[q]) * j / k).reshape(-1, 3))
    return np.concatenate(out)


def normals(v, f):
    """主要的面法向（依面積分群），給傾斜的零件找抽出方向。"""
    n, w = [], []
    for p in f:
        a = v[p[0]]
        c = sum((np.cross(v[p[i]] - a, v[p[i + 1]] - a) for i in range(1, len(p) - 1)), np.zeros(3))
        s = float(np.linalg.norm(c))
        if s > 1e-9:
            n.append(c / s)
            w.append(s)
    n, w = np.array(n), np.array(w)
    out, tot = [], w.sum()
    left = np.ones(len(n), bool)
    while left.any() and len(out) < 4:
        i = int(np.argmax(np.where(left, w, 0)))
        q = np.abs(n @ n[i]) > .9995
        s = w[q & left].sum()
        left &= ~q
        if s > .12 * tot:
            out.append(n[i])
        elif s < .02 * tot:
            break
    return out


class Geo:
    """全部物件在正常位置的世界座標（吋），內縮後的網格、取樣點與射線樹。

    strict：和驗收（checks/teardown.py）同一套規則——只有宣告過接觸的一對才用 SHR／SOFT 內縮，
    沒有宣告的一對只內縮 collide.EPS。closed：彈性夾用彈回的形狀（用來判斷要不要先撐開）。

    彈性夾（asm.snap）只有從夾住的零件上脫開的那一步才撐開（whole.snaps 也是這樣記）：對宣告接觸或夾著的零件一律用撐開的形狀，
    對其他零件則是留在原位、或和夾住的零件一起移動時用原形，自己脫開時才用撐開的形狀。"""

    HUG = .03                   # 彈性夾的原形離對方這麼近（吋）就算夾著它。全機 17 件量過：掛著、套著的都在 .0264 以內，不相干的都在 .048 以上（只有撥帶叉 .0288）

    def __init__(self, M, names, home=None, strict=False, closed=False):
        from . import collide
        self.M, self.names, self.strict = M, list(names), strict
        W = collide.World(M, set(names))
        self.decl = W.decl
        st = home or {}
        pose = M.fk(st)
        self.v, self.w, self.f, self._t, self.R, self._cloud, self._topo = {}, {}, {}, {}, {}, {}, {}
        self.no = {n: i for i, n in enumerate(self.names)}
        self.c, self._hug = {}, {}                      # 彈性夾的原形；它夾著的零件
        self.like = {}                                  # 另外加進來的形狀（whole.Hose）是哪一件的
        for n in self.names:
            R, t = pose[n]
            it = M.items[n]
            soft = any(w in " ".join(it.mats) for w in ("Rubber", "Leather", "Belt", "Felt"))
            co = None if closed else it.keys.get("open")
            small = lambda e: (W.small(n, st, e) if co is None else W.solid(n).shrink(np.asarray(co, float), e)) @ R.T + t
            self.v[n] = small(SOFT if soft else SHR)
            self.w[n] = small(collide.EPS) if strict else self.v[n]
            if strict and co is not None:
                self.c[n] = W.small(n, st, collide.EPS) @ R.T + t
            self.f[n] = W.solid(n).f
            self.R[n] = R
        both = lambda n: np.concatenate([self.w[n], self.c[n]]) if n in self.c else self.w[n]
        self.lo = np.array([both(n).min(0) for n in self.names])
        self.hi = np.array([both(n).max(0) for n in self.names])
        self._box, self._loose, self._front, self._dir, self._sort = {}, {}, {}, {}, {}

    def within(self, n, fine, a, b):
        """n 的取樣點中落在世界座標範圍 (a, b) 內的。先沿最長的一軸排序，大鑄件不必每次掃過全部的點。"""
        r = self._sort.get((n, fine))
        if r is None:
            p = self.cloud(n, fine)
            k = int(np.argmax(np.ptp(p, axis=0)))
            p = p[np.argsort(p[:, k], kind="stable")]
            r = self._sort[n, fine] = k, p, p[:, k].copy()
        k, p, x = r
        p = p[np.searchsorted(x, a[k], "right"):np.searchsorted(x, b[k], "left")]
        return p[np.all((p > a) & (p < b), axis=1)]

    def fine(self, a, b):
        """這一對要不要用細的內縮（沒有宣告過接觸）。"""
        if not self.strict:
            return False
        a, b = self.like.get(a, a), self.like.get(b, b)
        p, q = self.M.items[a].part, self.M.items[b].part
        return not any(frozenset(k) in self.decl for k in ((a, b), (p, q), (p, b), (a, q)))

    def hug(self, n):
        """彈性夾 n 夾著的零件：原形離它不到 HUG（掛在柱上的彈簧鉤有間隙，沒有宣告接觸也算）。兩邊的取樣點都量，粗的一邊才不會漏。"""
        if n not in self._hug:
            i, near = self.no[n], set()
            a, b = self.lo[i] - self.HUG, self.hi[i] + self.HUG
            hit = lambda t, p: any(t.find_nearest(q, self.HUG)[0] is not None for q in map(tuple, p.tolist()))
            for j in np.flatnonzero(np.all((self.lo < b) & (self.hi > a), axis=1)).tolist():
                q = self.names[j]
                if q != n and (hit(self.tree(q, True), self.cloud(n, "原形")) or hit(self.tree(n, "原形"), self.within(q, True, a, b))):
                    near.add(q)
            self._hug[n] = near
        return self._hug[n]

    def mesh(self, n, fine):
        """fine：False 宣告接觸的內縮；True 只內縮 EPS；「原形」同 True，但彈性夾用彈回的形狀。"""
        return (self.c if fine == "原形" and n in self.c else self.w if fine else self.v)[n]

    def cloud(self, n, fine=False):
        """取樣點，用到才算；同一個網格的多個零件共用邊與三角形的編號。"""
        r = self._cloud.get((n, fine))
        if r is None:
            f = self.f[n]
            if id(f) not in self._topo:
                self._topo[id(f)] = topology(f)
            r = self._cloud[n, fine] = cloud(self.mesh(n, fine), f, topo=self._topo[id(f)])
        return r

    def tree(self, n, fine=False):
        if (n, fine) not in self._t:
            from .collide import _tree
            self._t[n, fine] = _tree(self.mesh(n, fine), self.f[n])
        return self._t[n, fine]

    def size(self, n):
        i = self.no[n]
        return float(np.prod(np.maximum(self.hi[i] - self.lo[i], .05)))

    def box(self, d, need=None):
        """物件在 (e1, e2, d) 座標的包圍盒：(低 N×3, 高 N×3)。need：只保證這些列（編號）算過，其餘可能是 nan。"""
        k = key(d)
        if k not in self._box:
            self._box[k] = np.full((len(self.names), 3), np.nan), np.full((len(self.names), 3), np.nan)
        lo, hi = self._box[k]
        need = np.arange(len(lo)) if need is None else np.asarray(need, int)
        todo = need[np.isnan(lo[need, 0])]
        if len(todo):
            B = frame(d)
            for i in todo.tolist():
                n = self.names[i]
                q = (np.concatenate([self.w[n], self.c[n]]) if n in self.c else self.w[n]) @ B
                lo[i], hi[i] = q.min(0), q.max(0)
        return lo, hi

    def loose(self, d):
        """由世界座標包圍盒換算的寬鬆包圍盒，用來先篩掉遠的物件，不必逐件投影。"""
        k = key(d)
        if k not in self._loose:
            B = frame(d)
            c, h = (self.lo + self.hi) / 2 @ B, (self.hi - self.lo) / 2 @ np.abs(B)
            self._loose[k] = c - h, c + h
        return self._loose[k]

    def front(self, n, d, fine=False):
        """沿 d 移動時發出射線的點：側向每格只留最後面的一點（射線會穿過自己，前面的點不必重複）。"""
        k = n, key(d), fine
        r = self._front.get(k)
        if r is None:
            B = frame(d)
            p = self.cloud(n, fine)
            q = p @ B
            c = CELL
            while True:
                g = np.floor(q[:, :2] / c).astype(np.int64)
                g -= g.min(0)
                s = g[:, 0] * (int(g[:, 1].max()) + 1) + g[:, 1]
                o = np.argsort(s, kind="stable")
                s = s[o]
                st = np.flatnonzero(np.concatenate([[True], s[1:] != s[:-1]]))
                if len(st) <= 2500:
                    break
                c *= max(1.3, 1.05 * math.sqrt(len(st) / 2500))
            z = q[o, 2]
            low = np.repeat(np.minimum.reduceat(z, st), np.diff(np.append(st, len(z))))
            i = np.flatnonzero(z == low)
            i = o[i[np.concatenate([[True], s[i[1:]] != s[i[:-1]]])]]
            r = self._front[k] = p[i], q[i]
        return r

    # ── 會不會被擋 ─────────────────────────────────────────
    def blockers(self, S, d, rest, off=None, limit=math.inf, first=True):
        """S（物件集合）由位移 off 出發沿 d 平移 limit，被 rest 裡的誰擋住。first：找到一個就回傳。"""
        from mathutils import Vector
        d = unit(d)
        far = self.loose(d)
        B = frame(d)
        off = np.zeros(3) if off is None else np.asarray(off, float)
        o = off @ B
        out = set()
        dv, back = Vector(d), Vector(-d)
        R = np.array([self.no[n] for n in rest if n not in S], int)
        if not len(R):
            return out

        def close(L, H, Q, a, b):
            return Q[(L[Q, 0] < b[0]) & (H[Q, 0] > a[0]) & (L[Q, 1] < b[1]) & (H[Q, 1] > a[1]) & (H[Q, 2] > a[2]) & (L[Q, 2] < b[2] + limit)]
        for m in S:
            i = self.no[m]
            lo, hi = self.box(d, [i])
            a, b = lo[i] + o, hi[i] + o
            near = close(*far, R, a, b)
            if len(near):
                lo, hi = self.box(d, near)
                near = close(lo, hi, near, a, b)
            if not len(near):
                continue
            short = limit < math.inf            # 只走一小段時，每格最後面的點射不到前面的面：改用全部的點
            pq = {}
            free = m in self.c and not any(q in rest and q not in S for q in self.hug(m))       # 彈性夾沒有要從誰身上脫開：維持原形
            for j in near:
                n = self.names[j]
                if n in out:
                    continue
                fine = self.fine(m, n)
                mine = "原形" if fine and free else fine
                if fine and n in self.c and m not in self.hug(n):        # 還在原位的彈性夾只為夾著的零件撐開
                    fine = "原形"
                if mine not in pq:
                    P = self.cloud(m, mine)
                    P, Q = (P, P @ B) if short else self.front(m, d, mine)
                    pq[mine] = P, Q + o
                P, Q = pq[mine]
                # 自己的表面往前射，碰到對方的正面
                q = (Q[:, 0] > lo[j, 0]) & (Q[:, 0] < hi[j, 0]) & (Q[:, 1] > lo[j, 1]) & (Q[:, 1] < hi[j, 1]) & (Q[:, 2] < hi[j, 2]) & (Q[:, 2] > lo[j, 2] - limit)
                if q.any() and self._shoot(self.tree(n, fine), P[q] + off, dv, limit):
                    out.add(n)
                    if first:
                        return out
                    continue
                # 對方的表面往回射，碰到自己的正面
                if short:
                    s = np.sort(np.stack([np.zeros(3), d * limit]), axis=0)
                    p = self.within(n, fine, self.lo[i] + off + s[0], self.hi[i] + off + s[1])
                else:
                    p = self.front(n, -d, fine)[0]
                rb = p @ B
                q = (rb[:, 0] > a[0]) & (rb[:, 0] < b[0]) & (rb[:, 1] > a[1]) & (rb[:, 1] < b[1]) & (rb[:, 2] > a[2])
                if q.any() and self._shoot(self.tree(m, mine), p[q] - off, back, limit):
                    out.add(n)
                    if first:
                        return out
        return out

    @staticmethod
    def _shoot(tree, pts, dv, limit, every=False):
        """任一條射線在 limit 之內從正面（法向與射線相反）碰到網格。從裡面往外穿出的背面不算。every：回傳全部（距離, 位置）。"""
        from mathutils import Vector
        far, hit = 1e6 if limit == math.inf else limit, []
        for p in pts.tolist():
            o, left = Vector(p), far
            for _ in range(40):
                loc, nor, _, dist = tree.ray_cast(o, dv, left)
                if loc is None:
                    break
                if nor.dot(dv) < -1e-4:
                    if not every:
                        return True
                    hit.append((far - left + dist, tuple(loc)))
                    break
                left -= dist + 1e-4
                if left <= 0:
                    break
                o = loc + dv * 1e-4
        return hit if every else False

    def where(self, a, b, d):
        """診斷：a 沿 d 移動時最先碰到 b 的地方：(可走距離, 世界座標)；碰不到回傳 None。"""
        from mathutils import Vector
        d, fine = unit(d), self.fine(a, b)
        stay = "原形" if fine and b in self.c and a not in self.hug(b) else fine
        out = self._shoot(self.tree(b, stay), self.front(a, d, fine)[0], Vector(d), math.inf, True)
        back = self._shoot(self.tree(a, fine), self.front(b, -d, stay)[0], Vector(-d), math.inf, True)
        out += [(s, tuple(np.array(p) + d * s)) for s, p in back]
        return min(out) if out else None


class Op:
    """一次移動：names 一起沿 path（[(方向, 距離)…]，最後一段的距離由停放決定）移開。sub：移開之後再拆的子組。"""
    __slots__ = ("names", "path", "wave", "sub", "L", "why")

    def __init__(self, names, path, wave, why=""):
        self.names, self.path, self.wave, self.why = list(names), path, wave, why
        self.sub, self.L = [], None

    def offset(self):
        return sum((unit(d) * (self.L if L is None else L) for d, L in self.path), np.zeros(3))


def ends(dep):
    """有向圖 i → dep[i] 裡沒有往外連的強連通分量（Tarjan）；dep[i] 是 None 表示連到動不了的東西。"""
    at, low, on, stack, out, k = {}, {}, set(), [], [], 0
    for r in range(len(dep)):
        if r in at:
            continue
        work = [(r, iter(dep[r] or ()))]
        at[r] = low[r] = k
        k += 1
        stack.append(r)
        on.add(r)
        while work:
            i, it = work[-1]
            for j in it:
                if j not in at:
                    at[j] = low[j] = k
                    k += 1
                    stack.append(j)
                    on.add(j)
                    work.append((j, iter(dep[j] or ())))
                    break
                if j in on:
                    low[i] = min(low[i], at[j])
            else:
                work.pop()
                if work:
                    low[work[-1][0]] = min(low[work[-1][0]], low[i])
                if low[i] == at[i]:
                    C = set()
                    while True:
                        j = stack.pop()
                        on.discard(j)
                        C.add(j)
                        if j == i:
                            break
                    if all(dep[j] is not None and dep[j] <= C for j in C):
                        out.append(C)
    return out


class Planner:
    """把一個單元（物件集合）拆到每件分開。base 留在原地。"""

    def __init__(self, geo, log=print):
        self.g, self.log = geo, log
        self.axis = {}
        for t in geo.M.turns:
            self.axis.setdefault(t["item"], unit(t["axis"]))
        self.stuck, self.hold = [], {}
        kids = {}
        for n in geo.names:
            it = geo.M.items[n]
            up = it.parent
            while up and geo.M.items[up].empty:         # 會動的零件與母件之間隔著動畫用的空物件（TRK_…），要跳過去找真正的母件
                up = geo.M.items[up].parent
            kids.setdefault(up, []).append(n)
            kids.setdefault(("part", it.part), []).append(n)
        self.units = []         # [(名稱, 成員集合, 各段位移)]：asm.unit 宣告的組合件，成員含所有子零件
        for u in getattr(geo.M, "units", ()):
            stay, todo = (set(n for r in u.get(k, ()) for n in ([r] if r in geo.no else kids.get(("part", r), ()))) for k in ("keep", "roots"))
            S, todo = set(), sorted(todo)
            while todo:
                n = todo.pop()
                if n not in S and n not in stay:
                    S.add(n)
                    todo += kids.get(n, ())
            if S:
                self.units.append((u["name"], S, [np.array(q, float) for q in u["legs"]]))

    # ── 分組與候選方向 ─────────────────────────────────────
    def families(self, names):
        """同一種零件一起動；螺絲與銷依所在的零件與方向分開，宣告了不同拆解路徑或順序的也分開。"""
        M, out = self.g.M, OrderedDict()
        for n in names:
            it = M.items[n]
            if FAST.search(it.part):
                ax = it.props.get("axis")
                k = (it.part, it.parent, key(self.g.R[n] @ it.R.T @ list(ax)) if ax is not None else 0)
            else:
                k = (it.part,)
            k += tuple(str(np.round(list(q), 3).tolist() if q is not None and not isinstance(q, str) else q) for q in (it.props.get(p) for p in ("route", "out", "after")))
            out.setdefault(k, []).append(n)
        return list(out.values())

    def dirs(self, F):
        """候選抽出方向，依偏好排列。"""
        n = F[0]
        if n in self.g._dir:
            return self.g._dir[n]
        it = self.g.M.items[n]
        out, seen = [], set()

        def put(d):
            if key(unit(d)) not in seen:
                seen.add(key(unit(d)))
                out.append(unit(d))
        turn = self.g.R[n] @ it.R.T             # 宣告的方向是「正常位置」的，換到主控全為 0 的姿態
        o, ax, kind = it.props.get("out"), it.props.get("axis"), it.props.get("kind")
        if o is not None:
            put(turn @ list(o))
        if ax is not None:                      # 螺絲的 axis 朝頭部；銷兩端都試
            put(turn @ list(ax))
            if kind != "screw":
                put(-(turn @ list(ax)))
        if n in self.axis:
            put(turn @ self.axis[n])
            put(-(turn @ self.axis[n]))
        if kind != "screw" or ax is None:
            for a in normals(self.g.v[n], self.g.f[n]):
                put(a)
                put(-a)
            for a in AXES:
                put(a)
        self.g._dir[n] = out
        return out

    # ── 剝除 ─────────────────────────────────────────────
    def reach(self, F, d, rest):
        """移到完全離開側向相鄰零件所需的大略距離，用來在幾個可行方向中挑最短的。"""
        lo, hi = self.g.box(d)
        R = np.array([self.g.no[n] for n in rest if n not in F], int)
        far = 0.0
        for n in F:
            i = self.g.no[n]
            q = R[(lo[R, 0] < hi[i, 0]) & (hi[R, 0] > lo[i, 0]) & (lo[R, 1] < hi[i, 1]) & (hi[R, 1] > lo[i, 1])]
            if len(q):
                far = max(far, float((hi[q, 2] - lo[i, 2]).max()))
        return far

    def free(self, F, rest):
        """F 目前能走的最好方向；被擋住回傳 None。"""
        S, best, seen = set(F), None, set()
        if self.held("free", F, rest):
            return None
        for i, d in enumerate(self.dirs(F)):
            q = self.g.blockers(S, d, rest)
            seen |= q
            if not q:
                if i == 0 and (FAST.search(self.g.M.items[F[0]].part) or "out" in self.g.M.items[F[0]].props):
                    return d
                r = self.reach(S, d, rest)
                if best is None or r < best[0] * .8:
                    best = r, d
        if best is None:
            self.hold["free", tuple(F)] = seen
        return None if best is None else best[1]

    def held(self, what, F, rest):
        """上次試過、每個方向都被擋，而且當時擋路的零件現在都還在：不必重算。"""
        q = self.hold.get((what, tuple(F)))
        return bool(q) and q <= rest

    def wait(self, F, rest):
        """F 是否還要等別的零件先拆走（asm.after）。"""
        for n in F:
            for q in filter(None, str(self.g.M.items[n].props.get("after", "")).split(",")):
                if q in rest or any(self.g.M.items[m].part == q for m in rest):
                    return True
        return False

    def unit(self, rest, base, skip):
        """已經可以整組拿下來的組合件：(名稱, 還在原位的成員, 路徑)；沒有就回傳 None。"""
        for name, S, legs in self.units:
            S = S & rest
            if name in skip or len(S) < 2 or S & base or S == rest:
                continue
            path = self.legs(S, legs, rest)
            if path:
                return name, [n for n in self.g.names if n in S], path
        return None

    def peel(self, names, base=None, depth=0, skip=frozenset()):
        """回傳 [Op…]（依拆解先後）與留在原地的物件。skip：已經在拆的組合件名稱。

        沒有指定底座就用最大件；小組合件（40 件以內）拆不開時依大小換一件當底座再試：
        兩件分開只看相對移動，但候選方向是由「要走的那件」的形狀與宣告決定的，換邊就會不同。"""
        names = list(names)
        if base is not None:
            return self._peel(names, base, depth, skip)
        n0, best = len(self.stuck), None
        for b in sorted(names, key=self.g.size, reverse=True)[:4 if len(names) <= 40 else 1]:
            ops, got = self._peel(names, {b}, depth, skip)
            bad, self.stuck = self.stuck[n0:], self.stuck[:n0]
            left = sum(len(S) for S, _, _ in bad)
            if best is None or left < best[0]:
                best = left, ops, got, bad
            if not left:
                break
        self.stuck += best[3]
        return best[1], best[2]

    def _peel(self, names, base, depth, skip):
        base = set(base)
        every = [F for F in self.families([n for n in names if n not in base])]
        rest, ops, wave = set(names), [], 0
        while every:
            fam = [F for F in every if not self.wait(F, rest)]
            hold = [F for F in every if self.wait(F, rest)]
            if not fam:
                self.log(f"{'  ' * depth}拆解順序互相等待：{'、'.join(n for F in hold for n in F)}")
                fam, hold = hold, []
            ok = []
            for F in fam:
                d = self.free(F, rest)
                if d is not None:
                    ok.append((F, [(d, None)]))
            fast = [q for q in ok if FAST.search(self.g.M.items[q[0][0]].part)]
            got = None if fast else self.unit(rest, base, skip)
            if got:
                op = Op(got[1], got[2], wave, f"組合件 {got[0]}：")
                op.sub, _ = self.peel(got[1], None, depth + 1, skip | {got[0]})
                ops.append(op)
                rest -= set(got[1])
                every = [G for F in every if (G := [n for n in F if n in rest])]
                wave += 1
                continue
            pick = fast or ok
            if not pick:
                big = [F for F in fam if len(F) > 1]
                if big:                                     # 整組動不了，拆成單件再試
                    every = [F for F in fam if len(F) == 1] + [[n] for F in big for n in F] + hold
                    continue
                pick = self.two(fam, rest)
                if not pick:
                    g = self.group(fam, rest, base)
                    if g is None:
                        S = [n for F in every for n in F]
                        self.stuck.append((S, set(rest), base))
                        self.log(f"{'  ' * depth}卡死 {len(S)} 件（底座 {'、'.join(sorted(base))}）：{'、'.join(S[:12])}")
                        break
                    S, d = g
                    op = Op(S, [(d, None)], wave, "組合件")
                    op.sub, _ = self.peel(S, None, depth + 1, skip)
                    ops.append(op)
                    rest -= set(S)
                    every = [F for F in every if F[0] in rest]
                    wave += 1
                    continue
            for F, path in pick:
                ops.append(Op(F, path, wave))
                rest -= set(F)
            every = [F for F in every if F[0] in rest]
            wave += 1
        return ops, base

    def two(self, fam, rest, one=False):
        """兩段路徑：先沿 d1 讓開一小段（或退出自己的全長，像淨空不夠的長螺栓），再沿 d2 抽出。one：找到一個就停。

        先試宣告過路徑的零件，有走得掉的就先走：少一件只會讓別件更好走，結果不變，但省下很慢的逐向搜尋。
        """
        out = [(F, p) for F in fam if (p := self.route(F, rest))]
        if out:
            return out[:1] if one else out
        for F in fam:
            if one and out:
                break
            if self.held("two", F, rest):
                continue
            seen = set()
            S, D = set(F), self.dirs(F)
            D2 = D + [np.array(a, float) for a in AXES if key(a) not in {key(d) for d in D}]
            hit = None
            for d1 in D:
                if hit:
                    break
                lo, hi = self.g.box(d1)
                own = max(float(hi[self.g.no[n], 2] - lo[self.g.no[n], 2]) for n in F)
                for L1 in sorted({.1, .2, .4, .8, 1.6, round(own + .06, 2)}):
                    q = self.g.blockers(S, d1, rest, limit=L1)
                    seen |= q
                    if q:
                        break
                    for d2 in D2:
                        if abs(float(np.dot(d1, d2))) < .9:
                            q = self.g.blockers(S, d2, rest, off=d1 * L1)
                            seen |= q
                            if not q:
                                hit = [(d1, L1), (d2, None)]
                                break
                    if hit:
                        break
            if hit:
                out.append((F, hit))
            else:
                self.hold["two", tuple(F)] = seen
        return out

    def route(self, F, rest):
        """零件自己宣告的多段路徑（asm.route）：每一段都要沒有東西擋著才算數。"""
        it = self.g.M.items[F[0]]
        q = it.props.get("route")
        if q is None:
            return None
        turn = self.g.R[F[0]] @ it.R.T
        return self.legs(set(F), [turn @ np.array(q[i:i + 3], float) for i in range(0, len(q), 3)], rest)

    def legs(self, S, legs, rest):
        """S 沿 legs 一段一段移開（最後一段一直走到底）；任何一段被擋就回傳 None。"""
        off, out = np.zeros(3), []
        for i, d in enumerate(legs):
            L = float(np.linalg.norm(d)) if i + 1 < len(legs) else None
            if self.g.blockers(S, d, rest, off=off, limit=math.inf if L is None else L):
                return None
            out.append((unit(d), L))
            off = off + d
        return out

    def group(self, fam, rest, base):
        """必須一起移動的最小集合：沿 d「誰被誰擋住」畫成有向圖，沒有往外連、也不碰底座件的強連通分量裡最小的一個。"""
        who = {n: i for i, F in enumerate(fam) for n in F}
        dirs, seen = [], set()
        for F in fam:
            for d in self.dirs(F):
                if key(d) not in seen:
                    seen.add(key(d))
                    dirs.append(d)
        best = None
        for d in dirs[:24]:
            dep = []
            for F in fam:
                b = {"@"} if self.g.blockers(set(F), d, base & rest) else self.g.blockers(set(F), d, rest, first=False)
                dep.append(None if "@" in b or b & base else {who[n] for n in b if n in who})
            for got in ends(dep):
                if len(got) < len(fam) + bool(base) and (best is None or len(got) < best[0]):
                    best = len(got), [n for j in sorted(got) for n in fam[j]], d
        return best and (best[1], best[2])

    # ── 停放距離 ───────────────────────────────────────────
    def park(self, ops, base, gap=GAP):
        """由最後一步往前決定每一步的距離；回傳 {物件: 位移}（相對於這個單元）。"""
        g = self.g
        at = {n: np.zeros(3) for n in base}
        sweeps = []             # (低, 高)：已放好的各步移動時掃過的包圍盒
        for op in reversed(ops):
            inner = self.park(op.sub, set(op.names) - {n for o in op.sub for n in o.names}, gap) if op.sub else {n: np.zeros(3) for n in op.names}
            pre = sum((unit(d) * L for d, L in op.path[:-1]), np.zeros(3))
            d = unit(op.path[-1][0])
            bad = []
            I = [g.no[n] for n in op.names]
            lo = np.array([g.lo[i] + inner[n] + pre for i, n in zip(I, op.names)]) - gap
            hi = np.array([g.hi[i] + inner[n] + pre for i, n in zip(I, op.names)]) + gap
            for q, o in at.items():
                P = g.cloud(q) + o
                bad += self._ban(lo, hi, d, P, P)
            if sweeps:
                bad += self._ban(lo, hi, d, np.array([a for a, _ in sweeps]), np.array([b for _, b in sweeps]))
            op.L = self._first(bad, gap)
            o = op.offset()
            for i, n in zip(I, op.names):
                at[n] = o + inner[n]
                p, w = np.zeros(3), [g.lo[i], g.hi[i]]
                for e, L in op.path:
                    q = p + unit(e) * (op.L if L is None else L)
                    sweeps.append((np.minimum(w[0] + p, w[0] + q), np.maximum(w[1] + p, w[1] + q)))
                    p = q
                if op.sub:
                    a = o + inner[n]
                    sweeps.append((np.minimum(w[0] + o, w[0] + a), np.maximum(w[1] + o, w[1] + a)))
        return at

    @staticmethod
    def _ban(lo, hi, d, a, b):
        """盒子（lo–hi，每列一個）沿 d 移動 L 時，與障礙盒（a–b，每列一個；點則 a＝b）重疊的 L 區間。"""
        out = []
        for l, h in zip(lo, hi):
            t0, t1 = np.zeros(len(a)), np.full(len(a), np.inf)
            for k in range(3):
                if abs(d[k]) < 1e-9:
                    q = (b[:, k] < l[k]) | (a[:, k] > h[k])
                    t1 = np.where(q, -1, t1)
                else:
                    u, w = (a[:, k] - h[k]) / d[k], (b[:, k] - l[k]) / d[k]
                    t0, t1 = np.maximum(t0, np.minimum(u, w)), np.minimum(t1, np.maximum(u, w))
            q = t1 > t0
            if q.any():
                out.append(np.stack([t0[q], t1[q]], 1))
        return out

    @staticmethod
    def _first(bad, start):
        if not bad:
            return start
        iv = np.concatenate(bad)
        iv = iv[np.argsort(iv[:, 0])]
        L = start
        for a, b in iv.tolist():
            if a > L:
                break
            L = max(L, b)
        return math.ceil(L * 8) / 8


def flat(ops, depth=0):
    for o in ops:
        yield depth, o
        yield from flat(o.sub, depth + 1)
