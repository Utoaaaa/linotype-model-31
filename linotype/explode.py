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
FAST = re.compile(r"Screw|Bolt|Nut|Pin|Dowel|Cotter|Washer|Stud|Key$|Woodruff|Clip|Rivet|Ring$")
AXES = [(0, -1, 0), (0, 0, 1), (1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, 0, -1)]


def unit(v):
    v = np.asarray(v, float)
    return v / np.linalg.norm(v)


def frame(d):
    """以 d 為第三軸的正交基底（欄向量 e1、e2、d）。"""
    d = unit(d)
    a = np.eye(3)[int(np.argmin(np.abs(d)))]
    e1 = unit(np.cross(a, d))
    return np.stack([e1, np.cross(d, e1), d], 1)


def key(d):
    return tuple(int(round(c * 1e4)) for c in d)


def cloud(v, f, step=.45):
    """表面取樣點：頂點、長邊的分點、大面的內點。"""
    out = [v]
    tri, seg = [], set()
    for p in f:
        for i in range(len(p)):
            a, b = p[i], p[(i + 1) % len(p)]
            seg.add((a, b) if a < b else (b, a))
        for i in range(1, len(p) - 1):
            tri.append((p[0], p[i], p[i + 1]))
    e = np.array(sorted(seg))
    a, b = v[e[:, 0]], v[e[:, 1]]
    n = np.ceil(np.linalg.norm(b - a, axis=1) / step).astype(int)
    for k in range(2, int(n.max(initial=1)) + 1):
        q = n == k
        if q.any():
            for i in range(1, k):
                out.append(a[q] + (b[q] - a[q]) * i / k)
    t = np.array(tri)
    a, b, c = v[t[:, 0]], v[t[:, 1]], v[t[:, 2]]
    big = np.max([np.linalg.norm(b - a, axis=1), np.linalg.norm(c - b, axis=1), np.linalg.norm(a - c, axis=1)], axis=0)
    area = np.linalg.norm(np.cross(b - a, c - a), axis=1) / 2
    n = np.minimum(np.ceil(big / step).astype(int), 60)
    n[area < step * step * .3] = 1
    for k in np.unique(n):
        if k > 1:
            q = n == k
            for i in range(1, k):
                for j in range(1, k - i):
                    out.append(a[q] + (b[q] - a[q]) * i / k + (c[q] - a[q]) * j / k)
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
    """全部物件在正常位置的世界座標（吋），內縮後的網格、取樣點與射線樹。"""

    def __init__(self, M, names, home=None):
        from . import collide
        self.M, self.names = M, list(names)
        W = collide.World(M, set(names))
        st = home or {}
        pose = M.fk(st)
        self.v, self.f, self.pts, self._t, self.R = {}, {}, {}, {}, {}
        self.no = {n: i for i, n in enumerate(self.names)}
        for n in self.names:
            R, t = pose[n]
            it = M.items[n]
            soft = any(w in " ".join(it.mats) for w in ("Rubber", "Leather", "Belt", "Felt"))
            e, co = SOFT if soft else SHR, it.keys.get("open")
            # 彈性夾（asm.snap）拆裝時是撐開的，用撐開的形狀判斷擋不擋得住
            self.v[n] = (W.small(n, st, e) if co is None else W.solid(n).shrink(np.asarray(co, float), e)) @ R.T + t
            self.f[n] = W.solid(n).f
            self.pts[n] = cloud(self.v[n], self.f[n])
            self.R[n] = R
        self.lo = np.array([self.v[n].min(0) for n in self.names])
        self.hi = np.array([self.v[n].max(0) for n in self.names])
        self._box, self._front, self._dir = {}, {}, {}

    def tree(self, n):
        if n not in self._t:
            from .collide import _tree
            self._t[n] = _tree(self.v[n], self.f[n])
        return self._t[n]

    def size(self, n):
        i = self.no[n]
        return float(np.prod(np.maximum(self.hi[i] - self.lo[i], .05)))

    def box(self, d):
        """全部物件在 (e1, e2, d) 座標的包圍盒：(低 N×3, 高 N×3)。"""
        k = key(d)
        if k not in self._box:
            B = frame(d)
            q = [self.v[n] @ B for n in self.names]
            self._box[k] = np.array([a.min(0) for a in q]), np.array([a.max(0) for a in q])
        return self._box[k]

    def front(self, n, d):
        """沿 d 移動時發出射線的點：側向每格只留最後面的一點（射線會穿過自己，前面的點不必重複）。"""
        k = n, key(d)
        r = self._front.get(k)
        if r is None:
            B = frame(d)
            q = self.pts[n] @ B
            c = CELL
            while True:
                g = np.floor(q[:, :2] / c).astype(np.int64)
                o = np.lexsort((q[:, 2], g[:, 1], g[:, 0]))
                s = g[o]
                keep = np.ones(len(o), bool)
                keep[1:] = np.any(s[1:] != s[:-1], axis=1)
                if keep.sum() <= 2500:
                    break
                c *= 1.6
            r = self._front[k] = self.pts[n][o[keep]], q[o[keep]]
        return r

    # ── 會不會被擋 ─────────────────────────────────────────
    def blockers(self, S, d, rest, off=None, limit=math.inf, first=True):
        """S（物件集合）由位移 off 出發沿 d 平移 limit，被 rest 裡的誰擋住。first：找到一個就回傳。"""
        from mathutils import Vector
        d = unit(d)
        lo, hi = self.box(d)
        B = frame(d)
        off = np.zeros(3) if off is None else np.asarray(off, float)
        o = off @ B
        out = set()
        dv, back = Vector(d), Vector(-d)
        R = np.array([self.no[n] for n in rest if n not in S], int)
        if not len(R):
            return out
        for m in S:
            i = self.no[m]
            a, b = lo[i] + o, hi[i] + o
            near = R[(lo[R, 0] < b[0]) & (hi[R, 0] > a[0]) & (lo[R, 1] < b[1]) & (hi[R, 1] > a[1])
                     & (hi[R, 2] > a[2]) & (lo[R, 2] < b[2] + limit)]
            if not len(near):
                continue
            P, Q = self.front(m, d)
            Q = Q + o
            for j in near:
                n = self.names[j]
                if n in out:
                    continue
                # 自己的表面往前射，碰到對方的正面
                q = (Q[:, 0] > lo[j, 0]) & (Q[:, 0] < hi[j, 0]) & (Q[:, 1] > lo[j, 1]) & (Q[:, 1] < hi[j, 1]) & (Q[:, 2] < hi[j, 2])
                if q.any() and self._shoot(self.tree(n), P[q] + off, dv, limit):
                    out.add(n)
                    if first:
                        return out
                    continue
                # 對方的表面往回射，碰到自己的正面
                p, r = self.front(n, -d)
                rb = p @ B
                q = (rb[:, 0] > a[0]) & (rb[:, 0] < b[0]) & (rb[:, 1] > a[1]) & (rb[:, 1] < b[1]) & (rb[:, 2] > a[2])
                if q.any() and self._shoot(self.tree(m), p[q] - off, back, limit):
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
        d = unit(d)
        out = self._shoot(self.tree(b), self.front(a, d)[0], Vector(d), math.inf, True)
        back = self._shoot(self.tree(a), self.front(b, -d)[0], Vector(-d), math.inf, True)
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


class Planner:
    """把一個單元（物件集合）拆到每件分開。base 留在原地。"""

    def __init__(self, geo, log=print):
        self.g, self.log = geo, log
        self.axis = {}
        for t in geo.M.turns:
            self.axis.setdefault(t["item"], unit(t["axis"]))
        self.stuck = []
        kids = {}
        for n in geo.names:
            it = geo.M.items[n]
            kids.setdefault(it.parent, []).append(n)
            kids.setdefault(("part", it.part), []).append(n)
        self.units = []         # [(名稱, 成員集合, 各段位移)]：asm.unit 宣告的組合件，成員含所有子零件
        for u in getattr(geo.M, "units", ()):
            todo = [n for r in u["roots"] for n in ([r] if r in geo.no else kids.get(("part", r), ()))]
            S = set()
            while todo:
                n = todo.pop()
                if n not in S:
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
        S, best = set(F), None
        for i, d in enumerate(self.dirs(F)):
            if not self.g.blockers(S, d, rest):
                if i == 0 and (FAST.search(self.g.M.items[F[0]].part) or "out" in self.g.M.items[F[0]].props):
                    return d
                r = self.reach(S, d, rest)
                if best is None or r < best[0] * .8:
                    best = r, d
        return None if best is None else best[1]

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
        """回傳 [Op…]（依拆解先後）與留在原地的物件。skip：已經在拆的組合件名稱。"""
        names = list(names)
        if base is None:
            base = {max(names, key=self.g.size)}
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

    def two(self, fam, rest):
        """兩段路徑：先沿 d1 讓開一小段（或退出自己的全長，像淨空不夠的長螺栓），再沿 d2 抽出。"""
        out = []
        for F in fam:
            hint = self.route(F, rest)
            if hint:
                out.append((F, hint))
                continue
            S, D = set(F), self.dirs(F)
            D2 = D + [np.array(a, float) for a in AXES if key(a) not in {key(d) for d in D}]
            hit = None
            for d1 in D:
                if hit:
                    break
                lo, hi = self.g.box(d1)
                own = max(float(hi[self.g.no[n], 2] - lo[self.g.no[n], 2]) for n in F)
                for L1 in sorted({.1, .2, .4, .8, 1.6, round(own + .06, 2)}):
                    if self.g.blockers(S, d1, rest, limit=L1):
                        break
                    for d2 in D2:
                        if abs(float(np.dot(d1, d2))) < .9 and not self.g.blockers(S, d2, rest, off=d1 * L1):
                            hit = [(d1, L1), (d2, None)]
                            break
                    if hit:
                        break
            if hit:
                out.append((F, hit))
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
        """必須一起移動的最小集合：沿 d 的阻擋關係取遞移閉包，不含底座件的最小者。"""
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
                b = self.g.blockers(set(F), d, rest, first=False)
                dep.append(None if b & base else {who[n] for n in b if n in who})
            for i in range(len(fam)):
                todo, got, ok = [i], {i}, True
                while todo:
                    q = dep[todo.pop()]
                    if q is None:
                        ok = False
                        break
                    for j in q - got:
                        got.add(j)
                        todo.append(j)
                if ok and len(got) < len(fam) + bool(base) and (best is None or len(got) < best[0]):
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
                P = g.pts[q] + o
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
