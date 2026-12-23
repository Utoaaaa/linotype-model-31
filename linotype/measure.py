"""機構量測：自我檢查（tools/selfcheck.py）與驗收（checks/bl_*.py）共用。

所有數值都由 Asm.fk() 的姿態與完成後的網格量得，不讀設計值。回傳值長度一律為 mm、角度為度。
"""
import math

import numpy as np
from mathutils import Vector
from mathutils.bvhtree import BVHTree

from . import collide, kin

MM = 25.4


# ── 取樣 ─────────────────────────────────────────────────────────
def states_of(cam=None, kbd=None, dist=None, drive=None):
    """{主控: 取樣值序列} → [(標籤, 狀態)]；其餘主控依示範流程帶入。"""
    from . import demo
    out = []
    for ms, xs in (("kbd", kbd), ("cam", cam), ("dist", dist), ("drive", drive)):
        out += [(f"{ms}={float(x):g}", demo.state(ms, float(x))) for x in (xs if xs is not None else ())]
    return out


def _named(A, ref, child=""):
    it = A.find(ref, child)
    return None if it is None else it.name


def carried(A, name, p, pose):
    """零件 name 上（正常位置、世界座標）的點 p 在 pose 下的位置。"""
    it = A.items[name]
    R, t = pose[name]
    return R @ (it.R.T @ (np.asarray(p, float) - it.t)) + t


# ── 銷接、連桿長度、彈簧 ─────────────────────────────────────────
def joints(A, states):
    """[(名稱, a, b, 最大誤差 mm, 發生處)]；對方零件還沒建立時誤差為 None。"""
    pairs = []
    for j in A.joints:
        a = _named(A, j["a"], j["b"])
        b = _named(A, j["b"], j["a"])
        pairs.append((j["name"] or f"{j['a']}–{j['b']}", a, b, j["p"]))
    need = sorted({n for _, a, b, _ in pairs for n in (a, b) if n})
    worst = [[0.0, ""] for _ in pairs]
    for lab, st in states:
        pose = A.fk(st, need)
        for w, (_, a, b, p) in zip(worst, pairs):
            if a and b:
                e = float(np.linalg.norm(carried(A, a, p, pose) - carried(A, b, p, pose))) * MM
                if e > w[0]:
                    w[:] = [e, lab]
    return [(n, a or "?", b or "?", w[0] if a and b else None, w[1]) for w, (n, a, b, _) in zip(worst, pairs)]


def springs(A, states):
    """[dict(name, end=兩端最大誤差 mm, lo, hi＝長度範圍 mm, pitch＝最短時每圈間距／線徑, moving)]。"""
    out = []
    for s in A.springs:
        n = s["item"]
        it = A.items[n]
        a, b = _named(A, s["a"], n), _named(A, s["b"], n)
        if not a or not b:
            out.append(dict(name=n, end=None, lo=0, hi=0, pitch=None, moving=s["moving"]))
            continue
        err, lo, hi = 0.0, math.inf, 0.0
        for _, st in states:
            pose = A.fk(st, [n, a, b])
            R, t = pose[n]
            L = s["L"] + sum(A.value(n, "key:" + k, st) for k in it.keys)
            pa, pb = carried(A, a, s["pa"], pose), carried(A, b, s["pb"], pose)
            err = max(err, float(np.linalg.norm(t - pa)), float(np.linalg.norm(R @ np.array((0, 0, L)) + t - pb)))
            lo, hi = min(lo, L), max(hi, L)
        out.append(dict(name=n, end=err * MM, lo=lo * MM, hi=hi * MM, moving=s["moving"],
                        pitch=None if not s.get("n") else lo / s["n"] / s["d"]))
    return out


def bore(v, f, p, reach=.7, shift=.12):
    """網格上最靠近 p 的圓柱面（孔壁優先，沒有孔才取銷身）：(軸心離 p 的垂直距離, 半徑, 法線涵蓋的角度)，長度單位同 v；找不到回傳 None。

    只看網格，不讀設計值：圓柱軸通過 p＋δ 時，每個側面滿足 ±(面上任一點 − p)·n ＝ r ± δ·n，用最小平方解 δ 與 r。
    軸的方向取附近相鄰側面共用的邊（圓柱母線）；法線涵蓋不到 150 度的弧面不算。
    """
    v, p = np.asarray(v, float), np.asarray(p, float)
    cnt = np.fromiter((len(q) for q in f), int, len(f))
    lv, st = np.fromiter((i for q in f for i in q), int, int(cnt.sum())), np.cumsum(cnt) - cnt
    P = v[lv]
    lo, hi = np.minimum.reduceat(P, st), np.maximum.reduceat(P, st)
    near = np.flatnonzero(np.linalg.norm(np.maximum(0, np.maximum(lo - p, p - hi)), axis=1) < reach)
    N, H, V, who, E = [], [], [], {}, []
    for k in near.tolist():
        q = v[list(f[k])] - p
        c = np.cross(q - q[0], np.roll(q, -1, 0) - q[0]).sum(0)
        s = float(np.linalg.norm(c))
        if s < 1e-10:
            continue
        N.append(c / s)
        H.append(float(q[0] @ N[-1]))
        V.append(q)
        for a, b in zip(f[k], (*f[k][1:], f[k][0])):
            o = who.setdefault((a, b) if a < b else (b, a), len(N) - 1)
            if o != len(N) - 1 and .766 < float(N[o] @ N[-1]) < .9994:     # 兩面夾 2–40 度
                e = v[b] - v[a]
                E.append((float(np.linalg.norm(e)), e))
    if not E:
        return None
    N, H = np.array(N), np.array(H)
    L = np.array([a for a, _ in E])
    D = np.array([e for _, e in E]) / L[:, None]
    left, axes = np.ones(len(L), bool), []
    while left.any() and len(axes) < 8:
        i = int(np.argmax(np.where(left, L, 0)))
        q = left & (np.abs(D @ D[i]) > .9998)
        axes.append((float(L[q].sum()), D[i]))
        left &= ~q
    best = None
    for _, u in sorted(axes, key=lambda q: -q[0]):
        side = np.flatnonzero(np.abs(N @ u) < .004)
        t = np.cross(u, N[side])
        w = [V[k] @ t[i] for i, k in enumerate(side)]
        side = side[[a.min() < shift and a.max() > -shift for a in w]] if len(side) else side
        if len(side) < 6:
            continue
        e1 = np.cross(u, [1, 0, 0] if abs(u[0]) < .8 else [0, 1, 0])
        e1 /= np.linalg.norm(e1)
        X = np.stack([N[side] @ e1, N[side] @ np.cross(u, e1)], 1)
        for sg in (-1, 1):
            r = sg * H[side]
            for r0 in np.unique(np.round(r[r > .02], 2)):
                q, x = np.abs(r - r0) < shift, None
                for tol in (.06, .02, .006, .002, .0008):
                    if q.sum() < 6:
                        break
                    x = np.linalg.lstsq(np.c_[sg * X[q], np.ones(q.sum())], r[q], rcond=None)[0]
                    q = np.abs(np.c_[sg * X, np.ones(len(r))] @ x - r) < tol
                if x is None or q.sum() < 6:
                    continue
                a = np.sort(np.degrees(np.arctan2(X[q, 1], X[q, 0])))
                cover = 360 - float(np.diff(np.r_[a, a[0] + 360]).max())
                d = float(np.hypot(*x[:2]))
                if cover >= 150 and d < shift and (best is None or (sg > 0, d) < best[0]):       # 有孔壁就以孔為準，外圓（眼圈、銷身）只在沒有孔時才算
                    best = (sg > 0, d), float(x[2]), cover
    return best and (best[0][1], *best[1:])


# ── 齒輪 ─────────────────────────────────────────────────────────
def _angle(R0, R1, axis):
    """R0 → R1 繞 axis（世界方向）的轉角（−180…180 度）。"""
    D = R1 @ R0.T
    u = np.asarray(axis, float)
    q = np.cross(u, [1, 0, 0] if abs(u[0]) < .8 else [0, 1, 0])
    q /= np.linalg.norm(q)
    w = D @ q
    return math.degrees(math.atan2(float(np.dot(np.cross(q, w), u)), float(np.dot(q, w))))


def gears(A, at=((0.13, 0.61, 1.37))):
    """[(a, b, 齒數比要求, 實測比, 相對誤差)]。在嚙合區間內取幾個位置，量兩輪相對軸承的轉角比。"""
    from . import demo
    span = {"drive": 30.0, "cam": 360.0, "kbd": demo.schedule()["kbd_end"], "dist": demo.schedule()["dist_end"]}
    out = []
    for q in A.gears:
        a, b = _named(A, q["a"], q["b"]), _named(A, q["b"], q["a"])
        c = _named(A, q["carrier"], q["a"]) if q["carrier"] else None
        if not a or not b:
            out.append((q["a"], q["b"], None, None, None))
            continue
        ms, want = q["master"], q["sense"] * q["ta"] / q["tb"]
        zones = q["when"] or [(0.0, span[ms])]
        zones = [zones] if np.ndim(zones) == 1 else zones
        worst, got = 0.0, None
        names = [n for n in (a, b, c) if n]

        def rel(v):
            pose = A.fk(demo.state(ms, v), names)
            C = pose[c][0] @ A.items[c].R.T if c else np.eye(3)
            return [C.T @ pose[n][0] for n in (a, b)]
        for z0, z1 in zones:
            for u in at:
                v = z0 + (z1 - z0) * (u % 1.0)
                h = (z1 - z0) * 1e-6
                r0, r1 = rel(v), rel(v + h)
                sp = max(abs(_angle(r0[0], r1[0], q["axis_a"])), abs(_angle(r0[1], r1[1], q["axis_b"]))) / h
                if sp < 1e-9:
                    continue
                h = min(40.0 / sp, (z1 - v) * .9)       # 較快的輪轉約 40 度
                r1 = rel(v + h)
                da, db = _angle(r0[0], r1[0], q["axis_a"]), _angle(r0[1], r1[1], q["axis_b"])
                if abs(da) < 1e-6 and abs(db) < 1e-6:
                    continue
                g_ = db / da if abs(da) > 1e-12 else math.inf
                e = abs(g_ / want - 1)
                if got is None or e > worst:
                    worst, got = e, g_
        out.append((a, b, want, got, worst if got is not None else None))
    return out


def count_teeth(A, name, p, axis, r, T):
    """由網格數齒：在通過 p、垂直於 axis 的幾個平面切開，數節圓 r（吋）上由空到實的次數，取最多的一層。

    T（整圈齒數）只用來估齒高，決定要在哪些高度切。傘齒輪的 r 為齒面中段的節圓半徑。
    """
    it = A.items[name]
    B = it.R.T @ (np.asarray(axis, float) / np.linalg.norm(axis))
    v, f = it.final.v - it.R.T @ (np.asarray(p, float) - it.t), it.final.f
    z = v @ B
    e1 = np.cross(B, [1, 0, 0] if abs(B[0]) < .8 else [0, 1, 0])
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(B, e1)
    xy = np.stack([v @ e1, v @ e2], 1)
    ring = np.abs(np.hypot(*xy.T) - r) < 1.4 * 2 * r / T
    if not ring.any():
        return 0
    zs = np.unique(np.round(z[ring], 4))
    lo, hi = zs[0], zs[-1]
    best = 0
    idx = [np.asarray(q) for q in f]
    for u in (.15, .3, .42, .5, .58, .7, .85):
        h = lo + (hi - lo) * u + 1.3e-5
        n = 0
        for q in idx:
            zq = z[q]
            if zq.min() > h or zq.max() < h:
                continue
            pts = []
            for i in range(len(q)):
                j = (i + 1) % len(q)
                if (zq[i] > h) != (zq[j] > h):
                    w = (h - zq[i]) / (zq[j] - zq[i])
                    pts.append(xy[q[i]] * (1 - w) + xy[q[j]] * w)
            for k in range(0, len(pts) - 1, 2):
                a, d = pts[k], pts[k + 1] - pts[k]
                qa, qb, qc = d @ d, 2 * a @ d, a @ a - r * r
                disc = qb * qb - 4 * qa * qc
                if qa <= 0 or disc <= 0:
                    continue
                sq = math.sqrt(disc)
                n += sum(0 <= t < 1 for t in ((-qb - sq) / 2 / qa, (-qb + sq) / 2 / qa))
        best = max(best, n // 2)
    return best


def teeth(A):
    """[(物件, 宣告的齒數, 由網格數到的齒數)]；扇形齒輪以 gear(na=, nb=) 宣告實際有的齒數。"""
    seen = {}
    for q in A.gears:
        for me, other in (("a", "b"), ("b", "a")):
            n = _named(A, q[me], q[other])
            if n and n not in seen:
                T = q["t" + me]
                p = next((t["p"] for t in A.turns if t["item"] == n), A.items[n].t)
                seen[n] = (n, q.get("n" + me) or T, count_teeth(A, n, p, q["axis_" + me], q["r" + me], T))
    return list(seen.values())


# ── 轉軸 ─────────────────────────────────────────────────────────
def turns(A):
    """有轉動驅動的物件：(名稱, 原點偏離宣告軸線的距離 mm, 驅動方向與宣告方向的夾角)。沒有宣告 turn() 的回傳 None。

    用 aim()／spring() 對準的連桿與彈簧不列（原點就是父零件上的銷，由 joints／springs 量兩端）；
    用 free() 宣告的自由件沒有固定轉軸，也不列（BOM 運動方式必須是「自由件」）。
    """
    decl = {t["item"]: t for t in A.turns}
    aimed = {a["item"] for a in A.aims} | {f["item"] for f in A.frees}
    out = []
    for n, it in A.items.items():
        ch = [c for c in ("rx", "ry", "rz") if c in it.drv]
        if it.empty or not ch or n in aimed:
            continue
        t = decl.get(n)
        if t is None:
            out.append((n, None, None))
            continue
        d = it.t - t["p"]
        off = float(np.linalg.norm(d - t["axis"] * float(d @ t["axis"]))) * MM
        ax = it.R[:, "xyz".index(ch[0][1])]
        a =math.degrees(math.acos(min(1.0, abs(float(ax @ t["axis"]))))) if len(ch) == 1 else 0.0
        out.append((n, off, a))
    return out


# ── 凸輪網格與滾子 ───────────────────────────────────────────────
def _track(m, axis, axial):
    """凸輪網格中能當輪廓的面：徑向凸輪取法線接近垂直於軸的面，端面凸輪取法線接近平行於軸的面。

    只取這些面，滾子端面旁邊的側板、溝槽底板就不會被當成輪廓（側板與滾子的互穿由 collide 檢查）。
    """
    keep = []
    for p in m.f:
        q = m.v[list(p)]
        n = np.cross(q, np.roll(q, -1, 0)).sum(0)
        k = abs(float(n @ axis)) / max(float(np.linalg.norm(n)), 1e-15)
        if k > .3 if axial else k < .7:
            keep.append(tuple(int(i) for i in p))
    return BVHTree.FromPolygons(m.v.tolist(), keep)


def cams(A, step=2.0):
    """[(凸輪編號, 接觸區間最大間隙 mm, 角度, 全程最深穿入 mm, 角度)]，由兩個網格量測。

    滾子：軸線上三點到凸輪輪廓面的最短距離，減去由網格量得的滾子半徑。
    凸輪 2 的從動件是搖臂上的圓頭（零件原點在球心）：由球心朝凸輪最近點的方向射線，量到搖臂網格表面的距離當半徑。
    其餘主控依示範流程帶入（kbd 在終值）：傳送滑座由鍵盤側送到左端後才開始主凸輪循環，凸輪 10 的滾子要在這個狀態才會貼著凸輪。
    """
    from . import demo
    out = []
    for c in A.cams:
        cam, rol = _named(A, c["cam"]), _named(A, c["roller"])
        if not cam or not rol:
            out.append((c["k"], None, None, None, None))
            continue
        ic, ir = A.items[cam], A.items[rol]
        axial = kin.CAMS[c["k"]][2] == "axial"
        tree = _track(ic.final, ic.R.T @ np.array((1.0, 0.0, 0.0)), axial)
        # 滾子軸：端面凸輪沿 Y，其餘沿 X（正常位置）；滾子零件的原點必須在軸上
        al = ir.R.T @ np.array((0.0, 1.0, 0.0) if axial else (1.0, 0.0, 0.0))
        s = ir.final.v @ al
        nose = c["k"] == 2
        pts = [al * (s.min() + (s.max() - s.min()) * u) for u in (.3, .5, .7)]
        r = float(np.linalg.norm(ir.final.v - np.outer(s, al), axis=1).max())
        skin = BVHTree.FromPolygons(ir.final.v.tolist(), [tuple(int(i) for i in p) for p in ir.final.f]) if nose else None
        gap, ga, pen, pa = 0.0, 0.0, 0.0, 0.0
        for q in np.arange(0, 360, step):
            pose = A.fk(demo.state("cam", float(q)), [cam, rol])
            (Rc, tc), (Rr, tr) = pose[cam], pose[rol]
            if nose:
                o = Rc.T @ (tr - tc)
                at, _, _, d = tree.find_nearest(Vector(o))
                u = Rr.T @ (Rc @ (np.array(at) - o))
                hit = skin.ray_cast(Vector((0, 0, 0)), Vector(u))[3]        # 球心在網格外就沒有交點
                r = 0.0 if hit is None else hit
            else:
                d = min(tree.find_nearest(Vector(Rc.T @ (Rr @ p + tr - tc)))[3] for p in pts)
            g_ = (d - r) * MM
            if -g_ > pen:
                pen, pa = -g_, q
            if not kin.free(c["k"], float(q)) and g_ > gap:
                gap, ga = g_, q
        out.append((c["k"], gap, ga, pen, pa))
    return out


# ── 懸空檢查 ─────────────────────────────────────────────────────
def connected(A, roots=("FR_Base",), state=None, gap=0.3, names=None):
    """回傳與 roots 沒有任何接觸路徑（間隙 ≤ gap mm）的物件清單。"""
    st = state or {"kbd": 0.0, "cam": 0.0, "dist": 0.0, "drive": 0.0}
    W = collide.World(A)
    ns = W.names
    pose = A.fk(st)
    V, lo, hi = [], np.empty((len(ns), 3)), np.empty((len(ns), 3))
    blank = [n for n in ns if not len(A.items[n].final.v)]          # 被加工切光的零件：網格是空的，一定列為沒有接觸
    for i, n in enumerate(ns):
        R, t = pose[n]
        v = W.small(n, st, -gap / 2 / MM) @ R.T + t if n not in blank else np.full((1, 3), np.inf)
        V.append(v)
        lo[i], hi[i] = v.min(0), v.max(0)
    vis = np.array([not A.hidden(n, st) for n in ns])
    up = list(range(len(ns)))

    def root(i):
        while up[i] != i:
            up[i] = up[up[i]]
            i = up[i]
        return i
    trees = {}

    def tree(i):
        if i not in trees:
            trees[i] = collide._tree(V[i], W.solid(ns[i]).f)
        return trees[i]
    for a, b in W._pairs(lo, hi, np.nonzero(vis)[0], None):
        ra, rb = root(a), root(b)
        if ra != rb and tree(a).overlap(tree(b)):
            up[ra] = rb
    ok = {root(i) for i, n in enumerate(ns) if n in roots}
    return [n for i, n in enumerate(ns) if vis[i] and root(i) not in ok and (names is None or n in names)]


# ── 零件清單與網格 ───────────────────────────────────────────────
def bom(A, groups=None):
    """[(零件, 清單數量, 已建立數量)]，只列不一致的。"""
    return [(k, int(r["數量"]), A.count.get(k, 0)) for k, r in A.bom.items()
            if (groups is None or r["編號"][:2] in groups) and A.count.get(k, 0) != int(r["數量"])]


def tally(A, groups=None):
    """小零件類別統計：螺絲、銷、軸承、油孔、操作桿。"""
    it = [i for i in A.items.values() if i.part and (groups is None or i.group[:2] in groups)]
    names = {i.name for i in it}
    return {"screw": sum(i.props.get("kind") == "screw" for i in it),
            "pin": sum(i.props.get("kind") == "pin" for i in it),
            "bearing": sum(bool(i.props.get("bearing")) for i in it),
            "handle": sum(bool(i.props.get("handle")) for i in it),
            "oil_hole": sum((_named(A, o["item"]) or o["item"]) in names for o in A.oils),
            "spring": sum(i.props.get("kind") == "spring" for i in it),
            "objects": len(it)}
