"""幾何工具（單位：吋）。輪廓與網格用 numpy；布林、倒角、文字用 bpy。

Mesh：v (N,3) float64、f 每面的頂點索引（逆時針朝外）、m 每面的材質槽。
"""
import hashlib
import math
import os

import numpy as np

TAU = 2 * math.pi


class Mesh:
    __slots__ = ("v", "f", "m")

    def __init__(self, v=None, f=None, m=None):
        self.v = np.zeros((0, 3)) if v is None else np.asarray(v, float).reshape(-1, 3)
        self.f = [] if f is None else [tuple(int(i) for i in p) for p in f]
        self.m = [0] * len(self.f) if m is None else list(m)

    def copy(self):
        return Mesh(self.v.copy(), self.f, self.m)

    def __add__(self, o):
        if not len(self.v):
            return o.copy()
        n = len(self.v)
        return Mesh(np.vstack([self.v, o.v]),
                    self.f + [tuple(i + n for i in p) for p in o.f], self.m + o.m)

    __radd__ = lambda self, o: self.copy() if not isinstance(o, Mesh) else o + self

    def move(self, x=0.0, y=0.0, z=0.0):
        if np.ndim(x):
            x, y, z = x
        return Mesh(self.v + np.array([x, y, z], float), self.f, self.m)

    def xf(self, R, t=(0, 0, 0)):
        R = np.asarray(R, float)
        f = self.f if np.linalg.det(R) > 0 else [p[::-1] for p in self.f]
        return Mesh(self.v @ R.T + np.asarray(t, float), f, self.m)

    def rot(self, axis, deg, c=(0, 0, 0)):
        R = rotm(axis, deg)
        c = np.asarray(c, float)
        return Mesh((self.v - c) @ R.T + c, self.f, self.m)

    def mirror(self, axis, at=0.0):
        k = "xyz".index(axis)
        v = self.v.copy()
        v[:, k] = 2 * at - v[:, k]
        return Mesh(v, [p[::-1] for p in self.f], self.m)

    def mat(self, i):
        return Mesh(self.v, self.f, [i] * len(self.f))

    def bbox(self):
        return self.v.min(0), self.v.max(0)

    def flip(self):
        return Mesh(self.v, [p[::-1] for p in self.f], self.m)


def rotm(axis, deg):
    a = math.radians(deg)
    c, s = math.cos(a), math.sin(a)
    if isinstance(axis, str):
        axis = {"x": (1, 0, 0), "y": (0, 1, 0), "z": (0, 0, 1)}[axis.lower()]
    x, y, z = np.asarray(axis, float) / np.linalg.norm(axis)
    C = 1 - c
    return np.array([[c + x * x * C, x * y * C - z * s, x * z * C + y * s],
                     [y * x * C + z * s, c + y * y * C, y * z * C - x * s],
                     [z * x * C - y * s, z * y * C + x * s, c + z * z * C]])


def euler(R):
    """旋轉矩陣 → Blender XYZ 歐拉角（度）；R = Rz·Ry·Rx。"""
    y = math.asin(max(-1.0, min(1.0, -R[2, 0])))
    return math.degrees(math.atan2(R[2, 1], R[2, 2])), math.degrees(y), math.degrees(math.atan2(R[1, 0], R[0, 0]))


def arc_between(a, b):
    """把方向 a 轉到方向 b 的最短旋轉（矩陣）。"""
    a, b = np.asarray(a, float), np.asarray(b, float)
    a, b = a / np.linalg.norm(a), b / np.linalg.norm(b)
    c, s = np.cross(a, b), float(a @ b)
    if s < -1 + 1e-12:
        return rotm(basis(a)[:, 0], 180.0)
    K = np.array([[0, -c[2], c[1]], [c[2], 0, -c[0]], [-c[1], c[0], 0]])
    return np.eye(3) + K + K @ K / (1 + s)


def basis(d, ref=None):
    """以 d 為 Z 軸的右手座標（欄向量）。"""
    z = np.asarray(d, float) / np.linalg.norm(d)
    if ref is None:
        ref = (0, 0, 1) if abs(z[2]) < 0.9 else (1, 0, 0)
    x = np.cross(ref, z)
    if np.linalg.norm(x) < 1e-9:
        x = np.cross((0, 1, 0), z)
    x /= np.linalg.norm(x)
    return np.stack([x, np.cross(z, x), z], 1)


# ── 2D 輪廓（逆時針點列） ─────────────────────────────────────
def area2(p):
    p = np.asarray(p, float)
    x, y = p[:, 0], p[:, 1]
    return 0.5 * float(np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y))


def ccw(p):
    p = [tuple(map(float, q)) for q in p]
    return p if area2(p) > 0 else p[::-1]


def rect(x0, y0, x1, y1):
    x0, x1 = min(x0, x1), max(x0, x1)
    y0, y1 = min(y0, y1), max(y0, y1)
    return [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]


def nseg(r, n=None, tol=0.0016):
    """弦高誤差約 tol 吋（0.04 mm）的分段數。"""
    if n:
        return n
    r = abs(r)
    if r <= tol:
        return 8
    k = int(math.ceil(math.pi / math.acos(max(-1, 1 - tol / r))))
    return max(12, min(160, (k + 3) // 4 * 4))


def circle(cx, cy, r, n=None):
    n = nseg(r, n)
    return [(cx + r * math.cos(TAU * i / n), cy + r * math.sin(TAU * i / n)) for i in range(n)]


def arc(cx, cy, r, a0, a1, n=None):
    if n is None:
        n = max(2, int(math.ceil(nseg(r) * abs(a1 - a0) / 360)))
    return [(cx + r * math.cos(math.radians(a0 + (a1 - a0) * i / n)),
             cy + r * math.sin(math.radians(a0 + (a1 - a0) * i / n))) for i in range(n + 1)]


def spline(pts, k=6):
    """通過每一點的平滑曲線（向心 Catmull–Rom，不會打圈），每段細分成 k 段；鑄件的自由輪廓用，端點不變。"""
    p = np.asarray(pts, float)
    a = np.vstack([2 * p[0] - p[1], p, 2 * p[-1] - p[-2]])
    out = [tuple(p[0])]
    for i in range(1, len(a) - 2):
        q = a[i - 1:i + 3]
        t = np.concatenate([[0], np.cumsum(np.linalg.norm(np.diff(q, axis=0), axis=1) ** .5)])
        for s in np.linspace(t[1], t[2], k + 1)[1:]:
            u = [((t[j + 1] - s) * q[j] + (s - t[j]) * q[j + 1]) / (t[j + 1] - t[j]) for j in range(3)]
            w = [((t[j + 2] - s) * u[j] + (s - t[j]) * u[j + 1]) / (t[j + 2] - t[j]) for j in range(2)]
            out.append(tuple(((t[2] - s) * w[0] + (s - t[1]) * w[1]) / (t[2] - t[1])))
    return out


def fillet(pts, r):
    """多邊形倒圓角。r 可為單一值或每點一個值。"""
    n = len(pts)
    rs = [r] * n if not np.ndim(r) else list(r)
    out = []
    P = [np.array(p, float) for p in pts]
    for i in range(n):
        p, a, b, ri = P[i], P[i - 1], P[(i + 1) % n], rs[i]
        u, w = a - p, b - p
        lu, lw = np.linalg.norm(u), np.linalg.norm(w)
        if ri <= 0 or lu < 1e-9 or lw < 1e-9:
            out.append(tuple(p))
            continue
        u, w = u / lu, w / lw
        cosang = float(np.clip(u @ w, -1, 1))
        ang = math.acos(cosang)
        if ang > math.pi - 1e-3 or ang < 1e-3:
            out.append(tuple(p))
            continue
        d = min(ri / math.tan(ang / 2), 0.499 * lu, 0.499 * lw)
        rr = d * math.tan(ang / 2)
        bis = (u + w) / np.linalg.norm(u + w)
        c = p + bis * (rr / math.sin(ang / 2))
        s, e = p + u * d - c, p + w * d - c
        a0, a1 = math.atan2(s[1], s[0]), math.atan2(e[1], e[0])
        da = (a1 - a0 + math.pi) % TAU - math.pi
        k = max(2, int(math.ceil(abs(da) / TAU * nseg(rr))))
        out += [(c[0] + rr * math.cos(a0 + da * j / k), c[1] + rr * math.sin(a0 + da * j / k))
                for j in range(k + 1)]
    return out


def rrect(x0, y0, x1, y1, r):
    return fillet(rect(x0, y0, x1, y1), r)


def hull_circles(cs, n=None):
    """數個圓（x, y, r）的凸包：連桿、耳座。"""
    pts = []
    for x, y, r in cs:
        k = n or max(24, nseg(r))
        pts += [(x + r * math.cos(TAU * i / k), y + r * math.sin(TAU * i / k)) for i in range(k)]
    return hull(pts)


def hull(pts):
    pts = sorted(set((round(x, 9), round(y, 9)) for x, y in pts))

    def half(seq):
        o = []
        for p in seq:
            while len(o) > 1 and ((o[-1][0] - o[-2][0]) * (p[1] - o[-2][1])
                                  - (o[-1][1] - o[-2][1]) * (p[0] - o[-2][0])) <= 1e-12:
                o.pop()
            o.append(p)
        return o
    a, b = half(pts), half(pts[::-1])
    return a[:-1] + b[:-1]


def thick(path, w, r=None, cap="round"):
    """折線加寬成帶狀輪廓（彎桿）。path 為中心線點；r 為彎角半徑；w 可為每點寬度。"""
    P = [np.array(p, float) for p in path]
    if r:
        P = [np.array(p) for p in fillet_path(path, r)]
    n = len(P)
    ws = np.full(n, w, float) if not np.ndim(w) else np.interp(
        cumlen(P), np.linspace(0, cumlen(P)[-1], len(w)), w)
    L, R = [], []
    for i in range(n):
        a = P[i] - P[i - 1] if i else P[1] - P[0]
        b = P[i + 1] - P[i] if i < n - 1 else P[-1] - P[-2]
        a, b = a / np.linalg.norm(a), b / np.linalg.norm(b)
        na, nb = np.array([-a[1], a[0]]), np.array([-b[1], b[0]])
        m = (na + nb) / max(0.3, 1 + na @ nb)
        L.append(P[i] + m * ws[i] / 2)
        R.append(P[i] - m * ws[i] / 2)
    out = [tuple(p) for p in R]
    if cap == "round":
        d = P[-1] - P[-2]
        a = math.degrees(math.atan2(d[1], d[0]))
        out += arc(*P[-1], ws[-1] / 2, a - 90, a + 90, 12)[1:-1]
    out += [tuple(p) for p in L[::-1]]
    if cap == "round":
        d = P[0] - P[1]
        a = math.degrees(math.atan2(d[1], d[0]))
        out += arc(*P[0], ws[0] / 2, a - 90, a + 90, 12)[1:-1]
    return ccw(out)


def bow(path, w, k=6, cap="round"):
    """通過每個中心點的平滑彎桿（鑄造的臂不會有折角）；w 為各中心點的寬度。"""
    p = spline(path, k)
    s = cumlen(p)
    return thick(p, np.interp(np.linspace(0, s[-1], 12 * len(path)), s[::k], np.broadcast_to(w, len(path))), cap=cap)


def cumlen(P):
    P = np.asarray(P, float)
    return np.concatenate([[0], np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))])


def fillet_path(path, r):
    """開放折線（2D 或 3D）的內部轉角倒圓。"""
    P = [np.array(p, float) for p in path]
    rs = [r] * len(P) if not np.ndim(r) else list(r)
    out = [P[0]]
    for i in range(1, len(P) - 1):
        p, u, w = P[i], P[i - 1] - P[i], P[i + 1] - P[i]
        lu, lw = np.linalg.norm(u), np.linalg.norm(w)
        u, w = u / lu, w / lw
        ang = math.acos(float(np.clip(u @ w, -1, 1)))
        if ang > math.pi - 1e-3 or rs[i] <= 0:
            out.append(p)
            continue
        d = min(rs[i] / math.tan(ang / 2), 0.49 * lu, 0.49 * lw)
        rr = d * math.tan(ang / 2)
        c = p + (u + w) / np.linalg.norm(u + w) * (rr / math.sin(ang / 2))
        s, e = p + u * d - c, p + w * d - c
        tot = math.pi - ang
        k = max(3, int(math.ceil(tot / TAU * nseg(rr, tol=0.004))))
        for j in range(k + 1):
            t = j / k
            out.append(c + (math.sin((1 - t) * tot) * s + math.sin(t * tot) * e) / math.sin(tot))
    out.append(P[-1])
    return out


def inset(poly, d):
    """輪廓向內縮 d（d<0 為外擴）。"""
    P = np.asarray(poly, float)
    e = np.roll(P, -1, 0) - P
    ln = np.linalg.norm(e, axis=1, keepdims=True)
    ln[ln < 1e-12] = 1e-12
    e /= ln
    nrm = np.stack([-e[:, 1], e[:, 0]], 1)
    prev = np.roll(nrm, 1, 0)
    m = (nrm + prev) / np.maximum(0.25, 1 + np.sum(nrm * prev, 1, keepdims=True))
    return P + m * d


# ── 3D 實體 ───────────────────────────────────────────────────
def _tess(loops):
    from mathutils import Vector
    from mathutils.geometry import tessellate_polygon
    tri = tessellate_polygon([[Vector((x, y, 0)) for x, y in lp] for lp in loops])
    allp = np.array([q for lp in loops for q in lp], float)
    out = []
    for t in tri:
        a, b, c = (allp[i] for i in t)
        s = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
        if s:
            out.append(tuple(t) if s > 0 else tuple(t[::-1]))
    return out


def _caps(loops):
    """外輪廓逆時針、孔順時針。回傳朝 +Z 的面。"""
    if len(loops) == 1:
        return [tuple(range(len(loops[0])))]
    return _tess(loops)


def extrude(poly, z0, z1, holes=(), ch=0.0, ch0=None, ch1=None, chh=None):
    """沿 +Z 擠出；ch 為上下外緣倒角，chh 為孔緣倒角（預設同 ch）。"""
    if z1 < z0:
        z0, z1 = z1, z0
    ch0 = ch if ch0 is None else ch0
    ch1 = ch if ch1 is None else ch1
    chh = min(ch, 0.03) if chh is None else chh
    loops = [ccw(poly)] + [ccw(h)[::-1] for h in holes]
    levels = []
    if ch0:
        levels += [(z0, ch0, chh), (z0 + ch0, 0, 0)]
    else:
        levels += [(z0, 0, 0)]
    if ch1:
        levels += [(z1 - ch1, 0, 0), (z1, ch1, chh)]
    else:
        levels += [(z1, 0, 0)]
    v, f = [], []
    base = []
    for z, d, dh in levels:
        idx = []
        for k, lp in enumerate(loops):
            q = inset(lp, dh if k else d) if (dh if k else d) else np.asarray(lp, float)
            idx.append(len(v))
            v += [(x, y, z) for x, y in q]
        base.append(idx)
    for a, b in zip(base[:-1], base[1:]):
        for k, lp in enumerate(loops):
            n = len(lp)
            for i in range(n):
                j = (i + 1) % n
                f.append((a[k] + i, a[k] + j, b[k] + j, b[k] + i))
    off = np.cumsum([0] + [len(lp) for lp in loops])

    def remap(t, lev):
        r = []
        for i in t:
            k = int(np.searchsorted(off, i, "right") - 1)
            r.append(base[lev][k] + i - off[k])
        return tuple(r)
    top = [np.array(v)[base[-1][k]:base[-1][k] + len(lp), :2] for k, lp in enumerate(loops)]
    for t in _caps([list(map(tuple, q)) for q in top]):
        f.append(remap(t, -1))
    bot = [np.array(v)[base[0][k]:base[0][k] + len(lp), :2] for k, lp in enumerate(loops)]
    for t in _caps([list(map(tuple, q)) for q in bot]):
        f.append(remap(t, 0)[::-1])
    return Mesh(v, f)


_AX = {"x": np.array([[0, 0, 1], [1, 0, 0], [0, 1, 0]], float),   # (a,b,c) → x=c, y=a, z=b
       "y": np.array([[1, 0, 0], [0, 0, 1], [0, 1, 0]], float),   # x=a, y=c, z=b
       "z": np.eye(3)}


def ex(axis, poly, a, b, holes=(), **kw):
    """沿世界軸擠出。axis='x' 輪廓為 (y,z)；'y' 為 (x,z)；'z' 為 (x,y)。"""
    return extrude(poly, a, b, holes, **kw).xf(_AX[axis])


def box(x0, x1, y0, y1, z0, z1, ch=0.0):
    return ex("z", rect(x0, y0, x1, y1), z0, z1, ch=ch)


def revolve(prof, n=None, a0=0.0, a1=360.0):
    """繞 Z 旋轉。prof 為 (r, z) 封閉輪廓（逆時針，r 向右）。"""
    prof = ccw(prof)
    rmax = max(p[0] for p in prof)
    full = abs(a1 - a0) >= 359.999
    n = n or max(8, int(math.ceil(nseg(rmax) * abs(a1 - a0) / 360)))
    k = n if full else n + 1
    v, idx = [], []
    for r, z in prof:
        if r < 1e-9:
            idx.append([len(v)] * k)
            v.append((0, 0, z))
        else:
            idx.append(list(range(len(v), len(v) + k)))
            for i in range(k):
                a = math.radians(a0 + (a1 - a0) * i / n)
                v.append((r * math.cos(a), r * math.sin(a), z))
    f = []
    m = len(prof)
    for p in range(m):
        A, B = idx[p], idx[(p + 1) % m]
        if A[0] == A[-1] and B[0] == B[-1]:
            continue
        for i in range(n):
            j = (i + 1) % k if full else i + 1
            q = [A[i], A[j], B[j], B[i]]
            q = [x for t, x in enumerate(q) if x != q[t - 1]]
            if len(q) > 2:
                f.append(tuple(q))
    if not full:                # 兩個端蓋的繞向要和側面共用的邊相反
        f.append(tuple(idx[p][0] for p in range(m)))
        f.append(tuple(idx[p][-1] for p in range(m))[::-1])
        f = [tuple(x for t, x in enumerate(q) if x != q[t - 1]) for q in f]
    out = Mesh(v, f)
    return out if signed_volume(out) > 0 else out.flip()


def cyl(p0, p1, r, n=None, ch=0.0, bore=0.0, chb=None):
    """兩點間的圓柱（可帶孔與倒角）。"""
    p0, p1 = np.asarray(p0, float), np.asarray(p1, float)
    L = float(np.linalg.norm(p1 - p0))
    ch = min(ch, 0.45 * r, 0.45 * L)
    n = n or nseg(r)
    bore = outer(bore, n) if bore else 0.0
    o = [(r - ch, 0), (r, ch), (r, L - ch), (r - ch, L)] if ch else [(r, 0), (r, L)]
    if bore:
        cb = min(0.02, 0.3 * (r - ch - bore)) if chb is None else chb
        i = [(bore + cb, L), (bore, L - cb), (bore, cb), (bore + cb, 0)] if cb > 1e-4 else [(bore, L), (bore, 0)]
    else:
        i = [(0, L), (0, 0)]
    return revolve(o + i, n).xf(basis(p1 - p0), p0)


def outer(r, n):
    """n 邊形要完全包住半徑 r 的圓時的頂點半徑。孔用外切、軸用內接，兩者才不會因多邊形化互穿。"""
    return r / math.cos(math.pi / n)


def hcircle(cx, cy, r, n=None):
    """孔的輪廓（外切多邊形）：ex()／extrude() 的 holes 一律用這個，不要用 circle()。"""
    n = nseg(r, n)
    return circle(cx, cy, outer(r, n), n)


def hole(p0, p1, r, n=None):
    """鑽孔刀具：外切於半徑 r 的圓柱。給 cut() 用。"""
    n = n or nseg(r)
    return cyl(p0, p1, outer(r, n), n)


def turned(p0, d, prof, n=None):
    """車削件：prof 為外輪廓 (軸向, 半徑) 由起點到終點；軸向由 p0 沿 d。"""
    pr = [(r, z) for z, r in prof]
    pts = [(0, pr[0][1])] + pr + [(0, pr[-1][1])]
    pts = [p for i, p in enumerate(pts) if i == 0 or p != pts[i - 1]]
    return revolve(pts, n).xf(basis(d), p0)


def ring(prof, p0, d, n=None):
    """封閉截面 (軸向, 半徑) 的環。"""
    return revolve([(r, z) for z, r in prof], n).xf(basis(d), p0)


def nut_ring(p, d, r, h, af, n=6):
    """套在半徑 r 的桿上的六角螺帽實體（實心，供與桿聯集）：底面中心 p、朝 d、高 h、對邊半寬 af。"""
    hr = af / math.cos(math.pi / n)
    B = basis(d)
    return extrude([(hr * math.cos(TAU * i / n), hr * math.sin(TAU * i / n)) for i in range(n)], 0, h, ch=.05 * hr).xf(B, p)


def sphere(c, r, n=24):
    m = n // 2
    return revolve([(r * math.sin(math.pi * i / m), -r * math.cos(math.pi * i / m))
                    for i in range(m + 1)], n).move(*c)


def sweep(path, sec, ref=None, closed=False, twist=None):
    """沿 3D 路徑掃掠截面 (a,b)。ref 為截面 a 軸的初始參考方向。"""
    P = np.array([np.asarray(p, float) for p in path])
    n = len(P)
    T = np.zeros_like(P)
    for i in range(n):
        if closed:
            T[i] = P[(i + 1) % n] - P[i - 1]
        else:
            a = P[i] - P[i - 1] if i else P[1] - P[0]
            b = P[i + 1] - P[i] if i < n - 1 else P[-1] - P[-2]
            T[i] = a / np.linalg.norm(a) + b / np.linalg.norm(b)
        T[i] /= np.linalg.norm(T[i])
    if ref is None:
        ref = (0, 0, 1) if abs(T[0][2]) < 0.9 else (1, 0, 0)
    x = np.asarray(ref, float) - T[0] * (np.asarray(ref, float) @ T[0])
    x /= np.linalg.norm(x)
    X = [x]
    for i in range(1, n):
        ax = np.cross(T[i - 1], T[i])
        s = np.linalg.norm(ax)
        x = X[-1]
        if s > 1e-12:
            x = rotm(ax / s, math.degrees(math.atan2(s, T[i - 1] @ T[i]))) @ x
        x = x - T[i] * (x @ T[i])
        X.append(x / np.linalg.norm(x))
    S = np.asarray(ccw(sec), float)
    k = len(S)
    v = []
    for i in range(n):
        xx = X[i]
        yy = np.cross(T[i], xx)
        if twist is not None:
            a = twist[i]
            xx, yy = xx * math.cos(a) + yy * math.sin(a), yy * math.cos(a) - xx * math.sin(a)
        v += [P[i] + xx * a + yy * b for a, b in S]
    f = []
    for i in range(n if closed else n - 1):
        j = (i + 1) % n
        for q in range(k):
            r = (q + 1) % k
            f.append((i * k + q, i * k + r, j * k + r, j * k + q))
    if not closed:
        f.append(tuple(range(k))[::-1])
        f.append(tuple((n - 1) * k + q for q in range(k)))
    return Mesh(v, f)


def rod(path, r, bend=0.0, n=16):
    """圓桿：折線路徑加彎角半徑。"""
    p = fillet_path(path, bend) if bend else path
    return sweep(p, circle(0, 0, r, n))


def strap(path, w, t, bend=0.0, ref=None):
    """扁鋼：寬 w（ref 方向）、厚 t。"""
    p = fillet_path(path, bend) if bend else path
    return sweep(p, rect(-w / 2, -t / 2, w / 2, t / 2), ref)


def spring_open(c, axis, back, r, ends, k, reach, fix=0.0):
    """彈性夾撐開後的形狀（給 asm.snap）：圓弧部分的曲率均勻變成 1/k，弧長不變，固定點不動，弧端以外的直臂跟著轉。

    c：圓弧中心；axis：夾住的管軸；back：中心指向夾圈正背面（開口的對面）的方向；r：板厚中面的半徑；
    ends：由正背面往 (axis × back) 側、往另一側的弧張角（弧度），加上直臂後不可超過 π；
    reach：離中面多遠以內才算夾圈（其他部分不動）；fix：固定點離正背面的角度（往 axis × back 側為正）。
    """
    c, T = np.asarray(c, float), np.asarray(axis, float) / np.linalg.norm(axis)
    e1 = np.asarray(back, float) - T * float(np.dot(back, T))
    e1 = e1 / np.linalg.norm(e1)
    e2 = np.cross(T, e1)
    R = r * k

    def fn(w):
        q = np.asarray(w, float) - c
        x, y = q @ e1, q @ e2
        sg = np.where(y >= 0, 1.0, -1.0)
        end = np.where(y >= 0, ends[0], ends[1])
        y = np.abs(y)
        a = np.arctan2(y, x)
        ce, se = np.cos(end), np.sin(end)
        arm = a > end                                           # 直臂：沿弧端切線的長度與離中面的距離
        s = np.where(arm, r * end + (x - r * ce) * -se + (y - r * se) * ce, r * a)
        n = np.where(arm, (x - r * ce) * ce + (y - r * se) * se, np.hypot(x, y) - r)
        t = np.minimum(s, r * end) / R
        more = np.maximum(s - r * end, 0.0)
        nx = (r - R) + (R + n) * np.cos(t) - np.sin(t) * more
        ny = ((R + n) * np.sin(t) + np.cos(t) * more) * sg
        if fix:                                                 # 整個夾圈再剛性轉回去，讓固定點的位置與方向不變
            f0, d = fix / k, fix - fix / k
            x0, y0 = nx - ((r - R) + R * math.cos(f0)), ny - R * math.sin(f0)
            nx = r * math.cos(fix) + x0 * math.cos(d) - y0 * math.sin(d)
            ny = r * math.sin(fix) + x0 * math.sin(d) + y0 * math.cos(d)
        new = c + np.outer(nx, e1) + np.outer(ny, e2) + np.outer(q @ T, T)
        return np.where((np.abs(n) <= reach)[:, None], new, np.asarray(w, float))
    return fn


WSEG = 7                # 彈簧線材截面的點數（asm.spring 依這個數把頂點分成一圈一圈）


def helix_spring(L, D, d, n, ends="closed", seg=14, wseg=WSEG):
    """沿 +Z 的線圈彈簧，總長 L（含端部），平均直徑 D，線徑 d，有效圈 n。

    ends：closed＝壓縮彈簧並圈端；hook＝拉伸彈簧，兩端為半圓鉤，L 為兩鉤內側中心距；
    hook+長度＝近端半圓鉤，遠端是這麼長的直腳加穿過孔的直角鉤；hook+遠腳+近腳＝近端半圓鉤後面也先走一段直腳，再起圈。
    頂點數只跟 n、ends 有關，因此不同 L 可互為 shape key。
    """
    pts = []
    R = D / 2
    if ends == "closed":
        tot = n + 2.0
        k = int(round(tot * seg))
        for i in range(k + 1):
            t = i / k * tot
            if t < 1:
                z = d / 2 + d * t * 1.02
            elif t > tot - 1:
                z = L - d / 2 - d * (tot - t) * 1.02
            else:
                z0, z1 = d / 2 + d * 1.02, L - d / 2 - d * 1.02
                z = z0 + (z1 - z0) * (t - 1) / (tot - 2)
            a = TAU * t
            pts.append((R * math.cos(a), R * math.sin(a), z))
        # 首尾圈磨平的效果以端點內縮表示
    else:
        leg, near = ([float(q) for q in ends.split("+")[1:]] + [0.0, 0.0])[:2]
        body = L - D - leg - near  # 兩端鉤各佔 R
        k = int(round(n * seg))
        hook = 8
        lo = [(-R * math.cos(math.pi * (0.15 + 0.85 * i / hook)), 0.0,
               R - R * math.sin(math.pi * (0.15 + 0.85 * i / hook))) for i in range(hook)]
        hi = [(R * math.cos(math.pi * 0.85 * i / hook), 0.0,
               L - R + R * math.sin(math.pi * 0.85 * i / hook)) for i in range(1, hook + 1)]
        if near:
            lo.append((R, 0.0, R))
        if leg:                             # 遠端是直腳加直角鉤：沿 +X 側（比線圈外 .9d）伸到 L，再橫著往 −X 穿過去（截面數與半圓鉤相同）
            q, z0, z1, x1 = 1.2 * d, L - R - leg, L, R + .9 * d
            hi = [(R + (x1 - R) * min(1.0, 1.5 * f), 0.0, z0 + (z1 - q - z0) * f) for f in (.33, .67, 1.0)] + \
                 [(x1 - q + q * math.cos(a), 0.0, z1 - q + q * math.sin(a)) for a in (math.pi / 6, math.pi / 3, math.pi / 2)] + [(0.0, 0.0, z1), (-x1, 0.0, z1)]
        mid = []
        for i in range(k + 1):
            t = i / k
            a = TAU * n * t
            mid.append((R * math.cos(a), R * math.sin(a), R + near + body * t))
        pts = lo + mid + hi
    return sweep(pts, circle(0, 0, d / 2, wseg), ref=(0, 0, 1) if ends != "closed" else None)


def spring_unhook(a, b, D, k=1.0, deg=60.0):
    """拉伸彈簧拆裝時的形狀（給 asm.snap）：兩端的鉤撥開 deg 度，各繞著接第一圈的那一點往外轉（a、b 為兩端鉤心，D 平均直徑）。

    k：脫鉤後彈簧縮回的長度比（往中點縮；自由長比裝上時短）。
    """
    a, b = np.asarray(a, float), np.asarray(b, float)
    B, R, Ls = basis(b - a), D / 2, float(np.linalg.norm(b - a))
    c, s = math.cos(math.radians(deg)), math.sin(math.radians(deg))

    def fn(v):
        q = (np.asarray(v, float) - a) @ B
        for z0, n, m in ((R, s, slice(None, 8 * WSEG)), (Ls - R, -s, slice(-8 * WSEG, None))):      # 兩端各 8 個截面是鉤（helix_spring）
            x, z = q[m, 0] - R, q[m, 2] - z0
            q[m, 0], q[m, 2] = R + x * c - z * n, z0 + x * n + z * c
        q[:, 2] = Ls / 2 + (q[:, 2] - Ls / 2) * k
        return q @ B.T + a
    return fn


# ── 齒輪 ─────────────────────────────────────────────────────
def inv(a):
    return math.tan(a) - a


def gear_profile(T, dp, shift=0.0, backlash=0.0, pa=20.0, add=1.0, ded=1.25, k=5, rot=0.0, keep=None):
    """漸開線正齒輪外輪廓。齒 0 的中心在角度 rot。keep：要保留的齒編號集合（其餘留在根圓）。"""
    a = math.radians(pa)
    rp = T / dp / 2
    rb = rp * math.cos(a)
    ra = rp + (add + shift) / dp
    rr = rp - (ded - shift) / dp
    half = (math.pi / 2 + 2 * shift * math.tan(a)) / T - backlash / 2 / rp
    pts = []
    r0 = max(rb, rr + 0.02 / dp)
    rs = [r0 + (ra - r0) * (i / k) ** 0.8 for i in range(k + 1)]
    rs = [r for r in rs]

    def th(r):
        c = min(1.0, rb / r)
        return half + inv(a) - inv(math.acos(c))
    # 齒頂過尖時降低齒頂
    while th(rs[-1]) < 0.12 / T:
        ra -= 0.02 / dp
        rs = [r0 + (ra - r0) * (i / k) ** 0.8 for i in range(k + 1)]
    pitch = TAU / T
    for i in range(T):
        c = rot + i * pitch
        if keep is not None and i not in keep:
            for j in range(4):
                b = c - pitch / 2 + pitch * j / 4
                pts.append((rr * math.cos(b), rr * math.sin(b)))
            continue
        base = th(rs[0])
        root = min(pitch / 2 * 0.98, base + 0.25 * (pitch / 2 - base))
        pts.append((rr * math.cos(c - pitch / 2), rr * math.sin(c - pitch / 2)))
        pts.append((rr * math.cos(c - root), rr * math.sin(c - root)))
        for r in rs:
            t = th(r)
            pts.append((r * math.cos(c - t), r * math.sin(c - t)))
        for r in rs[::-1]:
            t = th(r)
            pts.append((r * math.cos(c + t), r * math.sin(c + t)))
        pts.append((rr * math.cos(c + root), rr * math.sin(c + root)))
    return pts


def bevel_teeth(T, dp, delta, face, backlash=0.008, pa=20.0, k=4, add=1.0, ded=1.2, teeth=None):
    """直齒傘齒輪齒冠（Tredgold 近似），頂錐頂點在原點、軸沿 +Z（齒輪朝原點變小）。

    delta 為節錐角（度），face 為齒面寬；回傳每齒為獨立封閉塊加上根錐環體的外輪廓資料：
    (大端輪廓點, 小端比例)。輪廓點為 3D。
    """
    d = math.radians(delta)
    rp = T / dp / 2
    A0 = rp / math.sin(d)
    Tv = T / math.cos(d)
    a = math.radians(pa)
    rv = Tv / dp / 2
    rb = rv * math.cos(a)
    ra, rr = rv + add / dp, rv - ded / dp
    half = math.pi / 2 / Tv - backlash / 2 / rv
    r0 = max(rb, rr + 0.02 / dp)
    rs = [r0 + (ra - r0) * i / k for i in range(k + 1)]

    def th(r):
        return half + inv(a) - inv(math.acos(min(1.0, rb / r)))
    pitch = TAU / Tv
    prof = [(rr, -pitch / 2), (rr, -min(pitch / 2 * .96, th(rs[0]) * 1.12))]
    prof += [(r, -th(r)) for r in rs] + [(r, th(r)) for r in rs[::-1]]
    prof += [(rr, min(pitch / 2 * .96, th(rs[0]) * 1.12))]
    pts = []
    for i in (range(T) if teeth is None else teeth):
        for r, t in prof:
            ang = i * TAU / T + t / math.cos(d)
            # 背錐上的點：離節點沿背錐母線的距離 (r - rv)
            R = rp + (r - rv) * math.cos(d)
            z = A0 * math.cos(d) - (r - rv) * math.sin(d)
            pts.append((R * math.cos(ang), R * math.sin(ang), z))
    return np.array(pts), (A0 - face) / A0, len(prof)


def loft(rings, cap0=True, cap1=True):
    """同點數的封閉環列放樣。"""
    k = len(rings[0])
    v = np.vstack(rings)
    f = []
    for i in range(len(rings) - 1):
        for q in range(k):
            r = (q + 1) % k
            f.append((i * k + q, i * k + r, (i + 1) * k + r, (i + 1) * k + q))
    if cap0:
        f.append(tuple(range(k))[::-1])
    if cap1:
        f.append(tuple((len(rings) - 1) * k + q for q in range(k)))
    m = Mesh(v, f)
    return m if not (cap0 and cap1) or signed_volume(m) > 0 else m.flip()


def grid_surface(fn, nu, nv, closed_u=True):
    """fn(i,j)->xyz；u 向可封閉。回傳 (v, f) 不含端蓋。"""
    v = [fn(i, j) for j in range(nv) for i in range(nu)]
    f = []
    for j in range(nv - 1):
        for i in range(nu if closed_u else nu - 1):
            a, b = j * nu + i, j * nu + (i + 1) % nu
            f.append((a, b, b + nu, a + nu))
    return v, f


# ── 檢查與整理 ───────────────────────────────────────────────
def signed_volume(m):
    s = 0.0
    v = m.v
    for p in m.f:
        a = v[p[0]]
        for i in range(1, len(p) - 1):
            s += float(np.dot(a, np.cross(v[p[i]], v[p[i + 1]])))
    return s / 6


def edge_defects(m):
    """回傳 (非封閉邊數, 方向不一致邊數)。"""
    d = {}
    for p in m.f:
        for i in range(len(p)):
            e = (p[i - 1], p[i])
            d[e] = d.get(e, 0) + 1
    bad = sum(1 for (a, b), n in d.items() if n != 1 or d.get((b, a), 0) != 1)
    return bad


def weld(m, tol=1e-6):
    """合併重合頂點並移除退化面。"""
    if not len(m.v):
        return m
    key = np.round(m.v / tol).astype(np.int64)
    uniq, first, inv_ = np.unique(key, axis=0, return_index=True, return_inverse=True)
    inv_ = inv_.reshape(-1)
    order = np.argsort(first)
    rank = np.empty_like(order)
    rank[order] = np.arange(len(order))
    f, mm = [], []
    for p, k in zip(m.f, m.m):
        q = [int(rank[inv_[i]]) for i in p]
        q = [x for t, x in enumerate(q) if x != q[t - 1]]
        if len(q) > 2 and len(set(q)) == len(q):
            f.append(tuple(q))
            mm.append(k)
    return Mesh(m.v[first[order]], f, mm)


def mesh_hash(m, nd=6):
    h = hashlib.sha256()
    h.update(np.round(m.v + 0.0, nd).astype("<f8").tobytes())
    h.update(np.array([len(p) for p in m.f], "<i4").tobytes())
    h.update(np.array([i for p in m.f for i in p], "<i4").tobytes())
    h.update(np.array(m.m, "<i4").tobytes())
    return h.hexdigest()


# ── bpy 相關 ─────────────────────────────────────────────────
def to_bmesh_data(m, name="tmp", scale=1.0):
    import bpy
    me = bpy.data.meshes.new(name)
    me.from_pydata((m.v * scale).tolist(), [], [list(p) for p in m.f])
    if len(m.f):
        me.polygons.foreach_set("material_index", np.array(m.m, np.int32))
    me.update()
    return me


def from_bmesh_data(me, scale=1.0):
    n = len(me.vertices)
    co = np.empty(n * 3)
    me.vertices.foreach_get("co", co)
    nl = len(me.loops)
    li = np.empty(nl, np.int32)
    me.loops.foreach_get("vertex_index", li)
    np_ = len(me.polygons)
    st, ct, mi = (np.empty(np_, np.int32) for _ in range(3))
    me.polygons.foreach_get("loop_start", st)
    me.polygons.foreach_get("loop_total", ct)
    me.polygons.foreach_get("material_index", mi)
    return Mesh(co.reshape(-1, 3) * scale, [tuple(li[s:s + c]) for s, c in zip(st, ct)], mi.tolist())


def _eval_modifiers(m, mods):
    import bpy
    me = to_bmesh_data(m)
    ob = bpy.data.objects.new("tmp", me)
    sc = bpy.context.scene
    sc.collection.objects.link(ob)
    extra = []
    for kind, kw in mods:
        md = ob.modifiers.new("m", kind)
        for k, val in kw.items():
            if isinstance(val, Mesh):
                tm = to_bmesh_data(val, "tool")
                val = bpy.data.objects.new("tool", tm)
                sc.collection.objects.link(val)
                extra.append(val)
            setattr(md, k, val)
    dg = bpy.context.evaluated_depsgraph_get()
    ev = ob.evaluated_get(dg)
    em = ev.to_mesh()
    out = from_bmesh_data(em)
    ev.to_mesh_clear()
    for o in [ob] + extra:
        d = o.data
        bpy.data.objects.remove(o)
        bpy.data.meshes.remove(d)
    return out


def _overlap(a, b, pad=1e-4):
    (a0, a1), (b0, b1) = a.bbox(), b.bbox()
    return bool(np.all(a0 - pad <= b1) and np.all(b0 - pad <= a1))


def _groups(tools):
    """把彼此包圍盒不重疊的刀具併成同一批，重疊的分到不同批。"""
    batches = []
    for t in tools:
        for b in batches:
            if not any(_overlap(t, x) for x in b):
                b.append(t)
                break
        else:
            batches.append([t])
    return [sum(b[1:], b[0]) if len(b) > 1 else b[0] for b in batches]


def boolean(base, tools, op="DIFFERENCE", solver="MANIFOLD"):
    tools = [t for t in tools if op == "UNION" or _overlap(base, t)]
    if not tools:
        return base
    mods = [("BOOLEAN", dict(operation=op, solver=solver, object=t)) for t in _groups(tools)]
    out = weld(_eval_modifiers(base, mods), 1e-6)
    return out


def cut(base, *tools):
    return boolean(base, list(tools), "DIFFERENCE")


def union(*ms):
    ms = list(ms)
    return boolean(ms[0], ms[1:], "UNION") if len(ms) > 1 else ms[0]


def common(a, b):
    return boolean(a, [b], "INTERSECT")


def bevel_convex(m, width, angle=30.0, segments=1):
    """只對凸邊倒角（只削掉材料，不會增加材料）。失敗或破面時回傳原網格。"""
    import bmesh
    import bpy
    me = to_bmesh_data(m)
    bm = bmesh.new()
    bm.from_mesh(me)
    lay = bm.edges.layers.float.get("bevel_weight_edge") or bm.edges.layers.float.new("bevel_weight_edge")
    lim = math.radians(angle)
    cnt = 0
    for e in bm.edges:
        if len(e.link_faces) == 2 and e.is_convex and e.calc_face_angle(0) > lim:
            e[lay] = 1.0
            cnt += 1
    bm.to_mesh(me)
    bm.free()
    if not cnt:
        bpy.data.meshes.remove(me)
        return m
    ob = bpy.data.objects.new("tmp", me)
    bpy.context.scene.collection.objects.link(ob)
    md = ob.modifiers.new("b", "BEVEL")
    md.limit_method = "WEIGHT"
    md.width = width
    md.segments = segments
    md.use_clamp_overlap = True
    md.loop_slide = False
    md.miter_outer = "MITER_ARC" if segments > 1 else "MITER_SHARP"
    dg = bpy.context.evaluated_depsgraph_get()
    ev = ob.evaluated_get(dg)
    em = ev.to_mesh()
    out = weld(from_bmesh_data(em), 1e-6)
    ev.to_mesh_clear()
    bpy.data.objects.remove(ob)
    bpy.data.meshes.remove(me)
    if edge_defects(out) or not (0.5 * signed_volume(m) < signed_volume(out) <= signed_volume(m) * 1.0001 + 1e-9):
        return m
    return out


def _sdf_group(voxel, fillet, round_, adaptivity):
    """幾何節點：網格 → SDF → 閉運算（凹角長出 fillet 圓角）→ 開運算（凸角磨成 round_）→ 網格。"""
    import bpy
    name = f"casting_{voxel:.4f}_{fillet:.4f}_{round_:.4f}_{adaptivity:.4f}"
    ng = bpy.data.node_groups.get(name)
    if ng:
        return ng
    ng = bpy.data.node_groups.new(name, "GeometryNodeTree")
    ng.interface.new_socket("Geometry", in_out="INPUT", socket_type="NodeSocketGeometry")
    ng.interface.new_socket("Geometry", in_out="OUTPUT", socket_type="NodeSocketGeometry")
    N, L = ng.nodes, ng.links
    a, b = N.new("NodeGroupInput"), N.new("NodeGroupOutput")
    s = N.new("GeometryNodeMeshToSDFGrid")
    s.inputs["Voxel Size"].default_value = voxel
    s.inputs["Band Width"].default_value = 3
    L.new(a.outputs[0], s.inputs["Mesh"])
    g_ = s.outputs[0]
    for d in (fillet, -fillet - round_, round_):
        if abs(d) < 1e-9:
            continue
        o = N.new("GeometryNodeSDFGridOffset")
        o.inputs["Distance"].default_value = d
        L.new(g_, o.inputs[0])
        g_ = o.outputs[0]
    m = N.new("GeometryNodeGridToMesh")
    m.inputs["Threshold"].default_value = 0.0
    m.inputs["Adaptivity"].default_value = adaptivity
    L.new(g_, m.inputs[0])
    L.new(m.outputs[0], b.inputs[0])
    return ng


# 網格快取；從頭重建的檢查（checks/py_rebuild.py）用 LINOTYPE_CACHE 指到空的資料夾
CACHE = os.environ.get("LINOTYPE_CACHE") or os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "build", "cache")


def cached(tag, meshes, fn):
    """以輸入網格與 tag 的雜湊為檔名存取結果；寫入為原子操作，可多個行程共用。"""
    h = hashlib.sha256(tag.encode())
    for m in meshes:
        h.update(mesh_hash(m).encode())
    path = os.path.join(CACHE, h.hexdigest() + ".npz")
    if os.path.exists(path):
        z = np.load(path)
        ct = np.concatenate([[0], np.cumsum(z["n"])]).tolist()
        idx = z["i"].tolist()                       # 先整批取出；NpzFile 每次索引都會重新解壓
        return Mesh(z["v"], [tuple(idx[a:b]) for a, b in zip(ct[:-1], ct[1:])], z["m"].tolist())
    m = fn()
    os.makedirs(CACHE, exist_ok=True)
    tmp = f"{path}.{os.getpid()}.npz"
    np.savez_compressed(tmp, v=m.v, n=[len(p) for p in m.f], i=[i for p in m.f for i in p], m=m.m)
    os.replace(tmp, path)
    return m


def _centers(m, k=12000):
    f = m.f[::max(1, len(m.f) // k)]
    return np.array([m.v[list(q)].mean(0) for q in f])


def deviation(a, b):
    """兩個網格的外形偏差：雙向取面心到對方表面的距離（合併成一個陣列）。"""
    from mathutils.bvhtree import BVHTree
    ta, tb = (BVHTree.FromPolygons(q.v.tolist(), q.f) for q in (a, b))
    return np.array([tb.find_nearest(p)[3] for p in _centers(a).tolist()] + [ta.find_nearest(p)[3] for p in _centers(b).tolist()])


def reduce(m, tol=0.008, most=16000):
    """二次誤差收縮減面：取 95 % 的偏差不超過 tol 的最少點數，最多 most 點。平面幾乎不留點，圓角才留。"""
    for n in [k for k in (1500, 3000, 6000, 10000, 16000, 26000, 40000) if k < most] + [most]:
        if n >= len(m.v):
            return m
        d = weld(_eval_modifiers(m, [("DECIMATE", dict(decimate_type="COLLAPSE", ratio=n / len(m.v), use_collapse_triangulate=True))]), 1e-6)
        if n == most or not edge_defects(d) and np.quantile(deviation(m, d), .95) <= tol:
            return d


def casting(*ms, fillet=0.35, round_=0.10, voxel=0.10, adaptivity=0.03, fine=False):
    """鑄件外形：先聯集，再用有號距離場長出鑄造圓角。

    凹角圓角半徑 fillet、凸角 round_；需要準確的加工面（軸孔、座面）一律在這之後用 cut() 切。
    距離場的實際體素是 voxel 的 .45 倍（圓角才不會起伏），再用 reduce() 減面，95 % 的偏差 ≤ .2 mm。
    fine：大型鑄件用，偏差 ≤ .1 mm、最多六萬點（給整數就是點數上限）；一萬六千點攤在整座底座上，圓角的反光會起波浪。
    """
    def run():
        m = union(*ms)
        out = weld(_eval_modifiers(m, [("NODES", dict(node_group=_sdf_group(max(.03, voxel * .45), fillet, round_, adaptivity)))]), 1e-6)
        out = reduce(out.flip() if signed_volume(out) < 0 else out, *((.004, 60000 if fine is True else fine) if fine else ()))
        return out.flip() if signed_volume(out) < 0 else out
    return cached(f"cast3 {voxel} {fillet} {round_} {adaptivity}{'' if not fine else ' fine' if fine is True else f' fine{fine}'}", ms, run)


_FONT_CACHE = {}


def text_mesh(s, size, depth, font=None, res=3):
    """文字實體：底面在 z=0、頂面 z=depth，基線在 y=0，左緣 x=0。"""
    import bpy
    key = (s, size, depth, font, res)
    if key in _FONT_CACHE:
        return _FONT_CACHE[key].copy()
    cu = bpy.data.curves.new("txt", "FONT")
    cu.body = s
    cu.size = size
    cu.extrude = depth / 2
    cu.resolution_u = res
    cu.fill_mode = "BOTH"
    if font:
        cu.font = bpy.data.fonts.load(font, check_existing=True)
    ob = bpy.data.objects.new("txt", cu)
    bpy.context.scene.collection.objects.link(ob)
    dg = bpy.context.evaluated_depsgraph_get()
    ev = ob.evaluated_get(dg)
    me = ev.to_mesh()
    m = from_bmesh_data(me)
    ev.to_mesh_clear()
    bpy.data.objects.remove(ob)
    bpy.data.curves.remove(cu)
    m = weld(m, 2e-6)
    if len(m.v):
        m = m.move(-m.v[:, 0].min(), 0, depth / 2)
    m.m = [0] * len(m.f)
    _FONT_CACHE[key] = m
    return m.copy()
