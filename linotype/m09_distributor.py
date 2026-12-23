"""09 分類機構：分類器梁與七層齒軌、三支分類螺桿、齒輪與離合器、分類箱與抬升、推桿、槽道入口。

字模的動作（path.dist_pose）先定案，這裡的每個推面、軌面、齒肋都照同一組參數放：
- 齒肋由 matrix.rail_spans() 產生：齒被軌肋托住時字模才掛得住，肋切斷處字模才落得下去。
- 三支螺桿的牙推面在耳的接觸區與字模耳左面相距 CLR；螺桿由 drive 驅動，相位見 _screw_mesh()。
決定與尺寸依據見 docs/modules/09.md。

座標：分類器整組是剛性的一群，本檔的數字都寫在「設計座標」——基準點為分類箱軌肩、字模中心面、掛在梁上的字模底，
設計值 (8.10, 12.60, 71.70)。_Local 把它們平移到 params.py 目前的 (X_SHOULDER, Y_DIST, Z_DIST)，因此中央座標整群移動時
這裡不必改。params／path／kin 給的世界座標要先減掉 S（函式 dx、dyz）；跨到別群的零件（掛臂、長桿、皮帶）用 A.raw 與對方的常數。
"""
import math
from functools import lru_cache

import numpy as np

from . import demo, geom as g, kin as K, m11_frame as FR, matrix as M, params as P, path as W

XS, Y0, ZH = 8.10, 12.60, 71.70                 # 設計座標的基準點：軌肩、字模中心面、掛在梁上的字模底
S = np.array([P.X_SHOULDER - XS, P.Y_DIST - Y0, P.Z_DIST - ZH])


def dx(x):
    """世界 X → 設計座標。"""
    return x - S[0]


def dyz(p):
    """世界 (Y, Z) → 設計座標。"""
    return (p[0] - S[1], p[1] - S[2])


class _Local:
    """Asm 的薄殼：座標參數一律由設計座標平移到世界座標，其餘方法照舊。raw 為原本的 Asm（世界座標）。"""

    def __init__(self, A):
        self.raw = A

    def __getattr__(self, k):
        return getattr(self.raw, k)

    @staticmethod
    def _m(q):
        return [_Local._m(i) for i in q] if isinstance(q, (list, tuple)) else q.move(S)

    def add(self, part, mesh, at=(0, 0, 0), R=None, parent="", local=False, minus=(), **kw):
        return self.raw.add(part, mesh if local else self._m(mesh), np.asarray(at, float) + S, R, parent, local=local,
                            minus=self._m(list(minus)), **kw)

    def cut(self, item, *q):
        self.raw.cut(item, *self._m(q))

    def fuse(self, item, *q):
        self.raw.fuse(item, *self._m(q))

    def screw(self, part, d, L, p, n, *a, **kw):
        return self.raw.screw(part, d, L, np.asarray(p, float) + S, n, *a, **kw)

    def pin(self, part, d, p0, p1, *a, **kw):
        return self.raw.pin(part, d, np.asarray(p0, float) + S, np.asarray(p1, float) + S, *a, **kw)

    def spring(self, part, a, pa, b, pb, *q, **kw):
        return self.raw.spring(part, a, np.asarray(pa, float) + S, b, np.asarray(pb, float) + S, *q, **kw)

    def oil(self, item, p, n, **kw):
        self.raw.oil(item, np.asarray(p, float) + S, n, **kw)

    def joint(self, a, b, p, name=""):
        self.raw.joint(a, b, np.asarray(p, float) + S, name)


ZB = ZH - (P.Z_DIST - P.Z_BOX)                  # 分類箱內的字模底
YF, YR = Y0 - P.SCREW_DY, Y0 + P.SCREW_DY       # 前、後螺桿軸 Y
UP, LO, BK = (YF, P.SCREW_UP_Z - S[2]), (YF, P.SCREW_LO_Z - S[2]), (YR, P.SCREW_UP_Z - S[2])
CK = dyz(P.DIST_KNOB[1:])                       # 離合器軸 (Y, Z)
W_SCREW = 6.0 * P.RPM["dist_clutch"]            # 1440 度／秒

# ── X 向配置 ─────────────────────────────────────────────────────
X_BRL = (6.90, 7.45)            # 左軸承座
X_THR = (7.55, 32.30)           # 螺紋
X_BRR = (32.38, 32.88)          # 右軸承座
X_BIG = (32.94, 33.30)          # 大齒輪 G-50（前上、後）
X_GUP = (33.36, 33.64)          # 前上小齒輪 G-48
X_GLO = (33.70, 33.98)          # 前下齒輪 G-1524
X_GCL = (33.36, 33.98)          # 離合器軸齒輪 G-36（長，同時咬上下兩個）
X_ASP = 34.10                   # 小拉簧 31 所在平面
X_RING = (34.25, 34.43)         # 螺旋自動停止環；螺桿端再出頭 .02，與皮帶輪左面（XB + X_PUL[0]）留 .10
X_CBL = (34.04, 34.36)          # 離合器軸的左軸承
X_CBR = (37.35, 38.41)          # 離合器軸座
X_KNOB = (39.11, 39.86)         # 滾花輪
X_BEAM_R = 38.46                # 梁右端
X_BAR = (dx(W.BAR_X0), 32.20)   # 分類器梁齒軌
Z_BEAM = 74.70                  # 梁底面（齒軌嵌在梁底的槽內）
Z_SLOT = 75.55                  # 槽頂
BEAM_Y = (11.75, 13.45)         # 梁下翼
RJ, RJR = 0.25, 0.22            # 軸頸半徑：軸承處、齒輪處
CLR = 0.003                     # 牙推面與字模耳的間隙
T_BIG, T_SMALL = 26, 20         # 齒數 C（C51 p.308–311 照片約 24–28；中心距 1.58、1.0685 定徑節）


# 梁腹板的四個長圓孔 X 與上下緣 Z（設計座標，跟著分類器走）。博物館三張照片交會：腹板在世界 Y ≈ 6.4–6.8，孔下緣世界 Z 75.50、高約 .8；
# 同一組相機解出的上螺桿軸與常數差 Y ≤ .5、Z ≤ .1。B
SLOTS, SLOT_Z = ((10.25, 14.26), (15.52, 19.80), (20.98, 25.30), (26.42, 30.40)), (ZH + 4.80, ZH + 5.60)


def _yz(poly, x0, x1, **kw):
    return g.ex("x", poly, x0, x1, **kw)


def _bearing_x(A, x0, x1, p, parent, yo):
    """沿 X 的銅套：內徑＝軸頸 + .002。油孔由托架在 Y＝yo 的外面鑽到軸頸（潤滑手冊 132、137：每支螺桿兩端各一個）。"""
    it = A.add("DI_ScrewBearing", g.cyl((x0, *p), (x1, *p), .345, 40, ch=.015, bore=RJ + .002), ((x0 + x1) / 2, *p), parent=parent,
               bevel=0, bearing=1)
    A.cut(parent, g.hole((x0 - .5, *p), (x1 + .5, *p), .346, 40))
    xm = (x0 + x1) / 2
    A.oil(parent, (xm, yo, p[1]), (0, math.copysign(1, yo - p[0]), 0), depth=.30)
    A.cut(it, g.hole((xm, yo, p[1]), (xm, p[0], p[1]), .0625, 16))
    return it


# ── 梁、軸承座、齒軌 ─────────────────────────────────────────────
def _beam(A):
    """有肋的鑄鐵梁：下塊（嵌齒軌）、上下兩道圓緣、中間開四個長圓孔的腹板；兩個凸台往前頂到拱架上梁背面。"""
    xr = X_BEAM_R
    ya = P.ARCH_BACK - S[1]
    z0, z1 = SLOT_Z
    web = [(3.95, 75.3), (xr, 75.3), (xr, 76.35), (37.2, 76.75), (34.8, 77.75), (33.6, 78.10), (7.7, 78.10), (6.6, 77.7), (5.0, 76.75), (3.95, 76.55)]
    s = [g.box(3.95, 34.55, *BEAM_Y, Z_BEAM - .05, 75.68), g.box(34.4, xr, *BEAM_Y, 75.02, 75.75),
         g.ex("y", web, 12.36, 12.90),
         _yz(g.rrect(11.62, 75.66, 13.58, z0 - .02, .40), 3.95, 34.6), _yz(g.rrect(11.72, z1 + .02, 13.48, 78.15, .40), 7.9, 33.4)]
    bx, bz = (dx(x) for x in FR.BEAM_BOLT_X), FR.BEAM_BOLT_Z - S[2]
    s += [g.cyl((x, ya, bz), (x, 12.6, bz), .64, 40) for x in bx]
    holes = [g.ex("y", g.hull_circles([(a + (z1 - z0) / 2, (z0 + z1) / 2, (z1 - z0) / 2), (b - (z1 - z0) / 2, (z0 + z1) / 2, (z1 - z0) / 2)]), 12.30, 12.96)
             for a, b in SLOTS]
    it = A.add("DI_Beam", s, at=(20.0, Y0, Z_BEAM), minus=holes, cast=dict(fillet=.16, round_=.06, voxel=.10))
    A.cut(it, g.box(3, 34.50, 10, 15, 74.2, Z_BEAM), g.box(34.45, 41, 10, 15, 74.2, 75.00), g.box(3, 40, 10.7, BEAM_Y[0], 74.4, 75.72),
          g.box(3, 40.5, Y0 - .182, Y0 + .182, 74.2, Z_SLOT), g.box(3, 3.95, 10, 15, 74, 78), g.box(3, 40, ya - .5, ya, 75, 79))
    for x in FR.BEAM_BOLT_X:                            # EP5 步驟 40：兩支 5/8 吋六角螺栓；由拱架前面的凸台鎖進梁
        A.raw.screw("DI_Screw", .625, P.ARCH_BACK - FR.BEAM_BOSS_Y + 1.06, (x, FR.BEAM_BOSS_Y, FR.BEAM_BOLT_Z), (0, 1, 0), "hex", through=["FR_Arch"], into=it, parent=it)
    return it


def _bars(A):
    """七層分類軌，三段。截面、齒肋位置都由 matrix.py 產生。"""
    spans = {k: [(dx(a), dx(b)) for a, b in v] for k, v in M.rail_spans(*(x + S[0] for x in X_BAR)).items()}
    cuts = [X_BAR[0], dx(M.drop_x(29)) + .06, dx(M.drop_x(60)) + .06, X_BAR[1]]
    core = [(y + Y0, z + ZH) for y, z in M.rail_core(top=Z_SLOT - .003 - ZH, web=.180)]
    for i in range(3):
        a, b = cuts[i] + (.001 if i else 0), cuts[i + 1] - (.001 if i < 2 else 0)
        m = _yz(core, a, b)
        ribs = []
        for k, ss in spans.items():
            for q, r in ss:
                q, r = max(q, a), min(r, b)
                if r - q > 1e-4:
                    for sd in (1, -1):
                        ribs.append(_yz([(y + Y0, z + ZH) for y, z in M.rail_rib(k, sd)], q, r))
        it = A.add("DI_Bar", g.union(m, *ribs), ((a + b) / 2, Y0, ZH + P.MAT_H), bevel=0)
        for u in (.12, .5, .88):
            x = a + (b - a) * u
            A.fuse("DI_Beam", g.cyl((x, 13.3, 75.16), (x, 13.92, 75.16), .36, 28))       # 梁背面的螺絲凸座
            A.screw("DI_BarScrew", .375, 2.25, (x, BEAM_Y[0], 75.16), (0, 1, 0), "hex", through=["DI_Beam", it.name], parent="DI_Beam")


def _bracket_l(A):
    a, b = X_BRL
    leg = g.fillet([(11.30, 71.36), (12.24, 71.36), (12.24, 74.70), (11.30, 74.70)], [.3, .02, .02, .1])
    rear = g.fillet([(12.96, 72.45), (13.90, 72.45), (13.90, 74.70), (12.96, 74.70)], [.02, .3, .1, .02])
    s = [_yz(leg, a, b), _yz(rear, a, b), g.box(a, 8.62, 11.32, 13.90, 74.18, 74.74), g.box(3.92, a + .2, 13.42, 13.90, 74.10, 74.74),
         g.box(3.92, 4.36, 13.42, 14.20, 73.35, 74.74)]     # 左端耳：給 RE_SEUpperGuide 的安裝面（介面表 27）
    it = A.add("DI_BracketL", s, at=((a + b) / 2, *UP), cast=dict(fillet=.12, round_=.05, voxel=.06, adaptivity=.02))
    A.cut(it, g.box(3, 9, 10, 15, Z_BEAM, 75.4), g.box(3, 3.95, 10, 15, 73, 75), g.box(4.33, a - .0, 13.0, 14.6, 73, 74.12),
          g.box(a - 1, b + .001, 12.20, 13.00, 71, 73.72), g.box(b, 9, 11, 14.2, 71, 74.20), g.box(a - 1, a, 10.9, 13.3, 71, 75), )
    for x, y in ((7.75, 11.98), (8.35, 13.22), (7.75, 13.22), (8.35, 11.98)):
        A.screw("DI_Screw", .3125, 1.05, (x, y, 74.20), (0, 0, 1), "hex", through=[it], into="DI_Beam")
    for p in (UP, LO, BK):
        _bearing_x(A, *X_BRL, p, it, 13.90 if p is BK else 11.30)


def _bracket_r(A):
    a, b = X_BRR
    o = g.fillet([(11.28, 71.34), (12.45, 71.34), (12.75, 72.40), (13.95, 72.40), (13.95, 74.74), (11.28, 74.74)], [.35, .35, .3, .4, .1, .1])
    s = [_yz(o, a, b), g.box(32.36, 34.38, 11.80, 13.40, 74.20, 74.74)]
    it = A.add("DI_BracketR", s, at=((a + b) / 2, *UP), cast=dict(fillet=.12, round_=.05, voxel=.07, adaptivity=.02))
    l0, l1 = X_CBL                                      # 離合器左軸承座由 _clutch 加在這一件上：切削面要讓開它
    A.cut(it, g.box(32, 36, 10, 15, Z_BEAM, 75.4), g.box(31, a, 10, 15, 71, 75), g.box(b, l0, 9, 15, 70, 74.22),
          g.box(l0 - .1, 36, 11.50, 15, 70, 74.22), g.box(l1, 36, 9, 11.79, 70, 75))
    for x in (33.20, 34.02):
        for y in (12.0, 13.2):
            A.screw("DI_Screw", .3125, 1.05, (x, y, 74.22), (0, 0, 1), "hex", through=[it], into="DI_Beam")
    for p in (UP, LO, BK):
        _bearing_x(A, *X_BRR, p, it, 13.95 if p is BK else 11.28)


# ── 螺桿與齒輪 ───────────────────────────────────────────────────
def _screw_mesh(axis, hand, relief, a_top, ends):
    """單頭方牙螺桿（drive＝0）。

    hand ＋1 右旋、−1 左旋；relief 為牙頂半徑少掉的量；a_top 為耳與牙接觸區中最靠前的角度（繞 +X，+Y 為 0），
    推面在那裡位於 FLANK0 − CLR + n·導程。ends：[(x0, x1, 半徑)…] 軸頸。
    """
    L, n = P.SCREW_LEAD, 24
    ro, ri = P.SCREW_OD / 2 - relief, P.SCREW_CORE / 2
    turns = (X_THR[1] - X_THR[0] - P.SCREW_LAND) / L
    # 推面 X(θ) = F + hand·L·(θ − a_top)/360 + k·L；由左端第一個完整牙開始
    F = dx(W.FLANK0) - CLR
    k0 = math.ceil((X_THR[0] + P.SCREW_LAND - F) / L - 1e-9)
    m = int(turns * n)
    rings = []
    for i in range(m + 1):
        x = F + k0 * L + L * i / n
        th = math.radians(a_top + hand * 360.0 * i / n)
        c, s = math.cos(th), math.sin(th)
        sec = [(x - P.SCREW_LAND, ri - .04), (x, ri - .04), (x, ro), (x - P.SCREW_LAND, ro)]
        rings.append([(xx, axis[0] + r * c, axis[1] + r * s) for xx, r in sec])
    ridge = g.loft(rings)
    if g.signed_volume(ridge) < 0:
        ridge = ridge.flip()
    # 心部外形一次車成，軸頸與牙底同一件
    prof = [(X_THR[0] - .08, 0), (X_THR[0] - .08, ri), (X_THR[1] + .08, ri), (X_THR[1] + .08, 0)]
    del prof
    pr = []
    for a, b, r in sorted(ends + [(X_THR[0] - .08, X_THR[1] + .08, ri)]):
        pr += [(a, r), (b, r)]
    core = g.turned((0, *axis), (1, 0, 0), pr, 48)
    return g.union(core, ridge)


def _gear(T, C, axis, x0, x1, rot, bore, backlash=.017):
    """齒數 T、中心距 C（等大兩輪）的正齒輪；rot 為第 0 齒的角度（度，繞 +X）。"""
    pr = g.gear_profile(T, T / C, backlash=backlash, rot=math.radians(rot))
    return _yz([(axis[0] + y, axis[1] + z) for y, z in pr], x0, x1, holes=[g.hcircle(*axis, bore)])


def _mate(a, th, T):
    """A 輪第 0 齒在角 a；B 輪在 A 的 th 方向嚙合時，B 第 0 齒的角度（等齒數）。"""
    p = 360.0 / T
    return (th + 180 + (th - a) + p / 2) % p


def _screws(A):
    e = math.degrees(math.asin(.04 / .5))               # 上耳頂低於上螺桿軸 .04 吋
    e2 = math.degrees(math.asin(.045 / .5))             # 下耳頂低於下螺桿軸 .045 吋
    l0, l1 = X_BRL[0] - .06, X_THR[0]
    r0, r1 = X_THR[1], X_BRR[1] + .03
    dat = [("DI_ScrewFrontUpper", UP, 1, -e, l0, X_RING[1] + .02, -1), ("DI_ScrewFrontLower", LO, 1, -e2, l0, X_RING[1] + .02, -1),
           ("DI_ScrewBack", BK, -1, 180 + e, 4.44, X_BIG[1] + .06, 1)]
    for name, ax, hand, top, xa, xb, sense in dat:
        ends = [(xa, l1 - .08, RJ), (r0 + .08, r1, RJ), (r1, xb, RJR)]
        relief = .0065 if ax is LO else 0.0         # 下螺桿牙頂略小：落下字模的上耳要從旁邊通過
        it = A.add(name, _screw_mesh(ax, hand, relief, top, ends), at=((X_BRL[0] + X_BRL[1]) / 2, *ax), bevel=0)
        A.drive(it, "rx", "drive", lambda t, s=sense: s * W_SCREW * t, [0, 1], extend=True)
        A.turn(it, (1, 0, 0))
    X = (1, 0, 0)
    C1, C2 = math.hypot(CK[0] - UP[0], CK[1] - UP[1]), BK[0] - UP[0]
    big = [A.add("DI_GearLarge", _gear(T_BIG, C2, ax, *X_BIG, rot, RJR + .001), at=(X_BIG[0], *ax), parent=par, bevel=0)
           for par, ax, rot in (("DI_ScrewFrontUpper", UP, 0.0), ("DI_ScrewBack", BK, _mate(0.0, 0.0, T_BIG)))]
    A.gear(big[0], big[1], T_BIG, T_BIG, C2 / 2, C2 / 2, X, X)
    ang = [math.degrees(math.atan2(q[1] - CK[1], q[0] - CK[0])) for q in (UP, LO)]
    gc = A.add("DI_ClutchGear", _gear(T_SMALL, C1, CK, *X_GCL, 0.0, RJ + .001), at=(X_GCL[0], *CK), parent="DI_ClutchShaft", bevel=0)
    gu = A.add("DI_GearUpper", _gear(T_SMALL, C1, UP, *X_GUP, _mate(0.0, ang[0], T_SMALL), RJR + .001), at=(X_GUP[0], *UP), bevel=0)
    gl = A.add("DI_GearLower", _gear(T_SMALL, C1, LO, *X_GLO, _mate(0.0, ang[1], T_SMALL), RJR + .002), at=(X_GLO[0], *LO), bevel=0)
    for q in (gu, gl):
        A.gear(gc, q, T_SMALL, T_SMALL, C1 / 2, C1 / 2, X, X)
    A.touch("DI_ClutchGear", "DI_GearUpper", "齒面嚙合", .05)
    A.touch("DI_ClutchGear", "DI_GearLower", "齒面嚙合", .05)
    A.touch("DI_GearLarge", "DI_GearLarge", "齒面嚙合", .05)
    for s in ("DI_ScrewBack", "DI_ScrewFrontUpper", "DI_ScrewFrontLower"):
        A.touch(s, "MG_Matrix", "牙推面推字模耳", .02)
    A.touch("DI_Bar", "MG_Matrix", "字模齒掛在軌肋斜面上", .02)
    _rings(A)


# ── 螺旋自動停止環（LMP ch.19 29、30） ───────────────────────────
SPIRAL = (0.43, 0.58)           # 螺旋半徑：同步時兩環距離最近處仍有間隙，錯開時互相頂住


def _spiral(axis):
    a = [(SPIRAL[0] + (SPIRAL[1] - SPIRAL[0]) * i / 60, 2 * math.pi * i / 60) for i in range(60)] + [(SPIRAL[1], 2 * math.pi * .9999)]
    return [(axis[0] + r * math.cos(t), axis[1] + r * math.sin(t)) for r, t in a]


def _rings(A):
    up = A.add("DI_AutomaticUpper", _yz(_spiral(UP), *X_RING, holes=[g.hcircle(*UP, RJR + .001)]), at=(X_RING[0], *UP), bevel=0)
    s = [_yz(_spiral(LO), *X_RING, holes=[g.hcircle(*LO, RJR + .001)]),
         _yz(g.circle(*LO, .53), X_ASP + .09, X_RING[0] + .01, holes=[g.hcircle(*LO, RJR + .001)])]
    lo = A.add("DI_AutomaticLower", g.union(*s), at=(X_RING[0], *LO), bevel=0)
    # 小拉簧 31：齒輪上的柱 → 環上的柱，讓鬆套的下齒輪帶著環同步轉
    x, r = X_ASP, .40
    for a0 in (-38.5, 141.5):           # 弦接近垂直，鉤的平面才會垂直於柱
        q = [np.array((x, LO[0] + r * math.cos(math.radians(a)), LO[1] + r * math.sin(math.radians(a)))) for a in (a0, a0 + 77)]
        A.fuse("DI_GearLower", g.cyl(q[0] - (.16, 0, 0), q[0] + (.04, 0, 0), .034, 12))
        A.fuse(lo, g.cyl(q[1] - (.04, 0, 0), q[1] + (.13, 0, 0), .034, 12))
        _hooked(A, "DI_AutomaticSpring", "DI_GearLower", q[0], .034, lo, q[1], .034, .148, .024, 13, {})
    del up


def _hooked(A, part, a, qa, ra, b, qb, rb, D, d, n, xs):
    """兩端鉤在圓柱上的拉簧：qa、qb 為柱心，ra、rb 為柱半徑。柱軸要垂直於鉤的平面（spring() 的局部 y 軸）。"""
    u = (qb - qa) / np.linalg.norm(qb - qa)
    return A.spring(part, a, qa - u * (ra + d / 2 + .001), b, qb + u * (rb + d / 2 + .001), D, d, n, xs)


# ── 導板（字模落下時前後定位） ───────────────────────────────────
X_HANG = (11.10, 21.80, 29.70)  # 導板吊腳：避開齒軌螺絲


def _guides(A):
    x0, x1 = 9.02, 32.20
    m = [_yz([(11.22, 72.405), (11.90, 72.405), (12.245, 72.40), (12.245, 72.425), (11.90, 72.455), (11.22, 72.455)], x0, x1)]
    for x in X_HANG:
        m += [_yz(g.thick([(11.25, 72.41), (11.25, 74.80), (11.715, 75.0), (11.715, 75.5)], .06, .05, cap="flat"), x - .25, x + .25)]
    it = A.add("DI_Guard", g.union(*m), at=(20.6, YF, 72.43), bevel=0)
    for x in X_HANG:
        A.screw("DI_Screw", .19, .45, (x, 11.685, 75.33), (0, 1, 0), through=[it], into="DI_Beam")
    m = [g.box(9.15, x1, 13.10, 13.16, 71.42, 72.42)]
    for x in X_HANG:
        m += [_yz(g.thick([(13.13, 71.44), (13.60, 71.50), (13.96, 71.9), (13.96, 74.80), (13.485, 75.02), (13.485, 75.52)], .06, .1, cap="flat"),
                  x - .25, x + .25)]
    it = A.add("DI_AligningPlate", g.union(*m), at=(20.5, 13.13, 71.9), bevel=0)
    for x in X_HANG:
        A.screw("DI_Screw", .19, .45, (x, 13.515, 75.33), (0, -1, 0), through=[it], into="DI_Beam")


# ── 分類箱 ───────────────────────────────────────────────────────
BOX_X = (4.40, 6.80)            # 前後板
PF, PB = (12.115, 12.215), (12.985, 13.085)     # 前板、後板的 Y
RF, RB = (12.222, 12.306), (12.894, 12.978)     # 前軌、後軌的 Y
X_END = 8.98                    # 軌右端


def _rail_h(x):
    return W.box_rail(max(x, XS + 1e-6) + S[0])


def _rail(kind):
    """分類箱軌：kind ＝ uf、ub、lf、lb（上前、上後、下前、下後）。頂面高度照 path.box_rail。"""
    up, front = kind[0] == "u", kind[1] == "f"
    y0, y1 = RF if front else RB
    base = ZB + (P.MAT_H - P.MAT_UEAR if up else 0.0)
    zb = (72.17 if front else 72.02) if up else 71.03
    rings = []
    for x, q in ((4.0, 0), (XS + .0002, 0), (XS + .0008, 1), (dx(W.RAMP[0]), 1), (dx(W.RAMP[1]), 1), (X_END, 1)):
        zt = base - (.0006 if up else .003) + (_rail_h(x) if q else 0.0)
        if kind == "lf":            # 讓開前下螺桿：外側上角削掉
            lim = 71.56
            if zt <= lim:
                yt, zo = y0 + .004, zt - .003
            else:
                yt, zo = YF + math.sqrt(.511 ** 2 - (LO[1] - zt) ** 2), lim
            p = [(y0, zb), (y1, zb), (y1, zt), (yt, zt), (y0, zo)]
        else:
            p = [(y0, zb), (y1, zb), (y1, zt), (y0, zt)]
        rings.append([(x, y, z) for y, z in p])
    m = [g.loft(rings)]
    z0, z1 = (72.02, ZB + .984 - .02) if up else (71.03, ZB - .02)
    m.append(g.box(4.05, BOX_X[1], *((PF[1] + .0004, y1 - .01) if front else (y0 + .01, PB[0] - .0004)), z0, z1))      # 與板貼合的座
    if kind == "uf":                # 兩支前螺桿之間的筋
        m.append(_yz([(11.98, 72.395), (12.10, 72.39), (12.20, 72.20), (12.24, 72.20), (12.24, 72.27), (12.214, 72.275), (12.214, 72.47),
                      (11.98, 72.47)], 7.56, X_END))        # 耳的前緣在 Y 12.225，筋不可越過
    return g.union(*m)


def _box(A):
    a, b = BOX_X
    body = g.union(g.box(a, b, PF[1] + .001, PB[0] - .001, 72.62, 73.52), g.box(4.62, 6.58, Y0 - .18, Y0 + .18, 73.4, 75.50))
    br = A.add("DI_BoxBracket", body, at=(5.6, Y0, 73.0), bevel=.01)
    A.cut(br, g.box(a - 1, b + 1, Y0 - .152, Y0 + .152, 72, 73.315), g.box(5.40, 5.80, 12, 13.2, 75.16, 76), g.cyl((5.6, 12, 75.16), (5.6, 13.2, 75.16), .2))
    A.screw("DI_Screw", .375, 1.55, (5.6, BEAM_Y[1], 75.16), (0, -1, 0), "hex", through=["DI_Beam"], parent="DI_Beam", spot=.3)
    fr =A.add("DI_BoxFront", g.box(a, b, *PF, 71.03, 73.50), at=(5.6, PF[1], 72.3), bevel=.01)
    leg = g.fillet([(a, 71.03), (4.42, 71.03), (4.42, 70.0), (4.98, 70.0), (4.98, 71.03), (b, 71.03), (b, 73.5), (a, 73.5)],
                   [0, .0, .15, .15, .1, 0, 0, 0])
    bk = A.add("DI_BoxBack", g.ex("y", leg, *PB), at=(5.6, PB[0], 72.3), bevel=.01)
    for it, y, n, kinds in ((fr, PF[0], 1, ("uf", "lf")), (bk, PB[1], -1, ("ub", "lb"))):
        for x in ((4.75, 6.45) if n > 0 else (5.85, 6.55)):
            A.screw("DI_Screw", .19, .30, (x, y, 73.40), (0, n, 0), "flat", through=[it], into=br)
        for kind in kinds:
            r = A.add("DI_BoxRail", _rail(kind), at=(XS, RF[1] if n > 0 else RB[0], ZB), parent=it, bevel=0)
            z = 72.14 if kind[0] == "u" else 71.17
            for x in (4.9, 6.3):
                A.screw("DI_Screw", .125, .175, (x, y, z), (0, n, 0), "flat", through=[it], into=r)
    z0 = ZB - .003                  # 軌肋略低：字模坐在四條軌上，不掛在箱齒條上
    core = _yz([(y + Y0, z + z0) for y, z in M.rail_core(top=73.31 - z0, web=.150)], 3.96, 7.93)
    ribs = [_yz([(y + Y0, z + z0) for y, z in M.rail_rib(k, s)], 3.96, 7.93) for k in range(1, 8) for s in (1, -1)]
    bar = A.add("DI_BoxBar", g.union(core, *ribs), at=(5.6, Y0, ZB + P.MAT_H), parent=br, bevel=0)
    for x in (5.2, 6.0):
        A.screw("DI_Screw", .125, .55, (x, PF[0], 73.0), (0, 1, 0), "flat", through=[fr, br], into=bar)
    zb = z0 + .904
    pt = [(7.50, zb), (XS - .040, zb), (XS - .040, zb + .09), (7.86, zb + .36), (7.50, zb + .36)]
    A.add("DI_BoxBarPoint", g.ex("y", pt, Y0 - .012, Y0 + .012), at=(7.93, Y0, zb), parent=bar, bevel=0)
    A.cut(bar, g.box(7.499, 8.2, Y0 - .0125, Y0 + .0125, zb - .1, zb + .361))
    A.cut(bk, g.cyl((4.0, *BK), (5.56, *BK), R_CAM + .03, 48))          # 讓開抬升凸輪
    A.cut(br, g.cyl((4.0, *BK), (5.56, *BK), R_CAM + .03, 48))
    A.touch("DI_BoxRail", "MG_Matrix", "字模耳坐在軌面、貼住軌肩", .02)


# ── 抬升：凸輪 27 → 滾子 4 → 凸輪桿 6 → 螺絲 8 → 抬升桿 7 → 抬升片 11 ──────
PIN = (4.70, ZB - 1.15 + P.BOX_LIFT / 2)        # 銷 5 (X, Z)
PV0 = (8.14, ZB - 1.15)                         # 抬升片支軸，最低位置 (X, Z)
RL = math.hypot(PV0[0] - PIN[0], PV0[1] - PIN[1])
SHELF_X = XS - .0295                            # 擱架前緣：深約 1/32，只勾到一個字模
SHELF_DZ = .004                                 # 擱架面低於字模底：抬升片傾斜讓開時前緣會翹起約 .004
LIP = .012                                    # 擱架上方的唇高
H_LIFT = 1.148                                  # 支軸到擱架面
R_CAM = .585                                    # 凸輪外徑：前緣不可碰到箱內字模的耳
ROLL_Z, ROLL_R, ROLL_DX = 72.51, .20, -.08     # 滾子高、鼓形半徑、水平位置時相對銷 5 的 X
N_LIFT = len(W.ORDER)


# 每圈的上升、下降時段（秒）。上升與字模的抬升相同。
# 主凸輪段只由推桿把整行推到底，字模側面把抬升片推離止動片；抬升片要等分類開始、螺桿轉到下降的相位才落下，
# 所以分類的第 0 圈只有下降，第 1 圈起每圈抬一個字模（path._dist）。
T_BACK = .012
T_UP, T_DOWN = W.LIFT_T, (.117, .222)


def lift_prof(s):
    """一圈內抬升量的比例（s 由每圈起點算起的秒數）。下降由彈簧拉著滾子貼凸輪，等加速、等減速。"""
    if s < T_UP[1]:
        return K.cyc(min(max((s - T_UP[0]) / (T_UP[1] - T_UP[0]), 0.0), 1.0))
    u = min(max((s - T_DOWN[0]) / (T_DOWN[1] - T_DOWN[0]), 0.0), 1.0)
    return 1 - (2 * u * u if u < .5 else 1 - 2 * (1 - u) ** 2)


def lift_dist(t):
    """dist 時刻 t 的抬升比例。字模送完後，止動片在最高點勾住抬升片，滾子只碰到凸輪的最高點（LMP p.251）。

    最後一個字模離開時同樣把抬升片推離止動片，所以那一圈（第 N_LIFT 圈）照常落下；下一圈空著升上來才被勾住。"""
    j = int(math.floor(t / demo.LIFT_DT + 1e-9))
    s = t - j * demo.LIFT_DT
    if j > N_LIFT + 1 or (j == N_LIFT + 1 and s > T_UP[1]):
        return 1.0
    return lift_prof(s if j else max(s, T_UP[1]))


def _alpha(L):
    """抬升比例 → 抬升桿相對水平的仰角（度）。"""
    return math.degrees(math.asin((PV0[1] + L * P.BOX_LIFT - PIN[1]) / RL))


def _pivot_x(L):
    return PIN[0] + RL * math.cos(math.radians(_alpha(L)))


@lru_cache(None)
def _off_table(j):
    """第 j 圈擱架往 +X 讓開的量：先被抬走的字模推開，下降時再讓過下一個字模，到底後彈回。第 0 圈只下降。"""
    ts = np.arange(0, demo.LIFT_DT + 1e-9, .0005)
    i, e = (W.ORDER[j - 1], W._dist(W.ORDER[j - 1])) if j else (None, None)
    out, cur = [], 0.0 if j else off_cam(360.0)
    for s in ts:
        t = j * demo.LIFT_DT + s
        top = lift_prof(s) * P.BOX_LIFT - SHELF_DZ
        if s < T_DOWN[1]:
            if j:
                x, _, z = W.dist_pose(i, t)[:3]
                if t >= e["pick"] and top + LIP > z - P.Z_BOX - .002:
                    cur = max(cur, x - P.X_SHOULDER + .001)
                if j < N_LIFT and s > T_UP[1] and top > -.001:
                    cur = max(cur, dx(W.queue_x(W.ORDER[j], t)) - SHELF_X + .003)
            out.append(cur)
        else:
            out.append(cur * (1 - K.cyc(min(1.0, (s - T_DOWN[1]) / T_BACK))))
    return ts, np.array(out)


def off_dist(t):
    j = int(math.floor(t / demo.LIFT_DT + 1e-9))
    return float(np.interp(t - j * demo.LIFT_DT, *_off_table(j))) if j <= N_LIFT else 0.0


def off_cam(c):
    """推桿把整行往右推到底時，第一個字模的側面頂開擱架前緣的量。"""
    return max(0.0, dx(W.cam_pose(W.ORDER[0], min(c, 354.0))[0]) - SHELF_X + .003) if c >= K.SH.PUSH else 0.0


def _lever_ry(L):
    return -(_alpha(L) - _alpha(1.0))


def _lift_ry(L, off):
    """抬升片相對抬升桿的轉角：抵銷桿的轉動，再加上讓開 off 的傾斜。"""
    return -_lever_ry(L) + math.degrees(math.asin((off + _pivot_x(1.0) - _pivot_x(L)) / H_LIFT))


def _roll_at(L):
    """滾子中心 (X, Z)。"""
    a = math.radians(_alpha(L))
    h = ROLL_Z - PIN[1]
    return PIN[0] + ROLL_DX * math.cos(a) - h * math.sin(a), PIN[1] + h * math.cos(a) + ROLL_DX * math.sin(a)


def _lift_cam_mesh():
    """面凸輪：釘在後螺桿左伸出端，面朝 −X；滾子在正下方。面的 X 由滾子一圈的位置包絡得出。"""
    rho, n = BK[1] - ROLL_Z, 180
    ps = np.arange(0, demo.LIFT_DT, demo.LIFT_DT / 720)
    xr = np.array([_roll_at(lift_prof(p))[0] for p in ps])
    aa = np.arange(n) * 360.0 / n
    mat = -90.0 - W_SCREW * ps
    face = []
    for a in aa:
        d = rho * np.radians((a - mat + 180) % 360 - 180)
        ok = np.abs(d) < ROLL_R * .98
        face.append(np.max(xr[ok] + np.sqrt(ROLL_R ** 2 - d[ok] ** 2)) + .0004)
    rb = g.outer(RJ + .0008, n)
    v = []
    for a, f in zip(np.radians(aa), face):
        pr = [(rb, 5.50), (.42, 5.50), (.42, 5.03), (R_CAM, 5.03), (R_CAM, f), (rb, f)]
        v += [(x, BK[0] + r * math.cos(a), BK[1] + r * math.sin(a)) for r, x in pr]
    q = [(i * 6 + k, i * 6 + (k + 1) % 6, ((i + 1) % n) * 6 + (k + 1) % 6, ((i + 1) % n) * 6 + k) for i in range(n) for k in range(6)]
    m = g.Mesh(v, q)
    return m if g.signed_volume(m) > 0 else m.flip()


def lift_knots():
    dt = demo.LIFT_DT
    one = np.concatenate([np.linspace(0, dt, 51), np.arange(T_UP[1], dt, .002), [T_UP[0], T_DOWN[0], T_DOWN[1]]])
    ds = np.unique(np.round(np.concatenate([[0, demo.schedule()["dist_end"]]] + [j * dt + one for j in range(N_LIFT + 2)]), 9))
    turn = []                       # 讓開量 off 的轉折點：字模起步、下一個字模碰到擱架前緣
    for i in W.ORDER:
        e = W._dist(i)
        turn += [e["pick"], e["pick"] + (P.mat_w(e["ch"]) - (XS - SHELF_X) - .003) / W.SCREW_V]
        turn += [e["pick"] + P.mat_w(e["ch"]) / W.SCREW_V]
    ds = np.unique(np.round(np.concatenate([ds, [t for t in turn if t > 0]]), 9))
    a, b = K.SH.PUSH, 354.0         # 主凸輪段只有字模頂到擱架前緣之後才動：由起點開始加密
    for _ in range(40):
        m = (a + b) / 2
        a, b = (a, m) if off_cam(m) > 0 else (m, b)
    cs = np.unique(np.round(np.concatenate([[0, b - .02, 360], b + np.arange(0, .31, .01), np.arange(b + .35, 360, .5)]), 6))
    return ds, cs


def _lift(A):
    ds, cs = lift_knots()
    a1 = _alpha(1.0)
    c5 = np.array((PIN[0], Y0, PIN[1]))

    def up(m):                      # 桿件先在水平位置畫，再轉到正常位置（抬升片停在最高點）
        return m.rot("y", -a1, c5)

    def pt(x, y, z):
        return g.rotm("y", -a1) @ (np.array((x, y, z)) - c5) + c5
    A.pin("DI_LiftHinge", .25, (PIN[0], 12.16, PIN[1]), (PIN[0], 13.56, PIN[1]), through=("DI_BoxBack", "DI_LiftLever", "DI_LiftCamLever"),
          parent="DI_BoxBack")
    # 抬升桿 7：兩側板夾著抬升片，右端橫板頂住彈簧 12
    x1 = PIN[0] + RL
    z = PIN[1]
    side = g.fillet([(PIN[0] - .02, z - .14), (x1 - .5, z - .11), (8.72, z - .13), (8.72, z + .13), (x1 - .4, z + .13), (PIN[0], z + .14)], .03)
    s = [g.ex("y", side, 12.20, 12.335), g.ex("y", side, 12.865, 12.975), g.cyl((PIN[0], 12.20, z), (PIN[0], 12.975, z), .21),
         g.box(8.52, 8.70, 12.21, 12.97, z - .12, z + .12), g.box(8.52, 8.66, 12.45, 12.75, z, z + .68),
         g.box(5.36, 5.70, 12.88, 13.46, z - .08, z + .10)]
    lev = A.add("DI_LiftLever", up(g.union(*s)), at=c5, bevel=0)
    # 凸輪桿 6：往上到滾子，往右的短指在抬升桿凸耳下方，螺絲 8 頂住
    top = ROLL_Z - .15
    arm = g.hull_circles([(PIN[0], z, .20), (PIN[0] + ROLL_DX * .8, top - .14, .12)])
    fing = g.fillet([(PIN[0] - .1, z - .55), (5.72, z - .55), (5.72, z - .30), (PIN[0] + .15, z - .22)], .03)
    s = [g.ex("y", arm, 13.12, 13.50), g.ex("y", fing, 13.14, 13.46), g.cyl((PIN[0], 13.12, z), (PIN[0], 13.52, z), .22),
         g.cyl((PIN[0] + ROLL_DX, YR, top - .3), (PIN[0] + ROLL_DX, YR, ROLL_Z - .115), .10, 20),
         g.cyl((PIN[0] + ROLL_DX, YR, top - .3), (PIN[0] + ROLL_DX, YR, ROLL_Z + .16), .06, 20),
         g.box(PIN[0], 5.05, 13.20, 13.42, 71.55, 71.68), g.cyl((4.97, 13.31, 71.6), (4.97, 13.31, 71.95), .045, 14)]
    clev = A.add("DI_LiftCamLever", up(g.union(*s)), at=c5, bevel=0)
    p = pt(5.53, 13.30, z - .55)
    A.screw("DI_Screw", .19, .469, p, pt(5.53, 13.30, z) - p, through=[clev], parent=clev)
    for it in (lev, clev):
        A.drive(it, "ry", "dist", lambda t: _lever_ry(lift_dist(t)), ds)
        A.turn(it, (0, 1, 0))
    for it, y, r in ((lev, 12.60, .21), (clev, 13.31, .22)):        # 兩支抬升桿的轂各一個油孔（潤滑手冊 134）
        A.oil(it, (PIN[0] - r, y, PIN[1]), (-1, 0, 0), d=.09, depth=.12)
    # 滾子 4
    rc = pt(PIN[0] + ROLL_DX, YR, ROLL_Z)
    h = .11
    pr = [(ROLL_R * math.cos(q), ROLL_R * math.sin(q)) for q in np.linspace(-math.asin(h / ROLL_R), math.asin(h / ROLL_R), 11)]
    rb = g.outer(.0615, 40)
    R = g.rotm("y", -a1)
    roll = A.add("DI_LiftRoll", g.revolve([(rb, -h)] + pr + [(rb, h)], 40), rc, R, clev, local=True, bevel=0)
    A.drive(roll, "rz", "drive", lambda t: -W_SCREW * (BK[1] - ROLL_Z) / ROLL_R * t, [0, 1], extend=True)
    A.turn(roll, R[:, 2])
    A.add("DI_LiftCam", _lift_cam_mesh(), at=(5.0, *BK), bevel=0)
    A.touch("DI_LiftCam", "DI_LiftRoll", "滾子貼著抬升凸輪", .05)
    # 抬升片 11
    zs = ZB + P.BOX_LIFT - SHELF_DZ
    pv = np.array((_pivot_x(1.0), Y0, PV0[1] + P.BOX_LIFT))
    xf = XS + .0008
    prof = [(SHELF_X, zs - .05), (xf, zs - .10), (xf, pv[2] + .16), (pv[0] - .12, pv[2] + .05), (pv[0] - .12, pv[2] - .12), (pv[0] + .12, pv[2] - .12),
            (pv[0] + .12, pv[2] + .05), (8.168, pv[2] + .2), (8.168, zs + LIP), (xf, zs + LIP), (xf, zs), (SHELF_X, zs)]
    lf = A.add("DI_Lift", g.ex("y", prof, 12.36, 12.84), at=pv, bevel=0)
    r1 = _lift_ry(1.0, off_cam(360.0))
    A.drive(lf, "ry", "cam", lambda c: _lift_ry(1.0, off_cam(c)), cs)
    A.drive(lf, "ry", "dist", lambda t: _lift_ry(lift_dist(t), off_dist(t)) - r1, ds)
    A.turn(lf, (0, 1, 0))
    A.pin("DI_LiftPivot", .14, (pv[0], 12.19, pv[2]), (pv[0], 12.985, pv[2]), through=(lev, lf), parent=lev, ch=.01)
    A.joint(lf, lev, pv, "抬升片支軸")
    A.touch("DI_Lift", "MG_Matrix", "擱架托住字模、唇貼著字模側面", .10)
    A.spring("DI_LiftSpring", lev, pt(8.52, Y0, z + .5), lf, (8.171, Y0, pv[2] + .5), .2028, .016, 13, {"cam": cs, "dist": ds}, ends="closed")
    # 回位彈簧 10：把滾子拉向凸輪面
    q0, q1 = pt(4.97, 13.31, 71.82), np.array((6.55, 13.31, 71.82))
    A.fuse("DI_BoxBack", g.box(6.42, 6.68, PB[1] - .03, 13.42, 71.55, 71.68), g.cyl((6.55, 13.31, 71.6), (6.55, 13.31, 71.95), .045, 14))
    _hooked(A, "DI_LiftReturnSpring", clev, q0, .045, "DI_BoxBack", q1, .048, .25, .03, 36, {"dist": ds})


# ── 推桿組：凸輪 2 → 從動件 81 → 安全壓簧 83 → 長桿 85 → 連桿 87、86 → 滑座 ─────
YB = 11.325                     # 滑座、連桿的中心面 Y
Q0 = (-3.38, 72.75)           # 連桿銷在滑座左端吊耳上的位置 (X, Z)：照片中連桿只在導軌左端，不經過第二升降長桿的平面 B


def _pin(h):
    """長桿上端離鉛垂線 h 時，上端銷的 (X, Z)，設計座標。"""
    return dx(K.SH.HUB[0] + h), K.SH.HUB[1] + math.sqrt(K.SH.LEVER ** 2 - h * h) - S[2]


@lru_cache(None)
def _swing(x):
    """推片位移 x 時長桿上端離鉛垂線的 h：連桿兩銷的孔距固定（保險彈簧平常不動作），和 kin.SH.angle_x 只差 .01 度左右。"""
    c = K.SH.STROKE / 2
    D0, h = math.dist(_pin(c), Q0), c + x
    for _ in range(12):
        p = _pin(h)
        h += math.dist(p, (Q0[0] + x, Q0[1])) - D0      # 連桿接近水平：孔距差多少，h 就移多少
    return h


def _top(x):
    """推片位移 x 時長桿上端銷的 (X, Z)，設計座標。"""
    return _pin(_swing(x))


def _angle(x):
    """推片位移 x → 長桿轉角（相對正常位置）。"""
    return math.degrees(math.asin(_swing(x) / K.SH.LEVER) - math.asin(_swing(0.0) / K.SH.LEVER))


def _phi(x):
    """連桿（長桿上端 → 滑座銷）的方向，換成 ry（度）。"""
    tx, tz = _top(x)
    return -math.degrees(math.atan2(Q0[1] - tz, Q0[0] + x - tx))


def shift_knots():
    """推桿組在主凸輪段的取樣角；整行頂到軌肩而停住的那一刻要單獨取樣。"""
    stop = W.push_kinks(W.ORDER[0])[-1]
    return np.unique(np.concatenate([[0, 360, K.SH.PUSH, stop - .02, stop, stop + .02], np.arange(284, 356.1, .5)]))


def _shift_drive(A, it, ch, f, ds):
    """推片位移 x → 通道值：cam 段照 kin.SH.x，dist 段照 path.pusher 接下去。"""
    cs = shift_knots()
    x1 = K.SH.x(360)
    A.drive(it, ch, "cam", lambda c: f(K.SH.x(c)), cs)
    A.drive(it, ch, "dist", lambda t: f(W.pusher(t) - K.SH.X_HOME) - f(x1), ds)


def _shifter(A):
    ds, _ = lift_knots()
    W3 = A.raw                      # 長桿一端屬於主凸輪軸那一群：用世界座標
    # 導軌：鎖在梁前面，底面開 T 槽，右端封住當止動
    rail = g.cut(g.box(-6.8, 7.20, 10.95, 11.747, 74.75, 75.70), g.box(-7, 7.05, YB - .225, YB + .225, 74.95, 75.30),
                 g.box(-7, 7.05, YB - .12, YB + .12, 74.6, 75.0))
    gd = A.add("DI_ShifterGuide", rail, at=(0, YB, 75.1), bevel=0)
    for x in (4.35, 5.05, 6.05, 6.90):
        A.screw("DI_Screw", .25, 1.25, (x, 10.95, 75.50), (0, 1, 0), through=[gd], into="DI_Beam")
    # 滑座：T 形塊、往下的吊臂，鉤過分類箱底再往上成為推片
    # 吊臂直下，走在第二升降板 28 前緣（世界 Y 6.20）與上導座（5.83）的前面
    hook = g.thick([(YB, 75.0), (YB, 70.80), (12.78, 70.80)], .22, cap="flat")
    xp = dx(K.SH.X_HOME)
    x0 = Q0[0] - .30
    s = [g.box(x0, 7.045, YB - .22, YB + .22, 74.96, 75.29), g.box(x0, 7.045, YB - .115, YB + .115, 74.72, 75.0),
         g.ex("y", g.hull_circles([(*Q0, .24), (Q0[0], 74.6, .24)]), YB - .115, YB + .115), _yz(hook, 6.15, 6.65), g.box(6.15, 6.65, 12.42, 12.78, 70.70, 71.60),
         g.box(6.15, xp, 12.42, 12.78, 71.33, 72.15)]
    sl = A.add("DI_ShifterSlide", g.union(*s), at=(xp, Y0, ZB), bevel=0)
    _shift_drive(A, sl, "x", lambda x: x, ds)
    A.touch("DI_ShifterSlide", "MG_Matrix", "推片推著隊伍左端的字模", .02)
    # 長桿
    hx, hz = K.SH.HUB
    r0 = math.degrees(math.asin(K.SH.STROKE / 2 / K.SH.LEVER))
    yl = K.SH.NOSE_Y + .85
    tx, tz = _top(0.0)

    def on(d, w=0.0):               # 長桿中心線上離轂心 d 處
        a = math.radians(r0)
        return hx + d * math.sin(a) + w * math.cos(a), hz + d * math.cos(a) - w * math.sin(a)
    L = K.SH.LEVER
    # 下段往右彎開：長桿擺到左端時要讓過凸輪 1 的右面
    yt = YB + .525 + S[1]           # 長桿 85 的平面跟著分類器；臂 84 與從動件在凸輪那一群，兩者由同一根轉軸相連
    s = [g.ex("y", g.hull_circles([(*on(d0, w0), q0), (*on(d1, w1), q1)]), yt - .20, yt + .20)
         for d0, w0, q0, d1, w1, q1 in ((0, 0, .50, 3.05, .35, .32), (3.05, .35, .32, 7.2, .52, .36), (7.2, .52, .36, L, 0, .30))]
    lev = W3.add("DI_ShifterLever", g.union(*s, g.cyl((hx, yt - .40, hz), (hx, yt + .55, hz), .62, 40)), at=(hx, yt, hz), parent="DI_ShifterShaft", bevel=0)
    bx, bz = on(3.05)
    s = [g.ex("y", g.hull_circles([(hx, hz, .50), (*on(3.05, .35), .32)]), yl - .20, yl + .20),
         g.cyl((hx, yl - .40, hz), (hx, yl + .40, hz), .62, 40), g.cyl((bx, yl, bz), (bx + .72, yl, bz), .46, 32),
         g.cyl((hx + .45, yl, hz + .85), (hx + .45, 14.00, hz + .85), .16, 20), g.box(hx + .55, hx + .75, 13.88, 14.48, hz + .37, hz + 1.0),
         g.cyl((hx + .60, 14.30, hz + .57), (hx + .08, 14.30, hz + .57), .05, 20)]        # 拉簧掛柱：彈簧鉤可由柱端脫下
    arm = W3.add("DI_ShifterArm", g.union(*s), at=(hx, yl, hz), bevel=0)
    seats = ((K.SH.NOSE_Y - 2.25, K.SH.NOSE_Y - 1.45, 30.55), (12.32, 13.10, 31.0))      # 前、後支座長在左凸輪軸支架頂部
    sft = W3.pin("DI_ShifterShaft", .75, (hx, yt - .45, hz), (hx, 13.15, hz), through=("FR_CamBracketL", lev, arm, "DI_ShifterRider"), parent="FR_CamBracketL")
    _shift_drive(A, sft, "rz", _angle, ds)
    A.turn(sft, (0, 1, 0))
    for y in (yt + .37, yl - .30):                      # 錐銷：長桿、臂與軸一起轉
        W3.pin("DI_ShifterPin", .1875, (hx - .66, y, hz), (hx + .66, y, hz), through=(sft, lev if y < yl - .5 else arm), parent=sft, fit=.004)
    for y0, y1, zq in seats:
        W3.fuse("FR_CamBracketL", g.ex("y", g.hull_circles([(hx, hz, .54), (-15.85, zq, .35), (-14.6, zq, .35)]), y0, y1))
        W3.oil("FR_CamBracketL", (hx, (y0 + y1) / 2, hz + .54), (0, 0, 1), depth=.30)     # 軸的兩端各一（潤滑手冊 28）
    # 從動件 81：同一根軸，圓頭騎在凸輪 2 上；上端的角頂著安全壓簧
    nx, nz = K.SH.NOSE
    ya, yb = K.SH.NOSE_Y - .40, K.SH.NOSE_Y + .40
    s = [g.cyl((hx, ya, hz), (hx, yb, hz), .58, 40), g.ex("y", g.hull_circles([(hx, hz + .1, .42), (nx - .10, nz + .32, .22)]), ya + .1, yb - .1),
         g.sphere((nx, K.SH.NOSE_Y, nz), K.SH.NOSE_R, 56), g.box(nx + .13, nx + .42, ya + .1, yb - .1, nz + .15, bz + .45),
         g.box(nx + .13, nx + .42, ya + .1, yl + .45, bz - .45, bz + .45)]
    rd = W3.add("DI_ShifterRider", g.union(*s), at=(nx, K.SH.NOSE_Y, nz), parent=arm, bevel=0)
    W3.cam(2, "DR_Cam02Shifter", rd, K.SH.NOSE_R)
    W3.screw("DI_Screw", .375, nx + .44 - bx, (bx - .001, yl, bz), (1, 0, 0), "hex", through=[arm, rd], parent=arm, spot=.80)
    W3.spring("DI_ShifterRiderSpring", arm, (bx + .72, yl, bz), rd, (nx + .13, yl, bz), .6775, .135, 13, {}, ends="closed")
    # 拉簧 B-79：把長桿往右拉，推片因此把字模推進分類箱
    xs = {"cam": shift_knots(), "dist": ds}
    W3.fuse("FR_CamBracketL", g.cyl((-15.72, 14.30, 24.50), (-15.0, 14.30, 24.50), .26, 24))
    W3.pin("DI_ShifterPin", .10, (hx + .08, 14.30, 24.50), (-15.10, 14.30, 24.50), through=("FR_CamBracketL",), parent="FR_CamBracketL", fit=.001)
    _hooked(W3, "DI_ShifterSpring", arm, np.array((hx + .22, 14.30, hz + .57)), .05, "FR_CamBracketL", np.array((hx + .22, 14.30, 24.50)), .05, .40, .09, 60, xs)
    # 連桿 87（桿）與 86（帶兩個軸承、緩衝彈簧）：先畫成水平，再轉到位
    ph = _phi(0.0)
    c = np.array((Q0[0], YB, Q0[1]))
    D0 = math.hypot(Q0[0] - tx, Q0[1] - tz)
    e1 = D0 - 1.10                  # 右段（帶兩個軸承）左端軸承的位置

    def seg(a, b, r, bore=0.0, n=28):
        return g.cyl((Q0[0] - b, YB, Q0[1]), (Q0[0] - a, YB, Q0[1]), r, n, bore=bore)

    def box(a, b, y0, y1, z0, z1):
        return g.box(Q0[0] - b, Q0[0] - a, YB + y0, YB + y1, Q0[1] + z0, Q0[1] + z1)
    s = [g.cut(g.union(g.cyl((Q0[0], YB - .27, Q0[1]), (Q0[0], YB + .27, Q0[1]), .20, 28), box(0, 1.2, -.27, .27, -.18, .18)), box(-.3, .52, -.122, .122, -.3, .3)),
         seg(1.1, 1.75, .27), seg(e1, e1 + .5, .27), box(1.45, e1 + .45, -.14, .14, -.38, -.245)]
    lk = g.cut(g.union(*s), seg(1.40, D0, .1905, n=32))
    lk = A.add("DI_ShifterLink", lk.rot("y", ph, c), at=c, bevel=0)
    _shift_drive(A, lk, "ry", lambda x: _phi(x) - ph, ds)
    A.turn(lk, (0, 1, 0))
    # 滑桿 B-634 是一根直桿；彈簧頂著墊圈 D-2463，墊圈由開口銷 E-42 擋住（C51-2 p.279）。拔掉開口銷，滑桿就由左端抽出
    s = [seg(1.45, 1.9, .1875), seg(1.85, e1 + .05, .180), seg(e1 + .03, D0 - .15, .1875), g.cyl((Q0[0] - D0, YB - .19, Q0[1]), (Q0[0] - D0, YB + .19, Q0[1]), .27, 28)]
    c2 = np.array((tx, YB, tz))
    rod = A.add("DI_ShifterRod", g.union(*s).rot("y", ph, c), at=c2, bevel=0)
    _shift_drive(A, rod, "ry", lambda x: _phi(x) - ph - _angle(x), ds)
    A.turn(rod, (0, 1, 0))
    e = (c2 - c) / D0
    A.route(rod, [tuple(e * 9)])                        # 連桿是斜的：沿自己的軸線抽出
    A.add("DI_ShifterWasher", seg(1.90, 1.958, .232, bore=.189).rot("y", ph, c), at=c + e * 1.93, parent=rod, bevel=0)
    q = c + e * 1.868
    A.pin("DI_ShifterCotter", .0625, q - (0, .232, 0), q + (0, .232, 0), through=(rod,), parent=rod, ch=.01)
    A.spring("DI_ShifterLinkSpring", rod, c + e * 1.96, lk, c + e * e1, .425, .044, 46, {}, ends="closed")
    A.pin("DI_ShifterPin", .25, c - (0, .28, 0), c + (0, .28, 0), through=(sl, lk), parent=sl)
    A.pin("DI_ShifterPin", .25, c2 - (0, .20, 0), c2 + (0, .76, 0), through=(lev, rod), parent=lev)
    A.joint(lk, sl, c, "推桿連桿右端")
    A.joint(rod, lev, c2, "推桿連桿左端")
    A.joint(lk, rod, c2, "保險連桿平常不伸縮")


# ── 槽道入口（C51 p.334–339） ────────────────────────────────────
Z_PART = ZH - .043              # 隔片頂：比掛著的字模底低 .043（GM4）
X_SIDE = ((8.975, 9.085),(32.135, 32.245))     # 左、右側板
BEND_GAP, BEND_L = .018, (2.80, 3.60)          # 隔片下端與字模掃過範圍的最小側隙；扳彎段離下端的距離（由全量到零）
ENV_D = np.arange(0, 3.71, .05)             # 離隔片下端的距離（沿壁）


@lru_cache(None)
def _swept(ch):
    """槽道 ch 的字模轉斜進庫時，在離隔片下端 ENV_D 各處掃過的最左、最右 X（設計座標）。姿態的算式與 path.dist_pose 相同。"""
    lw, _, u = _walls()
    er, w = P.ear_t(ch), P.mat_w(ch)
    top = W.top_x(ch)

    def pt(q):
        p, _ = W.IN.at(q)
        return np.array([W.ch_x(ch, P.MAG_L + W.IN_MOUTH - q) if q > W.IN_MOUTH - W.EXIT_UP[1] else top, p[0], p[1]])
    # 字模的右面 x＝0、左面 x＝−w；側視範圍取字模的輪廓
    v = matrix_side(ch)
    lo, hi = np.full(len(ENV_D), 99.0), np.full(len(ENV_D), -99.0)
    t = np.array((-u[-1][1], u[-1][0]))
    for s in np.linspace(W.IN_MOUTH - 4.4, W.IN_MOUTH + 1.2, 141):
        p, R = W.guided(pt, s, -er / 2)
        for x, out, f in ((0.0, hi, np.maximum), (-w, lo, np.minimum)):
            q = np.column_stack([np.full(len(v), x), v]) @ R.T + p - S
            D = (q[:, 1:] - lw[-1]) @ t
            for i, d in enumerate(ENV_D):
                ok = (np.abs(D - d) < .08) & (D > -.03)
                if ok.any():
                    out[i] = f(out[i], f.reduce(q[ok, 0]))
    return lo, hi


@lru_cache(None)
def matrix_side(ch):
    """字模側面輪廓內的取樣點 (Y, Z)：由網格頂點加上邊的分點。"""
    m = M.matrix_mesh(ch, text=False)
    v = m.v[:, 1:]
    e = {(a, b) for p in m.f for a, b in zip(p, (*p[1:], p[0])) if a < b}
    e = np.array(sorted(e))
    return np.unique(np.round(np.concatenate([v[e[:, 0]] * (1 - k) + v[e[:, 1]] * k for k in np.linspace(0, 1, 6)]), 2), axis=0)
KIND = {**{k: "DI_PartitionCrimped" for k in (*range(1, 15), *range(19, 30), *range(34, 61))}, **{k: "DI_PartitionLugAsm" for k in range(15, 19)}}


def _walls():
    """導槽後壁、前壁（設計座標 Y、Z）與由前指向後的單位向量；由 path.channel_walls 決定。"""
    lw, rw = (np.asarray(q, float) - S[1:] for q in W.channel_walls())
    u = lw - rw
    return lw, rw, u / np.linalg.norm(u, axis=1, keepdims=True)


def _slices(m, o, t, ds):
    """用垂直於 t 的平面（離 o 的距離 ds，YZ 平面內）把網格的面切成橫條：之後沿 t 扳彎時，面才會跟著彎。"""
    import bmesh
    import bpy
    me = g.to_bmesh_data(m)
    b = bmesh.new()
    b.from_mesh(me)
    for d in ds:
        q = o + t * d
        bmesh.ops.bisect_plane(b, geom=[*b.verts, *b.edges, *b.faces], dist=1e-5, plane_co=(0, *q), plane_no=(0, *t))
    b.to_mesh(me)
    b.free()
    out = g.from_bmesh_data(me)
    bpy.data.meshes.remove(me)
    return out


def _entrance(A):
    lw, rw, u = _walls()
    n = len(lw)

    def band(i, half, d0, d1):
        """後壁外側的矩形：以第 i 點為中心、沿壁 ±half、離壁 d0…d1。"""
        t = np.array((-u[i][1], u[i][0]))
        return [tuple(lw[i] + t * a + u[i] * d) for a, d in ((-half, d0), (half, d0), (half, d1), (-half, d1))]

    def near(z):
        return int(np.argmin(np.abs(lw[:, 1] - z)))
    e1, e2, it = near(70.75), near(69.05), near(69.75)      # 兩個勾耳、框的橫梁
    # 隔片：外形就是兩壁之間；上前角讓開前下螺桿
    k0 = next(i for i in range(n) if min(lw[i][1], rw[i][1]) < Z_PART - .02)
    rear = [(float(lw[0][0]), Z_PART)] + [tuple(q) for q in lw[k0:n - 11:2]] + [tuple(q) for q in lw[n - 10:]]       # 下端會扳彎：點要密
    zz = np.linspace(Z_PART, LO[1] - .53, 9)
    fy = np.interp(-zz, -rw[:, 1], rw[:, 0])
    front = [(max(float(y), LO[0] + math.sqrt(max(0.0, .525 ** 2 - (LO[1] - z) ** 2))), float(z)) for y, z in zip(fy, zz)]
    front += [tuple(q) for i, q in enumerate(rw) if q[1] < zz[-1] - .05 and (i >= n - 10 or (i < n - 11 and not i % 2))]
    il = int(np.argmin(np.abs(rw[:, 1] - 70.25)))
    lug = rw[il] - u[il] * .20                              # 鎖桿 I-628 穿過的耳
    body = _yz(front[::-1] + rear, -.021, -.001)
    ears = [_yz(band(e, .10, -.05, .085), -.021, -.001) for e in (e1, e2)]
    ear0 = _yz(g.hull_circles([(*lug, .12), (*(rw[il] + u[il] * .08), .16)], 16), -.021, -.001)
    hole = g.hole((-1, *lug), (1, *lug), .0645, 12)
    base = g.union(body, *ears, ear0)
    tab = {"DI_PartitionLug": [], "DI_PartitionLugAsm": [_yz(g.circle(*(rw[il] + u[il] * .30), .09, 12), -.030, -.020)], "DI_PartitionCrimped": []}
    tb = np.array((-u[-1][1], u[-1][0]))
    mesh = {k: _slices(g.cut(g.union(base, *v) if v else base, hole), lw[-1], tb, np.arange(.1, BEND_L[1] + .1, .15)) for k, v in tab.items()}
    z1, z0 = float(rw[-1][1]) + .15, float(lw[-1][1])

    def bend(c, kind, xc):
        """隔片下端扳到與兩側字模都留 BEND_GAP 以上（91 槽同一個算法）；不必讓的維持原樣。壓折片原本就往左折 .012，對準槽壁。"""
        m = mesh[kind].copy()
        m.v[:, 0] += bent(c, kind, xc, m.v)
        return m

    def bent(c, kind, xc, v):
        D = (v[:, 1:] - lw[-1]) @ tb                        # 沿壁離下端的距離
        x0 = -.012 * np.clip((z1 - v[:, 2]) / (z1 - z0), 0, 1) if kind == "DI_PartitionCrimped" else np.zeros(len(v))
        lo = np.interp(D, ENV_D, _swept(c - 1)[1]) + BEND_GAP - (xc - .021) if c else np.full(len(v), -1.0)
        hi = np.interp(D, ENV_D, _swept(c)[0]) - BEND_GAP - (xc - .001) if c < len(xd) - 1 else np.full(len(v), 1.0)
        q = np.where(lo > hi, (lo + hi) / 2, np.clip(x0, lo, hi))
        w = np.clip((BEND_L[1] - D) / (BEND_L[1] - BEND_L[0]), 0, 1)
        return x0 + w * (q - x0)
    # 左右托架：鎖在梁的背面，下端是框的鉸銷
    hp, lz = (14.20, 69.20), (70.25, 70.75)
    brs = []
    for (a, b), sd in zip(X_SIDE, (-1, 1)):
        x0, x1 = (a - .29, a - .005) if sd < 0 else (b + .005, b + .29)
        xs = a - .28 if sd < 0 else b + .28             # 彈簧平面
        A.cut("DI_Beam", g.box(x0 - .06, x1 + .06, 13.4505, 14.5, 74.9, 75.75))     # 梁背面的座
        inner = (x1 - .05, x1) if sd < 0 else (x0, x0 + .05)
        br = A.add("DI_EntranceBracket", g.union(g.box(x0, x1, 14.05, 14.35, 69.0, 75.62), g.box(x0, x1, 13.452, 14.35, 75.02, 75.62),
                                                 g.cyl((x0, *hp), (x1, *hp), .22, 28), g.box(x0, x1, 14.05, 14.35, 67.55, 69.1), *_tray_arm(x0, x1, sd), g.box(*inner, 14.30, 14.93, 72.02, 72.28),
                                                 g.cyl((inner[0], 14.80, 72.15), (xs + .16 * sd, 14.80, 72.15), .045, 14)), at=((x0 + x1) / 2, 14.2, 72.3), bevel=0)
        for z in (75.17, 75.47):
            A.screw("DI_Screw", .138, 1.30, ((x0 + x1) / 2, 14.35, z), (0, -1, 0), through=[br], into="DI_Beam")
        brs.append((br, x0, x1, xs, sd))
    # 框：左右側板、背面橫梁
    zt = near(70.95)
    side = [tuple(q) for q in (rw - u * .10)[zt:]] + [tuple(q) for q in (lw + u * .42)[zt:][::-1]]
    s = []
    for a, b in X_SIDE:
        s += [_yz(side, a, b), g.box(a, b, 13.0, 13.58, 70.20, 70.90), _yz(g.hull_circles([(*hp, .22), (*(lw[it] + u[it] * .25), .16)]), a, b),
              _yz(g.hull_circles([(*hp, .22), (14.80, 68.70, .12)]), a, b)]
    s.append(_yz(band(it, .22, .1035, .42), X_SIDE[0][0], X_SIDE[1][1]))
    fr = A.add("DI_EntranceFrame", g.union(*s), at=(20.6, *hp), parent=brs[0][0], bevel=0)
    for br, x0, x1, xs, sd in brs:
        a, b = X_SIDE[0] if sd < 0 else X_SIDE[1]
        A.pin("DI_EntrancePin", .25, (min(x0, a) - .02, *hp), (max(x1, b) + .02, *hp), through=(br, fr), parent=br)
        A.fuse(fr, g.cyl(((a + b) / 2, 14.80, 68.70), (xs + .16 * sd, 14.80, 68.70), .045, 14))
        q = [np.array((xs, 14.80, z)) for z in (68.70, 72.15)]
        _hooked(A, "DI_EntranceSpring", fr, q[0], .045, br, q[1], .045, .374, .063, 36, {})
        lt = A.add("DI_EntranceLatch", g.box(min(x0, a), max(x1, b), 13.584, 14.049, *lz), at=(x0, 13.8, 70.5), parent=br, bevel=0)
        A.screw("DI_Screw", .19, .65, ((x0 + x1) / 2, 14.35, 70.5), (0, -1, 0), through=[br], into=lt)
    # 隔片板：貼著後壁，每片兩個槽；背面鎖條壓住下面的勾耳
    p0 = near(71.36)
    pl = [tuple(q) for q in (lw + u * .002)[p0::2]] + [tuple(q) for q in (lw + u * .102)[p0::2][::-1]]
    xa, xb = X_SIDE[0][1] + .001, X_SIDE[1][0] - .001
    plate = A.add("DI_EntrancePlate", _yz(pl, xa, xb), at=(20.6, *lw[it]), parent=fr, bevel=0)
    # 槽道斜度由左到右變號：理想位置在頂端偏 ∓.046。隔片是直立平片，右半往右挪最多 .012，中心離理想位置就都 ≤ .046；
    # 字模落到隔片頂（.043）時已被螺桿往右帶了 .03，所以不會碰到。
    xd = [dx(M.drop_x(c)) + .012 * min(1.0, max(0.0, (c - 45) / 30)) for c in range(92)]
    # 隔片的固定：兩個勾耳插進板上的槽，鎖桿 I-628 穿過全部的耳把它們串住；背面的鎖條蓋住槽。抽掉鎖桿，隔片就往前（−Y）直接拔出，
    # 所以斜的那一排槽要沿壁往下多開一段，讓勾耳平移得出來。
    def slot(i, more):
        t = np.array((-u[i][1], u[i][0]))
        return [tuple(lw[i] + t * a + u[i] * d) for a, d in ((-.103 - more, -.02), (.103, -.02), (.103, .12), (-.103 - more, .12))]
    for c, x in enumerate(xd):
        for e in (e1, e2):                              # 槽跟著隔片扳過的位置走
            s = bent(c, KIND.get(c + 1, "DI_PartitionLug"), x, np.array([(0, *q) for q in band(e, .10, -.05, .085)]))
            A.cut(plate, _yz(slot(e, abs(u[e][1]) * .16), x - .024 + s.min(), x + .002 + s.max()))
    for name, e, cc, half, th in (("DI_PartitionBar", e1, (14, 35, 56, 77), .13, .09), ("DI_PartitionStrip", e2, (4, 25, 46, 67, 88), .25, .16)):
        bar = A.add(name, _yz(band(e, half, .103, .103 + th), 9.20, 32.05), at=(20.6, *lw[e]), parent=plate, bevel=0)
        for c in cc:
            A.screw("DI_PartitionScrew", .138, th + .075, (xd[c] + .125, *(lw[e] + u[e] * (.103 + th))), (0, *(-u[e])), "flat", through=[bar], into=plate)
    for c, x in enumerate(xd):
        k = KIND.get(c + 1, "DI_PartitionLug")
        A.add(k, bend(c, k, x), (x, 0, 0), parent=plate, local=True, bevel=0)
    A.cut(fr, g.hole((8.9, *lug), (9.2, *lug), .064, 16))
    A.add("DI_PartitionRod", g.cyl((9.04, *lug), (9.04 + 22 + 31 / 32, *lug), .0625, 16, ch=.01), at=(9.04, *lug), parent=fr, bevel=0)
    _tray(A, brs)


# ── 字模托盤 3 與托架 2（左）、4（右）：EP31 Fig. 11 ─────────────
TRAY_0, TRAY_1 = (13.10, 67.90), (17.80, 61.62)         # 斜板上、下緣（設計座標 Y, Z）：由 Fig. 11 的相機反算，斜約 53 度 B
TRAY_X = (9.16, 32.06)


def _tray(A, brs):
    """槽道入口掀開時接住滑落的字模。托架鎖在入口托架下端背面（EP5 45a：各兩支 1/4 吋），托盤鎖在托架的翼片上（45b：各兩支 8-32）。"""
    n, L, at = _tray_axes()
    sup = _tray_support(A, brs, n, L, at)
    # 三片板 I-5430（左，左上角有缺口）、I-5428（中）、I-5429（右）：各有一條長縫，下緣鉚在支板上（C51-2 p.358 總成圖）
    x0, x1 = TRAY_X
    w = (x1 - x0) / 3
    parts = []
    for i, name in enumerate(("DI_MatrixTrayLeft", "DI_MatrixTray", "DI_MatrixTrayRight")):
        a, b = x0 + w * i + (.012 if i else 0), x0 + w * (i + 1) - (.012 if i < 2 else 0)
        xm = (a + b) / 2
        m = _yz([at(0, -T_TRAY), at(L - .22, -T_TRAY), at(L - .22, -.0005), at(0, -.0005)], a, b)
        cut = [_yz([at(.35, -.2), at(L - 2.5, -.2), at(L - 2.5, .2), at(.35, .2)], xm - .055, xm + .055)]
        if not i:
            cut.append(_yz([at(-.1, -.2), at(.75, -.2), at(.75, .2), at(-.1, .2)], a - .1, a + .42))
        parts.append(A.add(name, g.cut(m, *cut), at=(xm, *at(L / 2)), parent=sup, bevel=0))
    # 鉚釘 I-2677：上下兩排，在兩端與每條長縫的下方；頭在板面上
    cols = [(x0 + .35, 0), *((x0 + w * (i + .5), i) for i in range(3)), (x1 - .35, 2)]
    for x, i in cols:
        for s in (L - 2.05, L - .55):
            _tray_rivet(A, "DI_TrayRivet", x, s, parts[i], sup, at, n, T_TRAY + T_SUP)
    # 板與板之間的彈簧片 I-2675：橫跨接縫，中央的鉚釘 I-2676 在接縫旁
    for i in (1, 2):
        xj = x0 + w * i
        s = 1.6
        pl = [(-.95, -.035), (-.45, -.10), (.45, -.10), (.95, -.035), (.95, .035), (.45, .10), (-.45, .10), (-.95, .035)]
        R = np.array([(1, 0, 0), (0, *(np.array(at(1)) - at(0))), (0, *n)]).T
        if np.linalg.det(R) < 0:
            pl = [(u, -v) for u, v in pl]
        xr = xj - .20                                   # 鉚在左邊那片
        leaf = g.extrude([(u + .20, v) for u, v in pl] if np.linalg.det(R) > 0 else [(u + .20, v) for u, v in pl][::-1], 0, .025)
        leaf = g.Mesh(leaf.v @ R.T + np.array((xr, *at(s, .001))), leaf.f)
        lf = A.add("DI_TraySpring", leaf if g.signed_volume(leaf) > 0 else leaf.flip(), at=(xr, *at(s, .01)), parent=parts[i - 1], bevel=0)
        _tray_rivet(A, "DI_TraySpringRivet", xr, s, parts[i - 1], lf, at, n, T_TRAY + .027)
    _pi_chute(A)


T_TRAY, T_SUP = .045, .0625                     # 板厚、支板厚（推定）
S_TB, H_TB = (.45, 1.55), 1.65                  # 托架兩支螺絲離托盤下緣的距離、在板面下的深度


def _tray_axes():
    """斜板的座標：at(s, h)＝沿斜面離上緣 s、往板的下面 h；n 為朝下的法向。"""
    p, q = np.array(TRAY_0), np.array(TRAY_1)
    L = float(np.linalg.norm(q - p))
    d = (q - p) / L
    n = np.array((d[1], -d[0]))
    if n[1] > 0:
        n = -n
    return n, L, lambda s, h=0.0: tuple(p + d * s + n * h)


def _tray_x(sd):
    """入口托架下臂的外墊（X 內側, 外側）；字模庫在 X 8.83–32.17，臂要在它的外面。"""
    return (32.25, 32.74) if sd > 0 else (8.77, 8.28)


def _tray_arm(x0, x1, sd):
    """入口托架往下延伸、鎖托盤托架的臂：Fig. 11 中托盤托架在托盤右下角外側。"""
    n, L, at = _tray_axes()
    xi, xo = _tray_x(sd)
    w = [(14.20, 68.35), (14.45, 66.8), at(L - 2.4, H_TB), at(L - .25, H_TB)]
    a, b = (x0, x1) if sd > 0 else (8.45, xi)
    m = [_yz(g.thick(w, .60, .6, cap="flat"), a, b), _yz(g.thick([at(L - 2.0, H_TB), at(L - .15, H_TB)], .60, cap="flat"), min(xi, xo), max(xi, xo))]
    return m + ([g.box(8.45, x1, 14.05, 14.35, 67.55, 68.45)] if sd < 0 else [])


def _tray_support(A, brs, n, L, at):
    """支板 I-5427（下端折出接字模的唇，兩端伸出耳片）與左右托架 I-5898、I-5425。"""
    x0, x1 = TRAY_X
    q = np.array(TRAY_1)
    h = T_SUP / 2 + .0005
    e = np.array(at(L, h))
    lip = [at(L - 2.35, h), tuple(e), (e[0] + .55, e[1] - .16), (e[0] + .55, e[1] - .86)]
    s = [_yz(g.thick(lip, T_SUP, cap="flat"), x0, x1)]
    ear = [at(L - 1.75, .0005), at(L - .35, .0005), at(L - .35, T_SUP + .0005), at(L - 1.75, T_SUP + .0005)]
    s += [_yz(ear, x0 - .80, x0 + .1), _yz(ear, x1 - .1, x1 + .62)]
    sup = A.add("DI_MatrixTraySupport", g.union(*s), at=(20.6, *q), parent="DI_MatrixTrayBracket_001", bevel=0)
    f0 = T_SUP + .002                                   # 翼片貼支板耳片的面
    for br, a, b, xs, sd in brs:
        xo = _tray_x(sd)[1]
        p0, p1 = xo + .002 * sd, xo + .142 * sd
        lo, hi = sorted((p0, p1))
        pl = g.fillet([at(L - 2.05, f0), at(L - .10, f0), at(L - .10, 2.0), at(L - 2.05, 2.0)], [0, 0, .12, .12])
        fl = [at(L - 2.05, f0), at(L - .10, f0), at(L - .10, f0 + .14), at(L - 2.05, f0 + .14)]
        xf = x1 + .12 if sd > 0 else x0 - .30             # 翼片伸向托盤
        s = [_yz(pl, lo, hi), _yz(fl, *sorted((xf, p1)))]
        if sd < 0:                                      # I-5898 是ㄇ形：另一邊再折出一片
            s.append(_yz([at(L - 2.05, 1.86), at(L - .10, 1.86), at(L - .10, 2.0), at(L - 2.05, 2.0)], lo - .32, hi))
        bk = A.add("DI_MatrixTrayBracket", g.cut(g.union(*s), g.hole((lo - .1, *at(L - 1.05, .92)), (hi + .1, *at(L - 1.05, .92)), .30, 36)),
                   at=((lo + hi) / 2, *at(L - 1, 1)), parent=br, bevel=0)
        for u in S_TB:
            A.screw("DI_TrayBracketScrew", .25, .625, (p1, *at(L - u, H_TB)), (-sd, 0, 0), "fil", through=[bk], into=br, parent=bk)
        for u in (.80, 1.20):
            A.pin("DI_TrayDowel", .125, (p1 - .01 * sd, *at(L - u, H_TB + .06)), (p1 - .51 * sd, *at(L - u, H_TB + .06)), through=(bk, br), parent=br, fit=.001)
        for u in (.70, 1.40):
            A.screw("DI_TrayScrew", .164, .25, ((x1 + .38) if sd > 0 else (x0 - .55), *at(L - u, .0005)), (0, *n), "round", through=[sup], into=bk, parent=bk)
    return sup


def _tray_rivet(A, part, x, s, a, b, at, n, grip):
    """鉚釘：頭在板面，桿的下端與下面齊平（沉孔鉚平，拆解時由頭那一側取出）。"""
    p = np.array((x, *at(s, -T_TRAY)))
    r = .055
    hd = g.turned(p, (0, *n), [(-.045, .03), (-.02, .10), (-.0005, .11), (-.0005, r), (grip - .003, r)], 20)
    it = A.add(part, hd, at=p, parent=a, bevel=0)
    d = np.array((0, *n))
    for q in (a, b):
        A.cut(q, g.hole(p - d * .1, p + d * (grip + .1), r + .001, 20))
    return it


PI_TOP, PI_MID, PI_END = (32.56, 12.60, 70.80), (32.62, 12.52, 70.05), (34.00, 11.10, 67.70)      # 滑槽中心線（設計座標）：上端、彎折處、下端 B


def _pi_chute(A):
    """雜字滑槽 J-1869（上）：接住走到分類器梁右端的雜字字模，往右下送進疊字器的管。位置由 Fig. 11（編號 12）反算。
    側翼兩支 8-32 圓頭 1/4（EP5 步驟 45）鎖在入口框右側板的外面。"""
    hx, hy, t = .26, .50, .040

    def ring(c, a, b):
        return [(c[0] - a, c[1] - b, c[2]), (c[0] + a, c[1] - b, c[2]), (c[0] + a, c[1] + b, c[2]), (c[0] - a, c[1] + b, c[2])]
    cs = (PI_TOP, PI_MID, PI_END)
    out = g.loft([ring(c, hx + t, hy + t) for c in cs])
    ext = [tuple(np.array(c) + np.array(v)) for c, v in ((PI_TOP, (-.008, .011, .1)), (PI_MID, (0, 0, 0)), (PI_END, (.0587, -.0604, -.1)))]
    inn = g.loft([ring(c, hx, hy) for c in ext])
    X = X_SIDE[1][1]
    wing = g.box(X + .002, X + .054, 12.95, 13.565, 70.20, 70.90)
    tong = g.box(PI_TOP[0] + hx, PI_TOP[0] + hx + t, 12.25, 12.95, 70.6, 71.20)     # 右壁上端高起的舌：擋住往右衝的字模
    it = A.add("DI_PiChute", g.union(g.cut(out, inn), wing, tong), at=PI_MID, parent="DI_EntranceFrame", bevel=0)
    for z in (70.38, 70.72):
        A.screw("DI_PiChuteScrew", .164, .25, (X + .054, 13.40, z), (-1, 0, 0), "round", through=[it], into="DI_EntranceFrame", parent=it)


# ── 離合器（LMP ch.19：1 皮帶輪、2 皮墊、3 彈簧、5 凸緣、7 與 8 止動塊、13 滾花輪、16 拉簧、20 配重桿、24 凸面環） ──
XB = P.BELT_RUN_X               # 皮帶中心面的世界 X：走雙槽輪的外槽（中間軸端的皮帶輪同一平面），內槽空著
X_PUL = (-.79, .45)            # 皮帶輪左右端面，相對皮帶中心面
OUT, DOG_TURN = .1015, 14.15    # 過載時凸緣退開的距離、皮帶輪帶著凸緣多轉的角度（斜面剛好頂住）
DOG_GAP = .018                  # 平常兩個止動塊斜面的軸向間隙；加大 .006 時 DOG_TURN 要加 .65 度
V_HALF, V_ANG = .133, 20.0      # V 槽在節圓處的半寬、半角；與 DR_DistPulley 相同
R_BELT = .156                   # 圓皮帶半徑（5/16 吋）


def _vee(p, x0, x1, grooves, bore):
    od, rp = P.DIST_PULLEY_D[0] / 2, P.DIST_PULLEY_D[1] / 2
    t = math.tan(math.radians(V_ANG))
    rb = rp - .17

    def w(r):
        return V_HALF + (r - rp) * t
    pr = [(x0, od - .02), (x0 + .02, od)]
    for q in grooves:
        pr += [(q - w(od), od), (q - w(rb), rb), (q + w(rb), rb), (q + w(od), od)]
    pr += [(x1 - .02, od), (x1, od - .02)]
    return g.cut(g.turned((0, *p), (1, 0, 0), pr, 96), g.hole((x0 - 1, *p), (x1 + 1, *p), bore, 40),
                 g.ring([(x1 - .40, .62), (x1 + 1, .62), (x1 + 1, .72), (x1 - .40, .72)], (0, *p), (1, 0, 0), 48))


def _dogs(back, knots, r0, r1):
    """止動塊：背面在 X＝back 的環，端面高度由 knots [(角度, X)…]（180 度一週期，線性）決定。"""
    base = sorted((a % 180.0, x) for a, x in knots)
    a0 = np.array([a for a, _ in base])
    xs = np.array([x for _, x in base])
    ang = np.unique(np.round(np.concatenate([a0, a0 + 180, np.arange(0, 360, 1.5)]), 6))
    f = np.interp(ang, np.concatenate([a0 - 180, a0, a0 + 180, a0 + 360]), np.tile(xs, 4))
    n = len(ang)
    v = []
    for a, x in zip(np.radians(ang), f):
        for r, q in ((r0, back), (r1, back), (r1, x), (r0, x)):
            v.append((q, CK[0] + r * math.cos(a), CK[1] + r * math.sin(a)))
    q = [(i * 4 + k, i * 4 + (k + 1) % 4, ((i + 1) % n) * 4 + (k + 1) % 4, ((i + 1) % n) * 4 + k) for i in range(n) for k in range(4)]
    m = g.Mesh(v, q)
    return m if g.signed_volume(m) > 0 else m.flip()


def _clutch(A):
    X = (1, 0, 0)
    b = dx(XB)
    xp1 = b + X_PUL[1]                                  # 皮帶輪右端面
    xf = xp1 + .002 + .125 + .001                       # 凸緣貼皮墊的面
    br = "DI_BracketR"
    # 左軸承：由右軸承座往前伸出的臂
    l0, l1 = X_CBL
    A.fuse(br, g.box(l0, l1, 10.45, 11.95, 74.22, 74.68), g.box(l0, l1, 10.50, 11.10, 72.5, 74.3), g.cyl((l0, *CK), (l1, *CK), .43, 36))
    # 右軸承座：鎖在梁右端底面
    x0, x1 = X_CBR
    s = [g.cyl((x0, *CK), (x1, *CK), .96, 48), _yz(g.thick([CK, (12.35, 74.75)], 1.05, cap="flat"), x0 + .15, x1 - .15),
         g.box(x0, x1, 11.78, 13.42, 74.58, 75.05), _yz(g.thick([(12.1, 73.7), (13.62, 72.05)], .42), x0, x0 + .40),
         _yz(g.thick([(12.25, 73.6), (12.55, 71.35)], .50), x0, x0 + .40)]
    cb = A.add("DI_ClutchBracket", s, at=((x0 + x1) / 2, *CK), cast=dict(fillet=.15, round_=.06, voxel=.07, adaptivity=.02))
    A.cut(cb, g.box(36, 41, 10, 15, 75.0, 76), g.box(36, x0, 9, 15, 70, 76), g.box(x1, 41, 9, 15, 70, 76))
    for x in (x0 + .26, x1 - .26):                      # 由梁的下翼上面往下鎖：座的斜撐擋在下方，從下面鎖不進去
        for y in (12.03, 13.18):
            A.screw("DI_Screw", .3125, 1.12, (x, y, 75.72), (0, 0, -1), "hex", through=["DI_Beam"], into=cb, parent="DI_Beam", spot=.4)
    for q0, q1, r, ro, par in ((l0, l1, RJ, .33, br), (x0, x1, .60, .74, cb)):
        bs = A.add("DI_ClutchBearing", g.cyl((q0, *CK), (q1, *CK), ro, 48, ch=.01, bore=r + .002), at=((q0 + q1) / 2, *CK), parent=par, bevel=0, bearing=1)
        A.cut(par, g.hole((q0 - .4, *CK), (q1 + .4, *CK), ro + .001, 48))
        xm, yo = (q0 + q1) / 2, CK[0] - (.43 if par == br else .96)     # 油孔（潤滑手冊 136）
        A.oil(par, (xm, yo, CK[1]), (0, -1, 0), depth=.30)
        A.cut(bs, g.hole((xm, yo, CK[1]), (xm, *CK), .0625, 16))
    # 軸：皮帶輪左側的凸肩同一件
    pr = [(X_GCL[0] - .02, RJ), (l1 + .06, RJ), (l1 + .06, .42), (b + X_PUL[0] - .006, .42), (b + X_PUL[0] - .006, RJ), (X_KNOB[1] - .05, RJ)]
    sh = A.add("DI_ClutchShaft", g.turned((0, *CK), X, pr, 40), at=(X_GCL[0], *CK), bevel=0)
    A.drive(sh, "rx", "drive", lambda t: W_SCREW * t, [0, 1], extend=True)
    A.turn(sh, X)
    pu = A.add("DI_ClutchPulley", _vee(CK, b + X_PUL[0], xp1, (b - P.BELT_GROOVE, b), RJ + .003), at=(b, *CK), parent="DI_Beam", bevel=0)
    A.drive(pu, "rx", "drive", lambda t: P.RPM["dist_clutch"] * 6 * t, [0, 1], extend=True)
    A.turn(pu, X)
    zo = CK[1] + P.DIST_PULLEY_D[1] / 2 - .17           # 皮帶輪油孔在內側那條空溝的溝底，平常用螺絲塞住（潤滑手冊 138）
    A.oil(pu, (b - P.BELT_GROOVE, CK[0], zo), (0, 0, 1), d=.09, depth=zo - CK[1] - RJ + .01)
    A.screw("DI_Screw", .125, .20, (b - P.BELT_GROOVE, CK[0], zo), (0, 0, -1), "set", into=pu, parent=pu)
    # 凸緣 5：圓盤、四凸面環 24、穿過軸承的長筒
    lobe = [(CK[0] + r * math.cos(a), CK[1] + r * math.sin(a)) for a in np.linspace(0, 2 * math.pi, 72, endpoint=False) for r in (.80 + .06 * math.cos(4 * a),)]
    xe, xs = X_KNOB[0] - .45, X_KNOB[0] - 1.63          # 筒右端、彈簧 3 的座
    xl = x0 - .50                                       # 凸面環 24 左面
    fl = g.cut(g.union(g.cyl((xf, *CK), (xf + .25, *CK), 1.60, 96, ch=.02), g.cyl((xf + .2, *CK), (xf + .50, *CK), .90, 48), _yz(lobe, xl, xl + .25),
                       g.cyl((xf + .4, *CK), (xe, *CK), .60, 56)),
               g.hole((35, *CK), (41, *CK), RJ + .002, 40), g.hole((35, *CK), (xf + .372, *CK), .700, 56), g.hole((xs, *CK), (41, *CK), .325, 40))
    fg = A.add("DI_ClutchFlange", fl, at=(xf, *CK), bevel=0)
    A.oil(fg, (xf + .43, CK[0], CK[1] + .90), (0, 0, 1), d=.07, depth=.66)       # 潤滑手冊 139
    A.add("DI_ClutchWasher", g.cyl((xp1 + .002, *CK), (xp1 + .127, *CK), 1.5625, 96, bore=.75), at=(xp1, *CK), bevel=0)
    # 止動塊 7（軸上）、8（凸緣內）：斜面互推；軸被卡住時把凸緣推離皮帶輪
    a, c, h = xp1 + .20, xp1 + .34, .12                  # 軸塊底面、凸緣塊底面、齒高
    k = 13.0 / h                                        # 斜面：度／吋
    sb = [(-13, a), (0, a + h), (60, a + h), (73, a)]
    top = (c - (a + h) - DOG_GAP) * k
    fb = [(top, c), (top - h * k, c - h), (-70, c - h), (-83, c)]
    A.add("DI_StopBlockShaft", _dogs(xp1 + .03, sb, g.outer(RJ + .001, 40), .66), at=(a, *CK), bevel=0)
    A.add("DI_StopBlockFlange", _dogs(xf + .371, fb, .27, .698), at=(c, *CK), parent=fg, bevel=0)
    # 滾花輪 13 固定在軸端；彈簧 3 頂著它，把凸緣壓向皮帶輪
    kx = X_KNOB
    n = 48
    kn = [(CK[0] + r * math.cos(t), CK[1] + r * math.sin(t)) for i in range(n) for t, r in ((2 * math.pi * i / n, 1.0), (2 * math.pi * (i + .5) / n, .955))]
    kb = A.add("DI_Knob", g.cut(g.union(_yz(kn, kx[0] + .12, kx[1] - .12), g.cyl((kx[0], *CK), (kx[1], *CK), .955, 64, ch=.04)),
                                g.hole((38, *CK), (42, *CK), RJ + .001, 40)), at=(dx(P.DIST_KNOB[0]), *CK), bevel=0, handle=1)
    A.spring("DI_ClutchFlangeSpring", fg, (xs, *CK), kb, (kx[0], *CK), .576, .049, 8, {}, ends="closed")
    cl = A.add("DI_ClutchCollar", g.cyl((xe - .18, *CK), (xe, *CK), 1.02, 56, ch=.02, bore=.601), at=(xe - .1, *CK), parent=fg, bevel=0)
    A.screw("DI_Screw", .125, .42, (xe - .09, CK[0], CK[1] + 1.02), (0, 0, -1), "set", through=[cl], into=fg)
    for a0 in (-30.0, 150.0):                           # 拉簧 16：讓兩個止動塊的斜面保持貼合
        q = [np.array((kx[0] - .22, CK[0] + .84 * math.cos(math.radians(t)), CK[1] + .84 * math.sin(math.radians(t)))) for t in (a0, a0 + 60)]
        A.fuse(cl, g.cyl(q[0] - (.26, 0, 0), q[0] + (.05, 0, 0), .045, 14))
        A.fuse(kb, g.cyl(q[1] - (.05, 0, 0), q[1] + (.25, 0, 0), .045, 14))
        _hooked(A, "DI_ClutchSpring", cl, q[0], .045, kb, q[1], .045, .218, .032, 14, {})
    # 配重桿 20：槽道入口打開時，螺絲 22 頂住凸面環 24
    pv = (12.55, 71.35)
    ly = (xl - .03, xl + .28)
    xm, xq = xl + .125, xl - .31                        # 桿的中面、平衡彈簧的平面
    s = [_yz(g.hull_circles([(*pv, .26), (12.50, CK[1], .20)]), *ly), _yz(g.hull_circles([(*pv, .26), (13.62, 71.10, .17)]), *ly),
         _yz(g.hull_circles([(13.62, 71.10, .17), (14.30, 70.98, .34)]), *ly)]
    lv = A.add("DI_ClutchLever", g.union(*s), at=(xm, *pv), bevel=.01)
    A.pin("DI_ClutchPin", .25, (ly[0] - .04, *pv), (x0 + .35, *pv), through=(lv, cb), parent=cb)
    A.screw("DI_Screw", .25, .78, (xm, 12.70, CK[1]), (0, -1, 0), through=[lv], parent=lv, spot=.3)
    A.fuse(lv, g.cyl((xq - .16, 13.62, 71.10), (ly[0] + .08, 13.62, 71.10), .045, 14))
    # 上掛點是壓入鑄件的獨立銷（太細，fuse 進鑄件會在重網格時消失）
    A.pin("DI_ClutchPin", .09, (xq - .16, 13.62, 71.95), (x0 + .25, 13.62, 71.95), through=(cb,), parent=cb, fit=.001)
    _hooked(A, "DI_ClutchBalanceSpring", lv, np.array((xq, 13.62, 71.10)), .045, cb, np.array((xq, 13.62, 71.95)), .045, .437, .063, 3, {})
    _belt(A.raw)


def _belt(A):
    """交叉圓皮帶（世界座標）：一端在分類器群，另一端在中間軸。兩股在交叉處沿 X 錯開。"""
    c1, c2 = np.array(P.DIST_KNOB[1:], float), np.array(P.INTER_AXIS, float)
    r = P.DIST_PULLEY_D[1] / 2 + (R_BELT / math.cos(math.radians(V_ANG)) - V_HALF) / math.tan(math.radians(V_ANG)) + .002
    d = c2 - c1
    D = float(np.hypot(*d))
    u = d / D
    n = np.array((-u[1], u[0]))
    s = 2 * r / D
    mp, mm = u * s + n * math.sqrt(1 - s * s), u * s - n * math.sqrt(1 - s * s)

    def arc(c, m0, mid, m1):
        a0, am, a1 = (math.atan2(q[1], q[0]) for q in (m0, mid, m1))
        d1 = (am - a0 + math.pi) % (2 * math.pi) - math.pi
        d2 = (a1 - am + math.pi) % (2 * math.pi) - math.pi
        return [(XB, c[0] + r * math.cos(a0 + d1 * t), c[1] + r * math.sin(a0 + d1 * t)) for t in np.linspace(0, 1, 28)] + \
               [(XB, c[0] + r * math.cos(am + d2 * t), c[1] + r * math.sin(am + d2 * t)) for t in np.linspace(0, 1, 28)[1:]]

    def run(p, q, off):
        return [(XB + off * math.sin(math.pi * t) ** 2, *(p + (q - p) * t)) for t in np.linspace(0, 1, 26)[1:-1]]
    pts = arc(c1, mp, -u, mm) + run(c1 + mm * r, c2 - mm * r, .175) + arc(c2, -mm, u, -mp) + run(c2 - mp * r, c1 + mp * r, -.175)
    # 皮帶軟、在接頭處解開就拿得下來；剛體的一整圈卻永遠脫不出 V 槽，所以分成兩段：
    # 各包住一個輪子的 180 度再加一股直線，沿自己那股直線的方向就能脫開
    na, nr, k = 55, 24, 4                               # 弧、直線段的點數；接縫離切點 k 格（約 14 度）
    up, dn = pts[k:na + nr + k + 1], pts[na + nr + k:] + pts[:k + 1]
    v1, v2 = (c2 - mm * r) - (c1 + mm * r), (c1 + mp * r) - (c2 - mp * r)
    v1, v2 = v1 / np.linalg.norm(v1), v2 / np.linalg.norm(v2)
    a = math.radians(7)                                 # 再偏 7 度，離開自己那股直線
    v1, v2 = (np.array((q[0] * math.cos(a) - q[1] * math.sin(a), q[0] * math.sin(a) + q[1] * math.cos(a))) for q in (v1, v2))
    for q, c, w in ((up, c1, -v1), (dn, c2, -v2)):
        q = [np.array(p) for p in q]
        for k, j in ((0, 1), (-1, -2)):                 # 兩段各退 .006：弧上相鄰兩節差 3.6 度，端面斜著相對，退太少外緣會重疊
            q[k] = q[k] + (q[j] - q[k]) * .006 / np.linalg.norm(q[j] - q[k])
        q = [tuple(p) for p in q]
        A.route(A.add("DI_Belt", g.sweep(q, g.circle(0, 0, R_BELT, 14), ref=(1, 0, 0)), at=(XB, *c), bevel=0), [(0, *(w * 6))])
    A.route("DI_ClutchPulley", [(0, *(v1 * 6))])
    A.touch("DI_Belt", "DI_ClutchPulley", "圓皮帶壓在 V 槽裡", .30)
    if "DR_DistPulley" in A.bom:
        A.touch("DI_Belt", "DR_DistPulley", "圓皮帶壓在 V 槽裡", .30)


def safety(name):
    """distributor_stop：前下螺桿被字模卡住（LMP p.267）。

    下齒輪與兩支上螺桿繼續轉，小拉簧 31 被拉開；下環落後 88 度時，兩個螺旋環的外緣互相頂住，離合器軸停轉。
    皮帶輪仍帶著凸緣轉過約 14 度，止動塊斜面把凸緣推開 OUT，皮墊離開皮帶輪。
    """
    if name != "distributor_stop":
        raise KeyError(name)
    t = 356.0 / W_SCREW                                 # 上環的外緣正好轉到兩軸之間
    lag = 88.0
    return {"state": {"drive": t},
            "over": {"DI_ScrewFrontLower": {"rx": -W_SCREW * t + lag}, "DI_GearLower": {"rx": -lag}, "DI_ClutchFlange": {"x": OUT, "rx": DOG_TURN}},
            "contacts": [("DI_AutomaticUpper", "DI_AutomaticLower"), ("DI_StopBlockShaft", "DI_StopBlockFlange")],
            "clear": [("DI_ClutchWasher", "DI_ClutchPulley")],
            "normal": [("DI_AutomaticUpper", "DI_AutomaticLower"), ("DI_StopBlockShaft", "DI_StopBlockFlange")],
            "skip": ["DI_AutomaticSpring_001", "DI_AutomaticSpring_002", "DI_ClutchSpring_001", "DI_ClutchSpring_002", "DI_ClutchFlangeSpring"]}


def build(A):
    A = _Local(A)
    _beam(A)
    _bars(A)
    _bracket_l(A)
    _bracket_r(A)
    _screws(A)
    _guides(A)
    _box(A)
    _lift(A)
    _shifter(A)
    _entrance(A)
    _clutch(A)
    for s in A.raw.springs:         # 兩端不動的彈簧不需要長度形狀鍵（留著時 Blender 會以預設值 1 顯示，長度多 1 吋）
        if not s["moving"] and s["item"].startswith("DI_"):
            A.raw.items[s["item"]].keys.clear()
