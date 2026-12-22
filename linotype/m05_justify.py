"""05 夾口與齊行：夾口架、左右夾口與楔、齊行橫桿、兩推桿、兩長桿、彈簧、安全停機。

外形依 LMP Figs. 6-11、7-10、9-11、2-11，C52 印刷 p.8–23、162–163，EP31 Fig. 1、6；尺寸與取捨見 docs/modules/05.md。
正常位置＝cam 0：推桿在下（比撐緊時低 JU.STROKE）、夾口鬆開 .012。

座標：夾口架這一群（_frame、_rods、_jaws）用「夾口座標」繪製——X 同世界，Y、Z 以字模行平面 Y_L＝−17.00、
夾口蓋頂 Z_CAP＝34.72 為基準；Front 把它平移到 params 的實際位置。軸、托墊、橫桿等由 params／kin 決定的點，
先用 loc() 換成夾口座標。長桿跨兩群，路徑各點分別掛在齊行軸、驅動軸、台面、夾口架軸上。
"""
import math

import numpy as np

from . import geom as g
from . import kin as K
from . import params as P
from . import path as W
from .m11_frame import SPRING_AT, SPRING_SEAT

JU = K.JU
OFF = np.array((0.0, P.Y_L + 17.00, P.Z_CAP - 34.72))      # 夾口座標 → 世界


def loc(p):
    """世界 (Y, Z) → 夾口座標。"""
    return p[0] - OFF[1], p[1] - OFF[2]


class Front:
    """在夾口座標中登錄零件與加工；其餘宣告直接轉給 Asm。"""

    def __init__(self, A):
        self.A = A

    def __getattr__(self, k):
        return getattr(self.A, k)

    @staticmethod
    def s(m):
        return [x.move(*OFF) for x in m] if isinstance(m, (list, tuple)) else m.move(*OFF)

    def add(self, part, mesh, at, minus=(), **kw):
        return self.A.add(part, self.s(mesh), np.add(at, OFF), minus=self.s(list(minus)), **kw)

    def cut(self, it, *t):
        self.A.cut(it, *self.s(t))

    def fuse(self, it, *t):
        self.A.fuse(it, *self.s(t))

    def screw(self, part, d, L, p, n, *a, **kw):
        return self.A.screw(part, d, L, np.add(p, OFF), n, *a, **kw)

    def joint(self, a, b, p, name=""):
        self.A.joint(a, b, np.add(p, OFF), name)

    def spring(self, part, a, pa, b, pb, *q, **kw):
        return self.A.spring(part, a, np.add(pa, OFF), b, np.add(pb, OFF), *q, **kw)


XL, XR = JU.X_ROD
PY, PZ = JU.PIVOT
VY, VZ = loc(P.VISE_SHAFT)
PADW = K.rot(JU.PAD1, JU.lever("vc", 0), JU.PIVOT)          # cam 0 時長桿托墊圓心（世界）
PADC = loc(PADW)
Z0 = P.Z_JBAR - JU.STROKE - OFF[2]  # 橫桿頂面在 cam 0 的高度
YR = -17.62                         # 推桿軸線
YB = -17.662                        # 夾口架後面（B 的定位座、抵擋塊貼在這一面）
YF = -20.65                         # 夾口架前面（D 的導條座面）
Z_TOP = 32.80                       # 夾口架頂面＝夾口蓋底面
XW = -8.35                          # 楔桿 X
YW = -19.40                         # 楔與調整桿的 Y
Z_ADJ = 33.55                       # 調整桿軸線高
W_UP = .25                          # 楔上升量
TAPER = .012 / W_UP
KV = K.knots("vise_closing", step=1.0)
KB = sorted(set(KV) | set(K.knots("justification", step=1.0)))
X1 = P.X_RJAW - P.MEASURE           # 左夾口右端（固定邊）


def rod(which):
    return lambda t: JU.rod(which, t) - JU.rod(which, 0)


def wedge_z(t):
    """楔上升量：閉合桿的爪抬起後，彈簧把楔往上拉，到夾口貼住行端為止。"""
    return min(W_UP, JU.rod("vc", t) + JU.STROKE)


def jaw_left(t):
    return -.012 + TAPER * wedge_z(t)


def bar_tilt(t):
    """橫桿傾角（度）：右銷跟右推桿走，頂面在間隔楔處恰等於 path.jbar_z。"""
    x = W._sb_x()
    dz = W.jbar_z(t, x) - W.jbar_z(t, XR)

    def f(a):
        s, c = math.sin(math.radians(a)), math.cos(math.radians(a))
        u = (x - XR - .75 * s) / c
        return -u * s + .75 * c - .75 - dz
    return 0.0 if abs(dz) < 1e-9 else K.solve(f, -15.0, 15.0)


def ycyl(x, z, y0, y1, r, **kw):
    return g.cyl((x, y0, z), (x, y1, z), r, **kw)


def zcyl(x, y, z0, z1, r, **kw):
    return g.cyl((x, y, z0), (x, y, z1), r, **kw)


def zhole(x, y, z0, z1, r, n=None):
    return g.hole((x, y, z0), (x, y, z1), r, n)


# ── 夾口架、蓋、軸 ───────────────────────────────────────────
HUB_L, HUB_R = (-9.50, -8.70), (-.80, .14)      # 下轂：避開鍋腳（−9.6 左、.2 右）與兩長桿的叉
LEG_L, LEG_R = (-9.95, -8.66), (-.90, .75)


def _frame(A):
    A.add("JU_ViseShaft", g.cyl((-13.05, VY, VZ), (3.35, VY, VZ), P.SHAFT_D["vise"] / 2, 48, ch=.04), (-4.8, VY, VZ), bevel=0)
    side = g.fillet([(-17.6, 32.9), (YF, 32.9), (YF, 17.6), (VY - 3.5, VZ + 1.6), (VY - 1.0, VZ - .7), (VY + 1.0, VZ - .7), (VY + 1.0, VZ + .6),
                     (VY - .9, VZ + 2.2), (-17.6, 18.0)], [0, 0, 2.2, 1.5, .8, .9, .9, 1.2, 1.5])
    s = []
    for leg, hub in ((LEG_L, HUB_L), (LEG_R, HUB_R)):
        up = g.common(g.ex("x", side, *leg), g.box(-14, 2, -22, -17, 18.4, 34))
        s += [up, g.ex("x", side, *hub), g.cyl((hub[0], VY, VZ), (hub[1], VY, VZ), 1.12, 48)]
    s += [g.box(-13.75, 1.40, YF, -17.60, 31.35, 32.86),                    # 上橫梁
          g.ex("y", [(-13.6, 31.5), (-9.4, 31.5), (-9.4, 27.6)], -19.6, -18.7),  # 左端托肋
          g.box(-9.4, .3, -20.4, -17.60, 22.55, 24.55),                     # 中橫梁（推桿上導座）
          g.box(-9.4, .3, -20.4, -17.60, 19.00, 20.30)]                     # 下橋（推桿下導座）
    for x in (XL, XR):
        s += [zcyl(x, YR, 22.35, 24.85, .64), zcyl(x, YR, 18.75, 20.60, .64)]
    m = [g.box(-9.55, -9.05, -21, -18.3, 25.2, 30.8), g.box(-.45, .30, -21, -18.3, 25.2, 30.8),      # 腿內減重槽（前方開口）
         g.box(-6.2, -3.8, -19.7, -17.0, 22.9, 24.2)]
    f = A.add("JU_ViseFrame", s, (-4.7, VY, VZ), minus=m, cast=dict(fillet=.32, round_=.10, voxel=.105))
    cuts = [g.box(-15, 3, -22, -16, Z_TOP, 33.5), g.box(-15, 3, -22.5, YF, 21.0, 34),
            g.hole((-11, VY, VZ), (2, VY, VZ), P.SHAFT_D["vise"] / 2 + .003, 48)]
    # 後面銑平，只留推桿導座凸出
    cuts += [g.box(a, b, YB, -16, 18.3, 34) for a, b in ((-15, XL - .66), (XL + .66, XR - .66), (XR + .66, 3))]
    cuts += [g.box(x - .66, x + .66, YB, -16, z0, z1) for x in (XL, XR) for z0, z1 in ((24.80, 34), (20.55, 22.40))]
    for x in (XL, XR):
        cuts += [zhole(x, YR, 18, 26, .3145, 28), g.box(x - .47, x + .47, -18.12, -17, 24.75, 33)]
    zb = VZ + 5.3
    cuts += [g.box(-15, HUB_L[0] - .01, -17.5, VY + 2.2, VZ - 2, zb - .3), g.box(HUB_L[1] + .01, HUB_R[0] - .01, -17.6, VY + 2.2, VZ - 2, zb),
             g.box(HUB_R[1] + .01, 3, -17.5, VY + 2.2, VZ - 2, zb - .3)]
    A.cut(f, *cuts)

    # 夾口蓋：下方空腔容納夾口座、楔與調整桿；後緣下方的縫讓夾口的腳滑動
    c = g.box(-13.8, 1.40, -20.85, -17.95, Z_TOP, 34.72)
    cap = g.cut(c, g.box(-13.45, 1.05, -20.45, -18.36, 32.0, 34.36), g.box(-8.95, 1.05, -18.5, -17, 32.0, 33.40))
    cap = A.add("JU_ViseCap", cap, (-6.2, -19.4, 34.72), bevel=.05)
    for x in (-13.15, .75):
        for y in (-20.05, -18.75):
            A.fuse(cap, zcyl(x, y, Z_TOP, 34.5, .29, n=24))
            A.screw("JU_ViseCapScrew", .375, 2.125, (x, y, 34.72), (0, 0, -1), "fil", through=[cap], into=f, parent=cap, seat=.27)
    return f, cap


# ── 推桿、齊行橫桿 ───────────────────────────────────────────
def _rods(A, f):
    zc = PADC[1] + JU.PAD_R             # 環肩底面＝托墊頂
    out = []
    for part, x, w in (("JU_RodFirst", XL, "vc"), ("JU_RodSecond", XR, "ju")):
        body = [zcyl(x, YR, PADC[1] - .75, Z0 - 1.515, .3125, n=28, ch=.03), zcyl(x, YR, zc, zc + .34, .55, n=40, ch=.03)]
        if w == "vc":                       # 左推桿上端削扁，前面貼著橫桿
            body = [g.union(*body, g.box(x - .30, x + .30, -17.93, -17.565, Z0 - 1.75, Z0 - .40),
                            ycyl(x, Z0 - .75, -17.75, -16.86, .1875, n=24))]
        it = A.add(part, g.union(*body), (x, YR, zc), parent=f, bevel=0)
        A.drive(it, "z", "cam", rod(w), KB)
        out.append(it)
    r1, r2 = out
    zp = Z0 - .75
    blk = g.union(g.box(XR - .42, XR + .42, -18.06, -17.18, Z0 - 2.2, Z0 - 1.535), g.box(XR - .42, XR + .42, -18.06, -17.565, Z0 - 2.15, Z0 - .40),
                  ycyl(XR, zp, -17.75, -16.86, .1875, n=24))
    blk = A.add("JU_BarStudBlock", g.cut(blk, zhole(XR, YR, Z0 - 3, Z0 - 1.51, .3135, 28)), (XR, YR, Z0 - 1.85), parent=r2, bevel=0)
    # 橫桿：右端圓孔、左端長孔。水平時左端由斜撐托住；左推桿先升時，左銷頂住長孔上緣把左端抬高
    slot = g.ex("y", g.rrect(XL - .32, zp - .192, XL + .25, zp + .243, .06), -18, -16)
    prof = g.fillet([(-7.95, Z0 - 1.29), (-1.10, Z0 - 1.29), (-1.10, Z0), (-7.95, Z0)], [.25, .25, 0, 0])
    b = A.add("JU_Bar", g.cut(g.ex("y", prof, -17.555, -16.90), slot, g.hole((XR, -18, zp), (XR, -16, zp), .1895, 28)),
              (XR, -17.2, zp), parent=r2, bevel=.012)
    A.drive(b, "ry", "cam", bar_tilt, KB)
    A.turn(b, (0, 1, 0))
    A.joint(b, blk, (XR, -17.2, zp), "橫桿右銷")
    # 斜撐：夾在右推桿上，上端在橫桿左段下方托住它；兩桿不同步、左端先升時暫時離開
    z1 = Z0 - 1.29 - .002
    zb = Z0 - 4.0
    br = g.union(g.box(XR - .52, XR + .52, -17.56, -17.10, zb - .4, zb + .4), zcyl(XR, YR, zb - .4, zb + .4, .52, n=32),
                 g.ex("y", g.thick([(XR, zb), (-6.25, z1 - .30)], [.62, .40]), -17.50, -17.12),
                 g.box(-6.60, -5.95, -17.50, -16.95, z1 - .5, z1))
    br = g.cut(br, zhole(XR, YR, zb - 1, zb + 1, .3135, 28), g.box(XR - .03, XR + .03, -18.3, YR, zb - 1, zb + 1), g.box(-8, -1, -18, -16, z1, z1 + 1.5))
    A.add("JU_Brace", br, (XR, YR, zb), parent=r2, bevel=.015)
    return r1, r2, b


# ── 兩長桿、滾子、彈簧（世界座標；跨後側軸群與夾口架群） ─────────────
def _arm():
    """cam 0 時長桿中心線與寬度：齊行軸 → 驅動軸下方 → 台面上方 → 跨過夾口架軸 → 托墊後方。"""
    (dy, dz), bt, (vy, vz) = P.DRIVE_AXIS, P.BASE_TOP, P.VISE_SHAFT
    return g.thick([(PY, PZ), (PY - 3.4, PZ - .75), (dy + .45, dz - 2.02), (dy - .70, dz - 1.90), (dy - 1.9, bt + .52), (0.0, bt + .56), (-8.7, bt + .54),
                    (vy + 4.6, vz + 5.0), (vy + 1.8, vz + 2.7), (vy - .05, vz + 1.45), (vy - 1.12, vz + .30), (vy - 1.16, PADW[1] + .05)],
                   [1.25, 1.0, .80, .80, .88, .94, .94, 1.0, 1.0, .86, .66, .60])


def _levers(A):
    sx = P.JUST_SHAFT_X
    A.add("JU_LeverShaft", g.cyl((sx[0], PY, PZ), (sx[1], PY, PZ), P.SHAFT_D["just"] / 2, 48, ch=.04), (-3.0, PY, PZ), bevel=0)
    arm = _arm()
    vy = P.VISE_SHAFT[0]
    yp, zp = PADW
    out = []
    zs, zt = SPRING_SEAT + .32, P.BASE_TOP - .35            # 彈簧下、上座面
    spec = (("JU_ViseClosingLever", "JU_ViseClosingRoll", "JU_ViseClosingSpring", "vc", 4, (-12.40, -9.45), XL, SPRING_AT[0],
             [(-10.50, PY + 1.1), (-9.60, PY + 1.1), (-9.60, 8.0), (-8.02, -1.5), (-8.02, -9.4), (-6.10, vy + 2.6), (-6.10, yp - 1), (-8.45, yp - 1), (-8.45, vy + 1.6), (-9.40, vy + 3.6), (-9.40, -2.5), (-10.50, 5.5)],
             (-8.45, -6.10), .3125),
            ("JU_JustificationLever", "JU_JustificationRoll", "JU_JustificationSpring", "ju", 5, (-9.30, -1.60), XR, SPRING_AT[1],
             [(-2.55, PY + 1.1), (-1.65, PY + 1.1), (-1.65, vy + 4.4), (-.92, vy + 2), (-.92, yp - 1), (-2.88, yp - 1), (-2.88, vy + 2), (-2.55, vy + 4.4)],
             (-2.88, -.92), .34375))
    for part, roll, spr, w, k, hub, xr, (xa, ys), plan, pad, wire in spec:
        ry, rz = JU.roll(w, 0)
        cx0, cx1 = P.CAM_X[k]
        s = [g.common(g.ex("x", arm, -14, 2), g.ex("z", g.ccw(plan), zp - 3, PZ + 3)), g.cyl((hub[0], PY, PZ), (hub[1], PY, PZ), 1.10, 48),
             g.cyl((pad[0], yp, zp), (pad[1], yp, zp), JU.PAD_R, 40),
             g.box(*pad, yp, vy - .9, zp - .30, zp + .30), zcyl(xa, ys, zt - .1, zt + .70, 1.22, n=40)]
        if w == "vc":                               # 懸臂短軸在滾子左側
            s.append(g.ex("x", g.hull_circles([(ry, rz, .50), (ry, zt + .5, .62)]), -10.50, cx0 - .01))
        else:                                       # 滾子兩側的夾板直接接到長轂；彈簧座由臂側伸出
            for a, b in ((cx0 - .15, cx0 + .06), (cx1 - .05, cx1 + .21)):
                s.append(g.ex("x", g.hull_circles([(ry, rz, .42), (PY, PZ, 1.05)]), a, b))
        cut = [g.hole((hub[0] - 1, PY, PZ), (hub[1] + 1, PY, PZ), P.SHAFT_D["just"] / 2 + .003, 48),
               g.box(xr - .36, xr + .36, yp - 2, vy - 1.32, zp - 1, zp + .52),
               g.box(xr - .60, xr + .60, yp - 2, vy - .80, zp + JU.PAD_R + .002, zp + 4.5),
               g.box(xa - 2, xa + 2, ys - 1.6, ys + 1.6, zt - 1.5, zt)]
        if w == "vc":
            cut.append(g.box(XW - .50, XW + .20, yp - 2, vy - 1.32, zp - 1, zp + 4.5))
        lev = A.add(part, g.cut(g.union(*s), *cut), (hub[0] / 2 + hub[1] / 2, PY, PZ), bevel=.05, mat="CastIronPaint")
        A.drive(lev, "rx", "cam", lambda t, w=w: JU.lever(w, t) - JU.lever(w, 0), KB)
        A.turn(lev, (1, 0, 0))
        a, b = cx0 + .08, cx1 - .08
        r = A.add(roll, g.cyl((a, ry, rz), (b, ry, rz), JU.ROLL_R, 96, ch=.02, bore=.252), ((a + b) / 2, ry, rz), parent=lev, bevel=0)
        A.drive(r, "rx", "cam", lambda t, k=k: K.spin(k, t), np.arange(0, 361, 1.0))
        A.turn(r, (1, 0, 0))
        A.fuse(lev, g.cyl(((-10.3 if w == "vc" else cx0 - .1), ry, rz), ((b if w == "vc" else cx1 + .1), ry, rz), .25, 32))
        cam = "DR_Cam04ViseClosing" if k == 4 else "DR_Cam05Justification"
        A.cam(k, cam, r, JU.ROLL_R)
        A.touch(roll, cam, "滾子貼著凸輪", .05)
        # 彈簧與調整座
        D = (2.875 if w == "ju" else 2.75) - wire
        ad = g.union(zcyl(xa, ys, zs - 1.62, zs - .2, .4375, n=32, ch=.05), zcyl(xa, ys, zs - .29, zs, 1.36, n=48),
                     zcyl(xa, ys, zs - .1, zs + .20, D / 2 - wire / 2 - .07, n=56, ch=.05))
        A.add("JU_SpringAdjuster", ad, (xa, ys, zs), bevel=0)
        A.cut("FR_Base", zhole(xa, ys, zs - 1.82, zs + .8, .4395, 32), zcyl(xa, ys, SPRING_SEAT, zs + 1.8, 1.50, n=48))
        A.spring(spr, "FR_Base", (xa, ys, zs - .006), lev, (xa, ys + .035, zt + .006), D, wire, 17 if w == "ju" else 14, {"cam": KB}, ends="closed")
        A.touch("JU_SpringAdjuster", spr, "桿擺動時彈簧歪斜 .34 度，端圈一側壓在座上", .10)
        A.touch(part, spr, "桿擺動時彈簧歪斜 .34 度，端圈一側壓在座上", .10)
        out.append(lev)
    A.touch("JU_ViseClosingLever", "JU_RodFirst", "叉端托墊頂起左推桿（滑動接觸）", .05)
    A.touch("JU_JustificationLever", "JU_RodSecond", "叉端托墊頂起右推桿（滑動接觸）", .05)
    A.touch("JU_ViseClosingLever", "JU_Wedge","叉端托墊壓下夾口楔（滑動接觸）", .05)
    return out


# ── 夾口、楔、行長調整 ───────────────────────────────────────
def _jaw(x0, x1):
    """夾口：後段伸進前後夾板之間夾住行端，腳部在前夾板下方往前伸到座上。"""
    return g.union(g.box(x0, x1, -17.245, -16.735, 33.30, 34.395), g.box(x0, x1, -18.34, -17.10, 32.803, 33.31))


def _jaws(A, f, cap):
    # 左：楔 → 楔塊 → 調整桿 → 定位銷 → 左夾口座 → 左夾口
    zm = 33.5
    xf = lambda z: XW + .15 - TAPER * (z - zm)           # 楔的斜面（cam 0，下寬上窄）
    zl, zh = 32.62, 34.02
    head = g.ex("y", [(XW - .157, zl), (xf(zl), zl), (xf(zh), zh), (XW - .157, zh)], YW - .42, YW + .42)
    bent = g.rod([(XW, YR, PADC[1] - .95), (XW, YR, 20.75), (XW, YW, 22.05), (XW, YW, 32.8)], .155, .35, 20)
    zc = PADC[1] - JU.PAD_R
    w = A.add("JU_Wedge", g.union(head, bent, zcyl(XW, YR, zc - .22, zc, .34, n=32, ch=.02), g.box(XW + .10, XW + .16, YW, YW + .62, 26.42, 26.55), g.cyl((XW - .10, YW + .55, 26.4925), (XW + .13, YW + .55, 26.4925), .062, 16)),
              (XW, YW, zm), parent=f, bevel=0)
    A.drive(w, "z", "cam", wedge_z, KV)
    A.cut(f, zhole(XW, YR, 18, 20.6, .157, 24), zhole(XW, YW, 22.2, 33, .157, 24), g.box(XW - .2, XW + .30, YW - .46, YW + .46, 32.30, 33))
    A.spring("JU_WedgeSpring", f, (XW, YW + .55, 30.8), w, (XW, YW + .55, 26.4), .34, .045, 38, {"cam": KV}, ends="hook")
    A.cut(f, g.box(XW - .22, XW + .22, YW + .30, YW + .80, 30.5, 31.5))
    br = g.union(g.box(XW - 1.45, XW - .1575, YW - .55, YW + .55, Z_TOP + .002, 34.2), g.box(XW - .2, XW + .75, YW + .43, YW + .56, Z_TOP + .002, 34.2))
    br = A.add("JU_WedgeBracket", g.cut(br, g.hole((XW - 2, YW, Z_ADJ), (XW - .4, YW, Z_ADJ), .3145, 28)), (XW - .8, YW, Z_TOP), parent=f, bevel=.03)
    ze = Z_ADJ + .03
    bush = g.cut(g.cyl((XW - 1.95, YW, Z_ADJ), (XW - .45, YW, Z_ADJ), .3125, 32, ch=.02), g.hole((XW - 3, YW, ze), (XW, YW, ze), .189, 24))
    A.add("JU_AdjustBushing", bush, (XW - 1.4, YW, Z_ADJ), parent=br, bevel=0)
    knob = g.turned((XW - .5, YW, ze), (-1, 0, 0), [(0, .1865), (1.46, .1865), (1.46, .30), (1.60, .30), (1.60, .1865), (5.62, .1865), (5.62, .50), (5.70, .54), (6.25, .54), (6.32, .48)], 40)
    A.add("JU_AdjustKnob", knob, (XW - 6.4, YW, ze), parent=br, bevel=0, handle=1)
    A.cut(cap, g.hole((-14.5, YW, ze), (-13, YW, ze), .195, 28))

    x0 = -7.62
    wb = g.ex("y", [(xf(33.0) + .0005, 33.0), (x0, 33.0), (x0, 34.0), (xf(34.0) + .0005, 34.0)], YW - .40, YW + .40)
    # 調整桿：每 1/2 em 一條圓槽
    em2 = P.POINT * 6
    pr, x = [(0, .25)], .55
    while x < 3.55:
        pr += [(x - .021, .25), (x - .021, .205), (x + .021, .205), (x + .021, .25)]
        x += em2
    pr += [(3.75, .25)]
    ar = A.add("JU_AdjustRod", g.turned((x0 - .35, YW, Z_ADJ), (1, 0, 0), pr, 32), (x0, YW, Z_ADJ), parent=f, bevel=0)
    A.drive(ar, "x", "cam", lambda t: jaw_left(t) - jaw_left(0), KV)
    A.add("JU_WedgeBlock", g.cut(wb, g.hole((x0 - .352, YW, Z_ADJ), (x0 + 1, YW, Z_ADJ), .2515, 32)), (x0 - .2, YW, Z_ADJ), parent=ar, bevel=0)
    xg = x0 - .35 + .55 + 14 * em2                      # 定位銷落在的槽
    d = -.012                                           # 正常位置整組比夾緊時偏左 .012
    lb = g.cut(g.box(-6.75, -5.30, -20.34, -18.42, Z_TOP + .003, 34.25), g.hole((-8, YW, Z_ADJ), (-4, YW, Z_ADJ), .2525, 32),
               g.box(-6.42, -5.48, -18.47, -18.1, 32, 33.33))
    lb = A.add("JU_JawLeftBlock", lb, (-6.0, YW, Z_TOP), parent=ar, bevel=.03)
    zk = Z_ADJ + .215
    A.add("JU_LockPin", g.cyl((xg, -20.42, zk), (xg, -18.9, zk), .0620, 16), (xg, YW, zk), parent=lb, bevel=0)
    A.cut(lb, g.hole((xg, -21, zk), (xg, -18.8, zk), .0630, 16))
    A.cut(ar, g.box(xg - .064, xg + .064, YW - .3, YW + .3, Z_ADJ + .15, Z_ADJ + .3))
    zs = P.Z_DEL + SEAT + .74 - .025 - OFF[2]          # 滑座在低位時行擋塊（DL_FELineStop）的底面；夾口在行端以外要低於它
    jl = g.cut(_jaw(-8.48 + d, X1 + d), g.box(-9, -7.55, -19, -17.95, 32, 34), g.box(-9, X1 + d - .45, -18, -16, zs, 35))
    jl = g.union(jl, g.box(-6.4, -5.5, -18.45, -18.2, 32.803, 33.31))
    A.add("JU_JawLeft", jl, (X1 + d, -17.0, 34.0), parent=lb, bevel=.012)

    # 右：座固定、夾口可左右微動
    rb = g.cut(g.box(-1.35, -.05, -20.34, -18.42, Z_TOP + .002, 34.25), g.box(-.95, -.35, -18.75, -18.2, 32, 33.33))
    rb = A.add("JU_JawRightBlock", rb, (-.7, YW, Z_TOP), parent=f, bevel=.03)
    q = W.jaw_open(0)
    xr = P.X_RJAW + 1.80 + q
    jr = g.union(_jaw(P.X_RJAW + q, xr), g.box(-.90 + q, -.42 + q, -18.72, -18.2, 32.803, 33.31))
    jr = A.add("JU_JawRight", jr, (P.X_RJAW + q, -17.0, 34.0), parent=rb, bevel=.012)
    A.drive(jr, "x", "cam", lambda t: W.jaw_open(t) - q, KV)
    A.add("JU_JawRightRoll", zcyl(xr + .02, -17.62, 32.83, 33.29, .19, n=28, ch=.02), (xr + .02, -17.62, 33.06), parent=jr, bevel=0)
    A.cut(jr, zcyl(xr + .02, -17.62, 32, 34, .193, n=28))
    ya, za = -19.10, 33.98
    A.add("JU_AdjustBar", g.cyl((-6.70, ya, za), (1.75, ya, za), .09375, 16, ch=.01), (-2.5, ya, za), parent=f, bevel=0)
    for o in (lb, rb, cap):
        A.cut(o, g.hole((-8, ya, za), (3, ya, za), .110 if o is lb else .0955, 20))
    em = P.POINT * 12
    marks = [g.box(-9.6 + i * em - .006, -9.6 + i * em + .006, -21, -20.90, 34.12, 34.24 + .1 * (i % 5 == 0)) for i in range(30)]
    A.add("JU_EmScale", g.cut(g.box(-9.7, -4.52, -20.91, -20.80, 34.12, 34.52), *marks), (-7.2, -20.9, 34.3), parent=cap, bevel=0)
    A.cut(cap, g.box(-9.7, -4.52, -21, -20.80, 34.12, 34.52))


# ── 安全停機（vise automatic） ───────────────────────────────
XS, YS = -3.00, -19.56                              # 停機桿
PIV = (-1.80, -19.20)                               # 搖桿樞軸（X, Y）
ZD = P.DISK_Z - OFF[2] - 4.72                       # 安全 dog 高度：對著模盤正下方鑄模體的平面
NOSE = P.Y_FACE - OFF[1] + .219                     # dog 尾端在正常位置的 Y；模盤全進時被推前 .219
PRESS = 1 / 32                                      # 滑座坐到底時把停機桿壓低的量
CLR = .010                                          # 桿被壓低時 pawl 與 dog 的間隙
SEAT = P.stroke("first_elevator")[0]                # 滑座坐在夾口蓋上
CAST = K.FE.s(120)                                  # 鑄造時的位置（對位微升 .010 之後）：螺絲在這裡壓低 PRESS
STUD0 = (2.0, P.Y_L + 1.1, P.BASE_TOP + 5.2)


def dog_y(t):
    return -max(0.0, K.POT.s(t) - (P.MOLD_STROKE - .219))


# 壓桿鐘形臂（LMP Fig. 4-10 的 62、63）：直臂的滾子滾在第一升降滑座背面，橫臂壓住停機桿右側的小銷；
# 滑座快到底時滾子落進背面的凹窩，停機桿改由滑座上的螺絲控制（LMP p.114）。
BC = (-20.15, 25.45)                                # 鐘形臂支點（夾口座標 Y, Z）
BC_L, BC_H, BC_R = YS - BC[0], .90, .25             # 橫臂長、直臂長、滾子半徑
S_OUT, RAMP = SEAT + 1.2, .08 / .6                  # 滾子離開凹窩時滑座的位置、凹窩斜面的斜度
SBACK = K.FE.SLIDE_PIN0[0] - .23 - OFF[1]           # 滑座背面 Y（夾口座標；同 m04_delivery.SI）


def stop_z(t):
    """停機桿相對最高位置的下降量（負值）：滾子在滑座背面時由鐘形臂壓低；滑座坐到底時由螺絲壓低；
    dog 在上方時被 dog 擋住，只能升到貼住 dog。"""
    s = K.FE.s(t)
    seat = PRESS - (s - CAST)
    dip = max(0.0, (S_OUT - s) * RAMP - .0025)      # 滾子落進凹窩的深度
    roll = PRESS - dip * BC_L / BC_H
    held = PRESS - CLR if dog_y(t) < -.06 else 0.0
    return -max(0.0, seat, min(PRESS, max(roll, held)))


def crank(t):
    """鐘形臂轉角（度）：橫臂跟著小銷升起；螺絲把桿壓得更低時（對位微升前）臂留在滾子控制的位置。"""
    return math.degrees(max(0.0, PRESS + stop_z(t)) / BC_L)


def _stud():
    try:
        from .m10_drive import VA_STUD
        return np.array(VA_STUD, float)
    except Exception:
        return np.array(STUD0, float)


def _safety(A, f, cap):
    kn = sorted(set(K.knots("mold_slide", step=1.0)) | set(K.knots("first_elevator", step=.5)))
    zf = ZD - .15                                   # dog 前端下平面
    # dog 中空：夾口架上的橫銷（E-61）穿過長槽，銷後的壓簧（E-64）把 dog 推回後方
    yq, yb = -18.45, -17.05                         # 橫銷、彈簧後座
    d = g.cut(ycyl(XS, ZD, -18.95, NOSE, .19, n=32, ch=.03), g.box(XS - 1, XS + 1, -20, -18.2, ZD - 1, zf), ycyl(XS, ZD, yq - .02, yb, .125, n=28),
              g.box(XS - 1, XS + 1, yq - .0635, yq + .33, ZD - .0640, ZD + .0640))
    d = A.add("JU_VADog", d, (XS, NOSE, ZD), parent=f, bevel=0)
    A.drive(d, "y", "cam", dog_y, kn)
    A.touch("JU_VADog", "CA_MoldBody", "模盤前進時把安全 dog 往前推（LMP p.113）", .05)
    A.cut(f, g.hole((XS, -19, ZD), (XS, -17, ZD), .195, 32), g.box(XS - .42, XS + .42, -21, -18.70, 22.3, ZD + .36),
          g.hole((XS, YS, 22), (XS, YS, 25), .120, 24), g.hole((XS, YS, 31), (XS, YS, 33), .120, 24))
    A.fuse(f, g.cyl((XS - .30, yq, ZD), (XS + .30, yq, ZD), .0625, 20))
    A.spring("JU_VADogSpring", f, (XS, yq + .0625, ZD), d, (XS, yb - .006, ZD), .19, .024, 13, {"cam": kn}, ends="closed")
    A.cut(cap, g.hole((XS, YS, 34), (XS, YS, 35), .118, 24))
    zp = zf - CLR + PRESS                           # pawl 上緣（桿在上）
    ztop = 34.72 + .45
    dn = (0, 0, -PRESS)                             # 正常位置（cam 0）桿被鐘形臂壓低
    r = A.add("JU_VAStopRod", g.union(g.cyl((XS, YS, BC[1] + .05 - .06 + PRESS), (XS + .47, YS, BC[1] + .05 - .06 + PRESS), .06, 20), zcyl(XS, YS, 20.95, ztop, .115, n=24, ch=.02), g.box(XS + .16, XS + .22, YS, YS + .46, 27.93, 28.06),
                                      g.box(XS, XS + .22, YS - .05, YS + .05, 27.93, 28.06), g.cyl((XS - .10, YS + .40, 27.9785), (XS + .18, YS + .40, 27.9785), .060, 16)).move(*dn),
              (XS, YS, ztop - PRESS), parent=f, bevel=0)
    A.drive(r, "z", "cam", lambda t: stop_z(t) + PRESS, kn)
    pw = g.cut(g.ex("x", [(-19.72, zp - .62), (-19.10, zp - .62), (-19.10, zp), (-19.24, zp), (-19.72, zp - .18)], XS - .22, XS + .22), zhole(XS, YS, 20, 30, .1155, 24))
    A.add("JU_VAPawl", pw.move(*dn), (XS, -19.10, zp - PRESS), parent=r, bevel=0)
    A.spring("JU_VASpring", f, (XS, YS + .40, 30.6), r, (XS, YS + .40, 27.90 - PRESS), .30, .035, 30, {"cam": kn}, ends="hook")
    A.fuse(f, g.box(XS - .3, XS + .3, YS + .15, YS + .65, 30.9, 31.6))
    A.cut(f, g.box(XS - .2, XS + .2, YS + .10, YS + .70, 30.40, 30.86), g.box(XS - .07, XS + .07, YS + .10, YS + .70, 30.40, 31.0))
    # 壓桿鐘形臂：支架鎖在中橫梁頂面、停機桿右側
    xa, xb, zt = XS + .20, XS + .40, 24.552
    A.cut(f, g.box(xa - .05, xb + .95, BC[0] - .26, YS + .36, zt - .002, 26.6))
    rc = (SBACK + BC_R + .0005, BC[1] + BC_H)
    br = g.union(g.box(xb + .03, xb + .90, BC[0] - .22, YS + .30, zt, zt + .22), g.ex("x", g.hull_circles([(*BC, .24), (BC[0], zt + .25, .24), (BC[0] + .5, zt + .15, .12)]), xb + .03, xb + .34),
                 g.cyl((xa - .02, *BC), (xb + .1, *BC), .124, 24))
    br = A.add("JU_VABracket", br, (xb + .4, BC[0], zt), parent=f, bevel=.015)
    cr = g.union(g.ex("x", g.hull_circles([(*BC, .22), (*rc, .15)]), xa, xb), g.ex("x", g.circle(*BC, .22, 32), xa, xb), g.box(xa, xb, BC[0], YS + .17, BC[1] + .05, BC[1] + .21),
                 g.cyl((xa - .26, *rc), (xa + .02, *rc), .10, 20))
    cr = A.add("JU_VARodLever", g.cut(cr, g.hole((xa - 1, *BC), (xb + 1, *BC), .1255, 24)), (xa, *BC), parent=br, bevel=0)
    A.drive(cr, "rx", "cam", crank, kn)
    A.turn(cr, (1, 0, 0))
    A.touch("JU_VARodLever", "JU_VAStopRod", "橫臂壓住停機桿的小銷", .05)
    ro = A.add("JU_VARodRoll", g.cut(g.cyl((xa - .25, *rc), (xa - .01, *rc), BC_R, 48, ch=.015), g.hole((xa - 1, *rc), (xa + 1, *rc), .101, 24)), (xa - .13, *rc), parent=cr, bevel=0)
    A.drive(ro, "rx", "cam", lambda t: -math.degrees((K.FE.s(t) - K.FE.s(0)) / BC_R), kn)
    A.turn(ro, (1, 0, 0))
    A.touch("JU_VARodRoll", "DL_FESlide", "滾子滾在第一升降滑座背面（LMP p.114）", .05)
    # 滑座背面的凹窩：局部高度 z 在滑座位移 s 時對到滾子（z＝滾子高 − s）
    zo = rc[1] - S_OUT
    low = P.Z_DEL - 18.4 - OFF[2]                   # 滑座右側原來的下端（m04_delivery.low）：往下接長，滑座升到頂時滾子仍有面可滾
    A.fuse("DL_FESlide", g.box(XS - .30, P.X_JAW[1] - .42, SBACK - .26, SBACK, rc[1] - max(K.FE.s(q) for q in range(361)) - .35, low + .4))
    A.A.cut("DL_FESlide", g.ex("x", g.ccw([(SBACK + .1, zo - .1 * RAMP), (SBACK, zo), (SBACK - .08, zo + .6), (SBACK - .08, rc[1] - SEAT + .35), (SBACK + .1, rc[1] - SEAT + .55)]),
                               xa - .32, xa + .02).move(*OFF))
    # 搖桿：桿的下端穿在臂 1；臂 2 拉連接桿，把啟動手柄推回停止位置
    px, py, zl = PIV[0], PIV[1], 21.15
    A.cut(f, g.box(px - .62, px + .74, py - 1.1, py + 1.15, 20.30, 22.50))
    A.fuse(f, zcyl(px, py, 20.2, zl - .005, .36, n=32), zcyl(px, py, zl - .1, zl + .42, .124, n=24))
    a2 = (px + .40, py + .85)
    lv = g.ex("z", g.thick([(XS, YS), (px, py), a2], [.42, .62, .40]), zl, zl + .25)
    lv = g.union(lv, zcyl(XS, YS, zl, zl + .25, .24, n=28), zcyl(*a2, zl, zl + .25, .22, n=28))
    lv = A.add("JU_VALever", g.cut(lv, zhole(px, py, zl - 1, zl + 1, .1265, 24), zhole(XS, YS, zl - 1, zl + 1, .121, 24), zhole(*a2, zl - 1, zl + 1, .102, 20)),
               (px, py, zl), parent=f, bevel=.02)
    s = _stud() - OFF
    zb = zl - .28
    path = [(*a2, zl + .35), (*a2, zb), (.0, -18.30, zb), (1.0, -17.75, zb), (1.9, -17.3, zb), (s[0] - .9, s[1] - .02, s[2]), (s[0] - .26, s[1], s[2])]
    # 後端長槽：起動時手柄往外拉（柱往右約 .29、往前 .09）不帶動連接桿
    u, v = .29, .09
    eye = g.ex("z", g.rrect(s[0] - .32, s[1] - v - .30, s[0] + u + .32, s[1] + .30, .2), s[2] - .10, s[2] + .10)
    eye = g.cut(eye, g.ex("z", g.rrect(s[0] - .135, s[1] - v - .135, s[0] + u + .135, s[1] + .135, .12), s[2] - 1, s[2] + 1))
    A.add("JU_VABar", g.union(g.rod(path, .10, .22, 14), eye), (*a2, zl), parent=lv, bevel=0)
    A.cut(f, g.common(g.box(LEG_R[0] - .5, LEG_R[1] + .3, -20.7, -17, zb - .22, zb + .22),
                      g.ex("z", g.thick([(-1.5, -18.35), (0, -18.30), (1.0, -17.75), (2, -17.2)], .62), zb - .3, zb + .3)))
    # 第一升降滑座上的調整螺絲（隨滑座；正常位置＝傳送高度，比鑄造位置高 5.2）
    zt = ztop - PRESS - CAST
    A.fuse("DL_FESlide", g.box(XS - .32, XS + .32, -21.35, YS + .32, zt + .55, zt + 1.10).move(*OFF))
    A.add("JU_VAScrew", g.union(zcyl(XS, YS, zt, zt + 1.4375, .1875, n=24, ch=.03), g.nut_ring((XS, YS, zt + 1.10), (0, 0, 1), .187, .30, .22)),
          (XS, YS, zt), bevel=0)
    A.A.cut("DL_FESlide", zhole(XS, YS + OFF[1], zt + OFF[2] - 1, zt + OFF[2] + 2, .1885, 24))


def safety(name):
    """vise_open：滑座沒有坐到底，停機桿沒被壓低；模盤帶動 dog 前進時推到 pawl，桿下端推搖桿，
    連接桿往左（−x）拉，把啟動手柄帶回停止位置。量測 JU_VADog×JU_VAPawl（要接觸）與 JU_VABar 的 x 位移（要 < 0）。"""
    if name == "vise_open":
        push = .219 - (19.10 - 18.95)                   # dog 前端超過 pawl 後面的距離
        a = math.degrees(push / (PIV[0] - XS))
        L = 34.72 + .45 - 21.27
        return {"over": {"JU_VADog": {"y": -.219}, "JU_VAStopRod": {"z": PRESS, "rx": -math.degrees(math.atan(push / L))},
                         "JU_VARodLever": {"rx": math.degrees(PRESS / BC_L)},
                         "JU_VALever": {"rz": a}, "JU_VABar": {"rz": -a - math.degrees(.40 * math.radians(a) / 9.5)}}, "contact": ("JU_VADog", "JU_VAPawl"), "moves": ("JU_VABar", "x")}
    raise KeyError(name)


def build(A):
    F = Front(A)
    f, cap = _frame(F)
    _rods(F, f)
    A.touch("JU_Bar", "AS_SBWedge", "齊行橫桿頂起長楔（LMP p.125）", .10) if "AS_SBWedge" in A.bom else None
    _levers(A)
    _jaws(F, f, cap)
    _safety(F, f, cap)
