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
from .asm import nut_mesh, washer_mesh
from .m11_base import REST
from .m11_frame import FP_LL, SPRING_AT, SPRING_SEAT, VISE_STUD_R, VISE_X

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
XW = -14.00                         # 楔的 X：在橫梁左端面外（LMP Figs. 2-11、4-11、5-11；EP31 Fig. 5 的 13）
X_END = -13.75                      # 橫梁左端面
XBL = -14.66                        # 楔下段的 X：桿由支架往左後方直直斜下，從模盤小齒輪手把的左邊通過；EP31 Fig. 5 讀得下端 X −14.34
XSP, XSL = -14.96, -15.16           # 楔彈簧上、下掛點的 X（EP31 Fig. 5 讀得 −14.80、−14.43；上端讓開 E-703 的肩，下端在閉合桿外側叉耳的前面）
PIN_W = (-15.35, 16.90)             # 閉合桿左端的橫銷 BB-68（夾口座標 Y, Z；cam 0），穿過楔下段的長孔：左側照與 EP31 Fig. 5 交會得 (−15.60, −15.35, 16.86)
Y_CLAW, Z_CLAW = -16.20, 18.20      # 楔下端彈簧爪（掛楔彈簧）的 Y、Z
YW = -19.40                         # 楔頭與調整桿的 Y
Z_ADJ, R_ADJ = 33.43, .16           # 調整桿軸線高、半徑
W_UP = .25                          # 楔上升量
TAPER = .012 / W_UP
KV = K.knots("vise_closing", step=1.0)
KB = sorted(set(KV) | set(K.knots("justification", step=1.0)))
X1 = P.X_RJAW - P.MEASURE           # 左夾口右端（固定邊）


def rod(which):
    return lambda t: JU.rod(which, t) - JU.rod(which, 0)


def wedge_z(t):
    """楔上升量：閉合桿左端的鉸銷抬起後，彈簧把楔往上拉（調整螺絲跟著鉸銷），到夾口貼住行端為止。"""
    return min(W_UP, pin_path(t)[1])


def pin_path(t):
    """閉合桿左端橫銷相對 cam 0 的位移（Y, Z）。"""
    p = (PIN_W[0] + OFF[1], PIN_W[1] + OFF[2])
    q = K.rot(p, JU.lever("vc", t) - JU.lever("vc", 0), JU.PIVOT)
    return q[0] - p[0], q[1] - p[1]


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
# 腿的左右緣（EP31 Fig. 5）：左腿整條藏在收集盤左托架（X −9.18…−8.38）後面，兩側都看得到模盤齒圈；寬 .85 與 C52 p.8 線圖相符
# （以兩支推桿的間距 5.20 為比例尺，左腿正面寬約 .87）。右腿可見面 X −1.31…−.18
LEG_L, LEG_R = (-9.18, -8.33), (-1.31, .75)
YF_L, ZF_L = -19.30, (20.41, 31.05)             # 左腿在收集盤左托架這一段的前面與 Z 範圍：托架直條前面在 Y −19.60（實機正面、左側照交會）
LEG_TOP = (-8.80, -8.33)                        # 托架圓頂以上到橫梁這一小段收窄（EP31 Fig. 5 只看得到約 .34–.5 寬的亮邊）


# 夾口架軸 E-131：長約 16 吋（C52 p.10 與同頁 G-113 等有尺寸的零件比例），右端附近上面銑一段平面，由底座右軸承塊頂面的 G-113 壓住
SHAFT_X = (-12.95, 3.05)
FLAT = (VISE_X[1], .75, VZ + .3775)             # 平面中心 X、長、高（夾口座標）
# 右腿往下伸的腳：夾口架放倒約 60 度時，底面靠在底座擋銷 FR_ViseRest 的左端（正面照右腿下緣約 Z 13.4、X .55–1.31）
FOOT = dict(x=(.42, 1.50), y=(-19.15, -18.05), z=13.50)


def fold_rest():
    """夾口架放倒到腳底碰擋銷時的角度（度），以及接觸點在腳底面的 Y（夾口座標）。"""
    ry, rz = loc((REST["y"], REST["z"]))
    r, a = math.hypot(ry - VY, rz - VZ), math.atan2(rz - VZ, ry - VY)
    s = (FOOT["z"] - VZ - REST["r"][0]) / r
    b = -math.pi - math.asin(s)                 # 擋銷中心在夾口架座標裡轉到腳底正下方的方位
    return math.degrees((a - b) % math.tau), VY + r * math.cos(b)


def _frame(A):
    x0, d0, zf = FLAT
    A.add("JU_ViseShaft", g.cut(g.cyl((SHAFT_X[0], VY, VZ), (SHAFT_X[1], VY, VZ), P.SHAFT_D["vise"] / 2, 48, ch=.04), g.box(x0 - d0 / 2, x0 + d0 / 2, VY - 1, VY + 1, zf, zf + 1)),
          (-4.8, VY, VZ), bevel=0)
    side = g.fillet([(-17.6, 32.9), (YF, 32.9), (YF, 17.6), (VY - 3.5, VZ + 1.6), (VY - 1.0, VZ - .7), (VY + 1.0, VZ - .7), (VY + 1.0, VZ + .6),
                     (VY - .9, VZ + 2.2), (-17.6, 18.0)], [0, 0, 2.2, 1.5, .8, .9, .9, 1.2, 1.5])
    s = []
    for leg, hub in ((LEG_L, HUB_L), (LEG_R, HUB_R)):
        up = g.common(g.ex("x", side, *leg), g.box(-14, 2, -22, -17, 18.4, 34))
        if leg is LEG_L:                                # 托架貼的這一段往後退，上下端留給鑄件圓角
            up = g.cut(up, g.box(-14, -7, -23, YF_L - .02, ZF_L[0] + .3, ZF_L[1] + .1), g.box(-14, LEG_TOP[0], -23, -16, 30.45, 31.35))
        s += [up, g.common(g.ex("x", side, *hub), g.box(-14, 2, -22, -10, 8, 20.6)), g.cyl((hub[0], VY, VZ), (hub[1], VY, VZ), 1.12, 48)]
    beam = g.fillet([(-17.60, 32.86), (YF, 32.86), (YF, 31.35), (-17.60, 31.35)], [0, 0, .50, .30])
    s += [g.ex("y", g.ccw([(-13.85, 31.25), (-12.3, 31.25), (-11.7, 31.8), (-11.7, 32.4), (-13.85, 32.4)]), -20.65, -18.10),   # 左端的方座：鎖楔支架，內側斜收（C52 p.8、EP31 Fig. 5、LINE49）
          g.ex("x", beam, -13.85, 1.40),                                   # 上橫梁：前下緣是大圓角（EP31 Fig. 5）
          g.box(-12.2, 1.0, -19.6, -18.9, 31.10, 31.60),                    # 梁底的縱肋（同圖梁下的亮邊）
          g.ex("y", g.hull_circles([(-9.35, 28.95, .60), (-9.35, 27.70, .60), (-8.3, 29.6, .5), (-8.3, 27.05, .5)]), -18.60, -17.60),      # 左定位柱座的凸台（LMP Fig. 2-11 的 8）
          g.box(-8.80, .3, -20.4, -17.60, 22.55, 24.55),                    # 中橫梁（推桿上導座）
          g.box(-9.50, .3, -20.4, -17.60, 18.60, 20.40)]                    # 下橋（推桿下導座）
    (fx0, fx1), (fy0, fy1), fz = FOOT["x"], FOOT["y"], FOOT["z"]
    s.append(g.common(g.ex("y", g.fillet([(fx0, fz), (fx1, fz), (fx1, 17.2), (.75, 19.6), (fx0, 19.6)], [0, 0, .6, 0, 0]), -21, -17),
                      g.ex("x", g.fillet([(fy0, fz), (fy1, fz), (fy1, 19.6), (fy0 - .9, 19.6), (fy0, 16.6)], [.15, 0, 0, 0, 1.0]), -1, 3)))
    for x in (XL, XR):
        s += [zcyl(x, YR, 22.35, 24.85, .64), zcyl(x, YR, 18.75, 20.60, .64)]
    m = [g.box(-6.2, -3.8, -19.7, -17.0, 22.9, 24.2)]
    f = A.add("JU_ViseFrame", s, (-4.7, VY, VZ), minus=m, cast=dict(fillet=.32, round_=.10, voxel=.105))
    cuts = [g.box(-15, 3, -22, -16, Z_TOP, 33.5), g.box(-15, 3, -22.5, YF, 18.2, 34),
            g.hole((-11, VY, VZ), (2, VY, VZ), P.SHAFT_D["vise"] / 2 + .003, 48)]
    # 後面銑平，只留推桿導座凸出
    cuts += [g.box(a, b, YB, -16, 18.3, 34) for a, b in ((-15, XL - .66), (XL + .66, XR - .66), (XR + .66, 3))]
    cuts += [g.box(x - .66, x + .66, YB, -16, z0, z1) for x in (XL, XR) for z0, z1 in ((24.80, 34), (20.55, 22.40))]
    for x in (XL, XR):
        cuts += [zhole(x, YR, 18, 26, .3145, 28), g.box(x - .47, x + .47, -18.12, -17, 24.75, 33), g.box(x - .63, x + .63, -17.74, -16, 24.75, 33)]
    cuts += [g.box(XR - 1.75, XR + .62, -18.30, -16, 16, 18.76)]             # 推桿升到最高時，斜撐座的淨空
    cuts.append(g.box(fx0 - .4, 3, -21, -16, 12, fz))                         # 腳底銑平，靠擋銷
    cuts.append(g.box(LEG_L[1] + .01, XL + .10, -22, YR - .70, 22.0, 25.0))      # 中橫梁左端往後退到推桿導座的前緣：Fig. 5 在鐵條與滑座之間是空的
    cuts.append(g.box(-10, LEG_L[1] + .02, -23, YF_L, *ZF_L))                 # 左腿前面：托架的座
    # 上導座的襯套（C52 p.18 E-4464、E-4465）
    for x, z0, z1 in ((XL, 22.50, 24.625), (XR, 22.34, 24.871)):
        cuts.append(zhole(x, YR, z0 - .10, 25.2, .4615, 32))
    zb = VZ + 5.3
    cuts += [g.box(-15, HUB_L[0] - .01, -17.5, VY + 2.2, VZ - 2, zb - .3), g.box(HUB_L[1] + .01, HUB_R[0] - .01, -17.6, VY + 2.2, VZ - 2, zb),
             g.box(HUB_R[1] + .01, 3, -17.5, VY + 2.2, VZ - 2, zb - .3)]
    cuts += [g.box(-15, X_END, -22, -16, 30.5, 33.5)]                          # 左端面銑平，鎖楔支架
    A.cut(f, *cuts)
    for part, x, z0, z1 in (("JU_RodSleeveFirst", XL, 22.50, 24.625), ("JU_RodSleeveSecond", XR, 22.34, 24.871)):
        A.add(part, g.cut(zcyl(x, YR, z0, z1, .46, n=40, ch=.02), zhole(x, YR, z0 - 1, z1 + 1, .3145, 32)), (x, YR, z0), parent=f, bevel=0)
    # 軸的止付螺絲 G-113（無頭）：由底座右軸承塊的頂面往下旋入，頂面沉在塊頂下約 .18
    zg = zf + .0005 + .8125 - .03                   # 尖端落進軸平面上的淺窩，軸才不會左右竄
    A.cut("JU_ViseShaft", zhole(x0, VY, zf - .03, zf + 1, .1915, 24))
    A.screw("JU_ViseShaftScrew", .375, .8125, (x0, VY, zg), (0, 0, -1), "set", into="FR_Base", parent="FR_Base")
    A.cut("FR_Base", zhole(x0, VY, zg, zg + .5, .19, 24))

    # 夾口蓋：下方空腔容納夾口座、楔與調整桿；後緣下方的縫讓夾口的腳滑動
    c = g.box(-13.8, 1.40, -20.85, -18.005, Z_TOP, 34.72)       # 後緣：第一升降的前夾板降下時到 −17.988
    cap = g.cut(c, g.box(-13.45, 1.05, -20.45, -18.36, 32.0, 34.36), g.box(-8.95, 1.05, -18.5, -17, 32.0, 33.40))
    cap = A.add("JU_ViseCap", cap, (-6.2, -19.4, 34.72), bevel=.05)
    for x in (-12.76, .39):                                         # C52 p.10：兩支鎖緊螺絲再往內約 .8 吋
        for y in (-20.05, -18.75):
            A.fuse(cap, zcyl(x, y, Z_TOP, 34.5, .29, n=24))
            A.screw("JU_ViseCapScrew", .375, 2.125, (x, y, 34.72), (0, 0, -1), "fil", through=[cap], into=f, parent=cap, seat=.13)
    # 推鉛條桿軸轂的油孔（A-901，C52 p.11 列為 slug lever oil hole cover）在 m07，隨軸轂一起做
    return f, cap


def nut(A, part, d, p, n, h, af, parent, flat=None, **kw):
    """六角螺帽：p 為底面中心、n 朝外；flat＝有一個平邊要朝向的方向（垂直於 n）。"""
    n = np.asarray(n, float)
    R = g.basis(n)
    if flat is not None:                    # 網格的角在局部 X，平邊在 30 度
        f = np.asarray(flat, float) / np.linalg.norm(flat)
        x = f * math.cos(math.pi / 6) + np.cross(n, f) * .5
        R = np.stack([x, np.cross(n, x), n], 1)
    return A.add(part, nut_mesh(d, h, af), p, R, parent, local=True, bevel=0, kind="screw", axis=tuple(np.asarray(n, float)), **kw)


def washer(A, part, d, p, n, od, t, parent, **kw):
    """墊圈：p 為底面中心、n 朝外。"""
    return A.add(part, washer_mesh(d, od, t), p, g.basis(np.asarray(n, float)), parent, local=True, bevel=0, kind="screw", axis=tuple(np.asarray(n, float)), **kw)


# ── 推桿、齊行橫桿 ───────────────────────────────────────────
def _rods(A, f):
    zc = PADC[1] + JU.PAD_R             # 環肩底面＝托墊頂
    out, caps = [], []
    for part, x, w in (("JU_RodFirst", XL, "vc"), ("JU_RodSecond", XR, "ju")):
        # 桿是一支直的圓桿；下面的環（E-74）與上端的圓頭（E-78）各用一支橫銷固定，拆掉下環桿才能往上抽出夾口架（C52 p.18–19）
        it = A.add(part, zcyl(x, YR, PADC[1] - .75, Z0 - 1.25, .3125, n=28, ch=.03), (x, YR, zc), parent=f, bevel=0)
        A.drive(it, "z", "cam", rod(w), KB)
        # 圓頭嵌進橫桿正面的弧形缺口，橫銷穿進橫桿（LMP Figs. 2-11、7-11）
        head = g.common(zcyl(x, YR, Z0 - 2.55, Z0 - .30, .40, n=40, ch=.05), g.ex("y", [(x - .40, Z0 - 3), (x + .40, Z0 - 3)] + g.arc(x, Z0 - .75, .40, 0, 180, 24), -19, -16))
        head = g.union(g.cut(head, zhole(x, YR, Z0 - 3, Z0 - 1.24, .3135, 28)), ycyl(x, Z0 - .75, -17.75, -16.92, .1875, n=24))
        o = np.add((x, 0, 0), OFF)
        cp = A.A.add("JU_RodCap", head.move(-x, 0, 0), o, None, it, local=True, bevel=0)
        co = g.union(zcyl(0, YR, zc, zc + .40, .55, n=40, ch=.03), g.box(-.22, .22, YR - .78, YR + .78, zc, zc + .40, ch=.03))
        A.A.add("JU_RodCollar", g.cut(co, zhole(0, YR, zc - 1, zc + 1, .3135, 28), g.hole((0, YR - 1, zc + .20), (0, YR + 1, zc + .20), .1255, 20)), o, None, it, local=True, bevel=0)
        A.A.pin("JU_RodCapPin", .1875, np.add((x - .59375, YR, Z0 - 1.90), OFF), np.add((x + .59375, YR, Z0 - 1.90), OFF), through=[cp, it], parent=it, fit=.0005)
        A.A.pin("JU_RodCollarPin", .25, np.add((x, YR - .8125, zc + .20), OFF), np.add((x, YR + .8125, zc + .20), OFF), through=[it], parent=it, fit=.0005)
        out.append(it)
        caps.append(cp)
    r1, r2 = out
    zp = Z0 - .75
    # 橫桿：平直的塊，靠夾口架的一面有兩個弧形缺口。右端圓孔、左端長孔；水平時左端由斜撐托住，左推桿先升時左銷頂住長孔上緣把左端抬高
    notch = [g.ex("y", [(x - r, Z0 - 2), (x + r, Z0 - 2)] + g.arc(x, zp + dz, r, 0, 180, 28), -18, -17.19) for x, r, dz in ((XR, .52, 0), (XL - .035, .58, .03))]
    slot = g.ex("y", g.rrect(XL - .32, zp - .192, XL + .25, zp + .243, .06), -18, -16)
    b = A.add("JU_Bar", g.cut(g.box(-7.95, -1.10, -17.65, -16.90, Z0 - 1.29, Z0), *notch, slot, g.hole((XR, -18, zp), (XR, -16, zp), .1895, 28)),
              (XR, -17.0, zp), parent=r2, bevel=.012)
    A.drive(b, "ry", "cam", bar_tilt, KB)
    A.turn(b, (0, 1, 0))
    A.joint(b, caps[1], (XR, -17.0, zp), "橫桿右銷")
    # 斜撐：下端卡在右推桿下段的鑄座裡（LMP p.125），上端托住橫桿左段；兩桿不同步、左端先升時暫時離開
    z1, zb, xb = Z0 - 1.29 - .002, 15.60, -2.85
    ya, yb = -17.56, -17.14                             # 比模盤鎖柱前進時的尖端（−17.07）再往前
    blk = g.union(zcyl(XR, YR, zb - .45, zb + .45, .56, n=36), g.box(xb - .30, XR, -17.98, ya - .002, zb - .34, zb + .34), g.box(xb - .30, XR - .30, ya - .05, -16.92, zb - .34, zb - .17))
    blk = g.cut(blk, zhole(XR, YR, zb - 1, zb + 1, .3135, 28), g.box(XR - .02, XR + 1, YR - .02, YR + .02, zb - 1, zb + 1))
    blk = A.add("JU_BarStudBlock", g.union(blk, ycyl(xb, zb + .12, ya - .1, yb + .10, .10, n=20)), (XR, YR, zb), parent=r2, bevel=.02)
    u = np.array((-6.15 - xb, z1 - zb - .12))
    e = np.array((-6.15, z1))
    br = g.union(g.ex("y", g.thick([(xb, zb + .12), tuple(e - .12 * u / np.linalg.norm(u))], [.30, .38]), ya, yb), g.ex("y", g.thick([(-6.15 - .22, z1 - .10), (-6.15 + .22, z1 - .10)], .22), ya, yb))
    br = g.cut(br, ycyl(xb, zb + .12, -19, -15, .102, n=20), g.box(-8, -1, -18, -16, z1, z1 + 1.5))
    A.add("JU_Brace", br, (xb, ya, zb + .12), parent=blk, bevel=.012)
    return r1, r2, b


# ── 兩長桿、滾子、彈簧（世界座標；跨後側軸群與夾口架群） ─────────────
def _arm():
    """cam 0 時長桿中心線與寬度：齊行軸 → 驅動軸下方 → 台面上方 → 跨過夾口架軸 → 托墊後方。"""
    (dy, dz), bt, (vy, vz) = P.DRIVE_AXIS, P.BASE_TOP, P.VISE_SHAFT
    p = np.array([(PY, PZ), (PY - 3.4, PZ - .75), (dy + .45, dz - 2.02), (dy - .70, dz - 1.90), (dy - 1.9, bt + .52), (0.0, bt + .60), (-8.9, bt + .70),
                  (vy + 4.3, vz + 4.9), (vy + 1.8, vz + 2.7), (vy - .08, vz + 1.50), (vy - 1.18, vz + .34), (vy - 1.16, PADW[1] + .05)])
    w = np.array([1.25, 1.0, .80, .80, .88, .94, .94, 1.0, 1.0, .86, .66, .60])
    # 鑄件外形：中心線的折角先倒大圓角，寬度依各路徑點沿線內插（g.thick 只會等距內插）
    q = np.array(g.fillet_path([tuple(v) for v in p], [0, 1.5, .8, .8, .8, 0, 6.0, 4.0, 3.0, 1.0, .6, 0]))
    d = np.r_[0, np.cumsum(np.linalg.norm(np.diff(q, axis=0), axis=1))]
    at = [d[int(np.argmin(np.linalg.norm(q - v, axis=1)))] for v in p]
    s = np.linspace(0, d[-1], 160)
    line = np.c_[np.interp(s, d, q[:, 0]), np.interp(s, d, q[:, 1])]
    return g.thick([tuple(v) for v in line], list(np.interp(s, at, w)))


# 夾口閉合桿往左的弧臂（世界座標、cam 0）：中心線與截面寬、高。C52 p.18 的 BB-9：由桿身往左分出、弧形往前，末端是一對叉耳。
# 鍋左腳在下位時離它最近 .58（CA_PotLegSetScrew），升到頂時離鑄模齒輪臂支座 .58，都是中心線的距離
HORN = [(-8.60, -8.60, 19.50, .70, .92), (-9.20, -10.20, 19.50, .70, .92), (-9.60, -12.20, 19.50, .70, .90), (-10.15, -14.00, 18.60, .68, .84),
        (-10.75, -14.95, 17.95, .66, .74), (-11.45, -15.60, 17.48, .64, .70), (-12.40, -15.90, 17.20, .62, .70), (-13.30, -15.72, 17.02, .60, .68), (-14.28, -15.35, 16.90, .56, .60)]
EAR_IN, EAR_OUT = (-14.46, -14.10), (-15.14, -14.86)        # 兩片叉耳的 X；中間夾著楔下段


def horn():
    """弧臂：沿中心線放樣的橢圓截面。"""
    h = np.array(HORN)
    q = np.array(g.fillet_path([tuple(v) for v in h[:, :3]], [0, 1.5, 2.0, 2.0, 1.2, 1.2, 1.2, 1.2, 0]))
    d = np.r_[0, np.cumsum(np.linalg.norm(np.diff(q, axis=0), axis=1))]
    at = [d[int(np.argmin(np.linalg.norm(q - v, axis=1)))] for v in h[:, :3]]
    s = np.linspace(0, d[-1], 56)
    c = np.stack([np.interp(s, d, q[:, k]) for k in range(3)], 1)
    t = np.gradient(c, axis=0)
    a = np.linspace(0, math.tau, 24, endpoint=False)
    rings = []
    for p, u, w, z in zip(c, t, np.interp(s, at, h[:, 3]), np.interp(s, at, h[:, 4])):
        n = np.cross(u, (0, 0, 1))
        n = n / np.linalg.norm(n)
        b = np.cross(n, u) / np.linalg.norm(u)
        rings.append(p + np.outer(np.cos(a) * w / 2, n) + np.outer(np.sin(a) * z / 2, b))
    return g.loft(rings)


# 長桿彈簧組（C52 p.18–21；EP5 裝配步驟 8–11）：底座座面 → 下墊圈 BB-5 → 彈簧 → 上墊圈 BB-238 → 螺帽 F-35，鎖在彈簧桿 BB-280 上；
# 桿的肩頂住長桿的下面，細端插在長桿的孔裡。螺帽頂到肩的距離是手冊的調整值：閉合 3/4、齊行 11/16 吋
WASH_T, WASH_R, PILOT = .19, 1.35, (.72, .22)       # 墊圈凸緣厚、半徑；伸進彈簧的導套半徑、高：C52 p.18 照片比例 C
SEAT_GAP = {"vc": .75, "ju": 11 / 16}               # 手冊 Finishing Procedure
L_IN = 13.23                                        # 彈簧裝入長：BB-1 由手冊的調整值；F-32 沒有印裝入長，取同值 C
R_SH = .60                                          # 長桿承肩面是以 C 為軸（平行 X）的圓柱面：桿擺動時肩一直相切
NUT_H = .875                                        # F-35 7/8-9：厚 7/8、對邊 1 7/16（C52 p.163）
ROD_UP, ROD_LOW, ROD_THR = 1.80, -17.55, -8.80      # 彈簧桿（C 為原點）：細端頂（閉合滾子銷的舌板就在上面）、下端、螺紋起點


def spring_c(w):
    """肩的轉心 C（世界 Y, Z；cam 0）：Y 偏後，長桿擺動時彈簧往前後各歪一半。"""
    ys = SPRING_AT[0 if w == "vc" else 1][1]
    return ys + .118, SPRING_SEAT + WASH_T + L_IN + WASH_T + NUT_H + SEAT_GAP[w] + R_SH


def rod_lean(w, t=0.0, turn=None):
    """彈簧桿的世界傾角（度，繞 +X）：由下墊圈中心對準 C。turn：直接指定長桿轉過的角度（安全情境用）。"""
    ys = SPRING_AT[0 if w == "vc" else 1][1]
    y, z = K.rot(spring_c(w), JU.lever(w, t) - JU.lever(w, 0) if turn is None else turn, JU.PIVOT)
    return -math.degrees(math.atan2(y - ys, z - SPRING_SEAT - WASH_T))


def _spring_set(A, w, lev, part, spr, D, wire, n):
    xa, ys = SPRING_AT[0 if w == "vc" else 1]
    c = np.array((xa, *spring_c(w)))
    a = lambda t: JU.lever(w, t) - JU.lever(w, 0)
    e0, rel = rod_lean(w, 0), lambda t: rod_lean(w, t) - a(t)
    ts = [rel(t) for t in KB]
    mid, half = (min(ts) + max(ts)) / 2, math.radians((max(ts) - min(ts)) / 2)
    # 長桿上的孔：上寬下窄，桿相對長桿擺動時不碰孔壁；閉合桿的孔是盲孔（上面是滾子銷的舌板）
    top = ROD_UP + .07 if w == "vc" else ROD_UP + 1.5
    r = lambda z: .3125 + .012 + abs(z) * math.tan(half)
    A.cut(lev, g.revolve([(0, -R_SH - .4), (r(R_SH + .4), -R_SH - .4), (r(R_SH), -R_SH), (r(.1), -.1), (r(.1), .1), (r(top), top), (0, top)], 40).rot("x", mid).move(*c))
    R = g.rotm("x", e0)
    h = lambda z: g.hole((-1, 0, z), (1, 0, z), .13, 20)
    rd = A.add("JU_SpringRod", g.cut(g.turned((0, 0, 0), (0, 0, 1), [(ROD_LOW, .42), (ROD_LOW + .04, .46), (ROD_THR - .03, .46), (ROD_THR, .433), (-R_SH, .433), (-R_SH, .3125), (ROD_UP - .03, .3125), (ROD_UP, .28)], 40), h(ROD_LOW + .30), h(ROD_LOW + 1.05)),
               c, R, lev, local=True, bevel=0)
    A.drive(rd, "rx", "cam", lambda t: rel(t) - e0, KB)
    A.turn(rd, (1, 0, 0))
    u = R @ np.array((0, 0, 1.0))
    z1 = -R_SH - SEAT_GAP[w] - NUT_H                # 螺帽底
    nut(A, "JU_SpringRodNut", .875, c + u * z1, u, NUT_H, 1.4375, rd)
    wash = lambda bore: g.cut(g.turned((0, 0, 0), (0, 0, 1), [(-PILOT[1], PILOT[0] - .04), (-PILOT[1] + .04, PILOT[0]), (0, PILOT[0]), (0, WASH_R - .05), (.05, WASH_R), (WASH_T - .05, WASH_R), (WASH_T, WASH_R - .05)], 56), g.hole((0, 0, -1), (0, 0, 1), bore, 40))
    up = A.add("JU_SpringWasherUpper", wash(.445), c + u * (z1 - WASH_T - .0005), R, rd, local=True, bevel=0)
    lo = A.add("JU_SpringWasherLower", wash(.52), (xa, ys, SPRING_SEAT + WASH_T + .0005), g.rotm("x", 180), "FR_Base", local=True, bevel=0)
    A.cut("FR_Base", zcyl(xa, ys, SPRING_SEAT, SPRING_SEAT + .8, 1.50, n=48))        # 座面與底角銑平，去掉鑄造圓角，墊圈才坐得平
    tip = max(abs(rod_lean(w, t)) for t in KB)      # 彈簧下端隨桿歪斜，抬高到單側剛好接觸
    s0 = np.array((xa, ys, SPRING_SEAT + WASH_T + .0005 + (D + wire) / 2 * math.sin(math.radians(tip)) - .001))
    A.spring(spr, lo, s0, up, c + u * (z1 - WASH_T - .0005), D, wire, n, {"cam": KB}, ends="closed")
    A.touch("JU_SpringRod", part, "桿肩頂在長桿下面的承肩面（線接觸）", .05)
    A.touch("JU_SpringWasherLower", spr, "桿擺動時彈簧歪斜不到 .5 度，端圈一側壓在墊圈上", .10)
    A.touch("JU_SpringWasherUpper", spr, "彈簧上端圈壓在墊圈上", .10)


def _levers(A):
    sx = P.JUST_SHAFT_X
    A.add("JU_LeverShaft", g.cyl((sx[0], PY, PZ), (sx[1], PY, PZ), P.SHAFT_D["just"] / 2, 48, ch=.04), (-3.0, PY, PZ), bevel=0)
    arm = _arm()
    vy = P.VISE_SHAFT[0]
    yp, zp = PADW
    out = []
    zt = P.BASE_TOP - .35                   # 閉合滾子短軸座的下緣
    spec = (("JU_ViseClosingLever", "JU_ViseClosingRoll", "JU_ViseClosingSpring", "vc", 4, (-12.40, -9.45), XL, SPRING_AT[0],
             ([(-9.60, PY + 1.1), (-9.60, 12.0), (-9.50, 8.0), (-8.90, 3.5), (-8.22, -1.5), (-7.98, -5.5), (-7.82, -9.2), (-6.72, vy + 3.1), (-6.12, vy + 1.2), (-6.10, vy - 1.2), (-6.10, yp - 1)],
              [(-8.45, yp - 1), (-8.45, vy - .7), (-8.56, vy + 1.6), (-9.15, vy + 3.6), (-9.40, -8.5), (-9.45, -4.0), (-9.75, 0.0), (-10.20, 4.0), (-10.47, 8.0), (-10.50, 12.0), (-10.50, PY + 1.1)]),
             (-8.45, -6.10), .3125),
            ("JU_JustificationLever", "JU_JustificationRoll", "JU_JustificationSpring", "ju", 5, (-9.30, -1.60), XR, SPRING_AT[1],
             ([(-1.65, PY + 1.1), (-1.65, 0.0), (-1.65, -7.0), (-1.55, vy + 4.8), (-1.15, vy + 2.8), (-.94, vy + .8), (-.92, vy - 1.2), (-.92, yp - 1)],
              [(-2.88, yp - 1), (-2.88, vy - 1.2), (-2.86, vy + .8), (-2.72, vy + 2.8), (-2.57, vy + 4.8), (-2.55, -7.0), (-2.55, 0.0), (-2.55, PY + 1.1)]),
             (-2.88, -.92), .34375))
    for part, roll, spr, w, k, hub, xr, (xa, ys), plan, pad, wire in spec:
        ry, rz = JU.roll(w, 0)
        cx0, cx1 = P.CAM_X[k]
        cy, cz = spring_c(w)
        # 俯視是漸變的弧（C52 p.18 的 BB-9、BB-10）：左右兩條邊各是一條平滑曲線
        outline = [q for side in plan for q in g.spline(side, 8)]
        s = [g.common(g.ex("x", arm, -14, 2), g.ex("z", g.ccw(outline), zp - 3, PZ + 3)), g.cyl((hub[0], PY, PZ), (hub[1], PY, PZ), 1.10, 48),
             g.cyl((pad[0], yp, zp), (pad[1], yp, zp), JU.PAD_R, 40),
             g.box(*pad, yp, vy - .9, zp - .30, zp + .30),
             zcyl(xa, ys, cz, zt + .70, .86, n=40), g.common(zcyl(xa, ys, cz - 1, cz + .1, .86, n=40), g.union(g.cyl((xa - 1, cy, cz), (xa + 1, cy, cz), R_SH, 120), g.box(xa - 1, xa + 1, ys - 1, ys + 1, cz, cz + 1)))]      # 彈簧桿的承肩座
        if w == "vc":                               # 懸臂短軸在滾子左側
            s.append(g.ex("x", g.hull_circles([(ry, rz, .50), (ry, zt + .5, .62)]), -10.50, cx0 - .01))
            s.append(zcyl(-11.9, PY, PZ + .9, PZ + 1.0 + P.SHAFT_D["just"] / 2 + .004, .44, n=32))      # 止付螺絲的凸台（C52 p.18 圖上標 TAPPED HOLE）
        else:                                       # 滾子兩側的夾板直接接到長轂；彈簧座由臂側伸出
            for a, b in ((cx0 - .15, cx0 + .06), (cx1 - .05, cx1 + .21)):
                s.append(g.ex("x", g.hull_circles([(ry, rz, .42), (PY, PZ, 1.05)]), a, b))
        cut = [g.hole((hub[0] - 1, PY, PZ), (hub[1] + 1, PY, PZ), P.SHAFT_D["just"] / 2 + .003, 48),
               g.box(xr - .36, xr + .36, yp - 2, vy - 1.32, zp - 1, zp + .52),
               g.box(xr - .60, xr + .60, yp - 2, vy - .80, zp + JU.PAD_R + .002, zp + 4.5)]
        if w == "vc":
            # 往左的弧臂：從桿身往左分出，由鍋左腳的前上方跨過，末端的叉耳夾住楔下段，橫銷 BB-68 壓著長孔裡的調整螺絲
            # （端部位置由左側照與 EP31 Fig. 5 交會；照片裡弧臂走在鍋腳後面，模型的鍋腳往後斜，只能走前上方）
            py_, pz_ = PIN_W[0] + OFF[1], PIN_W[1] + OFF[2]
            ear = lambda q: g.ex("x", g.hull_circles([(py_, pz_, .30), (py_ + .62, pz_, .30)]), *q)
            s += [horn(), ear(EAR_IN), ear(EAR_OUT), g.box(EAR_OUT[0], EAR_IN[1], py_ + .44, py_ + .90, pz_ - .28, pz_ + .28)]
        lev = A.add(part, g.cut(g.union(*s), *cut), (hub[0] / 2 + hub[1] / 2, PY, PZ), bevel=.05, mat="CastIronPaint")
        A.drive(lev, "rx", "cam", lambda t, w=w: JU.lever(w, t) - JU.lever(w, 0), KB)
        A.turn(lev, (1, 0, 0))
        # 轂上方的油孔（A-901；C52 p.18 圖上標 OIL HOLE、p.21）
        A.oil(lev, ((-10.9 if w == "vc" else -5.6), PY, PZ + 1.10), (0, 0, 1), depth=.50)
        if w == "vc":
            # 楔鉸銷 BB-68（1/4×1 1/4）：帶一片舌板，用 BB-148 鎖在外側叉耳的左面（C52 p.14 照片）
            xh = EAR_OUT[0] - .0005
            hp = g.union(g.cyl((xh - .09, py_, pz_), (xh - .09 + 1.25, py_, pz_), .125, 28, ch=.02), g.ex("x", g.hull_circles([(py_, pz_, .18), (py_ + .44, pz_, .16)]), xh - .09, xh))
            A.cut(lev, g.hole((xh - 1, py_, pz_), (xh + 2, py_, pz_), .1258, 28))
            hg = A.add("JU_WedgeHingePin", hp, (xh, py_, pz_), parent=lev, bevel=0, kind="pin", axis=(-1, 0, 0))
            A.screw("JU_WedgeHingePinScrew", .164, .3125, (xh - .09, py_ + .44, pz_), (1, 0, 0), "round", through=[hg], into=lev, parent=lev)
            A.screw("JU_ViseClosingLeverSetScrew", .375, 1.0, (-11.9, PY, PZ + 1.0 + P.SHAFT_D["just"] / 2 + .004), (0, 0, -1), "sq", into=lev, parent=lev)
        a, b = cx0 + .08, cx1 - .08
        r = A.add(roll, g.cyl((a, ry, rz), (b, ry, rz), JU.ROLL_R, 96, ch=.02, bore=.252), ((a + b) / 2, ry, rz), parent=lev, bevel=0)
        A.drive(r, "rx", "cam", lambda t, k=k: K.spin(k, t), np.arange(0, 361, 1.0))
        A.turn(r, (1, 0, 0))
        # 滾子銷（C52 p.18–21）：銷帶一片舌板，沉在桿側面的槽裡，用一支沉頭螺絲鎖住；抽掉銷滾子才拿得下來
        xf, sg = (-10.283, 1) if w == "vc" else (cx1 + .085, -1)      # 舌板內面、由舌板往滾子的方向
        tf, lf = .125, .62 if w == "vc" else 1.14   # 舌板厚、孔距：齊行滾子這側夾板薄，螺絲放在滾子半徑之外才不會碰到滾子
        xe = b if w == "vc" else cx0 - .145
        u = np.array((0.0, -1.0)) if w == "vc" else np.array((PY - ry, PZ - rz)) / math.hypot(PY - ry, PZ - rz)      # 舌板朝桿身的方向
        q = np.array((ry, rz)) + u * lf
        flag = lambda r, x0, x1: g.ex("x", g.hull_circles([(ry, rz, r), (*q, r - .02)]), min(x0, x1), max(x0, x1))
        A.cut(lev, flag(.33, xf, xf - sg * 1.0), g.hole((xf - sg * 1.0, ry, rz), (xe + sg * .05, ry, rz), .2505, 32))
        pn = "JU_ViseClosingRollPin" if w == "vc" else "JU_JustificationRollPin"
        rp = A.add(pn, g.union(g.cyl((xf - sg * .06, ry, rz), (xe, ry, rz), .25, 32, ch=.02), flag(.31, xf - sg * .002, xf - sg * tf)), (xf, ry, rz), parent=lev, bevel=0, kind="pin", axis=(-sg, 0, 0))
        A.screw("JU_RollPinScrew", .164, .3125, (xf - sg * tf, *q), (sg, 0, 0), "flat", through=[rp], into=lev, parent=rp)      # 掛在它鎖住的銷上，整機拆解才會跟著桿（第 7 組）走
        cam = "DR_Cam04ViseClosing" if k == 4 else "DR_Cam05Justification"
        A.cam(k, cam, r, JU.ROLL_R)
        A.touch(roll, cam, "滾子貼著凸輪", .05)
        # 彈簧組。F-32：C52 p.18 照片以線徑 5/16 為比例尺，外徑約 2.17、約 18 圈
        _spring_set(A, w, lev, part, spr, (2.875 if w == "ju" else 2.17) - wire, wire, 17 if w == "ju" else 18)
        out.append(lev)
    A.touch("JU_ViseClosingLever", "JU_RodCollar", "叉端托墊頂起左推桿的環（滑動接觸）", .05)
    A.touch("JU_JustificationLever", "JU_RodCollar", "叉端托墊頂起右推桿的環（滑動接觸）", .05)
    A.touch("JU_WedgeHingePin", "JU_WedgeAdjustScrew", "鉸銷壓在楔的調整螺絲上（滑動接觸）", .05)
    A.touch("JU_WedgeHingePin", "JU_Wedge", "鉸銷在楔的長孔內滑動", .05)
    return out


# ── 夾口、楔、行長調整 ───────────────────────────────────────
JAW_MOLD = .0065        # 鑄造時夾口後面到鑄模面（EP31 p.36：.003–.008）；第一次前進少走 .004，那時是 .0105（要 ≥ .010）


def _jaw(x0, x1):
    """夾口：後段伸進前後夾板之間夾住行端，腳部在前夾板下方往前伸到座上。"""
    return g.union(g.box(x0, x1, -17.245, P.Y_FACE - OFF[1] - JAW_MOLD, 33.30, 34.395), g.box(x0, x1, -18.34, -17.10, 32.803, 33.31))


def _jaws(A, f, cap):
    # 左：楔 → 楔塊 → 調整桿 → 定位銷 → 左夾口座 → 左夾口
    zm = 33.5
    xf = lambda z: XW + .15 - TAPER * (z - zm)           # 楔的斜面（cam 0，下寬上窄）
    zl, zh = 32.62, 33.46                               # 上緣升起後仍低於左鎖柱的凸耳
    head = g.ex("y", [(XW - .157, zl), (xf(zl), zl), (xf(zh), zh), (XW - .157, zh)], YW - .42, YW + .42)
    # 楔 E-578 是一件到底的長扁桿（C52 p.14：上段與下段各有長孔，下端一側伸出掛彈簧的爪）：上段長孔由支架上的 C-141 導引，
    # 下段長孔裡是閉合桿的鉸銷；桿下降時銷壓著孔底的調整螺絲把楔往下拉，桿上升時楔由彈簧拉起、銷在孔內空走（LMP p.126）。
    # 桿身由支架下方往左後方直直斜到下段的長孔（EP31 Fig. 5、左側照）；長孔順著鉸銷的路徑，近乎垂直
    tab = g.cut(g.box(XW - .157, XW - .037, YW - .42, YW + .42, 30.95, 32.66), g.ex("x", g.rrect(YW - .13, 31.42, YW + .13, 32.34, .125), XW - 1, XW + 1))
    c0 = (PIN_W[0], PIN_W[1] + .050)
    lift = max(pin_path(t)[1] for t in KV)
    c1 = (PIN_W[0] + min(pin_path(t)[0] for t in KV) * (lift + .10) / lift, c0[1] + lift + .10)
    rect = lambda x, y, z, a, b: np.array([(x - a, y - b, z), (x + a, y - b, z), (x + a, y + b, z), (x - a, y + b, z)])
    strip = g.loft([rect(XW - .097, YW, 31.15, .045, .20), rect(XW - .097, YW, 30.40, .045, .20), rect(XBL, c1[0], c1[1] + .10, .075, .25), rect(XBL, c1[0], c1[1] - .02, .075, .25)])
    run = [(c0[0] + y, c0[1] + z - w) for y, z, w in ((*pin_path(t), wedge_z(t)) for t in KV)]       # 橫銷在桿的座標裡走的弧線
    run = sorted({(round(y, 4), round(z, 4)) for y, z in run}, key=lambda q: q[1])
    run = [c0, (min(q[0] for q in run if q[1] < c0[1] + .02), c0[1])] + [q for k, q in enumerate(run) if q[1] > c0[1] + .02 and k % 4 == 0] + [run[-1]]
    yp, zb = PIN_W[0], PIN_W[1] - .68                   # 下段的 Y、下端面
    lo = g.cut(g.union(strip, g.ex("x", g.hull_circles([(*c0, .34), (*c1, .34)]), XBL - .11, XBL + .11), g.box(XBL - .11, XBL + .11, yp - .17, yp + .17, zb, PIN_W[1] - .18)),
               *[g.ex("x", g.hull_circles([(*p, .18), (*q, .18)]), XBL - .2, XBL + .2) for p, q in zip(run, run[1:]) if p != q])
    ys0 = yp + (c1[0] - c0[0]) * (Z_CLAW - c0[1]) / (c1[1] - c0[1]) - .27      # 爪根：長孔前緣的實體
    claw = g.union(g.cyl((XBL, ys0, Z_CLAW), (XBL, Y_CLAW, Z_CLAW), .09, 20), g.sphere((XBL, Y_CLAW, Z_CLAW), .09, 14), g.cyl((XBL, Y_CLAW, Z_CLAW), (XSL - .20, Y_CLAW, Z_CLAW), .09, 20))
    w = A.add("JU_Wedge", g.union(head, tab, lo, claw), (XW, YW, zm), parent=f, bevel=0)
    A.drive(w, "z", "cam", wedge_z, KV)
    # 調整螺絲 E-4352 與螺帽 D-802：由下端往上穿進長孔，頂面承住閉合桿的鉸銷
    A.cut(w, g.hole((XBL, yp, zb - .1), (XBL, yp, PIN_W[1]), .0840, 20))
    s = A.screw("JU_WedgeAdjustScrew", .164, .875, (XBL, yp, PIN_W[1] - .125 - .0005 - .875), (0, 0, 1), "fil", into=w, parent=w, hd=.25, hh=.12)
    nut(A.A, "JU_WedgeAdjustNut", .164, np.add((XBL, yp, zb - .001), OFF), (0, 0, -1), .125, .3125, w)
    # 楔支架（E-1880）：鎖在橫梁左端面，中間的圓座夾住微調套；下緣的 E-703 掛彈簧，彈簧由橫梁一直垂到楔桿下段
    xa, xc = XW - .475, XW - .175                       # 支架腹板的外、內面
    br = g.union(g.box(xa, xc, YW - 1.20, YW + 1.20, 31.45, 32.62), g.box(xa, xc, YW - .36, YW + .36, 30.62, 31.6),
                 g.ex("x", g.hull_circles([(YW, Z_ADJ, .62), (YW - .75, 32.35, .27), (YW + .75, 32.35, .27)]), xa, xc),
                 g.cyl((XW - .92, YW, Z_ADJ), (xc, YW, Z_ADJ), .62, 40, ch=.03),
                 *[g.box(xa, X_END - .002, y - .37, y + .37, 31.45, 32.60) for y in (YW - .83, YW + .83)])
    # 圓座上方的夾耳：開縫，用 G-304 夾緊微調套（C52 p.14、LMP Fig. 5-11）
    ze = Z_ADJ + .78
    br = g.union(br, g.box(-14.90, -14.42, YW - .25, YW + .25, Z_ADJ + .40, ze + .20))
    # 第一個方塊：前緣讓開夾口蓋端塊
    br = g.cut(br, g.box(xa - .1, xc + .1, YW - 1.3, -20.024, 32.72, 34.3), g.hole((XW - 2, YW, Z_ADJ), (XW, YW, Z_ADJ), .3145, 32), g.box(-15.5, -14.40, YW - .03, YW + .03, Z_ADJ + .2, ze + 1))
    br = A.add("JU_WedgeBracket", br, (xc, YW, 32.0), parent=f, bevel=0)
    A.screw("JU_WedgeBushingScrew", .25, .50, (-14.66, YW - .251, ze), (0, 1, 0), "fil", into=br, parent=br)
    A.cut(br, g.hole((-14.66, YW - .5, ze), (-14.66, YW - .03, ze), .137, 20))
    A.A.pin("JU_WedgeBracketPin", .25, np.add((XW - .70, YW, 31.88), OFF), np.add((XW - .70 + .9375, YW, 31.88), OFF), through=[br], parent=br, fit=.0005)       # C-141：穿過楔上段的長孔，導引楔上下
    for y in (YW - .84, YW + .84):
        washer(A.A, "JU_WedgeBracketWasher", .375, np.add((XW - .001, y, 31.85), OFF), (-1, 0, 0), .6875, .035, br)
        A.screw("JU_WedgeBracketScrew", .375, 1.0, (XW - .037, y, 31.85), (1, 0, 0), "hex", through=[br], into=f, parent=br, hd=.50, hh=.24)
        A.cut(br, g.cyl((XW - 1.5, y, 31.85), (XW, y, 31.85), .36, 28))
    zn = 31.055                                     # 上掛點：EP31 Fig. 5 讀得 Z 31.11
    pa, pb = np.array((XSP, YW, zn)), np.array((XSL, Y_CLAW, Z_CLAW))
    e = (pb - pa) / np.linalg.norm(pb - pa) * (.09 + .055)
    A.spring("JU_WedgeSpring", f, pa - e, w, pb + e, .595, .095, 112, {"cam": KV}, ends="hook")
    es = g.turned((XSP - .38, YW, zn), (1, 0, 0), [(0, .07), (.02, .09), (xa - XSP + .27, .09), (xa - XSP + .275, .25), (xa - XSP + .378, .25), (xa - XSP + .378, .1875), (xc - XSP + .34, .1875), (xc - XSP + .37, .16)], 28)
    A.add("JU_WedgeSpringScrew", es, (xa, YW, zn), parent=br, bevel=0, kind="screw", axis=(-1, 0, 0))
    A.cut(br, g.hole((xa - .1, YW, zn), (xc + .1, YW, zn), .1895, 24))
    # 微調套 E-582 自己的外端就是滾花頭，緊接刻度環 E-583，貼著支架的圓座（C52 p.13 組合圖、p.14 單件照；LINE49 左端短而粗的頭）。
    # 比例以 C-141 1/4×15/16 為準：桿徑 5/8、頭徑 .72、頭長 .27；環外徑 .86
    xk = XW - 1.125                                     # 滾花頭的內面
    kn = [((.36 if k % 2 else .335) * math.cos(k * math.pi / 40), (.36 if k % 2 else .335) * math.sin(k * math.pi / 40)) for k in range(80)]
    bush = g.cut(g.union(g.cyl((xk - .01, YW, Z_ADJ), (XW - .1575, YW, Z_ADJ), .3125, 32, ch=.02), g.ex("x", g.ccw([(YW + a, Z_ADJ + b) for a, b in kn]), xk - .235, xk - .025),
                         g.cyl((xk - .27, YW, Z_ADJ), (xk, YW, Z_ADJ), .33, 40, ch=.03)), g.hole((XW - 3, YW, Z_ADJ), (XW, YW, Z_ADJ), .189, 24))
    bush = A.add("JU_AdjustBushing", bush, (XW - 1.2, YW, Z_ADJ), parent=br, bevel=0, handle=1)
    cl = A.add("JU_AdjustCollar", g.cut(g.cyl((xk + .002, YW, Z_ADJ), (XW - .922, YW, Z_ADJ), .43, 48, ch=.02), g.hole((XW - 3, YW, Z_ADJ), (XW, YW, Z_ADJ), .313, 32)), (XW - 1.02, YW, Z_ADJ), parent=bush, bevel=0)
    A.screw("JU_AdjustCollarScrew", .112, .1875, (XW - 1.02, YW, Z_ADJ + .4275), (0, 0, -1), "set", into=cl, parent=cl)
    A.cut(bush, zcyl(XW - 1.02, YW, Z_ADJ + .235, Z_ADJ + .5, .058, n=16))        # 止付螺絲的尖端落在套上的淺窩
    # 夾口蓋左端的開口：楔塊與調整桿由下面放得進來；鎖緊螺絲的凸耳底下讓出桿的高度
    A.cut(cap, g.box(-14.5, -13.40, YW - .42, YW + .42, 32, 33.60), g.box(-14.5, -13.0, YW - .18, YW + .18, 32, 33.62))

    x0 = -13.47
    wb = g.ex("y", [(xf(32.86) + .0005, 32.86), (x0, 32.86), (x0, 33.57), (xf(33.57) + .0005, 33.57)], YW - .40, YW + .40)
    # 調整桿：每 1/2 em 一條圓槽
    em2 = P.POINT * 6
    xg, xa0 = -7.42 + 14 * em2, x0 - .34                 # 定位銷落在的槽、桿的左端
    pr = [(0, R_ADJ)]
    for k in range(int((xa0 + .55 - xg) / em2), int((-4.42 - xg) / em2) + 1):
        x = xg + k * em2 - xa0
        pr += [(x - .021, R_ADJ), (x - .021, R_ADJ - .035), (x + .021, R_ADJ - .035), (x + .021, R_ADJ)]
    pr += [(-4.24 - xa0, R_ADJ)]
    ar = A.add("JU_AdjustRod", g.turned((xa0, YW, Z_ADJ), (1, 0, 0), pr, 28), (x0, YW, Z_ADJ), parent=f, bevel=0)
    A.drive(ar, "x", "cam", lambda t: jaw_left(t) - jaw_left(0), KV)
    A.add("JU_WedgeBlock", g.cut(wb, g.hole((xa0 - .002, YW, Z_ADJ), (x0 + 1, YW, Z_ADJ), R_ADJ + .0015, 28)), (x0 - .2, YW, Z_ADJ), parent=ar, bevel=0)
    d = -.012                                           # 正常位置整組比夾緊時偏左 .012
    lb = g.cut(g.box(-6.75, -5.30, -20.34, -18.42, Z_TOP + .003, 34.25), g.hole((-8, YW, Z_ADJ), (-4, YW, Z_ADJ), R_ADJ + .0025, 28),
               g.box(-6.42, -5.48, -18.47, -18.1, 32, 33.33))
    lb = A.add("JU_JawLeftBlock", lb, (-6.0, YW, Z_TOP), parent=ar, bevel=.03)
    zk = Z_ADJ + R_ADJ - .030
    A.add("JU_LockPin", g.cyl((xg, -20.42, zk), (xg, -18.9, zk), .0620, 16), (xg, YW, zk), parent=lb, bevel=0)
    A.cut(lb, g.hole((xg, -21, zk), (xg, -18.8, zk), .0630, 16))
    A.cut(ar, g.box(xg - .064, xg + .064, YW - .3, YW + .3, Z_ADJ + R_ADJ - .094, Z_ADJ + .3))
    zs = P.Z_DEL + SEAT + .74 - .025 - OFF[2]          # 滑座在低位時行擋塊（DL_FELineStop）的底面；夾口在行端以外要低於它
    jl = g.cut(_jaw(-8.48 + d, X1 + d), g.box(-9, -7.55, -19, -17.95, 32, 34), g.box(-9, X1 + d - .45, -18, -16, zs, 35))
    jl = g.union(jl, g.box(-6.4, -5.5, -18.45, -18.2, 32.803, 33.31))
    jl = A.add("JU_JawLeft", jl, (X1 + d, -17.0, 34.0), parent=lb, bevel=.012)
    for x in (-6.20, -5.70):                            # 夾口鎖在座上（C52 p.16–17，G-777）
        A.screw("JU_JawLeftScrew", .25, 1.25, (x, -19.30, 33.055), (0, 1, 0), "fil", through=[lb], into=jl, parent=lb, spot=1.5)

    # 右：座固定、夾口可左右微動
    rb = g.cut(g.box(-1.35, -.05, -20.34, -18.42, Z_TOP + .002, 34.25), g.box(-.95, -.35, -18.75, -18.2, 32, 33.33))
    rb = A.add("JU_JawRightBlock", rb, (-.7, YW, Z_TOP), parent=f, bevel=.03)
    q = JAW_FREE                                        # 平時被泵停止桿的彈簧推離固定擋塊，行撐緊時才往右壓到底（LMP p.156–158）
    xr = P.X_RJAW + 1.80 + q
    jr = g.union(_jaw(P.X_RJAW + q, xr), g.box(-.90 + q, -.42 + q, -18.72, -18.2, 32.803, 33.31))
    jr = A.add("JU_JawRight", jr, (P.X_RJAW + q, -17.0, 34.0), parent=rb, bevel=.012)
    A.drive(jr, "x", "cam", lambda t: jaw_right(t) - q, KJ)
    for x in (-1.15, -.65):                             # 螺絲鎖在夾口上、隨夾口微動（.006）；座上的孔大 .012（C52 p.16–17，E-9）
        A.screw("JU_JawRightScrew", .25, .875, (x, -18.80, 33.055), (0, 1, 0), "fil", through=[rb], into=jr, parent=jr, spot=2.0)
    A.add("JU_JawRightRoll", zcyl(xr + .02, -17.62, 32.83, 33.29, .19, n=28, ch=.02), (xr + .02, -17.62, 33.06), parent=jr, bevel=0)
    A.cut(jr, zcyl(xr + .02, -17.62, 32, 34, .193, n=28))
    ya, za = -19.10, 33.98
    # 右端停在 1.38：面板下方中央那支螺絲往前退出來時，頭要從桿端旁邊過去（長度型錄沒有印，C）
    A.add("JU_AdjustBar", g.cyl((-6.70, ya, za), (1.38, ya, za), .09375, 16, ch=.01), (-2.5, ya, za), parent=f, bevel=0)
    for o in (lb, rb, cap):
        A.cut(o, g.hole((-8, ya, za), (3, ya, za), .110 if o is lb else .0955, 20))
    em = P.POINT * 12
    marks = [g.box(-9.6 + i * em - .006, -9.6 + i * em + .006, -21, -20.90, 34.12, 34.24 + .1 * (i % 5 == 0)) for i in range(30)]
    A.add("JU_EmScale", g.cut(g.box(-9.7, -4.52, -20.91, -20.80, 34.12, 34.52), *marks), (-7.2, -20.9, 34.3), parent=cap, bevel=0)
    A.cut(cap, g.box(-9.7, -4.52, -21, -20.80, 34.12, 34.52))
    for x in (-9.60, -4.62):
        A.screw("JU_EmScaleScrew", .112, .15625, (x, -20.91, 34.43), (0, 1, 0), "round", through=["JU_EmScale"], into=cap, parent=cap, hd=.16)


# ── 安全停機（vise automatic） ───────────────────────────────
XS, YS, RS = -3.00, -19.56, .115                    # 停機桿與半徑
REACH = .345                                        # dog 尾端伸到鑄模面前方的量＝模盤全進時被推前的行程；鑄模面離全進還有 .13 以上時就要停機
ZD = P.DISK_Z - OFF[2] - 4.935                      # 安全 dog 高度：對著模盤正下方鑄模體的平面，並讓開模盤轉動時定位銷掃過的圓（半徑 4.91）
NOSE = P.Y_FACE - OFF[1] + REACH                    # dog 尾端在正常位置的 Y
PRESS = 1 / 32                                      # 滑座坐到底時把停機桿壓低的量
CLR = .010                                          # 桿被壓低時 pawl 與 dog 的間隙
SEAT = P.stroke("first_elevator")[0]                # 滑座坐在夾口蓋上
CAST = K.FE.s(120)                                  # 鑄造時的位置（對位微升 .010 之後）：螺絲在這裡壓低 PRESS
# 行程預算（吋）：dog 推前約 .21 → 扣 pawl 前的空隙 .030 → 桿下端約 .19 → 搖桿 98：60 → 連接桿 .30 → 扣叉口空隙 .030 → 端柱 .266（離合器全脫開）。
# dog 尾端伸出 REACH，所以推到 .21 時鑄模面離全進還有約 .13。
Y_DOG, Y_PAWL = -18.95, -18.98                      # dog 前端、pawl 後面（正常位置）
Z_HANG = 34.36                                      # 桿以夾口蓋的孔為支點往前擺
SLACK, FORK_GAP = .005, .030                        # 桿–搖桿、搖桿–連接桿；叉口前緣–端柱（接合位置）
ZV0, ZV1 = K.ST.VABAR_Z[0] - OFF[2], K.ST.VABAR_Z[1] - OFF[2]      # 搖桿與連接桿同高
YV = YS - RS - SLACK                                # 搖桿後面
VW = .30                                            # 搖桿寬
XF = K.ST.STUD[0]                                   # 搖桿右端頂到連接桿前端的 X
PVX = (XF + K.ST.VA_RATIO * XS) / (1 + K.ST.VA_RATIO)
PVY = YV - VW / 2                                   # 搖桿樞軸（X, Y）
R_HEAD = .17                                        # 連接桿前端圓頭半徑
Y_HEAD = YV + SLACK + R_HEAD                        # 圓頭中心


def dog_y(t):
    return -max(0.0, K.POT.s(t) - (P.MOLD_STROKE - REACH))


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


def _m10(name):
    """A 群匯出的名稱（起停掣子重做完成前沒有）。"""
    from . import m10_drive as D
    return getattr(D, name, None)


def stud_r():
    return _m10("R_STUD") or .125


def _safety(A, f, cap):
    kn = sorted(set(K.knots("mold_slide", step=1.0)) | set(K.knots("first_elevator", step=.5)) | set(np.r_[np.arange(32, 48, .2), np.arange(184, 196, .2), np.arange(266, 278, .2), np.arange(300, 345, .5)].round(3)))
    zf = ZD - .15                                   # dog 前端下平面
    # dog 中空，尾端鎖著緩衝螺絲（E-349）；橫銷（E-61）穿過長槽固定在夾口架，壓簧（E-64）在銷與螺絲之間把 dog 推回後方
    yb = NOSE - .25                                 # 緩衝螺絲前端＝彈簧後座
    yq = yb - 1.50 - .0625                          # 橫銷；彈簧裝入長 1.50，dog 到底時 1.28（自由長 1 15/16）
    d = g.cut(ycyl(XS, ZD, Y_DOG, NOSE - .045, .25, n=40, ch=.03), g.box(XS - 1, XS + 1, -20, Y_DOG + REACH + .03, ZD - 1, zf), ycyl(XS, ZD, yq - .09, yb + 1, .180, n=32),
              ycyl(XS, ZD, yb - .01, yb + 1, .2195, n=32), g.box(XS - 1, XS + 1, yq - .0640, yq + REACH + .08, ZD - .0640, ZD + .0640))
    d = A.add("JU_VADog", d, (XS, NOSE, ZD), parent=f, bevel=0)
    A.drive(d, "y", "cam", dog_y, kn)
    A.add("JU_VADogBuffer", g.turned((XS, yb, ZD), (0, 1, 0), [(0, .19), (.02, .2185), (.205, .2185), (.205, .28), (.235, .28), (.25, .25)], 32), (XS, NOSE, ZD), parent=d, bevel=0)
    A.touch("JU_VADogBuffer", "CA_MoldBody", "模盤前進時把安全 dog 往前推（LMP p.113）", .05)
    A.cut(f, g.hole((XS, -19, ZD), (XS, -17, ZD), .254, 40), g.box(XS - .42, XS + .58, -21, -18.70, 22.3, ZD + .36),       # 右側多留 .16，pawl 才能整個由側面滑出、再往前拿
          *[g.box(XS - RS - .005, XS + RS + .005, YS - RS - q, YS + RS + .005, *z) for q, z in ((2.2, (22, 25)), (.075, (30.6, 33)))])     # 下端的槽往前開通：桿可以往前擺，也由這裡拿出來
    A.pin("JU_VADogPin", .125, (XS - .375, yq, ZD), (XS + .375, yq, ZD), through=[f], parent=f, fit=.0005)
    A.cut(f, g.hole((XS - .30, yq, ZD), (-5.0, yq, ZD), .0635, 20))                # 銷孔往左通到橫梁中間的窗口：銷往左退出 dog，由窗口拿出來
    A.spring("JU_VADogSpring", f, (XS, yq + .0625, ZD), d, (XS, yb, ZD), .34375 - .048, .048, 13, {"cam": kn}, ends="closed")
    A.cut(cap, g.hole((XS, YS, 34), (XS, YS, 35), RS + .007, 24))
    zp = zf - CLR + PRESS                           # pawl 上緣（桿在上）
    ztop = 34.72 + .45
    dn = np.array((0, 0, -PRESS))                   # 正常位置（cam 0）桿被鐘形臂壓低
    zc = BC[1] + .05 - .09375                       # 壓桿銷（E-184）：鐘形臂橫臂壓在它的右端
    # 桿下段加厚成座，背面有一道 C 形圓槽；pawl 的圓根由側面滑進槽裡（C52 p.22 E-1025、E-59 照片），彈簧（E-60）把它往後推
    hy, hz = YS + .235, zp - .41
    ear = g.cut(g.box(XS - .15, XS + .15, YS - RS + .045, Y_PAWL - .145, zp - .54, zp - .06), g.hole((XS - 1, hy, hz), (XS + 1, hy, hz), .1115, 28),
                g.box(XS - 1, XS + 1, hy, -18, hz - .1015, hz + .0315))
    # 上端的導柱（E-185）另外鎖上去：拆下它，桿才能從中橫梁前面的開口拿出來
    zj = 30.88                                      # 在上橫梁（31）之下
    r = A.add("JU_VAStopRod", g.cut(g.union(zcyl(XS, YS, 22.45, zj, RS, n=24, ch=.02), zcyl(XS, YS, zc + PRESS - .24, zc + PRESS + .24, .165, n=24, ch=.04),
                                            g.ex("x", g.fillet([(YS - .11, 26.72), (YS - .11, 25.62), (YS + .62, 25.62), (YS + .62, 26.40), (YS + .40, 26.72)], [.05, .05, .15, .10, .10]), XS - .14, XS + .14),      # 中段的寬塊（EP31 Fig. 13 的 2：長約 1.3、寬約 .85 吋）
                                            g.cut(ear, ycyl(XS, zp - .15, Y_PAWL - .30, -18, .088, n=20)),
                                            g.box(XS + .16, XS + .22, YS, YS + .46, 27.93, 28.06), g.box(XS, XS + .22, YS - .05, YS + .05, 27.93, 28.06),
                                            g.cyl((XS - .10, YS + .40, 27.9785), (XS + .18, YS + .40, 27.9785), .060, 16)), zhole(XS, YS, zj - .40, zj + 1, .0720, 16)).move(*dn),
              (XS, YS, ztop - PRESS), parent=f, bevel=0)
    A.add("JU_VAGuideStud", g.union(zcyl(XS, YS, zj + .001, ztop, RS, n=24, ch=.02), zcyl(XS, YS, zj - .36, zj + .1, .070, n=16, ch=.01)).move(*dn), (XS, YS, ztop - PRESS), parent=r, bevel=0, kind="pin", axis=(0, 0, 1))
    A.drive(r, "z", "cam", lambda t: stop_z(t) + PRESS, kn)
    A.pin("JU_VARodPin", .1875, (XS - .53, YS, zc), (XS + .47, YS, zc), through=[r], parent=r, fit=.0005)
    pw = g.union(g.ex("x", g.circle(hy, hz, .110, 24), XS - .15, XS + .15), g.box(XS - .15, XS + .15, hy, Y_PAWL, hz - .10, hz + .03), g.box(XS - .15, XS + .15, Y_PAWL - .14, Y_PAWL, hz - .10, zp))
    pw = A.add("JU_VAPawl", pw.move(*dn), np.add((XS, hy, hz), dn), parent=r, bevel=0)
    A.spring("JU_VAPawlSpring", r, np.add((XS, Y_PAWL - .299, zp - .15), dn), pw, np.add((XS, Y_PAWL - .141, zp - .15), dn), .130, .016, 4, {}, ends="closed")
    A.spring("JU_VASpring", f, (XS, YS + .40, 30.6), r, (XS, YS + .40, 27.90 - PRESS), .30, .035, 30, {"cam": kn}, ends="hook")
    A.fuse(f, g.box(XS - .3, XS + .3, YS + .15, YS + .65, 30.9, 31.6))
    A.cut(f, g.box(XS - .2, XS + .2, YS + .10, YS + .70, 30.40, 30.86), g.box(XS - .07, XS + .07, YS + .10, YS + .70, 30.40, 31.0))
    # 壓桿鐘形臂：支架鎖在中橫梁頂面、停機桿右側
    xa, xb, zt = XS + .20, XS + .40, 24.552
    A.cut(f, g.box(xa - .05, xb + .95, BC[0] - .26, YS + .36, zt - .002, 26.6))
    rc = (SBACK + BC_R + .0020, BC[1] + BC_H)
    br = g.union(g.box(xb + .03, xb + .90, BC[0] - .22, YS + .30, zt, zt + .22), g.ex("x", g.hull_circles([(*BC, .24), (BC[0], zt + .25, .24), (BC[0] + .5, zt + .15, .12)]), xb + .03, xb + .34))
    br = A.add("JU_VABracket", g.cut(br, g.hole((xb, *BC), (xb + 1, *BC), .0835, 20)), (xb + .4, BC[0], zt), parent=f, bevel=.015)
    for y in (BC[0] + .02, YS + .08):
        A.screw("JU_VABracketScrew", .164, .75, (xb + .64, y, zt + .22), (0, 0, -1), "round", through=[br], into=f, parent=br)
    # 鐘形臂的樞軸就是軸肩螺絲（E-1857），尾端鎖螺帽（D-802）
    ps = g.cut(g.turned((xa - .115, *BC), (1, 0, 0), [(0, .13), (.02, .17), (.10, .17), (.10, .124), (xb + .029 - xa + .115, .124), (xb + .029 - xa + .115, .082), (.80, .082), (.82, .06)], 28), g.box(xa - .2, xa - .07, BC[0] - .02, BC[0] + .02, BC[1] - 1, BC[1] + 1))
    ps = A.add("JU_VARodLeverScrew", ps, (xa, *BC), parent=br, bevel=0, kind="screw", axis=(-1, 0, 0))
    nut(A.A, "JU_VARodLeverNut", .164, np.add((xb + .342, *BC), OFF), (1, 0, 0), .125, .3125, ps)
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
    # 搖桿（E-201）：平放的直條，夾在右腿的橫槽裡。桿的下端把左端往前推，右端把連接桿往後推
    A.fuse(f, g.box(PVX - .36, -.85, PVY - .30, YV + .30, 22.24, ZV0 - .025))                      # 樞軸銷的下座：從右腿左緣（LEG_R 的 −1.31）往左凸，右緣 −.85 只是埋進腿裡的重疊量
    A.cut(f, g.box(XS - .42, LEG_R[1] + .3, PVY - .43, YV + .26, ZV0 - .03, ZV1 + .04))
    lv = g.fillet([(XS - .24, YV), (XS - .24, YV - .17), (PVX - .85, YV - .17), (PVX - .75, YV - VW), (XF + .26, YV - VW), (XF + .26, YV)], [.05, .06, .05, .05, .20, .04])
    lv = A.add("JU_VALever", g.cut(g.ex("z", lv, ZV0, ZV1), zhole(PVX, PVY, 22, 24, .1265, 24)), (PVX, PVY, ZV0), parent=f, bevel=.02)
    A.pin("JU_VALeverPin", .25, (PVX, PVY, ZV0 - .30), (PVX, PVY, ZV0 - .30 + 1.1875), through=[f], parent=f, fit=.0005)
    # 銷孔往下打通，右腿左緣在下座底下開一個缺口：銷往下退 1.3 再往左拿出來，搖桿才能往右抽（C：目錄圖看不到孔的下端）
    A.cut(f, zhole(PVX, PVY, 22.1, ZV0, .1255, 24),
          g.ex("z", g.fillet([(LEG_R[0] - .1, PVY - .17), (PVX + .16, PVY - .17), (PVX + .16, PVY + .17), (LEG_R[0] - .1, PVY + .17)], [0, .12, .12, 0]), 20.70, 22.24))
    A.route("JU_VALeverPin", [(0, 0, -1.55), (-.90, 0, 0), (0, -1, 0)])
    # 連接桿（E-406）：前端圓頭只被搖桿頂到（夾口架要能翻下），中段兩次往左讓開再回來，後端開口叉套在端柱上
    (sx, sy), rs = K.ST.stud(0), stud_r()
    sy -= OFF[1]
    yf = sy - rs - FORK_GAP                         # 叉口底
    w, xm = .24, sum(K.ST.ROD_X) / 2 - .09
    top = [(XF, Y_HEAD + .5), (XF, -13.95), (xm, -13.55), (xm, -8.6), (XF + .02, -8.2), (XF + .02, -2.6), (xm, -2.2), (xm, yf - 1.35), (sx, yf - .75), (sx, yf - .10)]
    ro = rs + .012                                  # 叉口半寬
    ba = g.union(*[g.ex("z", q, ZV0, ZV1) for q in (g.circle(XF, Y_HEAD, R_HEAD, 32), g.rect(XF - R_HEAD, Y_HEAD, XF + R_HEAD, Y_HEAD + .55), g.thick(top, w, [0, *[.25] * 8, 0]),
                                                    g.rrect(XF - .17, -18.95, XF + .17, -17.75, .16),
                                                    g.rrect(sx - ro - .13, yf - .30, sx + ro + .13, yf + .95, .12))])
    fork = [(sx - ro, yf + 2), (sx - ro, yf + rs)] + g.arc(sx, yf + rs, rs, 180, 360, 16) + [(sx + ro, yf + rs), (sx + ro, yf + 2)]
    ba = A.add("JU_VABar", g.cut(ba, g.ex("z", g.ccw(fork), ZV0 - 1, ZV1 + 1), g.ex("z", g.rrect(XF - .08, -18.80, XF + .08, -17.90, .075), ZV0 - 1, ZV1 + 1)),
               (XF, Y_HEAD, ZV0), parent="FR_Column", bevel=.02)
    x0 = xm - w / 2 - .03                           # 立柱左外側的兩個導耳：蓋住桿的頂面（下面是 E-152，左右由兩端的螺柱定位）
    for y in (-11.4, -1.3):                         # 左側敞開：桿往前退、叉口離開後端螺柱後，往左錯開 .15，再往前抽出來
        A.fuse("FR_Column", g.box(x0 - .12, P.COL["x0"] + .1, y, y + .6, ZV1 + .015, ZV1 + .24))
        A.cut("FR_Column", g.box(x0 - .5, P.COL["x0"] - .01, y - .5, y + 1.1, ZV0 - .30, ZV1 + .015))
    A.route("JU_VABar", [(0, -.8, 0), (-.15, 0, 0), (0, -1, 0)])
    # 第一升降滑座上的調整螺絲（隨滑座；正常位置＝傳送高度，比鑄造位置高 5.2）：C52 p.5 把 E-204、C-93 列在滑座頁，
    # 和中央止擋螺絲 E-429 一樣鎖在滑座頂端往後伸的懸臂（LMP p.112 overhanging portion）裡，螺帽坐在懸臂頂面
    zt = ztop - PRESS - CAST
    zh = P.Z_CAP - SEAT + .98 - OFF[2]         # 懸臂頂面（同 m04_delivery 的 CZ＋.98）
    A.A.cut("DL_FESlide", zcyl(XS, YS, zh, zh + 1, .36, n=32).move(*OFF))
    vs =A.add("JU_VAScrew", g.cut(zcyl(XS, YS, zt, zt + 1.4375, .1875, n=24, ch=.03), g.box(XS - .3, XS + .3, YS - .025, YS + .025, zt + 1.34, zt + 2)), (XS, YS, zt), bevel=0, kind="screw", axis=(0, 0, 1))
    nut(A.A, "JU_VAScrewNut", .375, np.add((XS, YS, zh + .001), OFF), (0, 0, 1), .125, .50, vs)
    A.A.cut("DL_FESlide", zhole(XS, YS + OFF[1], zt + OFF[2] - 1, zt + OFF[2] + 2, .1885, 24))


# ── 夾口鎖柱、鎖緊螺絲、平衡彈簧 ─────────────────────────────
LOCK_R = VISE_STUD_R                                # 右鎖柱軸心（X, Z），座在立柱凸台
LOCK_L = (-13.62, 34.05)                            # 左鎖柱軸心，座在模盤齒輪臂往上加的凸座
Y_BOSS, Y_LOCK = -14.0, -15.95                      # 凸台前面、鎖柱前端
R_STUDL = .36


def _locks(A, f, cap):
    """兩支鎖柱是空心套柱，鎖緊螺絲穿過夾口蓋兩端、以前端小頭與徑向小銷卡進柱內（LMP p.123、Fig. 1-11；C52 p.8、p.10）。"""
    # 調整襯套直接裝在夾口蓋的前面，螺絲的粗圓柱（徑 1 吋）從那裡往前露出約 2 吋（C52 p.8、EP31 Fig. 5）；端面位置由 EP31 Fig. 5 與 LINE49 交會
    ext = 1.35
    y0, y1 = -20.85 + OFF[1], -16.40 + OFF[1]
    yf = y0 - ext - .62                             # 螺絲的前端面
    nb = .88                                        # 襯套長：後端停在楔頭（Y −19.82）之前
    A.fuse("CA_MoldGearArm", g.box(LOCK_L[0] - .55, LOCK_L[0] + .55, Y_BOSS, Y_BOSS + 1.5, 30.4, LOCK_L[1]), g.cyl((LOCK_L[0], Y_BOSS, LOCK_L[1]), (LOCK_L[0], Y_BOSS + 1.5, LOCK_L[1]), .55))
    A.cut("CA_MoldGearArm", g.box(LOCK_L[0] - .8, LOCK_L[0] + .8, Y_BOSS - .5, Y_BOSS, 31.4, LOCK_L[1] + .8))
    # 鎖緊螺絲前端是帶頸的圓頭（C52 p.10 E-1875 照片），圓頭一側銑平；柱內橫著一支偏心的銷（E-231），平的一側朝銷時才能進出，轉 90 度後圓頭扣在銷後面
    yn, hp = 5.81 + ext, .17                            # 頸的中心（螺絲座標）、銷離軸心的高度
    yl = yf + yn - Y_BOSS                    # 銷在鎖柱座標的 Y
    st = g.cut(g.turned((0, 1.0, 0), (0, -1, 0), [(0, .24), (.03, .27), (1.0, .27), (1.0, .50), (1.12, .50), (1.12, R_STUDL), (2.92, R_STUDL), (2.95, R_STUDL - .03)], 40), g.hole((0, -.9, 0), (0, -3, 0), .205, 28),
               g.hole((-1, yl, hp), (1, yl, hp), .0630, 20))
    x = g.cut(g.turned((0, 0, 0), (0, 1, 0), [(0, .475), (.025, .50), (ext + .62 + nb - .08, .50), (ext + .62 + nb - .04, .46), (ext + .62 + nb - .04, .19), (yn - .10, .19), (yn - .08, .095), (yn + .08, .095), (yn + .10, .19), (yn + .21, .19), (yn + .24, .15)], 48),
              g.box(.10, 1, yn + .07, yn + 1, -1, 1), g.cyl((0, -.1, 0), (0, .12, 0), .065, 20))                  # 端面中央的小孔（LINE49、C52 p.8）
    # 手柄 E-138 是一支穿過螺絲頭、可以滑動的等徑圓桿，兩端各鎖一顆旋頭 E-236（C52 p.10 E-1875、p.13 虛線圖：短圓柱、端面有槽）；
    # 正常靠自重滑到一邊。長度與兩支的斜度照 LINE49（67 px／吋）：下端離軸心約 3.7 吋、上端約 1.4，斜 47 度與 55 度
    kb = [(0, .19), (.02, .23), (.17, .24), (.27, .24), (.29, .22)]
    # 鎖緊螺絲的調整襯套 E-4733：前端是帶齒槽的凸緣，鎖在夾口蓋前面（C52 p.8、p.10）
    bs = g.cut(g.union(g.cyl((0, -.13, 0), (0, -.002, 0), .70, 48), g.cyl((0, -.05, 0), (0, nb, 0), .58, 48)), g.hole((0, -1, 0), (0, 2, 0), .504, 48),
               *[g.box(-.05, .05, -.2, -.045, .60, .8).rot("y", k * 22.5) for k in range(16)])
    for (cx, cz), base, rib in ((LOCK_R, "FR_Column", (1.06, LOCK_R[0])), (LOCK_L, "CA_MoldGearArm", (LOCK_L[0], -13.44))):
        A.A.cut(base, g.hole((cx, Y_BOSS - .1, cz), (cx, Y_BOSS + 1.05, cz), .272, 32))
        sd = A.A.add("JU_ViseLockStud", st, (cx, Y_BOSS, cz), None, base, local=True, bevel=0)
        pn = A.A.pin("JU_ViseLockStudPin", .125, (cx - .1875, Y_BOSS + yl, cz + hp), (cx + .1875, Y_BOSS + yl, cz + hp), parent=sd)
        if cx > -5:                                                     # 右柱：面板架左下角離銷端只有 .31，抽不出來；往左抽，再由模盤上方拿走
            A.A.route(pn, [(-1.5, 0, 0), (0, 0, 1.8), (0, 1, 0)])
        end = (cx - .64, cx + .72) if cx > -5 else (cx - .72, cx + .64)
        A.A.fuse(cap, g.cyl((cx, y0 + .3, cz), (cx, y1, cz), .46, 40), g.box(*rib, y0 + .3, -18.005 + OFF[1], cz - .30, cz + .30),
                 g.box(*end, y0, y0 + nb - .06, 32.86 + OFF[2], 34.72 + OFF[2]))                 # 夾口蓋兩端的方塊，襯套裝在裡面
        A.A.cut(cap, g.hole((cx, y0 - 1, cz), (cx, y1 + 1, cz), .194, 32), g.hole((cx, y0 - 1, cz), (cx, y0 + nb + .004, cz), .5815, 48))
        A.A.add("JU_ViseLockBushing", bs, (cx, y0, cz), None, cap, local=True, bevel=0)
        d, n, m = np.array((-.576, 0, -.817) if cx > -5 else (-.683, 0, -.730)), 3.46, 1.16
        d = d / np.linalg.norm(d)
        c = np.array((0, .40, 0))
        sw = A.A.add("JU_ViseLockScrew", g.cut(x, g.hole(c - d, c + d, .158, 24)), (cx, yf, cz), None, cap, local=True, bevel=0)
        o = np.array((cx, yf, cz)) + c
        hd = A.A.add("JU_ViseLockHandle", g.cyl(o - d * m, o + d * n, .15625, 24, ch=.02), o, parent=sw, bevel=0, handle=1, kind="pin", axis=tuple(d))
        for e, u in ((n - .02, d), (m - .02, -d)):
            A.A.add("JU_ViseLockKnob", g.cut(g.turned(o + u * e, u, kb, 24), g.hole(o + u * (e - .1), o + u * (e + .025), .1568, 20)), o + u * e, parent=hd, bevel=0, kind="pin", axis=tuple(u))
    A.cut(cap, g.box(-14.5, -13.76, YW - .46, YW + .46, 33.2, 33.78))      # 左凸耳底下讓楔升起


def _balance(A, f):
    """平衡彈簧 E-1260：沿機器左外側，前鉤掛在夾口架左腿凸台上的鉤 E-1261，後鉤掛在底座左大梁上的立柱；夾口架放倒時才拉長。

    EP31 Fig. 2 的後端掛在鍋平衡彈簧座 F-1820（CA_PotSpringBase）上。支座與鍋腳改過以後重新量過：那條斜線（左側照 h2 量得由 (−12.8, −20.8, 21.0)
    往 (−6, −4.9, 17.7)）與夾口閉合桿往左的弧臂交叉，並擦到鑄模齒輪臂支座與它的螺絲，仍立在底座上（C，數字見 docs/modules/05.md）。
    """
    D, d, n, r = 1.5 - .25, .25, 53, .18
    L = n * d + D + .55
    z = 20.90 + OFF[2]
    q = np.array((-13.00, -20.40 + OFF[1], z))      # 前鉤柱中心；左側照量得鉤在 X −12 時 (Y −20.8, Z 21.0)
    e = np.array((-.1226, .9925, 0))
    e /= np.linalg.norm(e)
    off = off2 = r + d / 2 + .0065                  # 彈簧掃掠後線材略扭，多留 .004
    b = q + e * (L - off - off2)
    # 左腿往左伸的圓凸台，端部車圓套 E-1261，兩支方頭止付螺絲 E-4427 由下面頂住
    by, bz, x0, x1 = -18.22 + OFF[1], 20.45 + OFF[2], -12.45, -11.58
    rod = lambda a, c, rr: g.cyl((a, by, bz), (c, by, bz), rr, 36)
    A.A.fuse(f, rod(x0, LEG_L[0] + .3, .36))
    A.A.cut(f, g.cut(rod(x0 - .3, x1, .8), rod(x0 - 1, x1 + 1, .30)))
    hk = g.union(g.cut(rod(x0 + .05, x1 - .02, .60), rod(x0 - 1, x1 + 1, .3008)), g.rod([(-11.98, by - .15, bz + .42), (-11.98, by - .75, z + 1.05), (q[0], q[1], z + 1.05), (q[0], q[1], z - .45)], r, .32, 28))
    hk = A.A.add("JU_BalanceHook", g.cut(hk, rod(x0 - 1, x1 + 1, .3008)), (-11.98, by, bz), parent=f, bevel=0)
    for x in (-12.27, -11.75):
        A.A.screw("JU_BalanceHookScrew", .3125, .8125, (x, by, bz - .3008 - .8125), (0, 0, 1), "sq", into=hk, parent=hk, hd=.34, hh=.22)
    # 後柱
    zc = lambda a, c, rr: g.cyl((b[0], b[1], a), (b[0], b[1], c), rr, 32)
    A.A.fuse("FR_Base", zc(16.6, z - 1.15, .42), zc(z - 1.4, z + .24, r + .03))
    A.A.cut("FR_Base", g.cut(zc(z - .5, z + .5, .9), zc(z - 1, z + .24, r)))         # 車圓，鉤才貼得住；柱頂不加圓頭才拿得起來
    pa, pb = q - e * off, b + e * off2
    sp = A.A.spring("JU_ViseBalanceSpring", hk, pa, "FR_Base", pb, D, d, n, {}, ends="hook")
    B, R, Ls = g.basis(pb - pa), D / 2, float(np.linalg.norm(pb - pa))

    def unhook(v):
        """拆裝時兩端的鉤往左撥開（鉤繞著接第一圈的那一點轉），整支彈簧才能從兩根柱旁拿走。"""
        u = (np.asarray(v, float) - pa) @ B
        for z0, s, m in ((R, 1, slice(None, 8 * g.WSEG)), (Ls - R, -1, slice(-8 * g.WSEG, None))):          # 兩端各 8 個截面是鉤（geom.helix_spring）
            x, w = u[m, 0] - R, u[m, 2] - z0
            c, k = math.cos(math.radians(110)), s * math.sin(math.radians(110))
            u[m, 0], u[m, 2] = R + x * c - w * k, z0 + x * k + w * c
        return u @ B.T + pa
    A.A.snap(sp, unhook)


# ── 泵安全停止（LMP Fig. 4-13、p.156–158；EP31 Fig. 2 編號 19–22） ──────
# 右夾口被撐緊的行往右壓 .006 → 長桿前臂 → 長桿後叉往左 → 短桿的停止塊往後移出泵桿凸耳下方；行不夠緊時停止塊留在凸耳下，泵桿降不下來
JAW_FREE = -.006
KJ = sorted(set(np.arange(40, 76, .5)) | set(K.knots("first_elevator", step=.5)) | {0.0, 360.0})
PV1, PV2 = (.85, -13.45), (1.35, -.45)              # 長桿、短桿的直立柱（世界 X, Y）
RJ, YJ = .19, -17.62 + OFF[1]                       # 右夾口滾輪
XJ = P.X_RJAW + 1.82 + JAW_FREE                     # 滾輪中心在正常位置的 X
A2, R2P, L2 = .55, .10, 5.05                        # 短桿短臂長、叉銷半徑、長臂長
ZB, LUG_GAP = 38.72, .030                           # 停止塊頂面、正常時與凸耳的間隙
YB0 = PV2[1] - .15                                  # 停止塊前緣


def jaw_right(t):
    """右夾口離固定擋塊的位置（0＝壓到底）：跟著行的右端走；行升離夾口後彈回 JAW_FREE。"""
    hold = min(1.0, max(0.0, (-3.5 - K.FE.s(t)) / .4))
    return JAW_FREE + hold * max(0.0, W._line_x(t)[-1] - P.X_RJAW - JAW_FREE)


def ps_long(q):
    """長桿轉角（弧度）：前臂的調整螺絲端面貼住夾口滾輪。"""
    u, v = XJ - PV1[0], YJ - PV1[1]
    return K.solve(lambda a: (u + q - JAW_FREE) * math.cos(a) + v * math.sin(a) - u, -.05, .05) if q != JAW_FREE else 0.0


def ps_short(a):
    """短桿轉角（弧度）：長桿後叉的右壁推叉銷。"""
    u, v = PV2[0] - PV1[0], PV2[1] - PV1[1]
    return K.solve(lambda b: (u + A2 * math.sin(b)) * math.cos(a) + (v - A2 * math.cos(b)) * math.sin(a) - u, -.3, .3) if a else 0.0


OUT = L2 * math.sin(-ps_short(ps_long(0.0)))        # 停止塊移出的距離
Y_LUG = YB0 + OUT - 1 / 32                          # 凸耳後面：移出後離停止塊 1/32 吋（LMP p.158）


def _pump_stop(A):
    col = "FR_Column"
    (px, py), (qx, qy) = PV1, PV2
    # 托架：套在右鎖柱上（肩與凸台之間），上端立著長桿的直立柱
    cx, cz = LOCK_R
    y0 = Y_BOSS - .12
    br = g.union(g.cyl((cx, y0 - .42, cz), (cx, y0 - .003, cz), .60, 40), g.box(px - .30, 1.12, y0 - .42, y0 - .003, cz, 34.52), g.box(px - .30, px + .34, y0 - .42, py + .30, 34.26, 34.52))
    br = A.add("JU_PumpStopBracket", g.cut(br, g.hole((cx, y0 - 1, cz), (cx, y0 + 1, cz), R_STUDL + .002, 40), zhole(px, py, 34, 35, .1895, 28)), (cx, y0, cz), parent=col, bevel=.015)
    lx, lz = FP_LL                                  # 環的右上緣讓開面板架鎖點的凸台：托架由鎖柱上往前退出來
    A.cut(br, g.cyl((lx, y0 - 1, lz), (lx, y0 + .1, lz), .585, 48))
    # 長桿的直立柱（BB-560）由上往下穿過長桿、鎖進托架；長桿轂的下緣直接坐在托架上
    sp = A.add("JU_PumpStopLongStud", zcyl(px, py, 34.27, 37.50, .1865, n=28, ch=.02), (px, py, 34.52), parent=br, bevel=0, kind="pin", axis=(0, 0, 1))
    # 長桿：前臂往前越過模盤，前端豎指往下頂夾口滾輪；後臂走立柱左側，末端開口叉
    xf = XJ + RJ + .0004
    z0, z1 = 34.62, 34.86
    # 前臂直直往前穿過模盤護罩右下的缺口（X .45–1.43、上緣 Z 35.38），到模盤最前面（Y −16.22）之前才往左折到滾輪；C52 p.106 的前臂沒有這道折彎（C）
    s = [zcyl(px, py, 34.523, 36.96, .28, n=36), g.ex("z", g.thick([(px, py), (.94, -15.0), (.94, -16.50), (.10, YJ + .34), (.10, YJ)], [.50, .34, .34, .28, .28]), z0, z1),
         g.box(.0, .20, YJ - .13, YJ + .13, 32.90, z1),
         g.ex("z", g.thick([(px, py), (px + .22, py + 1.6), (qx, qy - 2.2), (qx, qy - A2 - .22)], [.52, .36, .34, .40]), 36.42, 36.68), g.box(qx - .24, qx + .24, qy - A2 - .30, qy - A2 + .16, 36.42, 36.68)]
    lg = g.cut(g.union(*s), zhole(px, py, 34, 38, .1885, 28), g.box(qx - R2P - .004, qx + R2P + .0004, qy - A2 - .14, qy, 36, 37))
    lg = A.add("JU_PumpStopLong", lg, (px, py, z0), parent="JU_PumpStopBracket", bevel=0)
    A.drive(lg, "rz", "cam", lambda t: math.degrees(ps_long(jaw_right(t))), KJ)
    A.turn(lg, (0, 0, 1))
    adj = A.screw("JU_PumpStopAdjust", .19, .6875, (xf + .6875, YJ, 33.06), (-1, 0, 0), "set", into=lg, parent=lg)
    nut(A, "JU_PumpStopAdjustNut", .19, (.2005, YJ, 33.06), (1, 0, 0), .125, .3125, adj)
    A.touch("JU_PumpStopAdjust", "JU_JawRightRoll", "前臂的調整螺絲頂著右夾口滾輪", .05)
    # 長桿上面用墊圈與螺帽擋住
    washer(A, "JU_PumpStopWasher", .375, (px, py, 36.965), (0, 0, 1), .75, .125, sp)
    nut(A, "JU_PumpStopLongNut", .375, (px, py, 37.091), (0, 0, 1), .375, .625, sp)
    # 拆：柱往上旋出 → 長桿往左 → 托架往前退出鎖柱 → 鎖柱往前退 1.05，離開凸台的孔、還沒碰到面板架鎖點的凸台，再往左
    A.cut(col, g.hole((cx, Y_BOSS - .3, cz), (cx, Y_BOSS - 1.7, cz), .508, 40))             # 鎖柱的肩（半徑 .50）退出時擦過鎖點凸台的左下緣：削掉 .1
    A.route("JU_ViseLockStud_001", [(0, -1.05, 0), (-.6, 0, 0), (0, -1, 0)])               # 往左只避開面板架左緣，再往前：左邊的鍋這時還在
    # 短桿的柱座：立柱左壁伸出的凸耳；止銷（D-330）限制停止塊往前的位置
    A.fuse(col, g.box(qx - .32, P.COL["x0"] + .1, qy - .62, qy + .32, 35.56, 36.02))
    A.cut(col, g.box(qx - 1, P.COL["x0"] - .01, qy - 1.2, qy + .8, 36.02, 37.4), g.box(qx - 1, qx + .60, qy - 1.2, qy - .50, 35.3, 36.1))
    A.pin("JU_PumpStopStud", .25, (qx, qy, 35.60), (qx, qy, 38.78), through=[col], parent=col, fit=.0005)
    A.screw("JU_PumpStopStudScrew", .164, .3125, (qx, qy - .502, 35.76), (0, 1, 0), "round", into=col, parent=col)
    # 止銷 D-330：C52 p.107 文字印 1/8×5/16，p.106 圖與 p.161 表都是 1/8×15/16，取後者
    A.pin("JU_PumpStopPin", .125, (qx + .125 + .0635, qy - .36, 36.2125 - .9375),(qx + .125 + .0635, qy - .36, 36.2125), through=[col], parent=col, fit=.0005)
    s = [zcyl(qx, qy, 36.06, 38.70, .25, n=32), g.box(qx - .125, qx + .125, qy - A2 - .13, qy, 36.08, 36.32), zcyl(qx, qy - A2, 36.1, 36.74, R2P, n=24, ch=.01),
         g.ex("z", g.thick([(qx, qy), (qx - L2, qy)], [.44, .28], cap="flat"), ZB - .30, ZB - .04), g.box(qx - L2 - .22, qx - L2 + .20, YB0, YB0 + .30, ZB - .30, ZB), zcyl(qx - .62, qy + .02, ZB - .1, ZB + .30, .05, n=14)]
    sh = A.add("JU_PumpStopShort", g.cut(g.union(*s), zhole(qx, qy, 35, 40, .127, 24)), (qx, qy, 36.06), parent=col, bevel=0)
    A.drive(sh, "rz", "cam", lambda t: math.degrees(ps_short(ps_long(jaw_right(t)))), KJ)
    A.turn(sh, (0, 0, 1))
    A.touch("JU_PumpStopLong", "JU_PumpStopShort", "長桿後叉推短桿的叉銷", .05)
    # 彈簧（G-346）：把停止塊拉回凸耳下方
    xs, zs = qx - .62, ZB + .20
    ya = qy - 1.75
    A.fuse(col, g.box(xs - .07, P.COL["x0"] + .1, ya - .10, ya + .10, ZB - .32, ZB - .14), zcyl(xs, ya, ZB - .3, ZB + .30, .05, n=14))
    o = .05 + .0175 + .001
    A.spring("JU_PumpStopSpring", col, (xs, ya - o, zs), sh, (xs, qy + .02 + o, zs), .28, .035, 30, {"cam": KJ}, ends="hook")
    # 泵桿右側的凸耳（硬化塊 42 的位置）
    zl = ZB + LUG_GAP
    A.fuse("CA_PumpLever", g.box(-4.15, -3.40, Y_LUG - .42, Y_LUG + .12, zl - .12, zl + .75))        # 底面與後面各留 .12 加工量
    A.cut("CA_PumpLever", g.box(-4.4, -3.2, Y_LUG - .8, Y_LUG + .6, zl - .5, zl), g.box(-4.4, -3.2, Y_LUG, Y_LUG + .6, zl - .5, zl + .70))
    # 鍋蓋前段頂上的方桿（BB-567；EP31 裝配步驟「to front top of Pot」；C52 p.80 畫在端子蓋的前面）
    from .m06_casting import JT, tilt, tp, R0
    y, z, x = -10.40, JT + .62 + .001, P.DISK_X     # .62：m06 鍋蓋前段頂面離鍋殼頂的高度（06 沒有具名常數）
    b = g.box(x - 4.0, x + 4.0, y - .156, y + .156, z, z + .3125, ch=.02)
    b = A.add("JU_PumpStopRod", tilt(b), tp((x, y, z)), R0, "CA_PotCover", bevel=0)
    for q in (-.8, .8):                             # D-326 8-32×3/4：穿過方桿，旋進鍋蓋前段的頂板
        A.screw("JU_PumpStopRodScrew", .164, .75, tp((x + q, y, z + .3125)), tuple(R0 @ np.array((0, 0, -1.0))), "fil", through=[b], into="CA_PotCover", parent=b)


def xcyl_(x0, x1, y, z, r):
    return g.cyl((x0, y, z), (x1, y, z), r, 20)


LIFT = .06                                      # 情境測試：行沒有對準鑄模，滑座卡在離最低點 .06 的地方


def trip(t):
    """滑座沒坐到底時，cam＝t 的 dog 把停機桿推前：回傳 (桿轉角, 搖桿轉角, 連接桿後移量, 端柱後移量)，角度為弧度，各接觸面依序精確解出。"""
    zp = ZD - .15 - CLR + PRESS                     # pawl 上緣（桿在最高位置）
    front = Y_DOG + dog_y(t)
    if front >= Y_PAWL:
        return 0.0, 0.0, 0.0, 0.0

    def rod(a, y, z):                               # 桿繞蓋孔往前擺 a 後，桿上一點的 Y
        return YS + (y - YS) * math.cos(a) + (z - Z_HANG) * math.sin(a)
    a = K.solve(lambda a: rod(a, Y_PAWL, zp) - front, 0.0, .1)
    yr = YS + (ZV0 - Z_HANG) * math.tan(a)          # 搖桿下緣高度處的桿心；桿傾斜，水平截面在前後方向長 1/cos
    h = VW / 2
    b = K.solve(lambda b: math.cos(b) * (yr - PVY) - math.sin(b) * (XS - PVX) - h - RS / math.cos(a), -.05, .4)
    if b <= 0:
        return a, 0.0, 0.0, 0.0
    cy = PVY + (h + R_HEAD + math.sin(b) * (XF - PVX)) / math.cos(b)
    dy = max(0.0, cy - Y_HEAD)
    return a, b, dy, max(0.0, dy - FORK_GAP)


def safety(name):
    """情境測試（docs/second_delivery.md 0.6）。

    vise_open：滑座沒有坐到底，停機桿沒被壓低；模盤第一次前進時 dog 推 pawl → 桿下端往前 → 搖桿 → 連接桿往後 → 端柱 45 → 離合器脫開。
    狀態取端柱剛好推到離合器完全脫開的凸輪角；多回傳 stud（端柱由接合位置後移的吋數）供核對。
    """
    if name == "vise_open":
        need = K.ST.stud(1)[1] - K.ST.stud(0)[1]
        t = K.solve(lambda t: trip(t)[3] - need, 35.0, 46.0)
        a, b, dy, stud = trip(t)
        s, F = K.FE.s(t) + LIFT, K.FE
        zo = 34.72 + .45 - PRESS                        # 停機桿的原點高度
        la = F.angle_of(s)
        q = (F.SLIDE_PIN0[0], F.SLIDE_PIN0[1] + s)
        zr = BC[1] + .05 - .09375 + PRESS               # 壓桿銷的高度；桿往前擺後銷離鐘形臂支點較近，臂要多抬一點
        py_, pz_ = YS + (zr - Z_HANG) * math.sin(a) - BC[0], Z_HANG + (zr - Z_HANG) * math.cos(a) - BC[1]
        cr = K.solve(lambda q: pz_ * math.cos(q) - py_ * math.sin(q) + .09375 - .05, 0.0, .3)
        tilt = K.wrap(K.ang(K.rot(F.PIN0, la, F.PIVOT), q) + 90)
        over = {"DL_FESlide": {"z": s - F.s(0)}, "DL_FELeverShaft": {"rx": la}, "DL_FEEyeboltLower": {"rx": tilt - F.link(0) - la},
                "JU_VAStopRod": {"y": (zo + PRESS - Z_HANG) * math.sin(a), "z": PRESS + (zo + PRESS - Z_HANG) * (math.cos(a) - 1), "rx": -math.degrees(a)},
                "JU_VARodLever": {"rx": math.degrees(cr)}, "JU_VALever": {"rz": math.degrees(b)}, "JU_VABar": {"y": dy},
                "AS_SBWedge_001": {"z": max(0.0, W.rise(t) - LIFT), "x": -P.BAND_TAPER * max(0.0, W.rise(t) - LIFT)}}
        for i, c in enumerate(P.DEMO_TEXT):             # 行內的字模、間隔楔跟著滑座留在高處
            tag = "SB" if P.DEMO_CHANNELS[i] is None else c
            over[f"TRK_{tag}_cam"] = {"z": W.cam_pose(i, t)[2] - W.cam_pose(i, 0.0)[2] + LIFT}
        pairs = [("JU_VADog", "JU_VAPawl"), ("JU_VAStopRod", "JU_VALever"), ("JU_VALever", "JU_VABar")]
        out = {"state": {"cam": t}, "over": over, "contacts": list(pairs), "clear": [("JU_VAScrew", "JU_VAGuideStud")], "normal": pairs[:1],
               "skip": ["JU_VASpring", "JU_VADogSpring", "DR_ClutchSpring"], "stud": stud}
        rel = _m10("release")
        if rel:
            over.update(rel(stud))
            out["contacts"].append(("JU_VABar", "DR_ForkedStud"))
        return out
    if name == "pump_stop":
        t, M = 147.0, K.PUMP
        d = -JAW_FREE / P.BAND_TAPER + .003             # 行少撐開 .006 吋時，長楔比平時低的量
        sb = P.DEMO_CHANNELS.index(None)
        over = {"JU_JawRight": {"x": 0.0}, "JU_PumpStopLong": {"rz": 0.0}, "JU_PumpStopShort": {"rz": 0.0},
                "AS_SBWedge_001": {"z": W.rise(t) - d, "x": -P.BAND_TAPER * (W.rise(t) - d)}}
        for i, c in enumerate(P.DEMO_TEXT):             # 間隔楔套片與它右邊的字模往左靠攏
            if i >= sb:
                tag = "SB" if P.DEMO_CHANNELS[i] is None else c
                over[f"TRK_{tag}_cam"] = {"x": W.cam_pose(i, t)[0] - W.cam_pose(i, 0.0)[0] - P.BAND_TAPER * d}
        for w, r, lv, sr in (("vc", "JU_RodFirst", "JU_ViseClosingLever", "JU_SpringRod_001"), ("ju", "JU_RodSecond", "JU_JustificationLever", "JU_SpringRod_002")):
            over[r] = {"z": rod(w)(t) - d}
            u = JU.angle_of(1 + (JU.rod(w, t) - d) / JU.STROKE) - JU.lever(w, 0)
            over[lv] = {"rx": u}
            over[sr] = {"rx": rod_lean(w, turn=u) - u - rod_lean(w, 0)}          # 彈簧桿仍然對準下墊圈中心，不跟著長桿歪
        # 泵桿下降 .03 就被停止塊擋住
        py, pz = M.PIVOT

        def z_at(a):                                    # 凸耳底面在停止塊前緣上方的高度
            c, s = math.cos(math.radians(a)), math.sin(math.radians(a))
            y = (YB0 - py + (ZB + LUG_GAP - pz) * s) / c
            return pz + y * s + (ZB + LUG_GAP - pz) * c
        a = K.solve(lambda a: z_at(a) - ZB, 0.0, 3.0)
        q = K.rot(K.rot(M.PIN, a, M.PIVOT), -K.POT.angle(t), K.POT.PIVOT)
        dy = q[0] - M.WELL_Y
        zp = q[1] - math.sqrt(M.ROD ** 2 - dy ** 2)     # 柱塞在鍋身座標中的高度

        def lean(pin, z, t):                            # 柱塞桿在世界中的方向
            return K.ang(K.rot((M.WELL_Y, z), K.POT.angle(t), K.POT.PIVOT), pin)
        over.update({"CA_PumpLever": {"rx": a}, "CA_Plunger": {"z": zp - M.JOINT_Z - M.plunger(0)[0]},
                     "CA_PlungerRod": {"rx": lean(K.rot(M.PIN, a, M.PIVOT), zp, t) - lean(M.pin(0), M.JOINT_Z + M.plunger(0)[0], 0.0) - a}})
        from . import m06_casting as CA                 # 熔鉛液面、泵桿的扣桿跟著被擋住的柱塞與泵桿
        d0, dr = CA._plunge()
        T, sw, _ = CA.retain_swing()
        k = (d0 - (zp - M.JOINT_Z)) / dr
        over.update({"CA_MetalBath": {"key:plunge": k}, "CA_MetalFlow": {"key:plunge": k, "key:cast": 0.0},
                     "CA_PumpRetainRod": {"rx": float(np.interp(t, T, sw, 0, 0)) - a}})
        return {"state": {"cam": t}, "over": over,
                "contacts": [("JU_JawRightRoll", "JU_PumpStopAdjust"), ("JU_PumpStopLong", "JU_PumpStopShort"), ("JU_PumpStopShort", "CA_PumpLever")],
                "clear": [("CA_PumpCamRoll", "DR_Cam07Pump")], "normal": [("JU_PumpStopShort", "CA_PumpLever")],
                # 這些彈簧的方向與長度是依 cam 事先解好的曲線，不會跟著覆寫後的桿走，在情境裡的形狀不算數（正常循環由 V02、V03 檢查）
                "skip": ["JU_PumpStopSpring", "JU_ViseClosingSpring", "JU_JustificationSpring", "CA_PumpSpring", "CA_PlungerRodSpring"]}
    raise KeyError(name)


def _aux_rod(A, cap):
    """輔助行安全桿 D-2914（30 em）：躺在夾口蓋頂面右後方的溝裡，右端往上彎；彈簧 H-544 把它往右拉（EP31 Fig. 5 的 35、Fig. 13 的 12；C52 p.6–7）。
    長 5 吋、彎腳 1/2 吋由 p.6 圖對 E-1649 的 A 尺寸量得；X、Y、Z 由 h5 量得（右端 X 4.2、貼著夾口蓋頂）。"""
    r, y, z = .0625, -18.25, 34.72 - .030
    rod = A.add("JU_AuxRod", g.rod([(-.80, y, z), (4.20, y, z), (4.20, y, z + .52)], r, .15, 16), (0, y, z), parent=cap, bevel=0)
    A.cut(cap, g.hole((-1.05, y, z), (2, y, z), r + .002, 20), g.box(-1.05, 2, y - r - .002, y + r + .002, z, 36))
    st = g.union(g.cyl((-.10, y, z + .02), (-.10, y, z + .19), .031, 14), g.cyl((-.10, y - .03, z + .215), (-.10, y + .03, z + .215), .065, 20))
    st = A.add("JU_AuxRodStud", g.cut(st, g.hole((-.10, y - 1, z + .215), (-.10, y + 1, z + .215), .030, 14), g.box(-.100 - .014, -.100 + .014, y - 1, y + 1, z + .215, z + 1)), (-.10, y, z), parent=rod, bevel=0, kind="screw", axis=(0, 0, 1))
    A.cut(rod, g.hole((-.10, y, z + .018), (-.10, y, z + .3), .0320, 14))
    ys = -18.37
    sc = g.cut(g.turned((.83, ys, 34.72 - .25), (0, 0, 1), [(0, .04), (.02, .056), (.40, .056), (.40, .10), (.44, .10), (.47, .06)], 20), g.box(.6, 1.0, ys - .012, ys + .012, 34.72 + .19, 35))
    A.add("JU_AuxRodSpringScrew", sc, (.83, ys, 34.72), parent=cap, bevel=0, kind="screw", axis=(0, 0, 1))
    A.cut(cap, g.hole((.83, ys, 34.4), (.83, ys, 35), .057, 16))
    A.spring("JU_AuxRodSpring", rod, (-.10, y, z + .215), cap, (.83 - .056 - .010, ys, 34.72 + .105), .203 - .020, .020, 24, {}, ends="hook")
    A.after("JU_AuxRodStud", "JU_AuxRodSpring")     # 彈簧鉤由柱頂的開槽往上提出來，柱才旋得下來
    A.route("JU_AuxRodSpringScrew", [(0, 0, 1.6), (0, -1, 0)])
    A.unit("行安全桿", [rod, "JU_AuxRodSpring"], [(0, 0, 1.6), (0, -1, 0)])      # 鬆開彈簧螺絲後連彈簧往上提，越過夾口蓋的螺絲頭再往前拿（WT 原廠拆機表 20 步）


def build(A):
    F = Front(A)
    f, cap = _frame(F)
    _rods(F, f)
    A.touch("JU_Bar", "AS_SBWedge", "齊行橫桿頂起長楔（LMP p.125）", .10) if "AS_SBWedge" in A.bom else None
    _levers(A)
    _jaws(F, f, cap)
    _safety(F, f, cap)
    _locks(F, f, cap)
    _balance(F, f)
    _aux_rod(F, cap)
    _pump_stop(A)
