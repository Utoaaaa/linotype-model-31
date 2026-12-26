"""06 鑄造：模盤與四個鑄模、模滑座、模盤間歇轉動齒輪、熔鉛鍋、泵與鎖緊桿。

外形依 LMP Figs. 1-12、4-12…9-12、1-13、2-13、7-10，C52 印刷 p.24–47、80–105、142；尺寸與取捨見 docs/modules/06.md。
幾何先在最容易看懂的位置畫（鑄模＝鑄造位、鍋＝鎖緊位），再換到正常位置（cam＝0：模滑座在後、鑄模在推出位、鍋在後方）。
位置一律由 params、kin 的軸心推算：前側群＝鑄模正面 YF、模盤中心 (DX, DZ)、kin.POT／PUMP；後側群＝凸輪軸 (AY, AZ)。
"""
import math

import numpy as np

from . import geom as g
from . import kin as K
from . import m10_drive as DV
from . import m11_base as BASE
from . import m11_frame as FR
from . import params as P
from .asm import nut_mesh

DX, DZ, YF = P.DISK_X, P.DISK_Z, P.Y_FACE
REST = P.MOLD_STROKE                # 模滑座在後方時，模盤各件比鑄造位靠後的距離
AY, AZ = P.CAM_AXIS
SX, SZ = P.MT_SHORT                 # 方塊短軸
LX, LZ = P.PINION_X, P.PINION_Z     # 模盤傳動長軸
XC, CY0, CY1 = P.COL["x0"], P.COL["y0"], P.COL["y1"]
KN = K.knots("mold_disk", step=1.0)
KS = K.knots("mold_slide", step=1.0)
KP = np.unique(np.concatenate([K.knots(n, step=1.0) for n in ("pot", "pump", "mold_slide")]))
SPIN = np.arange(0, 361, 1.0)
XAX, YAX = (1, 0, 0), (0, 1, 0)
ARMB = LZ + 1.3775                  # 模盤齒輪臂下緣（煞車凸耳頂在這裡）
SEAT = BASE.GEAR_ARM                # 左支架前腿頂的水平座面：臂由上往下坐在這裡
ARM_TOP = SEAT["z"] + 2.85          # 臂頂 32.20：實機左側照讀 32.2–32.5 B
# 移位桿軸的立耳（EP31 Fig. 1 #53 的軸承；給 09 的 DI_ShifterShaft 用，請 import，不要抄數字）
# 軸心跟著 K.SH.HUB；前面 Y 由左側照讀 3.2–3.9 B；後面讓前螺絲的六角頭與套筒進得去
SHIFT_EAR = dict(x=K.SH.HUB[0], z=K.SH.HUB[1], y=(3.20, 4.40), bore=.754, r=.80)
SUP_Z = 17.5                        # 左梁前段加工座的高度（m11_base._left）：齒輪臂支座的腳


def yd(d):
    """正常位置：鑄模正面往後 d 的 Y。"""
    return YF + REST + d


def onx(m, p=(AY, AZ)):
    """局部（繞 Z 的旋轉體，z＝世界 X）→ 世界：方位角為 (y, z) 平面角。"""
    return m.xf(g._AX["x"], (0, *p))


def part_rev(prof, a, b, step=3):
    """部分迴轉體。g.revolve 的兩個端蓋法向相反（中央檔待修），不封閉時在這裡翻正。"""
    m = g.revolve(prof, max(4, int((b - a) / step)), a, b)
    return g.Mesh(m.v, m.f[:-2] + [f[::-1] for f in m.f[-2:]]) if g.edge_defects(m) else m


def ycyl(x, z, y0, y1, r, **kw):
    return g.cyl((x, y0, z), (x, y1, z), r, **kw)


def yhole(x, z, y0, y1, r, n=None):
    return g.hole((x, y0, z), (x, y1, z), r, n)


def xcyl(p, x0, x1, r, **kw):
    """p＝(Y, Z)。"""
    return g.cyl((x0, *p), (x1, *p), r, **kw)


def xhole(p, x0, x1, r, n=None):
    return g.hole((x0, *p), (x1, *p), r, n)


# ── 傘齒：直齒、Tredgold 近似，節錐頂在原點、軸沿 +Z ─────────────────
def bevel_tooth(T, delta, add, ded, shift, face, ang, backlash=.012, k=5, under=.05):
    """單一齒（封閉實體）。add、ded、shift 以 1/DP 為單位；shift 為齒厚變位（大小齒輪正負相反）。"""
    dp, pa = P.MT_BEVEL_DP, math.radians(20)
    d = math.radians(delta)
    rp = T / dp / 2
    A0_, Tv = rp / math.sin(d), T / math.cos(d)
    rv = Tv / dp / 2
    rb, ra, rr = rv * math.cos(pa), rv + add / dp, rv - ded / dp
    half = (math.pi / 2 + 2 * shift * math.tan(pa)) / Tv - backlash / 2 / rv
    r0 = min(max(rb, rr + .01 / dp), ra - .02 / dp)

    def th(r):
        return half + g.inv(pa) - g.inv(math.acos(min(1.0, rb / r)))
    rs = [r0 + (ra - r0) * i / k for i in range(k + 1)]
    side = [(rr - under, th(r0)), (rr, th(r0))] + [(r, th(r)) for r in rs]
    prof = [(r, -t) for r, t in side] + [(r, t) for r, t in side[::-1]]
    ring = []
    for r, t in prof:
        a = math.radians(ang) + t / math.cos(d)
        R, z = rp + (r - rv) * math.cos(d), A0_ * math.cos(d) - (r - rv) * math.sin(d)
        ring.append((R * math.cos(a), R * math.sin(a), z))
    ring = np.array(ring)
    return g.loft([ring * s for s in (1.0, 1 - face / 2 / A0_, 1 - face / A0_)])


CONE_P = math.degrees(math.atan2(P.MT_BEVEL[1], P.MT_BEVEL[0]))     # 傘齒輪節錐角 7.6°
FACE = 1.0                          # 傘齒面寬
SHIFT = .25                         # 小齒輪齒厚變位：14 齒不根切
BLK = 1.53 / 2                      # 方塊半邊長 A
R_SHOE = (6.38, 7.32)               # shoe 的半徑範圍


def _root_x(r):
    """齒段根錐面在半徑 r 處的 X。"""
    return SX - (P.MT_BEVEL[1] + 2 * 1.2) / P.MT_BEVEL_DP / 2 * r / P.MT_RING_R


# ── 模盤轉動：齒段、shoe、方塊、正齒輪、長軸 ──────────────────────
def _turning(A):
    cam = "DR_Cam03MoldTurning"

    def sector(prof, t0, t1, pad=0.0):
        """凸輪角 t0…t1 通過正前方的那一段。"""
        return onx(part_rev(prof, 180 - t1 - pad, 180 - t0 + pad))

    Tr, Tp = P.MT_BEVEL
    pitch = 360 / Tr
    at = (SX - 1.4, AY, AZ)
    x0, x1 = P.CAM_X[3][0], P.CAM_X[3][0] + .40
    xw = x1 + .43                               # 環板右面
    moves = [(a, b) for a, b, *_ in K.moves("mold_disk")]
    for part, n, (t0, t1) in zip(("DR_SegmentShort", "DR_SegmentLong"), (7, 21), moves):
        body = sector([(6.75, x0), (8.42, x0), (8.42, _root_x(8.42)), (7.385, _root_x(7.385)), (7.385, x1), (6.75, x1)], t0, t1)
        teeth = []
        for i in range(n):
            # 頭尾兩齒削低，才能通過靜止的傘齒輪（LMP p.137）
            beta = 180 - (t0 + (i + .5) * pitch)
            tooth = bevel_tooth(Tr, 90 - CONE_P, -.36 if i in (0, n - 1) else 1 - SHIFT, 1.2, -SHIFT, FACE, beta)
            # 節錐頂在短軸與凸輪軸交點；局部 +Z 朝 −X
            teeth.append(onx(g.Mesh(tooth.v * (1, 1, -1), [f[::-1] for f in tooth.f]).move(0, 0, SX)))
        seg = A.add(part, g.union(body, *teeth), at, parent=cam, bevel=0)
        A.cut(cam, sector([(7.35, x1 - .15), (9.35, x1 - .15), (9.35, xw + .22), (7.35, xw + .22)], t0, t1, .4))
        A.gear(seg, "CA_BevelPinion", Tr, Tp, P.MT_RING_R - FACE / 2, Tp / P.MT_BEVEL_DP / 2 * (1 - FACE / 2 / 8.474), XAX, YAX,
               -1, "cam", when=[(t0, t1)], na=n)
    # shoe：停轉時貼住方塊。前後緣正好在齒段嚙合的起訖時刻通過方塊中心，方塊才轉得開
    gap, trim = .002, .12
    for a, b in ((moves[0][1], moves[1][0]), (moves[1][1], 360 + moves[0][0])):
        A.add("DR_SquareShoe", sector([(R_SHOE[0], xw), (R_SHOE[1], xw), (R_SHOE[1], SX - BLK - gap), (R_SHOE[0], SX - BLK - gap)], a, b, -trim),
              at, parent=cam, bevel=0)
    # 環板：內側加寬承接 shoe；車出傘齒輪齒頂與方塊要通過的空間
    ann = lambda r0, r1, a, b: onx(g.revolve([(r0, a), (r1, a), (r1, b), (r0, b)], 120))
    A.fuse(cam, ann(6.25, 7.6, x1, xw))
    A.cut(cam, ann(7.37, 9.3, xw - .24, P.CAM_X[4][0] - .05), ann(6.20, 7.40, xw + .001, P.CAM_X[4][0] - .06))

    # 方塊與傘齒輪（一件）：齒在前、方塊在後
    apex = lambda m: m.xf(np.array([[1, 0, 0], [0, 0, -1], [0, 1, 0]], float), (SX, AY, SZ))   # 局部 +Z 朝 −Y
    rr = lambda y: (Tp / 2 - 1.0) / P.MT_BEVEL_DP * (AY - y) / P.MT_RING_R      # 根錐半徑（隨 Y 變）
    y0 = AY - P.MT_RING_R
    y1, yh = y0 + FACE, y0 - .54
    b0, b1 = AY - R_SHOE[1] - .05, AY - 6.30                                    # 方塊前後端
    hub = g.turned((SX, yh, SZ), YAX, [(0, .95), (y0 - yh, .95), (y0 - yh, rr(y0)), (y1 - yh, rr(y1)), (b0 + .02 - yh, rr(y1))], 56)
    pin = g.union(hub, g.box(SX - BLK, SX + BLK, b0, b1, SZ - BLK, SZ + BLK),
                  *[apex(bevel_tooth(Tp, CONE_P, 1.0, 1.0, SHIFT, FACE, 180 + 360 / Tp * i)) for i in range(Tp)])
    pin = g.cut(pin, yhole(SX, SZ, yh - 1, b1 + 1, .477))
    ye = AY - 9.98                              # 齒輪臂後軸承的後端面
    sh = A.add("CA_BlockShaft", g.turned((SX, ye - 1.84, SZ), YAX, [(0, .62), (.18, .62), (.18, .475), (b1 + .02 - ye + 1.84, .475)], 40),
               (SX, ye, SZ), parent="CA_MoldGearArm")
    A.drive(sh, "ry", "cam", lambda t: -2 * K.mold_angle(t), KN)
    A.turn(sh, YAX)
    bp = A.add("CA_BevelPinion", pin, (SX, y0, SZ), parent=sh, bevel=0)
    for s in (-1, 1):
        w = lambda e: g.box(SX + s * (BLK - .125), SX + s * (BLK + e), b0 + .15, b1 - .08, SZ - .60, SZ + .60)
        A.cut(bp, w(.035))
        A.add("CA_BevelFacing", w(0), (SX + s * BLK, (b0 + b1) / 2, SZ), parent=bp, bevel=0)

    # 44／22 正齒輪
    dp = P.MT_SPUR_DP
    phi = math.degrees(math.atan2(LZ - SZ, LX - SX))
    s0, s1 = ye + .20, ye + 1.00                # 齒面前後

    def spur(T, d, c, rot, a, b, bl=.008):
        return g.ex("y", [(x + c[0], z + c[1]) for x, z in g.gear_profile(T, d, backlash=bl, rot=math.radians(rot))], a, b)
    T1, T2 = P.MT_SPUR
    big = g.union(spur(T1, dp, (SX, SZ), phi, s0, s1), ycyl(SX, SZ, s0 - .10, s1 + .03, .9))
    big = g.cut(big, yhole(SX, SZ, s0 - 1, s1 + 1, .477),
                *[g.ring([(0, 1.05), (.2, 1.05), (.2, 1.85), (0, 1.85)], (SX, y, SZ), YAX, 72) for y in (s0 - .10, s1 - .10)])
    dg = A.add("CA_DrivingGear", big, (SX, (s0 + s1) / 2, SZ), parent=sh, bevel=0)
    ls = A.add("CA_PinionShaft", ycyl(LX, LZ, yd(-3.506), s1 + .33, .5, ch=.03), (LX, ye, LZ), parent="CA_MoldGearArm")
    A.drive(ls, "ry", "cam", lambda t: 4 * K.mold_angle(t), KN)
    A.turn(ls, YAX)
    sm = g.cut(g.union(spur(T2, dp, (LX, LZ), phi + 180 + 180 / T2, s0, s1), ycyl(LX, LZ, s0 - .10, s1 + .28, .82)), yhole(LX, LZ, s0 - 1, s1 + 1, .502))
    dq = A.add("CA_DrivingPinion", sm, (LX, (s0 + s1) / 2, LZ), parent=ls, bevel=0)
    whn = [tuple(m) for m in moves]
    A.gear(dg, dq, T1, T2, T1 / dp / 2, T2 / dp / 2, YAX, YAX, -1, "cam", when=whn)

    # 模盤小齒輪：齒寬蓋住模盤的前後行程
    psi = math.degrees(math.atan2(LZ - DZ, LX - DX))
    pn = g.cut(g.union(spur(P.PINION_T, P.DISK_DP, (LX, LZ), psi + 180 + 180 / P.PINION_T, yd(.254), yd(1.794), .012),
                       ycyl(LX, LZ, yd(.044), yd(1.814), 1.0)), yhole(LX, LZ, yd(-1), yd(3), .502),
               g.ring([(0, (P.PINION_T - 1.4) / P.DISK_DP / 2), (.06, (P.PINION_T - 1.4) / P.DISK_DP / 2), (.06, 2.5), (0, 2.5)], (LX, yd(.994), LZ), YAX, 96),    # 齒面中間的環溝
               g.ring([(-.02, 1.72), (.12, 1.86), (.12, 2.5), (-.02, 2.5)], (LX, yd(.254), LZ), YAX, 96))      # 齒前端倒斜角，模盤前移時好進齒（C52 p.34）
    dp_ = A.add("CA_DiskPinion", pn, (LX, yd(1.024), LZ), parent=ls, bevel=0)
    # 手把：頸管套在長軸前端，凸緣貼小齒輪前面，圓盤手把在最前方（C52 p.24；L49 外徑約 2.8）
    h = g.turned((LX, yd(-4.306), LZ), YAX, [(0, 1.26), (.06, 1.36), (.14, 1.40), (.26, 1.34), (.44, 1.05), (.62, .72), (.80, .60), (3.05, .60), (3.25, .68), (3.5, .92), (3.78, 1.14), (4.05, 1.25), (4.34, 1.27)], 64)
    dish = g.turned((LX, yd(-4.307), LZ), YAX, [(0, 1.18), (.10, .80), (.20, .42), (.55, .38)], 48)          # 圓盤前面往內凹，中央有孔（C52 p.34）
    A.add("CA_DiskPinionHandle", g.cut(h, dish, yhole(LX, LZ, yd(-3.526), yd(1), .502)), (LX, yd(-4.306), LZ), parent=ls, bevel=0, handle=1)
    A.gear(dp_, "CA_MoldDisk", P.PINION_T, P.DISK_T, P.PINION_T / P.DISK_DP / 2, P.DISK_PR, YAX, YAX, -1, "cam", when=whn)
    return psi


FOOT_XY = (-11.75, yd(.894))        # 模滑座支撐螺絲的中心 X, Y


def _gear_arm(A):
    """模盤齒輪臂（EP31 #31，由上往下坐在左支架前腿頂）與支座（#32，腳在左梁前段的加工座）。"""
    ye = AY - 9.98                          # 後軸承後端面
    top, zs = ARM_TOP, SEAT["z"]
    f0, f1 = yd(1.974), yd(3.394)           # 前軸承前後端面
    fx, fy = FOOT_XY
    xl = SEAT["x"][0]                       # 左面與支架齊平
    ex, ez, er, (e0, e1) = SHIFT_EAR["x"], SHIFT_EAR["z"], SHIFT_EAR["r"], SHIFT_EAR["y"]
    # 右緣：大齒輪（Y 1.1–2.1）前 −13.20、凸輪 3 的環（X −12.65 起）前 −12.82、凸輪 2（X −13.65、Y 4.4 起）前 −13.80
    a = A.add("CA_MoldGearArm", [
        g.box(xl - .05, -12.30, f0 - .03, ye - .07, ARMB, top - .01),
        ycyl(LX, LZ, f0, f1, .92), g.box(-14.05, -12.52, f0 + .07, f1 - .10, LZ, ARMB + .2),
        ycyl(LX, LZ, ye - 1.62, ye, .92), g.box(-14.05, -12.52, ye - 1.52, ye - .10, LZ, ARMB + .2),
        ycyl(SX, SZ, ye - 1.62, ye, .85), g.box(-12.6, -10.7, ye - 1.52, ye - .10, ARMB, SZ + .75),
        g.box(xl - .045, -13.20, .70,2.60, zs - .05, top - .02), g.box(xl - .04, SEAT["x"][1], 2.30, 5.94, zs - .06, top),
        g.box(-14.30, -12.82, 2.32, 4.26, zs - .055, top - .03),
        g.box(xl - .035, SEAT["x"][1] + .004, 5.40, 8.30, zs - .065, 30.16),              # 後段矮一階：後螺絲只有 2 吋長
        g.ex("y", g.hull_circles([(ex, ez, er), (xl + .30, top - .4, .30), (-14.50, top - .4, .30)]), e0 - .03, e1 + .03),
        g.box(-13.20, -11.62, f0 + .06, f1 + .05, 24.72, LZ - .30),                          # 前軸承下方的凸耳：支座上端由後面貼上來
        g.box(-14.05, -12.95, .35, 1.75, top - .3, top + .15), g.box(-14.04, -12.90, 2.45, 3.95, top - .3, top + .15)],     # 頂面兩塊加工座（實機左側照）
        at=(-14.6, 6.38, zs), minus=[g.box(-14.9, -12.74, f0 + 1.92, ye - 3.42, ARMB + .45, top - .55)],
        cast=dict(fillet=.22, round_=.08, voxel=.08))
    for x, z, r in ((LX, LZ, .5), (SX, SZ, .475)):
        A.cut(a, yhole(x, z, f0 - 2, ye + 2, r + .125, 40), ycyl(x, z, ye, ye + .5, 1.6), ycyl(x, z, ye - 2.42, ye - 1.62, 1.05))
        for p, q in (((f0, f1), (ye - 1.60, ye - .02)) if x == LX else ((ye - 1.62, ye - .86), (ye - .74, ye))):
            A.add("CA_PinionBearing", ycyl(x, z, p, q, r + .124, n=40, ch=.02, bore=r + .002), (x, (p + q) / 2, z), parent=a, bearing=1)
    A.cut(a, g.box(-17, -10, f0 - .5, f0, LZ - 2, top + 1), g.box(-17, -12.5, 2.64, 9, zs - 1, zs), g.box(-17, xl, f0 - 1, 9, zs - 1, top + .1),
          g.box(-17, -13.5, 5.96, 9, 30.10, top + 1), g.box(-13.9, -11.0, f1, f1 + .5, 24, LZ - 1.0), g.box(-14.15, -12.5, .1, 4.2, top + .10, top + .5),
          g.box(ex - 1.2, ex + 1.2, e0 - .4, e0, top + .15, ez + 1.2), g.box(ex - 1.2, ex + 1.2, e1, e1 + .4, top + .15, ez + 1.2), yhole(ex, ez, e0 - 1, e1 + 1, SHIFT_EAR["bore"] / 2, 40))
    sx, sy, sz = SEAT["pin"]                # 錐形定位銷 1 1/4：打到與臂後段的頂面齊平（EP5 步驟 13）；直徑推定
    A.pin("CA_MoldGearArmPin", .375, (sx, sy, 30.10), (sx, sy, 30.10 - sz), through=[a, "FR_CamBracketL"], parent=a)
    # 支座（EP31 Fig. 2 #3）：腳兩支螺絲鎖在左梁前段的座，直立往上再往前彎，上端的直立面往前貼住臂的凸耳（EP31：往前滑到上承面貼住）
    B = SUP_Z
    zf = DZ - 6.64                          # 支撐螺絲螺帽座面
    s = A.add("CA_MoldGearArmSupport", [
        g.box(-14.75, -12.20, -11.10, -9.20, B - .06, B + .74),
        g.ex("x", g.thick([(-10.15, B + .2), (-10.15, 22.6), (-10.85, 24.2), (-12.05, 25.38)], [1.55, 1.45, 1.35, 1.24], 5), -13.20, -12.36),
        g.box(-13.19, -11.64, f1 - .05, -11.95, 24.76, 26.06),
        g.ex("x", g.thick([(-10.2, zf - 1.0), (fy + 3.2, zf - .6), (fy, zf - .6)], [1.5, 1.1, 1.0]), -12.76, -11.65),
        g.cyl((fx, fy, zf - 1.25), (fx, fy, zf + .05), .55)],
        at=(-13.4, -10.15, B), cast=dict(fillet=.25, round_=.08, voxel=.08))
    A.cut(s, g.box(-16, -11, -12, -8, B - .8, B), g.box(-14, -11, f1 - .6, f1, 24, 27), g.box(-12.6, -10.8, fy - .8, fy + .8, zf, zf + .7),
          g.box(-12.6, -10.8, fy - .8, fy + .8, zf - 1.8, zf - 1.2), g.hole((fx, fy, zf - 2), (fx, fy, zf + 1), .252, 28))
    # 皮革襯夾式煞車：兩片夾住長軸，上方凸耳頂住臂的下緣而不隨軸轉（LMP Fig. 6-12）
    k0 = f0 + 2.52
    br = g.union(ycyl(LX, LZ, k0, k0 + 2, .86), g.box(LX - .32, LX + .32, k0, k0 + .6, LZ + .5, ARMB - .005),
                 g.box(LX - .32, LX + .32, k0 + 1.4, k0 + 2, LZ + .5, ARMB - .005), g.box(LX - .5, LX + .5, k0, k0 + 2, LZ - 1.35, LZ - .6))
    A.add("CA_PinionBrake", g.cut(br, yhole(LX, LZ, k0 - 1, k0 + 3, .502), g.box(LX - .03, LX + .03, k0 - 1, k0 + 3, LZ - 2, LZ)),
          (LX, k0 + 1, LZ), parent=a, bevel=.05)
    for y in (k0 + .42, k0 + 1.58):         # 兩半由兩支螺絲夾緊
        A.screw("CA_Screw", .25, .90, (LX - .5, y, LZ - 1.02), (1, 0, 0), "fil", through=[], into="CA_PinionBrake", parent="CA_PinionBrake")


# ── 模盤與鑄模 ───────────────────────────────────────────────
def disk_xf(m, k=0):
    """鑄造位畫好的件 → 正常位置：退後 REST，並轉到第 k 個鑄模座（k＝0 為使用中，在推出位）。"""
    return m.move(0, REST, 0).rot("y", 90 + 90 * k, (DX, 0, DZ))


MOLD_U, R_IN, R_LOCK = 2.85, 4.35, 4.72     # 鑄模半長、鑄模體內緣半徑、定位銷半徑
RIM_IN, CAP_R = 6.45, 6.35


def _sec(pts, u0, u1):
    """(離鑄模正面深度 d, 字模底起算高 z) 截面沿 X 擠出。"""
    return g.ex("x", [(YF + d, P.Z_CAST + z) for d, z in pts], DX + u0, DX + u1)


def _disk(A, psi):
    b = P.Z_CONST - P.Z_CAST            # .5625
    disk = [g.ex("y", [(x + DX, z + DZ) for x, z in g.gear_profile(P.DISK_T, P.DISK_DP, backlash=.012, rot=math.radians(psi))],
                 yd(.93), yd(1.76), [g.hcircle(DX, DZ, RIM_IN, 144)]),
            ycyl(DX, DZ, yd(.50), yd(.868), 6.48, n=144), ycyl(DX, DZ, yd(.50), yd(.93), 2.95, n=96),
            g.ring([(0, RIM_IN + .002), (.40, RIM_IN + .002), (.40, 6.72), (0, 6.72)], (DX, yd(.58), DZ), YAX, 144)]
    m = g.union(*disk)
    pocket = g.common(g.box(DX - MOLD_U - .02, DX + MOLD_U + .02, YF, YF + 1.5, DZ + 5.262, DZ + 7), ycyl(DX, DZ, YF, YF + 1.4, RIM_IN, n=144))
    m = g.cut(m, yhole(DX, DZ, yd(-1), yd(3), 2.002, 72), *[disk_xf(pocket, k) for k in range(4)])
    d = A.add("CA_MoldDisk", m, (DX, yd(.70), DZ), parent="CA_DiskStud", bevel=0, mat="CastIronBare")
    A.drive(d, "ry", "cam", lambda t: -K.mold_angle(t), KN)
    A.turn(d, YAX)

    r0 = R_IN - P.SLOT_R + b
    body = _sec([(0, b), (0, .353), (.176, .353), (.100, .204), (0, .157), (0, .129), (.127, .129), (.127, -.061), (0, -.061),
                 (0, r0), (.496, r0), (.496, .137), (P.MOLD_T, .137), (P.MOLD_T, b)], -MOLD_U, MOLD_U)
    c = b + P.SLUG_T
    clip = ycyl(DX, DZ, YF - 1, YF + 2, CAP_R, n=144)
    cap = g.common(_sec([(0, c), (0, c + .118), (.241, c + .118), (.241, 1.068), (.302, 1.138), (.302, 1.40), (P.MOLD_T, 1.40), (P.MOLD_T, c)],
                        -MOLD_U, MOLD_U), clip)
    x1, x0 = P.X_RJAW, P.X_RJAW - P.MEASURE
    zc = P.Z_CONST + P.SLUG_T
    liner = lambda a, q: g.common(g.box(a, q, YF, YF + P.MOLD_T - .0004, P.Z_CONST, zc), clip)
    for k in range(4):
        R = g.rotm("y", 90 + 90 * k)
        o = lambda x, y, z: tuple(R @ (np.array((x, y + REST, z)) - (DX, 0, DZ)) + (DX, 0, DZ))
        mb = A.add("CA_MoldBody", disk_xf(body, k), o(DX, YF, P.Z_CONST), R, d, bevel=0)
        A.add("CA_MoldCap", disk_xf(cap, k), o(DX, YF, zc), R, d, bevel=0)
        A.add("CA_MoldLinerL", disk_xf(liner(DX - MOLD_U, x0), k), o(x0, YF, P.Z_CONST), R, mb, bevel=0)
        A.add("CA_MoldLinerR", disk_xf(liner(x1, DX + MOLD_U), k), o(x1, YF, P.Z_CONST), R, mb, bevel=0)
        fwd = R @ np.array((0, 1.0, 0))
        zl = DZ + R_LOCK
        for u in (-2.2, -1.15, 1.15, 2.2):
            A.screw("CA_MoldScrew", .25, .715, o(DX + u, YF + .16, zl), fwd, "fil", through=[mb], into=d, parent=mb, spot=.3, hh=.14)
        # 定位銷：座在模盤腹板內，穿過鑄模體，凸出 .350
        p0 = o(DX, YF - .350, zl)
        A.add("CA_LockStud", g.turned(p0, fwd, [(0, .13), (.05, .1875), (.62, .1875), (.62, .30), (.845, .30), (.845, .1875), (1.20, .1875)], 28), p0, R, d, bevel=0)
        for q in (mb, d):
            A.cut(q, g.hole(o(DX, YF - .5, zl), o(DX, YF + 1.5, zl), .189, 28))
        A.cut(mb, g.hole(o(DX, YF - .5, zl), o(DX, YF + .497, zl), .302, 28))
        A.add("CA_LockStudKeeper", disk_xf(g.cut(g.ex("y", g.rrect(DX - .42, zl - .20, DX + .42, zl + .20, .08), YF + .02, YF + .26),
                                                 yhole(DX, zl, YF - 1, YF + 1, .190, 28)), k), o(DX, YF + .02, zl), R, mb, bevel=0)
        A.cut(mb, disk_xf(g.box(DX - .425, DX + .425, YF - .5, YF + .262, zl - .205, zl + .205), k))
        for u in (-1.7, 0, 1.7):        # 由盤緣鎖入，壓住鑄模蓋
            top, tip = math.sqrt(6.72 ** 2 - u * u) - .02, math.sqrt(CAP_R ** 2 - max(0, abs(u) - .125) ** 2) + .002
            p, q = o(DX + u, YF + .755, DZ + top), o(DX + u, YF + .755, DZ + tip)
            A.screw("CA_MoldCapScrew", .25, top - tip, p, np.subtract(q, p), "set", through=[], into=None, parent=d)
            A.cut(d, g.hole(o(DX + u, YF + .755, DZ + 6.9), o(DX + u, YF + .755, DZ + 6.0), .127, 20))

    # 軸柱：中空通水，三支螺絲由前壓板穿到滑座臂
    y0, y1 = yd(.494), yd(1.809)
    st = g.turned((DX, y0, DZ), YAX, [(0, 2.0), (yd(.936) - y0, 2.0), (yd(.936) - y0, 2.45), (y1 - y0, 2.45)], 72)
    st = g.cut(st, g.ring([(.32, .55), (1.0, .55), (1.0, 1.15), (.32, 1.15)], (DX, y0, DZ), YAX, 48))
    A.add("CA_DiskStud", st, (DX, y0, DZ), bevel=.02)
    # 中央凹盤加方孔（Linotype_mold_disk.png）
    pl = g.turned((DX, yd(.30), DZ), YAX, [(0, 2.35), (.05, 2.40), (.194, 2.40)], 72)
    dish = g.turned((DX, yd(.299), DZ), YAX, [(0, 1.18), (.04, 1.08), (.14, .98)], 64)
    A.add("CA_DiskPlate", g.cut(pl, dish, g.box(DX - .32, DX + .32, yd(-1), yd(1), DZ - .32, DZ + .32)), (DX, yd(.494), DZ), bevel=.02)


# ── 模滑座 ───────────────────────────────────────────────────
NOSE = K.MS.NOSE                        # 副桿短軸：上面的滾子 BB-136 帶動滑座後端的缺口
HOOK_X = (-.40, .225)                   # 滑座後端鉤形叉口的 X：副桿的右邊、第 10 號凸輪凸耳（左面 .29）的左邊（LMP Fig. 7-12）


def _slide(A):
    zd = lambda v: DZ + v
    ya, yr = yd(3.144), 2.62                # 前臂後面、滑條後端
    arm0, arm1 = yd(2.094), yd(3.144)       # 前臂（模盤後方）
    ny, nz = NOSE
    hx0, hx1 = HOOK_X
    s = [g.ex("y", [(XC - .06, zd(-3.74)), (XC - .06, zd(4.01)), (1.44, zd(3.71)), (1.44, zd(-3.44))], ya, yr),
         g.box(.80, 1.6, ya, yr, zd(2.98), zd(3.69)), g.box(.80, 1.6, ya, yr, zd(-3.42), zd(-2.94)),
         g.box(-.30, .78, arm0, yd(4.394), zd(-3.42), zd(3.69)),
         g.box(-8.8, .5, arm0, arm1, zd(-2.14), zd(1.96)), ycyl(DX, DZ, yd(1.80), arm1, 2.45, n=64),
         g.ex("y", g.thick([(DX - 2.9, zd(1.06)), (DX - 4.9, zd(3.06)), (DX - 6.85, zd(4.28))], [2.0, 1.4, 1.3]), arm0, arm1),
         g.ex("y", g.thick([(DX - 2.9, zd(-1.14)), (DX - 4.7, zd(-2.94)), (DX - 6.62, zd(-4.64))], [2.0, 1.4, 1.3]), arm0, arm1),
         # 後端的鉤形叉口（LMP Fig. 7-12）：由下滑條往左、往上、往後彎，朝上開口托住副桿滾子的前後兩側；推出片、推出連桿在它上方通過
         g.box(hx0, 1.6, 1.22, 2.15, zd(-3.90), zd(-2.94)),
         g.ex("x", [(1.22, zd(-3.90)), (2.15, zd(-3.90)), (2.15, 26.60), (2.55, 27.30), (3.30, 27.62), (ny + 1.01, 28.24), (ny + 1.01, nz + .05), (ny - 1.28, nz + .05), (1.22, nz - .60)], hx0, hx1)]       # 後爪薄、底面斜：主桿拆的時候由它後面往右過
    ym = (CY0 + CY1) / 2
    m = [g.box(1.0, 3, ym - 4.45, ym - 1.45, zd(-1.94), zd(1.96)), g.box(1.0, 3, ym - .45, ym + 3.15, zd(-1.94), zd(1.96))]
    it = A.add("CA_MoldSlide", s, at=(XC - .06, ym, DZ), minus=m, cast=dict(fillet=.16, round_=.05, voxel=.075))
    A.drive(it, "y", "cam", lambda t: -K.POT.s(t), KS)
    # 加工面：導軌斜面、推出片窄道、臂前面（導件、軸柱座）、後端叉口
    way = [(XC - .06, zd(-3.79)), (XC - .06, zd(4.06)), (1.50, zd(3.71)), (.78, zd(3.71)), (.78, zd(2.96)), (1.46, zd(2.96)),
           (1.46, zd(-2.92)), (.78, zd(-2.92)), (.78, zd(-3.44)), (1.50, zd(-3.44))]
    big = g.ex("y", g.rect(.70, zd(-5.3), 3.2, zd(5.7)), ya - .65, yr + .6)
    keep = g.ex("y", g.ccw(way), ya - .75, yr + .7)
    A.cut(it, g.cut(big, keep, g.box(-2, .80, ya - 1, yr + 2, zd(-4.3), zd(3.71))))
    A.cut(it, g.box(.785, 1.45, arm0 - 1, yr + 1, zd(-2.91), zd(2.95)), g.box(-12.6, -7.2, arm0 - .6, arm0 + .05, zd(-6.3), zd(5.7)),
          ycyl(DX, DZ, arm0 - 1, yd(1.809), 2.7, n=64), g.box(.40, XC, yr - .02, yr + .4, zd(-5.3), zd(5)),
          g.box(hx1, .79, yr - 1.62, yr + 2.3, zd(-2.9), zd(2.95)))
    A.cut(it, g.box(.90, 3.2, yr - .60, yr + 1, zd(-5.3), zd(5.7)))     # 讓開凸輪 10
    w = K.MS.ROLL_R + .003                                              # 叉口兩側銑平，間隙 .006；底離滾子 .03
    A.cut(it, g.box(-2, 1, ny - w, ny + w, nz - K.MS.ROLL_R - .03, nz + 1), g.box(-2, hx0, 1, 6, zd(-5), nz + 1), g.box(-2, hx1 + .3, 1.2, 6, nz + .10, nz + 1))
    # 立柱上的滑道（上、下兩條斜邊導軌）：立柱鑄件的一部分，外側斜著收回左壁，前後端倒斜角
    for z0, z1, q in ((zd(3.66), zd(4.86), 1), (zd(-4.59), zd(-3.39), -1)):
        far, near = (z1, z0) if q > 0 else (z0, z1)             # 遠離滑座的一側、靠滑座的一側
        sec = [(1.50, near), (1.50, far - q * .35), (1.72, far), (XC - .10, far + q * .22), (XC + .30, far + q * .40), (XC + .30, near)]
        rail = g.ex("y", g.ccw(sec), CY0 + .15, CY1 - .15)
        ends = [g.ex("z", g.ccw([(1.2, y), (1.2, y + s * .55), (XC - .05, y)]), zd(-6), zd(6)) for y, s in ((CY0 + .14, 1), (CY1 - .14, -1))]
        A.fuse("FR_Column", g.cut(rail, *ends))
    c = .006
    A.cut("FR_Column", g.ex("y", [(1.30, zd(-3.44) - c), (1.50, zd(-3.44) - c), (XC - .038, zd(-3.79) - c), (XC - .038, zd(4.06) + c),
                                  (1.50, zd(3.71) + c), (1.30, zd(3.71) + c)], CY0 - .5, CY1 + .8))
    # 上、下導件：夾住模盤緣，擋住背刀推力
    fx, fy = FOOT_XY
    for part, q in (("CA_DiskGuideUpper", 32.0), ("CA_DiskGuideLower", -35.0)):
        y1 = arm0 + .05
        b = g.union(g.box(DX - 7.60, DX - 7.045, yd(.16), y1, DZ - .62, DZ + .62), g.box(DX - 7.1, DX - 6.53, yd(.16), yd(.575), DZ - .62, DZ + .62),
                    g.box(DX - 7.1, DX - 6.52, yd(1.765), y1, DZ - .62, DZ + .62),
                    g.ex("y", g.rrect(DX - 8.55, DZ - .50, DX - 7.4, DZ + .50, .30), yd(1.785), y1)).rot("y", q, (DX, 0, DZ))     # 螺絲耳
        if q < 0:
            b = g.union(b, g.box(fx - .35, fx + 1.15, yd(.30), y1, zd(-5.24), zd(-4.59)))
        p = np.array((DX, y1, DZ)) + g.rotm("y", q) @ np.array((-7.3, 0, 0))
        A.add(part, b, p, bevel=.03)
    sc = g.union(g.turned((fx, fy, zd(-5.2455)), (0, 0, -1), [(0, .30), (.04, .35), (.36, .35), (.36, .25), (2.75, .25)], 32),
                 g.nut_ring((fx, fy, zd(-6.6375)), (0, 0, 1), .25, .42, .40))
    A.add("CA_SlideSupportScrew", sc, (fx, fy, zd(-5.2455)), parent="CA_MoldGearArmSupport", bevel=0)


# ── 夾口架上的定位座與抵擋塊 ─────────────────────────────────
def _blocks(A):
    yb = YF - .941                      # 夾口架後面
    for part, s in (("CA_StudBlockL", -1), ("CA_StudBlockR", 1)):
        x = DX + s * R_LOCK
        b = g.cut(g.box(x - .48, x + .48, yb, YF - .026, DZ - .75, DZ + .75), yhole(x, DZ, YF - .48, YF + 1, .1885, 28))
        A.add(part, b, (x, YF - .026, DZ), bevel=.03)
        A.cut(part, g.turned((x, YF - .021, DZ), (0, -1, 0), [(0, .26), (.07, .1885)], 28))
    for part, s in (("CA_BankingBlockUpper", 1), ("CA_BankingBlockLower", -1)):
        z = DZ + s * 2.52
        A.add(part, g.box(-.30, .28, yb, YF - .003, z - .26, z + .26), (0, yb, z), bevel=.03)


# ── 熔鉛鍋：先畫鎖緊位（kin.POT 角度 0），再繞 vise 軸轉到正常位置 ────────
POT = K.POT
PV = POT.PIVOT
MY, MZ = POT.MOUTH                      # 噴口板前面、噴孔中心高
WY = P.POT_WELL_Y
PY = WY - .94                           # 鍋殼中心（LMP Fig. 1-13）
JT, JB = MZ + .19, MZ - 9.64            # 鍋殼頂、底
A0 = POT.angle(0)
R0 = g.rotm("x", A0)
WELL_Z = (K.PUMP.JOINT_Z - 3.96, K.PUMP.JOINT_Z - .54)      # 井的下緣、上緣
XPOT = (P.CAM_X[8][0] + .02, P.CAM_X[8][0] + .39)           # 鍋桿所在的窄道（滾子在它右側）
XROLL = (XPOT[1] + .04, P.CAM_X[8][1] - .04)
MP_T = .25                              # 噴口板厚
EP = (POT.LEV_END[0] - 3.91, POT.LEV_END[1] - .66)          # 眼螺栓銷
# 鍋腳軸承座的 X（05 請 import）：實機左側照、前視照讀得正面寬 .72–.76，左腳緊鄰左軸承筒（−11.60），右腳離右軸承塊 .48 B
LEG_L, LEG_R = (-11.52, -10.74), (.42, 1.20)
BUSH_YZ = (.66, .80)                    # 方塊軸套 F-4545 的半寬（Y）、半高（Z）：C52 p.80、82 照片，以孔徑 7/8 為比例尺
LUG_L, LUG_R = (-6.20, -5.50), (-2.35, -1.55)               # 鍋桿軸耳座：不可進入凸輪 6 的道；右邊讓開鑄模凸輪副桿與主桿的側耳
FEED_Z = K.PUMP.JOINT_Z - 1.75 - K.PUMP.HOLE + .26          # 井側進料孔：柱塞下降 HOLE 才封住


def tilt(m):
    return m.rot("x", A0, (0, *PV))


def tp(p):
    p = np.asarray(p, float)
    return tuple(R0 @ (p - (0, *PV)) + (0, *PV))


def tn(n):
    return tuple(R0 @ np.asarray(n, float))


def _loc(it, m):
    return g.Mesh((m.v - it.t) @ it.R, m.f, m.m)


def pot_add(A, part, mesh, at, parent="", minus=(), **kw):
    """鎖緊位畫的鍋件 → 正常位置。"""
    mesh = [tilt(m) for m in mesh] if isinstance(mesh, (list, tuple)) else tilt(mesh)
    return A.add(part, mesh, tp(at), R0, parent, minus=[tilt(m) for m in minus], **kw)


def stations(st):
    """(y, 下緣 z, 上緣 z, 半寬) 直立截面放樣。"""
    m = g.loft([[(DX - w, y, a), (DX + w, y, a), (DX + w, y, b), (DX - w, y, b)] for y, a, b, w in st])
    return m if g.signed_volume(m) > 0 else m.flip()


def _leg(k):
    x0, x1 = (LEG_L, LEG_R)[k]
    y, z = PV
    hub = [xcyl(PV, x0, x1, 1.28), g.box(x0, x1, y - 1.28, y + 1.28, z - 1.28, z + 1.28)]
    if k == 0:
        w = g.thick([(y + .3, z + .3), (y + 3.5, z + 5.2), (PY - 1.0, JB - .8), (PY, JB + 1.4), (PY, JB + 3.6)], [1.9, 1.6, 2.0, 2.6, 1.8], [0, 5, 3, 1, 0])     # 彎成弓形（C52 p.80）
        # 鍋套以下與軸承座同寬，鍋套旁往右加厚去接鍋套
        return hub + [g.ex("x", w, x0 + .01, x1 - .01), g.common(g.ex("x", w, -11.25, -9.72), g.box(-12, -9, PY - 4, PY + 4, JB + .1, JB + 9))]
    w = g.thick([(y + .3, z + .3), (y + 3.5, z + 5.2), (PY - 1.2, JB - 1.55)], [1.9, 1.6, 1.6], 5)
    return hub + [g.ex("x", w, x0 + .01, x1 - .01), g.box(-1.95, x1 - .02, PY - 1.35, PY + 1.35, JB - .95, JB - .03), g.box(x0 + .02, x1 - .01, PY - 1.9, PY + 1.35, JB - 1.7, JB - .4)]


def _throat():
    """喉道內壁：(y, 下緣 z, 上緣 z, 半寬)，由井底到噴口。"""
    z0 = WELL_Z[0]
    return [(WY, z0 + .21, z0 + .91, .35), (WY - 4.01, z0 + .66, z0 + 1.26, 1.0), (MY + 3.444, MZ - 2.26, MZ - 1.66, 2.2),
            (MY + 1.944, MZ - 1.01, MZ - .46, 2.5), (MY + MP_T - .2, MZ - .36, MZ + .09, 2.58)]


def _pot(A):
    y3, y4 = MY + 1.944, MY + 3.444     # 喉道折點
    z0 = WELL_Z[0]
    outer = [(WY, z0 - .29, z0 + 1.31, 1.0), (WY - 4.01, z0 + .16, z0 + 1.86, 1.6), (y4, MZ - 2.81, MZ - 1.11, 2.6),
             (y3, MZ - 1.56, MZ + .14, 2.85), (MY + MP_T - .1, MZ - 1.11, MZ + .42, 2.75)]
    inner = _throat()
    leg = A.add("CA_PotLeg", [tilt(m) for m in _leg(0)], tp((-10.4, *PV)), R0, cast=dict(fillet=.25, round_=.08, voxel=.09))
    A.drive(leg, "rx", "cam", lambda t: POT.angle(t) - A0, KP)
    A.turn(leg, XAX)

    # 鍋套
    zcyl = lambda y, a, b, r: g.cyl((DX, y, a), (DX, y, b), r, n=96)
    lp = POT.LEV_PIVOT
    lug = [(PY + 3.0, JT - 3.2), (PY + 4.0, JT - 3.2), (lp[0] + .55, lp[1] - .75), (lp[0] + .75, lp[1] + .1), (lp[0] + .3, lp[1] + .75),
           (lp[0] - .5, lp[1] + .7), (lp[0] - .75, JT - .28), (PY + 3.0, JT - .28)]
    clev = [(EP[0] - 1.6, JB + .4), (EP[0] + .5, JB + .4), (EP[0] + .45, EP[1] - .2), (EP[0], EP[1] - .5), (EP[0] - .45, EP[1] - .2)]
    xe = sum(XPOT) / 2
    ja = pot_add(A, "CA_PotJacket", [zcyl(PY, JB, JT - .25, 4.73), zcyl(PY, JB + .10, JB + .42, 4.86), zcyl(PY, JT - .80, JT - .30, 4.86)] + [g.ex("x", lug, a, b) for a, b in (LUG_L, LUG_R)] +
                 [g.ex("x", clev, a, b) for a, b in ((xe - .71, xe - .36), (xe + .36, xe + .71))] +
                 [g.box(-9.72, -8.4, PY - 1.4, PY + 1.4, JB + .5, JB + 4.4), g.box(-1.95, -.45, PY - 1.4, PY + 1.4, JB - .12, JB + .7)],
                 (DX, PY, JB), "CA_PotLeg_001", [zcyl(PY, JB + .35, JT + 1, 4.36), stations([(MY, z0 + .6, JT + 1, 2.45), (PY - 3.4, z0 + .3, JT + 1, 2.45)])],            # 前面的缺口開到頂：坩堝連喉道由上面放進鍋套
                 cast=dict(fillet=.25, round_=.08, voxel=.11))
    A.cut(ja, *[tilt(m) for m in (g.box(-12, 4, PY - 7, PY + 3.85, JT - .25, JT + 2), xhole(lp, -7, 2, .377, 32), xhole(EP, -6, -2, .252, 28),
                                  g.box(-9.99, -9.70, PY - 2, PY + 2, JB, JB + 5), g.box(-2.5, .3, PY - 2, PY + 2, JB - .5, JB - .05),
                                  g.box(xe - .36, xe + .36, EP[0] - .7, EP[0] + .7, EP[1] - .7, JB - .02),
                                  zcyl(PY, JT - .30, JT + .3, 4.52))])          # 坩堝凸緣的座面
    leg2 = A.add("CA_PotLeg", [tilt(m) for m in _leg(1)], tp((1.0, *PV)), R0, ja, cast=dict(fillet=.25, round_=.08, voxel=.09))
    # 腳的方窗（下面開口，用蓋封住）、方塊軸套 F-4545（上面有一支圓柱）與調整螺絲（C52 p.80 右下圖、p.82；LMP p.152）：
    # 前後各兩支 F-4544、上面一支 A-110、蓋下面一支 E-194，每支都有鎖緊螺帽 C-93
    for it, (x0, x1) in ((leg, LEG_L), (leg2, LEG_R)):
        xm, (yv, zv) = (x0 + x1) / 2, PV
        by, bz = BUSH_YZ
        A.cut(it, xcyl(PV, x0 - 1, x0, 2.2), xcyl(PV, x1, x1 + 1, 2.2),
              *[tilt(m) for m in (g.box(x0 - 1, x1 + 1, yv - by - .08, yv + by + .08, zv - 2, zv + bz + .06), g.cyl((xm, yv, zv), (xm, yv, zv + bz + .33), .215, 28),
                                  g.cyl((xm, yv, zv + 1.28), (xm, yv, zv + 3.6), .37, 32))])                       # 上面那支螺絲頭的凹窩
        bu = g.union(g.box(x0 + .02, x1 - .02, yv - by, yv + by, zv - bz, zv + bz), g.cyl((xm, yv, zv + bz - .05), (xm, yv, zv + bz + .28), .20, 28, ch=.02))
        A.add("CA_PotLegBushing", tilt(g.cut(bu, xhole(PV, x0 - 1, x1 + 1, P.SHAFT_D["vise"] / 2 + .002, 40))), tp((xm, yv, zv)), R0, it, bearing=1)
        nut = lambda p, n, q: A.add("CA_PotLegNut", nut_mesh(.375, .125, .50).xf(g.basis(np.asarray(tn(n), float)), tp(p)), tp(p), parent=q, bevel=0)
        for s in (-1, 1):
            for dz in (.60, -.60):
                n = np.array((0.0, s, 0.0))
                A.screw("CA_PotLegScrew", .375, 1.3125, tp(np.array((xm, yv, zv + dz)) + n * (by + .002 + 1.3125)), tn(-n), "sq", into=it, parent=it, hh=.25, hd=.42)
                A.cut(it, tilt(g.cyl((xm, yv + s * 1.281, zv + dz), (xm, yv + s * 2.6, zv + dz), .37, 32)))         # 螺帽座銑平，扳手要轉得動
                nut(np.array((xm, yv, zv + dz)) + n * 1.283, n, it)
        up = np.array((0, 0, 1.0))
        s = A.screw("CA_PotLegSetScrew", .375, 1.0, tp((xm, yv, zv + bz + .282 + 1.0)), tn(-up), "sq", into=it, parent=it, hh=.25, hd=.42)
        A.route(s.name, [tuple(np.asarray(tn(up)) * 1.05), (0, -1, 0)])      # 退出螺孔後往前拿，上方有模滑座
        nut((xm, yv, zv + 1.283), up, it)
        # 軸承座下緣的蓋（F-570），兩支螺絲（F-6220），中間厚、有牙孔
        zc = zv - 1.283
        cp = pot_add(A, "CA_PotLegCap", g.union(g.box(x0 + .02, x1 - .02, yv - 1.24, yv + 1.24, zc - .20, zc), g.box(x0 + .03, x1 - .03, yv - .36, yv + .36, zc - .30, zc - .1)), (xm, yv, zc), it, bevel=.03)
        A.screw("CA_PotLegCapScrew", .375, 1.1875, tp((xm, yv, zv - bz - .002 - 1.1875)), tn(up), "set", into=cp, parent=cp)
        nut((xm, yv, zc - .303), -up, cp)
        for s in (-1, 1):
            A.screw("CA_Screw", .25, .625, tp((xm, PV[0] + s * 1.02, zc - .20)), tn((0, 0, 1)), "fil", through=[cp], into=it, parent=cp)
    A.cut(leg, tilt(g.box(-9.70, -8, PY - 2, PY + 2, JB, JB + 6)))
    A.cut(leg2, tilt(g.box(-3, 1.6, PY - 2, PY + 2, JB - .05, JB + .5)))
    for dy, dz in ((-.85, 1.2), (.85, 1.2), (0, 3.6)):
        A.screw("CA_Screw", .5, 1.60, tp((-10.70, PY + dy, JB + dz)), tn((1, 0, 0)), "hex", through=[leg], into=ja, parent=ja, spot=1.2)      # 凹窩一路通到腿外，螺絲才退得出來
    for x, dy in ((-1.55, -.8), (-1.55, .8), (-.8, 0)):
        s = A.screw("CA_Screw", .5, 1.20, tp((x, PY + dy, JB - .95)), tn((0, 0, 1)), "hex", through=[leg2], into=ja, parent=ja, spot=.5)
        A.route(s.name, [tuple(np.asarray(tn((0, 0, -1))) * 2.13), (-3.55 - x, 0, 0), (0, -1, 0)])       # 往下退出後，在齊行桿上面、軟管下面往左讓開，再往前拿

    # 坩堝：圓筒鍋、井、喉道（喉道由井底往前上方到噴口）
    bowl = zcyl(PY, JB + .95, JT - .1, 3.95)
    well = zcyl(WY, JB + 1.0, WELL_Z[1], 1.35)
    cav = g.cut(zcyl(PY, JB + 1.35, JT + 1, 3.58), well, stations(outer))
    cr = pot_add(A, "CA_Crucible", [bowl, well, stations(outer), zcyl(PY, JT - .30, JT + .04, 4.55)] +
                 [g.box(DX + s * 1.9 - .30, DX + s * 1.9 + .30, MY + .1, MY + MP_T + .40, MZ - 1.50, MZ - 1.0) for s in (-1, 1)],      # 滴油護板的兩個座
                 (DX, WY, WELL_Z[0]), ja, [cav],
                 cast=dict(fillet=.14, round_=.05, voxel=.09))
    A.cut(cr, *[tilt(m) for m in (g.box(-12, 4, PY - 6, PY + 6, JT, JT + 1), g.ring([(0, 4.5), (1, 4.5), (1, 6), (0, 6)], (DX, PY, JT - .5), (0, 0, 1), 96),
                                  g.ring([(0, 4.0), (.45, 4.0), (.45, 4.7), (0, 4.7)], (DX, PY, JT - .297 - .45), (0, 0, 1), 96),    # 凸緣底面車平，坐在鍋套上
                                  g.box(-12, 4, PY + 3.80, PY + 6, JT - 2, JT + 1), g.cyl((DX, WY, z0), (DX, WY, WELL_Z[1] + 2), P.WELL_D / 2, 64),
                                  stations(inner), g.box(-12, 4, MY - 2, MY + MP_T, MZ - 3, MZ + 2),
                                  g.ring([(0, 6.38), (1.3, 6.38), (1.3, 9), (0, 9)], (DX, MY - .3, DZ), YAX, 120),
                                  xhole((WY, FEED_Z), DX - 1.8, DX + 1.8, .26, 28), g.cyl((DX, WY, WELL_Z[1]), (DX, WY, WELL_Z[1] + 1), 1.6, 48))])

    A.out(cr, tn((0, 0, 1)))

    # 噴口板
    us =np.linspace(-2.72, 2.72, 23)
    outl = [(DX - 2.5, MZ - 1.10), (DX + 2.5, MZ - 1.10)] + [(DX + u, min(MZ + .41, DZ + math.sqrt(6.37 ** 2 - u * u))) for u in us[::-1]]
    mp = g.ex("y", outl, MY, MY + MP_T - .001)
    holes = [yhole(DX - 2.5 + 5 / 30 * (i + .5), MZ, MY - .1, MY + .4, .033, 12) for i in range(30)]
    mp = g.cut(mp, g.box(DX - 4, DX + 4, MY - 1, MY + .09, MZ - 2, DZ + 5.28), g.box(DX - 2.58, DX + 2.58, MY + .12, MY + 1, MZ - .34, MZ + .075), *holes)
    mo = pot_add(A, "CA_Mouthpiece", mp, (DX, MY, MZ), cr, bevel=0)
    rows = [(u, MZ + .262, 0) for u in (-1.3, -.45, .45, 1.3)] + [(u, MZ - .62, .09) for u in (-2.2, -1.1, 0, 1.1, 2.2)] + \
           [(u, MZ - .92, .09) for u in (-1.65, -.55, .55, 1.65)]
    for u, z, dy in rows:
        A.screw("CA_MouthpieceScrew", .25, .375, tp((DX + u, MY + dy, z)), tn((0, 1, 0)), "flat", through=[mo], into=cr, parent=mo, seat=.016, hd=.35)

    # 滴油護板 F-3105：噴口板下緣的長條薄板，上緣兩端各兩個缺口，螺絲 G-119 6-48×1/4（C52 p.80、82–83）
    yg = MY + MP_T
    dg = g.cut(g.box(DX - 2.65, DX + 2.65, yg - .063, yg - .003, MZ - 1.80, MZ - 1.12),
               *[yhole(DX + s * x, MZ - 1.12, yg - 1, yg + 1, .075, 20) for s in (-1, 1) for x in (1.62, 2.18)])
    dg = pot_add(A, "CA_DripGuard", dg, (DX, yg, MZ - 1.46), cr, bevel=.01)
    for s in (-1, 1):
        A.screw("CA_Screw", .138, .25, tp((DX + s * 1.9, yg - .063, MZ - 1.31)), tn((0, 1, 0)), "fil", through=[dg], into=cr, parent=dg, hh=.08)

    # 鍋蓋、加熱器
    dome = [(0, .58), (1.5, .56), (2.8, .46), (3.55, .26), (3.8, .003), (4.42, .003), (4.42, .20), (4.0, .20), (3.8, .36), (2.9, .62), (1.6, .74), (0, .77)]    # 電鍋的蓋較平（C52 p.80）
    co = g.cut(g.revolve(dome, 96).move(DX, PY, JT), g.box(DX - .55, DX + .55, WY - 1.45, WY + .75, JT - .5, JT + 2),
               g.box(-12, 4, PY + 3.80, PY + 6, JT - 2, JT + 2))
    # 加鉛口在左側，蓋板往左掀（C52 p.80、82、161）：蓋板 F-7282 長 4 3/4，鉸鏈銷 F-2135 1/4×3 7/8 前後向，手把 F-264 是兩端彎圈的鐵線
    zt, yc = JT + .88, PY - .22                                 # 座面高、蓋板中央
    xh, zh = DX - 3.50, zt + .15                                # 鉸鏈軸
    at = lambda poly, a, b: g.extrude(g.ccw(poly), a, b).move(DX, PY, 0)
    # 端子蓋 F-3639：右前方的 L 形板，蓋住接線端子（C52 p.80、82）
    zs = JT + .80
    lid = [(.80, -2.60), (3.15, -2.60), (3.15, -.90), (2.45, -.90), (2.45, 2.20), (.80, 1.70)]
    pit = [(1.10, -2.30), (2.85, -2.30), (2.85, -1.20), (2.15, -1.20), (2.15, 1.80), (1.10, 1.48)]     # 端子坑
    co = g.cut(co, g.box(DX - 3.05, DX - .95, yc - 2.1, yc + 2.1, JT - .5, JT + 2), at(pit, JT - .5, JT + 2))
    # 前段：方形罩，往前蓋到噴口後面、兩側與前壁往下包住喉道（C52 p.80 F-3640）；罩頂是平的，高出鍋緣 .62
    ya, yb, hw = PY - 4.46, PY - 7.27, 2.95
    hood = g.ex("x", g.fillet([(ya, JT + .62), (yb, JT + .62), (yb, JT - .70), (ya, JT - 1.0)], [0, .45, 0, 0]), DX - hw, DX + hw)
    hood = g.cut(hood, g.box(DX - hw + .15, DX + hw - .15, yb + .15, ya + 1, JT - 2, JT + .47))
    # 罩後面到加鉛口、端子蓋之間補平成同一高度（C52 p.80 是一整片）；下面跟著圓蓋的內面，不伸進鍋裡
    sill = g.cut(g.box(DX - hw, DX + hw, ya - .25, PY - 2.45, JT + .006, JT + .62),
                 g.revolve([(0, -1), (4.42, -1), (4.42, .05), (3.8, .05), (3.55, .31), (2.8, .50), (1.5, .60), (0, .62)], 96).move(DX, PY, JT))
    co = g.union(co, hood, sill)
    co = g.union(co, g.cut(g.box(DX - 3.22, DX - .72, yc - 2.30, yc + 2.30, JT + .12, zt), g.box(DX - 3.05, DX - .95, yc - 2.1, yc + 2.1, JT - .5, JT + 2)),
                 g.cut(at(lid, JT + .12, zs), at(pit, JT - .5, JT + 2)),
                 *[g.ex("y", g.hull_circles([(xh, zh, .19), (DX - 3.25, JT + .31, .17)]), yc + a, yc + b) for a, b in ((-1.93, -1.55), (1.55, 1.93))])
    co = pot_add(A, "CA_PotCover", g.cut(co, yhole(xh, zh, yc - 3, yc + 3, .1265, 24)), (DX, PY, JT), ja, bevel=.02)
    A.route(co, [tuple(3.0 * np.array(tn((0, 0, 1)))), (0, -.75, 0), tn((0, 0, 1))])          # 抬高後往前讓一下，槽口才過得了前傾的柱塞桿上端
    plate = [(-3.20, -2.375), (-.15, -2.375), (-.15, -1.75), (-.70, -1.10), (-.70, 2.375), (-3.20, 2.375)]
    s1, dh = np.array((DX - 1.90, yc - .10, 0)), np.array((-.45, -.893, 0))
    s2 = s1 - dh * .5
    fl = g.union(g.extrude(g.fillet(g.ccw(plate), .10), zt + .003, zt + .10).move(DX, yc, 0),
                 *[q for a, b in ((-1.52, -1.15), (1.15, 1.52)) for q in (g.cyl((xh, yc + a, zh), (xh, yc + b, zh), .17, 28), g.box(xh, DX - 3.05, yc + a, yc + b, zt + .02, zt + .12))],
                 g.rod([s1 + (0, 0, zt + .05), s1 + (0, 0, zt + .58), s2 + (0, 0, zt + .58), s2 + (0, 0, zt + .05)], .06, .20, 14))       # 套手把的線環
    fl = pot_add(A, "CA_PotCoverFlap", g.cut(fl, yhole(xh, zh, yc - 3, yc + 3, .1265, 24)), (DX - 1.95, yc, zt), co, bevel=.012)
    A.pin("CA_PotCoverPin", .25, tp((xh, yc - 1.9375, zh)), tp((xh, yc + 1.9375, zh)), parent=co)
    zr, far = zt + .172, s1 + dh * 3.9                           # 手把平放在蓋板上，一圈套在線環的腳上
    loop = lambda c, a0: g.rod([c + (.28 * math.cos(w), .28 * math.sin(w), zr) for w in np.radians(np.arange(a0, a0 + 271, 15))], .07, 0, 12)     # 圈不封死，線環的腳由缺口滑出
    q0 = math.degrees(math.atan2(dh[1], dh[0]))
    ha = pot_add(A, "CA_PotCoverHandle",g.union(loop(s1, q0), loop(far, q0 + 180), g.rod([s1 + dh * .24 + (0, 0, zr), far - dh * .24 + (0, 0, zr)], .07, 0, 12)), s1 + (0, 0, zr), fl, bevel=0, handle=1)
    wo = math.radians(q0 + 120)
    A.route(ha, [tn((.75 * math.cos(wo), .75 * math.sin(wo), 0)), tn((0, 0, 1))])
    # 端子蓋：L 形板，右緣加一條前後向的壓條（C52 p.80 板邊的長條）
    tl = pot_add(A, "CA_TerminalLid", g.union(at(lid, zs + .003, zs + .085), g.box(DX + 2.22, DX + 2.45, PY - .80, PY + 1.55, zs + .05, zs + .20)), (DX + 1.8, PY - .5, zs), co, bevel=.01)
    for x, y in ((.95, -2.45), (3.0, -2.45), (2.30, 1.95), (.95, 1.58)):        # BB-148 8-32×5/16
        A.screw("CA_Screw", .164, .3125, tp((DX + x, PY + y, zs + .085)), tn((0, 0, -1)), "fil", through=[tl], into=co, parent=tl)
    for s in (-1, 1):
        c = 90 - 90 * s
        h = part_rev([(3.96, JB + 1.6), (4.26, JB + 1.6), (4.26, JB + 5.2), (3.96, JB + 5.2)], c - 48, c + 48).move(DX, PY, 0)
        pot_add(A, "CA_CrucibleHeater", h, (DX + s * 4.1, PY, JB + 3.4), cr, bevel=.02)
    a, b = np.array((y4 - .15, MZ - 2.81 + .125)), np.array((y3 + .15, MZ - 1.56 - .125))
    n = np.array((-(b - a)[1], (b - a)[0])) / np.linalg.norm(b - a)
    n = n if n[1] < 0 else -n
    pot_add(A, "CA_MouthHeater", g.ex("x", g.ccw([a + n * .004, b + n * .004, b + n * .28, a + n * .28]), DX - 2.4, DX + 2.4), (DX, *(a + b) / 2), cr, bevel=.02)

    return ja, cr


# ── 熔鉛（示意，不是流體模擬） ───────────────────────────────────
BATH_Z = JT - .62                       # 液面（鎖緊位）：鍋緣下約 1/2 吋 C（S032）
LEAD = .006                             # 熔鉛與周圍零件的間隙


def _cavity(cr):
    """坩堝完成後的網格（鎖緊位座標）：依 asm.finalize 的順序算一次，熔鉛才貼得住長過圓角的內壁。"""
    loc = lambda q: [g.Mesh((c.v - cr.t) @ cr.R, c.f) for c in q]
    m = g.weld(cr.mesh, 1e-6)
    m = g.union(m, *loc(cr.fuses)) if cr.fuses else m
    m = g.casting(g.cut(m, *loc(cr.minus)), **cr.cast)
    m = g.boolean(m, loc(cr.cuts))
    return g.Mesh((m.v @ cr.R.T + cr.t - (0, *PV)) @ R0 + (0, *PV), m.f)


def _island(m, p):
    """網格中含最靠近 p 之頂點的那一塊。"""
    up = np.arange(len(m.v))

    def root(i):
        while up[i] != i:
            up[i] = up[up[i]]
            i = up[i]
        return i
    for f in m.f:
        a = root(f[0])
        for i in f[1:]:
            up[root(i)] = a
    k = root(int(np.argmin(((m.v - p) ** 2).sum(1))))
    keep = np.array([root(i) == k for i in range(len(up))])
    no = np.cumsum(keep) - 1
    return g.Mesh(m.v[keep], [tuple(no[i] for i in f) for f in m.f if keep[f[0]]])


def _plunge():
    """柱塞在鍋身座標裡：正常位置的高度（相對 JOINT_Z）、整個循環的最大下降量。"""
    d0 = K.PUMP.plunger(0)[0]
    return d0, d0 - min(K.PUMP.plunger(t)[0] for t in KP)


def _metal(A, cr):
    """鍋內由鍋底到液面、井筒與喉道內的熔鉛，都是封閉實體。

    CA_MetalBath：扣掉坩堝、井筒、柱塞、柱塞銷與柱塞桿；柱塞下降時，柱塞上方的一段跟著往下補滿（形狀鍵 plunge）。
    CA_MetalFlow：柱塞底面以下的井筒與喉道；上端跟著柱塞底面（plunge），前端在鑄造時推到噴口板背後（cast）。
    """
    from . import collide
    M, e = K.PUMP, LEAD
    q0, drop = _plunge()
    j0 = M.JOINT_Z + q0                                             # 柱塞銷高（正常位置）
    down = lambda t: (q0 - M.plunger(t)[0]) / drop
    z0, zc = WELL_Z[0], lambda r, a, b: g.cyl((DX, WY, a), (DX, WY, b), r, 72)
    step = j0 + .42                                                 # 這個高度以上不隨柱塞變形

    cav = _cavity(cr)
    ba = g.cut(g.cyl((DX, PY, JB + 1.15), (DX, PY, BATH_Z), 3.72, 96), cav, zc(1.001, z0 - .02, step))
    ba = _island(ba, (DX, PY + 3.4, BATH_Z))
    ba = g.Mesh(collide.Solid(ba).shrink(ba.v, e), ba.f)
    ba = g.cut(ba, g.Mesh(collide.Solid(cav).shrink(cav.v, -.003), cav.f))      # 井筒外壁的轉折處內縮不足，用外擴 .003 的坩堝再切一次
    ba = g.union(ba, zc(1 - e, j0 + .35 + e, step + .1), zc(.74 - e, j0 - .46 + e, step + .1))        # 柱塞上緣以上、柱塞杯內
    # 桿在液面附近前後擺的範圍（鍋座標）
    zt = BATH_Z + .3
    yy = []
    for t in KP:
        p, z = K.rot(M.pin(t), -POT.angle(t), POT.PIVOT), M.JOINT_Z + M.plunger(t)[0]
        yy.append((zt - z) * (p[0] - WY) / (p[1] - z))
    lo, hi = min(yy) - .14 * (zt - j0) / M.ROD, max(yy)            # 桿心上端在叉銷前 .14

    def tunnel(z0, z1, hx, hy):
        """桿（或套管）前後擺過的矩形通道，z0 到 z1。"""
        hx, hy, k = hx + 2 * e + .006, hy + 2 * e + .006, lambda z: (z - j0) / (zt - j0)
        t = g.loft([[(DX + sx * hx, WY + k(z) * (hi if sy > 0 else lo) + sy * hy, z) for sx, sy in ((1, 1), (-1, 1), (-1, -1), (1, -1))] for z in (z0, z1)])
        return t if g.signed_volume(t) > 0 else t.flip()
    ba = g.cut(ba, xcyl((WY, j0), DX - 1.1, DX + 1.1, .1875 + e, n=32), xcyl((WY, j0), DX - ROD_T / 2 - e, DX + ROD_T / 2 + e, ROD_W / 2 + e + .014, n=40),
               tunnel(j0 - .05, j0 + .37, ROD_T / 2, ROD_W / 2), tunnel(j0 + .35, zt, SLV_T / 2, SLV_W / 2))

    def keyed(part, base, at, keys):
        it = A.add(part, tilt(base), tp(at), R0, cr, bevel=0, mat="TypeMetal", schematic=1)
        for name, fn, drv in keys:
            m = base.copy()
            m.v = fn(m.v.copy())
            A.shape(it, name, _loc(it, tilt(m)))
            A.drive(it, "key:" + name, "cam", drv, KP)

    def sink(test):
        def fn(v):
            v[test(v) & (np.hypot(v[:, 0] - DX, v[:, 1] - WY) < 1.0), 2] -= drop
            return v
        return fn
    keyed("CA_MetalBath", ba, (DX, PY, BATH_Z), [("plunge", sink(lambda v: v[:, 2] < step - .01), down)])

    y3, y4 = MY + 1.944, MY + 3.444
    s = np.array(sorted(_throat()))
    f = lambda y, j: float(np.interp(y, s[:, 0], s[:, j]))
    row = lambda y: (y, f(y, 1) + e, f(y, 2) - e, f(y, 3) - e)
    end = lambda u: y3 + (MY + MP_T + e - y3) * u                 # 前端：平常停在喉道裡，鑄造時到噴口板背後
    ya, yb, zb = end(.40), end(1.0), j0 - 1.75 - e
    fl = g.union(zc(1 - e, z0 + e, zb), stations([row(y) for y in (WY, WY - 4.01, y4, y3, ya)]))

    def fill(v):
        k = v[:, 1] < (y3 + ya) / 2
        a_, b_ = row(ya), row(yb)
        w = (v[k, 2] - a_[1]) / (a_[2] - a_[1])
        v[k] = np.stack([DX + (v[k, 0] - DX) * b_[3] / a_[3], np.full(k.sum(), yb), b_[1] + w * (b_[2] - b_[1])], 1)
        return v
    keyed("CA_MetalFlow", fl, (DX, WY, z0), [("plunge", sink(lambda v: v[:, 2] > zb - 1e-3), down), ("cast", fill, lambda t: min(1.0, M.f(t) / .8))])


# ── 鍋桿、滾子、鎖緊彈簧、眼螺栓、回位凸輪片 ─────────────────────
RET_AT = (206, 229)                    # 回位凸輪兩支螺絲的凸輪角


def _ret(t, e):
    """凸輪角 t 時鍋滾子中心往外 e 的點，換成凸輪軸上的 (半徑, 方位角)。"""
    v = np.array(POT.roll(t)) - (AY, AZ)
    return float(np.hypot(*v)) + e, math.atan2(v[1], v[0]) - math.radians(t)


PSB_Z = 16.66                           # 鍋平衡彈簧座頂面（保持桿托板坐在這裡）：剛好高過井緣的內翻板（16.62）；Fig. 2 的桿腳讀得 Z 16.7 C
PSB_TAIL = PSB_Z + .56                  # 後尾頂面（保持桿彈簧的眼）
PSB_H = (1.95, 1.90)                   # 右端跨到台面上的螺絲 X, Y（立柱在 Y ≤ 1.2）


def _spring_base(A, x, y):
    """鍋平衡彈簧座 F-1820（EP31 Fig. 13 #15、C52 p.98）：跨在井口上的彎臂，中間立一支扁柱套彈簧；(x, y) 為彈簧中心。回傳彈簧座面高。

    左腳坐在井左緣圓唇上，右端跨到右台面；兩支長桿由上方（Z 18.9 以上）通過，所以臂往下沉。外形依照片，跨距與固定螺絲為推定。
    """
    b, z = "FR_Base", PSB_Z
    zs = z + .80                                                    # 彈簧座面
    rim, top = 16.94, P.BASE_TOP
    hx, hy = PSB_H
    xm = sum(RR_X) / 2
    left = [(xm - .9, z - .40), (-6.4, z - .02), (-6.95, z + .44), (-7.95, z + .60)]
    right = [(x + .45, z - .62), (-1.9, z - .60), (-.45, z + .10), (.40, z + 1.35), (.72, top + .02), (1.15, top + .26)]
    it = A.add("CA_PotSpringBase", [
        g.box(xm - 1.12, x + .66, .06, 3.98, z - 1.25, z + .06),
        g.box(xm - .72, xm + .36, 3.80, 5.62, z + .05, PSB_TAIL + .05), g.box(xm - .10, xm + .355, 3.79, 4.30, z - .4, z + .2),         # 往後的尾，高過井緣，承保持桿彈簧的眼
        g.box(xm + .47, x + .50, y - .58, y + .56, z - .6, z + .60),
        g.cyl((x, y, z + .42), (x, y, zs + .13), .62, 48),
        g.ex("y", g.bow(left, [1.0, .95, .85, .7]), 1.0, 2.55), g.box(-8.76, -7.80, .72, 2.83, rim - .06, rim + .70),
        g.ex("y", g.bow(right, [1.0, .95, .90, .80, .75, .62]), 1.42, 2.44), g.box(.60, 2.42, 1.37, 2.46, top - .06, top + .56)],
        (x, y, z), parent=b, cast=dict(fillet=.20, round_=.07, voxel=.065))
    # 底面順著底座圓筒的喇叭口（m11_base.solids 的井），離鑄面 .15
    cx, cy = BASE.PED
    A.cut(it, g.revolve([(4.95, 11.6), (4.95, 13.0), (5.65, 14.6), (7.35, 16.2), (7.35, 16.69), (12.0, 16.69), (12.0, 11.6)], 96).move(cx, cy, 0))
    # 座面：中線托住端圈，後半順著端圈的螺旋略升，前半往前斜下讓開（鍋往前擺時彈簧跟著前傾 9.9°）
    f = [(y - .9, zs - .173), (y, zs + .033), (y + .9, zs + .080), (y + .9, zs + .5), (y - .9, zs + .5)]
    A.cut(it, g.box(xm + .05, xm + .365, 2.15, 3.80, z, zs + 2.2),                                      # 圓座左緣削平：托板連襯套要能直直往上拿
          g.ex("x", f, x - .9, x + .9), g.box(xm - 1.4, xm + .445, -.2, 3.80, z, z + .39), g.box(xm - 1.4, xm + .10, -.2, 3.80, z + .3, z + 1.2),g.box(xm + .40, xm + .98, -.2, 2.22, z, z + .39),
          g.box(xm - .9, xm + .5, 3.7, 5.9, PSB_TAIL, PSB_TAIL + .5),
          g.box(-9.0, -7.7, .4, 3.1, rim - .5, rim), g.box(1.36, 2.8, 1.0, 2.8, top - .5, top))
    A.cut(b, g.box(-8.90, -7.6, .66, 2.89, rim, rim + .4))                                          # 圓唇頂面銑平
    # 套彈簧的扁柱：下寬上窄（C52 p.98）
    r = lambda w, d, h: [(x - w, y - d, h), (x + w, y - d, h), (x + w, y + d, h), (x - w, y + d, h)]
    A.fuse(it, g.loft([r(.36, .17, zs - .4), r(.36, .17, zs + .1), r(.26, .15, zs + 1.75), r(.18, .09, zs + 1.90)]))
    for q in (1.20, 2.36):
        A.screw("CA_Screw", .375, 1.25, (-8.32, q, rim + .66), (0, 0, -1), "hex", through=[it], into=b, parent=it, hh=.25, spot=.5)
    A.screw("CA_Screw", .375, 1.25, (hx, hy, top + .52), (0, 0, -1), "hex", through=[it], into=b, parent=it, hh=.25, spot=.5)
    return zs


def _pot_lever(A, ja):
    lp, rl, en = POT.LEV_PIVOT, POT.LEV_ROLL, POT.LEV_END
    b0 = POT.lever(0)
    sh = pot_add(A, "CA_PotLeverShaft", xcyl(lp, LUG_L[0] - .02, LUG_R[1] + .02, .375, n=32, ch=.03), (-4, *lp), ja, bevel=0)
    free = lambda m: tilt(m.rot("x", b0, (0, *lp)))                 # 鎖緊位 → 彈簧放鬆的正常位置
    fp = lambda p: tp(g.rotm("x", b0) @ (np.asarray(p, float) - (0, *lp)) + (0, *lp))
    xm = sum(XPOT) / 2
    d = np.subtract(en, EP)
    L = float(np.hypot(*d))
    u = d / L
    ax = lambda s: (xm, EP[0] + u[0] * s, EP[1] + u[1] * s)         # 眼螺栓軸上的點
    un = (0, *u)
    lev = [g.cyl((xm - .55, *lp), (xm + .62, *lp), .80), g.ex("x", g.thick([lp, (rl[0] - .1, rl[1] + .4), rl], [1.2, .95, 1.0]), *XPOT),
           g.ex("x", g.thick([rl, (rl[0] - .05, (rl[1] + en[1]) / 2), en], [1.0, .95, 1.1]), *XPOT),
           g.cyl(ax(L - .40), ax(L + .40), .66), g.cyl((xm, *rl), np.array((xm, *rl)) + _n(-100) * 1.08, .185)]
    it = A.add("CA_PotLever", [free(m) for m in lev], fp((xm, *lp)), R0, sh, cast=dict(fillet=.16, round_=.06, voxel=.065))
    A.cut(it, *[free(m) for m in (xhole(lp, -7, 0, .378, 32), g.hole(ax(L - 2), ax(L + 2), .275, 28), g.cyl(ax(L - .9), ax(L - .40), 1.0), g.cyl(ax(L + .40), ax(L + .9), 1.0),
                                  g.box(XPOT[1], XPOT[1] + 1, rl[0] - 1.6, rl[0] + 1.6, rl[1] - 1.25, rl[1] + 1.25))])
    A.drive(it, "rx", "cam", lambda t: POT.lever(t) - b0, KP)
    A.turn(it, XAX)
    # 滾子與短銷
    q = fp((sum(XROLL) / 2, *rl))
    r = A.add("CA_PotCamRoll", g.cut(xcyl(q[1:], *XROLL, POT.ROLL_R, ch=.03), xhole(q[1:], -6, -2, .252, 28)), q, None, it, bevel=0)
    A.drive(r, "rx", "cam", lambda t: K.spin(8, t), SPIN)
    A.turn(r, XAX)
    A.pin("CA_PotCamRollPin", .5, (XPOT[0] + .01, *q[1:]), (XROLL[1] - .01, *q[1:]), through=[it], parent=it, fit=.001)
    # 滾子銷止付螺絲 B-210 1/4-20×1（C52 p.80 背視圖、p.156）
    A.screw("CA_Screw", .25, 1.0, fp(np.array((xm, *rl)) + _n(-100) * 1.253), tn(g.rotm("x", b0) @ -_n(-100)), "sq", into=it, parent=it, hh=.20, hd=.375)
    A.cam(8, "DR_Cam08Pot", r, POT.ROLL_R)
    A.touch("DR_Cam08Pot", "CA_PotCamRoll", "鍋凸輪推滾子", .05)

    # 眼螺栓：前端銷在鍋套下方，桿穿過鍋桿下端的眼；彈簧在眼與螺帽之間
    beta = lambda t: K.ang(K.rot(en, POT.lever(t), lp), EP)
    b1 = beta(0)
    ee = lambda m: tilt(m.rot("x", b1 - K.ang(en, EP), (0, *EP)))
    sq = POT.SQUEEZE
    face = L - .40                                                  # 鎖緊時彈簧後端
    seat = face - 2.35 + sq
    back = L + .40 + sq
    bolt = g.union(g.cut(g.cyl((xm - .34, *EP), (xm + .34, *EP), .48), xhole(EP, -6, -2, .252, 28)), g.cyl(ax(.42), ax(L + 1.55), .25, 28, ch=.03))
    bo = A.add("CA_PotEyebolt", ee(bolt), tp((xm, *EP)), R0, ja, bevel=0)
    A.drive(bo, "rx", "cam", lambda t: beta(t) - b1, KP)
    A.turn(bo, XAX)
    # 前面：鎖緊螺帽 E-430（1/2-12×11/16，厚 3/16）、短螺帽 F-3515、墊圈 F-26；後面：長螺帽 F-25，凸緣朝鍋桿的眼（C52 p.98–99、163）
    ew = ee(g.Mesh([ax(0), ax(1)], [])).v
    ew = ew[1] - ew[0]                                              # 眼螺栓軸的世界方向（往後）
    bore = g.hole(ax(0), ax(L + 2), .254, 40)
    on = lambda s, h, w: g.cut(g.nut_ring(ax(s), un, .249, h, w / 2), g.hole(ax(0), ax(L + 2), .254, 40))
    for part, m, s in (("CA_PotEyeboltLockNut", on(seat - .515, .1875, .6875), seat - .5), ("CA_PotEyeboltNut", on(seat - .325, .26, .80), seat - .3),
                       ("CA_PotSpringWasher", g.cut(g.cyl(ax(seat - .0635), ax(seat), .62, 36), bore), seat - .03),
                       ("CA_PotEyeboltNutLong", g.cut(g.union(g.nut_ring(ax(back + .04), un, .249, .40, .40), g.cyl(ax(back + .014), ax(back + .06), .62, 36)), bore), back + .2)):
        A.out(A.add(part, ee(m), tuple(ee(g.Mesh([ax(s)], [])).v[0]), R0, bo, bevel=0), ew)
    A.pin("CA_PotEyeboltPin", .5, tp((xm - .73, *EP)), tp((xm + .73, *EP)), through=[], parent=ja)
    m0 = ee(g.Mesh([ax(seat)], [])).v[0]
    A.spring("CA_PotLeverSpring", bo, m0, it, fp(ax(face - .026)), 1.3125 - .25, .25, 5.5, {"cam": KP}, ends="closed")

    # 平衡彈簧 F-361：在鍋桿下端的眼底下往上頂（EP31 Fig. 2 #9；LMP「pull the vertical balancing spring out from under the pot lever」），
    # 上端是馬鞍形的蓋 F-362，抱住眼的下半圓；下端套在跨井的座 F-1820 的扁柱上
    _, ey, ez = fp((xm, *en))
    zc = ez - .757                                                  # 蓋的圓盤頂面：讓開前面的鍋桿彈簧
    zt = zc - .17
    zs = _spring_base(A, xm, ey)
    cap = g.union(g.cyl((xm, ey, zt - .05), (xm, ey, zc), .60, 48, ch=.02), g.box(xm - .50, xm + .50, ey - .36, ey + .36, zc - .05, ez - .46), g.cyl((xm, ey, zt - .25), (xm, ey, zt), .40, 36, ch=.05))
    # 蓋的下緣：前端碰彈簧末圈的最高點，後半往上斜，讓彈簧相對蓋前後傾
    rel = g.ex("x", [(ey - .9, zt + .021), (ey, zt - .034), (ey + .9, zt + .068), (ey + .9, zt - .3), (ey - .9, zt - .3)], xm - .9, xm + .9)
    cap = g.cut(cap, free(g.cyl(ax(L - 1.2), ax(L + 1.2), .662, 72)), g.cut(rel, g.cyl((xm, ey, zt - 1), (xm, ey, zt + 1), .40, 36)))
    A.add("CA_PotBalanceCap", cap, (xm, ey, zc), parent=it, bevel=0)
    A.spring("CA_PotBalanceSpring", "CA_PotSpringBase", (xm, ey, zs), "CA_PotBalanceCap", (xm, ey, zt), 1.25 - .125, .125, 12, {"cam": KP}, ends="closed")
    A.touch("CA_PotBalanceSpring", "CA_PotBalanceCap", "平衡彈簧往上頂住蓋")

    # 回位凸輪片與鍋桿上的小板：只在鍋沒有自己退回時才拉（LMP p.155）
    # 小板的圓柱凸起在滾子軸線上：這裡離凸輪軸最近，鉤片整個迴轉都碰得到它，又不碰泵桿軸
    xg = P.CAM_X[9][0]                                              # 大齒輪左面
    A.add("CA_PotReturnShoe", g.union(xcyl(q[1:], XROLL[1] - .008, xg - .13, .25, n=28), xcyl(q[1:], xg - .14, xg - .02, .20, n=28)), q, R0, it, bevel=0)
    inner, outer = [], []
    for t in np.arange(186, 236, 1.0):
        lug = max(max(0.0, 1 - ((t - q) / 4.5) ** 2) for q in RET_AT) ** .5     # 兩個螺絲凸耳
        for lst, e in ((inner, .27), (outer, .60 + .38 * lug if lug else .43)):
            r, a = _ret(t, e)
            lst.append((r * math.cos(a) + AY, r * math.sin(a) + AZ))
    hook = g.ex("x", g.ccw(inner + outer[::-1]), xg - .13, xg - .001)
    A.add("DR_PotReturnCam", hook, (xg, AY, AZ), parent="DR_Cam09MoldGear", bevel=0)


# ── 泵托架（EP31 #32，鎖在立柱背面）與它的支撐托架（#31，鎖在拱架左腳外側）──────
PP, US, MP = K.PUMP.PIVOT, K.MS.SHAFT, K.MS.PIVOT       # 下軸：泵桿；上軸：手柄 BB-249；鉸銷 BB-250：鑄模凸輪桿掛在手柄下方
SP = K.MS.STOP_PIN
# 泵托架 A-735（C52 p.102 單件照、LMP Fig. 1-13、EP31 Figs. 1、2、實機左側照；推導見 research/notes/15）：
# 左、右兩片端壁都承住兩支軸，上面一片往前伸的殼板、後面一片橫板，中間的窗讓手柄擺動；右端壁往前延伸成法向為 X 的安裝座，鎖在立柱左後緣
BR_L, BR_R = (-5.20, -4.40), (1.30, 2.20)       # 左、右端壁軸轂的端面
BR_X = 2.30                             # 安裝座與立柱的接合面（＝立柱左面）
BR_BOLT = ((-.45, .72, 43.31, 3.625, .80), (1.15, 1.25, 35.20, 2.25, .72))      # 上、下螺栓：承面 X、軸線 Y、Z、長、凸台半徑。上螺栓坐在往左伸出的長凸台上（Fig. 2），下螺栓的 Y、Z 只有單件照，C
BR_PIN = ((1.60, 42.10), (2.10, 35.40))         # 定位銷 Y, Z；下面那支 C
# 殼板頂面：右緣照 LMP Fig. 1-13（與 Fig. 1、2 的螺栓、孔相符）；其餘由單件照、實機左側照、Fig. 2 三張照片交會（彼此差 .1–.6 吋）B
SH_R = [(-1.09, 43.70), (-.50, 44.08), (.60, 44.13), (1.16, 44.08), (5.24, 42.78), (5.94, 42.52), (6.64, 42.14)]
SH_L = [(-1.09, 41.7), (1.0, 41.85), (1.8, 41.95), (2.85, 42.05), (3.4, 42.12), (4.3, 42.28), (5.2, 42.25), (6.15, 42.0)]
SH_F = [(-5.12, 4.35), (-4.2, 4.42), (-3.7, 4.40), (-3.3, 3.9), (-2.9, 3.4), (-2.45, 2.85), (-1.9, 1.95), (-1.25, 1.55), (-.51, 1.55), (-.45, 0), (0, -.6), (.3, -1.0), (2.1, -1.09)]
#      殼板前緣（X → Y）：左端在上軸轂正上方，斜往右前方拉到上螺栓凸台的左後方，讓開螺栓頭
SH_B = [(-5.12, 5.65), (-4.6, 6.05), (-4.1, 6.15)]      # 殼板後緣（窗的前緣，X → Y）
SH_ARC = [(5.94, 42.52), (6.64, 42.14), (7.02, 41.82), (7.40, 41.47), (7.79, 41.09), (8.14, 40.55), (8.39, 40.04), (8.61, 39.46), (8.74, 38.83)]      # 窗右側的肩：殼板沿弧線接到後橫板
SH_SX = [(5.94, .25), (6.64, .75), (7.25, 1.0), (7.8, 1.0), (8.3, .8), (8.74, .3)]      # 肩的左緣（Y → X）
SUP_X = FR.LEG_XO[0] - .05              # 支撐托架與拱架的接合面
SPR_L = 12.65                           # 泵彈簧 B-911 裝上時兩鉤間距（自由長約 11.8：全長 12 1/4 減兩端線徑）
XSPR, YSPR = 4.45, -3.20                # 泵彈簧上端（立柱內）：讓開推出片導座、傳送軸、移轉彈簧
HOOK = (4.25, -6.15, 8.80)             # 調整手把螺帽的承面（托架下耳底面中心）：EP31 Fig. 5 #9 讀得 X 4.2–4.3、沿視線 Z = 8.76 − .24·(Y + 6)；Y 由筒壁與托架厚度推得 C


def _bracket_shell():
    """泵托架的殼板：沿 X 一圈圈放樣。左緣低、右緣高；窗右側沿弧線接到後橫板。"""
    mix = lambda x: min(1.0, max(0.0, (x + 4.6) / 5.9))
    zl, zr = (lambda y: np.interp(y, *np.transpose(SH_L))), (lambda y: np.interp(y, *np.transpose(SH_R)))
    side = lambda x: .80 * (1 - math.sqrt(1 - min(1.0, max(0.0, (x - 1.2) / .90)) ** 2))       # 右緣的大圓角
    left = lambda x: .50 * (1 - math.sqrt(1 - min(1.0, max(0.0, (-4.35 - x) / .80)) ** 2))      # 左緣的圓角
    xe = [1.2, 1.45, 1.65, 1.8, 1.92, 2.0, 2.06]

    def ring(x, n=26):
        y = np.linspace(np.interp(x, *np.transpose(SH_B)), np.interp(x, *np.transpose(SH_F)), n)
        # 安裝座那一段是平的，直接接到接合面；大圓角只在它後面
        p = np.stack([y, [zl(q) + (zr(q) - zl(q)) * mix(x) - left(x) - side(x) * min(1.0, max(0.0, (q - 2.3) / .8)) for q in y]], 1)
        d = np.gradient(p, axis=0)
        m = np.stack([-d[:, 1], d[:, 0]], 1) / np.linalg.norm(d, axis=1)[:, None]       # 往下的法向（路徑由後往前）
        t = .42 + .30 * np.clip(1.4 - (y - y[-1]) / .5, 0, 1) * min(1.0, max(0.0, (.2 - x) / 1.0))         # 斜前緣往下加深成唇邊（Fig. 2、實機左側照）
        return [(x, *q) for q in np.concatenate([p, (p + m * t[:, None])[::-1]])]
    a = g.loft([ring(x) for x in [-5.12, -5.05, -4.92, -4.7, -4.35, -4.0, -3.7, -3.5, -3.3, -3.1, -2.9, -2.67, -2.45, -2.17, -1.9, -1.58, -1.25, -.9, -.51, -.45, -.2, 0, .3, .8, *xe]])
    arc = np.array(SH_ARC)
    d = np.gradient(arc, axis=0)
    nor = np.stack([-d[:, 1], d[:, 0]], 1) / np.linalg.norm(d, axis=1)[:, None]         # 往外的法向（路徑由前往後）
    rings = []
    for i, (p, m) in enumerate(zip(arc, nor)):
        s = i / (len(arc) - 1)
        xa = np.interp(p[0], *np.transpose(SH_SX))
        xs = [*np.linspace(xa, xe[0], 4, endpoint=False), *xe[:-1], 2.07]
        e = [(1 - mix(x)) * .50 * (1 - s) + side(x) + .004 for x in xs]
        rings.append([(x, *(p - m * q)) for x, q in zip(xs, e)] + [(x, *(p - m * (q + .46))) for x, q in zip(xs[::-1], e[::-1])])
    return a, g.loft(rings)


def _brackets(A):
    c = "FR_Column"
    lw = g.fillet(g.ccw([(4.45, 41.80), (4.00, 41.45), (3.80, 41.0), (3.78, 40.05), (4.10, 39.25), (4.73, 39.05), (5.30, 39.13), (5.68, 38.89), (5.78, 38.50),
                         (5.70, 37.90), (6.10, 37.20), (6.66, 37.02), (7.10, 37.25), (7.56, 37.95), (7.62, 39.05), (7.25, 39.75), (7.02, 40.20), (7.30, 40.85), (6.90, 41.12),
                         (6.40, 41.0), (5.85, 41.32), (5.35, 41.65), (4.95, 41.80)]), .10)
    rw = g.fillet(g.ccw([(8.26, 38.05), (8.20, 38.80), (8.05, 39.35), (7.80, 39.82), (7.28, 40.68), (6.78, 41.18), (6.28, 41.60), (5.00, 42.18), (2.20, 43.08), (2.20, 38.36),
                         (5.40, 38.36), (5.86, 37.60), (6.66, 37.16), (7.40, 37.48), (7.90, 37.96)]), .20)
    fl = g.fillet(g.ccw([(2.54, 43.55), (1.16, 44.02), (.60, 44.08), (-.50, 44.03), (-1.07, 43.68), (-1.07, 43.00), (-.72, 40.42), (-.40, 40.20), (-.28, 39.20), (0, 35.20), (.05, 34.32),
                         (2.30, 34.10), (2.47, 34.35), (2.52, 36.30), (2.58, 38.60)]), .14)
    x0, x1 = BR_R
    sec = [(8.50, 37.98), (8.80, 38.25), (8.74, 38.83), (8.61, 39.46), (8.12, 39.46), (8.08, 38.70), (8.08, 37.98)]
    (xu, yu, zu, _, ru), (xl, yl, zl, _, rl) = BR_BOLT
    b = A.add("CA_PumpBracket", [
        *_bracket_shell(),
        g.ex("x", lw, BR_L[0] + .07, BR_L[1] - .10), xcyl(US, BR_L[0] - .06, BR_L[1] + .06, 1.02), xcyl(PP, BR_L[0] - .055, BR_L[1] + .055, .98), xcyl(SP, BR_L[0] - .05, BR_L[1] + .05, .42),
        g.ex("x", rw, x0 + .01, x1 - .16), xcyl(US, .22 - .06, x1 + .06, .90), xcyl(PP, .75 - .06, x1 + .055, .90),
        # 後橫板：左端斜往前接到左端壁的後緣（C52 p.102）
        g.loft([[(x, y + d, z) for y, z in sec] for x, d in ((-5.08, -1.14), (-4.20, 0), (1.92, 0))]),
        # 安裝座：右端壁往前、往下延伸；兩個深窩之間隔一條肋
        g.ex("x", fl, x0 + .004, BR_X + .06), xcyl((yu, zu), xu - .06, 2.0, ru), xcyl((yl, zl), xl - .06, 2.0, rl)],
        (BR_X, .72, 40.0),
        minus=[g.ex("x", g.fillet(g.ccw([(2.05, 40.85), (-.35, 42.0), (-.42, 40.62), (.30, 39.45), (.30, 39.0), (2.05, 39.0)]), .22), 1.76, 2.7),
               g.ex("x", g.fillet(g.ccw([(2.10, 38.45), (.32, 38.45), (.36, 36.42), (2.10, 36.42)]), .28), 1.76, 2.7),
               xhole((2.88, 40.58), .9, 2.5, .35, 32)],                                 # 右端壁上另有一個約 .7 吋的孔（LMP Fig. 1-13、Fig. 2），用途未查到
        cast=dict(fillet=.20, round_=.09, voxel=.075))
    A.cut(b, g.box(BR_X, BR_X + .5, -2, 2.62, 33.5, 45.0), g.box(.9, 1.70, -1.2, .02, 33.5, 39.24),           # 接合面；安裝座前緣左側讓開泵停止短桿的柱
          *[xhole(q, BR_L[0] - .2, BR_L[1] + .2, .502, 36) for q in (US, PP)], xhole(US, 0, x1 + .2, .502, 36), xhole(PP, .5, x1 + .2, .502, 36), xhole(SP, BR_L[0] - .2, BR_L[1] + .2, .252, 28),
          *[xcyl(q, a, d, r) for q, r in ((US, 1.12), (PP, 1.08), (SP, .52)) for a, d in ((BR_L[0] - .4, BR_L[0]), (BR_L[1], BR_L[1] + .25))],
          xcyl(US, .02, .22, 1.02), xcyl(PP, .5, .75, 1.02), *[xcyl(q, x1, x1 + .4, 1.0) for q in (US, PP)],
          g.box(xu - .6, xu, yu - 1.9, yu + ru + .01, zu - 1.0, zu + 1.2), xcyl((yl, zl), xl - .4, xl, rl + .1))
    # 立柱左壁往後長出的座（Fig. 1：立柱左後緣一條加工亮邊）、牙孔凸台；兩支 3/4 吋螺栓、兩支 3/8 吋定位銷（EP5 步驟 18）
    A.fuse(c, g.ex("x", g.fillet(g.ccw([(-.02, 34.05), (2.50, 34.05), (2.55, 44.25), (-.02, 44.25)]), .015), BR_X - .05, 3.15),
           *[xcyl((y, z), 2.5, xb + L + .30, .72) for xb, y, z, L, _ in BR_BOLT])
    A.cut(c, g.box(BR_X - .5, BR_X, -1.2, 2.8, 39.0, 44.5), g.box(BR_X - .5, BR_X, -.02, 2.8, 33.6, 34.2), g.box(BR_X - .5, BR_X, -.45, 2.8, 34.2, 39.0))
    for xb, y, z, L, _ in BR_BOLT:
        A.screw("CA_PumpBracketBolt", .75, L, (xb, y, z), XAX, "hex", through=[b], into=c, parent=b, hh=.48, spot=.7)
    for y, z in BR_PIN:
        A.pin("CA_PumpBracketPin", .375, (x0 - .02, y, z), (x0 + 1.98, y, z), parent=b)
        for it in (b, c):
            A.cut(it, xhole((y, z), x0 - .4, x0 + 2.03, .188, 20))

    # 支撐托架 A-970：貼在拱架左腿外板上的方板，2×2 螺栓各有凸起的座面；板往後下方延伸，承住兩支軸的長轂；
    # 斜肋由板頂斜下到上軸轂、往左漸高（C52 p.102 單件照；EP31 Figs. 1、7）。單件照的板寬約 5.3 吋、螺栓在上軸後方也有一排，
    # 但模型的拱架左腿（Fig. 10）只到 Y 4.15，板寬照左腿收成 3.7 吋 C
    s0, s1 = SUP_X - .66, SUP_X
    lip = FR.FOOT_RIB["lip"][1]             # 腿外板後緣
    p0, p1, zs0, zs1 = CY1 + .16, lip - .05, 41.30, 47.30
    ra, rb = np.array((3.25, zs1 - .30)), np.array(US)
    rl_ = float(np.hypot(*(rb - ra)))
    ru = np.array((0, *(rb - ra))) / rl_
    hu, hl = 2.34, (4.35, 7.65)             # 上轂左端面；下轂兩端面
    rib = g.extrude(g.ccw([(0, -.3), (rl_, -.3), (rl_, s0 - hu - .12), (rl_ - .95, s0 - hu - .12), (0, .20)]), -.17, .17).xf(np.stack([ru, (-1, 0, 0), np.cross(ru, (-1, 0, 0))], 1), (s0, *ra))
    bolts = [(y, z) for y in (p0 + .69, p1 - .60) for z in (zs1 - .75, zs0 + 1.15)]
    s = A.add("CA_PumpBracketSupport", [
        g.ex("x", g.fillet(g.ccw([(p0, zs0), (p0, zs1), (p1, zs1), (p1, 43.1), (5.55, 41.3), (5.85, 40.0), (7.35, 38.7), (7.55, 37.8), (6.9, 37.12), (6.0, 37.35), (3.9, 39.4), (1.6, zs0 - .10)]), .30), s0, s1 + .06),
        xcyl(US, hu - .06, s1 + .05, .88), xcyl(PP, hl[0] - .06, hl[1] + .06, .86), rib,
        g.ex("x", g.thick([(1.35, 41.75), (US[0] - .3, US[1] + .1)], .30), 4.55, s0 + .1), g.ex("x", g.thick([PP, (5.35, 40.0)], .28), hl[0] + .15, s0 + .1),      # 轂與板之間的小肋
        *[xcyl(q, s0 - .18, s0 + .1, .56) for q in bolts]],
        (SUP_X, (p0 + p1) / 2, (zs0 + zs1) / 2), cast=dict(fillet=.18, round_=.08, voxel=.075))
    A.cut(s, g.box(s1, s1 + .5, p0 - 1, US[0] + .80, US[1] - .2, zs1 + 1.2), xhole(US, hu - 1, s1 + .5, .502, 36), xhole(PP, hl[0] - 1, hl[1] + .5, .502, 36),
          xcyl(US, hu - .4, hu, 1.0), xcyl(PP, hl[0] - .4, hl[0], 1.0), xcyl(PP, hl[1], hl[1] + .4, 1.0))
    A.pad("FR_Arch", (SUP_X, (p0 + p1) / 2, (zs0 + zs1) / 2), (-1, 0, 0), (p1 - p0, zs1 - zs0), .30, sides=(0, 1, 0))
    for q in bolts:                         # BB-122 5/8-11×1 3/4（C52 p.103）
        A.fuse("FR_Arch", xcyl(q, SUP_X + .2, SUP_X + 1.30, .58))      # 腿外板只有 .55 吋厚，牙孔處背後加凸台
        A.screw("CA_PumpSupportBolt", .625, 1.75, (s0 - .13, *q), XAX, "hex", through=[s], into="FR_Arch", parent=s, hh=.40, hd=.9375, spot=.6)

    # 上軸 B-912（13 9/16）：左端露出 .6，止付螺絲 A-132 鎖在左端壁
    A.add("CA_MoldCamLeverShaft", xcyl(US, BR_L[0] - .60, BR_L[0] - .60 + 13.5625, .5, n=36, ch=.03), (-1, *US), parent=b, bevel=0)
    _handle(A, b)


HD_X = (-4.35, .15)                     # 手柄長轂的兩端面
HD_G = -3.70                            # 握柄的 X


def _handle(A, b):
    """鑄模凸輪桿手柄 BB-249：長轂套在上軸上，兩端的耳往前下方夾住鉸銷 BB-250；平常擱在定位銷 BB-146 上。

    拉出定位銷、把手柄壓下，鉸銷升到與上軸同高，模滑座就能連桿一起往前拉（LMP p.139、Fig. 7-12）。
    """
    h = math.radians(K.MS.HANDLE)
    u, v = np.array((0, math.cos(h), math.sin(h))), np.array((0, -math.sin(h), math.cos(h)))
    x0, x1 = HD_X
    o = np.array((HD_G, *US))
    q = lambda s, t: tuple((o + u * s + v * t)[1:])
    ear = g.hull_circles([(*US, .925), (*MP, .64)])
    it = A.add("CA_MoldCamLeverHandle", [
        xcyl(US, x0 + .01, x1 - .01, .93, n=56), g.ex("x", ear, x0, x0 + .38), g.ex("x", ear, x1 - .38, x1),
        *[g.ex("x", g.ccw([q(.4, -.40), q(e, -.40), q(e, .40), q(.4, .40)]), x0 + a, x0 + d) for a, d, e in ((.06, .72, 1.18), (.60, 1.30, 1.05))],      # 柄根的方塊
        g.turned(o + u * .5, u, [(0, .42), (.45, .38), (.90, .30), (1.20, .275), (2.30, .275), (2.75, .32), (3.55, .46), (4.25, .52), (4.75, .46), (5.05, .30), (5.14, .12)], 32)],
        (-2, *US), parent="CA_MoldCamLeverShaft", cast=dict(fillet=.12, round_=.06, voxel=.055), handle=1)
    A.cut(it, xhole(US, x0 - 1, x1 + 1, .502, 36), xhole(MP, x0 - 1, x1 + 1, .3145, 28), g.box(x0 - .5, x0, 1.5, 7, 37, 43), g.box(x1, x1 + .5, 1.5, 7, 37, 43),
          g.box(x0 + .38, x1 - .38, 2.2, 3.80, 38.4, 39.99))                    # 兩耳之間銑平，放凸輪桿的套管
    A.pin("CA_MoldCamHingePin", .625, (x0 - .02, *MP), (x1 + .02, *MP), parent=it)
    _setscrew(A, .25, .4375, (x0 + .19, *MP), .3125, np.array((0, *np.subtract(MP, US))) / math.dist(MP, US), it)
    # 定位銷：穿過左端壁的小凸台，手柄擱在內端；外端有球頭，往左拉出（球心 X −6.2：實機左側照）
    A.out(A.add("CA_MoldCamStopPin", g.turned((HD_G + .40, *SP), (-1, 0, 0), [(0, .235), (.03, .25), (2.35, .25), (2.37, .20), (2.62, .20), (2.64, .13), (2.72, .13), (2.76, .10), (2.80, .145),
                                                                              (2.88, .165), (2.96, .145), (3.02, .07)], 28), (BR_L[0], *SP), parent=b, bevel=0, handle=1), (-1, 0, 0))
    A.touch("CA_MoldCamLeverHandle", "CA_MoldCamStopPin", "手柄擱在定位銷上", .05)


# ── 泵桿、柱塞、泵彈簧 ───────────────────────────────────────
LATCH_X = (DV.LATCH_CAM_X[0] - .063, DV.LATCH_CAM_X[0] + .034, P.CAM_X[8][0] - .030)    # 扣件 BB-210：轂左面、尖端左面、右面。尖端走泵凸輪右面與鍋凸輪輪緣左面之間的縫
LATCH_R = DV.LATCH_CAM_R + .012         # 扣件扳下、滾子在凸輪高處時，尖角離凸輪軸的距離（B-898 上緣再高 .012）


LATCH_PV = (K.PUMP.ROLL[0] + .35, K.PUMP.ROLL[1] + 1.72)        # 扣件樞軸（滾子臂右面、滾子上方）
LATCH_TIP = (2.12, .16)                 # 尖角在扣件上的位置：沿桿、橫向
PUMP_HUB = (-4.33, -.45)                # 泵桿長轂的兩端面：C52 p.100 照片約長 3.9


def latch_outline(a0, e=0.0):
    """泵桿扣件凸輪 B-898（10 的 latch_cam）上半的輪廓 (Y, Z)：a0 為後緣的世界方位（度），e 為外擴的間隙。前緣上角斜切。"""
    r = DV.LATCH_CAM_R
    a1 = a0 + math.degrees(DV.LATCH_CAM_W / r)
    ab, s = a1 - math.degrees(DV.LATCH_CAM_BEVEL / r), math.degrees(e / r)
    pt = [(r + e, a) for a in np.linspace(a0 - s, ab, 40)] + [(r - .35 + e, a1 + s), (5.0, a1 + s)] + [(5.0, a) for a in np.linspace(a1, a0 - s, 12)]
    return np.array([(AY + q * math.cos(math.radians(a)), AZ + q * math.sin(math.radians(a))) for q, a in pt])


def _latch_down():
    """扳下時桿的方位（弧度）：尖角落在離凸輪軸 LATCH_R 處。"""
    ax, rc = np.array(K.AX) - LATCH_PV, math.hypot(*LATCH_TIP)
    return math.atan2(ax[1], ax[0]) - math.acos((ax @ ax + rc ** 2 - LATCH_R ** 2) / (2 * math.hypot(*ax) * rc)) - math.atan2(LATCH_TIP[1], LATCH_TIP[0])


def latch(t, down=True):
    """快速落下扣件的姿態覆寫值 {物件: {通道: 值}}（情境檢查用，可傳給 A.fk／collide 的 over）。

    down＝False：停放（空的覆寫）。down＝True：扣件扳下；t 為凸輪角，B-898 在扣件下面時泵桿、柱塞桿、柱塞都停在被撐住的位置。
    """
    if not down:
        return {}
    qd, M = _latch_down(), K.PUMP
    e = np.subtract(PP, LATCH_PV)
    o = {"CA_PumpLeverLatch": {"rx": K.wrap(math.degrees(qd - math.atan2(e[1], e[0])))}}
    d, f = np.array((math.cos(qd), math.sin(qd))), np.array((-math.sin(qd), math.cos(qd)))
    end = np.concatenate([np.linspace(a, b, 400) for a, b in ((LATCH_TIP, (2.12, -.02)), ((2.12, -.02), (1.72, -.26)))])      # 扣件前端的輪廓（沿桿、橫向）
    end = np.array(LATCH_PV) + end[:, :1] * d + end[:, 1:] * f
    face = latch_outline(DV.LATCH_CAM_AZ - DV.LATCH_CAM_T + t)

    def held(a):
        """泵桿轉到 a 時扣件前端會不會進到 B-898 裡。"""
        s, c = math.sin(math.radians(a)), math.cos(math.radians(a))
        return bool(_inside((end - PP) @ np.array(((c, s), (-s, c))) + PP, face).any())
    lv = M.lever(t)
    if not held(lv):
        return o
    lo, hi = 0.0, lv
    for _ in range(40):
        m = (lo + hi) / 2
        lo, hi = (lo, m) if held(m) else (m, hi)

    def pose(a, t):
        """泵桿角 a → (柱塞下降量, 柱塞桿的方位角)；鍋的位置照 t。"""
        p = K.rot(M.PIN, a, M.PIVOT)
        c = K.rot(p, -POT.angle(t), POT.PIVOT)
        dy = c[0] - M.WELL_Y
        z = c[1] - math.sqrt(M.ROD ** 2 - dy ** 2)
        b = K.rot((M.WELL_Y, z), POT.angle(t), POT.PIVOT)
        return z - M.JOINT_Z, K.ang(b, p)
    z0, r0 = pose(M.lever(0), 0)
    z, r = pose(lo, t)
    T, q, _ = retain_swing()
    o.update({"CA_PumpLever": {"rx": lo}, "CA_Plunger": {"z": z - z0}, "CA_PlungerRod": {"rx": K.wrap(r - r0) - lo},
              "CA_PumpRetainRod": {"rx": float(np.interp(t, T, q, 0, 0)) - lo}})
    d0, dr = _plunge()                                              # 熔鉛跟著被撐住的柱塞
    o.update({"CA_MetalBath": {"key:plunge": (d0 - z) / dr}, "CA_MetalFlow": {"key:plunge": (d0 - z) / dr, "key:cast": 0.0}})
    return o


ROD_W, ROD_T = .66, .25                 # 柱塞桿 F-8359 的寬、厚：C52 p.104 以缺口到下孔的長度（模型 8.45）為比例尺，寬 30/387；厚由圖上側面估 C
SLV_W, SLV_T = .86, .42                 # 柱塞桿套管 F-6193 的外寬、外厚（同圖，寬 38/387；厚 C）


def _ztop(poly, y):
    """YZ 輪廓在 y 處的最高點。"""
    p = np.asarray(poly, float)
    q = np.roll(p, -1, 0)
    k = (p[:, 0] - y) * (q[:, 0] - y) <= 0
    p, q = p[k], q[k]
    d = np.where(np.abs(q[:, 0] - p[:, 0]) < 1e-9, 1e-9, q[:, 0] - p[:, 0])
    return float((p[:, 1] + (q[:, 1] - p[:, 1]) * (y - p[:, 0]) / d).max())


def _pump(A, cr):
    M = K.PUMP
    pn, rl = M.PIN, M.ROLL
    xl, xr = (DX - .72, DX - .40), (DX + .40, DX + .72)         # 叉的兩側
    v = np.subtract(pn, PP) / np.hypot(*np.subtract(pn, PP))
    on = lambda s: tuple(np.array(PP) + v * s)
    Lp = float(np.hypot(*np.subtract(pn, PP)))
    mid = on(Lp - 1.9)
    fork = lambda x: g.ex("x", g.thick([mid, on(Lp - .9), pn], [1.0, 1.45, 1.30]), *x)      # 叉的兩頰比臂寬，前上緣是圓弧（C52 p.100）
    # 滾子夾在兩片頰板之間（C52 p.100 B-670、B-916）。兩片都留在泵凸輪的寬度裡：再往右，滾子銷會碰到鍋凸輪 8（泵落下時）；
    # 滾子仍同時壓在凸輪本體與右半的凸輪片上，扣件與保持桿的靴走右頰板與鍋凸輪之間的縫
    rx, rb = (P.CAM_X[7][0] + .01, P.CAM_X[7][0] + .23), (LATCH_X[1] - .225, LATCH_X[1] - .025)
    h0, h1 = PUMP_HUB
    lt, qd = np.array(LATCH_PV), _latch_down()                  # 快速落下扣件的樞軸、扳下的方位：凸輪面一降，扣件就壓在 B-898 上
    dn, fr = np.array((math.cos(qd), math.sin(qd))), np.array((math.sin(qd), -math.cos(qd)))
    stop = lt + dn * .30 + fr * (.26 + .002 + .13)              # 止擋凸台：片的推力會把扣件往前推，由它擋住
    # 長轂夾在泵托架兩端壁之間；臂由轂的左端往前，過了左端壁的前緣才往左展開（C52 p.100 B-916），在手柄的耳與鉸銷下面通過，再上升到叉。
    # 滾子臂由展開處往左、往下（下軸左端在左端壁裡，臂不能直接由轂伸出）
    arm = [(4.75, 37.85), (3.20, 37.86), (2.00, 38.24), (.90, 38.95), (.05, 39.42), mid]
    side = g.bow(arm, [1.45, 1.40, 1.20, 1.02, .88, .84])
    cheek = lambda x: g.ex("x", g.bow([(4.55, 37.75), (4.74, 35.6), rl], [1.3, 1.0, .95]), *x)
    lev = [xcyl(PP, h0 - .05, h1 + .05, .83), g.ex("x", g.thick([PP, (5.6, 37.90), (4.2, 37.85)], [1.5, 1.45, 1.40]), h0 + .01, h0 + 1.15),
           g.ex("x", side, xl[0], xr[1]),
           fork(xl), fork(xr), xcyl(pn, *xl, .655), xcyl(pn, *xr, .655),
           cheek(rx), cheek(rb), g.ex("x", g.hull_circles([(4.55, 37.80, .62), (3.9, 37.85, .62)]), rx[0] + .03, xl[0] + .2),
           xcyl(lt, rx[0] + .05, LATCH_X[0] + .05, .36)]
    # 臂根右側到轂中段之間是一整片三角腹板：右緣由右臂根部直直收到叉的後面
    lev.append(g.common(g.ex("x", g.bow([(6.3, 37.90)] + arm[1:4], [1.10, 1.06, .92, .78]), xr[1] - .5, -1.5),
                        g.ex("z", g.ccw([(-4.4, 6.4), (-2.05, 6.4), (-2.45, 5.6), (-3.15, 3.5), (-3.95, 1.05), (-4.4, 1.05)]), 36, 41)))
    # 右臂：由轂的右段往右前方，從托架右端壁的缺口下面穿過，末端托在彈簧桿 B-905 的臂下面，直立圓柱靠在臂的右側（C52 p.100 B-907；
    # 位置由單件照的相機反推 ±.5，作用由位置關係推得 C）。直立耳在托架的窗裡看得到（EP31 Fig. 1），用途查不到
    rib = [(-2.3, 6.45, 37.75, .55, .55), (-1.2, 5.95, 37.65, .50, .52), (0, 5.40, 37.62, .42, .45), (1.4, 4.72, 37.62, .38, .43),
           (2.7, 3.90, 37.66, .40, .42), (3.8, 2.80, 37.78, .46, .45), (4.45, 1.80, 38.02, .50, .46)]
    c, q = np.array(rib)[:, :3], np.radians(np.arange(0, 360, 15))
    d = np.gradient(c[:, :2], axis=0)
    d /= np.linalg.norm(d, axis=1)[:, None]
    sq = lambda t: np.sign(t) * np.abs(t) ** .55                # 圓角矩形截面
    lev += [g.loft([[(p[0] - e[1] * w * sq(math.cos(a)), p[1] + e[0] * w * sq(math.cos(a)), p[2] + h * sq(math.sin(a))) for a in q] for p, e, (*_, w, h) in zip(c, d, rib)]),
            g.turned((SARM_X[1] + .27, 3.10, 37.9), (0, 0, 1), [(0, .34), (.45, .26), (.6, .25), (1.42, .25), (1.50, .19)], 28),
            g.ex("x", g.thick([(6.75, 38.3), (6.95, 39.6), (7.12, 40.55)], [.62, .46, .40], cap="flat"), -2.50, -1.95)]
    # 柱塞桿拉桿彈簧的螺絲座：臂頂的小凸台（高度推定，讓彈簧圈不碰臂面）
    ys = -.35
    zs = _ztop(side, ys)
    lev.append(g.cyl((DX, ys, zs - .3), (DX, ys, zs + .24), .22, 24))
    it = A.add("CA_PumpLever", lev, (-5, *PP), parent="CA_PumpBracket", cast=dict(fillet=.18, round_=.07, voxel=.075))
    A.cut(it, g.ex("x", _sarm(.0006), SARM_X[0] - .25, SARM_X[1] + .012))         # 托面與彈簧桿的下緣相配
    A.cut(it, xhole(PP, -7, 1, .502, 36), xhole(pn, -6, -3, .252, 28), g.box(xl[1], xr[0], pn[0] - 1.2, pn[0] + 1.3, pn[1] - 1.5, pn[1] + 1.2),
          g.box(rx[1], rb[0], rl[0] - 1.12, rl[0] + 1.12, rl[1] - 1.12, rl[1] + 1.12), g.box(rb[1], rb[1] + 1.2, 3.35, 5.4, 32.5, 36.6),
          g.box(xr[1], xr[1] + .4, pn[0] - 1, .60, 38, 42), xcyl(PP, h0 - .4, h0, .97), xcyl(PP, h1, h1 + .4, .97),
          xcyl((AY, AZ), P.CAM_X[9][0] - .16, P.CAM_X[9][0] + .02, 8.55, n=160))       # 長轂下緣讓開鍋回程凸輪 DR_PotReturnCam（輪緣 8.50）
    A.drive(it, "rx", "cam", M.lever, KP)
    A.turn(it, XAX)
    r = A.add("CA_PumpCamRoll", g.cut(xcyl(rl, rx[1] + .02, rb[0] - .02, M.ROLL_R, ch=.03), xhole(rl, -7, -3, .252, 28)), (-5, *rl), None, it, bevel=0)
    A.drive(r, "rx", "cam", lambda t: K.spin(7, t), SPIN)
    A.turn(r, XAX)
    A.pin("CA_PumpCamRollPin", .5, (rx[0] + .01, *rl), (rb[1] - .01, *rl), through=[it], parent=it, fit=.001)
    # 快速落下扣件（BB-210、有肩螺絲 BB-211）：只在鑄大字時往下扳，平時往上收在滾子臂旁（General Maintenance III p.26）
    e = (np.array(PP) - lt) / np.linalg.norm(np.array(PP) - lt)
    f = np.array((-e[1], e[0]))
    bar = [lt - f * .26 + e * .1, lt - f * .26 + e * 1.72, lt - f * .02 + e * 2.12, lt + f * .16 + e * 2.12, lt + f * .26 + e * 1.95, lt + f * .26 + e * .1]
    xs, xl_ = LATCH_X[0], LATCH_X[2]
    la = g.union(g.ex("x", g.ccw([tuple(q) for q in bar]), xs + .002, xl_), xcyl(lt, xs + .002, xl_, .26))
    # 前段左面削薄：扳下時要讓開滾子，尖端伸進泵凸輪與鍋凸輪輪緣之間的縫
    thin = [lt + e * a + f * b for a, b in ((.72, -.6), (2.6, -.6), (2.6, .6), (.72, .6))]
    la = g.cut(la, g.ex("x", g.ccw([tuple(q) for q in thin]), xs - .5, LATCH_X[1]), xhole(lt, xs - 1, xs + 1, .1885, 28))
    la = A.add("CA_PumpLeverLatch", la, ((xs + xl_) / 2, *lt), parent=it, bevel=.012, handle=1)
    ls = g.turned((xs - .4375, *lt), XAX, [(0, .11), (.04, .156), (.4375, .156), (.4375, .1875), (.7235, .1875), (.7235, .25), (.87, .25), (.89, .22)], 32)
    ls = A.add("CA_PumpLatchScrew", g.cut(ls, g.box(xs + .37, xs + 1, lt[0] - .03, lt[0] + .03, lt[1] - 1, lt[1] + 1)), (xs, *lt), parent=it, bevel=0)
    ls.props["kind"], ls.props["axis"] = "screw", (1.0, 0.0, 0.0)
    lay = [lt + e * a + f * b for a, b in ((0, -.42), (2.22, -.42), (2.22, .42), (0, .42))]          # 扣件整條貼著的車平面
    A.cut(it, g.box(xs, xs + .6, lt[0] - .6, lt[0] + .6, lt[1] - .6, lt[1] + .6), g.ex("x", g.ccw([tuple(q) for q in lay]), xs - .0015, xs + .33), xhole(lt, xs - .5, xs + .1, .158, 24))
    A.fuse(it, xcyl(stop, rx[0] + .05, LATCH_X[2] - .02, .13, n=24))
    A.cam(7, "DR_Cam07Pump", r, M.ROLL_R)
    for q in ("DR_Cam07Pump", "DR_PumpCamShoe"):
        A.touch(q, "CA_PumpCamRoll", "泵凸輪抬滾子", .05)

    # 柱塞：在井內直線運動；柱塞桿上端銷在泵桿，下端由柱塞銷帶動
    z = M.plunger(0)[0]
    jz = M.JOINT_Z + z
    R = P.PLUNGER_D / 2
    cup = g.turned((DX, WY, jz - 1.75), (0, 0, 1), [(0, R - .03), (.03, R), (.55, R), (.55, R - .05), (.63, R - .05), (.63, R), (2.07, R), (2.10, R - .03)], 64)
    cup = g.cut(cup, g.cyl((DX, WY, jz - .46), (DX, WY, jz + 1), .74, 40), xhole((WY, jz), DX - 2, DX + 2, .189, 24))
    pl = pot_add(A, "CA_Plunger", cup, (DX, WY, jz), cr, bevel=0)
    A.drive(pl, "z", "cam", lambda t: M.plunger(t)[0] - z, KP)
    A.pin("CA_PlungerPin", .375, tp((DX - .8203, WY, jz)), tp((DX + .8203, WY, jz)), parent=pl)
    a, b = np.array((DX, *pn)), np.array(tp((DX, WY, jz)))
    # 柱塞桿 F-8359（C52 p.104）：扁條，下端圓頭套柱塞銷；上段朝後的缺口咬住叉銷，再往上伸出 3.5 吋當把手（往前扳就脫開）
    a2, b2, HW, TX = np.array(pn), b[1:], ROD_W / 2, ROD_T / 2
    u = (a2 - b2) / np.linalg.norm(a2 - b2)
    n = np.array((u[1], -u[0]))                                 # 桿的後方
    c0 = a2 - n * .14                                           # 桿心在叉銷前 .14：缺口底還留 .22 的肉
    w = (c0 - b2) / np.linalg.norm(c0 - b2)
    s = np.array((w[1], -w[0]))
    top = c0 + w * 3.56
    bar = [top + s * HW, top - s * HW] + [b2 - HW * (s * math.cos(q) + w * math.sin(q)) for q in np.linspace(0, math.pi, 17)]
    hc = c0 + w * .80                                           # 彈簧方鉤穿的小孔
    notch = [a2 + u * .252, a2 + n * .9 + u * .42, a2 + n * .9 - u * .252, a2 - u * .252]
    rod = g.cut(g.ex("x", g.ccw([tuple(q) for q in bar]), DX - TX, DX + TX), xhole(tuple(pn), -7, -2, .252, 28), g.ex("x", g.ccw([tuple(q) for q in notch]), -7, -2),
                xhole(tuple(b2), -7, -2, .189, 24), xhole(tuple(hc), -7, -2, .10, 20))
    ro = A.add("CA_PlungerRod", rod, a, None, it, bevel=.015)
    A.aim(ro, pl, b, {"cam": KP})
    # 套管 F-6193：矩形管，兩面有凹面；C52 F-8360 圖上的位置在缺口下 3.0–7.25 吋，下端坐在柱塞上方
    band = lambda s0, s1, h: g.ccw([tuple(c0 - w * q + s * k * h) for q, k in ((s0, 1), (s0, -1), (s1, -1), (s1, 1))])
    sl = g.cut(g.ex("x", band(3.0, 7.25, SLV_W / 2), DX - SLV_T / 2, DX + SLV_T / 2), g.ex("x", band(2, 8, HW + .003), DX - TX - .003, DX + TX + .003),
               *[g.ex("x", band(3.35, 6.95, .28), *sorted((DX + k * (SLV_T / 2 - .035), DX + k))) for k in (-1, 1)])
    A.out(A.add("CA_PlungerRodSleeve", sl, (DX, *(c0 - w * 5)), None, ro, bevel=.012), (0, *w))         # 沿桿的軸線滑出
    A.pin("CA_PlungerRodPin", .5, (xl[0] - .04, *pn), (xr[1] - .004, *pn), parent=it)
    # 叉銷扣片 BB-34：鎖在臂右面，彈片往前蓋住叉銷的右端
    f = np.array((-v[1], v[0])) * -1                            # 垂直於臂、朝上
    sp = lambda q, h: tuple(np.array(on(q)) + f * h)
    x0 = xr[1] + .002
    ca = A.add("CA_PlungerPinCatch", g.union(g.ex("x", g.ccw([sp(Lp - 4.0, .10), sp(Lp - 2.8, .10), sp(Lp - 2.8, -.36), sp(Lp - 4.0, -.36)]), x0, x0 + .05),
                                             g.ex("x", g.ccw([sp(Lp - 2.9, .098), sp(Lp + .20, .098), sp(Lp + .20, -.098), sp(Lp - 2.9, -.098)]), x0 + .001, x0 + .048)),
               (x0, *on(Lp - 3.4)), parent=it, bevel=.008)
    for q in (Lp - 3.75, Lp - 3.05):
        A.screw("CA_Screw", .164, .25, (x0 + .05, *sp(q, -.21)), (-1, 0, 0), "round", through=[ca], into=it, parent=it)
    A.after("CA_PlungerRodPin", ca)
    # 拉桿彈簧 F-8362：眼用螺絲 F-3230 鎖在臂頂，方鉤穿過柱塞桿的小孔，把桿往後拉，缺口才不會脫開叉銷
    y1 = np.array((DX, ys, zs + .19))
    m = (lambda q: q / np.linalg.norm(q))(np.array((DX, *hc)) - (y1 + (0, 0, .03)))
    nn = np.array((0, -m[2], m[1])) * (1 if m[1] > 0 else -1)   # 眼的平面法向（朝上）
    A.cut(it, g.cyl(y1, y1 + nn * .6, .40, 28))                  # 凸台頂面車平，朝彈簧的方向
    c = y1 + nn * .029
    bed = [c + m * q + nn * h for q, h in ((.22, -.20), (1.8, -.20), (1.8, .5), (.22, .5))]
    A.cut(it, g.ex("x", g.ccw([(q[1], q[2]) for q in bed]), DX - .20, DX + 1.2))       # 凸台前緣讓出簧身；右邊開通，彈簧才能往右脫鉤
    pa, pb = c - m * (.025 + .095 + .008), np.array((DX, *hc)) - m * .07
    rs = A.spring("CA_PlungerRodSpring", it, pa, ro, pb, .32, .05, 38, {"cam": KP}, ends="hook+1.35+.28")
    sc = A.screw("CA_Screw", .19, .3125, y1 + nn * .058, -nn, "round", into=it, parent=it)
    A.after(rs, sc)
    # 右頰內面沿彈簧的淺槽（推定）：方鉤橫寬 .43，要往右 .335 才離開桿的孔
    slot = [pb + m * q + nn * h for q, h in ((.20, -.25), (-2.3, -.25), (-2.3, .30), (.20, .30))]
    A.cut(it, g.ex("x", g.ccw([(q[1], q[2]) for q in slot]), DX + .30, DX + .575))
    A.route(rs, [(.335, 0, 0), (0, 0, 1)])

    _pump_spring(A, it)
    _retain(A, it, xl, xr)


# ── 泵桿保持桿（EP31 步驟 55、Fig. 4 #2–5、Fig. 2 #6；C52 p.103 B-915）──────
# 凸輪面在高處時，桿的缺口肩坐在支撐螺絲尖上，泵桿掉不下來；B-898 的前緣推開靴，桿往前離開螺絲，泵桿才落下。
# 泵桿抬回後，小彈簧把桿往後拉回螺絲上方。位置由 EP31 Fig. 4 量得，整支往後移 .35 讓開鍋桿軸。
RR_P = (2.65, 37.98)                    # 上端樞軸（在泵桿上）：臂在這裡由手柄的耳下面通過，樞軸跟著臂心 C
RR_X = (-5.16, -4.97)                   # 桿身：夾在泵桿的槽裡，右面讓開眼螺栓
RR_FX = (LATCH_X[1], LATCH_X[2] - .01)  # 靴的折彎段：走泵、鍋兩凸輪之間的縫，與扣件同一道
RR_FOOT = (3.15, 2.48, 2.00)            # 桿腳：後緣、缺口直面、前緣的 Y
_xr = sum(RR_X) / 2
RR_PLATE = [(_xr - 1.05, .28), (_xr + .90, .28), (_xr + .90, 1.78), (_xr + .345, 2.24), (_xr + .345, 3.74), (_xr - .42, 3.74), (_xr - .55, 2.30), (_xr - 1.05, 1.60)]      # 托板外形：三個螺絲耳（C52 p.102）；右後角讓開彈簧座的柱
RR_HOLES = ((_xr - .72, .82), (_xr, 3.46), (_xr + .60, 1.20))
RR_Z = PSB_Z + .35                     # 托板頂面（托板坐在鍋平衡彈簧座 CA_PotSpringBase 上）；Fig. 2 的桿腳讀得 Z 16.7 C
RR_SHO, RR_TOE = RR_Z + .38, RR_Z - .10         # 肩、腳尖的高度
RR_SCR = (RR_FOOT[1] + .25, RR_SHO - .015)      # 支撐螺絲中心 Y、尖端 Z；「剛好自由」
RR_PIN = .105                           # 支撐螺絲 B-900 上段光桿的半徑（C52 p.102 照片，以螺紋 5/16 為比例尺）
RR_BODY = [(3.15, RR_SHO), (3.25, 21.2), (3.25, 33.0), (3.18, 33.4), (3.18, 35.8), (3.30, 36.3)] + \
    [(RR_P[0] + .68 * math.cos(q), RR_P[1] + .68 * math.sin(q)) for q in np.radians(np.arange(-5, 186, 10))] + \
    [(1.95, 36.3), (2.56, 35.6), (2.56, 33.0), (1.90, 32.5), (1.90, 21.2), (RR_FOOT[2], RR_TOE), (RR_FOOT[1], RR_TOE), (RR_FOOT[1], RR_SHO)]
RR_SHOE = [(2.05, 31.62), (3.40, 31.62), (4.45, 32.00), (5.02, 32.42), (5.30, 32.68), (5.52, 32.93), (5.555, 33.00), (5.53, 33.06), (5.44, 33.08), (3.40, 32.45), (2.05, 32.45)]


def _inside(p, poly):
    """點陣列 p 是否在多邊形內（奇偶法）。"""
    p, a = np.asarray(p, float), np.asarray(poly, float)
    b, r = np.roll(a, -1, 0), np.zeros(len(p), bool)
    for (x0, y0), (x1, y1) in zip(a, b):
        if y0 != y1:
            r ^= ((y0 > p[:, 1]) != (y1 > p[:, 1])) & (p[:, 0] < (x1 - x0) * (p[:, 1] - y0) / (y1 - y0) + x0)
    return r


def _dense(poly, d=.03):
    a = np.asarray(poly, float)
    return np.concatenate([p + (q - p) * np.linspace(0, 1, max(2, int(np.hypot(*(q - p)) / d)), endpoint=False)[:, None] for p, q in zip(a, np.roll(a, -1, 0))])


def _retain_need(t, shoe, foot, e=.004):
    """凸輪角 t 時，靴（B-898）與桿腳（螺絲）各自要求桿往前擺的最小角度（度，相對垂直的靜止位置）。"""
    lv = K.PUMP.lever(t)
    pv = np.array(K.rot(RR_P, lv, PP))
    a0 = DV.LATCH_CAM_AZ - DV.LATCH_CAM_T + t
    mv = lambda m, q: (m - RR_P) @ np.array(((math.cos(q), math.sin(q)), (-math.sin(q), math.cos(q)))) + pv
    poly = latch_outline(a0, e)
    cam = _dense(poly)
    y0, y1, zt = RR_SCR[0] - RR_PIN - 1.5 * e, RR_SCR[0] + RR_PIN + e, RR_SCR[1] + 1.5 * e
    scr = np.array([(y, zt) for y in np.linspace(y0, y1, 12)] + [(y0, z) for z in np.linspace(RR_Z, zt, 12)])
    ds, body = _dense(shoe), _dense(foot)

    def hit_cam(q):
        return bool(_inside(mv(ds, q), poly).any() or _inside(cam, mv(np.asarray(shoe, float), q)).any())

    def hit_scr(q):
        m = mv(body, q)
        return bool(((m[:, 0] > y0) & (m[:, 0] < y1) & (m[:, 1] < zt) & (m[:, 1] > RR_Z)).any() or _inside(scr, mv(np.asarray(foot, float), q)).any())
    out = []
    for f in (hit_cam, hit_scr):
        q = 0.0
        while f(math.radians(-q)) and q < 9:
            q += .1
        lo, hi = max(0.0, q - .1), q
        for _ in range(10 if q else 0):
            m = (lo + hi) / 2
            lo, hi = (m, hi) if f(math.radians(-m)) else (lo, m)
        out.append(hi)
    return out


def retain_swing(step=.5):
    """整個循環的擺角 [(t, 度)]，負＝桿腳往前。

    只由接觸決定：靴碰到 B-898 前緣才開始推開；片離開後彈簧把桿拉回，桿腳靠在支撐螺絲側面；泵桿抬高到肩過了螺絲頂，彈簧立刻把它拉回螺絲上方。
    """
    T = np.arange(110, 200.01, step)
    N = np.array([_retain_need(t, RR_SHOE, RR_BODY) for t in T])
    k = int(np.argmax(N[:, 1] > .2))                                # 桿腳第一次需要離開螺絲：那時靴一定要已經把桿推開
    assert N[k, 0] >= N[k, 1], f"泵桿開始落下（{T[k]}°）時保持桿還沒被推開：{N[k]}"
    # 節點之間是直線內插：已經推開以後，每個節點取前後一步內需要的最大角度，內插值才不會比需要的小（桿腳越過螺絲頂的瞬間在兩節點之間）
    F = np.arange(130, 200.01, .1)
    need = np.array([max(_retain_need(t, RR_SHOE, RR_BODY)) for t in F])
    q = N.max(1)
    for i in np.flatnonzero(T >= 130.5):
        q[i] = max(q[i], need[abs(F - T[i]) < step + 1e-6].max())
    return T, -q, N


def _retain(A, it, xl, xr):
    base = "CA_PotSpringBase"
    T, q, _ = retain_swing()
    x0, x1 = RR_X
    xs = np.unique(np.concatenate([KP, T]))
    # 泵桿上的槽與有肩螺絲 B-897
    A.cut(it, g.box(x0 - .03, x1 + .03, RR_P[0] - .95, RR_P[0] + 1.0, RR_P[1] - 2, RR_P[1] + 2))
    rod = A.add("CA_PumpRetainRod", g.cut(g.ex("x", g.ccw(RR_BODY), x0, x1), xhole(RR_P, x0 - 1, x1 + 1, .192, 28)), (x0, *RR_P), parent=it, bevel=.012)
    A.drive(rod, "rx", "cam", lambda t: float(np.interp(t, T, q, 0, 0)) - K.PUMP.lever(t), xs)
    A.turn(rod, XAX)
    A.cut(it, xcyl(RR_P, xl[0] - .3, xl[0], .36))        # 頭下車平
    A.screw("CA_PumpRetainRodScrew", .375, 1.375, (xl[0], *RR_P), XAX, "hex", into=it, parent=it, hh=.20, hd=.5625)
    # 靴 B-896：貼在桿右面的安裝段，往右折到凸輪之間的縫；1/4-24 螺絲 D-584 與兩支 1/8 銷 BB-134
    f0, f1 = RR_FX
    lo, hi = [p for p in RR_SHOE if p[0] <= 3.40], RR_SHOE
    shoe = g.union(g.ex("x", g.ccw(lo), x1, x1 + .19), g.ex("x", g.ccw([(2.95, 31.62), (3.40, 31.62), (3.40, 32.45), (2.95, 32.45)]), x1 + .10, f1),
                   g.ex("x", g.ccw([(3.0, 31.66)] + hi[1:-1] + [(3.0, 32.40)]), f0, f1 + .0005))
    sh = A.add("CA_PumpRetainShoe", shoe, (x1, 2.6, 32.0), parent=rod, bevel=.01)
    A.screw("CA_Screw", .25, .37, (x1 + .19, 2.52, 32.03), (-1, 0, 0), "fil", through=[sh], into=rod, parent=rod)
    for y, z in ((2.22, 32.27), (2.80, 31.79)):
        A.pin("CA_PumpRetainShoePin", .125, (x1 + .185, y, z), (x0 + .01, y, z), through=[sh, rod], parent=rod, fit=.0005)
    # 開槽托板 B-904（三個螺絲耳，C52 p.102）、襯套 B-899、支撐螺絲 B-900、鎖緊螺帽 E-2720；彈簧座在下方開窗
    xm, (ys, zt) = (x0 + x1) / 2, RR_SCR
    slot = g.box(x0 - .03, x1 + .03, .50, RR_FOOT[1] + .004, PSB_Z - 9, RR_Z + 1)
    pl = g.cut(g.ex("z", g.fillet(g.ccw(RR_PLATE), .16), PSB_Z, RR_Z), slot)
    A.cut(base, g.ex("z", g.rrect(xm - .42, .42, xm + .42, 3.18, .20), PSB_Z - 4.2, PSB_Z + .1))
    A.cut("FR_Base", g.hole((xm, ys, 12.6), (xm, ys, 16.4), .50, 40))        # 圓筒喇叭口開一個直徑 1 的通孔：支撐螺絲與螺帽由下面調
    pl = A.add("CA_PumpRetainBracket", pl, (xm, 2.2, PSB_Z), parent=base, bevel=.015)
    bu = g.turned((xm, ys, RR_Z), (0, 0, -1), [(0, .220), (RR_Z - PSB_Z + .003, .220),(RR_Z - PSB_Z + .003, .33), (.95, .33), (1.90, .24)], 32)       # Fig. 4：下段收細，穿過窗口往下
    bu = g.cut(bu, g.hole((xm, ys, 30), (xm, ys, 10), .158, 24), slot)
    A.cut(pl, g.hole((xm, ys, 30), (xm, ys, 10), .223, 32))                  # 與桿腳的槽之間留 .023 的壁
    bu = A.add("CA_PumpRetainBushing", bu, (xm, ys, RR_Z), parent=pl, bevel=0)
    zh = zt - 3.0                                                           # 頭下長約 3.0：下段 1.35 有牙，上段是細光桿（C52 p.102）
    sc = g.union(g.nut_ring((xm, ys, zh), (0, 0, -1), .1, .21, .25), g.turned((xm, ys, zh - .02), (0, 0, 1), [(0, .15625), (1.33, .15625), (1.37, RR_PIN), (3.0, RR_PIN), (3.02, RR_PIN - .015)], 24))
    sc = A.add("CA_PumpRetainSupportScrew", sc, (xm, ys, zh), parent=bu, bevel=0, kind="screw", axis=(0, 0, -1))
    A.add("CA_PumpRetainSupportNut", nut_mesh(.3125, .125, .50).move(xm, ys, RR_Z - 1.905 - .125), (xm, ys, RR_Z - 2.03), parent=sc, bevel=0)
    for x, y in RR_HOLES:                   # F-810 1/4-24×1 3/8 六角頭（C52 p.155）
        A.screw("CA_Screw", .25, 1.375, (x, y, RR_Z), (0, 0, -1), "hex", through=[pl], into=base, parent=pl, hh=.25, hd=.4375)
    # 回位彈簧 G-183：桿左面的柱 D-1031 → 彈簧座後方的眼 F-6746（EP31 步驟 55：接到 Pot Balance Spring Base），把桿往後拉
    # 彈簧夠陡（Z 分量 > .9），兩端的鉤在 YZ 面內：上端勾住柱的縮頸，下端勾住橫向的環
    xh, rn, rw, dw = x0 - .30, .045, .045, .045
    zb = PSB_TAIL
    pn, tw = np.array((xh, 3.00, 22.50)), np.array((xh, 5.20, zb + .43))          # 柱心、環頂的線中心
    w = (tw - pn) / np.linalg.norm(tw - pn)
    assert abs(w[2]) > .9, "保持桿彈簧太斜，兩端的鉤會轉到水平面"
    a, b = pn - w * (dw / 2 + rn + .008), tw + w * (dw / 2 + rw + .006)
    hx = x1 - xh - .02                      # 縮頸中心；縮頸兩側各留 .21 給彈簧圈（外徑 3/8）
    post = g.turned((x1 - .02, *pn[1:]), (-1, 0, 0), [(0, .092), (x1 - x0 - .02, .092), (x1 - x0 - .02, .125), (hx - .23, .125), (hx - .21, rn), (hx + .21, rn),
                                                     (hx + .23, .135), (hx + .32, .135), (hx + .34, .12)], 28)
    A.add("CA_PumpRetainSpringPost", g.cut(post, g.box(xh - 1, xh - .28, pn[1] - .018, pn[1] + .018, pn[2] - .3, pn[2] + .3)), pn, parent=rod, bevel=0)      # 有槽圓頭、頭下縮頸
    A.cut(rod, g.hole((x0 - 1, *pn[1:]), (x1 + 1, *pn[1:]), .0925, 24))
    c, bx, by = tw - (0, 0, .13), tw[0], tw[1]
    A.add("CA_PumpRetainSpringEye", g.union(g.rod([c + (.13 * math.cos(q), 0, .13 * math.sin(q)) for q in np.radians(np.arange(-90, 256, 15))], rw, 0, 12),
                                            g.cyl((bx, by, zb + .002), (bx, by, c[2] - .10), .055, 16), g.cyl((bx, by, zb), (bx, by, zb + .06), .13, 20),
                                            g.cyl((bx, by, zb - .40), (bx, by, zb + .01), .09, 16)), c, parent=base, bevel=0)
    A.cut(base, g.hole((bx, by, zb - .45), (bx, by, zb + .1), .092, 16))
    sp = A.spring("CA_PumpRetainSpring", rod, a, base, b, .330, dw, 66, {"cam": xs}, ends="hook")
    A.snap(sp, g.spring_unhook(a, b, .330, .88))
    A.out(sp, g.basis(b - a)[:, 0])


SARM_X = (3.70, 4.04)                   # 彈簧桿的臂所在的 X


def _sarm(d=0.):
    """彈簧桿 B-905 的 S 形臂（YZ 面內的輪廓），四周放大 d。"""
    yt, zt = YSPR, PP[1] + 1.0
    return g.thick([PP, (PP[0] - 2.3, PP[1] + .15), (PP[0] - 4.4, PP[1] + .95), (PP[0] - 6.1, PP[1] + 1.42), (PP[0] - 7.4, PP[1] + 1.32), (yt + 1.3, zt + .05), (yt, zt)],
                   [w + 2 * d for w in (1.35, 1.25, 1.1, .95, .75, .55, .44)], [0, 4, 4, 4, 3, 3, 0])


def _pump_spring(A, lev):
    """泵彈簧（EP31 Fig. 1 #30、Fig. 5 #9；C52 p.100）：彈簧桿 B-905 往前伸進立柱，B-911 垂直掛在立柱內（C52 p.100 星號：用 I-3721 螺帽的機器配 B-911），

    調整鉤桿 B-901 往下穿過立柱底、台面與圓筒喇叭口，在圓筒前面由托架 B-906 的兩個耳與手把螺帽 I-3721 拉住：
    LINE49「New handle permits easy adjustment of spring tension from front of machine」，手把要在機器前面伸手拿得到。"""
    col, base = "FR_Column", "FR_Base"
    # 下軸：與泵桿、彈簧桿固定在一起轉，右端由支撐托架承住；全長同一直徑
    sh = A.add("CA_PumpLeverShaft", xcyl(PP, BR_L[0] - .50, 7.68, .5, n=36), (-5, *PP), parent=lev, bevel=0)
    # S 形臂：片狀，經立柱後壁的窗伸進立柱；前端橫銷朝右、有鉤槽（C52 p.100 B-905 單件照：臂在彈簧左側）。立柱左後的座佔 X 2.30–3.15，臂由它右邊進去
    xa, (yt, zt) = SARM_X, (YSPR, PP[1] + 1.0)
    xh, dp = (2.55, 4.30), XSPR - xa[1] + .05
    s = g.union(xcyl(PP, *xh, .80), g.ex("x", _sarm(), *xa), xcyl(PP, sum(xh) / 2 - .36, sum(xh) / 2 + .36, .86),
                g.turned((xa[1] - .05, yt, zt), (1, 0, 0), [(0, .17), (dp - .165, .17), (dp - .14, .14), (dp + .14, .14), (dp + .165, .17), (dp + .25, .17)], 24))
    sl = A.add("CA_PumpSpringLever", g.cut(s, xhole(PP, 0, 8, .502, 36)), (xa[0], *PP), parent=sh, bevel=.03)
    A.cut(lev, g.ex("x", _sarm(.003), xa[0] - .40, xa[0] - .002))         # 泵桿右臂的頂面讓出彈簧桿往左的橫移
    A.cut(col, g.ex("y", g.rrect(3.24, zt - 1.35, XSPR + .66, zt + 1.35, .18), CY1 - 1.4, CY1 + .6))       # 立柱後壁的窗：寬到前端的橫銷也過得去，左邊留給脫鉤的橫移
    # 拆法（WT 原廠拆機表第三部分 48、53 步：先鬆彈簧，抽軸後拿桿）：往左 .38 讓橫銷離開彈簧鉤，再由窗口往後抽出，途中抬高讓轂越過凸輪 10；彈簧留在立柱裡
    A.route(sl, [(-.38, 0, 0),(0, 0, .35), (0, 2.0, .45), (0, 1, 0)])
    d_, D = .225, 1.9375 - .225                                             # C52 Table 26：外徑 1 15/16、線徑 .225、44 圈
    # 彈簧與鉤桿共一條直線，由臂端橫銷斜向圓筒前面的螺帽承面；上鉤的線材中心在銷的這個方向上
    seat = np.array(HOOK)
    w = np.array((XSPR, yt, zt)) - seat
    w /= np.linalg.norm(w)
    p1 = np.array((XSPR, yt, zt)) + w * (.14 + d_ / 2 + .011)
    ax = np.cross((0, 1.0, 0), w)
    ax /= np.linalg.norm(ax)
    # 托架順著圓筒面朝右前方轉 35°（筒面在這裡朝右 50°）：Fig. 5 的方塊右緣離鉤桿 .53、上下連續
    fw = np.array((math.sin(math.radians(35)), -math.cos(math.radians(35)), 0))
    fw -= w * float(fw @ w)
    fw /= np.linalg.norm(fw)
    tx = np.cross(w, fw)
    p0 = p1 - w * SPR_L
    at = lambda z: seat + w * (z - seat[2]) / w[2]                          # 直線上高度 z 的點
    A.cut(col, g.cyl(at(30.5), at(31.7), 1.22, 40), g.cyl(at(22.5), at(24.1), .45, 32))      # 立柱兩層環板讓開彈簧與鉤桿
    # 調整鉤桿：上端彎鉤（與彈簧鉤互相垂直），下段有牙
    r, ra = .1875, .42
    c = p0 + w * (d_ / 2 + r + .009 - ra)                                   # 彎鉤圓心
    arch = [(ra * math.cos(q), ra * math.sin(q)) for q in np.radians(np.arange(195, -1, -15))]
    low = seat - w * 1.70                                                   # Fig. 5：桿尾由手把長槽的頂端露出約半吋
    pts = [c + ax * a + w * b for a, b in arch + [(ra, -.25), (ra - .06, -.50), (.08, -.95), (0, -1.15)]] + [low]
    hk = A.add("CA_PumpSpringHook", g.rod(pts, r, 0, 20), c, parent="CA_PumpSpringNut", bevel=0)
    for q in (col, base):
        A.cut(q, g.hole(at(13.2), at(P.BASE_TOP + 1.6), .27, 28))
    # 鉤桿下端斜向前方：台面與喇叭口的孔往前拉長，立柱帶著鉤桿直直吊起時不會卡住
    A.cut(base, g.extrude(g.hull_circles([(*at(P.BASE_TOP)[:2], .27), (*low[:2], .27)]), 13.2, P.BASE_TOP + .1))
    # 立柱底板的鑄孔（推定，C）：砂心要由這裡出來；泵彈簧與鉤桿比側壁的窗都長，也只能由這裡取出。讓開 (3.95, −1.75) 的地腳螺栓
    A.cut(col, g.ex("z", g.rrect(XC + 1.05, -8.0, XC + 5.7, -2.62, .5), P.BASE_TOP - .3, P.BASE_TOP + 1.3))
    # 托架 B-906（C52 p.100）：直立的橫樑貼在圓筒前面，右側上下兩個同軸的耳套住鉤桿，中間一支螺栓穿過筒壁、螺帽在彎爪裡面；彎爪的凹口讓開螺栓尾端。
    # 局部座標 (b, a, x)：b 離開筒面、a 沿鉤桿往上、x 往右，原點在下耳底面中心。長 4.2、耳徑 1.06 由 Fig. 5 的寬度與目錄圖比例換算；轉角、爪朝上或朝下是推定（C）
    H, bk, bx, ab = 4.2, -.62, -.94, 1.85                                   # 全長、背面、橫樑中心 x、螺栓高
    q = lambda b=0., a=0., x=0.: seat + fw * b + w * a + tx * x
    prof = lambda poly, x0, x1: g.extrude(poly, -x1, -x0).xf(np.stack([fw, w, -tx], 1), seat)
    claw = g.fillet([(bk - .04, .0), (.05, .0), (.05, 3.02), (.72, 3.02), (.72, 2.56), (.95, 2.0), (.80, 1.44), (.86, 1.18), (1.05, 1.10), (1.40, 1.64), (1.60, 2.5), (1.42, 3.35),
                     (.88, 4.0), (.20, H), (bk - .04, H)], [0, .1, .06, .06, .2, .3, .1, .08, .1, .5, .7, .7, .5, .3, 0])
    A.pad(base, q(bk, 2.1, bx), fw, (1.12, H + .1), 1.3, sides=tuple(tx))
    cx, cy = BASE.PED                                                       # 座的鑄造凸塊往筒內多出來的部分，照筒內面搪平
    A.cut(base, g.common(g.revolve([(0, 8.0), (BASE.R_BORE, 8.0), (BASE.R_BORE, 11.6), (5.1, 13.0), (5.2, 13.4), (0, 13.4)], 96).move(cx, cy, 0), g.box(2.0, 5.2, -6.4, -1.8, 8.0, 13.4)))
    b = A.add("CA_PumpHookBracket", [prof(claw, bx - .49, bx + .49)] +
              [m for a0, a1 in ((-.04, .95), (H - .95, H)) for m in (g.cyl(q(0, a0), q(0, a1), .53, 40), prof([(-.45, a0 + .06), (.03, a0 + .06), (.03, a1 - .04), (-.45, a1 - .04)], -.60, 0))],
              seat, parent=base, cast=dict(fillet=.12, round_=.06, voxel=.055))
    A.cut(b, g.cyl(q(0, -.6, -.4), q(0, .0, -.4), 1.6, 48), prof([(bk - .5, -1), (bk, -1), (bk, H + 1), (bk - .5, H + 1)], -2, .3),
          g.hole(q(0, -1), q(0, H + 1), .21, 28), g.hole(q(.05, ab, bx), q(.62, ab, bx), .44, 36))                                                    # 螺帽座面銑平
    # 螺栓由筒裡往外穿：承面在筒內壁銑平處（離筒中心 R_BORE − .13）
    bs = BASE.R_BORE - .13 - float((q(0, ab, bx)[:2] - BASE.PED) @ fw[:2]) / float(np.linalg.norm(fw[:2]))
    sc = A.screw("CA_Screw", .375, 2.375, q(bs, ab, bx), fw, "hex", through=[base, b], parent=b, hh=.25, spot=.9)
    A.out(A.add("CA_PumpHookBracketNut", nut_mesh(.375, .25, .625).xf(g.basis(fw), q(.0505, ab, bx)), q(.0505, ab, bx), parent=b, bevel=0), -tx)
    A.after("CA_PumpHookBracketNut", sc)
    # 手把螺帽 I-3721：頂端圓柱有牙，下接長環當手把；比例照 Fig. 5（全長 4.8、環寬 1.15、槽 3.1×.78），槽面朝前
    B = np.stack([ax, np.cross(-w, ax), -w], 1)                             # 局部 z 沿桿往下、x 為環寬
    loop = lambda *cs, t: g.extrude(g.hull_circles(cs), -t, t, ch=min(.06, t / 3)).xf(np.stack([ax, -w, np.cross(ax, -w)], 1), seat)
    nut = g.cut(g.union(g.turned(q(0, -.0005), -w, [(0, .44), (.04, .475), (.27, .475), (.33, .42), (1.22, .42), (1.36, .30)], 40), loop((0, 1.32, .47), (0, 4.24, .575), t=.24)),
                g.extrude(g.hull_circles([(0, 1.57, .39), (0, 3.91, .39)]), -1, 1).xf(np.stack([ax, -w, np.cross(ax, -w)], 1), seat), g.hole(seat + w, seat - w * 1.9, r + .001, 24))
    A.out(A.add("CA_PumpSpringNut", nut, seat, B, parent=b, bevel=0), -w)           # 螺帽、托架都沿鉤桿往下退出
    A.out(b, -w)
    sp = A.spring("CA_PumpSpring", sl, p1, hk, p0, D, d_, 44, {"cam": KP}, ends="hook")
    A.snap(sp, g.spring_unhook(p1, p0, D, .90))
    # 側壁的窗都比彈簧、鉤桿短：立柱吊離底座後，移到環板中央的開口，再由底板鑄孔往下拿
    A.route(hk, [tuple(-w * .6), (1.7, -2.3, 0), (0, 0, -1)])
    A.route(sp, [(0, 0, -.9), (1.4, -2.2, 0), (0, 0, -1)])       # 先往下，撥開的鉤圈離開彈簧桿的橫銷再橫移
    A.touch("CA_PumpSpring", "CA_PumpSpringHook", "彈簧下端的鉤掛在調整鉤桿上")
    # 固定螺絲：泵桿（BB-244）與彈簧桿（A-56）鎖在下軸上
    A.touch("CA_PumpSpringLever", "CA_PumpLever", "泵桿右臂的末端托住彈簧桿的臂", .05)
    c, n = np.array((-1.30, *PP)), _n(8)                                       # 在後橫板與手柄之間的窗裡，扳手由上面伸得到
    A.screw("CA_Screw", .3125, .625, tuple(c + n * .87), -n, "hex", through=[], into=sh, parent=lev, hh=.20, spot=.5)
    A.cut(lev, g.hole(c + n * .2, c + n * .89, .158, 20), g.hole(c + n * .87, c + n * 1.5, .32, 24))
    _setscrew(A, .25, .625, (sum(xh) / 2, *PP), .5, _n(60), sl)


def _n(a):
    """YZ 平面內、由 +Z 往 +Y 轉 a 度的單位向量。"""
    return np.array((0, math.sin(math.radians(a)), math.cos(math.radians(a))))


def _setscrew(A, d, L, c, r, n, hub):
    """無頭止付螺絲：軸心 c、軸半徑 r、由 n 方向旋入輪轂，尖端頂住軸。"""
    c, n = np.asarray(c, float), np.asarray(n, float)
    A.cut(hub, g.hole(c + n * (r - .05), c + n * (r + L + .6), d / 2 + .002, 20))
    return A.screw("CA_Screw", d, L, c + n * (r + .003 + L), -n, "set", parent=hub)


# ── 鑄模凸輪桿 ───────────────────────────────────────────────
def _mold_lever(A):
    """兩件式（C52 p.46–47 BB-692；EP31 Fig. 2 #12；推導見 research/notes/15）：主桿 BB-612 掛在手柄的鉸銷上、帶凸輪滾子；
    副桿 BB-611 在它前面，下端以短軸 BB-610 鉸接，上端用拉桿螺栓 BB-609 與彈簧 BB-613 連到主桿，中段短軸上的滾子帶動滑座。

    正常循環兩桿一起擺、彈簧不變長（副桿是主桿的子零件）。滑座前進時若被擋住，副桿上端往後靠、壓縮彈簧，主桿照常走完。
    """
    M = K.MS
    x0, x1 = -.88, P.LANE_MCL[1] - .01                          # 桿身在溝槽凸輪片右側
    r0, lo = M.ROLL0, np.array(M.LOWER)
    h0, h1 = HD_X[0] + .40, HD_X[1] - .40                       # 上端套管：夾在手柄兩耳之間，掛在鉸銷上
    # 外形由 C52 p.46 單件照描點（像素）。套管與短軸朝鏡頭伸出，先換算到桿身平面：套管軸 (121, 120)、短軸根部 (82, 965)，兩點對到鉸銷與 ROLL0
    (qx, qy), (kx, ky) = (121, 120), (82, 965)
    px, th = math.dist((qx, qy), (kx, ky)) / math.dist(MP, r0), math.atan2(r0[0] - MP[0], MP[1] - r0[1]) - math.atan2(qx - kx, ky - qy)
    fm = lambda x, y: (MP[0] - ((x - qx) * math.cos(th) - (y - qy) * math.sin(th)) / px, MP[1] - ((y - qy) * math.cos(th) + (x - qx) * math.sin(th)) / px)     # 主桿照片拍左面：右＝前
    ph = math.radians(3.4)
    fa = lambda x, y: (lo[0] - ((593 - x) * math.cos(ph) + (1293 - y) * math.sin(ph)) / px, lo[1] + ((1293 - y) * math.cos(ph) - (593 - x) * math.sin(ph)) / px)  # 副桿照片拍右面：左＝前
    ex = lambda pts, a, b: g.ex("x", g.ccw(pts), a, b)
    bx = (-.60, -.585, -.28)                                  # 下端：副桿右面、主桿左面（往內車低一層）、主桿右面
    # 後緣的凸塊由 y 450 降到 535：上面留給螺帽
    main = [fm(*q) for q in ((80, 130), (105, 200), (112, 300), (112, 525), (46, 560), (48, 600), (72, 645), (60, 740), (48, 850), (28, 945), (28, 985), (45, 1025), (100, 1100), (165, 1200), (215, 1290),
                             (280, 1300), (345, 1270), (270, 1160), (200, 1050), (188, 1010), (185, 900), (195, 760), (205, 640), (205, 560), (190, 485), (182, 430), (200, 250), (172, 130))]
    foot = [fm(*q) for q in ((190, 1140), (165, 1200), (215, 1290), (280, 1300), (345, 1270), (270, 1160), (235, 1105))]
    ear = [fm(*q) for q in ((190, 640), (325, 615), (325, 715), (205, 735))]                 # 左側的耳：由主桿前緣繞到副桿左面（照片右中的 T 形）；掛自動停止片 BB-705 一組，那一組未做
    root = [fm(*q) for q in ((188, 640), (219, 625), (219, 732), (188, 740))]                 # 後面不可再往後：凸輪 9 的大方塊與推出凸輪的螺絲頭由那裡掃過
    ex0 = -1.30
    lev = [xcyl(MP, h0 - .05, h1 + .05, .55), ex(main, x0, x1), ex(foot, x0 + .05, bx[2]), xcyl(lo, bx[0], bx[2], .73),
           ex(root, ex0, x1), ex(ear, ex0, -.93)]
    it = A.add("CA_MoldCamLever", lev, (-1, *MP), parent="CA_MoldCamHingePin", cast=dict(fillet=.14, round_=.05, voxel=.06))
    A.cut(it, xhole(MP, h0 - 1, h1 + 1, .3145, 28), *[g.box(a, d, 1.8, 4.6, 38.4, 40.2) for a, d in ((h0 - .3, h0), (h1, h1 + .3))], xhole(r0, -3, 1, .2515, 28),
          ex([(1, 24), (4.12, 24), (4.12, 28.6), (1, 28.6)], -2, bx[1]),        # 比單件照的階線多車低一些：副桿要能上提、主桿要能由滑座叉口的右邊往上
          ex([fm(209, 590), fm(209, 770), (1, 31.5), (1, 34.5)], -.915, x1 + .1),               # 側耳與主桿之間的內角清掉圓角，副桿由這裡過
          ex([(1, 27.60), (3.43, 27.60), (4.10, 28.18), (4.10, 29.20), (3.82, 29.62), (1, 29.62)], -2, 1),      # 肘部前緣讓開滑座的後爪（實物的前緣再往前約 .2–.5）
          xcyl(lo, -2, bx[1], .80), xcyl(lo, bx[2], 1, .95),            # 下端左面車低、右面銑平
          g.box(x1, 1, 1.5, 4.72, 27.18, 31),                   # 右面讓開滑座的叉口
          xcyl(NOSE, -.545, 1, M.ROLL_R + .05), xcyl(NOSE, -2, 1, .44))                                         # 前緣讓開副桿短軸的凸圈與滾子
    A.cut(it, g.ex("x", g.fillet(g.ccw([fm(*q) for q in ((128, 215), (133, 300), (133, 415), (168, 415), (178, 250), (165, 215))]), .08), -2, x0 + .09))        # 上段左面的淺凹，四周留邊（單件照）
    # 副桿：上端眼孔的軸線垂直於主桿的上段
    ec, e = np.array(fa(545, 497)), np.array((math.cos(th), math.sin(th)))
    on = lambda t, x=-.67: (x, *(ec + e * t))
    f = np.array((-e[1], e[0]))
    aux = [fa(*q) for q in ((515, 520), (522, 560), (518, 640), (512, 760), (515, 830), (500, 930), (492, 1040), (492, 1120), (508, 1200), (528, 1275), (593, 1300),
                            (653, 1285), (640, 1230), (615, 1130), (608, 1080), (610, 960), (617, 900), (612, 820), (603, 755), (590, 640), (575, 560), (575, 520))]
    ax1 = -.52
    eye = g.ex("x", g.fillet(g.ccw([tuple(ec + e * a + f * b) for a, b in ((-.31, -.36), (.31, -.36), (.31, .32), (-.31, .32))]), .10), -.93, -.41)
    ba = A.add("CA_MoldCamAux", [ex(aux, x0, ax1), xcyl(lo, x0, bx[0], .73), xcyl(NOSE, x0, ax1, .38), xcyl(NOSE, x0, .22, .35), eye], (x0, *lo), parent=it, cast=dict(fillet=.08, round_=.04, voxel=.05))
    A.cut(ba, g.box(bx[0], 1, 1, 5, 24, 28.2), g.cut(g.ex("x", g.rect(1, 26.4, 5, 34.0), ax1, 1), xcyl(NOSE, -2, 2, .3115, n=48)), xcyl(NOSE, .170, 1, .5), g.box(-2, x0 - .012, .5, 5, 24, 34.0))      # 右面銑平，留下車光的短軸
    # 下短軸 BB-610：由左邊穿過副桿、主桿，錐銷 I-905 鎖在主桿下端。Fig. 2 由左面看到的大圓盤是沉在副桿轂裡的凸緣，BB-692 由右面只看到軸端
    A.cut(ba, xhole(lo, -2, 0, .2515, 28), xcyl(lo, -2, x0 + .088, .455, n=36))
    A.cut(it, xhole(lo, -2, 1, .2515, 28))
    st = A.add("CA_MoldCamStud", g.turned((x0 + .002, *lo), XAX, [(0, .42), (.02, .44), (.083, .44), (.083, .25), (.56, .25), (.58, .23)], 36), (x0, *lo), parent=it, bevel=0)
    A.route("CA_MoldCamStud", [(-.61, 0, 0), (0, -.4, 0), (0, 0, -1)])       # 往左抽出主桿、副桿，停在大齒輪齒的右邊，再從模滑座後面往下拿
    q = np.array((0, .88, -.475))
    xp = (bx[1] + bx[2]) / 2
    A.pin("CA_MoldCamStudPin", .1978, np.array((xp, *lo)) - q * .75, np.array((xp, *lo)) + q * .75, through=[it, st], parent=it, fit=.0005)
    A.route("CA_MoldCamStudPin", [tuple(q * 13), (.5, 0, 0), (0, 1, 0)])     # 往後下方抽出，在推出桿（第 7 組才拆）前面往右讓開，再往後
    # 帶動滑座的滾子（BB-136）：右面的凹窩放墊圈 BB-137、螺絲 B-99
    rx = (ax1 + .012, ax1 + .012 + .745)
    ro = A.add("CA_MoldSlideRoll", g.cut(xcyl(NOSE, *rx, M.ROLL_R, ch=.02, n=64), xhole(NOSE, -3, 3, .3125, 32), xcyl(NOSE, .165, 1, .635, n=48)), (sum(rx) / 2, *NOSE), None, ba, bevel=0)
    wa = A.add("CA_MoldSlideRollWasher", g.cut(xcyl(NOSE, .1705, .2325, .622, n=48), xhole(NOSE, 0, 1, .0865, 20)), (.1705, *NOSE), None, ba, bevel=0)
    A.out([ro, wa], XAX)
    A.screw("CA_Screw", .164, .375, (.2325, *NOSE), (-1, 0, 0), "flat", through=[wa], into=ba, parent=wa, hd=.28, seat=.002)
    A.turn(ro, XAX)
    # 拉桿螺栓 BB-609 1/4×2 1/4、螺帽 C-1374、彈簧 BB-613（在副桿眼孔與主桿前緣之間）
    t1 = float((np.array(fm(188, 485)) - ec) @ e) + .03         # 主桿前緣的彈簧座
    t2 = 1.66                                                   # 後緣的螺帽座（螺栓長 2 1/4）
    A.cut(it, g.cyl(on(t1 - .55), on(t1), .40, 32), g.cyl(on(t2), on(t2 + 2), .31, 32))
    bo = A.screw("CA_MoldCamTieBolt", .25, 2.25, on(-.31), (0, *e), "round", through=[ba, it], into=None, parent=ba, hd=.56, hh=.16)      # 頭幾乎佔滿眼孔的前端（Fig. 2）
    A.cut(ba, g.cyl(on(-1.3), on(-.31), .33, 32))
    A.out(A.add("CA_MoldCamTieNut", nut_mesh(.25, .22, .4375).xf(g.basis(np.array((0, *e))), on(t2 + .001)), on(t2), parent=bo, bevel=0), (0, *e))
    A.spring("CA_MoldCamTieSpring", ba, on(.312), it, on(t1 - .002), .36, .042, 4, {}, ends="closed")
    A.drive(it, "rx", "cam", M.lever, K.knots("mold_slide", step=.5))          # 每 1° 一點時，直線內插讓滾子離槽壁 .06 mm
    A.turn(it, XAX)
    rx = (-1.64, -.895)
    pin = g.union(xcyl(r0, rx[0] - .015, rx[1] + .005, .3105, n=28), xcyl(r0, rx[1], x1 + .3, .25, n=28))
    p = A.add("CA_MoldCamRollPin", pin, (-1, *r0), None, it, bevel=0)
    A.out(A.add("CA_MoldCamRollNut", g.cut(g.nut_ring((x1 + .001, *r0), XAX, .249, .28, .38), xhole(r0, x1 - .1, x1 + .5, .254, 40)), (x1, *r0), None, p, bevel=0), XAX)
    r = A.add("CA_MoldCamRoll", g.cut(xcyl(r0, *rx, M.ROLL_R, ch=.02), xhole(r0, -3, 0, .3125, 28)), (sum(rx) / 2, *r0), None, p, bevel=0)
    A.drive(r, "rx", "cam", lambda t: K.spin(9, t), SPIN)
    A.turn(r, XAX)
    A.cam(9, "DR_Cam09MoldGear", r, M.ROLL_R)
    for q in ("DR_Cam09MoldGear", "DR_MoldShoeLarge", "DR_MoldShoeSmall"):
        A.touch(q, "CA_MoldCamRoll", "溝槽帶動滾子", .05)


# ── 電鍋控制盒、溫控盒、軟管、噴口引線 ──────────────────────────
def _bez(c, n=23):
    return [sum(k * np.asarray(p, float) for k, p in zip(((1 - u) ** 3, 3 * u * (1 - u) ** 2, 3 * u * u * (1 - u), u ** 3), c)) for u in np.linspace(0, 1, n)]


def _flex(path, r, k, n=16):
    """波紋軟管：沿折線等距取樣，半徑在每一節之間收放（k 節）。"""
    P_ = np.array(path, float)
    s = np.concatenate([[0], np.cumsum(np.linalg.norm(np.diff(P_, axis=0), axis=1))])
    m = 3 * k + 1
    t = np.linspace(0, s[-1], m)
    c = np.stack([np.interp(t, s, P_[:, i]) for i in range(3)], 1)
    h = g.sweep(c, g.circle(0, 0, r, n))
    f = np.where(np.arange(m) % 3 == 0, .84, 1.0)
    h.v[:m * n] = np.repeat(c, n, 0) + (h.v[:m * n] - np.repeat(c, n, 0)) * np.repeat(f, n)[:, None]
    return h


DRAW = .6               # 軟管抽出時相鄰兩個形狀鍵差多少（吋）：最小彎曲半徑 1.2 吋處，線性內插偏離中線 .04 吋以內


def _drawn(path, r, k, n, upto):
    """軟管沿自己的中線往起點那一端抽出的一連串形狀：起點外面沿切線直直伸出去。抽到尾端退到離起點 upto 吋的地方為止。"""
    P_ = np.array(path, float)
    s = np.concatenate([[0], np.cumsum(np.linalg.norm(np.diff(P_, axis=0), axis=1))])
    t0 = (P_[0] - P_[1]) / np.linalg.norm(P_[0] - P_[1])
    N = int(math.ceil((s[-1] - upto) / DRAW))
    out = []
    for q in np.linspace(0, s[-1] - upto, N + 1)[1:]:
        e = s[-1] - q
        end = np.array([np.interp(e, s, P_[:, i]) for i in range(3)])
        out.append(_flex([P_[0] + t0 * q, *P_[s < e - 1e-6], end], r, k, n))
    return out


def _nut(p, d, r=.45, h=.22, bore=.30):
    """管接頭：六角座加圓頸（與盒身聯集）。"""
    p, d = np.asarray(p, float), np.asarray(d, float)
    return g.union(g.nut_ring(p - d * .05, d, bore, h * .55 + .05, r), g.cyl(p - d * .05, p + d * h, r * .86, 28))


# 噴口溫控盒（EP31 Figs. 6、12，LINE49；segment2c §2-8）：斜 45 度掛在底座右臂前下緣，刻度面朝前上方
BOX_C = np.array((30.72, -14.06, 18.88))                # 盒身中心：Y、Z 由 Fig. 6；X 由 LINE49（面框 28.9–32.3）與 Fig. 12（29.2–32.4）
BOX_H = np.array((1.68, .84, 1.68))                     # 半寬（沿 X）、半厚、半高（沿斜面往上）：C52 p.80 的面框接近正方，博物館機量得 3.33 × 3.5 吋
BOX_F = np.array([[1, 0, 0], [0, .5 ** .5, .5 ** .5], [0, -.5 ** .5, .5 ** .5]])        # 局部 x＝X、y＝盒背方向（後下）、z＝沿斜面往上（後上）
LIP = (27.65, 30.45, -11.10, -10.35)                    # 夾座的 X 範圍、右臂前壁的前後面：寬 2.8 吋由博物館機右側照（28.1–30.9）；左右位置照 C52 p.80，比盒偏左 1.7 吋（夾座可沿前壁移動，兩張照片的位置不同）
WALL_Z = 21.15                                          # 夾座前、後片的頂
AE = (-.69, -1.78, .65)                                 # 吊臂末端圓頭：盒局部 x、z 與半徑（LINE49：X 29.35–30.7，盒底緣下露出約 .75 吋）
CON_Z = -.85                                            # 粗管接頭在盒左端面的高度（盒局部 z）
# 兩條軟管並行段的中線（盒 → 樞軸螺絲後面 → 鍵盤底下 → 立柱左前座下方、拱口後面 → 井），最後一欄是兩管的中心距。
# X 16.5 以右由 LINE49（正面）與 EP31 Fig. 6（側面）交會：在樞軸螺絲後面經過，到 X 22 已經往前到 Y −16.3，X 20 到 Y −18，一路升到鍵盤前緣下面看不見。
# 再往左：Figs. 5、12 在方箱前面看不到軟管，兩條管由方箱左端的背後、立柱前腳底下露出來，斜著往左下進井口（Fig. 12：X 8.4 Z 18.2–18.6 → X 4.2 Z 16.5）。
# 所以在方箱右邊（X 17，實機正面照那裡有空隙）越過前壁，沿壁背往左下，由台面前緣的縫出來 B；壁後的細部走線 C。
HOSE = [(28.30, -14.25, 18.69, 1.15), (27.45, -14.10, 18.70, 1.00), (26.0, -13.78, 18.80, .95), (24.7, -14.0, 19.05, .90), (23.5, -14.9, 19.40, .85), (22.0, -16.3, 20.0, .80), (21.0, -17.35, 20.5, .72),
        (19.8, -17.95, 20.95, .62), (18.45, -17.55, 21.35, .52), (17.55, -16.0, 21.72, .48), (17.15, -14.0, 21.95, .46), (16.95, -12.2, 22.02, .46), (16.85, -11.1, 22.02, .46), (16.46, -9.98, 21.72, .46),
        (15.2, -9.64, 21.0, .46), (13.7, -9.70, 20.35, .46), (12.2, -9.75, 19.65, .46), (10.9, -9.72, 19.0, .46), (9.7, -9.62, 18.45, .46), (8.4, -9.55, 17.95, .46), (7.1, -9.56, 17.4, .46),
        (5.85, -9.8, 16.9, .46), (4.6, -10.35, 16.45, .46),
        (3.0, -10.3, 16.45, .46), (1.5, -9.9, 17.0, .46), (.35, -9.0, 18.1, .46), (-.4, -8.3, 19.8, .46), (-.68, -8.05, 21.0, .46)]
# 井裡先從齊行桿右邊爬到桿子上面（桿子升到最高也碰不到），再往左跨過去：兩支長桿還裝著時，軟管就能往前拿（LMP p.389 先拆鍋、p.390 第 64 步才拆長桿）
HOSE_BIG = [(-1.25, -7.65, 21.85), (-2.0, -7.3, 22.15), (-3.1, -6.7, 22.2), (-4.3, -5.75, 22.25), (-5.6, -4.7, 22.3), (-7.0, -3.5, 22.4), (-8.3, -2.6, 22.7), (-9.15, -1.95, 23.8), (-9.4, -1.95, 25.6), (-9.45, -2.1, 27.4), (-9.85, -2.55, 29.0), (-10.6, -3.15, 30.5), (-10.68, -3.5, 32.1)]     # 在左鍋腳內側爬升，過了鍋腳頂（Z 28.3）才往左接控制箱，軟管才能先往前拿
HOSE_FINE = [(-.86, -8.12, 21.80), (-1.6, -8.0, 22.22), (-2.6, -7.75, 22.3), (-4.2, -7.5, 22.7), (-5.8, -7.6, 22.95), (-7.2, -7.8, 22.95), (-8.8, -8.2, 23.15), (-9.7, -8.4, 24.2)]       # 細管在前、粗管在後，同高跨過桿子（上面是右鍋腳的橫臂），再分開
# 兩管並行時繞共同中線轉的角度（HOSE 第幾點，度）：在台面前緣的窄縫裡細管疊在粗管上面，到井裡再轉到粗管前面，才接得上 HOSE_FINE、HOSE_BIG 分開的走法
HOSE_TURN = [(11, 0), (15, -60), (17, -72), (20, -72), (27, -135)]
CLIP_AT = (1, 4)                        # 兩個軟管夾夾在 HOSE 的第幾點：C52 p.80，近的離盒約 1.7 吋、兩個相距約 4 吋；照片裡被鍵盤樞軸與底座遮住


def _spline(p, n=8):
    """過各點的平滑曲線（弦長加權的 Hermite 分段）。"""
    p = [np.asarray(q, float) for q in p]
    d = [np.linalg.norm(b - a) for a, b in zip(p, p[1:])]
    v = [(b - a) / k for a, b, k in zip(p, p[1:], d)]
    t = [v[0]] + [(v[i] * d[i + 1] + v[i + 1] * d[i]) / (d[i] + d[i + 1]) for i in range(len(v) - 1)] + [v[-1]]
    out = [p[0]]
    for i, k in enumerate(d):
        out += _bez([p[i], p[i] + t[i] * k / 3, p[i + 1] - t[i + 1] * k / 3, p[i + 1]], n + 1)[1:]
    return out


def _mouth_box(A, b, u1, eb):
    """噴口溫控盒、夾座、標籤與兩條軟管。b＝電熱控制箱；u1＝粗管在控制箱的端點；eb＝細管在坩堝溫控器盒底的接頭。"""
    base, (hx, hy, hz) = "FR_Base", BOX_H
    W = lambda m: m.xf(BOX_F, BOX_C)
    pt = lambda x, y, z: BOX_C + BOX_F @ np.array((x, y, z), float)
    # 夾座：盒背的托板順著斜面往上，過盒角後折成 U 形，由下往上夾住前壁下緣，前面一支壓緊螺絲頂在座面上（EP31 Fig. 6、C52 p.80）
    x0, x1, yf, yr = LIP
    xm, zs = (x0 + x1) / 2, 20.76
    A.pad(base, (xm, yf, 20.80), (0, -1, 0), (x1 - x0 + .1, .8), .3, sides=(1, 0, 0))
    A.cut(base, g.box(x0 - .10, x1 + .82, yr, -9.50, 19.5, 21.40),              # 壁後的凹槽：夾座後片貼住壁背，拆的時候往右退 .7
          g.box(x0 - .10, x1 + .82, -12.0, yf, 19.5, WALL_Z + .05), g.box(x0 - .10, x1 + .82, -12.0, -9.50, 19.5, 20.42))        # 半圓前壁在夾座寬度內銑出正面與底面 C（底面讓開槽內側的圓角）
    zb = 20.08                                                  # 槽底板中面；前壁下緣最低 Z 20.35
    fw = yf - .23                                               # 前片中面
    u_ = g.ex("x", g.thick([(fw, WALL_Z), (fw, zb), (yr + .133, zb), (yr + .133, WALL_Z)], .26, .30), x0, x1)
    f0 = fw - .13                                               # 前片外面：兩端各兩道直肋，中央是 U 形凸台
    ribs = [g.box(a, b, f0 - .10, f0 + .02, 20.02, WALL_Z - .01) for a, b in ((x0 + .001, x0 + .16), (x0 + .28, x0 + .48), (x1 - .48, x1 - .28), (x1 - .16, x1 - .001))]
    boss = g.ex("y", g.fillet([(xm - .40, 20.03), (xm + .40, 20.03), (xm + .40, WALL_Z - .02), (xm - .40, WALL_Z - .02)], [0, 0, .38, .38]), f0 - .12, f0 + .02)
    # 吊臂：由槽底左右兩角收窄，貼著盒背往下，末端圓頭在盒底左下方露出來（LINE49、博物館機右側照）
    cx = lambda x: x - BOX_C[0]
    arm = g.union(g.ex("y", [(cx(x0) + .08, 2.95), (cx(x0) + .08, 2.75), (-1.62, .95), (AE[0] - AE[2], AE[1]), (AE[0] + AE[2], AE[1]), (cx(x1) - .08, 2.75), (cx(x1) - .08, 2.95)][::-1], hy + .003, hy + .25),
                  g.cyl((AE[0], hy + .0035, AE[1]), (AE[0], hy + .36, AE[1]), AE[2], 40, ch=.06))
    br = A.add("CA_MouthThermostatBracket", g.union(u_, *ribs, boss, W(arm)), (xm, yf, 20.3), parent=base, bevel=.02, mat="CastIronPaint")
    ps = f0 - .12 + .06                                         # 頂緊螺絲：有槽、頭齊凸台面，尖端頂住前壁
    A.cut(br, g.hole((xm, ps - .2, zs), (xm, ps, zs), .172, 24))
    A.screw("CA_Screw", .3125, yf - .003 - ps, (xm, ps, zs), (0, 1, 0), "fil", into=br, parent=br, hd=.328, hh=.05)
    zt, dz = CON_Z, np.array((0, 0, HOSE[0][3]))                # 左端面兩個接頭：下粗上細，都是六角加套筒；粗的套筒下面有一支夾緊螺絲（C52 p.80 兩張圖）
    left = lambda z, r, h, bo, rs, L_: g.union(_nut((-hx, 0, z), (-1, 0, 0), r, h, bo), g.cyl((-hx, 0, z), (-hx + .4, 0, z), rs, 24), g.cyl((-hx - h + .02, 0, z), (-hx - L_, 0, z), rs, 32, bore=bo))
    clamp = g.cyl((-hx - .42, 0, zt - .22), (-hx - .42, 0, zt - .52), .085, 20)
    mt = A.add("CA_MouthThermostat", W(g.union(g.ex("y", g.rrect(-hx, -hz, hx, hz, .24), -hy + .10, hy), g.cut(g.union(left(zt, .40, .20, .22, .32, .58), clamp), g.cyl((-hx - .9, 0, zt), (-hx - .19, 0, zt), .22, 32)),
                                               left(zt + dz[2], .30, .20, .17, .23, .62))), BOX_C, parent=br, bevel=.03, mat="SteelPaint")      # 照片裡是黑的
    for x, z in ((AE[0] + .02, -.75), (AE[0] - .20, .70)):
        A.screw("CA_Screw", .25, .55, pt(x, hy + .253, z), BOX_F @ np.array((0, -1.0, 0)), "fil", through=[br], into=mt, parent=br)
    # 面板四角螺絲、圓刻度盤、水滴形指針（C52 p.80）：0 在上方，左（冷）右（熱）各 1–5
    y1, X90 = -hy, [[1, 0, 0], [0, 0, -1], [0, 1, 0]]

    def word(s, size, x, z):
        tx = g.text_mesh(s, size, .02).xf(X90)
        c = (tx.v.min(0) + tx.v.max(0)) / 2
        return tx.move(x - c[0], y1 - .034, z - c[2])
    ticks = [g.box(-.015, .015, y1 - .05, y1 - .03, .94, 1.04).rot("y", a) for a in range(-150, 151, 15)]
    ticks += [word(str(abs(k)), .25, 1.23 * math.sin(math.radians(30 * k)), 1.23 * math.cos(math.radians(30 * k))) for k in range(-5, 6)]
    ticks += [word("COLD", .15, -.56, -.36), word("HOT", .15, .56, -.36)]
    disc = lambda r, rn, d: g.cut(g.cyl((0, y1 + .02, 0), (0, y1 - d, 0), r, 96), g.cyl((0, y1 + .3, -1.50), (0, y1 - .3, -1.50), rn, 40))        # 圓盤，下方收窄成一個凹口
    m = g.union(
        g.ex("y", g.rrect(-hx, -hz, hx, hz, .24), y1, y1 + .097), disc(1.46, .42, .035), g.cut(disc(1.46, .42, .05), disc(1.42, .46, .3)), *ticks,
        g.ex("y", g.hull_circles([(0, 0, .28), (0, .84, .04)]), y1 - .16, y1 - .02), g.ex("y", g.hull_circles([(0, 0, .20), (0, -.70, .14)]), y1 - .16, y1 - .02),
        g.turned((0, y1 - .15, 0), (0, -1, 0), [(0, .15), (.05, .15), (.08, .10)], 28))
    corner = [(x, z) for x in (-hx + .24, hx - .24) for z in (-hz + .24, hz - .24)]
    m = g.cut(m, *[g.hole((x, y1 - .3, z), (x, y1 + .5, z), .164 / 2 + .012, 20) for x, z in corner])     # 螺絲孔先鑽：之後再切一次會把下面分的面材質洗掉
    m.m = [int(max(m.v[i, 1] for i in p) < y1 - .045 and min(m.v[i, 1] for i in p) > y1 - .06) for p in m.f]       # 刻度、數字與盤緣是白的（EP31 Fig. 12）
    dl = A.add("CA_MouthThermostatDial", W(m), pt(0, y1, 0), parent=mt, bevel=0, handle=1, mat=["SteelPaint", "InkWhite"], legend="0 1–5 COLD HOT")
    for x, z in corner:
        A.screw("CA_Screw", .164, .50, pt(x, y1, z), BOX_F @ np.array((0, 1.0, 0)), "fil", into=mt, parent=dl)
    # 右端面的 Micro-Therm 標籤：白底黑字，字沿盒的長邊（EP31 Fig. 6）；其餘小字看不清，沒有做
    tx = g.text_mesh("MICRO THERM", .24, .008)
    tx = tx.move(-(tx.v[:, 0].min() + tx.v[:, 0].max()) / 2, .16, .018)
    lb = g.union(g.extrude(g.rrect(-1.05, -.46, 1.05, .46, .05), 0, .022), tx)
    lb.m = [int(min(lb.v[i, 2] for i in p) > .0221) for p in lb.f]
    A.add("CA_MouthThermostatLabel", W(lb.xf([[0, 0, 1], [0, -1, 0], [1, 0, 0]], (hx + .002, .08, 0))), pt(hx, .08, 0), parent=mt, bevel=0, mat=["KeyWhite", "InkBlack"], legend="MICRO THERM")

    # 兩條軟管：先算並行段的中線與兩管的錯開方向（沿線平行輸送，不扭轉），再各自分出去
    v1, v2 = pt(-hx - .205, 0, zt), pt(-hx - .205, 0, zt + dz[2])
    mid = [(v1 + v2) / 2] + [np.array(p[:3]) for p in HOSE]
    ln = _spline(mid)
    e, off = (v2 - v1) / np.linalg.norm(v2 - v1), []
    for i in range(0, len(ln)):
        t = ln[min(i + 1, len(ln) - 1)] - ln[max(i - 1, 0)]
        t /= np.linalg.norm(t)
        e = e - t * float(e @ t)
        e /= np.linalg.norm(e)
        if i % 8 == 0:
            w = math.radians(np.interp(i // 8 - 1, *zip(*HOSE_TURN)))
            off.append((e * math.cos(w) + np.cross(t, e) * math.sin(w), t.copy()))
    gap_ = [HOSE[0][3]] + [p[3] for p in HOSE]

    def side(v, s):
        """一條管的節點：接頭外 .5 吋與軟管夾前後 .7 吋是直的，不會擦到接頭與夾孔。"""
        out = [v, v - (.25, 0, 0), v - (.5, 0, 0)]
        for j, (m, o, k) in enumerate(zip(mid, off, gap_)):
            if j > 1:
                c = m + o[0] * s * k / 2
                out += [c + o[1] * a for a in (-.35, -.2, .2, .35)] if j - 1 in CLIP_AT else [c]
        return out
    big, fine = side(v1, -1), side(v2, 1)
    # 粗管：井 → 鍋底下方 → 鍋套左後側往上 → 控制箱右面
    run = _spline(big + [np.array(p) for p in HOSE_BIG] + [u1 + (.40, 0, 0), u1 + (.20, 0, 0), u1 + (.004, 0, 0)])
    L =lambda p: float(np.linalg.norm(np.diff(np.array(p), axis=0), axis=1).sum())
    tc = A.add("CA_ThermostatConduit", _flex(run, .21, int(L(run) / .22), 12), v1, parent=b, bevel=0)
    # 拆：軟管由立柱前腳底下、方箱前壁後面穿過，立柱還在的時候只能沿自己的中線往右（溫控盒那一頭）抽出來。尾端退到鍵盤前緣底下（HOSE 第 9 點）就全部離開底座
    upto = L([p for p in _spline(mid) if p[0] > HOSE[8][0]])
    A.draw(tc, [_loc(tc, m) for m in _drawn(run, .21, int(L(run) / .22), 12, upto)])

    # 細管 F-7224：在鍋底下方分開，往左前上方接到坩堝溫控器盒底，最後一段隨鍋彎曲
    fx = [np.array(p) for p in HOSE_FINE]

    lo = _spline(fine + fx)
    nk = int(L(lo) / .19) + 24

    def thin(q):
        w = lambda p: np.array((p[0], *K.rot(tuple(p[1:]), q, PV)))
        d = (lo[-1] - lo[-2]) / np.linalg.norm(lo[-1] - lo[-2])
        return lo + _bez([lo[-1], lo[-1] + d * 1.5, w(eb - (0, .05, 2.4)), w(eb - (0, 0, .62))], 16)[1:] + [w(eb - (0, 0, .205))]
    tn_ = A.add("CA_ThermostatConduit", _flex(thin(A0), .16, nk, 12), v2, parent=tc, bevel=0)
    A.shape(tn_, "lock", _loc(tn_, _flex(thin(0.0), .16, nk, 12)))
    A.drive(tn_, "key:lock", "cam", lambda t: 1 - POT.angle(t) / A0, KP)
    A.draw(tn_, [_loc(tn_, m) for m in _drawn(thin(A0), .16, nk, 12, upto)])
    # 軟管夾（C52 p.80）：兩片薄板壓成的蝴蝶形，各包住粗、細管的一半，中間平的地方一支螺絲鎖緊
    for i in (k + 1 for k in CLIP_AT):
        e, t = off[i]
        w = gap_[i]
        pm = mid[i] - e * w / 2
        fr = np.stack([e, np.cross(t, e), t], 1)                # 局部：x 由粗管到細管、z 沿管
        solid = g.union(g.cyl((0, 0, -.20), (0, 0, .20), .28, 36), g.cyl((w, 0, -.198), (w, 0, .198), .23, 32), g.box(0, w, -.10, .10, -.17, .17))
        solid = g.cut(solid, g.cyl((0, 0, -1), (0, 0, 1), .218, 32), g.cyl((w, 0, -1), (w, 0, 1), .168, 32))
        xs = (.218 + w - .168) / 2
        half = [A.add("CA_ConduitClip", g.common(solid, g.box(-1, w + 1, min(s * .006, s), max(s * .006, s), -1, 1)).xf(fr, pm), pm, parent=tc, bevel=0) for s in (1, -1)]
        A.screw("CA_Screw", .164, .195, pm + fr @ np.array((xs, .10, 0)), -fr[:, 1], "fil", through=[half[0]], into=half[1], parent=half[0], hd=.24)


def _electric(A, ja):
    top = ARM_TOP - .03                                         # 臂頂前段銑平，控制箱坐在上面
    y0 = AY - 15.6
    arm = "CA_MoldGearArm"
    # 電熱控制箱（EP31 Fig. 1 #9、C52 p.80）：圓角盒身坐在臂的平座上，前面是有鉸鏈與鎖的門
    X0, X1, Y0, Y1, Z1 = -14.60, -12.15, y0, y0 + 4.0, top + 5.0
    A.cut(arm, g.box(-15.7, -11.8, y0 - .75, y0 + 4.75, top - .03, top + 1))
    s = np.array((X1, y0 + 2.4, top + 1.6))
    u = np.array((X1, y0 + 1.0, top + 1.10))                    # 噴口溫控盒來的粗軟管：也接在右面（C52 p.80），在鍋軟管的前下方
    body = g.ex("y", g.rrect(X0, top - .021, X1, Z1, .30), Y0, Y1)
    tabs = [g.box(-13.95, -12.95, a, b, top - .021, top + .13) for a, b in ((Y0 - .62, Y0 + .1), (Y1 - .1, Y1 + .62))]
    b = A.add("CA_ControlBox", g.union(body, *tabs, _nut(s, (1, 0, 0)), _nut(u, (1, 0, 0), .36, .20, .22)), (-13.45, y0 + 2, top), parent=arm, bevel=.03)
    for y in (Y0 - .36, Y1 + .36):
        A.screw("CA_Screw", .25, .50, (-13.45, y, top + .13), (0, 0, -1), "fil", through=[b], into=arm, parent=b, spot=.5)
    d0, d1 = Y0 - .14, Y0 - .003
    door = g.union(g.ex("y", g.rrect(X0 + .16, top + .36, X1 - .10, Z1 - .14, .22), d0, d1), g.ex("y", g.rrect(X0 + .50, top + .72, X1 - .44, Z1 - .50, .16), d0 - .05, d0 + .02),
                   *[g.cyl((X0 + .12, d0 + .02, z - .34), (X0 + .12, d0 + .02, z + .34), .085, 20) for z in (top + 1.15, Z1 - .95)])
    dr = A.add("CA_ControlBoxDoor", door, (X0 + .12, d0, top + 2.6), parent=b, bevel=.015)
    A.cut(b, *[g.box(X0 - .1, X0 + .24, Y0 - .2, Y0 + .10, z - .40, z + .40) for z in (top + 1.15, Z1 - .95)])
    lx, lz = X1 - .27, top + 2.6
    A.add("CA_ControlBoxLatch", g.union(g.turned((lx, d0 - .003, lz), (0, -1, 0), [(0, .15), (.06, .15), (.08, .11), (.12, .11)], 28), g.box(lx - .14, lx + .14, d0 - .20, d0 - .10, lz - .03, lz + .03)),
          (lx, d0, lz), parent=dr, bevel=.01, handle=1)
    for x in (-13.95, -13.35):                          # 指示燈
        A.add("CA_PilotLamp", g.turned((x, d0 - .053, Z1 - 1.0), (0, -1, 0), [(0, .19), (.06, .19), (.08, .14), (.16, .13), (.22, .08), (.235, .02)], 28), (x, d0, Z1 - 1.0), parent=dr, bevel=0)
    tz = Z1 - 1.75
    A.add("CA_ToggleSwitch", g.union(g.nut_ring((-13.65, d0 - .053, tz), (0, -1, 0), .1, .08, .19), g.cyl((-13.65, d0 - .1, tz), (-13.65, d0 - .20, tz), .12, 24),
                                     g.cyl((-13.65, d0 - .16, tz), (-13.65, d0 - .52, tz + .22), .05, 16), g.sphere((-13.65, d0 - .52, tz + .22), .075, 16)), (-13.65, d0, tz), parent=dr, bevel=0, handle=1)

    # 坩堝溫控器（C52 p.80）：貼在鍋套左側的方盒，圓角蓋、四角螺絲，上方旋鈕
    xb, yb0, yb1, zb0, zb1 = -10.55, PY - 2.95, PY - .10, JT - 4.95, JT - 1.18
    e = np.array((-9.95, yb1, JT - 2.3))                        # 軟管接頭（朝後）
    shell = g.cut(g.box(xb, -8.2, yb0, yb1, zb0, zb1), g.cyl((DX, PY, zb0 - 1), (DX, PY, zb1 + 1), 4.745, 144))
    eb = np.array((-10.08, PY - 2.45, zb0))                     # 細軟管 F-7224 的接頭：盒底前側（C52 p.80），讓開後面的鍋腳
    th = pot_add(A, "CA_PotThermostat", g.union(shell, _nut(e, (0, 1, 0)), _nut(eb, (0, 0, -1), .22, .20, .17)), (xb, PY - 1.3, JT - 2.4), ja, bevel=.03)
    cv = pot_add(A, "CA_PotThermostatCover", g.union(g.ex("x", g.rrect(yb0 - .04, zb0 - .04, yb1 + .04, zb1 + .04, .22), xb - .16, xb - .003),
                                                    g.ex("x", g.rrect(yb0 + .42, zb0 + .42, yb1 - .42, zb1 - .42, .16), xb - .22, xb - .1)), (xb, PY - 1.3, JT - 2.4), th, bevel=.03)
    for y, L in ((yb0 + .22, 2.5), (yb1 - .24, 1.5)):
        for z in (zb0 + .22, zb1 - .22):
            A.screw("CA_Screw", .19, L, tp((xb - .16, y, z)), tn((1, 0, 0)), "fil", through=[cv, th], into=ja, parent=cv)
    kx, ky = -9.95, PY - 1.6
    pot_add(A, "CA_PotThermostatKnob", g.union(g.turned((kx, ky, zb1 + .003), (0, 0, 1), [(0, .16), (.12, .16), (.12, .42), (.20, .45), (.46, .40), (.50, .34)], 40),
                                              g.box(kx - .03, kx + .03, ky - .38, ky, zb1 + .48, zb1 + .53)), (kx, ky, zb1), th, bevel=0, handle=1)

    def path(q):
        """q：鍋擺角。由控制箱右側往前彎到溫控器背面的三次曲線。"""
        w = lambda p: np.array((p[0], *K.rot(tuple(p[1:]), q, PV)))
        s1 = s + (.225, 0, 0)
        return _flex([s1, *_bez([s1 + (.12, 0, 0), s1 + (1.7, 0, 0), w(e + (0, 1.7, 0)), w(e + (0, .66, 0))]), w(e + (0, .230, 0))], .29, 26)
    c = A.add("CA_Conduit", path(A0), s, None, b, bevel=0)
    A.shape(c, "lock", _loc(c, path(0.0)))
    A.drive(c, "key:lock", "cam", lambda t: 1 - POT.angle(t) / A0, KP)

    _mouth_box(A, b, u + (.205, 0, 0), eb)

    # 噴口加熱器的接線端子與兩條引線（C52 p.80：四支端子並列）
    a = math.radians(232)
    n, t = np.array((math.cos(a), math.sin(a), 0)), np.array((-math.sin(a), math.cos(a), 0))
    f = np.array((DX, PY, JT - 2.6)) + n * 4.80
    fr = np.stack([t, np.cross(n, t), n], 1)
    A.pad(ja, tp(f), tn(n), (1.9, .95), .3, sides=tn(t))
    tb = pot_add(A, "CA_TerminalBlock", g.extrude(g.rrect(-.88, -.40, .88, .40, .08), .003, .36).xf(fr, f), f, ja, bevel=.02)
    for q in (-.72, .72):
        A.screw("CA_Screw", .164, .75, tp(f + n * .36 + t * q), tn(-n), "fil", through=[tb], into=ja, parent=tb)
    for q in (-.42, -.14, .14, .42):
        p = f + n * .363 + t * q
        pot_add(A, "CA_TerminalStud", g.union(g.nut_ring(p, n, .05, .08, .105), g.nut_ring(p + n * .205, n, .05, .08, .105), g.cyl(p, p + n * .32, .055, 16)), p, tb, bevel=0)
    y3, y4 = MY + 1.944, MY + 3.444
    for i, q in enumerate((-.14, .14)):
        p = f + n * .503 + t * q
        z = np.array((DX - 2.402, (y3 + y4) / 2 + (.25 - .5 * i), MZ - 2.38 - .208 * (1 - 2 * i)))      # 加熱器端面中央
        pot_add(A, "CA_HeaterLead", g.rod([p - (0, 0, .115), *_bez([p - (0, 0, .20), p - (0, 0, .9), z - (1.0, 0, 0), z - (.12, 0, 0)]), z], .055, 0, 12), p, "CA_Crucible", bevel=0)


# ── 各零件的固定螺絲與油孔 ───────────────────────────────────────
def _screws(A):
    S = "CA_Screw"
    # 模盤壓板：F-1693 穿過軸柱鎖進滑座
    for x, z in ((0, 1.5), (-1.30, -.75), (1.30, -.75)):
        A.screw(S, .375, 2.75, (DX + x, yd(.30), DZ + z), (0, 1, 0), "fil", through=["CA_DiskPlate", "CA_DiskStud"], into="CA_MoldSlide", parent="CA_DiskPlate", hh=.18)
    # 上、下導件各一支 1/2×7/8 六角
    y = yd(1.785)
    for part, q in (("CA_DiskGuideUpper", 32.0), ("CA_DiskGuideLower", -35.0)):
        p = np.array((DX, y, DZ)) + g.rotm("y", q) @ np.array((-8.05, 0, 0))
        A.screw(S, .5, .875, p, (0, 1, 0), "hex", through=[part], into="CA_MoldSlide", parent=part, hh=.30, hd=.75, spot=1.8)
    # 軸的固定螺絲
    _setscrew(A, .25, .4375, (sum(BR_L) / 2, *US), .5, _n(-75), "CA_PumpBracket")
    _setscrew(A, .25, .50, tp((sum(LUG_L) / 2, *POT.LEV_PIVOT)), .375, tn(_n(0)), "CA_PotJacket")
    _setscrew(A, .25, .375, (SX, AY - P.MT_RING_R - .27, SZ), .475, _n(0), "CA_BevelPinion")
    # 鍋回位凸輪片（B-65，平頭）鎖進滾子銷；回位凸輪（C-142，平頭）鎖進大齒輪
    q = A.items["CA_PotReturnShoe"].t
    A.screw(S, .242, .75, (P.CAM_X[9][0] - .021, *q[1:]), (-1, 0, 0), "flat", through=["CA_PotReturnShoe"], into="CA_PotCamRollPin", parent="CA_PotReturnShoe", hd=.34)
    for t in RET_AT:
        r, a = _ret(t, .63)
        A.screw(S, .375, .75, (P.CAM_X[9][0] - .131, AY + r * math.cos(a), AZ + r * math.sin(a)), (1, 0, 0), "flat", through=["DR_PotReturnCam"], into="DR_Cam09MoldGear", parent="DR_PotReturnCam", hd=.56)
    # 方塊耐磨片（B-99）
    b0, b1 = AY - R_SHOE[1] - .05, AY - 6.30
    for i, s in enumerate((-1, 1)):
        for y, z in ((b0 + .38, .42), (b1 - .32, -.42)):
            A.screw(S, .164, .375, (SX + s * BLK, y, SZ + z), (-s, 0, 0), "flat", through=[f"CA_BevelFacing_{i + 1:03d}"], into="CA_BevelPinion", parent=f"CA_BevelFacing_{i + 1:03d}", hd=.28, seat=.015)
    # 鍋蓋
    for a in (40, 165, 235, 305):
        x, y = DX + 4.20 * math.cos(math.radians(a)), PY + 4.20 * math.sin(math.radians(a))
        A.screw(S, .25, .50, tp((x, y, JT + .20)), tn((0, 0, -1)), "fil", through=["CA_PotCover"], into="CA_Crucible", parent="CA_PotCover", spot=.6)        # 前面兩支的頭在補平的頂面下，留沉孔
    # 定位銷座、抵擋塊：由後面沉頭鎖進夾口架
    for part, x in (("CA_StudBlockL", DX - R_LOCK), ("CA_StudBlockR", DX + R_LOCK)):
        for z in (-.52, .52):
            A.screw(S, .25, 1.0, (x, YF - .026, DZ + z), (0, -1, 0), "fil", through=[part], into="JU_ViseFrame", parent=part, seat=.25)
    for part, s, d in (("CA_BankingBlockUpper", 1, .25), ("CA_BankingBlockLower", -1, .164)):
        A.screw(S, d, .50, (0, YF - .003, DZ + s * 2.52), (0, -1, 0), "fil", through=[part], into="JU_ViseFrame", parent=part, seat=.68)
    # 齒輪臂：兩支 3/4 六角由上往下鎖在左支架（前 4 吋、後 2 吋，EP5 步驟 13）；支座：兩支鎖左梁、一支往前鎖臂（步驟 14）
    for (x, y, L), z in zip(SEAT["screws"], (ARM_TOP, 30.10)):
        A.screw(S, .75, L, (x, y, z), (0, 0, -1), "hex", through=["CA_MoldGearArm"], into="FR_CamBracketL", parent="CA_MoldGearArm", hh=.48, spot=.7)
    sup = "CA_MoldGearArmSupport"
    for y in (-10.62, -9.70):
        A.screw(S, .375, 1.25, (-13.95, y, SUP_Z + .72), (0, 0, -1), "hex", through=[sup], into="FR_Base", parent=sup, hh=.25, spot=.6)
    A.screw(S, .375, 1.25, (-11.98, -11.97, 25.40), (0, -1, 0), "hex", through=[sup], into="CA_MoldGearArm", parent=sup, hh=.25, spot=.6)


def _oils(A):
    """油孔：位置與數量依原廠潤滑手冊（Linotype Lubrication 610.19）的編號。"""
    def oil(it, p, n, depth, bush=None, d=.125):
        A.oil(it, p, n, d, depth)
        if bush:                            # 孔要通到軸套內面
            p, n = np.asarray(p, float), np.asarray(n, float) / np.linalg.norm(n)
            A.cut(bush, g.hole(p, p - n * (depth + .3), d / 2 * .9, 12))
    up = _n(0)
    # 29 泵桿：下軸兩處軸承與柱塞桿銷
    oil("CA_PumpBracket", np.array((sum(BR_L) / 2, *PP)) + _n(-60) * .98, _n(-60), .52)
    oil("CA_PumpBracketSupport", np.array((SUP_X + 1.0, *PP)) + _n(20) * .86, _n(20), .40)
    oil("CA_PumpLever", np.array((DX - .56, *K.PUMP.PIN)) + up * .655, up, .43)
    # 31 方塊短軸
    ye = AY - 9.98
    oil("CA_MoldGearArm", (SX, ye - 1.24, SZ + .85), up, .30, "CA_PinionBearing_003")
    oil("CA_MoldGearArm", (SX, ye - .37, SZ + .85), up, .30, "CA_PinionBearing_004")
    # 40 鑄模凸輪桿：桿的套管與手柄長轂各一個（C52 p.47：A-901 oil hole cover 兩處；手柄轂上那個實機左側照看得到）
    oil("CA_MoldCamLever", np.array((-2.10, *MP)) + _n(-50) * .55, _n(-50), .28)
    oil("CA_MoldCamLeverHandle", np.array((HD_X[0] + .62, *US)) + _n(-20) * .93, _n(-20), .46)
    # 42 模盤軸承
    n = np.array((0, -.53, .85))
    oil("CA_MoldDisk", (DX, yd(.50), DZ + 2.62), n, .70)
    # 71 泵滾子、74 鍋凸輪滾子：滾子側面斜孔通到銷
    for part, x in (("CA_PumpCamRoll", P.CAM_X[7][0] + .25), ("CA_PotCamRoll", XROLL[0])):
        it = A.items[part]
        for s in (-1, 1):
            oil(part, (x, it.t[1], it.t[2] + s * .68), (-.55, 0, s * .60), .50, d=.10)
    # 75 鍋桿
    b0 = POT.lever(0)
    xm = sum(XPOT) / 2
    for x in (xm - .41, xm + .46):
        m = tn(g.rotm("x", b0) @ _n(-15))
        oil("CA_PotLever", np.array(tp((x, *POT.LEV_PIVOT))) + np.array(m) * .80, m, .44)
    # 78 模盤小齒輪長軸
    f0, f1 = yd(1.974), yd(3.394)
    for y, bu, e in (((f0 + f1) / 2, "CA_PinionBearing_001", 0), (ye - .97, "CA_PinionBearing_002", .07)):      # 後軸承旁有鑄造圓角，表面較高
        oil("CA_MoldGearArm", (-14.05 - .87 * e, y, LZ + .44 + .5 * e), (-.87, 0, .5), .36, bu)
    # 80 鍋腳軸套：油孔朝前，在前面兩支調整螺絲中間，穿過腳壁與方塊軸套到軸
    for i, (x0, x1) in enumerate((LEG_L, LEG_R)):
        oil(f"CA_PotLeg_{i + 1:03d}", tp(((x0 + x1) / 2, PV[0] - 1.28, PV[1])), tn((0, -1, 0)), .64,f"CA_PotLegBushing_{i + 1:03d}")


def _takedown(A):
    """整機拆解時整組拿下來的組合件與要轉彎的路徑。順序照 LinotypeWeights p.42–47 與 Harding & Loomis pp.130、200：
    模盤 → 齒輪臂支座、齒輪臂 → 泵桿、泵托架 → 鑄模凸輪桿 → 鍋（連模滑座）往前 → 鍋桿 → 平衡彈簧與座。"""
    A.unit("噴口溫控盒", ["CA_MouthThermostatBracket"], [(.68, 0, 0), (0, 0, -1.7), (0, -1, 0)])     # 鬆壓緊螺絲後先往右離開軟管接頭，再往下脫出前壁；軟管留在機上
    A.route("CA_DiskGuideLower", [(-.70, 0, 0), (0, -1, 0)])                # 先往外退出盤緣
    A.unit("齒輪臂支座", ["CA_MoldGearArmSupport"], [(-1, 0, 0)])
    A.unit("模盤齒輪臂", ["CA_MoldGearArm"], [(0, -1.0, 0), (0, 0, 1)])      # LMP p.389 第 52 步：軸、軸承、傘齒輪都在臂上，沿座面往前退出弧齒再吊起
    A.unit("左鍋腳", ["CA_PotLeg_001"], [(0, 0, .25), (0, 2.0, 1.75), (0, 0, 1)])     # 調整螺絲與螺帽留在腳上（LMP p.389 第 54 步）；腳掌在夾口閉合桿橫臂的下方，往後退出再往上
    A.route("CA_MoldCamLeverHandle", [(0, 1.3, .1), (0, 1.5, 1.2), (0, 1, .8)])      # 抽掉上軸、鉸銷、定位銷後，由窗口往後上方拿出
    A.after("CA_MoldCamLeverHandle", "CA_MoldCamStopPin", "CA_MoldCamHingePin")
    A.unit("泵托架", ["CA_PumpBracket"], [(-1.0, 0, 0), (0, 0, 1)])          # 兩支定位銷先往左退出立柱的座
    # 拉桿螺栓、下短軸先拆；副桿連滾子上提 .80（.77 過不了滑座後爪、.82 太靠近主桿）離開滑座的叉口，往前一點離開主桿，抬過推出滑片，再往前、往上
    A.unit("鑄模凸輪副桿", ["CA_MoldCamAux"], [(0, 0, .80), (0, -.78, 0), (0, 0, 3.0), (0, -2.0, 0), (0, 0, 1)])
    # 鉸銷抽掉、托架拿走後，主桿往右 .85（滾子離開溝槽、下端到滑座叉口的右邊，還沒碰到第 10 號凸輪），往上提，再往前由泵桿右臂的前面拿出
    A.unit("鑄模凸輪桿", ["CA_MoldCamLever"], [(.85, 0, 0), (0, 0, 3.5), (0, -.9, 0), (0, 0, 1)])
    up = tuple(float(c) for c in tn((0, 0, 1)))
    A.unit("柱塞與鍋蓋", ["CA_Plunger", "CA_PlungerRod", "CA_PotCover"], [up])       # 柱塞比蓋上的槽寬，連蓋一起往上抽
    # 鍋（連模滑座）往前拿不必宣告：鍋桿、平衡彈簧留在原位，由規劃器自己找出能一起走的一塊
    A.unit("鍋桿", ["CA_PotLever", "CA_PotEyebolt"], [(0, -.05, .35), (0, -1, 0)])          # 先抬離平衡彈簧與鍋凸輪
    A.unit("保持桿托板", ["CA_PumpRetainBracket"], [(0, 0, 3.0), (0, -1, 0)])        # 連襯套、支撐螺絲直直往上拿，螺帽已由下面先退
    A.unit("鍋平衡彈簧座",["CA_PotSpringBase"], [(0, 0, 2.1), (-2.1, 0, 0), (0, -1, 0)])


def build(A):
    psi = _turning(A)
    _gear_arm(A)
    _slide(A)
    _disk(A, psi)
    _blocks(A)
    ja, cr = _pot(A)
    _pot_lever(A, ja)
    _brackets(A)
    _pump(A, cr)
    _mold_lever(A)
    _electric(A, ja)
    _screws(A)
    _oils(A)
    _metal(A, cr)
    _takedown(A)
