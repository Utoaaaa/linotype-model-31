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
    """模盤齒輪臂（EP31 #31，鎖在左支架）與支座（#32，鎖在底座）。"""
    ye = AY - 9.98                          # 後軸承後端面
    top = ARMB + 2.10
    f0, f1 = yd(1.974), yd(3.394)           # 前軸承前後端面
    yb = AY - 5.94                          # 與左支架的接合面
    fx, fy = FOOT_XY
    a = A.add("CA_MoldGearArm", [
        g.box(-14.55, -12.30, f0 - .03, ye - .07, ARMB, top),
        ycyl(LX, LZ, f0, f1, .92), g.box(-14.05, -12.52, f0 + .07, f1 - .10, LZ, ARMB + .2),
        ycyl(LX, LZ, ye - 1.62, ye, .92), g.box(-14.05, -12.52, ye - 1.52, ye - .10, LZ, ARMB + .2),
        ycyl(SX, SZ, ye - 1.62, ye, .85), g.box(-12.6, -10.7, ye - 1.52, ye - .10, ARMB, SZ + .75),
        g.box(-15.55, -14.40, ye - 3.02, ye - .10, ARMB - .70, top),
        g.ex("x", [(ye - 1.52, ARMB - .90), (ye + 2.58, SZ - 5.4), (yb - .01, SZ - 5.4), (yb - .01, SZ - .8), (ye - .42, top), (ye - 1.52, top)], -15.55, -14.72),
        g.box(-15.55, -13.88, yb - .66, yb, SZ - 5.4, SZ - .8),
        g.box(-12.80, -11.50, ye - 4.62, ye - 2.82, ARMB - .04, ARMB + 1.1)],
        at=(-14.8, yb - .06, SZ - 3.1), minus=[g.box(-15.0, -12.74, f0 + 1.92, ye - 3.42, ARMB + .45, top - .42)],
        cast=dict(fillet=.22, round_=.08, voxel=.08))
    for x, z, r in ((LX, LZ, .5), (SX, SZ, .475)):
        A.cut(a, yhole(x, z, f0 - 2, ye + 2, r + .125, 40), ycyl(x, z, ye, ye + .5, 1.6), ycyl(x, z, ye - 2.42, ye - 1.62, 1.05))
        for p, q in (((f0, f1), (ye - 1.60, ye - .02)) if x == LX else ((ye - 1.62, ye - .86), (ye - .74, ye))):
            A.add("CA_PinionBearing", ycyl(x, z, p, q, r + .124, n=40, ch=.02, bore=r + .002), (x, (p + q) / 2, z), parent=a, bearing=1)
    A.cut(a, g.box(-16, -10, f0 - .5, f0, LZ - 2, top + 1), g.box(-16, -13.5, yb - .06, yb + .3, SZ - 6, SZ), g.box(-13.0, -11.0, ye - 5, ye - 2.5, ARMB - .5, ARMB - .05))
    A.fuse("FR_CamBracketL", g.box(-15.50, -14.05, yb - .12, yb + 3.94, SZ - 5.3, SZ - .9))
    A.cut("FR_CamBracketL", g.box(-16.5, -13.0, yb - 1.1, yb - .06, SZ - 6.3, SZ + .2))
    B = P.BASE_TOP
    zf = DZ - 6.64                          # 支撐螺絲螺帽座面
    s = A.add("CA_MoldGearArmSupport", [
        g.box(-13.25, -11.45, ye - 5.22, ye - 1.72, B - .06, B + .90), g.box(-12.55, -11.50, ye - 4.62, ye - 2.82, B + .4, ARMB),
        g.ex("x", g.thick([(ye - 3.42, zf - 1.1), (fy + 5.7, zf - .6), (fy, zf - .6)], [1.5, 1.1, 1.0]), -12.45, -11.65),
        g.cyl((fx, fy, zf - 1.25), (fx, fy, zf + .05), .55)],
        at=(-12.2, ye - 3.72, B), cast=dict(fillet=.25, round_=.08, voxel=.08))
    A.cut(s, g.box(-14, -11, ye - 6, ye - 1, B - .8, B), g.box(-14, -11, ye - 6, ye - 1, ARMB - .05, ARMB + 1), g.box(-12.6, -10.8, fy - .8, fy + .8, zf, zf + .7),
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
def _nose():
    """鑄模凸輪桿前端圓柱（帶動滑座）的位置：桿擺到最前時正好走 REST。"""
    a = K.MS.PIVOT[0] - (K.MS.ROLL0[0] - 2.95)
    th = -math.radians(min(K.MS.lever(t) for t in KS))
    return K.MS.PIVOT[0] - a, K.MS.PIVOT[1] - (REST + a * (1 - math.cos(th))) / math.sin(th)


NOSE = _nose()
NOSE_R = .30


def _slide(A):
    zd = lambda v: DZ + v
    ya, yr = yd(3.144), NOSE[0] + .57       # 前臂後面、滑座後端
    arm0, arm1 = yd(2.094), yd(3.144)       # 前臂（模盤後方）
    nz = NOSE[1]
    s = [g.ex("y", [(XC - .06, zd(-3.74)), (XC - .06, zd(4.01)), (1.44, zd(3.71)), (1.44, zd(-3.44))], ya, yr),
         g.box(.80, 1.6, ya, yr, zd(2.98), zd(3.69)), g.box(.80, 1.6, ya, yr, zd(-3.42), zd(-2.94)),
         g.box(-.30, .78, arm0, yd(4.394), zd(-3.42), zd(3.69)),
         g.box(-8.8, .5, arm0, arm1, zd(-2.14), zd(1.96)), ycyl(DX, DZ, yd(1.80), arm1, 2.45, n=64),
         g.ex("y", g.thick([(DX - 2.9, zd(1.06)), (DX - 4.9, zd(3.06)), (DX - 6.85, zd(4.28))], [2.0, 1.4, 1.3]), arm0, arm1),
         g.ex("y", g.thick([(DX - 2.9, zd(-1.14)), (DX - 4.7, zd(-2.94)), (DX - 6.62, zd(-4.64))], [2.0, 1.4, 1.3]), arm0, arm1),
         # 叉口由下滑條往上伸：推出片、推出連桿都在它上方通過
         g.box(-1.52, 1.6, yr - 1.20, yr, zd(-3.90), zd(-2.94)), g.box(-1.52, -1.0, yr - 1.20, yr, zd(-3.90), nz + .71)]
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
          ycyl(DX, DZ, arm0 - 1, yd(1.809), 2.7, n=64), g.box(-2, XC, yr - .02, yr + .4, zd(-5.3), zd(5)),
          g.box(-1.02, .79, yr - 1.62, yr + .4, zd(-2.9), zd(2.95)))
    A.cut(it, g.box(.90, 3.2, yr - .60, yr + 1, zd(-5.3), zd(5.7)))     # 讓開凸輪 10
    A.cut(it, g.box(-1.6, -.9, NOSE[0] - NOSE_R - .003, NOSE[0] + NOSE_R + .003, nz - .42, nz + 1.3))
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
LEG_L, LEG_R = (-11.20, -9.62), (.20, 1.78)
LUG_L, LUG_R = (-6.20, -5.50), (-1.50, -.60)                # 鍋桿軸耳座：不可進入凸輪 6 的道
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
        # 鍋套以下較薄，讓開夾口閉合桿
        return hub + [g.ex("x", w, -10.95, -9.98), g.common(g.ex("x", w, -10.5, -9.72), g.box(-12, -9, PY - 4, PY + 4, JB + .1, JB + 9))]
    w = g.thick([(y + .3, z + .3), (y + 3.5, z + 5.2), (PY - 1.2, JB - 1.55)], [1.9, 1.6, 1.6], 5)
    return hub + [g.ex("x", w, .24, 1.42), g.box(-1.95, 1.42, PY - 1.35, PY + 1.35, JB - .95, JB - .03), g.box(.24, 1.42, PY - 1.9, PY + 1.35, JB - 1.7, JB - .4)]


def _pot(A):
    y3, y4 = MY + 1.944, MY + 3.444     # 喉道折點
    z0 = WELL_Z[0]
    outer = [(WY, z0 - .29, z0 + 1.31, 1.0), (WY - 4.01, z0 + .16, z0 + 1.86, 1.6), (y4, MZ - 2.81, MZ - 1.11, 2.6),
             (y3, MZ - 1.56, MZ + .14, 2.85), (MY + MP_T - .1, MZ - 1.11, MZ + .42, 2.75)]
    inner = [(WY, z0 + .21, z0 + .91, .35), (WY - 4.01, z0 + .66, z0 + 1.26, 1.0), (y4, MZ - 2.26, MZ - 1.66, 2.2),
             (y3, MZ - 1.01, MZ - .46, 2.5), (MY + MP_T - .2, MZ - .36, MZ + .09, 2.58)]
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
                 (DX, PY, JB), "CA_PotLeg_001", [zcyl(PY, JB + .35, JT + 1, 4.36), stations([(MY, z0 + .6, z0 + 4.2, 2.45), (PY - 3.4, z0 + .3, z0 + 4.2, 2.45)])],
                 cast=dict(fillet=.25, round_=.08, voxel=.11))
    A.cut(ja, *[tilt(m) for m in (g.box(-12, 4, PY - 7, PY + 3.85, JT - .25, JT + 2), xhole(lp, -7, 2, .377, 32), xhole(EP, -6, -2, .252, 28),
                                  g.box(-9.99, -9.70, PY - 2, PY + 2, JB, JB + 5), g.box(-2.5, .3, PY - 2, PY + 2, JB - .5, JB - .05),
                                  g.box(xe - .36, xe + .36, EP[0] - .7, EP[0] + .7, EP[1] - .7, JB - .02),
                                  zcyl(PY, JT - .30, JT + .3, 4.52))])          # 坩堝凸緣的座面
    leg2 = A.add("CA_PotLeg", [tilt(m) for m in _leg(1)], tp((1.0, *PV)), R0, ja, cast=dict(fillet=.25, round_=.08, voxel=.09))
    # 腳的軸孔、軸套與八支調整螺絲（箱形軸承座，LMP p.152）
    for it, (x0, x1) in ((leg, LEG_L), (leg2, LEG_R)):
        A.cut(it, xhole(PV, x0 - 1, x1 + 1, .862, 40), xcyl(PV, x0 - 1, x0, 2.2), xcyl(PV, x1, x1 + 1, 2.2))
        A.add("CA_PotLegBushing", tilt(xcyl(PV, x0 + .02, x1 - .02, .860, n=40, ch=.02, bore=P.SHAFT_D["vise"] / 2 + .002)),
              tp(((x0 + x1) / 2, *PV)), R0, it, bearing=1)
        for a in (0, 90, 180, 270):
            n = np.array((0, math.cos(math.radians(a)), math.sin(math.radians(a))))
            p = np.array(((x0 + x1) / 2, *PV)) + n * (.863 + 1.3125)
            s = A.screw("CA_PotLegScrew", .375, 1.3125, tp(p), tn(-n), "sq", into=it, parent=it, hh=.25, hd=.42)
            if a == 90:                     # 朝上的一支：退出螺孔後往前拿，上方有模滑座
                A.route(s.name, [tuple(np.asarray(tn(n)) * 1.40), (0, -1, 0)])
        # 軸承座下緣的蓋（F-570），兩支螺絲（F-6220）
        xm, zc = (x0 + x1) / 2, PV[1] - 1.283
        cp = pot_add(A, "CA_PotLegCap", g.box(x0 + .02, x1 - .02, PV[0] - 1.24, PV[0] + 1.24, zc - .20, zc), (xm, PV[0], zc), it, bevel=.03)
        A.cut(cp, tilt(g.hole((xm, PV[0], zc - 1), (xm, PV[0], zc + 1), .20, 20)))
        for s in (-1, 1):
            A.screw("CA_Screw", .25, .625, tp((xm, PV[0] + s * 1.02, zc - .20)), tn((0, 0, 1)), "fil", through=[cp], into=it, parent=cp)
    A.cut(leg, tilt(g.box(-9.70, -8, PY - 2, PY + 2, JB, JB + 6)))
    A.cut(leg2, tilt(g.box(-3, 1.6, PY - 2, PY + 2, JB - .05, JB + .5)))
    for dy, dz in ((-.85, 1.2), (.85, 1.2), (0, 3.6)):
        A.screw("CA_Screw", .5, 1.30, tp((-10.40, PY + dy, JB + dz)), tn((1, 0, 0)), "hex", through=[leg], into=ja, parent=ja, spot=.7)
    for x, dy in ((-1.55, -.8), (-1.55, .8), (-.8, 0)):
        A.screw("CA_Screw", .5, 1.20, tp((x, PY + dy, JB - .95)), tn((0, 0, 1)), "hex", through=[leg2], into=ja, parent=ja, spot=.5)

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

    # 噴口板
    us = np.linspace(-2.72, 2.72, 23)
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
    # 前段：方形罩，往前蓋到噴口後面、兩側與前壁往下包住喉道（C52 p.80 F-3640）。停止桿 BB-567（05）橫過的地方留一道槽
    ya, yb, hw = PY - 4.46, PY - 7.27, 2.95
    hood = g.ex("x", g.fillet([(ya, JT + .62), (yb, JT + .62), (yb, JT - .70), (ya, JT - 1.0)], [0, .45, 0, 0]), DX - hw, DX + hw)
    hood = g.cut(hood, g.box(DX - hw + .15, DX + hw - .15, yb + .15, ya + 1, JT - 2, JT + .47))
    sill = g.cut(g.box(DX - hw, DX + hw, ya - .25, PY - 3.0, JT + .006, JT + .19), g.cyl((DX, PY, JT - 1), (DX, PY, JT + 1), 4.1, 96))
    co = g.union(co, hood, sill)
    co = g.union(co, g.cut(g.box(DX - 3.22, DX - .72, yc - 2.30, yc + 2.30, JT + .12, zt), g.box(DX - 3.05, DX - .95, yc - 2.1, yc + 2.1, JT - .5, JT + 2)),
                 g.cut(at(lid, JT + .12, zs), at(pit, JT - .5, JT + 2)),
                 *[g.ex("y", g.hull_circles([(xh, zh, .19), (DX - 3.25, JT + .31, .17)]), yc + a, yc + b) for a, b in ((-1.93, -1.55), (1.55, 1.93))])
    co = pot_add(A, "CA_PotCover", g.cut(co, yhole(xh, zh, yc - 3, yc + 3, .1265, 24)), (DX, PY, JT), ja, bevel=.02)
    plate = [(-3.20, -2.375), (-.15, -2.375), (-.15, -1.75), (-.70, -1.10), (-.70, 2.375), (-3.20, 2.375)]
    s1, dh = np.array((DX - 1.90, yc - .10, 0)), np.array((-.45, -.893, 0))
    s2 = s1 - dh * .5
    fl = g.union(g.extrude(g.fillet(g.ccw(plate), .10), zt + .003, zt + .10).move(DX, yc, 0),
                 *[q for a, b in ((-1.52, -1.15), (1.15, 1.52)) for q in (g.cyl((xh, yc + a, zh), (xh, yc + b, zh), .17, 28), g.box(xh, DX - 3.05, yc + a, yc + b, zt + .02, zt + .12))],
                 g.rod([s1 + (0, 0, zt + .05), s1 + (0, 0, zt + .58), s2 + (0, 0, zt + .58), s2 + (0, 0, zt + .05)], .06, .20, 14))       # 套手把的線環
    fl = pot_add(A, "CA_PotCoverFlap", g.cut(fl, yhole(xh, zh, yc - 3, yc + 3, .1265, 24)), (DX - 1.95, yc, zt), co, bevel=.012)
    A.pin("CA_PotCoverPin", .25, tp((xh, yc - 1.9375, zh)), tp((xh, yc + 1.9375, zh)), parent=co)
    zr, far = zt + .172, s1 + dh * 3.9                           # 手把平放在蓋板上，一圈套在線環的腳上
    loop = lambda c, a0: g.rod([c + (.28 * math.cos(w), .28 * math.sin(w), zr) for w in np.radians(np.arange(a0, a0 + 331, 15))], .07, 0, 12)
    q0 = math.degrees(math.atan2(dh[1], dh[0]))
    pot_add(A, "CA_PotCoverHandle", g.union(loop(s1, q0), loop(far, q0 + 180), g.rod([s1 + dh * .24 + (0, 0, zr), far - dh * .24 + (0, 0, zr)], .07, 0, 12)), s1 + (0, 0, zr), fl, bevel=0, handle=1)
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

    # 熔鉛（示意）：液面薄片，與喉道內隨柱塞前進的熔鉛
    zl = JT - .62
    A.cut(cr, tilt(zcyl(PY, zl - .02, zl + .06, 3.60)))
    ba = g.cut(g.cyl((DX, PY, zl), (DX, PY, zl + .04), 3.594, 96), g.box(DX - .45, DX + .45, WY - 1.0, WY + .6, zl - 1, zl + 1))
    pot_add(A, "CA_MetalBath", ba, (DX, PY, zl), cr, bevel=0, mat="TypeMetal", schematic=1)
    q = np.array(sorted(inner))

    def flow(u):
        """喉道內的熔鉛：u＝1 時到噴口板背後。"""
        f = lambda v, j: float(np.interp(v, q[:, 0], q[:, j]))
        ys = [WY - 1.05, WY - 4.01, y4, y3, y3 + (MY + MP_T - y3) * u]      # 折點與喉道相同
        return tilt(stations([(v, f(v, 1) + .008, f(v, 2) - .03, f(v, 3) - .02) for v in ys]))
    fl = A.add("CA_MetalFlow", flow(.40), tp((DX, WY, z0)), R0, cr, bevel=0, mat="TypeMetal", schematic=1)
    A.shape(fl, "cast", _loc(fl, flow(.995)))
    A.drive(fl, "key:cast", "cam", lambda t: min(1.0, K.PUMP.f(t) / .8), KP)
    return ja, cr


# ── 鍋桿、滾子、鎖緊彈簧、眼螺栓、回位凸輪片 ─────────────────────
RET_AT = (206, 229)                    # 回位凸輪兩支螺絲的凸輪角


def _ret(t, e):
    """凸輪角 t 時鍋滾子中心往外 e 的點，換成凸輪軸上的 (半徑, 方位角)。"""
    v = np.array(POT.roll(t)) - (AY, AZ)
    return float(np.hypot(*v)) + e, math.atan2(v[1], v[0]) - math.radians(t)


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
    bolt = g.union(g.cut(g.cyl((xm - .34, *EP), (xm + .34, *EP), .48), xhole(EP, -6, -2, .252, 28)), g.cyl(ax(.42), ax(L + 1.55), .25, 28, ch=.03),
                   g.nut_ring(ax(seat - .30), un, .249, .26, .40), g.cyl(ax(seat - .05), ax(seat), .62, 36),
                   g.nut_ring(ax(back + .04), un, .249, .40, .40), g.cyl(ax(back + .014), ax(back + .06), .62, 36))
    bo = A.add("CA_PotEyebolt", ee(bolt), tp((xm, *EP)), R0, ja, bevel=0)
    A.drive(bo, "rx", "cam", lambda t: beta(t) - b1, KP)
    A.turn(bo, XAX)
    A.pin("CA_PotEyeboltPin", .5, tp((xm - .73, *EP)), tp((xm + .73, *EP)), through=[], parent=ja)
    m0 = ee(g.Mesh([ax(seat)], [])).v[0]
    A.spring("CA_PotLeverSpring", bo, m0, it, fp(ax(face - .026)), 1.3125 - .25, .25, 5.5, {"cam": KP}, ends="closed")

    # 平衡彈簧：座在底座，托住鍋套中央下方（夾口閉合桿與齊行桿之間的空位）
    sx, sy = DX - .5, PY - .6
    top = tp((sx, sy, JB - .07))                                    # 鍋套底面相對彈簧會傾斜，留一點間隙
    zs = P.BASE_TOP + .30
    A.fuse("FR_Base", g.cyl((sx, top[1], P.BASE_TOP - .5), (sx, top[1], zs + .20), 1.05))
    # 鍋往前擺時彈簧跟著前傾約 7°：座面後半沿端圈的螺旋往後升、托住彈簧，前半往前斜下 12° 讓開
    yc = top[1] + .143
    A.cut("FR_Base", g.ex("x", [(yc - 1.5, zs - .271), (yc, zs + .048), (yc + 1.2, zs + .117),(yc + 1.2, zs + .6), (yc - 1.5, zs + .6)],
                          sx - 1.3, sx + 1.3))
    A.spring("CA_PotBalanceSpring", "FR_Base", (sx, top[1], zs), ja, top, 1.45, .17, 11, {"cam": KP}, ends="closed")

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
PP, MP = K.PUMP.PIVOT, K.MS.PIVOT       # 下軸：泵桿；上軸：鑄模凸輪桿
MID_ARM = (-3.28, P.LANE_EJ[0] - .47)      # 中間臂的軸轂：右端讓開推出桿的 pawl 彈簧（掛在推出桿道左側 .4）
END_ARM = (-7.48, -6.72)                # 左端臂：只承上軸（下軸到這裡會碰凸輪 6）
SUP_X = FR.LEG_XO[0] - .05              # 支撐托架與拱架的接合面
SPR_L = 12.65                           # 泵彈簧 B-911 裝上時兩鉤間距（自由長約 11.8：全長 12 1/4 減兩端線徑）
XSPR, YSPR = 4.45, -3.20                # 泵彈簧上端（立柱內）：讓開推出片導座、傳送軸、移轉彈簧
HOOK_XY = (3.55, -2.75)                 # 調整螺帽座（底座圓筒內）


def _brackets(A):
    c, y1 = "FR_Column", CY1
    zb = PP[1] - .16                        # 左段橫梁頂：泵桿從它上面通過
    z0, zt = zb - 1.75, MP[1] + 2.6
    ya = y1 + .15
    f0, f1 = XC + .12, XC + 2.42            # 凸緣左右緣（右邊留出支撐托架螺栓頭與扳手的空間）
    xf, tf = (f0 + f1) / 2, .95
    mx = sum(MID_ARM) / 2
    ztop = MP[1] + .75
    web = g.ex("y", [(MID_ARM[0], z0), (f0 + .3, z0), (f0 + .3, zt - .35), (.9, zt - .35), (MID_ARM[0], ztop)], ya, ya + .55)
    rim = g.ex("y", g.thick([(MID_ARM[0], ztop - .2), (.9, zt - .55), (f0 + .3, zt - .55)], .42), ya, y1 + 1.15)
    ym = y1 + 1.0
    b = A.add("CA_PumpBracket", [
        g.ex("y", g.rrect(f0, z0, f1, zt, .40), y1 - .06, y1 + tf), web, rim,
        # 左段橫梁：槽形，開口朝後
        g.box(END_ARM[0], f0 + .3, ya, ya + .55, z0, zb), g.box(END_ARM[0], f0 + .3, ya, y1 + 1.95, z0, z0 + .45),
        g.box(END_ARM[0], f0 + .3, ya, y1 + 1.95, zb - .42, zb),
        # 中間臂：板狀，同時承上、下兩軸
        g.ex("x", g.hull_circles([(ym, z0 + .62, .62), (*PP, .70), (*MP, .76), (ym, ztop - .62, .62)]), mx - .30, mx + .30),
        xcyl(PP, *MID_ARM, .74), xcyl(MP, *MID_ARM, .82),
        # 左端臂
        g.ex("x", g.thick([(ym + .1, zb - .75), (MP[0] - 1.2, (zb + MP[1]) / 2 + .2), MP], [1.5, 1.15, 1.2]), END_ARM[0] + .12, END_ARM[1] - .12),
        xcyl(MP, *END_ARM, .82)],
        (xf, y1, (z0 + zt) / 2),
        # 只在上緣開一個長窗，其餘是整片腹板（C52 p.102 A-735）
        minus=[g.ex("y", g.fillet([(MID_ARM[0] + 2.2, MP[1] - .15), (f0 - .9, MP[1] - .15), (f0 - .9, zt - 1.25), (1.05, zt - 1.25), (MID_ARM[0] + 2.2, ztop - .60)], .30), y1 - .5, y1 + 1.0)],
        cast=dict(fillet=.24, round_=.08, voxel=.085))
    A.cut(b, g.box(f0 - .4, f1 + .5, y1 - .6, y1, z0 - .4, zt + .4), xhole(PP, MID_ARM[0] - .1, MID_ARM[1] + .1, .502, 36))
    for x0, x1 in (MID_ARM, END_ARM):
        A.cut(b, xhole(MP, x0 - .1, x1 + .1, .502, 36), *[g.box(p, q, ym + 1.8, PP[0] + 1.0, zb - 1.5, MP[1] + 1.6) for p, q in ((x0 - .16, x0), (x1, x1 + .16))])
    # 立柱背面的接合座面；兩支 3/4 吋螺栓與兩支 3/8 吋定位銷（EP5 步驟 18）
    A.pad(c, (xf, y1, (z0 + zt) / 2), (0, 1, 0), (f1 - f0, zt - z0), .5, sides=(1, 0, 0))
    for z, L in ((zt - .85, 3.625), (z0 + .85, 2.25)):
        A.fuse(c, ycyl(xf, z, y1 + tf - L - .35, y1 - .3, .72))
        A.screw("CA_PumpBracketBolt", .75, L, (xf, y1 + tf, z), (0, -1, 0), "hex", through=[b], into=c, parent=b, hh=.48, spot=.7)
    for x, z in ((xf + .68, zt - 2.1), (xf - .68, z0 + 2.1)):
        p, q = (x, y1 + tf, z), (x, y1 + tf - 2.0, z)
        A.fuse(c, ycyl(x, z, q[1] - .25, y1 - .3, .45))
        A.pin("CA_PumpBracketPin", .375, p, q, parent=b)
        for it in (b, c):
            A.cut(it, yhole(x, z, q[1] - .05, y1 + tf + .06, .188, 20))

    # 支撐托架：貼在拱架左腿外板上的方板，2×2 螺栓；下段往後承住兩軸右端，斜肋由板頂斜下到上軸轂、往外漸高（EP31 Figs. 1、7；C52 p.103）
    s0, s1 = SUP_X - .70, SUP_X
    lip = FR.FOOT_RIB["lip"][1]             # 腿外板後緣
    p0, p1, zs0, zs1 = y1 + .16, lip - .05, 41.30, 47.30
    ra, rb = np.array(((p0 + p1) / 2, zs1 - .12)), np.array(MP)
    rl_ = float(np.hypot(*(rb - ra)))
    ru = np.array((0, *(rb - ra))) / rl_
    rib = g.extrude(g.ccw([(0, -.3), (rl_, -.3), (rl_, .84), (rl_ - .8, .84), (0, .22)]), -.18, .18).xf(np.stack([ru, (-1, 0, 0), np.cross(ru, (-1, 0, 0))], 1), (s0, *ra))
    s = A.add("CA_PumpBracketSupport", [
        g.ex("x", g.fillet(g.ccw([(p0, zs0), (p1, zs0), (p1, zs1), (p0, zs1)]), .45), s0, s1 + .06),
        # 各塊的前後面錯開一點：全部共面時聯集會漏掉大半（後面會一起切平在 s1）
        g.ex("x", g.hull_circles([(p1 - .85, zs0 + 1.9, .80), (*MP, .80), (p0 + 1.6, zs0 + .5, .48)]), s0 + .004, s1 + .05),
        g.ex("x", g.thick([MP, PP], [1.35, 1.2]), s0 + .008, s1 + .04), xcyl(PP, s0 - .03, s1 + .03, .74), rib, xcyl(MP, s0 - .88, s1 + .02, .82)],
        (SUP_X, (p0 + p1) / 2, (zs0 + zs1) / 2), cast=dict(fillet=.20, round_=.07, voxel=.075))
    A.cut(s, g.box(s1, s1 + .5, p0 - 1, MP[0] + 1.5, PP[1] - 1.5, zs1 + 1.2), xhole(MP, s0 - 1, s1 + .5, .502, 36),
          xhole(PP, s0 - 1, s1 + .5, .502, 36), g.box(s0 - .3, s0, PP[0] - 1.2, PP[0] + 1.2, PP[1] - 1.2, PP[1] + 1.2),
          g.box(s0 - 1.1, s0 - .85, MP[0] - 1.2, MP[0] + 1.2, MP[1] - 1.2, MP[1] + 1.2))
    A.pad("FR_Arch", (SUP_X, (p0 + p1) / 2, (zs0 + zs1) / 2), (-1, 0, 0), (p1 - p0, zs1 - zs0), .30, sides=(0, 1, 0))
    for y in (p0 + .69, p1 - .60):          # BB-122 5/8-11×1 3/4（C52 p.103）
        for z in (zs1 - .75, zs0 + 1.15):
            A.fuse("FR_Arch", xcyl((y, z), SUP_X + .2, SUP_X + 1.30, .58))      # 腿外板只有 .55 吋厚，牙孔處背後加凸台
            A.screw("CA_PumpSupportBolt", .625, 1.75, (s0, y, z), (1, 0, 0), "hex", through=[s], into="FR_Arch", parent=s, hh=.40, hd=.9375, spot=.6)

    xr = SUP_X + .02
    A.add("CA_MoldCamLeverShaft", xcyl(MP, xr - 13.5625, xr, .5, n=36, ch=.03), (-1, *MP), parent=b, bevel=0)


# ── 泵桿、柱塞、泵彈簧 ───────────────────────────────────────
LATCH_X = (DV.LATCH_CAM_X[0] - .063, DV.LATCH_CAM_X[0] + .034, P.CAM_X[8][0] - .030)    # 扣件 BB-210：轂左面、尖端左面、右面。尖端走泵凸輪右面與鍋凸輪輪緣左面之間的縫
LATCH_R = DV.LATCH_CAM_R + .012         # 扣件扳下、滾子在凸輪高處時，尖角離凸輪軸的距離（C-807 上緣再高 .012）


LATCH_PV = (K.PUMP.ROLL[0] + .35, K.PUMP.ROLL[1] + 1.72)        # 扣件樞軸（滾子臂右面、滾子上方）
LATCH_TIP = (2.12, .16)                 # 尖角在扣件上的位置：沿桿、橫向


def _latch_down():
    """扳下時桿的方位（弧度）：尖角落在離凸輪軸 LATCH_R 處。"""
    ax, rc = np.array(K.AX) - LATCH_PV, math.hypot(*LATCH_TIP)
    return math.atan2(ax[1], ax[0]) - math.acos((ax @ ax + rc ** 2 - LATCH_R ** 2) / (2 * math.hypot(*ax) * rc)) - math.atan2(LATCH_TIP[1], LATCH_TIP[0])


def latch(t, down=True):
    """快速落下扣件的姿態覆寫值 {物件: {通道: 值}}（情境檢查用，可傳給 A.fk／collide 的 over）。

    down＝False：停放（空的覆寫）。down＝True：扣件扳下；t 為凸輪角，C-807 在扣件下面時泵桿、柱塞桿、柱塞都停在被撐住的位置。
    """
    if not down:
        return {}
    qd, M = _latch_down(), K.PUMP
    e = np.subtract(PP, LATCH_PV)
    o = {"CA_PumpLeverLatch": {"rx": K.wrap(math.degrees(qd - math.atan2(e[1], e[0])))}}
    d, f = np.array((math.cos(qd), math.sin(qd))), np.array((-math.sin(qd), math.cos(qd)))
    end = np.concatenate([np.linspace(a, b, 400) for a, b in ((LATCH_TIP, (2.12, -.02)), ((2.12, -.02), (1.72, -.26)))])      # 扣件前端的輪廓（沿桿、橫向）
    end = np.array(LATCH_PV) + end[:, :1] * d + end[:, 1:] * f
    a0 = DV.LATCH_CAM_AZ - DV.LATCH_CAM_T + t

    def held(a):
        """泵桿轉到 a 時扣件前端會不會進到 C-807 裡。"""
        s, c = math.sin(math.radians(a)), math.cos(math.radians(a))
        v = (end - PP) @ np.array(((c, s), (-s, c))) + PP - K.AX
        az = (np.degrees(np.arctan2(v[:, 1], v[:, 0])) - a0) % 360
        return bool(((az <= math.degrees(2.4 / DV.LATCH_CAM_R)) & (np.hypot(*v.T) < DV.LATCH_CAM_R)).any())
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
    return o


def _pump(A, cr):
    M = K.PUMP
    pn, rl = M.PIN, M.ROLL
    xl, xr = (DX - .72, DX - .40), (DX + .40, DX + .72)         # 叉的兩側
    v = np.subtract(pn, PP) / np.hypot(*np.subtract(pn, PP))
    on = lambda s: tuple(np.array(PP) + v * s)
    Lp = float(np.hypot(*np.subtract(pn, PP)))
    mid = on(Lp - 1.9)
    fork = lambda x: g.ex("x", g.thick([mid, pn], [1.0, .95]), *x)
    rx = (P.CAM_X[7][0] + .01, P.CAM_X[7][0] + .23)             # 滾子臂：薄，讓滾子同時壓在凸輪本體與右半的凸輪片上
    web = g.ex("x", g.thick([on(2.0), on(Lp - 2.4)], [.45, .40]), -7, -3)
    lt, qd = np.array(LATCH_PV), _latch_down()                  # 快速落下扣件的樞軸、扳下的方位：凸輪面一降，扣件就壓在 C-807 上
    dn, fr = np.array((math.cos(qd), math.sin(qd))), np.array((math.sin(qd), -math.cos(qd)))
    stop = lt + dn * .30 + fr * (.26 + .002 + .13)              # 止擋凸台：片的推力會把扣件往前推，由它擋住
    lev = [xcyl(PP, -5.72, -3.95, .86), g.ex("x", g.thick([PP, on(4), mid], [1.3, 1.05, .9]), xl[0], xr[1]),
           fork(xl), fork(xr), xcyl(pn, *xl, .52), xcyl(pn, *xr, .52),
           g.ex("x", g.thick([PP, (rl[0] + .4, rl[1] + 2.0), rl], [1.2, .95, .95]), *rx), xcyl(lt, rx[0] + .05, LATCH_X[0] + .05, .36)]
    it = A.add("CA_PumpLever", lev, (-5, *PP), parent="CA_PumpBracket", cast=dict(fillet=.18, round_=.07, voxel=.075),
               minus=[g.cut(web, g.box(xl[0] + .30, xr[1] - .30, -30, 30, 20, 60))])
    A.cut(it, xhole(PP, -7, -3, .502, 36), xhole(pn, -6, -3, .252, 28), g.box(xl[1], xr[0], pn[0] - 1.2, pn[0] + 1.3, pn[1] - 1.5, pn[1] + 1.2),
          g.box(rx[1], rx[1] + 1, rl[0] - 1.12, rl[0] + 1.12, rl[1] - 1.12, rl[1] + 1.12), xcyl(PP, -6.7, -5.72, 1.3))
    A.drive(it, "rx", "cam", M.lever, KP)
    A.turn(it, XAX)
    r = A.add("CA_PumpCamRoll", g.cut(xcyl(rl, rx[1] + .02,P.CAM_X[7][1] - .03, M.ROLL_R, ch=.03), xhole(rl, -7, -3, .252, 28)), (-5, *rl), None, it, bevel=0)
    A.drive(r, "rx", "cam", lambda t: K.spin(7, t), SPIN)
    A.turn(r, XAX)
    A.pin("CA_PumpCamRollPin", .5, (rx[0] + .01, *rl), (P.CAM_X[7][1] - .04, *rl), through=[it], parent=it, fit=.001)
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
    A.cut(it, g.box(xs, xs + .6, lt[0] - .6, lt[0] + .6, lt[1] - .6, lt[1] + .6), xhole(lt, xs - .5, xs + .1, .158, 24))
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
    e = (b - a) / np.linalg.norm(b - a)
    rod = g.union(g.cyl(a + e * .3, b - e * .2, .25, 28), xcyl(pn, xl[1] + .02, xr[0] - .02, .48), xcyl(b[1:], DX - .45, DX + .45, .36))
    rod = g.cut(rod, xhole(pn, -7, -2, .252, 28), xhole(b[1:], -7, -2, .189, 24))
    ro = A.add("CA_PlungerRod", rod, a, None, it, bevel=0)
    A.aim(ro, pl, b, {"cam": KP})
    A.pin("CA_PlungerRodPin", .5, (xl[0] - .04, *pn), (xr[1] + .02, *pn), parent=it)

    _pump_spring(A, it)
    _retain(A, it, xl, xr)


# ── 泵桿保持桿（EP31 步驟 55、Fig. 4 #2–5、Fig. 2 #6；C52 p.103 B-915）──────
# 凸輪面在高處時，桿的缺口肩坐在支撐螺絲尖上，泵桿掉不下來；C-807 的前緣推開靴，桿往前離開螺絲，泵桿才落下。
# 泵桿抬回後，小彈簧把桿往後拉回螺絲上方。位置由 EP31 Fig. 4 量得，整支往後移 .35 讓開鍋桿軸。
RR_P = (2.65, 38.95)                    # 上端樞軸（在泵桿上）
RR_X = (-5.16, -4.97)                   # 桿身：夾在泵桿的槽裡，右面讓開眼螺栓
RR_FX = (LATCH_X[1], LATCH_X[2] - .01)  # 靴的折彎段：走泵、鍋兩凸輪之間的縫，與扣件同一道
RR_FOOT = (3.15, 2.48, 2.00)            # 桿腳：後緣、缺口直面、前緣的 Y
RR_Z = P.BASE_TOP + .35                 # 托板頂面
RR_SHO, RR_TOE = RR_Z + .38, RR_Z - .10         # 肩、腳尖的高度
RR_SCR = (RR_FOOT[1] + .25, RR_SHO - .015)      # 支撐螺絲中心 Y、尖端 Z；「剛好自由」
RR_BODY = [(3.15, RR_SHO), (3.25, 21.2), (3.25, 33.0), (3.18, 33.4), (3.18, 35.8), (3.30, 36.3)] + \
    [(RR_P[0] + .68 * math.cos(q), RR_P[1] + .68 * math.sin(q)) for q in np.radians(np.arange(-5, 186, 10))] + \
    [(1.95, 36.3), (2.56, 35.6), (2.56, 33.0), (1.90, 32.5), (1.90, 21.2), (RR_FOOT[2], RR_TOE), (RR_FOOT[1], RR_TOE), (RR_FOOT[1], RR_SHO)]
RR_SHOE = [(2.05, 31.62), (3.40, 31.62), (4.55, 32.00), (5.12, 32.42), (5.40, 32.68), (5.62, 32.93), (5.655, 33.00), (5.63, 33.06), (5.54, 33.08), (3.40, 32.45), (2.05, 32.45)]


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
    """凸輪角 t 時，靴（C-807）與桿腳（螺絲）各自要求桿往前擺的最小角度（度，相對垂直的靜止位置）。"""
    lv = K.PUMP.lever(t)
    pv = np.array(K.rot(RR_P, lv, PP))
    a0 = DV.LATCH_CAM_AZ - DV.LATCH_CAM_T + t
    a1, r1 = a0 + math.degrees(2.4 / DV.LATCH_CAM_R), DV.LATCH_CAM_R + e
    mv = lambda m, q: (m - RR_P) @ np.array(((math.cos(q), math.sin(q)), (-math.sin(q), math.cos(q)))) + pv
    arc = np.linspace(math.radians(a0), math.radians(a1), 60)
    edge = [(r, math.radians(a)) for a in (a0, a1) for r in np.linspace(5.0, r1, 40)] + [(r1, a) for a in arc]
    cam = np.array([(AY + r * math.cos(a), AZ + r * math.sin(a)) for r, a in edge])
    y0, y1, zt = RR_SCR[0] - .15625 - 1.5 * e, RR_SCR[0] + .15625 + e, RR_SCR[1] + 1.5 * e
    scr = np.array([(y, zt) for y in np.linspace(y0, y1, 12)] + [(y0, z) for z in np.linspace(RR_Z, zt, 12)])
    ds, body = _dense(shoe), _dense(foot)

    def hit_cam(q):
        m = mv(ds, q)
        v = m - (AY, AZ)
        r, a = np.hypot(*v.T), (np.degrees(np.arctan2(v[:, 1], v[:, 0])) - a0) % 360
        return bool(((r < r1) & (r > 5.0) & (a < a1 - a0)).any() or _inside(cam, mv(np.asarray(shoe, float), q)).any())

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
    """整個循環的擺角 [(t, 度)]，負＝桿腳往前。桿被推開後由彈簧拉回，最快每度凸輪角 1 度。"""
    T = np.arange(110, 200.01, step)
    N = np.array([_retain_need(t, RR_SHOE, RR_BODY) for t in T])
    k = int(np.argmax(N[:, 1] > .2))                                # 桿腳第一次需要離開螺絲：那時靴一定要已經把桿推開
    assert N[k, 0] >= N[k, 1], f"泵桿開始落下（{T[k]}°）時保持桿還沒被推開：{N[k]}"
    q = N.max(1)
    for i in range(1, len(q)):
        q[i] = max(q[i], q[i - 1] - 1.0 * step)
    for i in range(len(q) - 2, -1, -1):                             # 靴一被碰到就推開：同樣限制斜率
        q[i] = max(q[i], q[i + 1] - 1.0 * step)
    return T, -q, N


def _retain(A, it, xl, xr):
    base = "FR_Base"
    T, q, _ = retain_swing()
    x0, x1 = RR_X
    xs = np.unique(np.concatenate([KP, T]))
    # 泵桿上的槽與有肩螺絲 B-897；泵托架橫梁後緣讓開桿身
    A.cut(it, g.box(x0 - .03, x1 + .03, RR_P[0] - .95, RR_P[0] + 1.0, RR_P[1] - 2, RR_P[1] + 2))
    A.cut("CA_PumpBracket", g.box(x0 - .16, x1 + .18, 1.35, 3.2, 35.5, 38.4))
    rod = A.add("CA_PumpRetainRod", g.cut(g.ex("x", g.ccw(RR_BODY), x0, x1), xhole(RR_P, x0 - 1, x1 + 1, .192, 28)), (x0, *RR_P), parent=it, bevel=.012)
    A.drive(rod, "rx", "cam", lambda t: float(np.interp(t, T, q, 0, 0)) - K.PUMP.lever(t), xs)
    A.turn(rod, XAX)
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
    # 開槽托板 B-904、襯套 B-899、支撐螺絲 B-900、鎖緊螺帽 E-2720；底座台面在下方開窗
    xm, (ys, zt) = (x0 + x1) / 2, RR_SCR
    slot = g.box(x0 - .03, x1 + .03, .64, RR_FOOT[1] + .004, P.BASE_TOP - 9, RR_Z + 1)
    pl = g.cut(g.ex("z", g.rrect(xm - .95, .38, xm + .72, 3.70, .18), P.BASE_TOP, RR_Z), slot)
    A.cut(base, g.ex("z", g.rrect(xm - .42, .56, xm + .42, 3.20, .20), P.BASE_TOP - 4.2, P.BASE_TOP + .3))
    A.cut(base, g.box(xm - .97, xm + .74, .36, 3.72, P.BASE_TOP, P.BASE_TOP + .3))
    pl = A.add("CA_PumpRetainBracket", pl, (xm, 2.2, P.BASE_TOP), parent=base, bevel=.015)
    bu = g.turned((xm, ys, RR_Z), (0, 0, -1), [(0, .235), (.35, .235), (.35, .33), (.70, .28), (1.05, .24)], 32)
    bu = g.cut(bu, g.hole((xm, ys, 30), (xm, ys, 10), .158, 24), slot)
    A.cut(pl, g.hole((xm, ys, 30), (xm, ys, 10), .236, 32))
    bu = A.add("CA_PumpRetainBushing", bu, (xm, ys, RR_Z), parent=pl, bevel=0)
    zh = RR_Z - 1.05 - .62
    A.screw("CA_PumpRetainSupportScrew", .3125, zt - zh, (xm, ys, zh), (0, 0, 1), "hex", parent=bu, hh=.21, hd=.50)
    A.add("CA_PumpRetainSupportNut", nut_mesh(.3125, .125, .50).move(xm, ys, RR_Z - 1.055 - .125), (xm, ys, RR_Z - 1.18), parent=bu, bevel=0)
    for x, y in ((xm - .72, .95), (xm - .72, 3.35), (xm + .55, 3.42)):      # F-810
        A.screw("CA_Screw", .25, .625, (x, y, RR_Z), (0, 0, -1), "fil", through=[pl], into=base, parent=pl)
    # 回位彈簧 G-183：桿左面的柱 D-1031 → 底座後方的眼 F-6746，把桿往後拉
    # 彈簧鉤在 X 與彈簧軸所在的面內，所以兩端都是垂直於 X 的眼片
    a, b = np.array((x0 - .30, 3.02, 23.2)), np.array((x0 - .30, 6.85, 19.45))
    w = (b - a) / np.linalg.norm(b - a)
    po = a - w * .16
    post = g.union(g.turned((x1 - .02, *po[1:]), (-1, 0, 0), [(0, .092), (x1 - x0 - .02, .092), (x1 - x0 - .02, .15), (x0 - a[0] + .22 - .08, .15), (x0 - a[0] + .22, .11)], 24),
                   g.ex("x", g.hull_circles([(*po[1:], .13), (*a[1:], .10)]), a[0] - .04, a[0] + .04))
    A.add("CA_PumpRetainSpringPost", g.cut(post, xhole(a[1:], a[0] - .3, x0 - .02, .040, 16)), po, parent=rod, bevel=0)
    A.cut(rod, g.hole((x0 - 1, *po[1:]), (x1 + 1, *po[1:]), .0925, 24))
    A.add("CA_PumpRetainSpringEye", g.union(g.rod([b + (0, .13 * math.cos(w), .13 * math.sin(w)) for w in np.radians(np.arange(-90, 256, 15))], .05, 0, 12),
                                            g.cyl((b[0], b[1], P.BASE_TOP + .002), (b[0], b[1], b[2] - .10), .055, 16), g.cyl((b[0], b[1], P.BASE_TOP), (b[0], b[1], P.BASE_TOP + .06), .13, 20),
                                            g.cyl((b[0], b[1], P.BASE_TOP - .5), (b[0], b[1], P.BASE_TOP + .01), .09, 16)), b, parent=base, bevel=0)
    A.cut(base, g.hole((b[0], b[1], P.BASE_TOP - .55), (b[0], b[1], P.BASE_TOP + .1), .092, 16))
    A.spring("CA_PumpRetainSpring", rod, a, base, b - w * .053, .330, .045, 66, {"cam": xs}, ends="hook")


def _pump_spring(A, lev):
    """泵彈簧（EP31 Fig. 1 #30、Fig. 5 #9；C52 p.100）：彈簧桿 B-905 往前伸進立柱，B-911 垂直掛在立柱內（C52 p.100 星號：用 I-3721 螺帽的機器配 B-911），

    調整鉤桿 B-901 往下穿過立柱底與底座，由底座下的托架 B-906 與環形螺帽 I-3721 拉住。"""
    col, base = "FR_Column", "FR_Base"
    # 下軸：與泵桿、彈簧桿固定在一起轉，右端由支撐托架承住；全長同一直徑
    sh = A.add("CA_PumpLeverShaft", xcyl(PP, -5.90, SUP_X + .02, .5, n=36), (-5, *PP), parent=lev, bevel=0)
    # S 形臂：片狀，經立柱後壁的窗伸進立柱；前端橫銷有鉤槽
    xa, (yt, zt) = (XSPR + .37, XSPR + .69), (YSPR, PP[1] + 1.0)
    arm = g.thick([PP, (PP[0] - 2.3, PP[1] + .15), (PP[0] - 4.4, PP[1] + .95), (PP[0] - 6.1, PP[1] + 1.42), (PP[0] - 7.4, PP[1] + 1.32), (yt + 1.3, zt + .05), (yt, zt)],
                  [1.35, 1.25, 1.1, .95, .75, .55, .44], [0, 4, 4, 4, 3, 3, 0])
    s = g.union(xcyl(PP, xa[1] - 1.75, xa[1], .80), g.ex("x", arm, *xa),
                g.turned((xa[0] + .05, yt, zt), (-1, 0, 0), [(0, .17), (.42 - .165, .17), (.42 - .14, .14), (.42 + .14, .14), (.42 + .165, .17), (.63, .17)], 24))
    sl = A.add("CA_PumpSpringLever", g.cut(s, xhole(PP, 0, 8, .502, 36)), (xa[0], *PP), parent=sh, bevel=.03)
    A.cut(col, g.ex("y", g.rrect(xa[0] - .10, zt - 1.35, xa[1] + .30, zt + 1.35, .18), CY1 - 1.4, CY1 + .6))       # 立柱後壁的窗
    d_, D = .225, 1.9375 - .225                                             # C52 Table 26：外徑 1 15/16、線徑 .225、44 圈
    p1 = np.array((XSPR, yt, zt + .14 + d_ / 2 + .011))
    # 彈簧與鉤桿共一條直線，由臂端斜向底座圓筒內的螺帽座：圓筒內壁比立柱靠左
    zd, zu = P.BASE_TOP - 1.80, P.BASE_TOP - 2.90                           # 底座台面下緣、托架下緣
    seat = np.array((*HOOK_XY, zu))
    w = (p1 - seat) / np.linalg.norm(p1 - seat)
    ax = np.cross((0, 1.0, 0), w)
    ax /= np.linalg.norm(ax)
    p0 = p1 - w * SPR_L
    at = lambda z: seat + w * (z - zu) / w[2]                               # 直線上高度 z 的點
    A.cut(col, g.cyl(at(30.5), at(31.7), 1.22, 40), g.cyl(at(22.5), at(24.1), .45, 32),      # 立柱兩層環板讓開彈簧與鉤桿
          g.cyl(at(25.4), at(31.0), 1.06, 48))                              # 左壁內面沿彈簧銑淺凹（B-911 較長，下端靠近左壁）
    # 調整鉤桿：上端彎鉤（與彈簧鉤互相垂直），下段有牙
    r, ra = .1875, .42
    c = p0 + w * (d_ / 2 + r + .009 - ra)                                   # 彎鉤圓心
    arch = [(ra * math.cos(q), ra * math.sin(q)) for q in np.radians(np.arange(195, -1, -15))]
    pts = [c + ax * a + w * b for a, b in arch + [(ra, -.25), (ra - .06, -.50), (.08, -.95), (0, -1.15)]] + [seat - w * 4.6]
    hk = A.add("CA_PumpSpringHook", g.rod(pts, r, 0, 20), c, parent="CA_PumpSpringNut", bevel=0)
    for q in (col, base):
        A.cut(q, g.hole(at(zd - .5), at(P.BASE_TOP + 1.6), .27, 28))
    # 托架：兩腳鎖在台面下，中間橫樑下緣承住環形螺帽，一側往下彎的爪（C52 p.100 B-906）
    hx, hy = float(seat[0]), float(seat[1])
    A.pad(base, (hx, hy, zd), (0, 0, -1), (3.5, 1.4), .4, sides=(1, 0, 0))
    claw = g.thick([(hy - .30, zu + .35), (hy + 1.05, zu + .30), (hy + 1.55, zu - .35), (hy + 1.35, zu - 1.05), (hy + .85, zu - 1.25)], [.65, .62, .55, .45, .30], .5)
    b = A.add("CA_PumpHookBracket", [g.box(hx - 1.62, hx + 1.62, hy - .52, hy + .52, zu, zu + .62), g.ex("x", claw, hx + .65, hx + 1.15)] +
              [g.box(x - .42, x + .42, hy - .52, hy + .52, zu, zd + .05) for x in (hx - 1.2, hx + 1.2)],
              (hx, hy, zd), parent=base, cast=dict(fillet=.12, round_=.06, voxel=.055))
    A.cut(b, g.box(hx - 3, hx + 3, hy - 2, hy + 2, zd, zd + .5), g.hole(seat - w * .4, seat + w * .02, .62, 36), g.hole(seat - w, seat + w * 2, .25, 28))
    for x in (hx - 1.2, hx + 1.2):
        A.screw("CA_Screw", .375, 2.375, (x, hy, zu + .10), (0, 0, 1), "hex", through=[b], into=base, parent=b, hh=.25, spot=.8)
    # 環形螺帽：頂端圓柱有牙，下接長環當手把
    B = np.stack([ax, np.cross(-w, ax), -w], 1)                             # 局部 z 沿桿往下、x 為環寬
    loop = lambda *cs, t: g.extrude(g.hull_circles(cs), -t, t).xf(np.stack([ax, -w, np.cross(ax, -w)], 1), seat)
    nut = g.cut(g.union(g.turned(seat + w * .017, -w, [(0, .50), (.05, .55), (.40, .55), (.46, .44), (1.55, .44)], 36), loop((0, 1.5, .52), (0, 6.6, 1.0), t=.19)),
                loop((0, 1.75, .28), (0, 6.6, .68), t=1), g.hole(seat + w, seat - w * 1.8, r + .001, 24))
    A.add("CA_PumpSpringNut", nut, seat, B, parent=b, bevel=0)
    A.spring("CA_PumpSpring", sl, p1, hk, p0, D, d_, 44, {"cam": KP}, ends="hook")
    # 固定螺絲：泵桿（BB-244）與彈簧桿（A-56）鎖在下軸上
    A.screw("CA_Screw", .3125, .625, tuple(np.array((-4.85, *PP)) + _n(35) * .90), -_n(35), "hex", through=[], into=sh, parent=lev, hh=.20, spot=.5)
    A.cut(lev, g.hole(np.array((-4.85, *PP)) + _n(35) * .2, np.array((-4.85, *PP)) + _n(35) * .92, .158, 20), g.hole(np.array((-4.85, *PP)) + _n(35) * .90, np.array((-4.85, *PP)) + _n(35) * 1.5, .32, 24))
    _setscrew(A, .25, .625, (xa[1] - 1.1, *PP), .5, _n(60), sl)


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
    M = K.MS
    x0, x1 = -.88, P.LANE_MCL[1] - .01                          # 桿身在溝槽凸輪片右側
    r0, (ny, nz) = M.ROLL0, NOSE
    # 桿身往前彎，讓開泵桿軸
    web = [MP, (MP[0] - .85, MP[1] - 2.4), (PP[0] - 2.05, PP[1] - 1.2), (r0[0] - .05, r0[1] + 2.6), r0]
    lev = [xcyl(MP, -1.62, x1, .88), g.ex("x", g.thick(web, [1.5, 1.35, 1.35, 1.3, 1.5]), x0, x1),
           g.ex("x", g.thick([r0, ((r0[0] + ny) / 2, (r0[1] + nz) / 2), NOSE], [1.3, .85, .80]), x0, x1), xcyl(NOSE, -1.56, x1, NOSE_R + .04)]
    it = A.add("CA_MoldCamLever", lev, (-1, *MP), parent="CA_MoldCamLeverShaft", cast=dict(fillet=.18, round_=.06, voxel=.07))
    A.cut(it, xhole(MP, -3, 1, .502, 36), xhole(r0, -3, 1, .2515, 28), g.cut(xcyl(NOSE, -1.75, x0, .8), xcyl(NOSE, -1.54, x0 + .1, NOSE_R, n=48)))
    A.drive(it, "rx", "cam", M.lever, KS)
    A.turn(it, XAX)
    rx = (-1.64, -.895)
    pin = g.union(xcyl(r0, rx[0] - .015, rx[1] + .005, .3105, n=28), xcyl(r0, rx[1], x1 + .3, .25, n=28), g.nut_ring((x1 + .001, *r0), XAX, .249, .28, .38))
    p = A.add("CA_MoldCamRollPin", pin, (-1, *r0), None, it, bevel=0)
    r = A.add("CA_MoldCamRoll", g.cut(xcyl(r0, *rx, M.ROLL_R, ch=.02), xhole(r0, -3, 0, .3125, 28)), (sum(rx) / 2, *r0), None, p, bevel=0)
    A.drive(r, "rx", "cam", lambda t: K.spin(9, t), SPIN)
    A.turn(r, XAX)
    A.cam(9, "DR_Cam09MoldGear", r, M.ROLL_R)
    for q in ("DR_Cam09MoldGear", "DR_MoldShoeLarge", "DR_MoldShoeSmall"):
        A.touch(q, "CA_MoldCamRoll", "溝槽帶動滾子", .05)
    # 手柄：由上轂往上伸，手動推模滑座
    a, b = np.array((-1.05, MP[0] - .15, MP[1] + .80)), np.array((-1.05, MP[0] - 1.5, MP[1] + 5.2))
    A.add("CA_MoldCamLeverHandle", g.turned(a, b - a, [(0, .19), (.6, .19), (.62, .24), (3.2, .22), (3.3, .30), (4.3, .36), (4.55, .30), (4.62, .12)], 28),
          a, None, it, bevel=0, handle=1)
    A.cut(it, g.hole(a - (b - a) * .02, a + (b - a), .192, 28))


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


def _nut(p, d, r=.45, h=.22, bore=.30):
    """管接頭：六角座加圓頸（與盒身聯集）。"""
    p, d = np.asarray(p, float), np.asarray(d, float)
    return g.union(g.nut_ring(p - d * .05, d, bore, h * .55 + .05, r), g.cyl(p - d * .05, p + d * h, r * .86, 28))


CLIP_AT = 6                             # 軟管夾在軟管中心線上的位置（共 33 點，由噴口溫控盒往上數）：離盒頂約 3 吋（C52 p.80 比例）


def _electric(A, ja):
    top = ARMB + 2.10
    y0 = AY - 15.6
    arm = "CA_MoldGearArm"
    # 電熱控制箱（EP31 Fig. 1 #9、C52 p.80）：圓角盒身坐在臂的平座上，前面是有鉸鏈與鎖的門
    X0, X1, Y0, Y1, Z1 = -14.75, -12.15, y0, y0 + 4.0, top + 5.0
    A.cut(arm, g.box(-15.0, -11.8, y0 - .75, y0 + 4.75, top - .03, top + 1))
    s = np.array((X1, y0 + 2.4, top + 1.6))
    u = np.array((X0, y0 + 2.4, top + 1.0))
    F2 = np.array((0, -.70, 0))                                 # 細軟管與粗軟管並行，往前錯開
    body = g.ex("y", g.rrect(X0, top - .021, X1, Z1, .30), Y0, Y1)
    tabs = [g.box(-13.95, -12.95, a, b, top - .021, top + .13) for a, b in ((Y0 - .62, Y0 + .1), (Y1 - .1, Y1 + .62))]
    b = A.add("CA_ControlBox", g.union(body, *tabs, _nut(s, (1, 0, 0)), _nut(u, (-1, 0, 0), .36, .20, .22)), (-13.45, y0 + 2, top), parent=arm, bevel=.03)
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

    # 噴口溫控盒（EP31 Fig. 6 #13、C52 p.80）：U 形托座鎖在底座左梁外側，刻度盤朝前
    base, gx = "FR_Base", -15.6
    bx0, bx1, by0, by1, bz0, bz1 = gx - 2.58, gx - .58, -8.0, -5.6, 14.2, 17.2
    A.pad(base, (gx - .03, (by0 + by1) / 2 + .2, (bz0 + bz1) / 2), (-1, 0, 0), (2.0, 1.5), .4, sides=(0, 1, 0))
    hy0, hy1 = by0 + .5, by1
    br = g.union(g.box(gx - .28, gx - .032, hy0, hy1, bz0 - .16, bz1 + .16), g.box(gx - 2.1, gx - .1, hy0, hy1, bz0 - .16, bz0 - .003), g.box(gx - 2.1, gx - .1, hy0, hy1, bz1 + .003, bz1 + .16))
    br = A.add("CA_MouthThermostatBracket", br, (gx, -6.6, 15.7), parent=base, bevel=.02)
    for z in (bz0 + 1.1, bz1 - 1.1):
        A.screw("CA_Screw", .3125, .75, (gx - .28, (hy0 + hy1) / 2, z), (1, 0, 0), "fil", through=[br], into=base, parent=br)
    v = np.array((gx - 1.35, -6.4, bz1 + .16))
    A.cut(br, g.hole(v - (0, 0, 1), v + (0, 0, 1), .42, 28), g.hole(v + F2 - (0, 0, 1), v + F2 + (0, 0, 1), .29, 28))
    mt = A.add("CA_MouthThermostat", g.union(g.ex("y", g.rrect(bx0, bz0, bx1, bz1, .24), by0, by1), _nut(v, (0, 0, 1), .36, .20, .22), g.cyl(v - (0, 0, .3), v, .30, 24),
                                         _nut(v + F2, (0, 0, 1), .22, .20, .17), g.cyl(v + F2 - (0, 0, .3), v + F2, .21, 24)),
               ((bx0 + bx1) / 2, -6.8, 15.7), parent=br, bevel=.03)
    for z, q in ((bz1 + .16, -1), (bz0 - .16, 1)):              # 托座上下各一支壓緊螺絲
        A.screw("CA_Screw", .19, .50, (gx - .75, hy0 + .35, z), (0, 0, q), "fil", through=[br], into=mt, parent=br)
    # 面板四角螺絲、圓刻度盤、水滴形指針（C52 p.80）
    dx, dz, yf = (bx0 + bx1) / 2, (bz0 + bz1) / 2, by0 - .10
    ticks = [g.box(-.012, .012, yf - .05, yf - .03, .55, .61).rot("y", a).move(dx, 0, dz) for a in range(-150, 151, 30)]
    for k in range(-5, 6):                                      # 0 在上方，左（冷）右（熱）各 1–5
        tx = g.text_mesh(str(abs(k)), .15, .02).xf([[1, 0, 0], [0, 0, -1], [0, 1, 0]])
        c = (tx.v.min(0) + tx.v.max(0)) / 2
        w = math.radians(30 * k)
        ticks.append(tx.move(dx + .73 * math.sin(w) - c[0], yf - .034, dz + .73 * math.cos(w) - c[2]))
    dl = A.add("CA_MouthThermostatDial", g.union(
        g.ex("y", g.rrect(bx0, bz0, bx1, bz1, .24), yf, by0 - .003), g.turned((dx, yf + .02, dz), (0, -1, 0), [(0, .86), (.045, .86), (.055, .84)], 64), *ticks,
        g.ex("y", g.hull_circles([(dx, dz, .20), (dx, dz + .50, .03)]), yf - .16, yf - .02), g.ex("y", g.hull_circles([(dx, dz, .14), (dx, dz - .42, .10)]), yf - .16, yf - .02),
        g.turned((dx, yf - .15, dz), (0, -1, 0), [(0, .13), (.05, .13), (.08, .09)], 28)), (dx, by0, dz), parent=mt, bevel=.01, handle=1)
    for x in (bx0 + .24, bx1 - .24):
        for z in (bz0 + .24, bz1 - .24):
            A.screw("CA_Screw", .164, .50, (x, yf, z), (0, 1, 0), "fil", through=[dl], into=mt, parent=dl)
    v1, u1 = v + (0, 0, .205), u - (.205, 0, 0)
    run = [v1, *_bez([v1 + (0, 0, .1), v1 + (0, 1.5, 8.5), u1 - (2.6, 0, 5.0), u1 - (.12, 0, 0)], 31), u1]
    tc = A.add("CA_ThermostatConduit", _flex(run, .21, 78, 12), v1, parent=mt, bevel=0)
    # 細管 F-7224：下段與粗管並行（軟管夾在這裡），之後分開、往右上接到坩堝溫控器盒底，隨鍋彎曲
    i, k = CLIP_AT, CLIP_AT + 3                                 # 軟管夾夾在 run 的第 i 點；細管到第 k 點都與粗管平行

    def thin(q):
        w = lambda p: np.array((p[0], *K.rot(tuple(p[1:]), q, PV)))
        lo = [p + F2 for p in run[:k + 1]]
        d = (run[k] - run[k - 1]) / np.linalg.norm(run[k] - run[k - 1])
        return _flex(lo + _bez([lo[-1], lo[-1] + d * 3.0, w(eb - (0, .2, 5.0)), w(eb - (0, 0, .62))], 24)[1:] + [w(eb - (0, 0, .205))], .16, 100, 12)
    tn_ = A.add("CA_ThermostatConduit", thin(A0), v1 + F2, parent=mt, bevel=0)
    A.shape(tn_, "lock", _loc(tn_, thin(0.0)))
    A.drive(tn_, "key:lock", "cam", lambda t: 1 - POT.angle(t) / A0, KP)
    # 軟管夾：兩半合起來夾住粗細兩條，中間一支螺絲（C52 p.80）
    t =(run[i + 1] - run[i - 1]) / np.linalg.norm(run[i + 1] - run[i - 1])
    e = F2 - t * float(F2 @ t)
    w = float(np.linalg.norm(e))
    fr = np.stack([e / w, np.cross(t, e / w), t], 1)            # 局部：x 由粗管到細管、z 沿管
    bores = [g.cyl((0, 0, -1), (0, 0, 1), .218, 32), g.cyl((w, 0, -1), (w, 0, 1), .168, 32)]
    pm, xs = run[i], (.218 + w - .168) / 2
    half = [A.add("CA_ConduitClip", g.cut(g.extrude(g.rrect(-.30, min(h, .01 * h / .27), w + .25, max(h, .01 * h / .27), .10 if abs(h) > .2 else .02), -.18, .18), *bores).xf(fr, pm), pm, parent=tc, bevel=.01) for h in (.27, -.27)]
    A.screw("CA_Screw", .164, .47, pm + fr @ np.array((xs, .27, 0)), -fr[:, 1], "fil", through=[half[0]], into=half[1], parent=half[0], hd=.24)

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
    _setscrew(A, .25, .4375, (sum(END_ARM) / 2, *MP), .5, _n(20), "CA_PumpBracket")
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
        A.screw(S, .25, .50, tp((x, y, JT + .20)), tn((0, 0, -1)), "fil", through=["CA_PotCover"], into="CA_Crucible", parent="CA_PotCover")
    # 定位銷座、抵擋塊：由後面沉頭鎖進夾口架
    for part, x in (("CA_StudBlockL", DX - R_LOCK), ("CA_StudBlockR", DX + R_LOCK)):
        for z in (-.52, .52):
            A.screw(S, .25, 1.0, (x, YF - .026, DZ + z), (0, -1, 0), "fil", through=[part], into="JU_ViseFrame", parent=part, seat=.25)
    for part, s, d in (("CA_BankingBlockUpper", 1, .25), ("CA_BankingBlockLower", -1, .164)):
        A.screw(S, d, .50, (0, YF - .003, DZ + s * 2.52), (0, -1, 0), "fil", through=[part], into="JU_ViseFrame", parent=part, seat=.68)
    # 齒輪臂：兩支 3/4 六角鎖在左支架；支座：兩支鎖底座、一支鎖臂
    ye, yb = AY - 9.98, AY - 5.94
    for z in (SZ - 4.6, SZ - 1.6):
        A.screw(S, .75, 2.0, (-14.42, yb - .66, z), (0, 1, 0), "hex", through=["CA_MoldGearArm"], into="FR_CamBracketL", parent="CA_MoldGearArm", hh=.48, spot=2.6)
    sup = "CA_MoldGearArmSupport"
    for y in (ye - 4.75, ye - 2.2):
        A.screw(S, .375, 1.25, (-12.92, y, P.BASE_TOP + .90), (0, 0, -1), "hex", through=[sup], into="FR_Base", parent=sup, hh=.25, spot=.6)
    A.screw(S, .375, 1.25, (-12.02, ye - 3.72, ARMB + 1.1), (0, 0, -1), "hex", through=["CA_MoldGearArm"], into=sup, parent="CA_MoldGearArm", hh=.25, seat=.55)


def _oils(A):
    """油孔：位置與數量依原廠潤滑手冊（Linotype Lubrication 610.19）的編號。"""
    def oil(it, p, n, depth, bush=None, d=.125):
        A.oil(it, p, n, d, depth)
        if bush:                            # 孔要通到軸套內面
            p, n = np.asarray(p, float), np.asarray(n, float) / np.linalg.norm(n)
            A.cut(bush, g.hole(p, p - n * (depth + .3), d / 2 * .9, 12))
    up = _n(0)
    # 29 泵桿：下軸兩處軸承與柱塞桿銷
    oil("CA_PumpBracket", np.array((sum(MID_ARM) / 2 + .5, *PP)) + _n(25) * .74, _n(25), .30)
    oil("CA_PumpBracketSupport", np.array((SUP_X - .35, *PP)) + _n(60) * .74, _n(60), .30)
    oil("CA_PumpLever", np.array((DX - .56, *K.PUMP.PIN)) + up * .52, up, .30)
    # 31 方塊短軸
    ye = AY - 9.98
    oil("CA_MoldGearArm", (SX, ye - 1.24, SZ + .85), up, .30, "CA_PinionBearing_003")
    oil("CA_MoldGearArm", (SX, ye - .37, SZ + .85), up, .30, "CA_PinionBearing_004")
    # 40 鑄模凸輪桿
    for x in (-1.40, P.LANE_MCL[1] - .22):
        oil("CA_MoldCamLever", np.array((x, *MP)) + _n(35) * .88, _n(35), .42)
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
    # 80 鍋腳軸套：油孔朝前
    for i, (x0, x1) in enumerate((LEG_L, LEG_R)):
        oil(f"CA_PotLeg_{i + 1:03d}", tp(((x0 + x1) / 2 + .52, PV[0] - 1.28, PV[1])), tn((0, -1, 0)), .46, f"CA_PotLegBushing_{i + 1:03d}")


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
