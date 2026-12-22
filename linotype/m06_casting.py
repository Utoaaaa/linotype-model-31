"""06 鑄造：模盤與四個鑄模、模滑座、模盤間歇轉動齒輪、熔鉛鍋、泵與鎖緊桿。

外形依 LMP Figs. 1-12、4-12…9-12、1-13、2-13、7-10，C52 印刷 p.24–47、80–105、142；尺寸與取捨見 docs/modules/06.md。
幾何先在最容易看懂的位置畫（鑄模＝鑄造位、鍋＝鎖緊位），再換到正常位置（cam＝0：模滑座在後、鑄模在推出位、鍋在後方）。
位置一律由 params、kin 的軸心推算：前側群＝鑄模正面 YF、模盤中心 (DX, DZ)、kin.POT／PUMP；後側群＝凸輪軸 (AY, AZ)。
"""
import math

import numpy as np

from . import geom as g
from . import kin as K
from . import params as P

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
                       ycyl(LX, LZ, yd(.044), yd(1.814), 1.0)), yhole(LX, LZ, yd(-1), yd(3), .502))
    dp_ = A.add("CA_DiskPinion", pn, (LX, yd(1.024), LZ), parent=ls, bevel=0)
    # 手把：頸管套在長軸前端，凸緣貼小齒輪前面，圓盤手把在最前方（C52 p.24；L49 外徑約 2.8）
    h = g.turned((LX, yd(-4.306), LZ), YAX, [(0, .9), (.10, 1.3), (.28, 1.4), (.46, 1.3), (.6, .85), (.75, .60), (3.4, .60), (3.75, .95), (4.34, .95)], 64)
    A.add("CA_DiskPinionHandle", g.cut(h, yhole(LX, LZ, yd(-3.526), yd(1), .502)), (LX, yd(-4.306), LZ), parent=ls, bevel=0, handle=1)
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
        g.box(-15.55, -14.05, yb - .66, yb, SZ - 5.4, SZ - .8),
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
          (LX, k0 + 1, LZ), parent=a, bevel=.03)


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
            ycyl(DX, DZ, yd(.50), yd(.89), 6.48, n=144), ycyl(DX, DZ, yd(.50), yd(.93), 2.95, n=96),
            g.ring([(0, RIM_IN + .002), (.40, RIM_IN + .002), (.40, 6.72), (0, 6.72)], (DX, yd(.58), DZ), YAX, 144)]
    m = g.union(*disk)
    pocket = g.common(g.box(DX - MOLD_U - .02, DX + MOLD_U + .02, YF, YF + 1.5, DZ + 5.262, DZ + 7), ycyl(DX, DZ, YF, YF + 1.4, RIM_IN, n=144))
    m = g.cut(m, yhole(DX, DZ, yd(-1), yd(3), 2.002, 72), *[disk_xf(pocket, k) for k in range(4)])
    d = A.add("CA_MoldDisk", m, (DX, yd(.70), DZ), parent="CA_DiskStud", bevel=0, mat="Steel")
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
    liner = lambda a, q: g.common(g.box(a, q, YF, YF + P.MOLD_T - .003, P.Z_CONST, zc), clip)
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
    pl = g.turned((DX, yd(.30), DZ), YAX, [(0, 2.35), (.05, 2.40), (.194, 2.40)], 72)
    A.add("CA_DiskPlate", g.cut(pl, yhole(DX, DZ, yd(-1), yd(1), .5)), (DX, yd(.494), DZ), bevel=.02)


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
         g.ex("y", g.thick([(DX - 2.9, zd(1.06)), (DX - 4.9, zd(3.06)), (DX - 6.25, zd(3.96))], [2.0, 1.4, 1.3]), arm0, arm1),
         g.ex("y", g.thick([(DX - 2.9, zd(-1.14)), (DX - 4.7, zd(-2.94)), (DX - 6.05, zd(-4.19))], [2.0, 1.4, 1.3]), arm0, arm1),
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
    # 立柱上的滑道（上、下兩條斜邊導軌）
    for z0, z1 in ((zd(3.66), zd(4.86)), (zd(-4.59), zd(-3.39))):
        A.fuse("FR_Column", g.box(1.50, XC + .30, CY0 + .15, CY1 - .15, z0, z1))
    c = .006
    A.cut("FR_Column", g.ex("y", [(1.30, zd(-3.44) - c), (1.50, zd(-3.44) - c), (XC - .038, zd(-3.79) - c), (XC - .038, zd(4.06) + c),
                                  (1.50, zd(3.71) + c), (1.30, zd(3.71) + c)], CY0 - .5, CY1 + .8))
    # 上、下導件：夾住模盤緣，擋住背刀推力
    fx, fy = FOOT_XY
    for part, q in (("CA_DiskGuideUpper", 32.0), ("CA_DiskGuideLower", -35.0)):
        y1 = arm0 + .05
        b = g.union(g.box(DX - 7.60, DX - 7.045, yd(.16), y1, DZ - .62, DZ + .62), g.box(DX - 7.1, DX - 6.53, yd(.16), yd(.575), DZ - .62, DZ + .62),
                    g.box(DX - 7.1, DX - 6.52, yd(1.765), y1, DZ - .62, DZ + .62)).rot("y", q, (DX, 0, DZ))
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
        w = g.thick([(y + .3, z + .3), (y + 3.5, z + 5.2), (PY - 1.0, JB - .8), (PY, JB + 1.4), (PY, JB + 3.6)], [1.9, 1.6, 2.0, 2.6, 1.8])
        # 鍋套以下較薄，讓開夾口閉合桿
        return hub + [g.ex("x", w, -10.95, -9.98), g.common(g.ex("x", w, -10.5, -9.72), g.box(-12, -9, PY - 4, PY + 4, JB + .1, JB + 9))]
    w = g.thick([(y + .3, z + .3), (y + 3.5, z + 5.2), (PY - 1.2, JB - 1.55)], [1.9, 1.6, 1.6])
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
    ja = pot_add(A, "CA_PotJacket", [zcyl(PY, JB, JT - .25, 4.73)] + [g.ex("x", lug, a, b) for a, b in (LUG_L, LUG_R)] +
                 [g.ex("x", clev, a, b) for a, b in ((xe - .71, xe - .36), (xe + .36, xe + .71))] +
                 [g.box(-9.72, -8.4, PY - 1.4, PY + 1.4, JB + .5, JB + 4.4), g.box(-1.95, -.45, PY - 1.4, PY + 1.4, JB - .12, JB + .7),
                  xcyl((PY - 1.6, JT - 2.4), DX - 5.3, DX - 4.0, .62)],
                 (DX, PY, JB), "CA_PotLeg_001", [zcyl(PY, JB + .35, JT + 1, 4.36), stations([(MY, z0 + .6, z0 + 4.2, 2.45), (PY - 3.4, z0 + .3, z0 + 4.2, 2.45)])],
                 cast=dict(fillet=.25, round_=.08, voxel=.11))
    A.cut(ja, *[tilt(m) for m in (g.box(-12, 4, PY - 7, PY + 3.85, JT - .25, JT + 2), xhole(lp, -7, 2, .377, 32), xhole(EP, -6, -2, .252, 28),
                                  g.box(-9.99, -9.70, PY - 2, PY + 2, JB, JB + 5), g.box(-2.5, .3, PY - 2, PY + 2, JB - .5, JB - .05),
                                  g.box(DX - 5.6, DX - 5.2, PY - 2.4, PY - .8, JT - 3.2, JT - 1.6), xhole((PY - 1.6, JT - 2.4), DX - 6, DX - 4.6, .325, 28),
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
            A.screw("CA_PotLegScrew", .375, 1.3125, tp(p), tn(-n), "sq", into=it, parent=it, hh=.25, hd=.42)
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
    cr = pot_add(A, "CA_Crucible", [bowl, well, stations(outer), zcyl(PY, JT - .30, JT + .04, 4.55)], (DX, WY, WELL_Z[0]), ja, [cav],
                 cast=dict(fillet=.14, round_=.05, voxel=.09))
    A.cut(cr, *[tilt(m) for m in (g.box(-12, 4, PY - 6, PY + 6, JT, JT + 1), g.ring([(0, 4.5), (1, 4.5), (1, 6), (0, 6)], (DX, PY, JT - .5), (0, 0, 1), 96),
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

    # 鍋蓋、加熱器
    dome = [(0, .94), (1.5, .87), (2.8, .62), (3.55, .30), (3.8, .003), (4.42, .003), (4.42, .20), (4.0, .20), (3.8, .42), (2.9, .82), (1.6, 1.08), (0, 1.15)]
    co = g.cut(g.revolve(dome, 96).move(DX, PY, JT), g.box(DX - .55, DX + .55, WY - 1.45, WY + .75, JT - .5, JT + 2),
               g.box(-12, 4, PY + 3.80, PY + 6, JT - 2, JT + 2))
    pot_add(A, "CA_PotCover", co, (DX, PY, JT), ja, bevel=.02)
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
           g.cyl(ax(L - .40), ax(L + .40), .66)]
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
    A.pin("CA_Screw", .5, (XPOT[0] + .01, *q[1:]), (XROLL[1] - .01, *q[1:]), through=[it], parent=it, fit=.001)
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
    A.pin("CA_Screw", .5, tp((xm - .73, *EP)), tp((xm + .73, *EP)), through=[], parent=ja)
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
    for t in np.arange(186, 236, 2.0):
        v = np.array(POT.roll(t)) - (AY, AZ)
        r, a = float(np.hypot(*v)), math.atan2(v[1], v[0]) - math.radians(t)
        inner.append(((r + .27) * math.cos(a) + AY, (r + .27) * math.sin(a) + AZ))
        outer.append(((r + .43) * math.cos(a) + AY, (r + .43) * math.sin(a) + AZ))
    hook = g.ex("x", g.ccw(inner + outer[::-1]), xg - .13, xg - .001)
    A.add("DR_PotReturnCam", hook, (xg, AY, AZ), parent="DR_Cam09MoldGear", bevel=0)


# ── 立柱後上方的托架：鑄模凸輪桿軸在上、泵桿軸在下 ──────────────────
PP, MP = K.PUMP.PIVOT, K.MS.PIVOT
PUMP_ARM, RIGHT_ARM = (-3.28, -1.72), (-.36, .50)      # 泵桿軸不可伸進推出桿的道（LANE_EJ，桿頂會掃到 Y 6.4）
SPR_L = 9.60                            # 泵彈簧裝上時兩鉤間距


def _brackets(A):
    c = "FR_Column"
    z1 = PP[1] - .16
    z0 = z1 - 1.75
    y0, y1 = CY1 + .10, CY1 + 1.95
    ym = (y0 + y1) / 2
    A.fuse(c, g.box(-8.30, XC + .7, y0, y1, z0, z1), g.box(XC + .05, XC + 1.5, CY1 - .8, y1, z0, z1))
    # 泵桿軸的托臂必須在凸輪 6（X −7.2…−6.3，最大半徑 10）右側
    for (x0, x1), mold, pump in (((-8.30, -7.55), 1, 0), (PUMP_ARM, 0, 1), (RIGHT_ARM, 1, 0)):
        if pump:
            A.fuse(c, g.ex("x", g.thick([(ym, z1 - .8), (ym + 2.2, z1 - .35), PP], [1.6, 1.3, 1.2]), x0, x1), xcyl(PP, x0, x1, .74))
            A.cut(c, xhole(PP, x0 - .05, x1 + .05, .502, 32))
        if mold:
            A.fuse(c, g.ex("x", g.thick([(ym, z1 - .7), (MP[0] - 1.2, (z1 + MP[1]) / 2 + .2), MP], [1.5, 1.2, 1.2]), x0, x1), xcyl(MP, x0, x1, .82))
            A.cut(c, xhole(MP, x0 - .05, x1 + .05, .502, 32))
        A.cut(c, *[g.box(a, b, ym + 1.8, PP[0] + 1.0, z1 - 1.5, MP[1] + 1.6) for a, b in ((x0 - .16, x0), (x1, x1 + .16))])
    xr = RIGHT_ARM[1] + .05
    A.add("CA_MoldCamLeverShaft", xcyl(MP, xr - 13.5625, xr, .5, n=36, ch=.03), (RIGHT_ARM[0], *MP), parent=c, bevel=0)
    A.add("CA_PumpLeverShaft", xcyl(PP, -6.20, PUMP_ARM[1] + .05, .5, n=36, ch=.03), (-5, *PP), parent=c, bevel=0)


# ── 泵桿、柱塞、泵彈簧 ───────────────────────────────────────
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
    lev = [xcyl(PP, -5.72, -3.95, .86), g.ex("x", g.thick([PP, on(4), mid], [1.3, 1.05, .9]), xl[0], xr[1]),
           fork(xl), fork(xr), xcyl(pn, *xl, .52), xcyl(pn, *xr, .52),
           g.ex("x", g.thick([PP, (rl[0] + .4, rl[1] + 2.0), rl], [1.2, .95, .95]), *rx)]
    it = A.add("CA_PumpLever", lev, (-5, *PP), parent="CA_PumpLeverShaft", cast=dict(fillet=.18, round_=.07, voxel=.075),
               minus=[g.cut(web, g.box(xl[0] + .30, xr[1] - .30, -30, 30, 20, 60))])
    A.cut(it, xhole(PP, -7, -3, .502, 36), xhole(pn, -6, -3, .252, 28), g.box(xl[1], xr[0], pn[0] - 1.2, pn[0] + 1.3, pn[1] - 1.5, pn[1] + 1.2),
          g.box(rx[1], rx[1] + 1, rl[0] - 1.12, rl[0] + 1.12, rl[1] - 1.12, rl[1] + 1.12), xcyl(PP, -6.7, -5.72, 1.3))
    A.drive(it, "rx", "cam", M.lever, KP)
    A.turn(it, XAX)
    r = A.add("CA_PumpCamRoll", g.cut(xcyl(rl, rx[1] + .02,P.CAM_X[7][1] - .03, M.ROLL_R, ch=.03), xhole(rl, -7, -3, .252, 28)), (-5, *rl), None, it, bevel=0)
    A.drive(r, "rx", "cam", lambda t: K.spin(7, t), SPIN)
    A.turn(r, XAX)
    A.pin("CA_Screw", .5, (rx[0] + .01, *rl), (P.CAM_X[7][1] - .04, *rl), through=[it], parent=it, fit=.001)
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
    A.pin("CA_Screw", .5, (xl[0] - .04, *pn), (xr[1] + .02, *pn), parent=it)

    # 泵彈簧桿（S 形臂往後上方）與彈簧：把柱塞端往下拉
    xs = (-6.16, -5.74)
    d_, D = .162, 1.9375 - .162
    top = (PP[0] + .75, PP[1] + 6.35)
    s = g.union(xcyl(PP, *xs, .82), g.ex("x", g.thick([PP, (MP[0] + 1.75, MP[1] - .4), (top[0] + .55, top[1] - 1.6), top], [1.0, .75, .7, .6], 6), *xs),
                g.box(xs[0] + .05, xs[1] + 1.42, top[0] - .24, top[0] + .28, top[1] - .80, top[1] - .50),
                g.cyl((xs[1] + 1.18, top[0], top[1] - .6), (xs[1] + 1.18, top[0], top[1] + .4), .20))
    sl = A.add("CA_PumpSpringLever", g.cut(s, xhole(PP, -7, -3, .502, 36)), (-5.9, *PP), parent=it, bevel=.03)
    xq = xs[1] + 1.18                                           # 線圈（半徑 .97）在桿的右側
    off = d_ / 2 + .215                                        # 鉤內側貼住銷
    p1 = (xq, top[0] + off, top[1])
    p0 = (xq, p1[1] - SPR_L, top[1])
    h = (p0[1] + off + .02, p0[2])                             # 彈簧擺動時不擦到銷
    zb = PP[1] - .16
    A.fuse("FR_Column", g.ex("x", g.thick([(CY1 + 1.0, zb - .8), (CY1 - .6, zb + 2.6), h], [1.5, 1.1, .9]), xs[0] - .50, xs[0] + .14))
    tab = g.box(xs[0] - .3, xq + .24, h[0] - .32, h[0] + .22, h[1] - .84, h[1] - .50)
    A.fuse("FR_Column", tab, g.cyl((xq, h[0], h[1] - .7), (xq, h[0], h[1] + .45), .22))
    A.cut("FR_Column", g.cut(g.box(xs[0] + .16, xq + 1.1, h[0] - .7, h[0] + 1.2, h[1] - .50, h[1] + 1.0), g.cyl((xq, h[0], h[1] - 1), (xq, h[0], h[1] + .42), .20)))
    A.spring("CA_PumpSpring", sl, p1, "FR_Column", p0, D, d_, 29.5, {"cam": KP}, ends="hook")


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
    rx = (-1.62, -.895)                                         # 左端離溝槽底板 .54；measure.cams 的 .3 取樣點離底板要大於滾子半徑，否則把底板端面當成輪廓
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


# ── 電鍋控制盒與軟管 ─────────────────────────────────────────
def _electric(A, ja):
    top = ARMB + 2.10
    y0 = AY - 15.6
    A.cut("CA_MoldGearArm", g.box(-14.9, -12.0, y0 - .1, y0 + 4.1, top - .03, top + 1))
    b = A.add("CA_ControlBox", g.box(-14.75, -12.15, y0, y0 + 4.0, top - .03, top + 5.0), (-13.45, y0 + 2, top), parent="CA_MoldGearArm", bevel=.08)
    e = np.array((DX - 5.02, PY - 1.6, JT - 2.4))               # 鍋套上的接頭
    s = np.array((-12.15, y0 + 1.0, top + .8))
    A.fuse(b, g.cyl(s - (.3, 0, 0), s + (.22, 0, 0), .45))

    def path(q):
        """q：鍋擺角。兩端沿 X 進入接頭的三次曲線。"""
        w = lambda p: np.array((p[0], *K.rot(tuple(p[1:]), q, PV)))
        c = [s + (.45, 0, 0), s + (1.6, 0, 0), w(e - (1.6, 0, 0)), w(e - (.55, 0, 0))]
        mid = [sum(k * p for k, p in zip(((1 - u) ** 3, 3 * u * (1 - u) ** 2, 3 * u * u * (1 - u), u ** 3), c)) for u in np.linspace(0, 1, 23)]
        return g.rod([s + (.225, 0, 0), *mid, w(e)], .30, 0, 16)
    c = A.add("CA_Conduit", path(A0), s, None, b, bevel=0)
    A.shape(c, "lock", _loc(c, path(0.0)))
    A.drive(c, "key:lock", "cam", lambda t: 1 - POT.angle(t) / A0, KP)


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
