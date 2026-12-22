"""10 傳動與控制：主凸輪軸與十個凸輪、驅動軸、離合器、停機連桿、馬達、中間軸、皮帶輪。

外形依 C52 印刷 p.126–145、LMP ch21（Fig. 1-21、2-21…7-21）、ch22、EP31 Fig. 1、6、11。
位置一律由 params／kin 的軸心推出（主控可能整群平移）；本檔的常數只有局部尺寸與 X 向配置。
正常位置＝cam 0＝離合器脫開（LMP p.278：每循環一次停在 pawl 壓住上停止桿的位置）。
決定與尺寸依據見 docs/modules/10.md。
"""
import math
from functools import lru_cache

import numpy as np

from . import demo
from . import geom as g
from . import kin as K
from . import params as P

D2R = math.pi / 180
CY, CZ = P.CAM_AXIS
DY, DZ = P.DRIVE_AXIS
IY, IZ = P.INTER_AXIS
MY, MZ = P.MOTOR_AXIS
C = P.COL
X, X_ = (1, 0, 0), (-1, 0, 0)
R_CAM = P.CAM_SHAFT_D / 2
R_HUB = 2.90                        # 凸輪輪轂外半徑 C
R_DRV = 0.6875                      # 驅動軸半徑（1 3/8 吋） B：C52 p.128 以長度比例

# ── 離合器軸向配置（X；脫開位置） ────────────────────────────────
BRG_X = (K.ST.BRG_END, 10.64)       # DR_DriveBearing（LMP Fig. 1-21 的 19）
THROW = K.ST.THROW                  # 凸緣行程：小於 15/32 的間隙 C
FLG_R = BRG_X[0] - (15 / 32 - THROW)    # 凸緣右面（脫開）；接合時離軸承 15/32（A）
FLG_L = FLG_R - 0.40
X_COL = 16.75                       # 連桿環銷的 X（脫開）
X_SHOE = 15.60                      # 摩擦蹄銷的 X
R_COL = 0.62                        # 連桿環銷離軸心
R_RIM = 6.90                        # 驅動輪內緣（摩擦面）半徑 C
LEATHER = 0.125                     # A
RHO_ENG = 5.55                      # 接合時摩擦蹄銷離軸心
L_LINK = math.hypot(RHO_ENG - R_COL, X_COL - THROW - X_SHOE)

rel = K.T("clutch_release")         # 1＝脫開、0＝接合
KN = np.unique(np.concatenate([K.knots("clutch_release", step=5.0), np.arange(0, 3.01, .25), np.arange(350, 360.01, .5)]))


def rod_x(t):
    """離合器桿相對脫開位置的軸向位移（負＝向左接合）。"""
    return -THROW * (1 - rel(t))


def shoe_rho(dx):
    """桿位移 dx 時摩擦蹄銷離軸心的距離：由固定長的連桿解出。"""
    return R_COL + math.sqrt(L_LINK ** 2 - (X_COL + dx - X_SHOE) ** 2)


# ── 小工具 ───────────────────────────────────────────────────────
def P3(x, p):
    return (x, p[0], p[1])


def polar(b, r, c=(CY, CZ)):
    b, r = np.broadcast_arrays(np.atleast_1d(np.asarray(b, float)), np.asarray(r, float))
    return np.stack([c[0] + r * np.cos(b * D2R), c[1] + r * np.sin(b * D2R)], 1)


def erode(b, r, w, n=180):
    """輪廓 r(β) 向內等距 w 的曲線（輪緣內側）：回傳 (β, r)。"""
    q = polar(b, r, (0, 0))
    a = np.arange(n) * 360.0 / n
    rr = np.interp(a, np.append(b, 360.0), np.append(r, r[0])) - w
    u = polar(a, 1.0, (0, 0))
    for _ in range(80):
        d = np.sqrt(((u[:, None] * rr[:, None, None] - q[None]) ** 2).sum(2)).min(1)
        rr = rr - np.maximum(0.0, w - d)
    return a, rr


def windows(n, r0, rout, spoke, start=0.0, c=(CY, CZ), fil=.35):
    """輻間的減重窗：內半徑 r0、外緣函數 rout(β)、輻寬 spoke。"""
    out = []
    for i in range(n):
        a0, a1 = start + 360 / n * i, start + 360 / n * (i + 1)
        m = 14
        o = []
        lo, hi = rout(a0 + 4), rout(a1 - 4)
        e0, e1 = (math.degrees(math.asin(spoke / 2 / max(q, spoke))) for q in (lo, hi))
        for j in range(m + 1):
            a = a0 + e0 + (a1 - a0 - e0 - e1) * j / m
            o.append((a, rout(a)))
        ei = math.degrees(math.asin(spoke / 2 / r0))
        inn = [(a1 - ei - (a1 - a0 - 2 * ei) * j / 6, r0) for j in range(7)]
        if a1 - a0 - 2 * ei < 4:
            inn = [((a0 + a1) / 2, r0)]
        pts = [tuple(polar(a, r, c)[0]) for a, r in o + inn]
        fr = [0.0] * len(pts)
        for k in {0, m, m + 1, len(pts) - 1}:
            fr[k] = fil
        out.append(g.fillet(pts, fr))
    return out


def closed_loft(rings):
    """兩個方向都封閉的環面網格（每環點數相同）。"""
    k, m = len(rings[0]), len(rings)
    v = np.vstack(rings)
    f = [(i * k + q, i * k + (q + 1) % k, (i + 1) % m * k + (q + 1) % k, (i + 1) % m * k + q) for i in range(m) for q in range(k)]
    out = g.Mesh(v, f)
    return out if g.signed_volume(out) > 0 else out.flip()


def tube(x0, x1, c, ro, ri, n=None, ch=.02):
    return g.cyl(P3(x0, c), P3(x1, c), ro, n, ch=ch, bore=ri)


# ── 主凸輪軸與凸輪 ───────────────────────────────────────────────
N_CAM = 1440                        # 徑向輪廓點數：凸輪 1 用 720 點時尖端附近差 .13 mm


def cam_solids(k,hub, web, rim=.60, spokes=5, spoke=1.0, start=0.0):
    """徑向凸輪：輪緣（輪廓由滾子包絡算出）＋帶窗輻板＋輪轂。"""
    f, r, _ = K.CAMS[k]
    b, p = K.radial_profile(f, r, n=N_CAM)
    a, q = erode(b[::4], p[::4], rim)
    x0, x1 = P.CAM_X[k]

    def rout(t):
        return float(np.interp(t % 360, np.append(a, 360.0), np.append(q, q[0]))) - .18
    plate = g.ex("x", polar(a, q + .2), *web, holes=[g.hcircle(CY, CZ, R_CAM + .2, 64)] +
                 windows(spokes, R_HUB + .35, rout, spoke, start))
    return [g.ex("x", polar(b, p), x0, x1, holes=[polar(a, q)]), plate, tube(*hub, (CY, CZ), R_HUB, R_CAM + .002, 64)]


def band(roll, r, r0, r1, xb, m=7):
    """端面凸輪帶：半徑 r0–r1 的環，右面為滾子包絡（每一圈半徑各算一次）、左面在 xb。"""
    rho = np.linspace(r0, r1, m)
    n = 720
    b = np.arange(n) * 360.0 / n

    def ring(q, x):
        yz = polar(b, q)
        return np.column_stack([np.broadcast_to(x, n), yz])
    face = [ring(q, K.axial_profile(roll, r, q, n)[1]) for q in rho]
    return closed_loft([ring(r0, xb), *face, ring(r1, xb)])


BAND10 = (7.52, 8.15)              # 外帶（傳送滾子）內外半徑
BAND11 = (6.15, 6.88)               # 內帶（移轉滾子）；外緣讓開傳送滾子
X_WEB10 = P.CAM_X[10]               # 凸輪 10 輻板；右面是 D 的 DR_SafetyPawlCam 的安裝面
SPC_POCKET = (2.45, 7.33, 153.0, 189.0)     # 外帶背面讓給 DR_SafetyPawlCam 的凹槽：右界 X、內半徑、方位（度）


def cams(A):
    ax = (CY, CZ)
    x0, x1 = P.CAM_SHAFT_X
    sh = A.add("DR_CamShaft", g.cyl(P3(x0, ax), P3(x1, ax), R_CAM, 64, ch=.06), P3(0, ax), bevel=0)
    A.drive(sh, "rx", "cam", lambda t: t, [0, 360])
    A.turn(sh, X)
    for (a, b), n in ((P.BRK_L, "FR_CamBracketL"), (P.BRK_R, "FR_CamBracketR")):
        A.add("DR_CamBearing", tube(a, b, ax, R_CAM + .219, R_CAM + .003, 64), P3((a + b) / 2, ax), parent=n, bearing=1, bevel=0)
    # 擋圈 C-91：左件嵌在凸輪 3 凹面內，右件靠右支架軸承
    for a, b, d in ((P.BRK_L[1] + .008, P.BRK_L[1] + 2.008, 1), (P.BRK_R[0] - 2.008, P.BRK_R[0] - .008, -1)):
        e, f = (a, b) if d > 0 else (b, a)
        prof = [(0, 2.25), (.42 * d, 2.25), (.42 * d, 2.02), (2.0 * d, 2.02)]
        m = g.cut(g.turned(P3(e, ax), (d, 0, 0), [(abs(z), r) for z, r in prof], 64), g.hole(P3(a - 1, ax), P3(b + 1, ax), R_CAM + .002, 64))
        A.add("DR_CamCollar", m, P3((a + b) / 2, ax), parent=sh)

    def add(part, solids, x, **kw):
        return A.add(part, solids, P3(x, ax), bevel=0, **kw)
    add("DR_Cam01FirstElevator", [*cam_solids(1, (P.CAM_X[1][0], P.CAM_X[1][1] + .05), (-18.2, -17.8), .75, 5, 1.2),
                                  tube(P.CAM_X[1][1], P.BRK_L[0] - .06, (CY, CZ), 2.6, R_CAM + .002, 64)], -18.0)
    # 凸輪 3：盤形輻板把環板帶到左側，讓出傘齒輪與方塊的空間（給模組 06）
    hb = g.outer(R_CAM + .002, 96)
    dish = g.ring([(-10.84, hb), (-9.005, hb), (-9.005, R_HUB), (-10.42, R_HUB), (-10.62, 3.05), (-11.82, 4.75), (-11.82, 8.9), (-12.25, 8.9),
                   (-12.25, 4.55), (-10.84, 2.62)], P3(0, ax), X, 96)
    c3 = add("DR_Cam03MoldTurning", dish, -11.8, minus=[g.ex("x", w, -13, -10) for w in windows(5, 3.5, lambda t: 4.75, 1.0, 36)])
    b, p = K.radial_profile(*K.CAMS[2][:2], n=N_CAM)
    c2 = add("DR_Cam02Shifter", g.ex("x", polar(b, p), *P.CAM_X[2], holes=[g.hcircle(CY, CZ, 4.95, 96)]), -13.2)
    for a in (72, 192, 312):
        y, z = polar(a, 5.32)[0]
        A.fuse(c3, g.cyl((-12.30, y, z), (P.CAM_X[2][0] + .955, y, z), .34, 28))
    add("DR_Cam04ViseClosing", cam_solids(4, (-8.995, -8.45), (-8.98, -8.62)), -8.9)
    add("DR_Cam05Justification", cam_solids(5, (-8.44, -7.33), (-8.1, -7.7)), -7.9)
    add("DR_Cam06SecondElevator", cam_solids(6, (-7.32, -5.96), (-6.95, -6.55), .6, 6, 1.0), -6.75)
    c7 = add("DR_Cam07Pump", cam_solids(7, (-5.95, -4.58), (-5.6, -5.25), .7), -5.2)
    add("DR_Cam08Pot", cam_solids(8, (-4.57, -3.36), (-4.2, -3.8)), -3.97)
    # 泵凸輪片 C-1138：右半寬、陡降段，與本體同一輪廓
    b, p = K.radial_profile(*K.CAMS[7][:2], n=N_CAM)
    sec = (b < 24) | (b > 338)
    o = np.argsort((b[sec] + 180) % 360)
    top = polar(b[sec][o], p[sec][o])
    low = polar(b[sec][o][::-10], 5.62)
    xm = sum(P.CAM_X[7]) / 2
    add("DR_PumpCamShoe", g.ex("x", np.vstack([top, low]), xm, P.CAM_X[7][1]), xm)
    q = b[sec][o]
    A.cut(c7, g.ex("x", np.vstack([polar(np.linspace(q[0] - 360 - .05, q[-1] + .05, 40), 7.2), polar(np.linspace(q[-1] + .05, q[0] - 360 - .05, 40), 5.609)]),
                   xm - .001, P.CAM_X[7][1] + .5))
    gear9(A, add)
    cam10(A, add)
    # 三支長螺栓 C-1567：由大齒輪右側穿過 7+8、5+6、4，旋入凸輪 3 的輪轂
    for a in (90, 210, 330):
        y, z = polar(a, 2.28)[0]
        A.screw("DR_CamBolt", .5, 7 + 15 / 16, (P.CAM_X[9][1], y, z), (-1, 0, 0), "hex", hh=.30,
                through=["DR_Cam09MoldGear", "DR_Cam08Pot", "DR_Cam07Pump", "DR_Cam06SecondElevator", "DR_Cam05Justification",
                         "DR_Cam04ViseClosing"], into="DR_Cam03MoldTurning", parent=sh)
    return sh


GEAR_AT = math.degrees(math.atan2(DZ - CZ, DY - CY))       # 大齒輪軸 → 驅動軸的方位
R_GEAR = P.CAM_GEAR_T / P.DRIVE_DP / 2
R_PIN = P.CAM_PINION_T / P.DRIVE_DP / 2


def gear9(A, add):
    x0, x1 = P.CAM_X[9]
    xs = -.905                                              # 溝槽外口
    prof = g.gear_profile(P.CAM_GEAR_T, P.DRIVE_DP, shift=-.25, backlash=.012, k=3, rot=(GEAR_AT + 180 / P.CAM_GEAR_T) * D2R)
    toothed = g.ex("x", [(y + CY, z + CZ) for y, z in prof], x0, x1, holes=[g.hcircle(CY, CZ, 7.35, 96)])
    b, near = K.radial_profile(*K.CAMS[9][:2], n=N_CAM)
    _, far = K.radial_profile(*K.CAMS[9][:2], n=N_CAM, side="far", clear=.012)
    plate = g.ex("x", polar(np.arange(0, 360, 3.0), 7.5), -2.62, -2.16, holes=[g.hcircle(CY, CZ, R_CAM + .2, 64)] +
                 windows(5, R_HUB + .3, lambda t: 4.55, 1.1))
    inner = g.ex("x", polar(b, near), -2.26, xs, holes=[g.hcircle(CY, CZ, 4.75, 96)])
    c9 = add("DR_Cam09MoldGear", [toothed, plate, inner, tube(-3.35, x1, (CY, CZ), R_HUB, R_CAM + .002, 64)], -2.55)
    # 溝槽外壁：大小兩片（C-1560、C-1651）鎖在大齒輪右面
    small = (196.0, 222.0)
    ej = K.EJ.lug() % 360

    def wall(a0, a1):
        t = np.arange(a0, a1 + .01, .5)
        return g.ex("x", np.vstack([polar(t, 7.70), polar(t[::-1], np.interp(t[::-1] % 360, np.append(b, 360), np.append(far, far[0])))]), x1, xs)
    big = add("DR_MoldShoeLarge", wall(small[1] + .1, small[0] + 360 - .1), -1.3)
    add("DR_MoldShoeSmall", wall(*small), -1.3)
    # 推出凸輪 C-183：徑向面在方位 lug()、尖端半徑 tip()，頂面往後降
    tip, foot = K.EJ.tip(), 7.52
    pts = [(ej, foot), (ej, tip), (ej - 1.2, tip - .012), (ej - 6, tip - .13), (ej - 9, foot + .05)] + [(ej - 9 + i, foot) for i in range(9)]
    ex = [(a, r) for a, r in pts]
    blk = g.ex("x", [tuple(polar(a, r)[0]) for a, r in ex[::-1]], x1, xs - .02)
    add("DR_EjectorCam", blk, -1.3)
    A.cut(big, g.ex("x", np.vstack([polar(np.linspace(ej - 9.05, ej + .03, 8), 8.2), polar(np.linspace(ej + .03, ej - 9.05, 19), foot - .004)]),
                    x1 - .1, xs + .1))
    return c9


def cam10(A, add):
    x0, x1 = X_WEB10
    n = 5
    disc = g.ex("x", polar(np.arange(0, 360, 2.5), R_GRV), x0, x1,holes=[g.hcircle(CY, CZ, R_CAM + .2, 64)] +
                windows(n, R_HUB + .3, lambda t: 5.95, 1.5, start=18))
    hub = tube(.64, P.BRK_R[0] - 2.02, (CY, CZ), R_HUB, R_CAM + .002, 64)
    s = [disc, hub, band(*K.CAMS[10][:2], *BAND10, x1 - .15), band(*K.CAMS[11][:2], *BAND11, x1 - .15)]
    c10 = add("DR_Cam10Delivery", s, 2.3)
    A.cut(c10, g.ring([(1.9, R_GRV), (GRV_X, R_GRV), (GRV_X, 8.5), (1.9, 8.5)], P3(0, (CY, CZ)), X, 144))
    xp, rp, a0, a1 = SPC_POCKET
    A.cut(c10, g.ex("x", g.ccw(g.arc(CY, CZ, 9.0, a0, a1, 36) + g.arc(CY, CZ, rp, a1, a0, 36)), x1, xp))
    # 推出桿回位凸耳：板臂鎖在輪轂左面，尖端半徑 tip_back()、徑向面方位 lug_back()
    az, tip = K.EJ.lug_back(), K.EJ.tip_back()
    w = 1.05
    arm = [(-w, 1.9), (.55, 1.9), (.55, 6.2), (0, 6.9), (0, tip), (-.12, tip - .004), (-.75, tip - .16), (-w, tip - .45)]
    #      (切向, 徑向)：徑向面為切向 0
    c, s_ = math.cos(az * D2R), math.sin(az * D2R)
    poly = [(CY + r * c - t * s_, CZ + r * s_ + t * c) for t, r in arm]
    add("DR_EjectorLug", g.ex("x", poly, .29, .635), .46)


# ── 驅動軸、離合器、驅動輪 ───────────────────────────────────────
def drive_shaft(A):
    ax = (DY, DZ)
    # 軸承座：平放在底座台面上，兩支螺栓（A-600；LMP p.278「attached to the machine base」）
    T = P.BASE_TOP
    a, b = BRG_X
    s = [g.cyl(P3(a, ax), P3(b, ax), 1.12, 48), g.box(a, b, DY - 1.75, DY + 1.75, T, T + .55), g.box(a, b, DY - 1.0, DY + 1.0, T, DZ),
         g.cyl(((a + b) / 2, DY, DZ), ((a + b) / 2, DY, DZ + 1.35), .3, 24)]
    brg = A.add("DR_DriveBearing", s, P3((a + b) / 2, ax), parent="FR_Base", bearing=1, cast=dict(fillet=.15, round_=.06, voxel=.06))
    A.cut(brg, g.hole(P3(a - 1, ax), P3(b + 1, ax), R_DRV + .003, 48), g.box(a - 1, a, DY - 3, DY + 3, T - 1, DZ + 3), g.box(b, b + 1, DY - 3, DY + 3, T - 1, DZ + 3),
          g.box(a - 1, b + 1, DY - 3, DY + 3, T - 1, T))
    A.oil(brg, ((a + b) / 2, DY, DZ + 1.35), (0, 0, 1))
    A.cut("FR_CamBracketR", g.box(P.BRK_R[0] + .3, BRG_X[0], DY - 1.95, DY + 1.6, DZ - 1.38, DZ + .6))     # 凸緣與叉桿的空間
    # 左端軸承：底座後緣伸出的托座（目錄圖上擋圈與小齒輪之間的軸頸）
    xl = (-4.80, -3.56)
    A.fuse("FR_Base", g.cyl(P3(xl[0], ax), P3(xl[1], ax), .92, 40),
           g.ex("x", [(8.6, T - .9), (DY - 1.2, T - .9), (DY + .75, DZ - .5), (DY - .3, DZ + .85), (DY - 1.3, T + .5), (8.6, T - .02)], xl[0] + .15, xl[1] - .15))
    A.cut("FR_Base", g.hole(P3(xl[0] - .5, ax), P3(xl[1] + .5, ax), .503, 40), g.cyl(P3(xl[0] - .6, ax), P3(xl[0], ax), 1.25), g.cyl(P3(xl[1], ax), P3(xl[1] + .6, ax), 1.25))
    # 空心軸
    xr = 15.70
    body = g.turned(P3(-5.50, ax), X, [(0, .46), (.04, .50), (3.90, .50), (3.90, R_DRV), (xr + 5.46, R_DRV), (xr + 5.50, R_DRV - .04)], 48)
    cav = (11.20, 14.70)
    slot = (FLG_L + .2 - THROW - .17, FLG_L + .2 + .17)
    tool = g.turned(P3(7.2, ax), X, [(0, .265), (cav[0] - 7.2, .265), (cav[0] - 7.2, .44), (cav[1] - 7.2, .44), (cav[1] - 7.2, .265), (xr - 6.2, .265)], 32)
    sh = A.add("DR_DriveShaft", body, P3(0, ax), minus=[tool], bevel=0)
    A.cut(sh, g.box(*slot, DY - 1, DY + 1, DZ - .135, DZ + .135))
    A.drive(sh, "rx", "cam", lambda t: -P.CAM_GEAR_T / P.CAM_PINION_T * t, [0, 360])
    A.turn(sh, X)
    x0, x1 = P.CAM_X[9]
    pin = g.gear_profile(P.CAM_PINION_T, P.DRIVE_DP, shift=.25, backlash=.012, k=5, rot=(GEAR_AT + 180) * D2R)
    pn = A.add("DR_DrivePinion", g.ex("x", [(y + DY, z + DZ) for y, z in pin], x0, x1, holes=[g.hcircle(DY, DZ, .502, 32)]), P3((x0 + x1) / 2, ax), bevel=0)
    A.gear("DR_DrivePinion", "DR_Cam09MoldGear", P.CAM_PINION_T, P.CAM_GEAR_T, R_PIN, R_GEAR, X, X, master="cam")
    A.touch("DR_DrivePinion", "DR_Cam09MoldGear", "齒面嚙合", .05)
    col = A.add("DR_PinionCollar", tube(-5.42, xl[0] - .01, ax, .78, .502, 32), P3(-5.1, ax), parent=sh)
    A.pin("DR_PinionPin", 5 / 16, (-5.12, DY, DZ - .77), (-5.12, DY, DZ + .77), through=[col, sh], parent=sh)
    A.pin("DR_PinionPin", 5 / 16, (-1.25, DY, DZ - .68), (-1.25, DY, DZ + .68), through=[sh], parent=sh)
    # 離合器桿、凸緣、擋圈、彈簧
    rod = A.add("DR_ClutchRod", g.cyl(P3(FLG_L - .15, ax), P3(X_COL + .36, ax), .25, 24, ch=.03), P3(X_COL, ax), parent=sh)
    A.drive(rod, "x", "cam", rod_x, KN)
    flg = A.add("DR_ClutchFlange", g.cut(g.turned(P3(FLG_L - .85, ax), X, [(0, .92), (.85, .92), (.85, 1.25), (1.25, 1.25)], 48),
                                       g.hole(P3(5, ax), P3(12, ax), R_DRV + .004, 48)), P3(FLG_L, ax), parent=rod)
    xs = FLG_L + .2
    A.pin("DR_Screw", .25, (xs, DY - 1.22, DZ), (xs, DY + 1.22, DZ), through=[flg, rod], parent=flg)
    rc = A.add("DR_ClutchRodCollar", tube(11.72, 12.07, ax, .42, .251, 28), P3(11.9, ax), parent=rod)
    A.spring("DR_ClutchSpring", sh, P3(cav[1] - .002, ax), rc, P3(12.072, ax), .68, .08, 14, {"cam": KN}, ends="closed")
    clutch(A, sh, rod)
    pulley(A)
    return sh


def clutch(A, sh, rod):
    ax = (DY, DZ)
    hx = (14.20, 15.50)
    xr = 14.88                                              # 摩擦蹄滑桿軸線的 X
    s = [g.cyl(P3(hx[0], ax), P3(hx[1], ax), 1.22, 48)]
    for q in (1, -1):
        s += [g.ex("x", [(DY + q * r, DZ + z) for r, z in ((.6, .62), (4.6, .36), (4.6, -.36), (.6, -.62))][::q], hx[0], hx[0] + .36),
              g.cyl((xr, DY + q * 1.0, DZ), (xr, DY + q * 1.95, DZ), .42, 28), g.box(hx[0], xr, *sorted((DY + q * 1.0, DY + q * 1.95)), DZ - .42, DZ + .42),
              g.cyl((xr, DY + q * 4.0, DZ), (xr, DY + q * 4.62, DZ), .42, 28), g.box(hx[0], xr, *sorted((DY + q * 4.0, DY + q * 4.62)), DZ - .36, DZ + .36)]
    arm = A.add("DR_ClutchArm", s, P3(xr, ax), bevel=.02)
    A.cut(arm, g.hole(P3(hx[0] - 1, ax), P3(hx[1] + 1, ax), R_DRV + .002, 48))
    kx = (hx[0] + .1, hx[1] - .02)
    A.add("DR_ClutchArmKey", g.box(*kx, DY - .125, DY + .125, DZ + .56, DZ + .84), (sum(kx) / 2, DY, DZ + .7), bevel=.01)
    for it in (arm, sh):
        A.cut(it, g.box(kx[0] - .003, kx[1] + .6, DY - .127, DY + .127, DZ + .558, DZ + .843))
    # 連桿環：前後各一個耳夾住連桿
    col = [g.cyl(P3(X_COL - .3, ax), P3(X_COL + .3, ax), .42, 32)]
    for q in (1, -1):
        for u in (.15, -.33):
            col.append(g.ex("z", g.hull_circles([(X_COL, DY + q * R_COL, .2), (X_COL, DY + q * .2, .28)]), DZ + u, DZ + u + .18))
    cl = A.add("DR_FrictionLinkCollar", col, P3(X_COL, ax), parent=rod, bevel=.01)
    A.cut(cl, g.hole(P3(X_COL - 1, ax), P3(X_COL + .32, ax), .252, 24))
    for q in (1, -1):
        A.cut(cl, g.box(X_COL - .4, X_COL + .4, *sorted((DY + q * .40, DY + q * 1.0)), DZ - .147, DZ + .147))
    r0 = shoe_rho(0.0)
    for q in (1, -1):
        d = RHO_ENG - r0                                    # 脫開時整件往內退的量
        out = R_RIM - .002

        def arc(rr, h=19.0, n=16, d=d, q=q):
            t = np.linspace(-h, h, n) * D2R
            return [(DY + q * (rr * math.cos(a) - d), DZ + rr * math.sin(a)) for a in t]
        rb = out - LEATHER
        head = g.ex("x", g.ccw(arc(rb) + arc(rb - .30)[::-1]), 14.20, 15.32)
        rod_ = g.cyl((xr, DY + q * 1.05, DZ), (xr, DY + q * 6.3, DZ), .25, 24, ch=.02)
        stem = g.ex("x", g.ccw([(DY + q * y, DZ + z) for y, z in ((4.78, .30), (5.6, .30), (6.45, .75), (6.45, -.75), (5.6, -.30), (4.78, -.30))]), 14.62, 15.14)
        lug = [g.ex("z", g.hull_circles([(X_SHOE, DY + q * r0, .22), (15.0, DY + q * r0, .26)]), DZ + u, DZ + u + .16) for u in (.15, -.31)]
        sho = A.add("DR_FrictionShoe", [head, stem, rod_, *lug], (xr, DY + q * r0, DZ), parent=arm, bevel=.01)
        A.cut(sho, g.box(15.17, 16.0, *sorted((DY + q * (r0 - .45), DY + q * (r0 + .45))), DZ - .147, DZ + .147))
        A.cut(arm, g.hole((xr, DY + q * .80, DZ), (xr, DY + q * 5, DZ), .252, 24))
        A.drive(sho, "y", "cam", lambda t, q=q: q * (shoe_rho(rod_x(t)) - r0), KN)
        lea = A.add("DR_FrictionBuffer", g.ex("x", g.ccw(arc(out) + arc(rb)[::-1]), 14.20, 15.32), (xr, DY + q * (rb - d), DZ), parent=sho, bevel=0)
        for x in (14.45, 15.07):
            for a in (-13, 13):
                n = np.array((0, -q * math.cos(a * D2R), -math.sin(a * D2R)))
                p = np.array((x, DY + q * (out * math.cos(a * D2R) - d), DZ + out * math.sin(a * D2R)))
                A.screw("DR_BufferScrew", .164, 5 / 16, p, n, "flat", through=[lea], into=sho, seat=.05)
        pc = np.array((X_COL, DY + q * R_COL, DZ))
        ps = np.array((X_SHOE, DY + q * r0, DZ))
        u = (ps - pc) / np.linalg.norm(ps - pc)
        B = np.stack([u, np.cross((0, 0, 1), u), (0, 0, 1)], 1)
        L = L_LINK
        shape = g.union(g.ex("z", g.hull_circles([(0, 0, .13), (L, 0, .13)]), -.11, .11), g.cyl((0, 0, -.14), (0, 0, .14), .2, 24), g.cyl((L, 0, -.14), (L, 0, .14), .2, 24))
        lk = A.add("DR_FrictionLink", shape, pc, B, cl, local=True)
        A.aim(lk, sho, ps, {"cam": KN})
        A.joint(lk, cl, pc, "連桿–連桿環")
        A.pin("DR_FrictionLinkPin", .25, pc - (0, 0, .33), pc + (0, 0, .33), through=[lk, cl], parent=cl)
        A.pin("DR_FrictionLinkPin", .25, ps - (0, 0, .31), ps + (0, 0, .31), through=[lk, sho], parent=sho)
    A.touch("DR_FrictionBuffer", "DR_PulleyGear", "接合時皮襯壓緊驅動輪內緣", .30)


MESH_AT = math.degrees(math.atan2(MZ - DZ, MY - DY))        # 驅動輪 → 馬達小齒輪的方位


def pulley(A):
    ax = (DY, DZ)
    x0, x1 = P.PULLEY_GEAR_X
    ro = P.PULLEY_FACE_D / 2
    prof = g.gear_profile(P.PULLEY_T, P.PULLEY_DP, backlash=.010, k=2, rot=(MESH_AT + 180 / P.PULLEY_T) * D2R)
    ring = g.ex("x", [(y + DY, z + DZ) for y, z in prof], x0, x1, holes=[g.hcircle(DY, DZ, ro - .1, 128)])
    rim = g.ex("x", g.circle(DY, DZ, ro, 160), x0 + .24, 15.45, holes=[g.hcircle(DY, DZ, R_RIM, 160)])
    web = g.ex("x", g.circle(DY, DZ, R_RIM + .1, 128), x0 + .24, x0 + .62,
               holes=[g.hcircle(DY, DZ, 1.0, 48)] + windows(4, 1.75, lambda t: 6.55, 1.35, 45, ax, .5))
    hub = tube(BRG_X[1] + .01, 14.10, ax, 1.35, .93, 48)
    w = A.add("DR_PulleyGear", [ring, rim, web, hub], P3(x0 + .4, ax), parent="DR_DriveBearing", bevel=0)
    A.drive(w, "rx", "drive", lambda t: P.RPM["pulley"] * 6 * t, [0, 1], extend=True)
    A.turn(w, X)
    A.add("DR_PulleyBushing", tube(BRG_X[1] + .02, 14.09, ax, .928, R_DRV + .003, 48), P3(12.4, ax), parent=w, bearing=1)


# ── 中間軸 ───────────────────────────────────────────────────────
R_INT = 0.50                        # 中間軸半徑 C
RIGHT_X = (31.80, 33.90)            # FR_DistSupport 上中間軸右軸承的 X 範圍（等 m11 凸台尺寸）


def vee(p, axis, prof_r, od, grooves, ends, bore):
    """V 槽皮帶輪：p 為軸上參考點、grooves 為槽中心的軸向位置、ends 為兩端面（皆沿 axis 自 p 起算）。"""
    def w(r):
        return .133 + (r - prof_r) * math.tan(20 * D2R)
    rb = prof_r - .17
    pr = [(ends[0], od - .02), (ends[0] + .02, od)]
    for q in sorted(grooves):
        pr += [(q - w(od), od), (q - w(rb), rb), (q + w(rb), rb), (q + w(od), od)]
    pr += [(ends[1] - .02, od), (ends[1], od - .02)]
    axis = np.asarray(axis, float)
    p = np.asarray(p, float)
    return g.cut(g.turned(p, axis, pr, 96), g.hole(p + axis * (ends[0] - 1), p + axis * (ends[1] + 1), bore, 40))


def spiral_bevel(T, T2, dp, face, hand, bore, phase, back=.18, m=7, spiral=28.0, backlash=.014):
    """螺旋傘齒輪（軸沿 +Z、節錐頂在原點、齒輪朝原點變小）。hand＝±1 兩輪相反；phase 為大端第 0 齒中心的方位（度）。"""
    delta = math.degrees(math.atan2(T, T2))
    pts, small, _ = g.bevel_teeth(T, dp, delta, face, backlash=backlash, k=3, add=.8, ded=1.05)
    A0 = T / dp / 2 / math.sin(delta * D2R)
    out = []
    for u in np.linspace(1.0, small, m):
        R = A0 * u
        tw = hand * math.degrees(math.tan(spiral * D2R) * math.log(1 / u) / math.sin(delta * D2R))
        out.append((pts * u) @ g.rotm("z", tw + phase).T)
        assert R > 0
    def ang(ring):
        return np.unwrap(np.arctan2(ring[:, 1], ring[:, 0]))
    gap = np.abs(np.diff(np.append(ang(out[0]), ang(out[0])[0] + 2 * math.pi * np.sign(ang(out[0])[-1] - ang(out[0])[0])))).max()
    rbo = bore / math.cos(gap / 2 + .03)                    # 點距不均，用最大間距換算外切半徑

    def inner(a, z):
        return np.column_stack([rbo * np.cos(a), rbo * np.sin(a), np.full(len(a), z)])
    zb = out[0][:, 2].max() + back
    bk = out[0].copy()
    a = np.arctan2(bk[:, 1], bk[:, 0])
    rr = np.hypot(out[0][:, 0], out[0][:, 1]).min() - .01
    bk = np.column_stack([rr * np.cos(a), rr * np.sin(a), np.full(len(a), zb)])
    zs = out[-1][:, 2].min()
    a0, a1 = ang(out[0]), ang(out[-1])
    a1 = a1 - 2 * math.pi * np.round(np.mean(a1 - a0) / 2 / math.pi)
    bores = [inner(a1 + (a0 - a1) * s, zs + (zb - zs) * s) for s in np.linspace(0, 1, 9)]
    return closed_loft([bk, *out, *bores]), zb


def inter(A):
    ax = (IY, IZ)
    x0, x1 = P.INTER_X
    xm = P.BELT_MAIN_X
    # 左端托架（EP31 Fig. 13 #6）：L 形板貼立柱右壁，凸台往右伸進驅動輪的凹面內
    xa = P.ASM_SHAFT[0]
    yb = (IY + P.BELT_ASM_Y) / 2 - .35                      # 短軸軸承中心
    xw, xe = C["x1"], xm + .20                              # 立柱右壁、凸台端面
    pl = g.fillet([(-11.8, 37.9), (IY - 1.25, 37.9), (IY - 1.25, IZ - 1.2), (IY + 1.25, IZ - 1.2), (IY + 1.25, 37.9), (-5.9, 37.9), (-5.9, 40.6), (-11.8, 40.6)],
                  [.4, .3, .8, .8, .3, .4, .4, .4])
    brk = A.add("DR_InterBracket", [g.ex("x", pl, xw, xw + .60), g.turned(P3(xw + .1, ax), X, [(0, 1.15), (.9, 1.12), (2.6, .92), (xe - xw - .1, .86)], 48),
                                    g.cyl((xm - 1.35, IY, IZ), (xm - 1.35, IY, IZ + 1.2), .27, 24)],
                P3(xw + .3, ax), parent="FR_Column", bearing=1, cast=dict(fillet=.25, round_=.08, voxel=.07))
    A.cut(brk, g.hole(P3(x0 - .25, ax), P3(xe + 1, ax), .627, 40), g.box(xw - 1, xw, -13, -4, 34, 42), g.box(xe, xe + 1, IY - 2, IY + 2, IZ - 2, IZ + 2))
    A.oil(brk, (xm - 1.35, IY, IZ + 1.2), (0, 0, 1), depth=.9)
    for p in ((-10.0, 40.0), (-6.65, 40.1), (-11.2, 38.4)):
        A.screw("DR_Screw", .5, 1.3, P3(xw + .60, p), X_, "hex", hh=.33, through=[brk], into="FR_Column", parent="FR_Column", spot=.8)
    A.add("DR_InterBushing", tube(x0 - .02, xe, ax, .625, R_INT + .003, 40), P3((x0 + xe) / 2, ax), parent=brk, bearing=1, bevel=0)
    # 右側兩個凸台在 FR_DistSupport 上：鏜孔、放襯套
    ds = "FR_DistSupport" if "FR_DistSupport" in A.items else None
    if ds:
        A.cut(ds, g.hole(P3(RIGHT_X[0] - .5, ax), P3(RIGHT_X[1] + .5, ax), .627, 40), g.hole((xa, yb - 1.4, IZ), (xa, yb + 1.4, IZ), .502, 36))
        A.add("DR_InterBushing", tube(*RIGHT_X, ax, .625, R_INT + .003, 40), P3(sum(RIGHT_X) / 2, ax), parent=ds, bearing=1, bevel=0)
        A.add("DR_InterBushing", g.cyl((xa, yb - .85, IZ), (xa, yb + .85, IZ), .50, 36, bore=.378), (xa, yb, IZ), parent=ds, bearing=1, bevel=0)
    sh = A.add("DR_InterShaft", g.cyl(P3(x0, ax), P3(x1, ax), R_INT, 40, ch=.03), P3(25, ax), parent=brk, bevel=0)
    A.drive(sh, "rx", "drive", lambda t: P.RPM["inter"] * 6 * t, [0, 1], extend=True)
    A.turn(sh, X)
    rp = P.INTER_PULLEY_D / 2
    bore = R_INT + .002
    A.add("DR_InterPulley", g.cut(g.turned(P3(xm - .68, ax), X, [(0, rp - .03), (.03, rp), (1.33, rp), (1.36, rp - .03), (1.36, .92), (2.0, .88)], 96),
                                  g.cyl(P3(xm - 2, ax), P3(xe + .01, ax), rp - .2, 64),
                                  g.hole(P3(13, ax), P3(17, ax), bore, 40)), P3(xm, ax), bevel=0)
    A.add("DR_KeyboardPulley", vee(P3(P.BELT_KB_X, ax), X, P.KB_PULLEY_D[0] / 2, P.KB_PULLEY_D[0] / 2 + .14, (0,), (-.36, .36), bore), P3(P.BELT_KB_X, ax), bevel=0)
    A.add("DR_DistPulley", vee(P3(P.BELT_DIST_X, ax), X, P.DIST_PULLEY_D[1] / 2, P.DIST_PULLEY_D[0] / 2, (0, -.47), (-.76, .40), bore), P3(P.BELT_DIST_X, ax), bevel=0)
    # 組字器傳動：主動輪在 +X 側、從動輪在中間軸前方
    za = IZ                                                 # 傘齒輪兩軸必須相交：短軸與中間軸同高（P.ASM_SHAFT 的 Z 應等於 INTER_AXIS 的 Z）
    Ta, Tb, dp = P.AS_BEVEL
    ye = P.BELT_ASM_Y - .48
    s2 = A.add("DR_AssemblerShaft", g.cyl((xa, IY - .72, za), (xa, ye, za), .375, 32, ch=.02), (xa, yb, za), parent=ds or "FR_Column", bevel=0)
    A.drive(s2, "ry", "drive", lambda t: P.RPM["asm_shaft"] * 6 * t, [0, 1], extend=True)
    A.turn(s2, (0, 1, 0))
    A.add("DR_AssemblerPulley", vee((xa, P.BELT_ASM_Y, za), (0, 1, 0), P.ASM_PULLEY_D[0] / 2, 4.0625 / 2, (0,), (-.34, .34), .377), (xa, P.BELT_ASM_Y, za), bevel=0)
    # 節錐頂在兩軸交點；主動輪局部 +Z → +X，從動輪局部 +Z → −Y
    apex = np.array((xa, IY, za))
    Ra = np.array([[0, 0, 1], [1, 0, 0], [0, 1, 0]], float)     # 局部 x→Y、y→Z、z→X
    Rb = np.array([[1, 0, 0], [0, 0, -1], [0, 1, 0]], float)    # 局部 x→X、y→Z、z→−Y
    # 節點方向：主動輪看從動輪在 −Y（局部 180°）；從動輪看主動輪在 +X（局部 0°）
    ga, zba = spiral_bevel(Ta, Tb, dp, .55, 1, bore, 180.0)
    gb, zbb = spiral_bevel(Tb, Ta, dp, .55, -1, .377, 180.0 / Tb)
    ha = tube(zba - .02, zba + .5, (0, 0), .80, bore, 40).xf(np.array([[0, 1, 0], [0, 0, 1], [1, 0, 0]], float))
    hb = tube(zbb - .02, zbb + .16, (0, 0), .58, .377, 32).xf(np.array([[0, 1, 0], [0, 0, 1], [1, 0, 0]], float))
    A.add("DR_BevelDriver", [ga.xf(Ra, apex), ha.xf(Ra, apex)], P3(xa + 1, ax), bevel=0)
    A.add("DR_BevelDriven", [gb.xf(Rb, apex), hb.xf(Rb, apex)], (xa, IY - 1.6, za), bevel=0)
    mid = 1 - .275 / math.hypot(Ta / dp / 2, Tb / dp / 2)
    A.gear("DR_BevelDriver", "DR_BevelDriven", Ta, Tb, Ta / dp / 2 * mid, Tb / dp / 2 * mid, X, (0, 1, 0), sense=1)
    A.touch("DR_BevelDriver", "DR_BevelDriven", "螺旋傘齒輪齒面嚙合", .10)
    belt(A)


def tangent(c1, r1, c2, r2, side):
    """兩圓外公切線：回傳 (法向, 圓 1 切點, 圓 2 切點)。"""
    a, b = np.array(c1, float), np.array(c2, float)
    d = b - a
    L = np.hypot(*d)
    u = d / L
    n = np.array((-u[1], u[0])) * side
    s = (r1 - r2) / L
    m = u * s + n * math.sqrt(1 - s * s)
    return m, a + m * r1, b + m * r2


def belt(A):
    """平皮帶 C-1661：包在驅動輪平面與中間軸驅動輪上，穿過後橫梁的窗；惰輪貼在下股外側。"""
    w, t = P.BELT_MAIN
    xm = P.BELT_MAIN_X
    r1, r2 = P.PULLEY_FACE_D / 2, P.INTER_PULLEY_D / 2
    c1, c2 = (DY, DZ), (IY, IZ)
    lo, _, _ = tangent(c1, r1, c2, r2, 1)                   # 下股（前側）
    up, _, _ = tangent(c1, r1, c2, r2, -1)                  # 上股
    a_lo, a_up = (math.degrees(math.atan2(m[1], m[0])) for m in (lo, up))

    def loop(e):
        # 驅動輪：由下股切點逆時針（經下、後方）到上股切點；中間軸輪：由上股到下股（經上、前方）
        s1 = a_lo % 360
        e1 = a_up % 360 + 360
        s2 = a_up % 360
        e2 = a_lo % 360
        return g.arc(*c1, r1 + e, s1, e1, 72) + g.arc(*c2, r2 + e, s2, e2, 28)
    b = A.add("DR_InterBelt", g.ex("x", loop(t), xm - w / 2, xm + w / 2, holes=[loop(.004)]), (xm, (DY + IY) / 2, (DZ + IZ) / 2), parent=None, bevel=0)
    A.touch("DR_InterBelt", "DR_PulleyGear", "皮帶包在驅動輪平面上", .30)
    A.touch("DR_InterBelt", "DR_InterPulley", "皮帶包在中間軸輪上", .30)
    p0 = np.array(c2) + lo * (r2 + t / 2)
    p1 = np.array(c1) + lo * (r1 + t / 2)
    # 惰輪 C-1623：軸柱由立柱右壁伸出
    ri = 1.5
    y = C["y1"] - 1.15
    n = lo
    k = (y - n[0] * (ri + t / 2 + .002) - p0[0]) / (p1[0] - p0[0])
    q = p0 + (p1 - p0) * k + n * (ri + t / 2 + .002)
    xw = C["x1"]
    A.fuse("FR_Column", g.cyl(P3(xw - .6, q), P3(xm - .85, q), .62, 32))
    A.cut("FR_Column", g.cyl(P3(xm - .85, q), P3(xm - .3, q), 1.0))
    idl = A.add("DR_Idler", g.cut(g.turned(P3(xm - .7, q), X, [(0, ri - .03), (.03, ri), (1.37, ri), (1.40, ri - .03)], 64),
                                  g.ring([(.5, .75), (2, .75), (2, ri - .18), (.5, ri - .18)], P3(xm - .7, q), X, 64),
                                  g.hole(P3(xm - 2, q), P3(xm + 2, q), .378, 32)), P3(xm, q), bevel=0)
    A.drive(idl, "rx", "drive", lambda s: -P.RPM["pulley"] * 6 * (r1 + t) / ri * s, [0, 1], extend=True)
    A.turn(idl, X)
    A.screw("DR_Screw", .75, 2.75, P3(xm + .72, q), (-1, 0, 0), "fil", into="FR_Column", hh=.25, hd=1.3)
    A.touch("DR_InterBelt", "DR_Idler", "惰輪壓在皮帶外側", .30)


# ── 停機連桿（LMP Fig. 4-21、7-21；正常位置＝pawl 壓住上停止桿、離合器脫開） ─────────
def rot2(p, c, a):
    """(y,z) 或 (x,y) 平面內繞 c 轉 a 弧度。"""
    s, k = math.sin(a), math.cos(a)
    u, v = p[0] - c[0], p[1] - c[1]
    return np.array((c[0] + u * k - v * s, c[1] + u * s + v * k))


def solve(f, a, b):
    fa = f(a)
    for _ in range(70):
        m = (a + b) / 2
        v = f(m)
        if (v > 0) == (fa > 0):
            a, fa = m, v
        else:
            b = m
    return (a + b) / 2


XK = 2.90                           # 停止桿平面的 X：在模滑座（X ≤ 2.24）與傳送滾子臂（X ≥ 4.44）之間
WK = .145                           # 桿半厚
YB = C["y1"]                        # 立柱後壁
ZN = CZ - .80                       # pawl 鼻端壓住上停止桿的高度
R_GRV = 7.85                        # 凸輪 10 外帶背面的環槽半徑：上停止桿端與推桿在槽內
R_OUT = 8.29                        # pawl 鼻端外半徑：驅動軸表面離凸輪軸 8.33，不能再大
YN = CY - math.sqrt(R_OUT ** 2 - (ZN - CZ) ** 2)            # 鼻端外角的 Y
OVER = .15                          # 鼻端壓在桿端上的長度
PUSH = OVER + 1 / 16                # 推開量：離桿端 1/16（LMP p.279）
PP = (CY - math.sqrt(7.90 ** 2 - 1.1 ** 2), CZ + 1.10)     # pawl 鉸銷（正常位置）
R_ARC = math.hypot(YN - PP[0], ZN - PP[1])                  # 鼻端底面以鉸銷為圓心，推開時不擠壓桿端
A_IN = PUSH / (PP[1] - ZN)          # pawl 推開的角度（弧度）
U0 = (YN - .70, ZN - .10)           # 上停止桿支點
L0 = (YN - .70, ZN - 4.37)          # 下停止桿支點
R_NOSE = .18
Z_SCR = U0[1] - 1.06                # 調整螺絲軸線（臂長使桿端行程約 1/4，LMP p.279）
Y_SCR = U0[0] - 1.07                # 調整螺絲尖端
H0 = (Y_SCR - R_NOSE, Z_SCR)        # 下停止桿上端圓頭
Q0 = (6.10, CY - 4.0)               # 叉桿直立銷（X, Y）
PO = (3.10, YB + 3.2)               # 叉桿臂端的柱
R_POST = .20
E0 = (PO[1] - R_POST - R_NOSE, DZ + .50)                   # 下停止桿下端圓頭
X_FACE = FLG_L - .85                # 凸緣筒左端面（脫開）
G0 = (X_FACE - R_NOSE, DY)          # 叉端圓弧中心


@lru_cache(None)
def chain(r):
    """clutch_release＝r 時 (叉桿角, 下停止桿角, 上停止桿角)（弧度），由各接觸面依序解出。"""
    x = G0[0] - THROW * (1 - r) - (1 / 32) * (1 - r)        # 接合時叉與凸緣留 1/32（LMP p.277）
    f = solve(lambda a: rot2(G0, Q0, a)[0] - x, -.02, .2)
    py = rot2(PO, Q0, f)[1] - R_POST - R_NOSE
    lo = solve(lambda a: rot2(E0, L0, a)[0] - py, -.3, .05)
    h = rot2(H0, L0, lo)
    tip = (Y_SCR, Z_SCR)

    def gap(b):
        q, n = rot2(tip, U0, b), (-math.cos(b), -math.sin(b))
        return (h[0] - q[0]) * n[0] + (h[1] - q[1]) * n[1] - R_NOSE
    return f, lo, solve(gap, -.05, .6)


deg = math.degrees
T_PASS = (10.0, 13.0)               # pawl 滑過上停止桿後彈回（由 pawl 長與桿厚推得）


def pawl_in(t, t0=0.0):
    """停機 pawl 被推開的程度 0–1：手在 cam 0 推開，滑過上停止桿後由彈簧推回。"""
    t = (t - t0) % 360
    return min(1.0, t / .05) * (1 - K.cyc(min(1.0, max(0.0, (t - T_PASS[0]) / (T_PASS[1] - T_PASS[0])))))


T_SAFE = 320.0                      # 安全 pawl 通過上停止桿的凸輪角：移轉第二行程到底（319–323°）


def safe_in(t):
    """安全 pawl：移轉凸輪桿端的緩衝把它推開（LMP p.279），通過後彈回。"""
    a = t - T_SAFE
    return K.cyc(min(1.0, max(0.0, (a + 6) / 4))) * (1 - K.cyc(min(1.0, max(0.0, (a - T_PASS[0]) / (T_PASS[1] - T_PASS[0])))))


PAWL_X = (2.58, 3.33)
GRV_X = 3.38                        # 環槽右界：外帶端面最薄處 X 3.62


def pawl(A, part, az, fn, kn, tag):
    """az：相對停機 pawl 往旋轉後方轉的角度（度）。整組以停機位置建模後繞凸輪軸轉到位。"""
    c10 = "DR_Cam10Delivery"
    ax = np.array((0, CY, CZ))
    R = g.rotm("x", -az)

    def w(m):
        return m.xf(R, ax - R @ ax)

    def pt(p):
        return R @ (np.asarray(p, float) - ax) + ax
    t0 = math.atan2(ZN - PP[1], YN - PP[0])
    arc = [(PP[0] + R_ARC * math.cos(t0 + a), PP[1] + R_ARC * math.sin(t0 + a)) for a in np.linspace(0, .235, 6)]
    yi, zs = arc[-1][0], ZN + .50
    sl = math.tan(A_IN / 2)                                 # 彈簧座面取推開前後的中間斜度
    poly = arc + [(yi + sl * .45, zs + .45), (PP[0] + .20, PP[1] - .30), (PP[0] - .20, PP[1] - .15), (YN + .06, ZN + .75)]
    body = w(g.union(g.ex("x", g.ccw(poly), *PAWL_X), g.cyl((PAWL_X[0], *PP), (PAWL_X[1], *PP), .22, 28)))
    p0 = pt(((PAWL_X[0] + PAWL_X[1]) / 2, *PP))
    # 外帶背面的槽：左右兩壁（輻板與端面壁）夾住 pawl 尾端
    A.cut(c10, w(g.box(PAWL_X[0] - .03, GRV_X, YN - .5, yi + PUSH + .06, ZN - .14, PP[1] + .30)))
    it = A.add(part, body, p0, parent=c10, bevel=.01)
    A.drive(it, "rx", "cam", lambda t: deg(A_IN) * fn(t), kn)
    A.turn(it, X)
    A.pin("DR_PawlPin", .375, pt((SPC_POCKET[0] + .02, *PP)), pt((GRV_X + .17, *PP)), through=[it, c10], parent=c10)
    # 壓簧 C-52：座在徑向盲孔內，推 pawl 內面
    xm = (PAWL_X[0] + PAWL_X[1]) / 2 + .03
    a, b = pt((xm, yi + 1.10, zs)), pt((xm, yi + sl * .5 + .022, zs))
    A.cut(c10, g.hole(a, pt((xm, CY - 9.0, zs)), .335, 28))
    A.spring("DR_PawlSpring", c10, a + (0, 0, 0), it, b, 19 / 32 - .045, .045, 10, {"cam": kn}, ends="closed")
    return it


V0 = (4.00, K.DL.ROLL_Y - 1.62)            # 直立啟動桿的軸（X, Y）
ZR = DZ + 3.07                      # 啟動連接桿的高度
R0 = (V0[0] + .75, V0[1])           # 偏心柱 52 與下臂的接點（X, Y）
B0 = (8.55, C["y0"] - 3.5)          # 啟動手柄支點（X, Y）
A0 = (B0[0] - .75, B0[1])           # 手柄短臂銷
_d = np.array((R0[0] - A0[0], R0[1] - A0[1]))
ROD_D = _d / np.linalg.norm(_d)     # 連接桿方向（往後）
L_SL = 2.40                         # 連桿 E-149 孔距 C
F0 = np.array(A0) + ROD_D * L_SL    # 連接桿前端銷
X_FING = 2.86                    # 上臂 53 推 pawl 的位置
Y_FING = YN - .06


def finger_need():
    """上臂要推到的 Y：pawl 推開時外面在該高度的位置。"""
    return min(rot2((YN + .06 * h / .75, ZN + h), PP, A_IN)[0] for h in (.36, .50, .64)) - .001


W_ACT = solve(lambda a: rot2((X_FING, Y_FING - .10), V0, -a)[1] + .10 - finger_need(), 0.0, .9)      # 直立桿轉角（弧度，取正）


def rod_s(w):
    """直立桿轉 w（弧度，負＝起動）時連接桿往前移的距離：柱在下臂的槽內。"""
    return solve(lambda s: math.atan2(-s * ROD_D[1], .75 - s * ROD_D[0]) - w, 0.0, 2.0)


def handle_a(s):
    """連接桿往前移 s 時手柄的轉角（弧度）：連桿長固定。"""
    f = F0 - ROD_D * s
    return solve(lambda a: math.dist(rot2(A0, B0, a), f) - L_SL, -.05, .9) if s > 1e-9 else 0.0


def start_act(t):
    """起動手柄的動作 0–1：cam 0 拉到底；上停止桿彈起擋住 pawl 後就放回（中央沒有這個時序，由幾何推得）。"""
    return min(1.0, t / .05) * (1 - K.cyc(min(1.0, max(0.0, (t - .05) / 2.95))))


VA_STUD = (B0[0] - .45, B0[1] - 1.0, ZR + .42)               # C 的 JU_VABar 後端鉤住 DR_StartLever 的柱


def stop_gear(A):
    kn = np.unique(np.concatenate([KN, [.025, .05, .1], np.arange(3, 14.01, .5)]))
    rx3 = lambda k: (lambda t: deg(chain(round(rel(t), 9))[k]))
    # 叉桿 BB-13 與直立銷 B-289（座在底座的凸台）
    zf = (DZ - .25, DZ + .25)
    T = P.BASE_TOP
    A.fuse("FR_Base", g.cyl((*Q0, T - .4), (*Q0, zf[0] - .01), .46, 32))
    head = [g.ex("z", g.hull_circles([(*G0, R_NOSE), (G0[0] - .04, DY - 1.25, .16)]), DZ + u - .13, DZ + u + .13) for u in (.86, -.86)]
    head.append(g.box(G0[0] - .22, G0[0] + .16, DY - 1.60, DY - 1.18, DZ - .99, DZ + .99))
    fk = [g.ex("z", g.hull_circles([(*Q0, .42), (G0[0] - .06, DY - 1.42, .22)]), *zf), g.ex("z", g.hull_circles([(*Q0, .42), (*PO, .28)]), *zf),
          g.cyl((*PO, DZ), (*PO, DZ + .75), R_POST, 32, ch=.02), g.cyl((*Q0, zf[0]), (*Q0, zf[1] + .15), .42, 32)]
    pn = A.add("DR_ForkedPin", g.union(g.cyl((*Q0, T + .3), (*Q0, zf[1] + .17), .1875, 28), g.cyl((*Q0, zf[1] + .165), (*Q0, zf[1] + .32), .34, 28, ch=.03)),
               (*Q0, DZ), parent="FR_Base", bevel=0)
    A.cut("FR_Base", g.hole((*Q0, T + .28), (*Q0, DZ + 1), .1885, 28))
    f = A.add("DR_ForkedLever", fk + head, (*Q0, DZ), parent=pn, bevel=.03)
    A.cut(f, g.hole((*Q0, DZ - 1), (*Q0, DZ + 1), .1895, 28))
    A.drive(f, "rz", "cam", rx3(0), KN)
    A.turn(f, (0, 0, 1))
    A.cut("FR_CamBracketR", g.box(P.BRK_R[0] - .1, 7.9, DY - 2.6, DY + .9, DZ - 1.12, DZ + 1.12))
    A.touch("DR_ForkedLever", "DR_ClutchFlange", "叉端推凸緣", .05)
    # 直立槽軸 28：兩支停止桿裝在槽內
    xs, ys = XK, U0[0]
    z0, z1 = L0[1] - .38, U0[1] + .33
    sw = WK + .012
    sh = A.add("DR_StopLeverShaft", g.cyl((xs, ys, z0), (xs, ys, z1), .375, 36, ch=.03), (xs, ys, z0), parent="FR_Column", bevel=0,
               minus=[g.box(xs - sw, xs + sw, ys - 1, ys + 1, z0 - 1, L0[1] + 1.15), g.box(xs - sw, xs + sw, ys - 1, ys + 1, Z_SCR - .36, z1 + 1),
                      g.box(xs - .21, xs + .21, ys - 1, ys + 1, Z_SCR - .36, Z_SCR + .46)])
    # 托架：立柱後壁伸出的兩片夾板，中間讓下停止桿的上臂通過
    zl = (L0[1] + 1.35, L0[1] + 2.15)
    A.fuse("FR_Column", g.box(xs - .54, xs - WK - .06, YB - .3, ys + .32, *zl), g.box(xs + WK + .06, xs + .62, YB - .3, ys + .32, *zl))
    A.cut("FR_Column", g.hole((xs, ys, z0), (xs, ys, z1 + 1), .376, 36), g.box(xs - WK - .06, xs + WK + .06, YB - .02, ys + 1, L0[1] - .5, z1 + 1),
          g.box(xs + .62, V0[0] + .5, YB, ys + 1, zl[0] - .3, zl[1] + .3))
    # 上停止桿 BB-197
    yt = YN + OVER
    top = []
    for y in np.linspace(yt, YN - .12, 6):
        top.append((y, PP[1] - math.sqrt(R_ARC ** 2 - (y - PP[0]) ** 2)))
    ua = g.ex("x", g.ccw(top + [(U0[0] + .1, U0[1] + .27), (U0[0] + .1, U0[1] - .27), (yt - .05, top[0][1] - .26), (yt, top[0][1] - .22)]), xs - WK, xs + WK)
    ub = g.ex("x", g.hull_circles([(*U0, .29), (U0[0], Z_SCR, .24)]), xs - WK, xs + WK)
    up = A.add("DR_StopLeverUpper", [ua, ub], (xs, *U0), parent=sh, bevel=.008)
    A.drive(up, "rx", "cam", rx3(2), KN)
    A.turn(up, X)
    A.pin("DR_Screw", .25, (xs - .36, *U0), (xs + .36, *U0), through=[up, sh], parent=sh)
    A.touch("DR_StopPawl", "DR_StopLeverUpper", "停機 pawl 壓住上停止桿端", .10)
    A.screw("DR_StopLeverScrew", .375, 1 + 7 / 16, (xs, Y_SCR + 1 + 7 / 16, Z_SCR), (0, -1, 0), "sq", through=[up], parent=up, hh=.18, hd=.48)
    # 下停止桿 BB-198：上端圓頭被螺絲推，下端圓頭推叉桿的柱
    arm = g.ex("x", g.thick([H0, (H0[0] - .02, L0[1] + 1.7), L0,(L0[0] + .45, L0[1] - 1.7), E0], [.32, .42, .56, .42, .32], 0), xs - WK, xs + WK)
    lo = A.add("DR_StopLeverLower", [arm, g.cyl((xs - WK, *H0), (xs + WK, *H0), R_NOSE, 28), g.cyl((xs - .30, *E0), (xs + .50, *E0), R_NOSE, 28)],
               (xs, *L0), parent=sh, bevel=0)
    A.drive(lo, "rx", "cam", rx3(1), KN)
    A.turn(lo, X)
    A.pin("DR_StopLeverPin", .25, (xs - 11 / 32, *L0), (xs + 11 / 32, *L0), through=[lo, sh], parent=sh)
    A.touch("DR_StopLeverLower", "DR_StopLeverScrew", "調整螺絲推下停止桿", .05)
    A.touch("DR_StopLeverLower", "DR_ForkedLever", "下停止桿推叉桿的柱", .05)
    # 直立啟動桿 BB-392 與軸 BB-199
    v = V0
    zt = ZN + .50                                          # 上臂高度
    tz = (ZR - .16, zt + .16)
    vs = A.add("DR_VerticalShaft", g.cyl((*v, tz[0] - .50), (*v, tz[1] + .45), .25, 28, ch=.03), (*v, tz[0]), parent="FR_Column", bevel=0)
    for za, zb in ((tz[0] - .45, tz[0] - .01), (tz[1] + .01, tz[1] + .40)):
        A.fuse("FR_Column", g.ex("z", g.hull_circles([(*v, .36), (v[0], YB - .2, .42)]), za, zb))
        A.cut("FR_Column", g.hole((*v, za - .3), (*v, zb + .3), .251, 28))
    A.cut("FR_Column", g.cyl((*v, tz[0]), (*v, tz[1]), .44))
    vl = [g.cyl((*v, tz[0]), (*v, tz[1]), .33, 32), g.ex("z", g.hull_circles([(*v, .30), (R0[0] + .18, R0[1], .26)]),ZR - .16, ZR + .16),
          g.ex("z", g.thick([v, (X_FING + .45, v[1] + .30), (X_FING, Y_FING - .10)], [.5, .30, .20], 0), zt - .14, zt + .14), g.cyl((X_FING, Y_FING - .10, zt - .14), (X_FING, Y_FING - .10, zt + .14), .10, 20)]
    vl = A.add("DR_VerticalLever", vl, (*v, zt), parent=vs, bevel=.01)
    A.cut(vl, g.hole((*v, tz[0] - 1), (*v, tz[1] + 1), .252, 28), g.ex("z", g.hull_circles([(R0[0] - .05, R0[1], .1265), (R0[0] + .22, R0[1], .1265)]), ZR - 1, ZR + 1))
    A.drive(vl, "rz", "cam", lambda t: -deg(W_ACT) * start_act(t), kn)
    A.turn(vl, (0, 0, 1))
    # 連接桿 E-152：在立柱前後壁的孔內滑動，後端直立偏心柱
    a, b = np.array((*F0, ZR - .64)), np.array((*R0, ZR - .64))
    u = np.array((*ROD_D, 0.0))
    rod = A.add("DR_StartRod", [g.cyl(a, b + u * .15, .1875, 24, ch=.02), g.cyl(b - (0, 0, .18), b + (0, 0, .84), .125, 20), g.cyl(a - (0, 0, .19), a + (0, 0, .19), .24, 24)],
                a, parent="FR_Column", bevel=0)
    sv = lambda t: rod_s(-W_ACT * start_act(t)) if start_act(t) > 1e-9 else 0.0
    A.drive(rod, "x", "cam", lambda t: -ROD_D[0] * sv(t), kn)
    A.drive(rod, "y", "cam", lambda t: -ROD_D[1] * sv(t), kn)
    A.cut("FR_Column", g.hole(a + u * .5, b - u * .5, .1895, 24))
    for y in (C["y0"] + .15, YB - .35):
        k = (y - a[1]) / u[1]
        A.fuse("FR_Column", g.cyl(a + u * (k - .3), a + u * (k + .3), .42, 28))
    # 啟動手柄 E-147：座在立柱前面伸出的托架上，直立支點
    zb = ZR - .24
    A.fuse("FR_Column", g.ex("z", [(B0[0] - .30, C["y0"] + .2), (B0[0] - .30, B0[1]), (B0[0] + .30, B0[1]), (B0[0] + .45, C["y0"] + .2)], zb - .95, zb - .50),
           g.cyl((*B0, zb - .95), (*B0, zb), .38, 28))
    A.cut("FR_Column", g.cyl((*B0, zb), (*B0, zb + 1), .8), g.box(B0[0] - 1.6, B0[0] + .9, B0[1] - .8, B0[1] + 1.4, zb - .5 + .01, zb - .5 + .02))
    zh = (zb + .005, zb + .30)
    hend = (B0[0] - .10, B0[1] - 3.6)
    hl = [g.ex("z", g.hull_circles([(*B0, .40), (*A0, .24)]), *zh), g.cyl((*B0, zh[0]), (*B0, zh[1] + .15), .40, 28),
          g.rod([(B0[0], B0[1] - .1, zh[0] + .16), (B0[0] - .2, B0[1] - 1.4, zh[0] + .16), (*hend, zh[0] + .16)], .15, bend=.5), g.sphere((*hend, zh[0] + .16), .36),
          g.ex("z", g.hull_circles([(*B0, .3), (VA_STUD[0], VA_STUD[1], .22)]), *zh), g.cyl((VA_STUD[0], VA_STUD[1], zh[0] + .1), (VA_STUD[0], VA_STUD[1], VA_STUD[2] + .12), .11, 20)]
    h = A.add("DR_StartLever", hl, (*B0, zh[0]), parent="FR_Column", handle=1, bevel=.01)
    A.drive(h, "rz", "cam", lambda t: deg(handle_a(sv(t))), kn)
    A.turn(h, (0, 0, 1))
    A.screw("DR_Screw", .375, .95, (*B0, zh[1] + .155), (0, 0, -1), "hex", through=[h], into="FR_Column", parent="FR_Column", hh=.22, hd=.56)
    # 連桿 E-149
    p = np.array((*A0, zh[0] - .20))
    B = np.stack([u, np.cross((0, 0, 1), u), (0, 0, 1)], 1)
    lk = A.add("DR_StartLink", g.ex("z", g.hull_circles([(0, 0, .22), (L_SL, 0, .22)]), 0, .185), p, B, h, local=True, bevel=.01)
    A.aim(lk, rod, np.array((*F0, p[2])), {"cam": kn})
    A.joint(lk, h, p, "連桿–手柄短臂")
    A.pin("DR_Screw", .25, p - (0, 0, .02), (*A0, zh[1] + .06), through=[lk, h], parent=h)
    A.pin("DR_Screw", .25, (*F0, a[2] - .20), (*F0, p[2] + .22), through=[lk, rod], parent=rod)
    A.touch("DR_VerticalLever", "DR_StopPawl", "直立啟動桿上臂推開停機 pawl", .10)
    pawl(A, "DR_StopPawl", 0.0, pawl_in, kn, "stop")
    pawl(A, "DR_SafetyPawl", T_SAFE, safe_in, np.unique(np.concatenate([[0, 360], np.arange(T_SAFE - 8, T_SAFE + 15, .5)])), "safe")


# ── 馬達 ─────────────────────────────────────────────────────────
def motor(A):
    ax = (MY, MZ)
    x0, x1 = P.MOTOR_X
    face = P.BRK_R[1]
    r = P.MOTOR_OD / 2
    # 馬達座：平板鎖在右支架與上蓋（上、下各兩支）
    pts = [(CY + q, CZ + s) for q in (-2.0, 2.0) for s in (-.80, .70)]
    plate = g.ex("x", g.circle(MY, MZ, 4.5, 96), face + .005, x0 - .005, holes=[g.hcircle(CY, CZ, 1.80, 64)])
    legs = [g.ex("x", g.thick([(MY + q * 2.2, MZ - 3.4), (MY + q * 2.9, MZ - 5.9)], [1.3, 1.0], 0), face + .005, x0 - .005) for q in (1, -1)]
    b = A.add("DR_MotorBracket", [plate, *legs], P3(face + .18, ax), bevel=.02)
    for i, p in enumerate(pts):
        into = "FR_CamBracketCap" if p[1] > CZ else "FR_CamBracketR"
        A.pad(into, P3(face, p), X, .42, .55)
        A.screw("DR_Screw", .375, 1.0, P3(x0 - .005, p), (-1, 0, 0), "fil", through=[b], into=into, parent=b, hh=.20, hd=.56, seat=.215)
    m = A.add("DR_Motor", g.turned(P3(x0, ax), X, [(0, r - .5), (0, r - .30), (.30, r), (x1 - x0 - .45, r), (x1 - x0 - .08, r - .37), (x1 - x0 - .08, .80), (x1 - x0, .74)], 96),
              P3((x0 + x1) / 2, ax), parent=b, bevel=0)
    A.cut(m, g.hole(P3(x0 + .8, ax), P3(x1 + 1, ax), .3145, 28))
    for q in (1, -1):
        for s in (1, -1):
            p = (MY + q * 3.1, MZ + s * 2.6)
            A.screw("DR_Screw", .375, 1.0, P3(face + .005, p), X,"fil", through=[b], into=m, parent=b, hh=.20, hd=.56, seat=.215)
    rot = A.add("DR_MotorRotor", g.cyl(P3(x0 + .82, ax), P3(14.075, ax), .3125, 28, ch=.02), P3(13, ax), parent=m, bevel=0)
    A.drive(rot, "rx", "drive", lambda t: P.RPM["motor"] * 6 * t, [0, 1], extend=True)
    A.turn(rot, X)
    prof = g.gear_profile(P.MOTOR_T, P.PULLEY_DP, backlash=.010, k=4, rot=(MESH_AT + 180) * D2R)
    A.add("DR_MotorPinion", g.ex("x", [(y + MY, z + MZ) for y, z in prof], *P.MOTOR_PIN_X,holes=[g.hcircle(MY, MZ, .3145, 28)]), P3(13.5, ax), parent=rot, bevel=0)
    A.gear("DR_MotorPinion", "DR_PulleyGear", P.MOTOR_T, P.PULLEY_T, P.MOTOR_T / P.PULLEY_DP / 2, P.PULLEY_T / P.PULLEY_DP / 2, X, X)
    A.touch("DR_MotorPinion", "DR_PulleyGear", "齒面嚙合", .05)
    # 護罩：沿驅動輪齒頂與小齒輪外側的薄板圈，貼在馬達端面
    rw, rp, t = P.PULLEY_T / P.PULLEY_DP / 2 + .20, .95, .06
    d = math.dist((DY, DZ), (MY, MZ))
    al = deg(math.acos((d * d + rw * rw - rp * rp) / (2 * d * rw)))
    be = deg(math.acos((d * d + rp * rp - rw * rw) / (2 * d * rp)))
    al += .13                                               # 兩段圓弧端頭錯開，避免共點
    paths = (g.arc(DY, DZ, rw, MESH_AT - 26, MESH_AT - al, 14), g.arc(MY, MZ, rp, MESH_AT + 180 + be, MESH_AT + 540 - be, 40),
             g.arc(DY, DZ, rw, MESH_AT + al, MESH_AT + 26, 14))
    xg = (x1 - .075, 14.12)
    gd = A.add("DR_MotorGuard", [*[g.ex("x", g.thick(q, t), *xg) for q in paths],
                                 *[g.ex("x", g.rrect(MY + q * 2.3 - .35, MZ - 1.02, MY + q * 2.3 + .35, MZ + .05, .1), xg[0], xg[0] + .07) for q in (1, -1)]], P3(13.5, ax), parent=m, bevel=0)
    for q in (1, -1):
        A.screw("DR_Screw", .19, .4, P3(xg[0] + .072, (MY + q * 2.3, MZ - .20)), (-1, 0, 0), "fil", through=[gd], into=m, parent=m, hh=.10, hd=.3)


def safety(name):
    """clutch_stop：循環中途（例如 cam 300）安全 pawl 沒有被移轉桿推開，轉到上停止桿時壓下它而使離合器脫開。

    回傳 cam＝T_SAFE 時要覆寫的通道；可量測的接觸：安全 pawl 鼻端 × 上停止桿端、摩擦蹄皮襯離開驅動輪內緣。
    """
    if name != "clutch_stop":
        raise KeyError(name)
    over = {"DR_SafetyPawl": {"rx": 0.0}, "DR_ForkedLever": {"rz": deg(chain(1.0)[0])}, "DR_StopLeverLower": {"rx": deg(chain(1.0)[1])},
            "DR_StopLeverUpper": {"rx": deg(chain(1.0)[2])}, "DR_ClutchRod": {"x": 0.0}, "DR_FrictionShoe_001": {"y": 0.0}, "DR_FrictionShoe_002": {"y": 0.0}}
    # 連桿在脫開姿態的轉角為 0（建模姿態）；彈簧長度是形狀鍵，fk 的 over 無法覆寫，檢查時略過 DR_ClutchSpring
    over.update({f"DR_FrictionLink_00{i}": {"rx": 0.0, "ry": 0.0, "rz": 0.0} for i in (1, 2)})
    return {"state": {"cam": T_SAFE}, "over": over, "contacts": [("DR_SafetyPawl", "DR_StopLeverUpper")], "clear": [("DR_FrictionBuffer", "DR_PulleyGear")]}


def build(A):
    cams(A)
    drive_shaft(A)
    inter(A)
    # stop_gear(A)：舊版的起停與安全停機已作廢（零件表與尺寸都換了），依 research/notes/12 與 kin.ST 重做後再接回
    motor(A)
