"""08 移轉滑座、間隔楔桿、第二升降臂（外加凸輪 10 上的第二升降安全凸輪片）。

C51 印刷 p.262–277、LMP ch17。尺寸決定見 docs/modules/08.md。

位置一律相對於中央常數：移轉通道以 P.Z_TRF（字模底）、P.Y_L、P.FACE_Y 為準；桿軸以 kin.TR、P.COL 為準；
第二升降以 kin.SE（支點、上位、下位）為準。局部座標 z＝離字模底的高度、y＝離字模中心面的距離。
"""
import math
from functools import lru_cache

import numpy as np

from . import geom as g, kin as K, matrix as M, params as P
from .m04_delivery import FE_LEVER_X, FINGER_UP, _clear, duplex, JAW_AT, JAW_LEVER, JAW_LEVER_TOP, spring

T, SE = K.TR, K.SE
FY0, FY1 = P.FACE_Y
YL, ZT = P.Y_L, P.Z_TRF
FINGER = P.X_TRF_FINGER                               # 手指右面（正常位置）
KT = np.unique(np.concatenate([K.knots("transfer", step=1.0), np.arange(249, 351, .5)]))
KS = np.unique(np.concatenate([K.knots("second_elevator", step=1.0), np.arange(204, 246, .5), np.arange(284, 331, .5)]))
SX = K.TR.SLIDE_PIN[0] - FINGER                       # 滑座銷在手指右邊多遠

# 間隔楔 pawl（X 以鉤面為 0、z 以字模底為 0；落下位置）
HOME = T.pawl_x(0)
SHANK = (-.05, .50, .16, .30)                         # 穿過滑道的柄：X 兩端、z 下緣、z 上緣
TRK = (.31, .43)                                      # 導軌 76 的下、上緣
TRK_L, TRK_H, TRK_R = -1.02, 6.00, 8.60               # 導軌左端（pawl 由此落下）、鉸點、右端
LIFT = TRK[1] + .01 - SHANK[2]                        # 走在軌上時抬高
RZ = -.72                                             # 凸起 77 與導軌 76 整組下移到滑道下面（接觸計算用未下移的座標）
HINGE = np.array((TRK_H, ZT + .37))
RAIL = [[(TRK_H - .06, TRK[0]), (7.35, TRK[0]), (7.35, TRK[1]), (TRK_H - .06, TRK[1])],
        [(7.33, TRK[0]), (8.45, .152), (TRK_R, .152), (TRK_R, .162), (7.33, TRK[1])]]
RAIL = [[(x, ZT + z) for x, z in q] for q in RAIL]


def X_(c):
    return lambda y, z: (c, y, z)


# ── 間隔楔 pawl 的換軌 ───────────────────────────────────────
@lru_cache(None)
def _drop():
    """第二行程中，柄的右緣離開導軌左端的角度；之後自由落下。"""
    a, b = 305.0, 319.5
    f = lambda t: T.pawl_x(t) + SHANK[1] - (TRK_L - .004)
    if f(b) > 0:
        raise ValueError("間隔楔 pawl 走不到導軌左端之外")
    for _ in range(50):
        m = (a + b) / 2
        a, b = (m, b) if f(m) > 0 else (a, m)
    return b


DROP_DEG = math.sqrt(2 * LIFT / 386.0) * 360 / 9.47 * 1.15      # 自由落下（加 15 % 摩擦）換成凸輪角


@lru_cache(None)
def lift(t):
    """pawl 比落下位置高多少：往左爬上鉸接軌的斜面、走在軌上；第二行程過了左端落下，之後往右走軌下。"""
    t0 = _drop()
    if t >= t0:
        return LIFT * max(0.0, 1 - ((t - t0) / DROP_DEG) ** 2)
    x = T.pawl_x(t) + SHANK[0]
    if x >= TRK_R:
        return 0.0
    if x <= 7.33:
        return LIFT
    top = TRK[1] + (.162 - TRK[1]) * (x - 7.33) / (TRK_R - 7.33)
    return max(0.0, top + .003 - SHANK[2])


@lru_cache(None)
def hinged(t):
    """往右走時，柄把鉸接軌的右端頂起的角度。"""
    if t < _drop():
        return 0.0
    x = T.pawl_x(t)
    q = [(x + SHANK[0], ZT + SHANK[2]), (x + SHANK[1], ZT + SHANK[2]), (x + SHANK[1], ZT + SHANK[3] - .04), (x + SHANK[1] - .05, ZT + SHANK[3]), (x + SHANK[0], ZT + SHANK[3])]
    return _clear(RAIL, HINGE, [q], -1)


# ── 移轉滑座 ─────────────────────────────────────────────────
RL = np.array((FINGER + 2.775, ZT + 2.12))            # 釋放桿支點
RL_HOOK = [(FINGER - .815, ZT + .92), (FINGER - .62, ZT + .92), (FINGER - .62, ZT + 2.05), (FINGER - .815, ZT + 2.05)]
RL_X = P.X_JAW[1] - .08 - RL[0]                       # 右臂長：末端留在行的左邊，字模升起時不相碰
RL_UP = 1.7                                           # 第二升降螺絲把右端壓下時的轉角
KNOB = [(FINGER - 1.12, ZT + .50), (FINGER - .82, ZT + .50), (FINGER - .82, ZT + .955), (FINGER - 1.02, ZT + .955), (FINGER - 1.12, ZT + .80)]


@lru_cache(None)
def release(t):
    """釋放桿轉角（正＝左端升起、右端下降）：第二升降坐到底時壓下；滑座回來時凸起推開鉤。"""
    dz = SE.bar(t)[1] - (P.Z_TRF - P.Z_BOX)           # 齒條離下位的高度
    full = RL_X * math.sin(math.radians(RL_UP))
    a = math.degrees(math.asin(min(max((full - dz) / RL_X, 0.0), 1.0)))
    return max(a, _clear([RL_HOOK], RL, [[(x + T.s(t), z) for x, z in KNOB]], 1))


def _transfer_slide(A):
    add = A.add
    bf, bb = FY1 - .36, FY1 - .04
    f, p = FINGER, T.SLIDE_PIN[0]
    pz = T.SLIDE_PIN[1]
    link_y = (P.LANE_TRLEV[0] - .22, P.LANE_TRLEV[0] - .06)
    ear_y = (link_y[0] - .17, link_y[0] - .015)
    # 滑座：滑道內的導塊、向右的上橫桿；後方托架跨過間隔楔桿，連到連桿平面
    sl = add("RE_TransferSlide",
             [g.box(f - 2.5, f - .14, bf, bb, ZT + .165, ZT + .915), g.box(f - .2, p + .42, bf, bb, ZT + .62, ZT + .915),
              g.box(p - .26, p + .26, bb - .05, FY1 + .26, ZT + .62, ZT + .915), g.box(p - .26, p + .26, FY1 + .02, FY1 + .26, ZT + .62, ZT + 1.72),
              g.box(p - .26, p + .26, FY1 + .02, ear_y[1], ZT + 1.44, ZT + 1.72),
              g.box(p - .26, p + .26, *ear_y, pz - .24, ZT + 1.72), g.ex("y", KNOB, FY0 - .205, FY0 - .02), g.box(f - 1.12, f - .82, FY0 - .1, bf + .03, ZT + .50, ZT + .90)],
             (p, (bf + bb) / 2, ZT + .5), parent=None)
    A.drive(sl, "x", "cam", T.s, KT)
    A.cut(sl, g.hole((p, ear_y[0] - 1, pz), (p, ear_y[1] + 1, pz), .1255))
    # 手指：由滑座往上，越過後夾板上緣再往下伸到前後夾板之間（LMP Fig. 4-17「由夾板上方開口伸入」），
    # 所以手指還在夾板的 X 範圍內時，第一升降臂也能下降。上段退後 .33，推行擋塊；下段推字模
    u0, u1 = f - .50, f + FINGER_UP
    fg = add("RE_TransferFinger", g.union(g.box(u0, f - .29, YL + .59, bf + .15, ZT + .20, ZT + .66), g.box(u0, u1, YL + .59, FY0 - .025, ZT + .20, ZT + 1.75),
                                          g.box(u0, u1, YL + .215, YL + .70, ZT + 1.57, ZT + 1.75), g.box(u0, u1, YL + .215, YL + .335, ZT + .20, ZT + 1.75),
                                          g.box(u0, f, YL + .215, YL + .30, ZT + .20, ZT + .66),
                                          g.box(u0, f - .1, YL - .335, YL + .25, ZT + .20, ZT + .50), g.box(u0, u1, YL - .335, YL - .245, ZT + .20, ZT + 1.25), g.box(f - .16, f, YL - .25, YL + .30, ZT + .20, ZT + .66)),
             (f, YL, ZT + .4), parent=sl, bevel=.008)
    A.cut(sl, g.box(u0 - .002, f, bf - .1, bf + .151, ZT + .198, ZT + .662))
    A.screw("RE_TransferAdjustScrew", .164, .62, (f - .80, bf + .075, ZT + .43), (1, 0, 0), "set", parent=sl)
    A.cut(sl, g.hole((f - .82, bf + .075, ZT + .43), (f - .16, bf + .075, ZT + .43), .083))
    A.cut(fg, g.hole((f - .82, bf + .075, ZT + .43), (f - .17, bf + .075, ZT + .43), .083))
    A.touch(fg.name, "DL_FELineStop", "手指上段把行擋塊推回右端", .02)
    # 移轉軸與長桿
    (sx, sz), a0 = T.SHAFT, T._a0()
    l0, l1 = P.LANE_TRLEV
    cy0, cy1 = P.COL["y0"], P.COL["y1"]
    sh = add("RE_TransferShaft", g.cyl((sx, l0 - .05, sz), (sx, cy1 + 2.95, sz), .5, 48, ch=.04), (sx, cy0 / 2, sz), parent=None)
    A.drive(sh, "ry", "cam", T.lever, KT)
    A.turn(sh, (0, 1, 0))
    top = T.top(0)
    ym = (l0 + l1) / 2

    def at(u, off=0.0):
        return K.roty((sx + off, sz + u * T.LEVER), a0, (sx, sz))
    lv = add("RE_TransferLever", [g.ex("y", g.thick([(sx, sz), at(.35, -.35), at(.72, -.15), at(.90, .10), top], [1.3, .95, .85, .75, .66], 2), l0 + .06, l1 - .06),
                                  g.cyl((sx, l0 + .01, sz), (sx, l1 - .01, sz), .88), g.cyl((*top[:1], l0 + .01, top[1]), (top[0], l1 - .05, top[1]), .33)],
             (sx, ym, sz), parent=sh, cast=dict(fillet=.14, round_=.05, voxel=.06))
    A.cut(lv, g.hole((sx, l0 - 1, sz), (sx, l1 + 1, sz), .502))
    # 連桿
    ly = sum(link_y) / 2
    lk = add("RE_TransferLink", g.ex("y", g.thick([(p, pz), top], [.48, .48], 0), *link_y, [g.hcircle(p, pz, .1265), g.hcircle(*top, .1265)], ch=.02),
             (p, ly, pz), parent=sl)
    A.aim(lk, lv, (top[0], ly, top[1]), {"cam": KT})
    A.pin("RE_Screw", .25, (p, ear_y[0] - .04, pz), (p, link_y[1] + .02, pz), parent=sl)
    A.pin("RE_Screw", .25, (top[0], link_y[0] - .02, top[1]), (top[0], l1 - .06, top[1]), through=[lv], parent=lv)
    # 短臂與長桿同一平面，向右下伸出（驅動間隔楔桿）
    ax, az = T.arm(0)
    sa = add("RE_ShortArm", g.ex("y", g.hull_circles([(sx + .64 * (ax - sx) / 5.05, sz + .64 * (az - sz) / 5.05, .42), (ax, az, .36)]), l0 + .09, l1 - .09),
             (sx, ym, sz), parent=sh)
    A.cut(sa, g.cyl((sx, l0 - 1, sz), (sx, l1 + 1, sz), .882))
    # 滾子臂：軸後端，從凸輪外帶的外側繞到滾子後面
    rx, rz = T.roll(0)
    yr, r = T.ROLL_Y, T.ROLL_R
    xo = rx + r + .10
    y0, y1 = cy1 + .36, cy1 + 2.9
    cl = add("RE_TransferCamLever",
             [g.cyl((sx, y0, sz), (sx, y1, sz), .84), g.ex("y", g.hull_circles([(sx, sz, .72), (xo + .30, rz + .1, .32)]), cy1 + 1.75, cy1 + 2.35),
              g.box(xo, xo + .60, cy1 + 1.75, yr + 1.02, rz - .36, rz + .40), g.ex("y", g.hull_circles([(rx, rz, .34), (xo + .28, rz, .36)]), yr + .56, yr + 1.02),
              g.box(sx - 1.12, sx - .2, y0 + .1, y1 - .1, sz - .32, sz + .32)],
             (sx, (y0 + y1) / 2, sz), parent=sh, cast=dict(fillet=.12, round_=.05, voxel=.06))
    A.cut(cl, g.hole((sx, y0 - 1, sz), (sx, y1 + 2, sz), .502), g.box(sx - 1.4, sx, y0 - .5, y1 + .5, sz - .05, sz + .05), g.cyl((rx, yr - .5, rz), (rx, yr + .52, rz), r + .06))
    for y in (y0 + .55, y1 - .55):
        A.screw("RE_Screw", .375, .62, (sx - .84, y, sz + .32), (0, 0, -1), "hex", through=[cl], parent=cl, hh=.22, hd=.56, spot=.4)
    pn = A.pin("RE_Screw", .375, (rx, yr - .46, rz), (rx, yr + 1.0, rz), through=[cl], parent=cl)
    ro = add("RE_TransferCamRoll", g.cyl((rx, yr - .44, rz), (rx, yr + .44, rz), r, 64, ch=.03, bore=.191), (rx, yr, rz), parent=pn)
    A.drive(ro, "ry", "cam", lambda t: K.spin(11, t), np.arange(0, 361, 1.0))
    A.turn(ro, (0, 1, 0))
    A.cam(11, "DR_Cam10Delivery", ro, r)
    A.touch("RE_TransferCamRoll", "DR_Cam10Delivery", "移轉滾子貼著凸輪 10 內帶", .05)
    # 大拉簧：立柱箱內，臂端朝右，彈簧往下拉使長桿上端往右
    ys = cy0 + 8.5
    half = max(T.lever(t) for t in range(361)) / 2
    qx, qz = K.roty((sx + 2.9, sz), -half, (sx, sz))
    hk = add("RE_TransferHook", [g.cyl((sx, ys - .45, sz), (sx, ys + .45, sz), .85), g.ex("y", g.thick([(sx, sz), K.roty((sx + 1.7, sz + .22), -half, (sx, sz)), (qx, qz)], [1.1, .52, .50], 0), ys - .16, ys + .16)],
             (sx, ys, sz), parent=sh, cast=dict(fillet=.14, round_=.05, voxel=.06))
    A.cut(hk, g.hole((sx, ys - 1, sz), (sx, ys + 1, sz), .502), g.hole((qx, ys - 1, qz), (qx, ys + 1, qz), .118))
    zb, xb = sz - 9.40, sx + 2.85
    spring(A, "RE_TransferSpring", hk, (qx, ys, qz), "FR_Column", (xb, ys, zb), 1.215, .160, 51, {"cam": KT})
    J = [(0, -2.0), (0, -.95), (.05, -.82), (.31, -.56), (.36, -.44)] + [(.36 * math.cos(q), -.01 - .36 * math.sin(q)) for q in np.radians(np.arange(0, -196, -15))]
    dz = .36 - .01 - .11 - .080 - .006                    # 鉤頂貼著彈簧鉤的線材（間隙 .006）
    eye = add("RE_Screw", g.union(g.rod([(xb + a, ys, zb + b - dz) for a, b in J], .11), g.nut_ring((xb, ys, zb - 1.79), (0, 0, 1), .10, .20, .36)), (xb, ys, zb), parent="FR_Column", bevel=0)
    # 立柱箱內的橫隔：調整螺帽由下面頂住（箱內中空，接到右壁）
    A.fuse("FR_Column", g.box(xb - .75, P.COL["x1"] - .4, ys - .65, ys + .65, zb - 1.60, zb - 1.02))
    A.cut("FR_Column", g.hole((xb, ys, zb - 3), (xb, ys, zb - .6), .134), g.hole((xb, ys, zb - 2.6), (xb, ys, zb - 1.585), .47), g.box(xb - .14, xb + .50, ys - .14, ys + .14, zb - 1.1, zb + .2), g.hole((xb + .02, ys, zb + .9), (xb + .02, ys, sz - .5), .84))
    del eye


# ── 間隔楔桿與 pawl ──────────────────────────────────────────
def _spaceband(A):
    add = A.add
    (sx, sz), b0 = T.SB_SHAFT, T._b0()
    l0, l1 = P.LANE_SBLEV
    cy1 = P.COL["y1"]
    sh = add("RE_SpacebandLeverShaft", g.cyl((sx, l0 - .05, sz), (sx, cy1 + .75, sz), .4375, 48, ch=.04), (sx, -7.0, sz), parent=None)
    A.drive(sh, "ry", "cam", T.sb, KT)
    A.turn(sh, (0, 1, 0))
    A.cut("FR_Column", g.hole((sx, P.COL["y0"] - 1.5, sz), (sx, cy1 + .8, sz), .4395))
    add("RE_Screw", g.ring([(0, .4395), (0, .70), (.34, .70), (.34, .4395)], (sx, cy1 + .36, sz), (0, 1, 0)), (sx, cy1 + .5, sz), parent=sh, bevel=.02)

    def at(r, off=0.0):
        return K.roty((sx + off, sz + r), b0, (sx, sz))
    top, att = at(T.SB_TOP), at(T.SB_ATT)
    ym = (l0 + l1) / 2
    # 上段往前折到傳送桿頂上方，再由銷接 pawl 的直槽
    yk = (FY1 + .62, FY1 + .92)
    zf = T.SB_TOP - 4.2
    # 中段往右彎：左行程的終點要繞過面板架左下鎖點的凸台（m11 FP_LL，離軸 13.1、偏右 .76、半徑 .55）
    low = g.thick([(sx, sz), at(2.3, -.42), at(4.3, -.66), att, at(9.0, .45), at(11.7, 1.78), at(14.4, 1.78), at(17.5, .55), at(zf + .3)],
                  [1.25, .80, .72, .95, .80, .64, .64, .70, .72], 1.5)
    lv = add("RE_SpacebandLever", [g.ex("y", low, l0 + .06, l1 - .06), g.cyl((sx, l0 + .01, sz), (sx, l1 - .01, sz), .80),
                                   g.ex("y", g.thick([at(zf - .3), top], [.72, .44], 0), *yk),
                                   g.ex("y", g.thick([at(zf - .3), at(zf + .3)], [.72, .70], 0), yk[0], l1 - .06)],
             (sx, ym, sz), parent=sh, cast=dict(fillet=.12, round_=.05, voxel=.06))
    A.cut(lv, g.hole((sx, l0 - 1, sz), (sx, l1 + 1, sz), .4395))
    # 螺旋扣：短臂端 → 間隔楔桿（兩桿平面之間）
    ax, az = T.arm(0)
    y0, y1 = l1 + .03, P.LANE_TRLEV[0] + .07
    ty = (y0 + y1) / 2
    d = np.array((att[0] - ax, att[1] - az))
    L = float(np.linalg.norm(d))
    u = d / L
    q = lambda s: (ax + u[0] * s, ty, az + u[1] * s)
    tb = add("RE_Turnbuckle", g.union(*[g.cyl((c[0], y0, c[1]), (c[0], y1, c[1]), .30, 32) for c in ((ax, az), att)],
                                      g.cyl(q(.2), q(L - .2), .115, 20), g.cyl(q(L * .36), q(L * .64), .155, 6)), (ax, ty, az), parent="RE_ShortArm", bevel=0)
    for c in ((ax, az), att):
        A.cut(tb, g.hole((c[0], y0 - 1, c[1]), (c[0], y1 + 1, c[1]), .127))
    A.aim(tb, lv, (att[0], ty, att[1]), {"cam": KT})
    A.pin("RE_Screw", .25, (ax, y0 - .03, az), (ax, P.LANE_TRLEV[1] - .1, az), through=["RE_ShortArm"], parent="RE_ShortArm")
    A.pin("RE_Screw", .25, (att[0], l0 + .07, att[1]), (att[0], y1 + .01, att[1]), through=[lv], parent=lv)
    # pawl：後方直槽套在桿端銷上，柄穿過滑道，前方立板的鉤推間隔楔的後耳
    h = HOME
    v0, v1 = min(T.SB_SHAFT[1] + T.SB_TOP * math.cos((b0 + T.sb(t)) * K.D) for t in range(361)), sz + T.SB_TOP
    r = .11
    ya = (FY1 + .33, FY1 + .58)
    slot = g.box(h - r - .002, h + r + .002, ya[0] - 1, ya[1] + .05, v0 - LIFT - r - .03, v1 + r + .03)
    zp = min(v0 - LIFT - r - .20, ZT + SHANK[2] + RZ - .24)       # 直槽板下緣
    # 凸起 77：由直槽板往前伸到面板架背面，走在導軌上或導軌下；輪廓和 hinged() 用的相同
    lug = [(x, z + ZT + RZ) for x, z in ((SHANK[0], SHANK[2]), (SHANK[1], SHANK[2]), (SHANK[1], SHANK[3] - .04), (SHANK[1] - .05, SHANK[3]), (SHANK[0], SHANK[3]))]
    yh = (YL + .39, FY0 - .02)                            # 鉤前緣、立板後緣
    yp = (YL + .585, yh[1])                               # 立板：在盒後板與面板架之間
    pw = add("RE_SpacebandPawl",
             g.union(g.cut(g.box(h - .27, h + .27, *ya, zp, v1 + r + .18), slot, g.box(h - .07, h + .07, ya[0] - 1, ya[1] + 1, zp - 1, zp + .135)),
                     g.box(h + SHANK[0], h + SHANK[1], yp[0] + .02, ya[0] + .06, ZT + SHANK[2], ZT + SHANK[3]), g.ex("y", lug, FY1 + .03, ya[0] + .06).move(h, 0, 0),
                     g.box(h - .38, h + .05, *yp, ZT + SHANK[2], ZT + 1.30),
                     g.ex("x", [(yh[0], ZT + 1.155), (yp[0] + .02, ZT + 1.155), (yp[0] + .02, ZT + 1.30), (yh[0], ZT + 1.25)], h - .24, h)),
             (h, FY1 + .45, ZT + .23), parent=None, bevel=0)
    # 盒的後板與上墊塊讓出 pawl 的通道（板寬以內、耳的高度上下）
    A.cut("AS_SBBoxBack", g.box(h - 2.0, h + .56, YL + .40, FY0 + .01, ZT + SHANK[2] - .02, ZT + 1.70))
    A.drive(pw, "x", "cam", lambda t: T.pawl_x(t) - h, KT)
    t0 = _drop()
    KL = np.unique(np.concatenate([KT, np.linspace(t0, t0 + DROP_DEG, 9), np.arange(249, 256, .1), np.arange(338, 350, .1)]))
    A.drive(pw, "z", "cam", lift, KL)
    st = A.pin("RE_Screw", 2 * r, (top[0], ya[0] + .08, top[1]), (top[0], yk[1] - .03, top[1]), through=[lv], parent=lv)
    del st
    A.touch("RE_Screw", "RE_SpacebandPawl", "桿端銷在 pawl 的直槽內滑動", .05)
    A.touch("RE_SpacebandPawl", "AS_SBSleeve", "鉤推著間隔楔的後耳", .05)
    A.touch("RE_SpacebandPawl", "RE_HingedRail", "pawl 走在導軌上、由軌下頂起右端", .05)
    # pawl 彈簧：由長桿上的短柱往下拉住 pawl
    ym = ya[0] + .075
    zq = zp - 1.17
    qx = at((zq - sz) / math.cos(math.radians(b0)))[0]
    A.fuse(lv, g.cyl((qx, ym - .10, zq), (qx, yk[0] + .1, zq), .045, 16))
    A.cut(pw, g.hole((h, ym, zp - 1), (h, ym, zp + .07), .15))
    A.pin("RE_Screw", .05, (h - .22, ym, zp + .060), (h + .22, ym, zp + .060), through=[pw], parent=pw)
    spring(A, "RE_SpacebandPawlSpring", lv, (qx, ym, zq - .065), pw, (h, ym, zp + .107), .199, .020, 13, {"cam": KL})
    # 導軌 76：在滑道下面，左段固定在面板架背面，右段以銷鉸接
    ty0, ty1 = FY1 + .02, FY1 + .28
    hz = HINGE[1] + RZ
    A.fuse("FR_FacePlate", g.box(TRK_L, TRK_H - .12, FY1 - .05, ty1, ZT + TRK[0] + RZ, ZT + TRK[1] + RZ))
    hr = add("RE_HingedRail", g.union(*[g.ex("y", q, ty0, ty1 - .10) for q in RAIL], g.cyl((HINGE[0], ty0, HINGE[1]), (HINGE[0], ty1 - .10, HINGE[1]), .058, 20)).move(0, 0, RZ),
             (HINGE[0], (ty0 + ty1) / 2, hz), bevel=0, parent=None)
    A.cut(hr, g.hole((HINGE[0], ty0 - 1, hz), (HINGE[0], ty1 + 1, hz), .036))
    A.drive(hr, "ry", "cam", hinged, KL)
    A.turn(hr, (0, 1, 0))
    A.pin("RE_Screw", .07, (HINGE[0], FY1 - .30, hz), (HINGE[0], ty1 - .08, hz), through=["FR_FacePlate"], parent="FR_FacePlate")


# ── 移轉通道、中間齒條、釋放桿 ───────────────────────────────
XC0, XC1 = P.X_CHANNEL + .01, 7.50


def _rail_bar(x0, x1, top, web):
    """七層齒軌：腹板＋兩側軌肋（局部 y、z）。"""
    s = [g.ex("x", M.rail_core(top, web), x0, x1)]
    for k in range(1, M.N + 1):
        for side in (1, -1):
            s.append(g.ex("x", M.rail_rib(k, side), x0, x1))
    return g.union(*s)


def _channel(A):
    add = A.add
    o = (0, YL, ZT)
    fr = add("RE_ChannelFront", [g.box(XC0, XC1, YL - .80, YL - .56, ZT - 4.25, ZT + 1.40),
                                 *[g.box(x, x + .8, YL - .80, FY0, ZT - 4.25, ZT - 3.85) for x in (-1.5, 1.7)]], (2.8, YL - .7, ZT), parent="FR_FacePlate")
    bk = add("RE_ChannelBack", [g.box(XC0, XC1, YL + .40, FY0, ZT - 3.75, ZT - .03)], (2.8, YL + .6, ZT), parent="FR_FacePlate")
    for x in (-1.1, 2.1):                                 # 兩腳避開間隔楔鍵的橫桿 AS_SBKeyLever（X ≥ 2.95）
        A.screw("RE_Screw", .25, .9, (x, YL - .80, ZT - 4.05), (0, 1, 0), "flat", through=[fr], into="FR_FacePlate", parent=fr)
    for x in (-.8, 3.2, 6.8):
        A.screw("RE_Screw", .19, .95, (x, YL + .40, ZT - 3.0), (0, 1, 0), "flat", through=[bk], into="FR_FacePlate", parent=bk)
    # 間隔楔耳承軌：前軌全長（承耳＋防升起的溝），後軌只在第二升降行程區右邊
    fc = [(-.558, .95), (-.385, 1.06), (-.385, 1.146), (-.475, 1.146), (-.475, 1.262), (-.402, 1.262), (-.402, 1.38), (-.558, 1.38)]
    add("RE_SpacebandRail", g.ex("x", fc, XC0, XC1).move(*o), (2.8, YL - .45, ZT + 1.1), parent=fr)
    add("RE_SpacebandRail", g.union(g.box(4.02, XC1, YL + .385, YL + .50, ZT - .8, ZT + 1.146)), (5.7, YL + .45, ZT + 1.0), parent=bk)
    A.cut(bk, g.box(4.0, XC1 + 1, YL + .3, YL + .502, ZT - .82, ZT + 1))
    # 楔下端導軌：楔尾的槽跨在上面
    zs = -P.BAND_DOWN
    add("RE_WedgeRail", g.union(g.ex("x", [(-.10, zs - .30), (.10, zs - .30), (.10, zs - .06), (.030, zs - .02), (.030, zs + .30), (0, zs + .33), (-.030, zs + .30), (-.030, zs - .02), (-.10, zs - .06)], XC0 + .02, XC1),
                                *[g.box(x, x + .6, -.05, .398, zs - .48, zs - .24) for x in (-1.4, 2.4, 6.2)], g.box(XC0 + .02, XC1, .30, .398, zs - .48, zs - .05)).move(*o),
        (2.8, YL, ZT + zs), parent=bk)
    # 第一升降上方的導件：由通道前板往左懸伸到夾板正上方，吊著中間齒條；後方留給移轉手指的橫臂走過
    a, b = P.X_JAW[0] + .06, P.X_JAW[1] - .012
    g0, g1 = ZT + 1.785, ZT + 1.94
    xp = (XC0 + .56, XC0 + 1.06)                          # 立柱的 X
    gd = add("RE_FEGuide", g.union(g.box(FE_LEVER_X[0] + .25, b, YL - .16, YL + .16, g0, g1), g.box(b - .9, xp[1], YL - .37, YL - .155, g0, g1),
                                   g.box(*xp, YL - .80, YL - .155, g0, g1), g.box(*xp, YL - .80, YL - .56, ZT + 1.40, g1)),
             (xp[0], YL - .3, g0), parent=fr)
    A.screw("RE_Screw", .125, 1.0, (sum(xp) / 2, YL - .68, g1), (0, 0, -1), "flat", through=[gd], into=fr, parent=gd)
    # 中間齒條：夾板由下往上升進來，所以只有腹板、沒有軌肋（截面在各層齒尖之間）
    ib = add("RE_IntermediateBar", g.ex("x", M.rail_core(g0 - ZT, .12), a, b).move(*o), ((a + b) / 2, YL, ZT + 1.2), parent=gd, bevel=0)
    A.cut(ib, g.box(b - .66, b - .06, YL - .0115, YL + .0115, ZT + .8, ZT + 1.16))
    add("RE_IntermediatePawl", g.ex("y", g.fillet([(b - .65, ZT + 1.15), (b - .07, ZT + 1.15), (b - .07, ZT + .905), (b - .16, ZT + .905), (b - .65, ZT + 1.02)], .01), YL - .0095, YL + .0095),
        (b - .6, YL, ZT + 1.1), parent=ib, bevel=0)
    # duplex rail 操作塊：夾板升到移轉高度前把兩支桿的上端推向後
    ly, lz = JAW_LEVER
    zl = lz - P.Z_DEL + ZT                                # 移轉高度時的支點高度
    tp = zl + JAW_LEVER_TOP
    dy = JAW_LEVER_TOP * math.sin(math.radians(-duplex(250.0)))
    for i, x in enumerate(FE_LEVER_X):
        yf = ly - .062
        poly = [(yf + dy, tp + .30), (yf + dy, tp - .02), (yf - .02, tp - JAW_AT - .12), (yf - .26, tp - JAW_AT - .12), (yf - .26, tp + .30)]
        s = [g.ex("x", poly, x - .11, x + .11)]
        if i:
            s.append(g.box(x - .11, XC0 + .5, yf - .26, YL - .57, tp + .10, tp + .30))
            s.append(g.box(XC0 + .1, XC0 + .5, YL - .80, YL - .57, ZT + 1.403, tp + .30))
        else:
            s[0] = g.union(s[0], g.box(x - .11, x + .11, yf - .26, yf + dy, tp + .1, tp + .34))
            s.append(g.box(x - .11, x + .11, yf - .26, FY0, tp + .18, tp + .34))      # 橫臂在移轉手指上方通過
        add("RE_DuplexBlock", g.union(*s), (x, ly, tp), parent=fr if i else "FR_FacePlate")
    A.touch("RE_DuplexBlock", "DL_FEDuplexLever", "升到移轉高度時推開 duplex rail 桿", .05)


def _slide_guide(A):
    add = A.add
    f = FINGER
    gd = add("RE_SlideGuide", g.union(g.box(f - 3.0, -2.75, FY1, FY1 + .20, ZT - .30, ZT + .135), g.box(f - 3.0, f - 2.62, FY1, FY1 + .20, ZT - .30, ZT + .60)),
             (f, FY1 + .1, ZT), parent="FR_FacePlate")
    for x in (f - 2.8, f, -3.2):
        A.screw("RE_Screw", .19, .6, (x, FY1 + .20, ZT - .10), (0, -1, 0), "fil", through=[gd], into="FR_FacePlate", parent=gd, hh=.1, hd=.3)
    # 緩衝皮塊與左端座
    add("RE_Buffer", g.box(f - 2.72, f - 2.505, FY1 - .34, FY1 - .06, ZT + .22, ZT + .60), (f - 2.6, FY1 - .2, ZT + .4), parent=gd)
    A.fuse(gd, g.box(f - 3.0, f - 2.72, FY1 - .34, FY1 + .02, ZT + .17, ZT + .60))
    A.touch("RE_Buffer", "RE_TransferSlide", "滑座退回時靠在皮塊上", .10)
    # 釋放桿：左鉤擋住滑座凸起，右端由第二升降的螺絲壓下
    yb = (FY0 - .21, FY0 - .04)
    p = tuple(RL)
    arm = [(FINGER - .72, RL[1] - .02), p, (RL[0] + RL_X, RL[1])]
    lv = add("RE_ReleasingLever", g.union(g.ex("y", g.thick(arm, [.20, .28, .20], 0), *yb), g.ex("y", RL_HOOK, *yb), g.cyl((p[0], yb[0], p[1]), (p[0], FY0 - .005, p[1]), .19)),
             (p[0], sum(yb) / 2, p[1]), parent="FR_FacePlate", bevel=0)
    A.cut(lv, g.hole((p[0], yb[0] - 1, p[1]), (p[0], FY0 + .3, p[1]), .096))
    KR = np.unique(np.concatenate([KS, KT, np.arange(236, 246, .1), np.arange(284, 292, .1), np.arange(338, 350, .1)]))
    A.drive(lv, "ry", "cam", release, KR)
    A.turn(lv, (0, 1, 0))
    A.screw("RE_Screw", .1875, .62, (p[0], yb[0] - .005, p[1]), (0, 1, 0), "fil", into="FR_FacePlate", parent="FR_FacePlate", hh=.10, hd=.30)
    A.touch("RE_ReleasingLever", "RE_TransferSlide", "鉤擋住滑座凸起、回位時被推開", .05)
    ys = sum(yb) / 2
    xs = RL[0] + 1.35
    # 銷在鉤頂線材的內側
    spring(A, "RE_ReleasingSpring", lv, (xs, ys - .02, RL[1] - .027), "FR_FacePlate", (xs, ys - .02, RL[1] + 1.357), .11, .028, 12, {"cam": KR})
    A.cut(lv, g.box(xs - .09, xs + .09, yb[0] - .1, yb[1] + .1, RL[1] - .055, RL[1] + .3))
    A.pin("RE_Screw", .024, (xs - .15, ys - .02, RL[1] + .001), (xs + .15, ys - .02, RL[1] + .001), through=[lv], parent=lv, ch=.004)
    A.fuse("FR_FacePlate", g.box(xs - .24, xs - .10, FY0 - .22, FY0 + .1, RL[1] + 1.22, RL[1] + 1.42), g.box(xs + .10, xs + .24, FY0 - .22, FY0 + .1, RL[1] + 1.22, RL[1] + 1.42))
    A.pin("RE_Screw", .024, (xs - .24, ys - .02, RL[1] + 1.329), (xs + .24, ys - .02, RL[1] + 1.329), through=["FR_FacePlate"], parent="FR_FacePlate", ch=.004)


# ── 第二升降臂 ───────────────────────────────────────────────
XSE = sum(P.LANE_SE) / 2


def _se_point(u, v=0.0):
    """長桿上位姿態中，沿支點 → 齒條鉸銷方向 u×臂長、往後偏 v 的點 (Y, Z)。"""
    a, b = np.array(SE.PIVOT), np.array(SE.TOP)
    e = (b - a) / SE.R
    return tuple(a + e * u * SE.R + np.array((e[1], -e[0])) * v)


def lever_path():
    """長桿中心線：由支點往後彎、繞過拱架上梁後方，最後近乎水平地從後面接到齒條鉸銷。"""
    hy, hz = SE.TOP
    path = [SE.PIVOT, _se_point(.168, 6.19), _se_point(.388, 6.64), _se_point(.755, 2.9), (hy + 2.0, hz - .9), (hy, hz)]
    return g.fillet_path([(XSE, *q) for q in path], 1.6)


def _second(A):
    add = A.add
    py, pz = SE.PIVOT
    x0, x1 = P.LANE_SE
    xs = P.SE_SHAFT_X
    sh = add("RE_SEShaft", g.cyl((xs[0], py, pz), (xs[1], py, pz), P.SHAFT_D["se"] / 2, 64, ch=.05), (XSE, py, pz), parent=None)
    A.drive(sh, "rx", "cam", SE.lever, KS)
    A.turn(sh, (1, 0, 0))
    r = P.SHAFT_D["se"] / 2 + .002
    hy, hz = SE.TOP
    pts = lever_path()
    n = len(pts)
    w = np.interp(np.arange(n) / (n - 1), [0, .3, .6, 1], [2.3, 2.0, 1.6, .80])
    lv = add("RE_SELever", [g.ex("x", g.thick([q[1:] for q in pts], list(w)), XSE - .40, XSE + .40), g.cyl((x0 + .05, py, pz), (2.50, py, pz), 1.02), g.cyl((2.4, py, pz), (3.50, py, pz), .76),
                            g.cyl((XSE - .40, hy, hz), (XSE + .40, hy, hz), .42)],
             (XSE, py, pz), parent=sh, cast=dict(fillet=.20, round_=.08, voxel=.10))
    A.cut(lv, g.hole((x0 - 1, py, pz), (5, py, pz), r), g.hole((x0 - 1, hy, hz), (x1 + 1, hy, hz), .1895))
    # 凸輪桿：轂向右延伸到長桿旁，兩者的耳以螺栓和壓簧相連（緩衝）
    ry, rz = SE.roll(0)
    c0, c1 = P.CAM_X[6]
    xm = (c0 + .10, c1 - .10)
    xa = c1 + .06
    lug = np.array((py + 1.55, pz + .35))
    cl = add("RE_SECamLever", [g.ex("x", g.hull_circles([(py, pz, .95), (ry, rz, .62)]), xa, xa + .75), g.cyl((xa, py, pz), (x0 - .02, py, pz), 1.0),
                               g.ex("x", g.hull_circles([(py, pz, .8), (*lug, .48)]), -.35, .25)],
             (sum(xm) / 2, py, pz), parent=sh, cast=dict(fillet=.20, round_=.08, voxel=.09))
    A.cut(cl, g.hole((xa - 1, py, pz), (x0 + 1, py, pz), r))
    A.fuse(lv, g.ex("x", g.hull_circles([(py, pz, .8), (lug[0] + .25, lug[1] - 1.85, .42)]), x0 + .05, x0 + .75))
    # 緩衝螺栓沿切線（Z 向）：凸輪桿耳在上、長桿耳在下，壓簧在下耳下方
    pn = A.pin("RE_Screw", .5, (xm[0], ry, rz), (xa + .75, ry, rz), through=[cl], parent=cl)
    ro = add("RE_SECamRoll", g.cyl((xm[0] - .02, ry, rz), (xm[1] + .02, ry, rz), SE.ROLL_R, 64, ch=.04, bore=.253), (sum(xm) / 2, ry, rz), parent=pn)
    A.drive(ro, "rx", "cam", lambda t: K.spin(6, t), np.arange(0, 361, 1.0))
    A.turn(ro, (1, 0, 0))
    A.cam(6, "DR_Cam06SecondElevator", ro, SE.ROLL_R)
    A.touch("RE_SECamRoll", "DR_Cam06SecondElevator", "第二升降滾子貼著凸輪 6", .05)
    xb = x0 + .05                                         # 兩耳在 X 方向錯開，螺栓裝在共同伸出的舌上
    by = lug[0] + .20
    A.fuse(cl, g.box(-.35, xb + .60, by - .40, by + .42, lug[1] - .22, lug[1] + .22))
    A.fuse(lv, g.box(xb, xb + .70, by - .42, by + .42, lug[1] - 1.96, lug[1] - 1.52))
    A.cut(lv, g.box(-.5, xb + .65, py + .9, by + .6, lug[1] - .30, lug[1] + .32))
    A.cut(cl, g.box(xb - .06, xb + 1, py - 2, py + .8, pz - 3, pz + 3))
    A.cut(lv, g.box(-.5, xb - .001, py - 2, py + 3, pz - 3, pz + 3))
    bx = xb + .30
    bolt = add("RE_SEBolt", g.union(g.cyl((bx, by, lug[1] - 3.75), (bx, by, lug[1] + .23), .25, 28), g.ex("z", g.circle(bx, by, .42, 6), lug[1] + .223, lug[1] + .54),
                                    g.nut_ring((bx, by, lug[1] - 3.68), (0, 0, 1), .245, .34, .40)), (bx, by, lug[1]), parent=cl, bevel=0)
    A.cut(cl, g.hole((bx, by, lug[1] - 1), (bx, by, lug[1] + 1), .252))
    A.cut(lv, g.hole((bx, by, lug[1] - 3), (bx, by, lug[1] - 1), .262), g.hole((bx, by, lug[1] - 1.50), (bx, by, lug[1] + .2), .32), g.hole((bx, by, lug[1] + .1), (bx, by, lug[1] + 1.1), .52), g.hole((bx, by, lug[1] - 4), (bx, by, lug[1] - 1.965), .58))
    A.spring("RE_SECushionSpring", lv, (bx, by, lug[1] - 1.965), bolt, (bx, by, lug[1] - 3.33), .875, .1875, 5, {}, ends="closed")
    # 起動彈簧：轂右段的耳往下拉，幫助長臂離開上位
    # 鉤套在兩片耳之間的橫銷上；耳由上方伸到銷，線圈在銷下面
    # 彈簧要從凸輪 10（半徑 8.15）與兩個停機 pawl 的後面經過，所以耳短、彈簧近乎垂直
    ex, (ey, ez) = 3.10, (py - 1.30, pz + .50)
    side, off = ((-.38, -.22), (.22, .38)), .235         # 耳片的 X；銷中心在鉤頂線材內側多遠
    A.fuse(lv, *[g.ex("x", g.thick([(py - .3, pz + .45), (ey + .6, ez + .26), (ey, ez - .17)], [.60, .36, .26], 0), ex + s0, ex + s1) for s0, s1 in side])
    # 長臂擺動時彈簧仍近乎垂直，鉤在銷上轉：銷預先往回轉半個擺角，兩端都還在鉤內
    q = (ey - .20 * math.sin(math.radians(SE.SWING / 2)), ez - .20 * math.cos(math.radians(SE.SWING / 2)))
    A.pin("RE_Screw", .12, (ex - .40, *q), (ex + .40, *q), through=[lv], parent=lv)
    zb = P.JUST_SHAFT[1] + 1.70
    yb = P.JUST_SHAFT[0] + 1.35
    A.fuse("FR_CamBracketR", g.box(ex - .40, P.BRK_R[0] + 1.6, yb - .22, yb + .22, zb - .76, zb - .34),
           *[g.box(ex + s0, ex + s1, yb - .32, yb + .32, zb - .50, zb + .66) for s0, s1 in ((-.62, -.22), (.22, .62))])     # 鑄件的耳要夠厚
    A.cut("FR_CamBracketR", g.box(ex - .215, ex + .215, yb - .8, yb + .8, zb - .33, zb + 1.2), g.box(ex - 1, ex + 1, yb - .8, yb + .8, zb + .36, zb + 1.2))
    A.pin("RE_Screw", .13, (ex - .56, yb, zb + off), (ex + .56, yb, zb + off), through=["FR_CamBracketR"], parent="FR_CamBracketR")
    spring(A, "RE_SEStartSpring", lv, (ex, ey, ez), "FR_CamBracketR", (ex, yb, zb), .856, .175, 47, {"cam": KS})


def stop_pawl(t):
    """齒條右端止擋 pawl 的擺角：推片把行推進分類箱、再退回原位時（343.5–351°）讓開。"""
    return -75.0 * K.cyc(min(max((t - 342) / 1.5, 0), 1)) * (1 - K.cyc(min(max((t - 351) / 4, 0), 1)))


def _second_bar(A):
    add = A.add
    hy, hz = SE.TOP
    zb = P.Z_BOX
    o = (0, hy, zb)
    a, b = P.X_SE_BAR
    nt = (2.86, 2.86 + 15 / 16 + .02)                     # 套下導件的缺口
    pl = add("RE_SEBarPlate", g.ex("y", [(a, 1.325), (b, 1.325), (b, 2.30), (nt[1], 2.30), (nt[1], 1.62), (nt[0], 1.62), (nt[0], 2.75), (XSE + 1.0, 2.75), (XSE + .62, 2.75),
                                         (XSE + .62, 1.55), (XSE - .62, 1.55), (XSE - .62, 2.75), (XSE - 1.0, 2.75), (a, 2.05)], -.14, .14).move(*o),
             (XSE, hy, hz), parent=None)
    for ch, k in (("y", 0), ("z", 1)):
        A.drive(pl, ch, "cam", lambda t, k=k: SE.bar(t)[k], KS)
    ba = add("RE_SEBar", _rail_bar(a, b, 1.323, .12).move(*o), (XSE, hy, zb + 1), parent=pl, bevel=0)
    # 連桿框：兩側板夾住長桿上端，以鉸銷相接；與齒條板同樣保持直立
    fr = add("RE_SEBarLink", g.union(*[g.ex("x", g.fillet([(-.32, 1.72), (.32, 1.72), (.32, 2.65), (1.50, 3.44), (1.50, 3.76), (1.05, 3.76), (-.32, 2.85)], .10), XSE + s0, XSE + s1).move(*o) for s0, s1 in ((-.60, -.44), (.44, .60))],
                                     g.box(XSE - .60, XSE + .60, 1.30, 1.50, 3.50, 3.75).move(*o)), (XSE, hy, hz), parent=pl, bevel=0)
    A.cut(fr, g.hole((XSE - 1, hy, hz), (XSE + 1, hy, hz), .1895))
    A.cut(pl, g.box(XSE - .605, XSE + .605, hy - .5, hy + .5, zb + 1.55, zb + 3))
    A.pin("RE_Screw", .375, (XSE - .60, hy, hz), (XSE + .60, hy, hz), parent=fr)
    A.joint(fr, "RE_SELever", (XSE, hy, hz), "齒條連桿 × 長桿上端")
    for s in (-1, 1):
        A.fuse(fr, g.box(XSE + min(s * .44, s * .95), XSE + max(s * .44, s * .95), .145, .27, 1.76, 2.30).move(*o))
        A.screw("RE_Screw", .19, .38, (XSE + s * .80, hy - .14, zb + 2.02), (0, 1, 0), "flat", through=[pl], into=fr, parent=pl)
    # 連桿彈簧：由長桿拉住連桿框後端，使齒條垂直
    pts = np.array(lever_path())
    d = np.concatenate([[0], np.cumsum(np.linalg.norm(np.diff(pts, axis=0), axis=1))])
    q0 = np.array([np.interp(d[-1] - 5.0, d, pts[:, k]) for k in range(3)])      # 長桿上離鉸銷 5 吋處
    q1 = np.array((0, hy + 1.40, zb + 3.60))
    u = (q1 - q0) * (0, 1, 1)
    u /= np.linalg.norm(u)
    xq, off = XSE + .84, .082                             # 兩端的柱在鉤與第一圈之間
    A.fuse("RE_SELever", g.cyl((XSE + .2, *q0[1:]), (xq + .24, *q0[1:]), .048, 20))
    A.fuse(fr, g.cyl((XSE + .46, *q1[1:]), (xq + .24, *q1[1:]), .040, 20))
    # 擺動時彈簧相對連桿框、長桿都會轉：鉤頂取兩端方向的中間
    low = max(range(361), key=SE.lever)
    ql = np.array(K.rot(q0[1:], SE.lever(low), SE.PIVOT))
    ul = q1[1:] + np.array(SE.bar(low)) - ql
    ul /= np.linalg.norm(ul)
    e1 = u[1:] + ul                                       # 連桿框端（框保持直立）
    e0 = u[1:] + np.array(K.rot(ul, -SE.lever(low), (0, 0)))      # 長桿端（長桿的座標）
    e1, e0 = np.array((0, *e1 / np.linalg.norm(e1))), np.array((0, *e0 / np.linalg.norm(e0)))
    spring(A, "RE_SELinkSpring", fr, (xq, *(q1 + e1 * off)[1:]), "RE_SELever", (xq, *(q0 - e0 * off)[1:]), .33, .045, 66, {"cam": KS})
    # 右端止擋 pawl：裝在齒條板右端面，平時垂下擋住字模；推片推行時讓開（擺開角 C）
    sp = add("RE_SEStopPawl", g.ex("x", g.fillet([(-.10, 1.04), (.10, 1.04), (.10, 1.56), (-.10, 1.56)], .06), b + .004, b + .06).move(*o), (b + .03, hy, zb + 1.46), parent=pl, bevel=0)
    A.drive(sp, "rx", "cam", stop_pawl, np.array([0, 340, 342, 342.75, 343.5, 351, 353, 355, 360.0]))
    A.turn(sp, (1, 0, 0))
    A.screw("RE_Screw", .125, .30, (b + .040, hy, zb + 1.46), (-1, 0, 0), "flat", through=[sp], into=pl, parent=pl, hh=.05, hd=.18)
    # 壓下釋放桿的螺絲：裝在齒條板左端後方
    xr = RL[0] + RL_X - .06
    dy, dz = YL - hy, ZT - zb
    yb = FY0 - .125 - YL
    zt = RL[1] - ZT - RL_X * math.sin(math.radians(RL_UP)) + .108
    A.fuse(pl, g.box(xr - .16, a + .35, -.14, .14, 1.98, zt + .62).move(*o), g.box(xr - .16, xr + .16, -.1, yb + .16, zt + .30, zt + .62).move(*o))
    A.screw("RE_Screw", .1875, .62, (xr, hy + yb, zb + zt + .62), (0, 0, -1), "fil", into=pl, parent=pl, hh=.1, hd=.3)
    A.touch("RE_Screw", "RE_ReleasingLever", "第二升降坐到底時螺絲壓下釋放桿", .05)
    # 下導件：由移轉通道前板往上伸，舌片進齒條板缺口；後面板片可調
    xm = sum(nt) / 2
    lg = add("RE_SELowerGuide", g.union(g.box(nt[0] - .30, nt[1] + .30, YL - .56, YL - .28, ZT + 1.42, ZT + 2.55),
                                                g.ex("x", [(YL - .30, ZT + 1.66), (YL - .125, ZT + 1.66), (YL - .075, ZT + 2.2), (YL - .075, ZT + 2.55), (YL - .30, ZT + 2.55)], nt[0] + .012, nt[1] - .012)),
             (xm, YL - .3, ZT + 2), parent="RE_ChannelFront")
    A.fuse("RE_ChannelFront", g.box(nt[0] - .30, nt[1] + .30, YL - .80, YL - .56, ZT + 1.3, ZT + 2.55))
    ad = add("RE_SEAdjustPlate", g.ex("y", g.fillet([(nt[0] - .28, ZT + 2.56), (nt[1] + .28, ZT + 2.56), (nt[1] + .1, ZT + 3.05), (nt[0] - .1, ZT + 3.05)], .06), YL - .56, YL - .24), (xm, YL - .4, ZT + 2.7), parent="RE_ChannelFront")
    A.fuse("RE_ChannelFront", g.box(nt[0] - .25, nt[1] + .25, YL - .80, YL - .56, ZT + 2.4, ZT + 3.0))
    for x in (xm - .4, xm + .4):
        A.screw("RE_Screw", .19, .5, (x, YL - .80, ZT + 2.75), (0, 1, 0), "fil", through=["RE_ChannelFront"], into=ad, parent="RE_ChannelFront", hh=.1, hd=.28)
        A.screw("RE_Screw", .19, .5, (x, YL - .80, ZT + 2.0), (0, 1, 0), "fil", through=["RE_ChannelFront"], into=lg, parent="RE_ChannelFront", hh=.1, hd=.28)
    # 上導件：鎖在分類箱托架左面，齒條板後面靠在它上面
    add("RE_SEUpperGuide", g.union(g.box(3.02, 3.915, .82, 1.60, 2.02, 2.55), g.box(3.02, 3.78, .145, .9, 1.36, 1.58), g.box(3.02, 3.78, .50, .9, 1.36, 2.20)).move(*o), (3.5, hy + .6, zb + 2), parent="DI_BracketL")
    for y in (1.05, 1.40):
        A.screw("RE_Screw", .19, 1.1, (3.02, hy + y, zb + 2.30), (1, 0, 0), "fil", through=["RE_SEUpperGuide"], into="DI_BracketL", parent="RE_SEUpperGuide", hh=.1, hd=.28)


# ── 第二升降安全 pawl（凸輪 10 外緣的小凸輪片推開） ──────────
AX = P.CAM_AXIS
SP = (SE.PIVOT[0] - 1.89, SE.PIVOT[1] + 1.80)         # 搖桿支點 (Y, Z)
SP_NOSE = (SP[0] - .33, SP[1] - 3.00)                 # 跟隨凸輪片的圓鼻中心
SP_NR = .14
SP_OPEN = 11.0                                        # 推開角
SP_X = (2.05, 2.45)
f_sp = K.T("safety_pawl_se")
TOOTH = [(1.0, 1.00), (1.46, 1.00)]                   # 轂上凸起（半徑）；方位由 _tooth 給


def _tooth(t, a=None):
    """長桿轂上凸起的輪廓 (Y, Z)；前緣（往前下方轉的那一側）陡、後緣斜。"""
    a = SE.lever(t) if a is None else a
    p, q = SE.PIVOT
    pts = [(.95, 83.0), (1.45, 82.0), (1.45, 72.0), (1.0, 38.0), (.80, 60.0)]
    return [(p + r * math.cos(math.radians(w + a)), q + r * math.sin(math.radians(w + a))) for r, w in pts]


TIP = [(SP[0] + 1.58, SP[1] + .30), (SP[0] + 1.58, SP[1] - .56), (SP[0] + 2.00, SP[1] - .56), (SP[0] + 2.16, SP[1] - .36), (SP[0] + 2.10, SP[1] + .30)]


@lru_cache(None)
def safety_pawl(t):
    """搖桿轉角（正＝鉤抬起）：凸輪片推開，或長臂回程時被凸起的斜面推開。"""
    a = SP_OPEN * f_sp(t)
    return max(a, -_clear([TIP], np.array(SP), [_tooth(t)], -1, top=16.0))


def _safety(A):
    x0, x1 = SP_X
    A.fuse("RE_SELever", g.ex("x", _tooth(0.0), x0 - .02, x1 + .02))
    # 下臂往後拱，讓凸輪片的凸起通過；最後沿凸輪徑向接到圓鼻
    e = np.array(SP_NOSE) - AX
    e /= np.linalg.norm(e)
    bow = tuple(np.array(SP_NOSE) + e * .62)
    body = [g.ex("x", g.thick([SP, (SP[0] + .20, SP[1] - 1.6), bow, SP_NOSE], [.56, .32, .28, .26], 0), x0, x1), g.ex("x", TIP, x0, x1),
            g.ex("x", g.thick([SP, (SP[0] + 1.0, SP[1] + .30), (SP[0] + 1.84, SP[1] + .16)], [.56, .40, .34], 0), x0, x1),
            g.cyl((x0, *SP), (x1, *SP), .36), g.cyl((x0, *SP_NOSE), (x1, *SP_NOSE), SP_NR)]
    pw = A.add("RE_SESafetyPawl", g.union(*body), ((x0 + x1) / 2, *SP), parent="FR_CamBracketR", bevel=0)
    A.cut(pw, g.hole((x0 - 1, *SP), (x1 + 1, *SP), .1895))
    k = np.unique(np.concatenate([K.knots("safety_pawl_se", "second_elevator", step=1.0), np.arange(200, 235, .25), np.arange(296, 331, .25)]))
    A.drive(pw, "rx", "cam", safety_pawl, k)
    A.turn(pw, (1, 0, 0))
    A.fuse("FR_CamBracketR", g.cyl((x1 + .03, *SP), (P.BRK_R[0] + 1.2, *SP), .36), g.ex("x", g.hull_circles([(*SP, .36), (*SE.PIVOT, 1.0)]), P.BRK_R[0] + .85, P.BRK_R[0] + 1.6))
    A.pin("RE_Screw", .375, (x0 - .03, *SP), (x1 + .9, *SP), through=["FR_CamBracketR"], parent="FR_CamBracketR")
    A.touch("RE_SESafetyPawl", "RE_SELever", "鉤擋住長桿轂上的凸起", .05)
    # 凸輪片：外形由圓鼻的路徑包絡得出，鎖在凸輪 10 圓盤右面
    b, rho = K.radial_profile(lambda t, cam=False: K.rot(SP_NOSE, SP_OPEN * f_sp(t), SP), SP_NR + .012, 1440)
    lo = float(np.min(rho))
    i = np.nonzero(rho > lo + .004)[0]
    span = np.arange(i[0] - 4, i[-1] + 5)
    if i[-1] - i[0] > 900:                                # 跨過 0 度
        j = np.where(i > 720, i - 1440, i)
        span = np.arange(j.min() - 4, j.max() + 5)
    out = [(rho[q % 1440], q * .25) for q in span]
    ri = 7.35
    poly = [(AX[0] + r * math.cos(math.radians(w)), AX[1] + r * math.sin(math.radians(w))) for r, w in [*out, *[(ri, w) for _, w in out[::-1]]]]
    pc = A.add("DR_SafetyPawlCam", g.ex("x", g.ccw(poly), 1.902, x1 - .02), (2.1, *AX), parent="DR_Cam10Delivery", bevel=0)
    A.touch("DR_SafetyPawlCam", "RE_SESafetyPawl", "凸輪片推開安全 pawl", .05)
    return pc


def safety(name="second_elevator"):
    """驗收用：移轉滑座沒有回位時，凸輪片沒有推開安全 pawl，長臂被擋在上位。

    觸發狀態：cam＝216（正常循環中長臂已開始下降），把 pawl 覆寫為 0（未推開），長臂停在凸起碰到鉤的角度。
    contact 兩件之間的間隙應 ≤ .05 吋；bar_z 為齒條此時應有的下降量（遠小於正常循環）。
    """
    if name != "second_elevator":
        raise KeyError(name)
    lo, hi = 0.0, 12.0
    hit = lambda a: _clear([TIP], np.array(SP), [_tooth(0, a)], -1, top=16.0) != 0.0
    for _ in range(40):
        m = (lo + hi) / 2
        lo, hi = (m, hi) if not hit(m) else (lo, m)
    h = K.rot(SE.TOP, lo, SE.PIVOT)
    return {"state": {"cam": 216.0}, "contact": ("RE_SESafetyPawl", "RE_SELever"), "stop_deg": lo,
            "over": {"RE_SESafetyPawl": {"rx": 0.0}, "RE_SEShaft": {"rx": lo}, "RE_SEBarPlate": {"y": h[0] - SE.TOP[0], "z": h[1] - SE.TOP[1]}}}


def build(A):
    _transfer_slide(A)
    _channel(A)
    _spaceband(A)
    _slide_guide(A)
    _second(A)
    _second_bar(A)
    _safety(A)
