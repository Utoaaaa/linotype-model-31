"""08 移轉滑座、間隔楔桿、第二升降臂（外加凸輪 10 上的第二升降安全凸輪片）。

C51 印刷 p.262–277、LMP ch17。尺寸決定見 docs/modules/08.md。

位置一律相對於中央常數：移轉通道以 P.Z_TRF（字模底）、P.Y_L、P.FACE_Y 為準；桿軸以 kin.TR、P.COL 為準；
第二升降以 kin.SE（支點、上位、下位）為準。局部座標 z＝離字模底的高度、y＝離字模中心面的距離。
"""
import math
from functools import lru_cache

import numpy as np

from . import geom as g, kin as K, matrix as M, params as P
from .m04_delivery import FE_LEVER_X, FE_TOP, FINGER_UP, STOP_L, STOP_TAIL, _clear, duplex, oil_covers, stop_c, tapered, JAW_AT, JAW_LEVER, JAW_LEVER_TOP
from .m11_frame import FP_X
from .path import SE_KNOTS

T, SE = K.TR, K.SE
D = K.D
FY0, FY1 = P.FACE_Y
YL, ZT = P.Y_L, P.Z_TRF
FINGER = P.X_TRF_FINGER                               # 手指右面（正常位置）
EAR = P.BAND_SLEEVE - P.BAND_EAR_H                    # 間隔楔耳底
T0, T1 = T.STEP[0]                                    # 第一行程
TE = T.STEP[2][1]                                     # 第二行程終點：兩桿最靠近、螺絲 54 碰到緩衝塊 55
TB0, TB1 = T.STEP[3]                                  # 退回、拉回間隔楔
KT = np.unique(np.concatenate([K.knots("transfer", step=1.0), np.arange(T0, TB1 + .6, .5)]))
KBK = np.arange(TB1 - 19.0, TB1 + .01, .1)            # 退回末段：凸起推開釋放桿的鉤、頂起導軌右端後離開
KS = np.unique(np.concatenate([K.knots("second_elevator", step=1.0), SE_KNOTS]))
(SE_GO, SE_DOWN), (SE_RISE, SE_END) = (m[:2] for m in K.moves("second_elevator"))        # 第二升降：離開上位、坐到通道；離開通道、回到上位
SPM = K.moves("safety_pawl_se")                       # 安全 pawl 凸輪片：推開、放回……


# ── 間隔楔 pawl 53：叉形板，以樞軸掛在桿頭 ───────────────────
# 局部座標 (u, w)：以樞軸為原點；放平時推面在 u＝−PAWL_L
PZ = T.PAWL_PIN[1] - ZT                               # 樞軸高（正常位置）
PAD = (-T.PAWL_L + .35, 1.59 - PZ)                    # 凸起 77 的圓銷中心
PAD_R = .06
RAIL = [(1.45, 1.80), (3.10, 1.97), (7.90, 1.97), (9.25, 1.50)]      # 導軌 76 上緣 (X, z)
RAIL_LO = [(1.45, 1.71), (3.10, 1.88), (7.90, 1.88), (9.25, 1.44)]
HINGE = (1.72, 1.760)                                 # 轂夾在兩趟凸起之間：去程由上面走過（下緣 1.832）、回程由下面走過（上緣 1.688）


def _seg(p, line):
    """點到折線的距離。"""
    p, a = np.asarray(p, float), np.asarray(line, float)
    d = a[1:] - a[:-1]
    k = np.clip(((p - a[:-1]) * d).sum(1) / (d * d).sum(1), 0, 1)
    return float(np.linalg.norm(a[:-1] + d * k[:, None] - p, axis=1).min())


def _lowest(ok, lo, hi, step=.25):
    """由 hi 往下掃，第一個不成立處的上緣（二分）；一路都成立時回傳 lo。"""
    a = hi
    while a > lo:
        b = max(a - step, lo)
        if not ok(b):
            for _ in range(40):
                m = (a + b) / 2
                a, b = (m, b) if ok(m) else (a, m)
            return a
        a = b
    return lo


def _pivot(t):
    x, z = T.pawl_at(T.sb(t))
    return x, z - ZT


def _rest(t):
    """pawl 放下時的角度：推面下緣維持在正常高度。"""
    return -math.degrees(math.asin((_pivot(t)[1] - PZ) / T.PAWL_L))


def _pad(t, a):
    px, pz = _pivot(t)
    return K.roty((px + PAD[0], pz + PAD[1]), a, (px, pz))


@lru_cache(None)
def _riding(t):
    """凸起 77 走在導軌 76 上時的角度。"""
    def ok(a):
        p = _pad(t, a)
        if RAIL[0][0] <= p[0] <= RAIL[-1][0] and p[1] <= np.interp(p[0], *zip(*RAIL)):
            return False
        return _seg(p, RAIL) >= PAD_R + .002
    return _lowest(ok, _rest(t), 32.0)


@lru_cache(None)
def _drop():
    """第二行程中，凸起離開導軌左端的角度；之後自由落下。"""
    for t in np.arange(*T.STEP[2], .02):
        if _pad(t, _riding(float(t)))[0] < RAIL[0][0] - PAD_R - .004:
            return float(t)
    raise ValueError("間隔楔 pawl 走不到導軌左端之外")


@lru_cache(None)
def _high():
    """離開導軌那一刻，pawl 比放下位置多抬多少度。"""
    return _riding(_drop() - .02) - _rest(_drop())


@lru_cache(None)
def _fall():
    """自由落下所需的凸輪角：由推面落差算，加 15 % 摩擦。"""
    return math.sqrt(2 * T.PAWL_L * math.sin(_high() * D) / 386.0) * 360 / 9.47 * 1.15


@lru_cache(None)
def pawl(t):
    """pawl 的絕對傾角（正＝推面端抬起）。"""
    t0 = _drop()
    if t < t0:
        return _riding(t)
    k = (t - t0) / _fall()
    return _rest(t) + (_high() * (1 - k * k) if k < 1 else 0.0)


@lru_cache(None)
def _raise(t):
    """往右走時，凸起由下面頂起導軌右端的角度。"""
    p = np.array(_pad(t, _rest(t)))

    def ok(a):
        q = K.roty(p, a, HINGE)                       # 換到導軌自己的座標
        if RAIL_LO[0][0] <= q[0] <= RAIL_LO[-1][0] and q[1] >= np.interp(q[0], *zip(*RAIL_LO)):
            return False
        return _seg(q, RAIL_LO) >= PAD_R + .002
    if p[0] < RAIL[-1][0] - .5 and ok(0.0):           # 凸起在鉸銷左邊時，軌不必抬（往上找會誤判）
        return 0.0
    return _lowest(ok, 0.0, 4.0, .02)                 # 由上往下找：凸起過了軌端、還在軌端下方時，軌仍擱在凸起上


@lru_cache(None)
def _off():
    """回程中，凸起完全離開導軌右端（軌不再擱在凸起上）的角度。"""
    up = False
    for t in np.arange(TB0 + 4, TB1, .02):
        a = _raise(float(t))
        if up and a == 0.0:
            return float(t)
        up = up or a > 0.0
    raise ValueError("間隔楔 pawl 的凸起沒有離開導軌右端")


def hinged(t):
    if t < _drop() + _fall():
        return 0.0
    t1 = _off()
    if t < t1 - .02:
        return -_raise(t)
    return -_raise(t1 - .02) * max(0.0, 1 - ((t - t1) / 1.4) ** 2)


# ── 移轉滑座 ─────────────────────────────────────────────────
BRIDGE = (2.32, 2.78)                                 # 手指臂跨過後夾板的橋（z）；頂端就是被釋放桿擋住的凸起 18
BX = (FINGER - .73, FINGER + FINGER_UP)               # 手指臂的 X
STOP54 = (.106, .42, 2.55)                            # 螺絲 54 的前端：離手指推面 X、y、z（TE 時碰到緩衝塊 55）
RL = np.array((FINGER + 2.775, ZT + 3.03))            # 釋放桿 16 的支點
HOOK = (BRIDGE[1] - .035, 3.10)
RL_HOOK = [(BX[1] + .004, ZT + HOOK[0]), (BX[1] + .20, ZT + HOOK[0]), (BX[1] + .20, ZT + HOOK[1]), (BX[1] + .004, ZT + HOOK[1])]
RL_X = P.X_JAW[1] - .11 - RL[0]                       # 右臂長：末端留在行的左邊，字模升起時不相碰
RL_UP = 1.8                                           # 第二升降螺絲把右端壓下時的轉角
KNOB = [(BX[0], ZT + 2.0), (BX[1], ZT + 2.0), (BX[1], ZT + BRIDGE[1]), (BX[0] + .14, ZT + BRIDGE[1]), (BX[0], ZT + BRIDGE[1] - .16)]


@lru_cache(None)
def release(t):
    """釋放桿轉角（正＝左端升起、右端下降）：第二升降坐到底時壓下；滑座回來時凸起推開鉤。"""
    dz = SE.bar(t)[1] - (P.Z_TRF - P.Z_BOX)           # 齒條離下位的高度
    full = RL_X * math.sin(math.radians(RL_UP))
    a = math.degrees(math.asin(min(max((full - dz) / RL_X, 0.0), 1.0)))
    return max(a, _clear([RL_HOOK], RL, [[(x + T.s(t), z) for x, z in KNOB]], 1))


def _line_stop_guard(A):
    """移轉桿護板 E-4454（C51-2 p.264–265）：兩支 10-32×1/2 圓頭 J-1233 鎖在面板架背面，往左擋在移轉桿後面，下緣往前折。

    外形由 EP31 Fig. 5 護罩下方露出的部分讀得；背面看不到，螺絲位置放在滑座導軌下方 C。
    """
    y0, y1 = FY1 + .22, FY1 + .32                     # 板：在滑座導軌與移轉桿後面
    w = lambda *q: [(FINGER + x, ZT + z) for x, z in q]       # 相對手指右面、字模底
    out = w((-1.675, -1.05), (-3.925, -1.09), (-8.225, -.32), (-8.925, .28), (-8.925, 1.08), (-8.525, 2.08), (-5.625, 2.48), (-3.875, 2.48), (-3.875, .88), (-1.675, .88))
    lip = w((-3.925, -1.09), (-3.925, -.99), (-8.185, -.22), (-8.225, -.32))
    pts = w((-2.075, -.72), (-3.375, -.72))
    gd = A.add("RE_LineStopGuard", g.union(g.ex("y", g.fillet(out, [.1, .1, .2, .3, .2, .3, .1, .1, .05, .1]), y0, y1), g.ex("y", lip, FY0 + .1, y1 - .01),
                                           *[g.cyl((x, FY1, z), (x, y1 - .01, z), .24, 28) for x, z in pts]), (pts[1][0], y0, pts[1][1]), parent="FR_FacePlate", bevel=.01)
    A.cut(gd, g.hole((FINGER - 2.8, FY1, ZT - .10), (FINGER - 2.8, FY1 + 2, ZT - .10), .21))      # 讓開導軌的螺絲頭
    # 往後壓出的長槽（C51-2 p.264 E-4454 中段，長約 4.3、高 1.1）：移轉桿在槽裡走
    rib = g.fillet(w((-8.45, .55), (-4.15, .30), (-4.15, 1.40), (-8.45, 1.40)), .2)
    A.fuse(gd, g.ex("y", rib, y1 - .06, y1 + .22))
    A.cut(gd, g.ex("y", g.ccw(g.inset(rib, .09).tolist()), y0 - .1, y1 + .13))
    for x, z in pts:
        A.cut(gd, g.hole((x, FY1 + .20, z), (x, FY1 + 1, z), .185))
        A.add("RE_LineStopGuardWasher", g.cyl((x, FY1 + .201, z), (x, FY1 + .257, z), .167, 28, bore=.097), (x, FY1 + .22, z), parent=gd, bevel=0)
        A.screw("RE_LineStopGuardScrew", .19, .50, (x, FY1 + .258, z), (0, -1, 0), "round", through=[gd], into="FR_FacePlate", parent=gd, hh=.12, hd=.33)
    _line_stop_cover(A, gd, y0, y1)


def _line_stop_cover(A, gd, y0, y1):
    """移轉桿護罩 E-4453（C51-2 p.264；EP31 Fig. 5 #30）：薄殼，右段深而高、中間斜轉折、左段收斂。

    頂上以鉸銷 E-4455 掛在護板 E-4454 的兩個耳上，右下以螺絲 I-2338 鎖在面板架前面；底面開口讓移轉桿的爪與行擋塊的尾端進出。
    """
    xr, xm, xl = P.X_JAW[0] - 1.15, P.X_JAW[0] - 3.90, P.X_JAW[0] - 8.66      # EP31 Fig. 5：右緣 −8.54、轉折 −11.3、左端 −16.06
    yf, ys, t = YL - 1.60, YL - .68, .10              # 右段前面、左段前面、壁厚
    out = g.fillet([(xl, ZT + .94), (xm, ZT + .23), (xr, ZT + .23), (xr, ZT + 2.78), (xm, ZT + 2.78), (xl, ZT + 2.36)], [.3, .5, .2, .2, .5, .3])
    top = lambda yb: g.fillet(g.ccw([(xl, yb), (xl, ys), (xm - .55, ys), (xm + .1, yf), (xr, yf), (xr, yb)]), [0, .25, .45, .45, .25, 0])         # 壓製的薄鐵：轉折都是圓的
    shell = g.cut(g.common(g.ex("y", out, yf - 1, FY0), g.ex("z", top(FY0), ZT - 1, ZT + 4)),
                  g.common(g.ex("y", g.inset(out, t).tolist(), yf - 1, FY0 + 1), g.ex("z", g.inset(top(FY0 + 1), t).tolist(), ZT - 1, ZT + 4)),
                  g.box(xr - .2, xr + .3, yf + t, FY0 + 1, ZT + .35, ZT + 2.66),
                  g.box(xl + .9, xm + .1, ys + t, FY0 - .75, ZT, ZT + 1.05), g.box(xl + .9, xl + 3.2, ys + t, FY0 + 1, ZT, ZT + 1.05), g.box(xm + .05, xr + .25, yf + t, FY0 - .75, ZT, ZT + .60))
    xh, yh, zh = xm - .80, y0 - .08, ZT + 2.60        # 鉸銷：在護板 E-4454 上緣最高的一段
    q = (xr - .45, FY0 - .12, ZT)                     # 螺絲
    cv = A.add("RE_LineStopCover", g.union(shell, g.box(xh - .22, xh + .22, FY0 - .3, yh, zh, zh + .09), g.cyl((xh - .22, yh, zh), (xh + .22, yh, zh), .13, 28),
                                           g.box(q[0] - .30, q[0] + .30, q[1], FY0 - .001, ZT - .20, ZT + .30)), (xm, FY0, ZT + 1.5), parent="FR_FacePlate", mat="SteelPaint", bevel=.01)
    A.fuse(gd, *[g.box(xh + a, xh + b, yh - .13, y1, ZT + 2.20, zh + .13) for a, b in ((-.44, -.225), (.225, .44))])
    A.pin("RE_LineStopCoverPin", .156, (xh - .46, yh, zh), (xh + .46, yh, zh), through=[gd, cv], parent=gd)
    A.screw("RE_LineStopCoverScrew", .19, .50, q, (0, 1, 0), "fil", through=[cv], into="FR_FacePlate", parent=cv, hh=.16, hd=.32)


def _transfer_slide(A):
    add = A.add
    f, (p, pz) = FINGER, T.SLIDE_PIN
    (sx, sz), a0 = T.SHAFT, T._a0()
    top = T.top(0)
    sy = (FY1 - .36, FY1 - .04)                       # 滑座
    ly = (FY0 + .14, FY0 + .30)                       # 連桿 D-222，走在滑座前面、面板厚度內
    ky = (FY0 + .015, FY0 + .50)                      # 長桿叉頭
    # 滑座 D-463：H 形平板，在面板架滑道內
    win = [(f - 3.25, f - 2.50), (f - 2.30, f - 1.35), (f - 1.15, f - .82)]
    sl = add("RE_TransferSlide", g.ex("y", g.rrect(f - 3.565, ZT + .165, f + .235, ZT + .915, .06), *sy, [g.rrect(a, ZT + .34, b, ZT + .74, .06)[::-1] for a, b in win], ch=.015),
             (p, sum(sy) / 2, ZT + .5), parent=None)
    A.drive(sl, "x", "cam", T.s, KT)
    # 左邊條的兩支長孔螺絲（C51-2 p.264：X −10.8、−9.7），頭與滑座後面齊平
    # 行擋塊移轉桿 E-3839：這兩支螺絲把它鎖在滑座左端背面，往左伸進護罩 E-4453 裡，左端往前彎、往上立一個爪，推行擋塊的彎頭
    rb = sy[1] + .080                                 # 桿背面
    xh = f + FINGER_UP + STOP_L - STOP_TAIL           # 爪的右面：第一行程終點時行擋塊剛好在右端
    arm = (ZT + .63, ZT + .762)
    rod = add("RE_LineStopRod", g.union(g.box(xh - .10, f - 2.25, sy[1] + .002, rb, ZT + .37, ZT + .71), g.box(xh - .10, xh + .30, sy[1] + .002, rb, ZT + .60, arm[1]),
                                        g.box(xh - .10, xh, YL - .46, rb, *arm), g.box(xh - .10, xh, YL - .46, YL - .34, arm[0], ZT + EAR + .13)), (f - 2.9, sy[1] + .04, ZT + .54), parent=sl, bevel=0)
    for x in (f - 3.405, f - 2.40):
        A.screw("RE_LineStopRodScrew", .164, .3125, (x, rb, ZT + .54), (0, -1, 0), "flat", through=[rod], into=sl, parent=rod, hd=.30)
    A.touch(rod.name, "DL_FELineStop", "移轉桿把行擋塊推回右端", .02)
    _line_stop_guard(A)
    A.cut("FR_FacePlate", g.box(FP_X[0] - .3, -10.5, FY0 - 1, FY1 + 1, ZT + .15, ZT + .93))      # 滑道往左開到底：滑座左緣比滑道長
    # 手指 D-3154：由滑座右上往上，跨過後夾板再伸進前後夾板之間（LMP Fig. 4-17「由夾板上方開口伸入」）；
    # 頸部薄，間隔楔 pawl 53 的叉口跨在它兩側。上段退後 .33；下段推字模（行擋塊由移轉桿 E-3839 推）
    u0, u1 = BX
    w0 = f - .50
    ya = (YL + .67, YL + .97)
    fg = add("RE_TransferFinger",
             g.union(g.box(u0, f + .235, ya[0], sy[0], ZT + .66, ZT + .915), g.ex("y", [(u0, ZT + .66), (u1, ZT + .66), *KNOB[2:]], *ya),
                     g.box(u0, u1, YL + .21, ya[1] - .02, ZT + BRIDGE[0], ZT + BRIDGE[1] - .17), g.box(u0 + .15, u1, YL + .21, ya[1] - .02, ZT + BRIDGE[0], ZT + BRIDGE[1] - .002),
                     g.box(u0, u1, YL + .21, YL + .29, ZT + .20, ZT + BRIDGE[0] + .1),
                     g.box(u0, f, YL + .21, YL + .28, ZT + .20, ZT + .66), g.box(w0, f - .1, YL - .24, YL + .25, ZT + .20, ZT + .50),
                     g.box(f - .16, f, YL - .24, YL + .28, ZT + .20, ZT + .66),
                     # 往下的舌片（C51-2 p.264 D-3154、EP31 Fig. 5 #31：下端在字模底以下約 1.0），推字模的下半
                     # 前面在 YL−.115 以後：第二行程末段（約 305°）第一升降已開始下降，行擋塊下緣的斜唇（到 YL−.135）由舌片前面落下
                     g.ex("x", [(YL - .20, ZT + .21), (YL - .20, ZT + .17), (YL - .115, ZT + .12), (YL - .115, ZT - .92), (YL - .04, ZT - 1.00), (YL + .10, ZT - 1.00), (YL + .20, ZT - .88), (YL + .20, ZT + .21)], w0, f)),
             (f, YL, ZT + .4), parent=sl, bevel=0)
    for x in (f - .62, f + .09):
        # D-168 只有 1/4 吋長，所以頭沉到手指根部的深孔底
        A.screw("RE_TransferFingerScrew", .112, .25, (x, ya[0], ZT + .79), (0, 1, 0), "flat", through=[fg], into=sl, parent=fg, hd=.21, seat=sy[0] - ya[0] - .13)
    # 螺絲 54（B-471）：第二行程的終點碰到間隔楔桿頭的緩衝塊 55
    q = (YL + STOP54[1], ZT + STOP54[2])
    A.screw("RE_TransferAdjustScrew", .164, .875, (f + STOP54[0] - .875, *q), (1, 0, 0), "set", parent=fg)
    A.cut(fg, g.hole((u0 - .1, *q), (u1 + .1, *q), .085))
    # 面板架：手指臂的淺槽、連桿掃過的淺槽、長桿叉頭的開口
    A.cut("FR_FacePlate", g.box(u0 - .05, -1.70, FY0 - 1, ya[1] + .03, ZT + .60, ZT + 2.85))
    band = []
    for s in np.linspace(0, max(T.s(t) for t in KT), 15):
        v = K.roty((sx, sz + T.LEVER), a0 + T.angle_of(s), (sx, sz))
        band += [(x + .25 * math.cos(w), z + .25 * math.sin(w)) for x, z in ((p + s, pz), v) for w in np.arange(0, 2 * math.pi, .4)]
    A.cut("FR_FacePlate", g.ex("y", g.hull(band), FY0 - 1, ly[1] + .04))
    R0 = T.LEVER - .93
    arc = [(sx + R0 * math.sin(w * D), sz + R0 * math.cos(w * D)) for w in np.arange(-30.0, 8.01, 1.0)]
    A.cut("FR_FacePlate", g.ex("y", g.ccw([*arc, (arc[-1][0] + .1, ZT + 1.54), (arc[0][0], ZT + 1.54)]), FY0 - 1, FY1 + .65))
    # 移轉軸 B-113 與長桿 B-358：最上面 3 吋往前彎，叉頭在面板厚度內
    l0, l1 = P.LANE_TRLEV
    cy0, cy1 = P.COL["y0"], P.COL["y1"]
    ym = (l0 + l1) / 2
    sh = add("RE_TransferShaft", g.cyl((sx, l0 - .05, sz), (sx, cy1 + 2.95, sz), .5, 48, ch=.04), (sx, cy0 / 2, sz), parent=None)
    A.drive(sh, "ry", "cam", T.lever, KT)
    A.turn(sh, (0, 1, 0))

    def at(u, y=ym, off=0.0):
        q = K.roty((sx + off, sz + u), a0, (sx, sz))
        return q[0], y, q[1]
    L = T.LEVER
    path = [at(0), at(3.0, off=.22), at(7.0, off=.30), at(L - 2.9), at(L - 1.0, YL + 2.0), at(L - .35, YL + 1.10), at(L, YL + 1.06)]
    lv = add("RE_TransferLever", [tapered(path, [.62, .50, .42, .30, .27, .25, .25], [.24, .24, .24, .24, .24, .22, .22]), g.cyl((sx, l0 + .01, sz), (sx, l1 - .01, sz), .88),
                                  g.cyl((top[0], ky[0], top[1]), (top[0], ky[1], top[1]), .32)],
             (sx, ym, sz), parent=sh, cast=dict(fillet=.12, round_=.04, voxel=.05))
    # 叉口：連桿相對長桿擺動的範圍
    slot = [g.ex("y", g.circle(*top, .44, 40), ly[0] - .02, ly[1] + .02)]
    for t in (0.0, T0 + 3, T0 + 9, T0 + 13, TE):
        e = np.array(K.roty((p + T.s(t), pz), -T.lever(t), (sx, sz))) - top
        e /= np.linalg.norm(e)
        slot.append(g.ex("y", g.thick([top, tuple(np.array(top) + e * 1.3)], [.46, .46], 0), ly[0] - .02, ly[1] + .02))
    A.cut(lv, g.hole((sx, l0 - 1, sz), (sx, l1 + 1, sz), .502), g.hole((top[0], ky[0] - 1, top[1]), (top[0], ky[1] + .6, top[1]), .1255), *slot,
          g.box(top[0] - .6, top[0] + .6, ky[0] - 1, ky[0] + .002, top[1] - .6, top[1] + .6))
    # 連桿 D-222
    yk = sum(ly) / 2
    lk = add("RE_TransferLink", g.ex("y", g.thick([(p, pz), top], [.40, .40], 0), *ly, [g.hcircle(p, pz, .1265), g.hcircle(*top, .1265)], ch=.02), (p, yk, pz), parent=sl)
    A.aim(lk, lv, (top[0], yk, top[1]), {"cam": KT})
    A.route(lk, [(0, 0, .25), (-.5, 0, 0), (0, -1, 0)])         # 在長桿的叉口裡、面板缺口的後面：兩支銷抽掉後往上、往左讓開，再往前拿
    A.pin("RE_TransferLinkPin", .25, (p, ly[0] - .015, pz), (p, sy[1] - .01, pz), through=[sl], parent=sl)
    A.pin("RE_TransferLinkScrew", .25, (top[0], ky[0] + .01, top[1]), (top[0], ky[1] - .01, top[1]), parent=lv)
    # 短臂 44：在立柱內、前軸承後面，往下接螺旋扣
    ax, az = T.arm(0)
    ys = cy0 + 1.70                                   # 轂前面
    pa = (ys + .02, ys + .32)                         # 臂板
    sa = add("RE_ShortArm", [g.cyl((sx, ys, sz), (sx, ys + .85, sz), .72), g.ex("y", g.thick([(sx, sz), (ax, az)], [.72, .42], 0), *pa), g.cyl((ax, pa[0], az), (ax, pa[1], az), .34)],
             (sx, sum(pa) / 2, sz), parent=sh, cast=dict(fillet=.10, round_=.04, voxel=.05))
    A.cut(sa, g.hole((sx, ys - 1, sz), (sx, ys + 2, sz), .502))
    A.screw("RE_ShortArmScrew", .25, .22, (sx, ys + .60, sz - .725), (0, 0, 1), "set", into=sa, parent=sa)
    A.cut("FR_Column", g.box(P.COL["x1"] - 2.2, P.COL["x1"] - .70, ys - .15, ys + 1.0, sz - 5.2, sz + 1.0), g.cyl((sx, ys - .06, sz), (sx, ys + .92, sz), .77),        # 橫隔與右壁內面讓開短臂
          g.box(ax - .5, ax + .34, ys - .75, ys - .10, az - .45, az + .45))
    # 滾子臂 40：軸後端，氣缸後面
    rx, rz = T.roll(0)
    yr, r = T.ROLL_Y, T.ROLL_R
    xo = rx + r + .10
    y0, y1 = cy1 + 1.88, cy1 + 2.92
    cl = add("RE_TransferCamLever",
             [g.cyl((sx, y0, sz), (sx, y1, sz), .84), g.ex("y", g.hull_circles([(sx, sz, .72), (xo + .30, rz + .1, .32)]), y0 + .06, y0 + .62),
              g.box(xo, xo + .60, y0 + .06, yr + 1.02, rz - .36, rz + .40), g.ex("y", g.hull_circles([(rx, rz, .34), (xo + .28, rz, .36)]), yr + .56, yr + 1.02),
              g.box(sx - 1.24, sx - .2, y0 + .08, y1 - .08, sz - .80, sz + .38)],
             (sx, (y0 + y1) / 2, sz), parent=sh, cast=dict(fillet=.12, round_=.05, voxel=.06))
    A.cut(cl, g.hole((sx, y0 - 1, sz), (sx, y1 + 2, sz), .502), g.box(sx - 1.4, sx, y0 - .5, y1 + .5, sz - .05, sz + .05), g.cyl((rx, yr - .5, rz), (rx, yr + .52, rz), r + .06))
    # B-452 1/2-12×2；p.264 的圖有兩個夾緊耳，這裡的轂只容得下一支
    A.screw("RE_TransferClampScrew", .5, 2.0, (sx - .82, (y0 + y1) / 2, sz + .38), (0, 0, -1), "hex", through=[cl], parent=cl, hh=.375, hd=.75, spot=.45)
    pn = A.pin("RE_TransferCamRollPin", .375, (rx, yr - .46, rz), (rx, yr + 1.0, rz), through=[cl], parent=cl)
    ro = add("RE_TransferCamRoll", g.cyl((rx, yr - .44, rz), (rx, yr + .44, rz), r, 64, ch=.03, bore=.191), (rx, yr, rz), parent=pn)
    A.drive(ro, "ry", "cam", lambda t: K.spin(11, t), np.arange(0, 361, 1.0))
    A.turn(ro, (0, 1, 0))
    A.cam(11, "DR_Cam10Delivery", ro, r)
    A.touch("RE_TransferCamRoll", "DR_Cam10Delivery", "移轉滾子貼著凸輪 10 內帶", .05)
    # 彈簧臂 38 與大拉簧 39：立柱箱內，臂端朝左，彈簧往上拉到立柱頂，使長桿上端往右
    yh = cy0 + 3.80
    half = max(T.lever(t) for t in KT) / 2
    qx, qz = K.roty((sx - 2.9, sz), -half, (sx, sz))
    hk = add("RE_TransferHook", [g.cyl((sx, yh - .90, sz), (sx, yh + .60, sz), .72), g.ex("y", g.thick([(sx, sz), K.roty((sx - 1.6, sz - .18), -half, (sx, sz)), (qx, qz)], [1.1, .52, .48], 0), yh - .16, yh + .16)],
             (sx, yh, sz), parent=sh, cast=dict(fillet=.14, round_=.05, voxel=.06))
    A.cut(hk, g.hole((sx, yh - 1, sz), (sx, yh + 1, sz), .502), g.hole((qx, yh - 1, qz), (qx, yh + 1, qz), .118),
          g.box(qx - .090, qx + .090, yh - 1, yh + 1, qz - .6, qz), g.box(qx - 1, qx + .30, yh - 1, yh + 1, qz - .6, qz - .085))          # 臂端是開口鉤（C51-2 p.264 B-362）：彈簧往上拉，開口朝下
    zc = P.COL["z1"]
    hz, xb = sz + 9.45, sx - 2.86
    sp = A.spring("RE_TransferSpring", hk, (qx, yh, qz), "FR_Column", (xb, yh, hz), 1.215, .160, 51, {"cam": KT})
    # 立柱裡的四件：短臂、彈簧臂讓開軸承凸台與環板以後由右壁的大窗拿出；彈簧比窗長，兩端的鉤撥開後，等立柱吊離底座再由底板的鑄孔往下拿
    A.snap(sp, g.spring_unhook((qx, yh, qz), (xb, yh, hz), 1.215, .92))
    A.route(sp, [(0, 0, -.9), (0, 2.6, 0), (0, 0, -1)])
    A.route(hk, [(-1.2, 0, 0), (0, 0, -4.0), (1, 0, 0)])
    A.route(sa, [(-1.1, 0, 0), (0, 3.0, 0), (0, 0, -2.5), (1, 0, 0)])
    rj, rw = .180, .085                                # 與傳送彈簧共用的鉤 B-35（04 的 DL_SpringHook）：鉤彎半徑、線材半徑
    dz = rj - .020 - rw - .080 - .006                  # 鉤底貼著彈簧鉤的線材（間隙 .006）
    J = [(0, 2.05), (0, .95), (.03, .85), (.14, .60), (rj, .46)] + [(rj * math.cos(q), .020 + rj * math.sin(q)) for q in np.radians(np.arange(0, -181, -15))]
    jh = add("RE_TransferSpringHook", [g.rod([(xb + a, yh, hz + b + dz) for a, b in J], rw), g.cyl((xb, yh, hz + 2.0), (xb, yh, zc + .35), .13)], (xb, yh, zc - .4), parent="FR_Column", bevel=0)
    add("RE_TransferSpringHookNut", g.nut_ring((xb, yh, zc - .025), (0, 0, 1), .131, .22, .40), (xb, yh, zc), parent=jh, bevel=0, minus=[g.hole((xb, yh, zc - 1), (xb, yh, zc + 1), .131)])
    A.route(jh, [(0, 0, -1.7), (0, 2.2, 0), (0, 0, -1)])       # 彈簧拿掉、螺帽旋掉以後，鉤桿往下退出柱頂，同樣由底板的鑄孔拿出
    A.cut("FR_Column", g.cyl((sx, yh - .98, sz), (sx, yh + .98, sz), .77), g.hole((xb, yh, hz + 1.1), (xb, yh, zc + .4), .132), g.hole((xb + .02, yh, sz - 2), (xb + .02, yh, hz + .2), .80), g.box(xb - .5, xb + .5, yh - .5, yh + .5, zc - .025, zc + .6))


# ── 間隔楔桿與 pawl ──────────────────────────────────────────
def _spaceband(A):
    add = A.add
    (sx, sz), (px, pzz) = T.SB_SHAFT, T.PAWL_PIN
    l0, l1 = P.LANE_SBLEV
    ym = (l0 + l1) / 2
    cy1 = P.COL["y1"]
    sh = add("RE_SpacebandLeverShaft", g.cyl((sx, l0 - .05, sz), (sx, cy1 + .75, sz), .4375, 48, ch=.04), (sx, -7.0, sz), parent=None)
    A.drive(sh, "ry", "cam", T.sb, KT)
    A.turn(sh, (0, 1, 0))
    co = add("RE_SpacebandShaftCollar", g.ring([(0, .4395), (0, .94), (.34, .94), (.34, .4395)], (sx, cy1 + .36, sz), (0, 1, 0)), (sx, cy1 + .5, sz), parent=sh, bevel=.02)
    A.screw("RE_SpacebandCollarScrew", .25, .50, (sx, cy1 + .53, sz + .941), (0, 0, -1), "set", into=co, parent=co)
    A.cut("FR_Column", g.hole((sx, P.COL["y0"] - 1.5, sz), (sx, cy1 + .9, sz), .4395), g.cyl((sx, cy1 + .34, sz), (sx, cy1 + 1.2, sz), 1.0))      # 軸穿過立柱底座；後端的環 B-102
    # 長桿 B-359：後柱（螺旋扣接點）以上往右彎；頂端往前彎，由移轉桿叉頭的上方越過
    att = T._attp(0.0)
    path = [(sx, ym, sz), (sx - 1.77, ym, sz + 5.1), (att[0] - .52, ym, att[1]), *[(sx + x, ym, sz + z) for x, z in ((.75, 13.5), (1.4, 16.1), (2.3, 19.1))],
            (px - .86, ym, pzz - 3.56), *[(px + x, YL + y, pzz + z) for x, y, z in ((-.57, 3.4, -2.26), (-.32, 2.5, -.56), (-.02, 1.9, .59), (.10, 1.3, .92), (.10, .42, .96))]]
    # 頭部：在兩桿最近的姿態（TE）下設計，再轉回正常位置
    b = T.sb(TE)
    cx, cz = _pivot(TE)
    cz += ZT
    bx = FINGER + T.s(TE) + STOP54[0]             # 緩衝塊左面
    by, bz = YL + STOP54[1], ZT + STOP54[2]
    turn = lambda m: m.move(px - cx, 0, pzz - cz).rot("y", -b, (px, 0, pzz))
    home = lambda x, z: K.roty((px + x - cx, pzz + z - cz), -b, (px, pzz))
    head = [turn(g.cyl((bx + .16, by, bz), (cx + .30, by, bz), .28, 32, ch=.04)),
            turn(g.ex("y", g.hull_circles([(cx, cz, .19), (cx + .12, bz - .1, .30)]), YL - .165, YL + .165)), turn(g.box(cx - .20, cx + .36, YL - .165, by + .2, bz - .30, bz + .22)),
            g.box(px - .05, px + .40, YL - .41, YL - .10, pzz + .32, pzz + .60)]
    lv = add("RE_SpacebandLever", [tapered(path, [.60, .515, .485, .42, .40, .39, .34, .30, .28, .27, .27, .28], [.24] * 7 + [.23, .22, .21, .20, .21], 1.0),
                                   g.cyl((sx, l0 + .01, sz), (sx, l1 - .01, sz), .80), g.cyl((sx + .6, ym, sz), (sx + 1.12, ym, sz), (l1 - l0) / 2 - .01), g.cyl((att[0], ym, att[1]), (att[0], YL + 5.52, att[1]), .28),
                                   g.ex("y", g.hull_circles([(*att, .34), (att[0] - .45, att[1], .46)]), l0 + .01, l1 - .01), *head],
             (sx, ym, sz), parent=sh, cast=dict(fillet=.08, round_=.035, voxel=.05))
    A.cut(lv, g.hole((sx, l0 - 1, sz), (sx, l1 + 1, sz), .4395), g.hole((px, YL - 1, pzz), (px, YL + .5, pzz), .080),
          g.box(px + .555, px + 2.5, YL - 1, FY0 + .3, pzz - .9, pzz + 1.5))      # 頭部右側銑平：正常位置時離組字入口下板的左緣（X 11.13）.05
    A.screw("RE_SpacebandLeverScrew", .375, .75, (sx + .4395 + .752, ym, sz), (-1, 0, 0), "sq", into=lv, parent=lv, hh=.25, hd=.50)       # B-85 3/8-16×3/4，方頭（C51-2 p.272 圖）
    # 緩衝塊 55（B-235）
    q = home(bx, bz)
    bu = add("RE_Buffer", turn(g.union(g.cyl((bx, by, bz), (bx + .155, by, bz), .20, 28, ch=.02), g.cyl((bx + .1, by, bz), (bx + .62, by, bz), .09, 20))), (q[0], by, q[1]), parent=lv, bevel=0)
    A.out(bu, (home(bx - 1, bz)[0] - q[0], 0, home(bx - 1, bz)[1] - q[1]))                # 沿自己的柄抽出
    c0, c1 = home(bx - .5, bz), home(bx + .64, bz)
    A.cut(lv, g.hole((c0[0], by, c0[1]), (c1[0], by, c1[1]), .092))
    A.touch("RE_TransferAdjustScrew", bu.name, "第二行程終點：螺絲 54 碰到緩衝塊 55", .05)
    # 螺旋扣 B-654：立柱前壁後面，短臂端 → 後柱
    ax, az = T.arm(0)
    y0, y1 = YL + 5.56, YL + 5.92
    ty = (y0 + y1) / 2
    d = np.array((att[0] - ax, att[1] - az))
    L = float(np.linalg.norm(d))
    u = d / L
    q = lambda s: (ax + u[0] * s, ty, az + u[1] * s)
    tb = add("RE_Turnbuckle", g.union(*[g.cyl((c[0], y0, c[1]), (c[0], y1, c[1]), .33, 32) for c in ((ax, az), att)],
                                      g.cyl(q(.2), q(L - .2), .125, 20), g.cyl(q(L * .28), q(L * .72), .24, 32, ch=.03), g.cyl(q(L * .22), q(L * .272), .22, 6), g.cyl(q(L * .728), q(L * .78), .22, 6)),(ax, ty, az), parent="RE_ShortArm", bevel=0)
    for c in ((ax, az), att):
        A.cut(tb, g.hole((c[0], y0 - 1, c[1]), (c[0], y1 + 1, c[1]), .127))
    A.aim(tb, lv, (att[0], ty, att[1]), {"cam": KT})
    A.route(tb, [(-1.95, 0, 0), (0, 1.7, 0), (1, 0, 0)])        # 兩支銷抽掉後，往左離開短臂的下端、往後，再由右壁的大窗拿出
    A.pin("RE_TurnbucklePin", .25, (ax, y0 - .03, az), (ax, P.COL["y0"] + 2.0, az), through=["RE_ShortArm"], parent="RE_ShortArm")
    A.pin("RE_TurnbucklePin", .25, (att[0], y0 - .7, att[1]), (att[0], y1 + .02, att[1]), through=[lv], parent=lv)
    # 立柱前壁的弧形窗：後柱由此伸進立柱
    w = [(*K.roty(att, T.sb(t), (sx, sz)), .40) for t in (0, T0 + 8, T0 + 13, T1, TE)]
    A.cut("FR_Column", *[g.ex("y", g.hull_circles([a, c]), P.COL["y0"] - .6, P.COL["y0"] + 1.0) for a, c in zip(w[:-1], w[1:])])
    # pawl 53（B-243）：叉口朝左跨住手指頸；推面在齒的右側
    h, z0 = T.PAWL_HOME, ZT
    side = [(h - .58, z0 + 1.504), (h - .16, z0 + 1.264), (h - .010, z0 + 1.264), (h, z0 + 1.296), (h, z0 + 1.375), (h + .97, z0 + 1.375), (px + .10, z0 + 1.40), (px + .10, z0 + 1.46), (h - .34, z0 + 1.46), (h - .56, z0 + 1.555)]
    xp = px + PAD[0]
    pw = add("RE_SpacebandPawl",
             g.union(g.cut(g.ex("y", side, YL - .38, YL + .38), g.box(h - 1, h - .20, YL + .185, YL + .305, z0, z0 + 3), g.box(px - .27, px + 1, YL - .19, YL + .19, z0, z0 + 3)),
                     *[g.ex("y", g.hull_circles([(px, pzz, .16), (px - .1, z0 + 1.42, .04)]), YL + a, YL + c) for a, c in ((-.38, -.19), (.19, .38))],
                     g.ex("y", g.ccw([(px, pzz - .02), (px + .34, pzz + .04), (px + .34, pzz + .13), (px, pzz + .155)]), YL - .38, YL - .19),      # 停止螺絲 59 頂住的尾端
                     g.box(xp - .07, xp + .07, YL + .31, YL + .38, z0 + 1.42, z0 + 1.75), g.box(xp - .07, xp + .07, YL + .31, YL + .605, z0 + 1.64, z0 + 1.76),
                     g.box(xp - .07, xp + .07, YL + .572, YL + .605, z0 + 1.53, z0 + 1.75), g.cyl((xp, YL + .58, pzz + PAD[1]), (xp, YL + .77, pzz + PAD[1]), PAD_R, 24)),
             (px, YL, pzz), parent=lv, bevel=0)
    A.cut(pw, g.hole((px, YL - 1, pzz), (px, YL + .55, pzz), .080))
    A.pin("RE_SpacebandPawlPin", .15625, (px, YL - .395, pzz), (px, YL + .465, pzz), parent=lv)       # B-100 5/32×.860（C51-2 p.267）：前端讓開前耳軌的防升唇，多的長度放在後面
    t0 = _drop()
    KL = np.unique(np.concatenate([KT, np.linspace(t0 - .3, t0 + _fall(), 24), np.arange(T0, T0 + 13, .1), KBK, np.arange(_off() - 1.02, _off() - .01, .05), np.linspace(_off() - .02, _off() + 1.4, 15)]))
    A.drive(pw, "ry", "cam", lambda t: pawl(t) - T.sb(t), KL)
    A.turn(pw, (0, 1, 0))
    A.touch(pw.name, "AS_SBSleeve", "推面推著間隔楔的耳", .05)
    A.touch(pw.name, "RE_HingedRail", "pawl 的凸起 77 走在導軌上、由軌下頂起右端", .05)
    # pawl 彈簧 60（B-104）：桿頭鼻部下方的孔，往下壓住 pawl；停止螺絲 59
    e = (px - .55, YL + .27)
    A.cut(lv, g.hole((*e, z0 + 1.0), (*e, pzz + 1.27), .19))
    A.spring("RE_SpacebandPawlSpring", lv, (e[0] + .04, e[1], pzz + 1.26), pw, (*e, z0 + 1.506), .199, .020, 13, {"cam": KL}, ends="closed")      # 下端留 .045：pawl 相對桿頭轉 23 度時線圈不咬進板面
    e = (px + .24, YL - .285)
    zs = pzz + .155 - .025 * .24 / .34 + .035
    A.screw("RE_PawlStopScrew", .138, .42,(*e, zs + .42), (0, 0, -1), "set", into=lv, parent=lv)
    # 導軌 76：左端以銷鉸在通道後板的托座上，右端下彎
    ry = (YL + .612, YL + .775)
    hx, hz = HINGE
    poly = [(x, ZT + z) for x, z in (*RAIL_LO, *RAIL[::-1])]
    hr = add("RE_HingedRail", g.union(g.ex("y", poly, *ry), g.cyl((hx, ry[0], ZT + hz), (hx, ry[1], ZT + hz), .066, 24)), (hx, sum(ry) / 2, ZT + hz), bevel=0, parent="RE_ChannelBack")
    A.cut(hr, g.hole((hx, YL, ZT + hz), (hx, YL + 2, ZT + hz), .0325))
    A.drive(hr, "ry", "cam", hinged, KL)
    A.turn(hr, (0, 1, 0))
    A.fuse("RE_ChannelBack", g.box(hx - .20, hx + .25, YL + .60, YL + .90, ZT + 1.0, ZT + 1.44), g.box(hx - .20, hx + .25, YL + .785, YL + .90, ZT + 1.0, ZT + 1.95))
    # 鎖片 58：鎖在通道前板右端，平時放下；重鑄時扳起來擋住 pawl
    # 外形照 C51-1 p.224（以 D-332 長 3/4 為比例尺）：鋼片彎成 U 形、兩耳套在 D-193 的長肩上，彈簧 D-194 在頭下壓著耳產生摩擦，D-239 擋住不讓它再往下
    lx, lz, lf = 7.28, ZT + 1.09, YL - .802
    lp = add("RE_PawlLatch", g.cut(g.union(g.ex("y", g.thick([(lx - .15, lz - .02), (lx - .10, lz + .18), (lx + .22, lz + .18), (lx + .55, lz + .14), (lx + .72, lz + .04)], [.06] * 5, .04, cap="butt"), lf - .40, lf),
                                           *[g.ex("y", g.hull_circles([(lx, lz, .165), (lx + .20, lz + .14, .05), (lx - .09, lz + .15, .045)]), lf - q, lf - q + .055) for q in (.40, .055)]),
                                   g.hole((lx, lf - 1, lz), (lx, lf + 1, lz), .118)), (lx, lf - .2, lz), parent="RE_ChannelFront", bevel=0)
    sc = A.screw("RE_PawlLatchScrew", .164, .93, (lx, lf - .72, lz), (0, 1, 0), "fil", into="RE_ChannelFront", parent="RE_ChannelFront", hh=.10, hd=.34)
    A.fuse(sc, g.cyl((lx, lf - .725, lz), (lx, lf - .001, lz), .115, 28))
    A.spring("RE_PawlLatchSpring", sc, (lx, lf - .718, lz), lp, (lx, lf - .402, lz), .275, .022, 9, {}, ends="closed")
    A.pin("RE_PawlLatchPin", 3 / 32, (lx - .06, lf - .20, lz + .262), (lx - .06, lf + .175, lz + .262), through=["RE_ChannelFront"], parent="RE_ChannelFront", fit=.0005)
    A.pin("RE_HingedRailScrew", .0625, (hx, ry[0] - .005, ZT + hz), (hx, YL + .89, ZT + hz), through=["RE_ChannelBack"], parent="RE_ChannelBack")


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
    fr = add("RE_ChannelFront", [g.box(XC0, XC1, YL - .80, YL - .56, ZT - 4.25, ZT + 1.48),
                                 *[g.box(x, x + .8, YL - .80, YL - .002, ZT - 4.25, ZT - 3.55) for x in (-1.5, 2.1)]], (2.8, YL - .7, ZT), parent="FR_FacePlate")
    bk = add("RE_ChannelBack", [g.box(XC0, XC1, YL + .40, FY0, ZT - 3.75, ZT - .72), *[g.box(x, x + .8, YL, FY0, ZT - 4.25, ZT - 3.55) for x in (-1.5, 2.1)], g.box(XC0, XC1, YL + .47, FY0, ZT - .75, ZT + .56), g.box(XC0, XC1, YL + .47, YL + .65, ZT + .5, ZT + 1.46)], (2.8, YL + .6, ZT), parent="FR_FacePlate")
    for x in (-1.27, 2.64):                              # 兩腳避開間隔楔鍵的橫桿 AS_SBKeyLever（X ≥ 2.95），所以照片右下的第三支沒有做
        # D-717 1/4-24×1 3/16：前板鎖在後板的腳上，後板再鎖在面板架（目錄把兩板列為一組 D-6691）；頭在前板正面（EP31 Fig. 5）
        A.screw("RE_ChannelFrontScrew", .25, 1.1875, (x, YL - .80, ZT - 3.80), (0, 1, 0), "fil", through=[fr], into=bk, parent=fr, hh=.12, hd=.44)
    A.cut(fr, g.ex("y", g.rrect(-.85, ZT - 3.98, 2.25, ZT - 3.80, .08), YL - 1, YL - .75))         # 兩支螺絲之間的長淺槽（同圖）
    for x in (-.8, 3.2, 6.8):                             # D-31 3/8-16×3/4
        A.screw("RE_ChannelBackScrew", .375, .75, (x, YL + .40, ZT - 2.10), (0, 1, 0), "fil", through=[bk], into="FR_FacePlate", parent=bk, hh=.18, hd=.5625, seat=.20)
    # 間隔楔耳承軌：兩側全長；前軌上方有防升起的溝（LMP Fig. 6-17）
    fc = [(-.558, .95), (-.385, 1.06), (-.385, EAR), (-.475, EAR), (-.475, EAR + .125), (-.402, EAR + .125), (-.402, 1.478), (-.558, 1.478)]
    add("RE_SpacebandRail", g.ex("x", fc, XC0, XC1).move(*o), (2.8, YL - .45, ZT + 1.1), parent=fr)
    bc = [(.385, -.70), (.468, -.70), (.468, EAR), (.385, EAR)]
    add("RE_SpacebandRail", g.ex("x", bc, XC0, XC1).move(*o), (5.7, YL + .45, ZT + 1.0), parent=bk)
    # 楔下端導軌：楔尾的槽跨在上面
    zs = -P.BAND_DOWN
    add("RE_WedgeRail", g.union(g.ex("x", [(-.10, zs - .30), (.10, zs - .30), (.10, zs - .06), (.030, zs - .02), (.030, zs + .30), (0, zs + .33), (-.030, zs + .30), (-.030, zs - .02), (-.10, zs - .06)], XC0 + .02, XC1),
                                *[g.box(x, x + .6, -.05, .398, zs - .48, zs - .24) for x in (-1.4, 2.4, 6.2)], g.box(XC0 + .02, XC1, .30, .398, zs - .48, zs - .05)).move(*o),
        (2.8, YL, ZT + zs), parent=bk)
    # 第一升降上方的導件：由通道前板往左懸伸到夾板正上方，吊著中間齒條；後方留給移轉手指的橋走過
    a, b = P.X_JAW[0] + .06, P.X_JAW[1] - .012
    g0, g1 = ZT + 2.26, ZT + 2.45
    xp = (XC0 + .04, XC0 + .90)                           # 立柱的 X：在第二升降板 28 左邊
    gd = add("RE_FEGuide", g.union(g.box(FE_LEVER_X[0] + .25, b, YL - .16, YL + .16, g0, g1), g.box(b - .9, b + .02, YL - .66, YL - .155, g0, g1),
                                   g.box(b, xp[1], YL - .80, YL - .42, g0, g1), g.box(*xp, YL - .80, YL - .56, ZT + 1.482, g1)),
             (xp[0], YL - .3, g0), parent=fr)
    A.screw("RE_FEGuideScrew", .164, 1.5,(sum(xp) / 2, YL - .68, g1), (0, 0, -1), "flat", through=[gd], into=fr, parent=gd)
    # 中間齒條：夾板由下往上升進來，所以只有腹板、沒有軌肋（截面在各層齒尖之間）
    ib = add("RE_IntermediateBar", g.ex("x", M.rail_core(g0 - ZT, .12), a, b).move(*o), ((a + b) / 2, YL, ZT + 1.2), parent=gd, bevel=0)
    A.cut(ib, g.box(b - .66, b - .06, YL - .0115, YL + .0115, ZT + .8, ZT + 1.16))
    add("RE_IntermediatePawl", g.ex("y", g.fillet([(b - .65, ZT + 1.15), (b - .07, ZT + 1.15), (b - .07, ZT + .905), (b - .16, ZT + .905), (b - .65, ZT + 1.02)], .01), YL - .0095, YL + .0095),
        (b - .6, YL, ZT + 1.1), parent=ib, bevel=0)
    # duplex rail 操作塊：夾板升到移轉高度前把兩支桿的上端推向後
    ly, lz = JAW_LEVER
    zl = lz - P.Z_DEL + ZT                                # 移轉高度時的支點高度
    tp = zl + JAW_LEVER_TOP
    dy = JAW_LEVER_TOP * math.sin(math.radians(-duplex(FE_TOP)))
    yf = ly - .061                                        # 桿的上端寬 .12，前面在 ly−.06
    for i, x in enumerate(FE_LEVER_X):
        zt = tp + .06 if i else ZT + 3.46
        poly = [(yf + dy, zt), (yf + dy, tp - .02), (yf - .026, tp - JAW_AT - .12), (yf - .26, tp - JAW_AT - .12), (yf - .26, zt)]
        if i:                                             # 右塊：橫臂在導件前面走到通道前板，鎖在它的前面
            s = [g.ex("x", poly, x - .11, x + .11), g.box(x - .11, XC0 + .5, yf - .26, YL - .815, tp - .4, tp + .06), g.box(XC0 + .03, XC0 + .5, yf - .26, YL - .80, ZT + .9, tp + .06), g.box(XC0 + .03, XC0 + .5, yf - .32, yf - .25, ZT + .78, ZT + 1.56)]
        else:                                             # 左塊：由釋放桿上方伸到面板架
            s = [g.ex("x", poly, x - .11, x + .11), g.box(x - .11, x + .11, yf - .26, FY0, ZT + 3.26, ZT + 3.46)]
        it = add("RE_DuplexBlock", g.union(*s), (x, ly, tp), parent=fr if i else "FR_FacePlate")
        if i:
            for z in (.96, 1.32):                         # D-584 1/4-24×1/2：座加厚 .06，尖端才留在前板裡；X 讓開導件的長螺絲
                A.screw("RE_DuplexBlockScrew", .25, .50, (XC0 + .21, yf - .32, ZT + z), (0, 1, 0), "fil", through=[it], into=fr, parent=it, hh=.12, hd=.34)
    A.touch("RE_DuplexBlock", "DL_FEDuplexLever", "升到移轉高度時推開 duplex rail 桿", .05)


def _channel_fittings(A):
    """通道前板正面的附件：雜字盒 #32、間隔楔說明牌 #33、燈座托架 #36（EP31 Fig. 5；螺絲依 EP5 步驟 31h、31i）。

    位置由 Fig. 5 以前板外框（X −1.74…7.50、Z 42.2…47.95）換算，每吋約 47 像素。
    """
    add = A.add
    fr = "RE_ChannelFront"
    yf = YL - .72                                     # 凹面
    A.cut(fr, g.ex("y", g.fillet([(XC0 + .62, ZT - 3.62), (XC1 - .84, ZT - 3.62), (XC1 - .84, ZT - .17), (XC0 + .62, ZT - .17)], [.08, .35, .60, .60]), YL - 1, yf))
    # 凹面右上方還有較淺的一階，往上到延伸板旁邊（同圖）
    A.cut(fr, g.ex("y", g.fillet([(XC0 + 6.0, ZT - .60), (XC1 - .84, ZT - .60), (XC1 - .84, ZT + 1.10), (XC0 + 6.0, ZT + 1.10)], [.05, .05, .20, .05]), YL - 1, YL - .76))
    # 雜字盒：前下方是大圓弧的槽盒，上方開口；螺絲穿過盒內的長座，頭在盒裡
    x0, x1, z0, z1, dp = XC0 + .67, XC1 - 2.5, ZT - 3.47, ZT - 2.08, 1.12
    R, zs = .80, ZT - 3.05                              # 螺絲孔落在照片盒子的暗部（盒底以上 .42）
    outer = [(0, z1), (0, z0), (-dp + R, z0)] + [(-dp + R - R * math.sin(t), z0 + R - R * math.cos(t)) for t in np.linspace(0, math.pi / 2, 13)[1:]] + [(-dp, z1 - .02)]          # 前緣與後緣幾乎同高，正面看不到盒內的螺絲
    k = .06
    q = [(-k, z1 + 1), (-k, z0 + k), (-dp + R, z0 + k)] + [(-dp + R - (R - k) * math.sin(t), z0 + R - (R - k) * math.cos(t)) for t in np.linspace(0, math.pi / 2, 13)[1:]] + [(-dp + k, z1 + 1)]
    xs = (x0 + .55, x1 - .55)
    box = add("RE_QuadBox", g.union(g.cut(g.ex("x", g.ccw(outer), x0, x1), g.ex("x", g.ccw(q), x0 + k, x1 - k)), *[g.cyl((x, -.03, zs), (x, -.92, zs), .20, 28) for x in xs]).move(0, yf, 0),
              (x0, yf, z0), parent=fr, bevel=0)
    for x in xs:
        # 螺絲比盒深還長，只能由前壁的孔放進去；Fig. 5 盒的下半在暗部，孔看不到也排除不了 C
        A.screw("RE_QuadBoxScrew", .25, 1.1875, (x, yf - .92, zs), (0, 1, 0), "fil", through=[box], into=fr, parent=box, hh=.13, hd=.37, spot=.5)
    # 說明牌
    x0, x1, z0, z1 = XC0 + 1.16, XC0 + 4.06, ZT - 2.04, ZT - .63
    pl = add("RE_SpacebandPlate", g.ex("y", g.rrect(x0, z0, x1, z1, .05), yf - .032, yf - .001), (x0, yf, z0), parent=fr, bevel=0)
    for x in (x0 + .12, x1 - .12):
        for z in (z0 + .12, z1 - .12):
            A.screw("RE_SpacebandPlateScrew", .112, .1875, (x, yf - .032, z), (0, 1, 0), "round", through=[pl], into=fr, parent=pl, hh=.05, hd=.19)
    # 燈座托架：圓形絕緣座，中間立著開口朝上的夾簧；兩支螺絲在夾簧左右，頭下有纖維墊圈
    xc, zc = XC1 - 1.58, ZT - 2.85                    # Fig. 5 #36 讀得 (6.0, 43.6)、座半徑 .71、夾頂 Z 44.8
    clip = [(xc - .07, zc - .10), (xc - .07, zc + .75), *[(xc + .20 * math.cos(math.radians(w)), zc + .98 +.20 * math.sin(math.radians(w))) for w in np.arange(-115, -231, -15)]]
    lh = add("RE_LightHolder", [g.cyl((xc, yf - .14, zc), (xc, yf - .001, zc), .70, 64, ch=.02), g.box(xc - .20, xc + .20, yf - .40, yf - .10, zc - .35, zc + .28),
                                *[g.ex("y", g.thick([(xc + s * (x - xc), z) for x, z in clip], [.06] * len(clip), 0), yf - .38, yf - .18) for s in (1, -1)]], (xc, yf, zc), parent=fr, bevel=0)
    for x in (xc - .46, xc + .46):
        A.add("RE_LightHolderWasher", g.cyl((x, yf - .181, zc), (x, yf - .141, zc), .15, 24, bore=.085), (x, yf - .15, zc), parent=lh, bevel=0)
        A.screw("RE_LightHolderScrew", .164, .50, (x, yf - .182, zc), (0, 1, 0), "round", through=[lh], into=fr, parent=lh, hh=.09, hd=.28)


def _oil(A):
    """潤滑手冊（610-19-I-X）7、8 頁的油孔：48、50（前後軸承）、89 移轉滾子、91 安全 pawl、97 第二升降滾子（2）。"""
    oil_covers(A, "RE_TransferOilCover", T.SHAFT, .5, (0, -40))      # 後面往左轉，避開軸承蓋拉桿
    oil_covers(A, "RE_OilCover", T.SB_SHAFT, .4375)
    rx, rz = T.roll(0)
    A.oil("RE_TransferCamLever", (rx, T.ROLL_Y + .79, rz + .34), (0, 0, 1), .125, .16)
    c = math.sqrt(.5)
    x = (SP_X[0] + SP_X[1]) / 2
    A.oil("RE_SESafetyPawl", (x, SP[0] - .36 * c, SP[1] + .36 * c), (0, -c, c), .125, .18)
    e = np.array(SE.roll(0)) - np.array(SE.PIVOT)
    e /= np.linalg.norm(e)
    for w in (-40, 40):                               # 滾子銷轂的外側兩孔
        u = np.array(K.roty(tuple(e), w))
        A.oil("RE_SECamLever", (P.CAM_X[6][1] + .435, *(np.array(SE.roll(0)) + u * .62)), (0, *u), .125, .38)


def _slide_guide(A):
    add = A.add
    f = FINGER
    # 滑座後方的壓板：上、下兩條擋住滑座後面，左端連成一片
    gd = add("RE_SlideGuide", g.union(g.box(f - 3.55, 1.0, FY1, FY1 + .20, ZT - .30, ZT + .30), g.box(f - 3.55, -2.6, FY1, FY1 + .20, ZT + .78, ZT + .96), g.box(f - 3.55, f - 3.0, FY1, FY1 + .20, ZT - .30, ZT + .96)),
             (f, FY1 + .1, ZT), parent="FR_FacePlate")
    A.cut(gd, g.box(f - 3.7, f - 2.9, FY1 - .1, FY1 + .065, ZT + .335, ZT + .79))      # 左端連接板讓移轉桿 E-3839 通過
    for x in (f - 2.8, f, -3.2, .6):
        A.screw("RE_SlideGuideScrew", .19, .5, (x, FY1 + .20, ZT - .10), (0, -1, 0), "fil", through=[gd], into="FR_FacePlate", parent=gd, hh=.1, hd=.3)
    # 釋放桿 16（D-148）：左鉤擋住凸起 18，右端由第二升降的螺絲 24 壓下
    yb = (FY0 - .21, FY0 - .04)
    p = tuple(RL)
    e = (RL[0] + .30, RL[1] + .52)                        # 彈簧耳：由右側往上、再往左伸，下緣開口，彈簧的鉤由下面掛入
    lv = add("RE_ReleasingLever", g.union(g.ex("y", g.thick([(BX[1] + .10, RL[1] - .02), p, (RL[0] + RL_X, RL[1])], [.18, .28, .20], 0), *yb), g.ex("y", RL_HOOK, *yb), g.cyl((p[0], yb[0], p[1]), (p[0], FY0 - .005, p[1]), .19),
                                          g.ex("y", g.hull_circles([(e[0] + .18, RL[1], .08), (e[0] + .18, e[1] + .04, .07)]), yb[0], yb[0] + .09),
                                          g.ex("y", g.hull_circles([(e[0] + .18, e[1] + .04, .07), (*e, .09)]), yb[0], yb[0] + .09)),
             (p[0], sum(yb) / 2, p[1]), parent="FR_FacePlate", bevel=0)
    ye = yb[0] + .045
    A.cut(lv, g.hole((p[0], yb[0] - 1, p[1]), (p[0], FY0 + .3, p[1]), .096), g.hole((e[0], ye - .2, e[1]), (e[0], ye + .1, e[1]), .032),
          g.box(e[0] - .032, e[0] + .032, ye - .2, ye + .06, e[1] - .2, e[1]), g.box(e[0] - .2, e[0] + .10, ye - .2, ye + .06, e[1] - .2, e[1] - .050))
    KR = np.unique(np.concatenate([KS, KT, np.arange(SE_DOWN - 5, SE_DOWN + 5, .1), np.arange(SE_RISE, SE_RISE + 8, .1), KBK]))
    A.drive(lv, "ry", "cam", release, KR)
    A.turn(lv, (0, 1, 0))
    A.screw("RE_ReleasingLeverPin", .1875, .62, (p[0], yb[0] - .005, p[1]), (0, 1, 0), "fil", into="FR_FacePlate", parent="FR_FacePlate", hh=.10, hd=.30)
    A.touch(lv.name, "RE_TransferFinger", "鉤擋住滑座凸起、回位時被推開", .05)
    q = (e[0] - 2.44, e[1])
    # 掛耳由面板架頂緣伸下來：鉤在 X-Y 面內，耳只能從上方接
    A.fuse("FR_FacePlate", g.box(q[0] - .07, q[0] + .07, ye - .045, ye + .045, q[1] - .050, q[1] + .37), g.box(q[0] - .07, q[0] + .07, ye - .045, FY0 + .30, q[1] + .26, q[1] + .37), g.box(q[0] - .07, q[0] + .07, FY0 + .02, FY0 + .30, q[1], q[1] + .37))
    A.cut("FR_FacePlate", g.hole((q[0], ye - .3, q[1]), (q[0], ye + .06, q[1]), .032), g.box(q[0] - .032, q[0] + .032, ye - .3, ye + .06, q[1] - .2, q[1]),        # 開口朝下
          *[g.hole((q[0] + .075, ye, q[1] - s), (e[0] + .1, ye, e[1] - s), .29) for s in (0, .10)],          # 彈簧與它往下脫鉤時的淨空
          g.box(q[0] - .2, q[0] + .1, FY0 - .02, FY0 + .06, q[1] - .26, q[1] + .255))
    A.route(A.spring("RE_ReleasingSpring", lv, (e[0], ye, e[1]), "FR_FacePlate", (q[0], ye, q[1]), .409, .028, 12, {"cam": KR}), [(0, 0, -.085), (0, -1, 0)])


# ── 第二升降臂 ───────────────────────────────────────────────
XSE = sum(P.LANE_SE) / 2
PIN_TOP, PIN_LOW = .25, .125                          # 長桿端銷；鉸銷 111（G-70 1/8 × 2 13/32）


def _se_point(u, v=0.0):
    """長桿上位姿態中，沿支點 → 端銷方向 u×臂長、往後偏 v 的點 (Y, Z)。"""
    a, b = np.array(SE.PIVOT), np.array(SE.TOP)
    e = (b - a) / SE.R
    return tuple(a + e * u * SE.R + np.array((e[1], -e[0])) * v)


def lever_path():
    """長桿中心線：由支點往後彎、繞過拱架上梁後方，最後近乎水平地從後面接到連桿端銷。"""
    hy, hz = SE.TOP
    path = [SE.PIVOT, _se_point(.168, 6.19), _se_point(.388, 6.64), _se_point(.755, 2.9), (hy + 2.0, hz - .9), (hy, hz)]
    # 轉彎是大圓弧（EP31 Fig. 6 右側）；半徑都在 fillet_path 的上限（鄰段長 .49 倍）以內，不會被縮小
    return g.fillet_path([(XSE, *q) for q in path], [0, 8.0, 16.0, 16.0, 2.4, 0])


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
    w = np.interp(np.linspace(0, 1, 41), [0, .3, .6, 1], [2.3, 2.0, 1.6, .60])              # g.thick 的寬度表是沿弧長等分
    lv = add("RE_SELever", [g.ex("x", g.thick([q[1:] for q in pts], list(w)), XSE - .40, XSE + .40), g.cyl((x0 + .05, py, pz), (2.50, py, pz), 1.02), g.cyl((2.4, py, pz), (3.50, py, pz), .76),
                            g.cyl((x0 + .01, hy, hz), (x1 - .01, hy, hz), .30)],
             (XSE, py, pz), parent=sh, cast=dict(fillet=.20, round_=.08, voxel=.10))
    A.cut(lv, g.hole((x0 - 1, py, pz), (5, py, pz), r), g.hole((x0 - 1, hy, hz), (x1 + 1, hy, hz), PIN_TOP / 2 + .002))
    # 凸輪桿 B-307：長套管（C51-2 p.272 圖），右端的耳以螺栓和壓簧接長桿（緩衝），左端的尾臂接起動彈簧
    ry, rz = SE.roll(0)
    c0, c1 = P.CAM_X[6]
    xm = (c0 + .10, c1 - .10)
    xa = c1 + .06
    lug = np.array((py + 1.55, pz + .35))
    cl = add("RE_SECamLever", [g.ex("x", g.hull_circles([(py, pz, .95), (ry, rz, .62)]), xa, xa + .75), g.cyl((xa, py, pz), (x0 - .02, py, pz), 1.0),
                               g.cyl((P.CAM_X[5][0] - .3, py, pz), (xa + .1, py, pz), .88), g.cyl((-12.56, py, pz), (P.CAM_X[5][0] - .2, py, pz), .95),      # 凸輪 5、6 最大半徑處要細一點
                               g.ex("x", g.hull_circles([(py, pz, .8), (*lug, .48)]), -.35, .25)],
             (sum(xm) / 2, py, pz), parent=sh, cast=dict(fillet=.20, round_=.08, voxel=.09))
    A.cut(cl, g.hole((-13, py, pz), (x0 + 1, py, pz), r))
    A.fuse(lv, g.ex("x", g.hull_circles([(py, pz, .8), (lug[0] + .25, lug[1] - 1.85, .42)]), x0 + .05, x0 + .75))
    # 緩衝螺栓沿切線（Z 向）：凸輪桿耳在上、長桿耳在下，壓簧在下耳下方
    pn = A.pin("RE_SECamRollPin", .5, (xm[0], ry, rz), (xa + .75, ry, rz), through=[cl], parent=cl)
    ro = add("RE_SECamRoll", g.cyl((xm[0] - .02, ry, rz), (xm[1] + .02, ry, rz), SE.ROLL_R, 64, ch=.04, bore=.253), (sum(xm) / 2, ry, rz), parent=pn)
    A.drive(ro, "rx", "cam", lambda t: K.spin(6, t), np.arange(0, 361, 1.0))
    A.turn(ro, (1, 0, 0))
    A.cam(6, "DR_Cam06SecondElevator", ro, SE.ROLL_R)
    A.touch("RE_SECamRoll", "DR_Cam06SecondElevator", "第二升降滾子貼著凸輪 6", .05)
    xb = x0 + .05                                         # 兩耳在 X 方向錯開，螺栓裝在共同伸出的舌上
    by = lug[0] + .20
    # 螺栓在長桿左側（EP31 Fig. 3 #3）：頭與壓簧在凸輪桿的耳上面，螺帽在長桿的耳下面、朝後露出來
    bx = .28
    A.fuse(cl, g.box(-.35, .68, by - .40, by + .42, lug[1] - .22, lug[1] + .22))
    A.cut(lv, g.box(-.5, .74, py + .9, by + .6, lug[1] - .30, lug[1] + 2.2))
    A.cut(cl, g.box(xb - .06, xb + 1, py - 2, py + .8, pz - 3, pz + 3))
    A.cut(lv, g.box(-.5, xb - .001, py - 2, py + 3, lug[1] - 1.48, pz + 3))                # 到螺帽耳的上緣為止
    A.fuse(lv, g.box(bx - .42, xb + .70, by - .42, by + .42, lug[1] - 1.96, lug[1] - 1.52))
    bolt = add("RE_SEBolt", g.union(g.cyl((bx, by, lug[1] - 2.52), (bx, by, lug[1] + 1.62), .25, 28, ch=.04), g.ex("z", g.circle(bx, by, .4375, 6), lug[1] + 1.595, lug[1] + 1.91)), (bx, by, lug[1]), parent=cl, bevel=0)
    for nm, z, h in (("RE_SEBoltNut", lug[1] - 1.963, .375), ("RE_SEBoltCheckNut", lug[1] - 2.340, .10)):
        add(nm, g.nut_ring((bx, by, z), (0, 0, -1), .25, h, .4375), (bx, by, z), parent=bolt, bevel=0, minus=[g.hole((bx, by, z - 1), (bx, by, z + 1), .2515)])
    A.cut(cl, g.hole((bx, by, lug[1] - 1), (bx, by, lug[1] + 1), .252), g.cyl((bx, by, lug[1] + .221), (bx, by, lug[1] + 2.2), .54, 40))     # 壓簧的銑平座面
    A.cut(lv, g.hole((bx, by, lug[1] - 3), (bx, by, lug[1] - 1), .262), g.hole((bx, by, lug[1] - 1.50), (bx, by, lug[1] + 2.2), .58), g.hole((bx, by, lug[1] - 4), (bx, by, lug[1] - 1.9605), .58))
    A.spring("RE_SECushionSpring", cl, (bx, by, lug[1] + .225), bolt, (bx, by, lug[1] + 1.59), .875, .1875, 5, {}, ends="closed")
    _start_spring(A, cl)


# 起動彈簧：左支架上的座中心（Y, Z）、螺栓中心 X、凸輪桿尾臂的半徑與上位方向角。
# 實機左側照看得到彈簧座在左支架內側約 (−14, 13.5, 21.7)、往後上方斜；X 讓開凸輪 2 左面
START = dict(seat=(14.0, 21.9), x=-14.25, r=2.9, at=268.0, cap=1.07, bolt=14.92)       # 螺栓長 14 1/4、連帽約 15.5：C51-2 p.272 圖以 B-238 自由長 13 為比例尺


def _start_eye(s):
    """長臂轉 s 度時，尾臂端鉸接眼的 (Y, Z)。"""
    return np.array(K.rot((SE.PIVOT[0] + START["r"], SE.PIVOT[1]), START["at"] + s, SE.PIVOT))


def start_cap(s):
    """長臂轉 s 度時，螺栓帽相對凸輪桿的轉角：螺栓永遠指向左支架的座。"""
    ang = lambda q: math.degrees(math.atan2(*(np.array(START["seat"]) - _start_eye(q))[::-1]))
    return ang(s) - ang(0.0) - s


def _start_spring(A, cl):
    """第二升降起動彈簧（EP31 正文、Fig. 3 #4；C51-2 pp.272–273）：螺栓下端穿過左支架的孔，上端的帽以 B-19 鉸接在凸輪桿左端的尾臂；
    壓簧套在螺栓上、下端坐在支架，推著尾臂幫助長臂離開上位，回升時緩衝。"""
    add, br, x = A.add, "FR_CamBracketL", START["x"]
    seat = np.array(START["seat"])
    eye = _start_eye
    e0 = eye(0.0)
    v = (seat - e0) / np.linalg.norm(seat - e0)
    pt = lambda d: np.array((x, *(e0 + d * v)))           # 沿螺栓，由帽眼量起
    L0 = float(np.linalg.norm(seat - e0))
    xt = x + .48                                          # 尾臂端面：在帽筒右緣之外，拆下 B-19 後帽才能沿螺栓往上提
    A.fuse(cl, g.cyl((xt, *e0), (-11.85, *e0), .50, 40), g.ex("x", g.hull_circles([(*SE.PIVOT, .93), (*e0, .50)]), -12.52, -11.85))
    A.cut(cl, g.hole((-13, *SE.PIVOT), (-11, *SE.PIVOT), P.SHAFT_D["se"] / 2 + .002), g.cyl(pt(.6), pt(-.7), .535, 40))              # 彈簧往上抽時的淨空
    cap = add("RE_SEStartBoltCap", g.union(g.ex("x", g.hull_circles([(*e0, .50), (*(e0 + .72 * v), .40)]), x - .25, x + .25), g.ex("x", g.circle(*e0, .50, 40), x - .25, xt - .022), g.cyl(pt(.62), pt(START["cap"]), .46, 48)), (x, *e0), parent=cl, bevel=0)
    A.cut(cap, g.hole((x - 1, *e0), (x + 1, *e0), .3145), g.hole(pt(.66), pt(START["cap"] + 1), .252), g.cyl(pt(START["cap"]), pt(START["cap"] + .5), .8, 40))
    A.drive(cap, "rx", "cam", lambda t: start_cap(SE.lever(t)), KS)
    A.turn(cap, (1, 0, 0))
    bolt = add("RE_SEStartBolt", g.cyl(pt(.67), pt(START["bolt"]), .25, 32, ch=.04), pt(.67), parent=cap, bevel=0)
    A.route(cap, [(0, *(-v * .45)), (-1, 0, 0)])          # 先沿螺栓往上脫離螺栓端，再往左拿開；之後彈簧與螺栓沿軸向往上抽
    A.out(bolt, (0, *-v))
    A.pin("RE_SEStartBoltPin", .1875, pt(.86) - (.59, 0, 0), pt(.86) + (.59, 0, 0), through=[cap, bolt], parent=cap, fit=.0005)
    s = A.screw("RE_SEStartBoltScrew", .5, 1.03, (x - .255, *e0), (1, 0, 0), "fil", into=cl, parent=cl, hh=.30, hd=.92)
    A.fuse(s, g.cyl((x - .256, *e0), (xt - .002, *e0), .3125, 40))
    # 支架：座耳、螺栓孔（容許螺栓隨尾臂擺動）、後腿凸緣上的彈簧淨空；座耳旁留出大螺栓往上抽的空間
    from .m11_base import BRK_BOLTS
    A.fuse(br, g.cyl(pt(L0 + .72), pt(L0), .58, 40), g.cyl(pt(L0 + .72) - (.5, 0, 0), pt(L0) - (.5, 0, 0), .40, 32))
    A.cut(br, g.cyl(pt(L0), pt(START["cap"]), .62, 40), *[g.cyl(pt(L0 - .25), (x, *eye(q)), .60, 40) for q in np.linspace(.25, 1, 4) * SE.SWING],g.hole(pt(L0 - .5), pt(L0 + 1.5), .33), g.cyl(pt(L0 + .72), pt(START["bolt"] + .30), .42, 32),              # 止於底腳底面以上：再長會擦過 Z 18.80 的接合面
          g.cyl((*BRK_BOLTS[1], 20.25), (*BRK_BOLTS[1], 23.6), .70, 40), g.cyl(pt(-1.2), pt(-6.0), .56, 40))                           # 彈簧往上抽時擦過軸承座
    A.out(A.spring("RE_SEStartSpring", cap, pt(START["cap"] + .002), br, pt(L0 - .005), .856, .175, 47, {"cam": KS}, ends="closed"), (0, *-v))
    A.touch("RE_SEStartSpring", br, "起動彈簧下端坐在左支架的座面，隨螺栓微微傾斜", .10)


# ── 第二升降末端：連桿 26、板 28、齒條 29、掣子 107 ──────────
LEG = ((.24, .64), (1.99, 2.37))                      # 連桿兩側板的 X
TAIL = (.30, -.70)                                    # 連桿後段 71：相對長桿端銷（上位）
TAIL_R = .09
# 掣子 107 在齒條右端面，樞軸在字模行後面：移轉時間隔楔 pawl 53 要從齒條右端上方 1.70 以上走過，所以柱與柱塞都放在 y .4 以後
SP107 = (.46, 1.79)                                   # 掣子樞軸（局部 y、z）
SP_STROKE, SP_TAIL = .068, .24                        # 柱塞行程；掣子尾端在樞軸下方多遠


def plunge(y, z):
    """齒條離坐定位置 (y, z) 時，柱塞 113 被後方固定面推進多少。"""
    return max(0.0, SP_STROKE + y) if abs(y) < .5 and abs(z) < .4 else 0.0


def stop_pawl(y, z):
    """掣子 107 的擺角：柱塞把尾端推向前，擋字模的下端往前上方抬起，離開字模行。"""
    return -math.degrees(math.asin(plunge(y, z) / SP_TAIL))


@lru_cache(None)
def _seat_ramp():
    """上導座斜面：連桿後段 71 入座前（長臂最後 SEAT 度）走過的下包絡線（局部 y、z）。"""
    p = []
    for x in np.linspace(SE.SEAT, 0, 40):
        q = K.rot(SE.TOP, x, SE.PIVOT)
        p.append(np.array(q) + K.rot(TAIL, x + SE.at(x)[1]) - (P.Y_DIST, P.Z_BOX))
    out = []
    for i in range(len(p)):
        d = p[min(i + 1, len(p) - 1)] - p[max(i - 1, 0)]
        d = d / np.linalg.norm(d)
        out.append(tuple(p[i] + np.array((d[1], -d[0])) * (TAIL_R + .001)))
    return out


def _second_bar(A):
    add = A.add
    hy, hz = P.Y_DIST, P.Z_BOX
    o = (0, hy, hz)
    a, b = P.X_SE_BAR
    pn, tp = np.array(SE.PIN), np.array(SE.TOP)
    # 板 28（G-136）：平放在通道兩側板頂上；兩個朝後的 U 形槽給連桿腳，前緣缺口給下導座
    z0, z1 = 1.487, 1.722
    nt = (.85, .85 + 15 / 16)
    X0, X1 = a + .94, 3.60
    out = [(X0, -.60), (nt[0], -.60), (nt[0], -.392), (nt[1], -.392), (nt[1], -.60), (X1, -.60), (X1, .52), (2.42, .52), (2.42, -.26), (1.94, -.26), (1.94, .52), (.69, .52), (.69, -.26), (.19, -.26), (.19, .52), (X0, .52)]
    pl = add("RE_SEBarPlate", g.ex("z", out, z0, z1).move(*o), (XSE, *SE.PIN), parent=None, bevel=.008)
    A.cut(pl, g.ex("x", [(-.62, z1 - .10), (-.50, z1 + .02), (-.62, z1 + .02)], X0 - .1, X1 + .1).move(*o))       # 前緣倒斜
    for ch, k in (("y", 0), ("z", 1)):
        A.drive(pl, ch, "cam", lambda t, k=k: SE.bar(t)[k], KS)
    # 齒條 29（G-1821）：左端是全高塊；兩個耳穿過板 28，由前緣的螺絲 BB-138 鎖住
    ears = ((-.50, -.02), (2.72, 3.20))
    ba = add("RE_SEBar", g.union(_rail_bar(a, b, z0 - .001, .12), g.box(a, X0 - .004, -.20, .20, 1.33, 1.78), *[g.box(q0, q1, -.17, .17, 1.45, z1 - .03) for q0, q1 in ears]).move(*o), (XSE, hy, hz + 1), parent=pl, bevel=0)
    for q0, q1 in ears:
        A.cut(pl, g.box(q0 - .003, q1 + .003, -.173, .173, 1.4, z1 - .028).move(*o))
        A.screw("RE_SEBarScrew", .164, .50, ((q0 + q1) / 2, hy - .60, hz + 1.60), (0, 1, 0), "flat", through=[pl], into=ba, parent=pl, hd=.20)
    # 連桿 26（G-1269）：兩側板、前面斜板（有矩形開口）、後段的止動銷 B-13 與入座凸塊 71
    e = (tp - pn) / SE.L
    m = np.array((-e[1], e[0]))                           # 斜板前方
    w = lambda u, v=0.0: tuple(pn + e * u + m * v)
    stop = tp + (.625, .525)
    prof = [g.hull_circles([(*pn, .11), (*w(.45), .15)]), g.hull_circles([(*w(.45), .15), (*w(1.3), .22), (*tp, .26)]), g.hull_circles([(*tp, .22), (*stop, .17)])]
    s = [g.ex("x", q, *x) for q in prof for x in LEG]
    pq = lambda u0, u1, v0, v1: g.ccw([w(u0, v0), w(u1, v0), w(u1, v1), w(u0, v1)])
    s += [g.ex("x", pq(.42, .72, .0, .15), LEG[0][0], LEG[1][1]), g.ex("x", pq(1.62, 1.88, .02, .17), LEG[0][0], LEG[1][1])]
    tail = tp + TAIL
    s.append(g.ex("x", g.hull_circles([(*tail, TAIL_R), (*w(1.5), .12)]), LEG[1][0], LEG[1][1] + .34))
    lk = add("RE_SEBarLink", g.union(*s), (XSE, *SE.TOP), parent="RE_SELever", bevel=0)
    A.cut(lk, g.hole((-1, *SE.TOP), (4, *SE.TOP), PIN_TOP / 2 + .002), g.hole((-1, *SE.PIN), (4, *SE.PIN), PIN_LOW / 2 + .001), g.cyl((LEG[0][0] - .1, *stop), (4, *stop), .126, 24))
    A.drive(lk, "rx", "cam", SE.link, KS)
    A.turn(lk, (1, 0, 0))
    A.joint(lk, "RE_SELever", (XSE, *SE.TOP), "連桿 26 × 長桿 25（銷 G-2053）")
    A.joint(lk, pl, (XSE, *SE.PIN), "連桿 26 × 板 28（鉸銷 111）")
    A.cut(pl, g.hole((X0 - .1, *SE.PIN), (.09, *SE.PIN), PIN_LOW / 2 + .001))              # 銷由左端插入
    A.pin("RE_SEHingePin", PIN_LOW, (.08, *SE.PIN), (.08 + 2.406, *SE.PIN), through=[pl], parent=pl, fit=.001)
    A.pin("RE_SELinkPin", PIN_TOP, (LEG[0][0] - .02, *SE.TOP), (LEG[1][1] + .02, *SE.TOP), parent="RE_SELever")
    A.pin("RE_SELinkStopPin", .25, (LEG[0][0] - .06, *stop), (LEG[0][0] - .06 + 2.375, *stop), parent=lk)
    A.touch("RE_SELinkStopPin", "RE_SELever", "止動銷 B-13 靠在長桿上", .05)
    # 彈簧 27（G-183）：連桿左側板的耳 → 鎖在長桿側面的螺紋鉤 G-139（C51-2 pp.272–273），把連桿往後拉到止動銷碰到長桿。
    # 彈簧的端圈在 X 與彈簧軸所在的面內；連桿的耳是垂直於 X 的薄片，開口朝前下方；螺紋鉤彎在垂直於 X 的面內
    pts = np.array(lever_path())
    d = np.concatenate([[0], np.cumsum(np.linalg.norm(np.diff(pts, axis=0), axis=1))])
    on = lambda s: np.array([np.interp(d[-1] - s, d, pts[:, k]) for k in range(3)])[1:]
    q0, qa = on(5.6), stop + (-.02, .03)
    xq = LEG[0][0] - .27
    sd = (q0 - qa) / np.linalg.norm(q0 - qa)              # 沿彈簧往長桿；sn 垂直於它、朝後上方
    sn = np.array((-sd[1], sd[0]))
    at = lambda p, a, b: tuple(p + sd * a + sn * b)
    A.fuse(lk, g.cyl((xq - .04, *tp), (LEG[0][0] + .02, *tp), .20, 28),
           *[g.ex("x", g.hull_circles(q), xq - .04, xq + .04) for q in ([(*tp, .20), (*at(qa, -.17, -.30), .06)], [(*at(qa, -.17, -.30), .06), (*at(qa, -.10, 0), .05)],
                                                                        [(*at(qa, -.10, 0), .05), (*at(qa, 0, .055), .055)], [(*at(qa, 0, .055), .055), (*at(qa, .075, -.03), .025)])])
    slot = [at(qa, a, b) for a, b in ((-.055, 0), (-.055, -.37), (.055, -.37), (.055, 0))]
    A.cut(lk, g.hole((xq - 1, *qa), (xq + .1, *qa), .055), g.ex("x", g.ccw(slot), xq - .1, xq + .1))
    # 螺紋鉤 G-139：鉤彎托住彈簧端圈，桿身沿彈簧軸鎖進長桿側面的凸台
    lug, rj, rw = at(q0, .50, 0), .07, .04
    A.fuse("RE_SELever", g.cyl((xq - .13, *lug), (XSE - .2, *lug), .16, 28))
    c = rj - rw - .0225 - .002
    J = [(.72, 0), (.24, 0), (.12, rj), (c, rj)] + [(c - rj * math.sin(q), rj * math.cos(q)) for q in np.radians(np.arange(15, 161, 14.5))]
    hk = add("RE_SELinkSpringHook", g.rod([(xq, *at(q0, a, b)) for a, b in J], rw), (xq, *q0), parent="RE_SELever", bevel=0)
    A.cut("RE_SELever", g.hole((xq, *at(q0, .2, 0)), (xq, *at(q0, .8, 0)), rw + .0005))
    A.out(hk, (0, *-sd))
    sp = A.spring("RE_SELinkSpring", lk, (xq, *qa), hk, (xq, *q0), .330, .045, 66, {"cam": KS})
    A.route(sp, [(0, *(sd * .022)), (0, *(sn * -.32)), (-1, 0, 0)])       # 先離開鉤底（.020–.024 之間兩端都不擦），往前下方退出兩端的開口，再往左拿開
    A.touch(sp.name, hk.name, "彈簧端圈掛在螺紋鉤上", .05)
    # 掣子 107（G-77）：裝在齒條右端的柱 108（G-79）、銷 109（E-175）；齒條坐進分類箱時由柱塞 113（G-132）頂開
    xp, xg = b + .018, b - .06                            # 掣子左面；柱塞中心
    sy, sz = SP107
    zp = sz - SP_TAIL
    po = add("RE_SEPawlStud", g.union(g.box(X1 - .30, b + .012, .40, .518, z1 + .0004, 1.86), g.box(X1 + .001, b + .012, .40, .518, 1.49, 1.86)).move(*o), ((X1 + b) / 2, hy + .46, hz + 1.8), parent=pl, bevel=0)
    A.pin("RE_SEPawlPin", .0625, (xp - .33, hy + sy, hz + sz), (xp - .33 + .4375, hy + sy, hz + sz), through=[po], parent=po, fit=.001)
    # 由樞軸往下、往前跨過齒條右端再往下擋住字模；尾端的小腳往左伸到柱塞前面
    sp = add("RE_SEStopPawl", g.union(*[g.ex("x", q, xp, xp + .06) for q in (g.hull_circles([(sy, sz, .055), (sy, 1.585, .055)]), [(-.07, 1.53), (sy, 1.53), (sy, 1.66), (-.07, 1.66)], [(-.07, 1.14), (.07, 1.14), (.07, 1.60), (-.07, 1.60)])],
                                      g.box(xg - .05, xp + .03, .30, .383, 1.51, 1.62)).move(*o), (xp + .03, hy + sy, hz + sz), parent=pl, bevel=0)
    A.cut(sp, g.hole((xp - 1, hy + sy, hz + sz), (xp + 1, hy + sy, hz + sz), .0325))
    st = lambda fn: (lambda t: fn(*SE.bar(t)))
    KP = np.unique(np.concatenate([KS, np.arange(SE_GO - 3.5, SE_GO + 4, .1), np.arange(SE_END - 10, SE_END, .1)]))
    A.drive(sp, "rx", "cam", st(stop_pawl), KP)
    A.turn(sp, (1, 0, 0))
    ye = .595                                             # 柱塞後端（未推進時）：第二升降臂帶齒條上升時要留在導軌 76（y .612 起）前面
    pg = add("RE_SEPawlPlunger", g.cyl((xg, .385, zp), (xg, ye, zp), .035, 20, ch=.01).move(*o), (xg, hy + .48, hz + zp), parent=pl, bevel=0)
    A.cut(po, g.hole((xg, hy, hz + zp), (xg, hy + 1, hz + zp), .037))
    A.drive(pg, "y", "cam", st(lambda y, z: -plunge(y, z)), KP)
    # 回復彈簧 112（G-78）：板 28 右端的小座頂著，套在掣子小腳前面的銷 G-190 上，把尾端往後推
    A.fuse(pl, g.box(X1 - .01, b, -.40, -.30, 1.49, 1.66).move(*o))
    # 掣子會轉 16.5 度：小腳前面加一段凸台把銷包住，銷只露 .05；彈簧端離凸台 .03，凸台歪斜時才不咬進端圈（.061 × sin 16.5° ＝ .017）
    A.fuse(sp, g.cyl((xg, hy + .15, hz + zp), (xg, hy + .32, hz + zp), .070, 24))
    A.pin("RE_SEPawlSpringPin", .0625, (xg, hy + .38, hz + zp), (xg, hy + .38 - .28125, hz + zp), through=[sp], parent=sp, fit=.0005)
    A.spring("RE_SEPawlSpring", pl, (xg, hy - .284, hz + zp), sp, (xg, hy + .120, hz + zp), .108, .014, 14, {"cam": KP}, ends="closed")
    A.touch(pg.name, sp.name, "柱塞頂著掣子尾端", .06)
    A.touch(pg.name, "RE_SEUpperGuide", "齒條坐定時上導座把柱塞頂進去", .05)
    # 壓下釋放桿的螺絲 24：齒條左端塊往後、往上的支臂
    xr = RL[0] + RL_X - .03
    yb = FY0 - .125 - YL
    zt = RL[1] - ZT + .10 - RL_X * math.sin(math.radians(RL_UP)) + .005
    A.fuse(ba, *[q.move(*o) for q in (g.box(a, a + .32, .15, yb + .085, 1.50, 1.74), g.box(a, a + .32, yb - .115, yb + .085, 1.50, zt + .36), g.box(xr - .22, a + .32, yb - .115, yb + .085, zt + .22, zt + .36), g.cyl((xr, yb, zt + .22), (xr, yb, zt + .36), .22, 28))])
    # 螺絲 24 與螺帽 B-237（C51-2 p.273）：由上面鎖進支臂，轉它調下端高度
    # 目錄 G-910 長 1 3/4，這裡放不下：齒條板升到約 213.5° 時由推桿導軌 DI_ShifterGuide 下面經過，下端以上最多 .72；
    # 接觸點也不能降低，移轉手指的橋（BRIDGE）在釋放桿下面走
    A.screw("RE_ReleasingAdjustScrew", .25, .62, (xr, hy + yb, hz + zt + .62), (0, 0, -1), "fil", into=ba, parent=ba, hh=.08, hd=.375)
    A.add("RE_ReleasingAdjustNut", g.cut(g.nut_ring((xr, hy + yb, hz + zt + .361), (0, 0, 1), .13, .25, .25), g.hole((xr, hy + yb, hz + zt), (xr, hy + yb, hz + zt + 2), .126)), (xr, hy + yb, hz + zt + .45), parent=ba, bevel=0)
    A.touch("RE_ReleasingAdjustScrew", "RE_ReleasingLever", "第二升降坐到底時螺絲壓下釋放桿", .05)
    # 下導座 35：裝在移轉通道前板頂上，舌片進板 28 前緣的缺口
    # EP31 Fig. 5：導座 D-1587 是一支寬約 .92 的直片，頂在通道前板上緣以上約 .4，前面一支螺絲 D-5247；
    # 它鎖在橫的延伸板 D-3147 上（寬 5.9、高 1.6），延伸板以兩支大頭螺絲鎖在前板，可以上下調
    zg = ZT + 1.98
    ad = add("RE_SEAdjustPlate", g.ex("y", g.fillet([(XC0 + .62, ZT + .30), (XC0 + 5.90, ZT + .30), (XC0 + 5.90, ZT + 1.86), (XC0 + .62, ZT + 1.86)], .08), YL - .92, YL - .802), (XSE, YL - .86, ZT + .9), parent="RE_ChannelFront", bevel=0)
    # 正面凹下 .04，四周留 .22 的邊，兩支螺絲處是凸台（同圖）
    dish = g.ex("y", g.rrect(XC0 + .84, ZT + .52, XC0 + 5.68, ZT + 1.64, .15), YL - 1, YL - .88)
    A.cut(ad, g.cut(dish, *[g.cyl((x, YL - 2, ZT + .70), (x, YL, ZT + .70), .36, 40) for x in (XC0 + .98, XC0 + 5.50)], g.box(nt[0] - .1, nt[1] + .1, YL - 2, YL, ZT, ZT + 3)))
    for x in (XC0 + .98, XC0 + 5.50):                     # D-3146 1/4-24×1/2，頭下的大套圈是 D-3145
        w = add("RE_SEAdjustPlateBushing", g.cyl((x, YL - .921, ZT + .70), (x, YL - .981, ZT + .70), .27, 32, bore=.129), (x, YL - .95, ZT + .70), parent=ad, bevel=0)
        A.screw("RE_SEAdjustPlateScrew", .25, .50, (x, YL - .982, ZT + .70), (0, 1, 0), "fil", through=[w, ad], into="RE_ChannelFront", parent=ad, hh=.12, hd=.42)
    n0, n1 = nt[0] + .012, nt[1] - .012
    A.cut(ad, g.box(n0 - .012, n1 + .012, YL - 1, YL - .7, ZT + 1.47, ZT + 3))         # 導座往後伸的舌片由上緣的缺口通過
    lg = add("RE_SELowerGuide", g.union(g.box(n0, n1, YL - 1.08, YL - .921, ZT + .45, zg), g.box(n0, n1, YL - 1.08, YL - .50, ZT + 1.482, zg),
                                        g.ex("x", [(YL - .51, ZT + 1.482), (YL - .402, ZT + 1.482), (YL - .402, ZT + 1.80), (YL - .47, zg), (YL - .51, zg)], n0, n1)),
             (XSE, YL - .6, ZT + 1.7), parent=ad, bevel=0)
    A.screw("RE_SELowerGuideScrew", .25, .625, (sum(nt) / 2, YL - 1.08, ZT + .74), (0, 1, 0), "fil", through=[lg, ad], into="RE_ChannelFront", parent=lg, hh=.14, hd=.38)
    # 上導座 G-1354：鎖在分類箱托架左耳；斜面在連桿後段 71 下方，最後幾度把連桿推回入座角
    rp = [q for q in _seat_ramp() if q[0] > -1.05]        # 斜面只做後段；更前面的部分會擋住還在路上的板 28
    rp = [*rp, (rp[-1][0] + .16, rp[-1][1] + .02), (rp[-1][0] + .16, 2.25), (.80, 2.25), *[(q[0] + .06, q[1] - .20) for q in rp[::-1] if q[0] < .5]]
    c = LEG[1][1] + .06
    yw = ye - SP_STROKE + .001                            # 頂柱塞的固定面
    ug = add("RE_SEUpperGuide", g.union(g.box(2.80, 3.915, .82, 1.60, 2.20, 2.60), g.ex("x", g.ccw(rp), c, c + .26),
                                        g.box(c, 3.0, 1.0, 1.60, 2.20, 2.60), g.box(xg - .12, xg + .12, yw, .84, zp - .06, 2.60)).move(*o), (3.5, hy + 1.2, hz + 2.4), parent="DI_BracketL")
    A.touch(ug.name, lk.name, "斜面把連桿後段推回入座角", .05)
    for y in (1.05, 1.40):
        A.screw("RE_SEUpperGuideScrew", .19, 1.1,(3.02, hy + y, hz + 2.42), (1, 0, 0), "fil", through=[ug], into="DI_BracketL", parent=ug, hh=.1, hd=.28, seat=.10)


# ── 第二升降安全 pawl（凸輪 10 外緣的小凸輪片推開） ──────────
AX = P.CAM_AXIS
SP = (SE.PIVOT[0] - 1.89, SE.PIVOT[1] + 1.80)         # 搖桿支點 (Y, Z)
SP_NR = .14
_n = np.array((SP[0] - .33, SP[1] - 3.00)) - AX
SP_NOSE = tuple(AX + _n * ((7.875 + SP_NR + .012) / float(np.linalg.norm(_n))))      # 跟隨凸輪片的圓鼻中心：平時離凸輪 10 輻板外緣一點點
SP_OPEN = 8.6                                         # 推開角：凸輪片外半徑留在驅動軸表面（8.33）以內
SP_X = (2.05, 2.45)
SN_X = (1.35, 1.72)                                   # 圓鼻的 X：在凸輪 10 外帶左邊、輻板外緣上方
_f_sp = K.T("safety_pawl_se")


def f_sp(t):
    """凸輪片推開的比例。長臂回程（約 301–320 度）把 pawl 頂開的那一段不是凸輪推的，由 safety_pawl() 的接觸幾何決定。"""
    return _f_sp(t) if t < SE_RISE else 0.0


def _tooth(t, a=None):
    """長桿轂上凸起的輪廓 (Y, Z)；前緣（往前下方轉的那一側）陡、後緣斜。"""
    a = SE.lever(t) if a is None else a
    # 長臂在上位時，前緣離鉤約 .04；頂面夠窄，下降時在 pawl 放回（222 度起）之前就完全通過
    return _hub_yz(a, [(.95, 79.6), (1.42, 78.6), (1.42, 72.6), (1.02, 58.0), (.80, 66.0)])


def _hub_yz(a, pts):
    """長桿轂的極座標（半徑、方位角）→ 世界 (Y, Z)；a 為長桿轉角。"""
    p, q = SE.PIVOT
    return [(p + r * math.cos(math.radians(w + a)), q + r * math.sin(math.radians(w + a))) for r, w in pts]


TIP = [(SP[0] + 1.58, SP[1] + .30), (SP[0] + 1.58, SP[1] - .56), (SP[0] + 2.00, SP[1] - .56), (SP[0] + 2.16, SP[1] - .36), (SP[0] + 2.10, SP[1] + .30)]


@lru_cache(None)
def safety_pawl(t):
    """搖桿轉角（正＝鉤抬起）：凸輪片推開，或長臂回程時被凸起的斜面推開。"""
    a = SP_OPEN * f_sp(t)
    return max(a, -_clear([TIP], np.array(SP), [_tooth(t)], -1, top=16.0))


def _safety(A):
    x0, x1 = SP_X
    # 凸起先鑄得大一點，前面與頂面再加工到 _tooth() 的輪廓（鑄造圓角會吃掉尖角，鉤就碰不到）
    A.fuse("RE_SELever", g.ex("x", _hub_yz(0.0, [(.80, 85.0), (1.52, 83.0), (1.52, 69.0), (1.06, 52.0), (.80, 60.0)]), x0 - .06, x1 + .06))
    A.cut("RE_SELever", *[g.ex("x", g.ccw(_hub_yz(0.0, q)), x0 - .2, x1 + .2) for q in
                          ([(1.03, 79.43), (1.42, 78.6), (1.9, 77.58), (1.9, 112.0), (1.03, 112.0), (1.08, 96.0)],
                           [(1.42, 79.5), (1.42, 72.6), (1.03, 58.36), (1.06, 45.0), (1.9, 45.0), (1.9, 79.5)])])
    # 下臂往後拱，讓凸輪片的凸起通過；最後沿凸輪徑向接到圓鼻
    e = np.array(SP_NOSE) - AX
    e /= np.linalg.norm(e)
    bow = tuple(np.array(SP_NOSE) + e * .80)
    # 凸輪 10 外帶（半徑 8.10）的左面在 X 1.75：臂在帶外往左錯開，圓鼻由帶的左邊伸到輻板外緣
    jog = tuple(np.array(SP_NOSE) + e * .52)
    body = [g.ex("x", g.thick([SP, (SP[0] + .20, SP[1] - 1.6), bow, jog], [.56, .32, .28, .25], 0), x0, x1), g.ex("x", TIP, x0, x1),
            g.cyl((SN_X[0] + .001, *jog), (x1 - .001, *jog), .135), g.ex("x", g.thick([jog, SP_NOSE], [.25, .26], 0), SN_X[0] + .002, SN_X[1] - .002),
            g.ex("x", g.thick([SP, (SP[0] + 1.0, SP[1] + .30), (SP[0] + 1.84, SP[1] + .16)], [.56, .40, .34], 0), x0, x1),
            g.cyl((x0, *SP), (x1, *SP), .36), g.cyl((SN_X[0], *SP_NOSE), (SN_X[1], *SP_NOSE), SP_NR)]
    pw = A.add("RE_SESafetyPawl", g.union(*body), ((x0 + x1) / 2, *SP), parent="FR_CamBracketR", bevel=0)
    A.cut(pw, g.hole((x0 - 1, *SP), (x1 + 1, *SP), .1895))
    k = np.unique(np.concatenate([K.knots("safety_pawl_se", "second_elevator", step=1.0), np.arange(SPM[0][0] + 4, SPM[1][1] + 5, .25), np.arange(SE_RISE + 12, SE_END + 3, .25)]))
    A.drive(pw, "rx", "cam", safety_pawl, k)
    A.turn(pw, (1, 0, 0))
    A.fuse("FR_CamBracketR", g.cyl((x1 + .03, *SP), (P.BRK_R[0] + 1.2, *SP), .36), g.ex("x", g.hull_circles([(*SP, .36), (*SE.PIVOT, 1.0)]), P.BRK_R[0] + .85, P.BRK_R[0] + 1.6))
    A.pin("RE_SESafetyPawlPin", .375, (x0 - .03, *SP), (x1 + .9, *SP), through=["FR_CamBracketR"], parent="FR_CamBracketR")
    A.touch("RE_SESafetyPawl", "RE_SELever", "鉤擋住長桿轂上的凸起", .05)
    # 凸輪片：外形由圓鼻的路徑包絡得出，鎖在凸輪 10 圓盤右面
    _, rho = K.radial_profile(lambda t, cam=False: K.rot(SP_NOSE, SP_OPEN * f_sp(t), SP), SP_NR + .012, 1440)
    lo = float(np.min(rho))
    if rho.max() > 8.33:
        raise ValueError(f"DR_SafetyPawlCam 外半徑 {rho.max():.3f} 會碰到驅動軸")
    i = np.nonzero(rho > lo + .004)[0]
    span = np.arange(i[0] - 4, i[-1] + 5)
    if i[-1] - i[0] > 900:                                # 跨過 0 度
        j = np.where(i > 720, i - 1440, i)
        span = np.arange(j.min() - 4, j.max() + 5)
    out = [(rho[q % 1440], q * .25) for q in span]
    ri = 7.35
    poly = [(AX[0] + r * math.cos(math.radians(w)), AX[1] + r * math.sin(math.radians(w))) for r, w in [*out, *[(ri, w) for _, w in out[::-1]]]]
    pc = A.add("DR_SafetyPawlCam", g.cut(g.ex("x", g.ccw(poly), SN_X[0] - .02, x1 - .02), g.cyl((0, *AX), (1.902, *AX), 7.862, 240)), (2.1, *AX), parent="DR_Cam10Delivery", bevel=0)
    A.touch("DR_SafetyPawlCam", "RE_SESafetyPawl", "凸輪片推開安全 pawl", .05)
    return pc


@lru_cache(None)
def _caught():
    """安全 pawl 沒有推開時，長臂轉多少度後凸起碰到鉤。"""
    hit = lambda a: _clear([TIP], np.array(SP), [_tooth(0, a)], -1, top=16.0) != 0.0
    lo, hi = 0.0, 12.0
    for _ in range(40):
        m = (lo + hi) / 2
        lo, hi = (m, hi) if not hit(m) else (lo, m)
    return lo


def safety(name="second_elevator"):
    """驗收用（格式見 second_delivery 0.6）：第二升降臂延遲下降時，被安全 pawl 擋在上位（LMP p.244）。

    觸發狀態：cam＝236，凸輪片已轉過去、pawl 已自然回位（不覆寫）；長臂停在凸起碰到鉤的角度，
    連桿、板、掣子、柱塞都是這個長臂角的函數，一併覆寫；滾子因此離開凸輪 6。同一時刻正常運轉時，凸起早已通過鉤。
    """
    if name != "second_elevator":
        raise KeyError(name)
    a = _caught()
    q, r = SE.at(a)
    y, z = q[0] - SE.PIN[0], q[1] - SE.PIN[1]
    return {"state": {"cam": SPM[1][1] + 6.0},
            "over": {"RE_SEShaft": {"rx": a}, "RE_SEStartBoltCap": {"rx": start_cap(a)},"RE_SEBarLink": {"rx": r}, "RE_SEBarPlate": {"y": y, "z": z},
                     "RE_SEStopPawl": {"rx": stop_pawl(y, z)}, "RE_SEPawlPlunger": {"y": -plunge(y, z)}},
            "contacts": [("RE_SELever", "RE_SESafetyPawl")], "clear": [("RE_SECamRoll", "DR_Cam06SecondElevator")],
            "normal": [("RE_SELever", "RE_SESafetyPawl")], "skip": ["RE_SELinkSpring", "RE_SEStartSpring", "RE_SEPawlSpring"]}


HALFWAY_SKIP = ["RE_TransferSpring", "RE_SpacebandPawlSpring", "RE_TransferCamRoll"]       # 彈簧長度是形狀鍵，無法覆寫；滾子停在半路，不再貼著凸輪


def halfway(s):
    """移轉第一行程沒有走完、滑座停在右移 s 吋（0–5.66）的位置：整條鏈的覆寫值（格式同 safety() 的 over）。

    做法：整條鏈都是滑座行程的函數，取第一行程中走到 s 的那個角度，把各件的值固定在那裡。主控角（例如 271.6 度）由呼叫端決定，
    第二升降、第一升降不受影響。相關的 HALFWAY_SKIP 請併入 skip。行擋塊由移轉桿推著，也停在同一處（座標架 TRK_DL_FELineStop_cam）。
    """
    far = T.s(T1)
    if not 0.0 <= s <= far + 1e-9:
        raise ValueError(f"移轉第一行程只有 {far:.3f} 吋：{s}")
    lo, hi = T0, T1
    for _ in range(50):
        m = (lo + hi) / 2
        lo, hi = (m, hi) if T.s(m) < s else (lo, m)
    t = T0 if s <= 0 else hi
    a, b = T.arm(t), T._attp(T.sb(t))
    a0, b0 = T.arm(0.0), T._attp(0.0)
    tilt = lambda p, q: -math.degrees(math.atan2(q[1] - p[1], q[0] - p[0]))
    return {"RE_TransferSlide": {"x": T.s(t)}, "RE_TransferShaft": {"ry": T.lever(t)}, "RE_TransferLink": {"ry": T.link(t)},
            "RE_TransferCamRoll": {"ry": K.spin(11, t)},
            "RE_Turnbuckle": {"ry": tilt(a, b) - tilt(a0, b0) - T.lever(t)}, "RE_SpacebandLeverShaft": {"ry": T.sb(t)},
            "RE_SpacebandPawl": {"ry": pawl(t) - T.sb(t)}, "RE_HingedRail": {"ry": hinged(t)}, "RE_ReleasingLever": {"ry": release(t)},
            "TRK_DL_FELineStop_cam": {"x": stop_c(t)}}


def build(A):
    _transfer_slide(A)
    _channel(A)
    _channel_fittings(A)
    _spaceband(A)
    _slide_guide(A)
    _second(A)
    _second_bar(A)
    _safety(A)
    _oil(A)
