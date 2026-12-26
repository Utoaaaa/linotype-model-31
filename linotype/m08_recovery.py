"""08 移轉滑座、間隔楔桿、第二升降臂（外加凸輪 10 上的第二升降安全凸輪片）。

C51 印刷 p.262–277、LMP ch17。尺寸決定見 docs/modules/08.md。

位置一律相對於中央常數：移轉通道以 P.Z_TRF（字模底）、P.Y_L、P.FACE_Y 為準；桿軸以 kin.TR、P.COL 為準；
第二升降以 kin.SE（支點、上位、下位）為準。局部座標 z＝離字模底的高度、y＝離字模中心面的距離。
"""
import math
from functools import lru_cache

import numpy as np

from . import geom as g, kin as K, matrix as M, params as P
from .m04_delivery import DUP_X, FE_LEVER_X, FINGER_UP, STOP_L, STOP_TAIL, _clear, duplex_face, oil_covers, stop_c, tapered, JAW_LEVER, JAW_LEVER_TOP
from .m11_base import PAWL_LUG, PAWL_LUG_X, SE_HUB_R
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
SB_HUB = 3.00                                         # 間隔楔長桿的軸轂長 B：C51-2 p.266 比例約 3.0，實機正面照前後兩端的高差換算約 3.4
SPM = K.moves("safety_pawl_se")                      # 安全 pawl 凸輪片：推開、放回……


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
ADJ_X = .36                                           # 螺絲 24 的 X：長桿左側厚耳的中間（wp_front）
RL_S = ADJ_X - RL[0]                                  # 支點到螺絲接觸點的水平距離
RL_DROP = RL_S * math.sin(math.radians(RL_UP))        # 接觸點被壓下的距離；接觸面平時在支點的高度
KNOB = [(BX[0], ZT + 2.0), (BX[1], ZT + 2.0), (BX[1], ZT + BRIDGE[1]), (BX[0] + .14, ZT + BRIDGE[1]), (BX[0], ZT + BRIDGE[1] - .16)]


def _adjust(a, s=0.0):
    """長桿角 a 時，螺絲 24 軸線上離下端 s 吋（往上為正）的點 (Y, Z)。長桿坐到底時軸線直立、下端離支點高度 RL_DROP。"""
    q = K.rot(tuple(_on_lever(ADJ_S)), SE.SWING, SE.PIVOT)
    return np.array(K.rot((q[0], RL[1] - RL_DROP + s), a - SE.SWING, SE.PIVOT))


@lru_cache(None)
def release(t):
    """釋放桿轉角（正＝左端升起、右端下降）：第二升降坐到底時壓下；滑座回來時凸起推開鉤。"""
    dz = _adjust(SE.lever(t))[1] - (RL[1] - RL_DROP)                 # 螺絲 24 下端離最低位置的高度
    a = math.degrees(math.asin(min(max((RL_DROP - dz) / RL_S, 0.0), 1.0)))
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
                  g.box(xl + .11, xm + .1, ys + t, FY0 - .15, ZT, ZT + 1.05), g.box(xl + .11, xl + 3.2, ys + t, FY0 + 1, ZT, ZT + 1.05), g.box(xl + .11, xl + .6, ys + t, FY0 + 1, ZT + 1, ZT + 1.2), g.box(xm - .20, xr + .25, yf + t, FY0 - .15, ZT, ZT + .60))      # 右段底面全開：第一升降前後夾板的左段（到 X −10.56）連同行擋塊由這裡升進來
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
    # 第二行程時夾板已開始下降（kin.FE），爪要從後夾板左段與隔塊的上面越過（FIN：return finger 要 clear 1st elevator jaw）。
    # 爪越過夾板左端（X −10.56）時夾板降了約 1.05，所以橫臂做薄、放高（滑道上緣 .93 以內），爪的正常位置盡量靠護罩左端
    arm = (ZT + .83, ZT + .90)
    xi = xh - .08
    rod = add("RE_LineStopRod", g.union(g.box(xi, f - 2.25, sy[1] + .002, rb, ZT + .37, ZT + .71), g.box(xi, xh + .30, sy[1] + .002, FY1 - .003, ZT + .60, arm[1]),      # 上半薄：第二行程時在滑座導軌 RE_SlideGuide 前面走過
                                        g.box(xi, xh, YL - .30, FY1 - .003, *arm), g.box(xi, xh, YL - .30, YL - .12, arm[0], ZT + EAR + .13)), (f - 2.9, sy[1] + .04, ZT + .54), parent=sl, bevel=0)      # 爪在前後夾板中間往上，推行擋塊 U 形的底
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
    lv = add("RE_TransferLever", [tapered(path, [.62, .50, .42, .30, .27, .25, .25], [.24, .24, .24, .24, .24, .22, .22], None), g.cyl((sx, l0 + .01, sz), (sx, l1 - .01, sz), .88),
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
    # 臂由轂斜出、繞過滾子外側，再彎到滾子後面（C51-2 p.264 B-292 是連續彎的鑄臂，沒有折角）：兩個彎都倒大圓角，截面是超橢圓
    ya0, ya1 = y0 + .36, yr + .79
    line = [np.array(q) for q in g.fillet_path([(sx, ya0, sz), (xo + .30, ya0, rz + .10), (xo + .30, ya1, rz), (rx, ya1, rz)], [0, .9, .5, 0])]
    s = g.cumlen(line)
    ring = []
    for i, c in enumerate(line):
        d = line[min(i + 1, len(line) - 1)] - line[max(i - 1, 0)]
        n = np.cross(d, (0, 0, 1))
        n /= np.linalg.norm(n)
        w = np.cross(n, d) / np.linalg.norm(d)
        hw, hh = np.interp(s[i] / s[-1], (0, .45, 1), (.30, .30, .23)), np.interp(s[i] / s[-1], (0, .45, 1), (.62, .38, .34))
        ring.append([tuple(c + n * hw * math.copysign(abs(math.cos(f)) ** .7, math.cos(f)) + w * hh * math.copysign(abs(math.sin(f)) ** .7, math.sin(f))) for f in np.arange(28) * 2 * math.pi / 28])
    cl = add("RE_TransferCamLever",
             [g.cyl((sx, y0, sz), (sx, y1, sz), .84), _solid(g.loft(ring)), g.cyl((rx, yr + .56, rz), (rx, yr + 1.02, rz), .36, 40),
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
    hk = add("RE_TransferHook", [g.cyl((sx, yh - .90, sz), (sx, yh + .60, sz), .72), g.ex("y", g.bow([(sx, sz), K.roty((sx - 1.6, sz - .18), -half, (sx, sz)), (qx, qz)], [1.1, .54, .48]), yh - .16, yh + .16)],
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
    YF = l0 - .57                                     # 長桿下段中心線的前後位置
    yh = l1 - SB_HUB                          # 轂的前端（l1 靠立柱）；軸端與轂面齊平（EP31 Fig. 12）
    sh = add("RE_SpacebandLeverShaft", g.cyl((sx, yh + .01, sz), (sx, cy1 + .75, sz), .4375, 48, ch=.02), (sx, -7.0, sz), parent=None)
    A.drive(sh, "ry", "cam", T.sb, KT)
    A.turn(sh, (0, 1, 0))
    co = add("RE_SpacebandShaftCollar", g.ring([(0, .4395), (0, .94), (.34, .94), (.34, .4395)], (sx, cy1 + .36, sz), (0, 1, 0)), (sx, cy1 + .5, sz), parent=sh, bevel=.02)
    A.screw("RE_SpacebandCollarScrew", .25, .50, (sx, cy1 + .53, sz + .941), (0, 0, -1), "set", into=co, parent=co)
    A.cut("FR_Column", g.hole((sx, P.COL["y0"] - 1.5, sz), (sx, cy1 + .9, sz), .4395), g.cyl((sx, cy1 + .34, sz), (sx, cy1 + 1.2, sz), 1.0))      # 軸穿過立柱底座；後端的環 B-102
    # 長桿 B-359：下段是粗圓的鑄桿，由轂往左上彎成弧形再往右（EP31 Figs. 5、12，B），走在鑄模滑架與啟動托架的前面（YF）；
    # Z 33 附近往後折到 ym（C51-2 p.266 側面的小折），由移轉長桿後面往上；頂端再往前彎，由移轉桿叉頭的上方越過。
    # Z 22.4–23.8 的中心線比照片偏右約 .3：cam 314 桿往左擺到底時要讓開 DR_StartBracket 的上臂。Z 26.2–33 照片看不到（C）。
    att = T._attp(0.0)
    path = [(sx + x, y, sz + z) for x, y, z in (
        (0, YF - .1, 0), (-.44, YF - .1, 1.1), (-.93, YF - .1, 2.2), (-1.26, YF - .1, 3.0), (-1.74, YF - .1, 3.9), (-2.12, YF - .08, 4.7), (-2.29, YF - .04, 5.5), (-2.28, YF, 6.4), (-2.0, YF, 7.56),
        (-1.25, YF, 9.4), (-.24, YF + .04, 11.5), (.58, ym - .35, 13.1), (1.02, ym, 14.5), (1.44, ym, 16.1), (2.3, ym, 19.1))]
    rx = [.56, .54, .53, .52, .52, .52, .51, .50, .46, .43, .40, .38, .36, .34, .31, .28, .27, .27, .28, .28, .28]
    ry = [.45, .45, .45, .45, .45, .44, .38, .32, .32, .30, .28, .25, .24, .24, .24, .24, .23, .22, .21, .20, .21]
    path += [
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
    lv = add("RE_SpacebandLever", [tapered(path, rx, ry, None), g.cyl((sx, yh, sz), (sx, l1 - .01, sz), .85), g.cyl((att[0], YF, att[1]), (att[0], YL + 5.52, att[1]), .28),
                                   g.ex("y", g.hull_circles([(*att, .34), (sx - 1.8, att[1], .40)]), YF - .28, YF + .30), *head],
             (sx, ym, sz), parent=sh, cast=dict(fillet=.08, round_=.035, voxel=.05))
    A.cut(lv, g.hole((sx, yh - 1, sz), (sx, l1 + 1, sz), .4395), g.hole((px, YL - 1, pzz), (px, YL + .5, pzz), .080),
          g.box(px + .555, px + 2.5, YL - 1, FY0 + .3, pzz - .9, pzz + 1.5))      # 頭部右側銑平：正常位置時離組字入口下板的左緣（X 11.13）.05
    n = np.array((-math.cos(math.radians(35)), 0, math.sin(math.radians(35))))                 # 由右下 35° 鎖入，頭離轂前面約 .6（EP31 Fig. 12）
    A.screw("RE_SpacebandLeverScrew", .375, .75, tuple(np.array((sx, yh + .60, sz)) - n * (.4395 + .752)), tuple(n), "sq", into=lv, parent=lv, hh=.25, hd=.50)       # B-85 3/8-16×3/4，方頭（C51-2 p.266–267）；頭與轂之間露出一段螺紋（實機正面照）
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


# 移轉通道前後板：X、Z 由 EP31 Fig. 5 與實機三張照片（正面、左、右）逐點交會，殘差多在 .01–.05 吋。
# 前後位置只取相對值：照片量得前板正面在說明牌之前 1.45、比傳送通道前板的正面往前 .3；後板鎖在面板架上，Y 由它定。
FF, FS, FL = -.96, -1.03, -.86                        # 前板正面、下緣螺絲耳與長條的加工面、凹一層的漆面（離字模中心面）
FI, FW = -.56, -.70                                   # 前板內面、開口上方薄壁的前面
ZF = 41.60                                            # 兩板的下緣
FEET = ((-1.32, 42.12), (2.79, 42.13), (6.93, 42.15))   # 三支 D-717
BACK31 = ((.25, 43.98), (5.49, 43.98))                # 兩支 D-31：右邊照片量得，左邊依 D-6690 圖版（被說明牌蓋住）
LAMP = (5.86, 42.95)                                  # 燈座中心；兩支螺絲在左右各 .47
QUAD_X, QUAD_Z = (-.40, 2.20), 42.72                  # 雜字盒的兩支螺絲（在盒裡、低立邊上）C
EXT = (-.98, -.86)                                    # 延伸板的前後面


def _front_plate(A):
    """移轉通道前板 D-6688（C51-2 p.268 單件照）：鑄件框，中央大開口，四周一圈加工過的凸邊、裡面一層漆面、再裡面是薄壁。"""
    s, y = .03, lambda v: YL + v                          # 加工面先留 .03，鑄造圓角長完再切平
    tp = ZT + EAR                                         # 頂緣：與間隔楔耳的承面同高（照片 47.42，模型的移轉高度比照片高約 .2）
    body = g.ex("y", [(XC0 - s, ZF - s), (XC1, ZF - s), (XC1, tp + s), (XC0 - s, tp + s)], y(FF - s), y(FI + s))
    web = [(-.87, 42.44), (4.72, 42.44), (4.72, 43.70), (6.58, 43.70), (6.58, 46.86), (4.19, 46.86), (4.19, 46.24), (3.25, 46.24), (3.25, 47.30), (-.87, 47.30)]
    hole = g.fillet([(-.86, 43.70), (6.57, 43.70), (6.57, 45.87), (-.86, 45.87)], [.05, .05, .78, .82])
    left = g.fillet([(-1.47, 43.72), (-.80, 43.72), (-.80, 46.6), (-1.47, 46.6)], [.12, 0, 0, 0])      # 左緣上段的直立凹座
    # 右緣的階梯曲線：上下兩個讓位，右下接到燈座的方座
    step = [(6.40, 46.86), (7.13, 46.86), (7.13, 45.60), (6.98, 45.42), (6.85, 45.18), (6.80, 44.66), (6.62, 44.38), (6.58, 44.15), (6.58, 43.45), (6.63, 43.18), (7.02, 42.90),
            (7.02, 42.60), (6.68, 42.36), (6.53, 42.00), (4.92, 42.00), (4.92, 42.42), (4.70, 42.42), (4.70, 43.74), (6.40, 43.74)]
    step = g.fillet(g.ccw(step), .07)
    lugs = [g.ex("y", g.hull_circles([(*FEET[0], .27), (-1.02, 42.33, .10)]), y(FS - s), y(-.7)), g.ex("y", g.circle(*FEET[1], .28, 40), y(FS - s), y(-.7)), g.box(-1.1, 4.88, y(FS - s), y(-.7), 42.26, 42.42)]
    apron = g.ex("x", g.ccw([(y(FI + s), 43.70), (y(-.68), 43.70), (y(FF), 42.42), (y(FI + s), 42.42)]), -.9, 4.75)      # 開口下方的斜托面
    feet = [g.box(a, b, y(-.8), y(.03), ZF - s, 42.58) for a, b in ((XC0 - s, -.92), (2.42, 3.16), (6.52, XC1))]
    boss = [g.cyl((x, y(-.95), QUAD_Z), (x, y(-.14), QUAD_Z), .20, 32) for x in QUAD_X]
    lug = g.box(6.95, XC1, y(-.83), y(FI + s), tp - .1, ZT + 1.45)
    fr = A.add("RE_ChannelFront", [g.cut(body, g.ex("y", web, y(-3), y(FW)), g.ex("y", hole, y(-3), y(1)), g.ex("y", left, y(-3), y(FL)), g.ex("y", step, y(-3), y(FL))), apron, *lugs, *feet, *boss, lug],
               (2.8, y(-.7), ZT), parent="FR_FacePlate", cast=dict(fillet=.06, round_=.035, voxel=.06))
    # 加工面
    keep = [g.ex("y", g.hull_circles([(*FEET[0], .30), (-1.02, 42.33, .13)]), y(-3), y(1)), g.ex("y", g.circle(*FEET[1], .31, 40), y(-3), y(1)), g.box(-1.2, 4.91, y(-3), y(1), 42.23, 42.45)]
    A.cut(fr, g.cut(g.box(-5, 9, y(-2), y(FF), 40, 50), *keep), g.box(-5, 9, y(-2), y(FS), 40, 50), g.box(-5, 9, y(FI), y(-.1), 42.95, 50), g.box(-5, XC0, y(-2), y(1), 40, 50), g.box(-5, 9, y(-2), y(1), 40, ZF),
          g.box(-5, 9, y(-.002), y(1), 40, 50), g.box(-5, 6.95, y(-2), y(1), tp, 50), g.box(6.9, 9, y(-2), y(1), ZT + 1.42, 50),
          g.box(-.93, 4.9, y(-2), y(FF), 42.424, 50),                       # 雜字盒的座
          g.box(6.60, 9, y(-2), y(-.802), ZT + .915, 50),                 # 鎖片 58 的座
          g.box(-5, 4.19, y(-2), y(EXT[1]), 46.30, 50), g.box(-5, -.86, y(-2), y(EXT[1]), 46.06, 50), g.box(3.24, 4.19, y(-2), y(EXT[1]), 46.22, 50))      # 延伸板的座
    A.cut(fr, g.ex("y", g.rrect(-.95, 42.02, 2.42, 42.16, .06), y(-2), y(FF + .11)),      # 左、中兩支螺絲之間的長槽
          g.ex("y", g.rrect(7.20, 43.40, 8.0, 45.47, .05), y(-2), y(1)))                  # 右緣的缺口：間隔楔盒前板的左伸段從這裡露出，拆盒時也由這裡往前退（照片 X 7.18 起、Z 43.5–45.25；上下多開 .1–.2 給拆解 C）
    for i, (x, z) in enumerate(FEET):                     # D-717 1/4-24×1 3/16：前板鎖在後板的腳上，後板再鎖在面板架（目錄把兩板列為一組 D-6691）；右邊一支的頭沉下去（三張照片量得它比另外兩支低 .14）
        A.screw("RE_ChannelFrontScrew", .25, 1.1875, (x, y(FF if i == 2 else FS), z), (0, 1, 0), "fil", through=[fr], into="RE_ChannelBack", parent=fr, hh=.12, hd=.38, seat=.08 if i == 2 else 0)
    for x, z in ((-1.62, 41.90), (7.22, 41.94)):          # D-327 1/8×7/8：圖版兩端螺絲孔旁的小孔
        A.pin("RE_ChannelFrontDowel", .125, (x, y(-.4375), z), (x, y(.4375), z), through=[fr, "RE_ChannelBack"], parent="RE_ChannelBack", fit=.0005)
    return fr


def _back_plate(A):
    """移轉通道後板 D-6690（C51-2 p.268 單件照，比例由右邊那支 D-31 與板寬定）：大圓孔連鑰匙孔形的缺口、左邊斜肋、右緣讓位、下方三隻圓耳腳與兩段拱。"""
    s, y = .03, lambda v: YL + v
    body = [g.box(XC0 - s, XC1, y(.40 - s), FY0 + s, 42.72, 43.60), g.box(XC0 - s, XC1, y(.47 - s), FY0 + s, 43.5, ZT + .56), g.box(XC0 - s, XC1, y(.47 - s), y(.65), ZT + .5, ZT + 1.46)]
    feet = [g.ex("y", g.hull_circles([(x, z, .36), (x, z + .75, .42)]), y(-.03), FY0 + s) for x, z in FEET]
    feet = [g.common(m, g.box(XC0 - s, XC1, y(-1), y(2), ZF - s, 43.0)) for m in feet]
    dark = g.fillet([(-.62, 43.66), (6.92, 43.66), (6.92, 45.80), (-1.22, 45.80)], .10)         # 斜肋右邊的凹面：說明牌鎖在這裡
    tri = g.fillet(g.ccw([(-1.62, 43.70), (-1.12, 43.70), (-1.66, 45.55)]), .05)              # 斜肋左邊的三角凹面
    notch = g.box(6.97, 9, y(-1), y(2), 43.62, 45.49)
    bk = A.add("RE_ChannelBack", [g.cut(g.union(*body), g.ex("y", dark, y(-1), y(.51)), g.ex("y", tri, y(-1), y(.55)), notch,
                                        g.ex("y", g.circle(1.28, 44.82, .83, 64), y(-1), y(2)), g.ex("y", g.hull_circles([(.04, 44.82, .24), (.9, 44.82, .24)]), y(-1), y(2))), *feet],
               (2.8, y(.6), ZT), parent="FR_FacePlate", cast=dict(fillet=.06, round_=.035, voxel=.06))
    A.cut(bk, g.box(-5, 9, FY0, y(3), 40, ZT + .9), g.box(-5, XC0, y(-1), y(3), 40, 50), g.box(-5, 9, y(-1), y(3), 40, ZF), g.box(-5, 9, y(-1), y(0), 40, 50),
          g.box(-5, 9, y(.1), y(.40), 42.99, 50), g.box(-5, 9, y(.1), y(.47), 45.9, 50), g.box(-.75, 2.46, y(.1), y(.50), 43.612, 45.88))      # 上段是字模面；最後一個是說明牌的座
    for x, z in BACK31:                                   # D-31 3/8-16×3/4
        A.screw("RE_ChannelBackScrew", .375, .75, (x, y(.50), z), (0, 1, 0), "fil", through=[bk], into="FR_FacePlate", parent=bk, hh=.18, hd=.5625, seat=.19)
        x += -.52 if x < 1 else .53                       # D-331 1/8×9/16：圖版大沉孔外側的小孔
        A.pin("RE_ChannelBackDowel", .125, (x, y(.52), z), (x, y(1.0825), z), through=[bk, "FR_FacePlate"], parent="FR_FacePlate", fit=.0005)
    return bk


def _channel(A):
    add = A.add
    o = (0, YL, ZT)
    fr, bk = _front_plate(A), _back_plate(A)
    # 間隔楔耳承軌：兩側全長；前軌上方有防升起的溝（LMP Fig. 6-17）。前軌的下襬貼在前板後面，由前板右上的兩支螺絲鎖住（實機正面照 X 5.34、7.01）C
    fc = [(-.558, .60), (-.47, .60), (-.47, 1.005), (-.385, 1.06), (-.385, EAR), (-.475, EAR), (-.475, EAR + .125), (-.402, EAR + .125), (-.402, 1.478), (-.558, 1.478)]
    ra = add("RE_SpacebandRail", g.ex("x", fc, XC0, XC1).move(*o), (2.8, YL - .45, ZT + 1.1), parent=fr)
    for x in (5.34, 7.01):
        A.screw("RE_SpacebandRailScrew", .164, .50, (x, YL + FF, ZT + .73), (0, 1, 0), "fil", through=[fr], into=ra, parent=fr, hh=.08, hd=.27)
    bc = [(.385, -.56), (.468, -.56), (.468, EAR), (.385, EAR)]
    add("RE_SpacebandRail", g.ex("x", bc, XC0, XC1).move(*o), (5.7, YL + .45, ZT + 1.0), parent=bk)
    # 楔下端導軌：楔尾的槽跨在上面
    zs = -P.BAND_DOWN
    add("RE_WedgeRail", g.union(g.ex("x", [(-.10, zs - .30), (.10, zs - .30), (.10, zs - .06), (.030, zs - .02), (.030, zs + .30), (0, zs + .33), (-.030, zs + .30), (-.030, zs - .02), (-.10, zs - .06)], XC0 + .02, XC1),
                                *[g.box(x, x + .6, -.05, .398, zs - .48, zs - .24) for x in (-1.4, 2.4, 6.2)], g.box(XC0 + .02, XC1, .30, .398, zs - .48, zs - .05)).move(*o),
        (2.8, YL, ZT + zs), parent=bk)


def _fe_guide(A):
    """第一升降滑座導件組 D-2262（C51-2 p.262）：鑄件 D-2159 鎖在面板架頂，前橫樑吊著中間齒條與調整條，兩個圓拱跨過移轉手指與釋放桿。

    位置由實機三張照片（wp_front、left、right）交會，殘差 .01–.08 吋：六角螺栓 X −6.89、−2.69，Z 48.88；前橫樑 Z 48.53–49.30；
    調整條的短腿下緣 Z 47.68；拱頂的兩支螺絲 X −6.80、−2.63，Y −16.95，頂 50.29。前後改了 .2（照片 −18.44，模型 −18.65）C：
    D-1806 印 2 吋長，尖端要停在移轉手指的橋（YL+.21）前面。
    """
    add = A.add
    a, b = P.X_JAW[0] + .06, P.X_JAW[1] - .012
    yf, yw = YL - 1.65, YL - .72                          # 前橫樑的前面；調整條立板的後面
    x0, x1, xm = -7.72, -1.77, -4.745                     # 前橫樑兩端、中央
    z0, z1 = ZT + 2.06, ZT + 2.83                         # 前橫樑兩端的下緣、頂面
    legs = ((-7.64, -6.46), (-2.80, -1.87))               # 調整條的短腿；中間讓開滑座罩（X −6.40…−2.86）
    # 前橫樑：中段下緣提高，讓滑座罩升進來；正中的缺口讓開中央止擋螺絲 DL_FECenterScrew
    beam = g.cut(g.common(g.union(g.box(x0, -6.46, yf, yf + .39, z0, z1), g.box(-2.80, x1, yf, yf + .39, z0, z1), g.box(-6.6, -2.7, yf, yf + .39, ZT + 2.305, z1),
                                  g.box(-6.45, -2.81, yf, YL - .95, ZT + 2.305, z1), g.box(x0, x1, yf, YL - .60, ZT + 2.62, z1)),
                          g.ex("z", g.fillet([(x0, yf), (x1, yf), (x1, YL), (x0, YL)], [.15, .15, 0, 0]), z0 - 1, z1 + 1)),
                 g.box(-5.25, -4.35, yf - 1, YL - .93, z0 - 1, ZT + 2.61))
    # 圓拱：前腳在橫樑上，頂面 50.15，後端落進面板架頂的凹口。
    top = [(YL - 1.02, z1 - .05), (YL - .86, ZT + 3.33), (YL - .66, ZT + 3.57), (YL - .40, ZT + 3.68), (FY0 + .05, ZT + 3.68)]
    low = [(FY0 + .05, ZT + 3.40), (YL - .30, ZT + 3.40), (YL - .50, ZT + 3.28), (YL - .605, ZT + 3.05), (YL - .605, z1 - .05)]
    arch = g.ex("x", g.ccw(top + low), x0 - 1, x1 + 1)
    foot = lambda p, q: g.box(p, q, FY0, FY1 - .02, ZT + 3.03, ZT + 3.68)
    seats = ((-7.70, -6.45, -7.10), (-3.54, -2.45, -3.0))
    gd = add("RE_FEGuide", g.union(beam, *[g.common(arch, g.box(p, q, -20, y, 45, 52)) for p, q, y in ((-7.70, -6.45, -10), (-3.54, -2.13, -16.4), (-3.54, -2.45, -10))],
                                   *[foot(p, q) for p, q, _ in seats]), (xm, YL - 1, z1), parent="FR_FacePlate")
    A.cut("FR_FacePlate", *[g.box(p, q, FY0 - .5, FY1 + .5, ZT + 3.028, ZT + 5) for p, q in ((-8.0, -6.43), (-3.56, -2.0))])
    ring = lambda part, t, r, h: lambda p, n: add(part, g.cyl((0, 0, 0), (0, 0, t), r, 32, bore=h), p, g.basis(n), gd, local=True, bevel=0, kind="screw", axis=n)      # 局部座標和 m10 的同號墊圈一致，才能共用網格
    lock, flat = ring("RE_GuideLockWasher", .035, 11 / 32, .197), ring("RE_GuideWasher", .125, .375, 13 / 64)
    for *_, x in seats:                                   # 導件螺絲 D-1806 3/8-16×2：頭沉在拱後的凹座裡 C（三張照片看不到頭）。凹座放不下 D-107，只有鎖緊墊圈
        p = (x, FY1 - .31, ZT + 3.33)                     # 前緣留在移轉手指的槽（Y −16.03）後面
        A.cut(gd, g.cyl(p, (x, p[1], ZT + 5), .36, 32))
        lock((x, p[1], p[2] + .001), (0, 0, 1))
        A.screw("RE_FEGuideScrew", .375, 2.0, (x, p[1], p[2] + .037), (0, 0, -1), "hex", through=[gd], into="FR_FacePlate", parent=gd, hh=.25, hd=.5625)
    # 調整條 D-582：前面的兩支短腿夾住升上來的前夾板，後面一道立板連成一件；中央是空的（圖版的拱形缺口）
    st = add("RE_GuideStrip", g.union(*[g.box(p, q, yf, YL - 1.022, ZT + 1.20, z0 - .003) for p, q in legs],
                                      *[g.box(p, q, yf + .392, YL - 1.022, ZT + 1.95, ZT + 2.617) for p, q in legs],
                                      *[g.box(p, q, YL - 1.03, yw, ZT + 2.25, ZT + 2.617) for p, q in legs], g.box(legs[0][0], legs[1][1], YL - .92, yw, ZT + 2.25, ZT + 2.617)),
             (xm, yf + .3, z0), parent=gd)
    # 桿的拉簧升到 Z 48.13：腿在簧的 X 處下緣提高
    A.cut(st, *[g.box(*q, yf - 1, YL, ZT, ZT + 1.70) for q in ((-6.92, -6.4), (-2.9, -2.32))])
    for x in (-7.32, -2.0):                               # E-90 3/8-16×1 1/4
        flat((x, yf + .235, z1 + .001), (0, 0, 1))
        lock((x, yf + .235, z1 + .127), (0, 0, 1))
        A.screw("RE_GuideStripScrew", .375, 1.25, (x, yf + .235, z1 + .163), (0, 0, -1), "hex", through=[gd], into=st, parent=gd, hh=.25, hd=.5625)
    # 中間齒條：夾板由下往上升進來，所以只有腹板、沒有軌肋（截面在各層齒尖之間）；上段加厚，兩支 D-1806 由前面穿過橫樑與立板鎖進來
    zb = ZT + 2.805
    ib = add("RE_IntermediateBar", g.union(g.ex("x", M.rail_core(2.35, .12), a, b).move(0, YL, ZT), g.box(a, b, YL - .28, YL + .16, ZT + 2.27, zb)), ((a + b) / 2, YL, ZT + 1.2), parent=gd, bevel=0)
    for x in (-6.89, -2.47):                              # 右邊照片 −2.69：那裡的墊圈會碰到滑座罩的右上角
        flat((x, yf - .001, ZT + 2.41), (0, -1, 0))
        lock((x, yf - .127, ZT + 2.41), (0, -1, 0))
        A.screw("RE_IntermediateBarScrew", .375, 2.0, (x, yf - .163, ZT + 2.41), (0, 1, 0), "hex", through=[gd, st], into=ib, parent=gd, hh=.25, hd=.5625)
    for x in (-6.80, -2.63):                              # D-156 8-32×7/8：拱頂的調整螺絲，下端頂在中間齒條的上緣
        A.screw("RE_IntermediateBarAdjustScrew", .164, .875, (x, YL + .02, zb + .879), (0, 0, -1), "fil", into=gd, parent=gd, hh=.13, hd=.27)
    A.cut(ib, g.box(b - .66, b - .06, YL - .0115, YL + .0115, ZT + .8, ZT + 1.16))
    add("RE_IntermediatePawl", g.ex("y", g.fillet([(b - .65, ZT + 1.15), (b - .07, ZT + 1.15), (b - .07, ZT + .905), (b - .16, ZT + .905), (b - .65, ZT + 1.02)], .01), YL - .0095, YL + .0095),
        (b - .6, YL, ZT + 1.1), parent=ib, bevel=0)
    # duplex rail 操作塊：夾板升到移轉高度前把兩支桿的上端推向後
    ly, lz = JAW_LEVER
    zl = lz - P.Z_DEL + ZT                                # 移轉高度時的支點高度
    tp = zl + JAW_LEVER_TOP
    for i, x in enumerate(FE_LEVER_X):                    # 鎖在調整條短腿的後面；桿的外側往下加長，D-584 1/4-24×1/2 由那裡的後面鎖入，頭沉在塊裡
        s = 1 if i else -1
        it = add("RE_DuplexBlock", g.union(g.ex("x", duplex_face(ly, tp), x + DUP_X[i][0], x + DUP_X[i][1]),
                                           g.box(*sorted((x + s * .10, x + s * .52)), ly - .321, YL - .72, ZT + 1.33, tp)), (x, ly, tp), parent=st)
        A.screw("RE_DuplexBlockScrew", .25, .50, (x + s * .30, YL - .86, ZT + 1.56), (0, -1, 0), "fil", through=[it], into=st, parent=it, hh=.12, hd=.34, seat=.001)
    A.touch("RE_DuplexBlock", "DL_FEDuplexLever", "升到移轉高度時推開 duplex rail 桿", .05)


def _channel_fittings(A):
    """通道的附件：雜字盒 #32 與燈座托架 #36 在前板，間隔楔說明牌 #33 在後板（EP31 Fig. 5；C51-2 p.270–271；螺絲依 EP5 步驟 31h、31i）。

    位置由 Fig. 5 與實機三張照片交會：盒的前唇在前板正面之前 2.2、Z 43.46，長 5.87；燈座的夾簧往前伸 1.1。
    """
    add = A.add
    fr = "RE_ChannelFront"
    # 雜字盒 D-3288：薄鋼板，底與前面連成一片大圓弧，後面敞開、只有一道低立邊，右端板後緣有一片帶孔的吊耳（單件照是從後面看的，耳在左）。
    # 正面三張照片都看不到螺絲頭：兩支 D-717 在盒裡、穿過低立邊；吊耳壓在燈座下面，與燈座左邊那支螺絲共用 C
    x0, x1, z0, k = -.90, 4.85, 42.43, .05                # 左端照片 −.99；刀擦操作臂的調整桿銷 TR_WiperPlungerPin 隨第一升降滑座升到這裡時右端在 −.926，所以縮 .09
    yb, yc, zc, R = YL + FF - .003, YL - 2.10, 43.47, 1.04
    bow = lambda r: [(yc - r * math.sin(t), zc - r * math.cos(t)) for t in np.linspace(0, math.pi / 2, 15)]
    end = g.ccw([(yb, 43.66), (yb, z0), *bow(R)])
    xl, zl = LAMP
    ear = g.hull_circles([(xl - .47, zl, .21), (x1, zl - .03, .20), (x1, zl + .14, .20)])
    box = add("RE_QuadBox", g.union(g.ex("x", g.ccw([(yb, z0), *bow(R), *bow(R - k)[::-1], (yb, z0 + k)]), x0, x1), g.box(x0, x1, yb - k, yb, z0, z0 + .50),
                                    g.ex("x", end, x0, x0 + k), g.ex("x", end, x1 - k, x1), g.box(x1 - k, x1, yb - .01, YL + FL + .048, zl - .22, zl + .33),
                                    g.common(g.ex("y", ear, YL + FL + .001, YL + FL + .048), g.box(x1 - k, 9, -30, 0, 40, 50))), (x0, yb, z0), parent=fr, bevel=0)
    A.cut(fr, g.common(g.ex("y", g.hull_circles([(xl - .47, zl, .23), (4.75, zl - .03, .25), (4.75, zl + .14, .25)]), YL - 2, YL + FL + .05), g.box(4.71, 9, -30, 0, 40, 50)))
    for x in QUAD_X:
        A.route(A.screw("RE_QuadBoxScrew", .25, 1.1875, (x, yb - k, QUAD_Z), (0, 1, 0), "fil", through=[box], into=fr, parent=box, hh=.13, hd=.37), [(0, -1.22, 0), (0, 0, 1)])      # 在盒裡退出來，再往上拿
    # 說明牌 A-863：鎖在後板的凹面，從前板的開口看進去（交會 X −.64…2.36、Z 43.64…45.86，Y 在前板正面之後 1.45）
    bk, yf = "RE_ChannelBack", YL + .50
    x0, x1, z0, z1 = -.64, 2.36, 43.64, 45.86
    pl = add("RE_SpacebandPlate", g.ex("y", g.rrect(x0, z0, x1, z1, .03), yf - .032, yf - .001), (x0, yf, z0), parent=bk, bevel=0)
    for x in (x0 + .13, x1 - .13):
        for z in (z0 + .13, z1 - .13):
            A.screw("RE_SpacebandPlateScrew", .112, .25, (x, yf - .032, z), (0, 1, 0), "flat", through=[pl], into=bk, parent=pl, hd=.19)
            A.cut(bk, g.cyl((x, yf - .01, z), (x, yf + .025, z), .10, 24))      # 沉頭比牌厚，後板也要錐口
    # 燈座托架 D-3061：圓盤加一條往前伸的鑰匙孔形夾簧（板條彎成，兩支小螺絲收口）；盤後墊一片同大的圓墊 D-386
    y0, y1, zr = YL + FL - .031, YL + FL - .082, zl + .69
    wa = add("RE_LightHolderWasher", g.cyl((xl, y0, zl), (xl, YL + FL - .001, zl), .655, 64), (xl, y0, zl), parent=fr, bevel=0)
    loop = [(xl - .095, zl - .37), (xl - .095, zl + .47), *[(xl + .205 * math.cos(math.radians(w)), zr + .205 * math.sin(math.radians(w))) for w in np.arange(236, -57, -16)], (xl + .095, zl + .47), (xl + .095, zl - .37)]
    lh = add("RE_LightHolder", g.union(g.cyl((xl, y1, zl), (xl, y0 - .001, zl), .655, 64), g.common(g.ex("y", g.thick(loop, .05, cap="butt"), y1 - 1.10, y1 + .01), g.ex("x", g.fillet([(y1 - 1.10, zl - .4), (y1 + .1, zl - .4), (y1 + .1, zl + 1), (y1 - 1.10, zl + 1)], [.3, 0, 0, .12]), xl - 1, xl + 1)),
                                       *[g.cyl((xl - .16, y1 - q, zl - .05), (xl + .16, y1 - q, zl - .05), .045, 20) for q in (.45, .70)]), (xl, y1, zl), parent=fr, bevel=0)
    for x in (xl - .47, xl + .47):
        A.screw("RE_LightHolderScrew", .164, .50, (x, y1 - .001, zl), (0, 1, 0), "round", through=[lh, wa, *([box] if x < xl else [])], into=fr, parent=lh, hh=.09, hd=.28)


def _oil(A):
    """潤滑手冊（610-19-I-X）7、8 頁的油孔：48、50（前後軸承）、89 移轉滾子、91 安全 pawl、97 第二升降滾子（2）。"""
    oil_covers(A, "RE_TransferOilCover", T.SHAFT, .5, (0, -40))      # 後面往左轉，避開軸承蓋拉桿
    oil_covers(A, "RE_OilCover", T.SB_SHAFT, .4375)
    rx, rz = T.roll(0)
    A.oil("RE_TransferCamLever", (rx, T.ROLL_Y + .79, rz + .34), (0, 0, 1), .125, .16)
    A.oil("RE_SESafetyPawl", (5.55, SP[0], SP[1] + .44), (0, 0, 1), .125, .20)
    e = np.array(SE.roll(0)) - np.array(SE.PIVOT)
    e /= np.linalg.norm(e)
    for w in (-40, 40):                               # 叉頭右側耳的外緣兩孔，通到滾子銷
        u = np.array(K.roty(tuple(e), w))
        A.oil("RE_SECamLever", (sum(FORK[1]) / 2, *(np.array(SE.roll(0)) + u * .62)), (0, *u), .125, .38)
    # 第二升降軸兩端軸承的油孔（潤滑手冊 87，孔由 m10 鑽）上的油孔蓋 A-901（EP31 Fig. 3 右轂上面看得到掀開的蓋）
    for n in [i.name for i in A.items.values() if i.name.startswith("FR_ShaftBearing") and np.allclose(i.t[1:], SE.PIVOT, atol=.01)]:
        x = float(A.items[n].t[0])
        p = np.array((x, SE.PIVOT[0], SE.PIVOT[1] + 1.145))
        br = "FR_CamBracketL" if x < 0 else "FR_CamBracketR"
        A.cut(br, g.cyl(p, p + (0, 0, .4), .185, 28))
        z = np.array((0, 0, 1.0))
        A.add("RE_SEShaftOilCover", g.union(g.ring([(.001, .10), (.001, .16), (.066, .16), (.066, .10)], p, z, 28), g.cyl(p + z * .06, p + z * .087, .165, 28)), p, parent=br, bevel=0)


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
    # 右端往後彎到面板架後面，再往右伸到長桿厚耳上的螺絲 24 下面。齒條升起時由前面直上，要升過桿高才往後走，所以橫臂放在後面
    xl, ya = RL[0] + RL_X - .02, float(_adjust(SE.SWING)[0])
    # 彈簧耳：由右側往上、再往左伸，下緣開口，彈簧的鉤由下面掛入。彈簧 D-154 在導件組裡（C51-2 p.262），位置圖上看不到；
    # 三張實機照片的兩拱之間看不到它，所以放在面板架後面（C）
    e, ye = (xl - .18, RL[1] + .35), FY1 + .30
    lv = add("RE_ReleasingLever", g.union(g.box(xl - .09, xl + .09, yb[0], ya + .17, RL[1] - .10, RL[1] + .10), g.box(xl - .09, ADJ_X + .20, ya - .17, ya + .17, RL[1] - .20, RL[1]),
                                          g.ex("y", g.thick([(BX[1] + .10, RL[1] - .02), p, (RL[0] + RL_X, RL[1])], [.18, .28, .20], 0), *yb),g.ex("y", RL_HOOK, *yb), g.cyl((p[0], yb[0], p[1]), (p[0], FY0 - .005, p[1]), .19),
                                          g.ex("y", g.hull_circles([(e[0] + .18, RL[1], .08), (e[0] + .18, e[1] + .04, .07)]), ye - .045, ye + .045),
                                          g.ex("y", g.hull_circles([(e[0] + .18, e[1] + .04, .07), (*e, .09)]), ye - .045, ye + .045)),
             (p[0], sum(yb) / 2, p[1]), parent="FR_FacePlate", bevel=0)
    A.cut(lv, g.hole((p[0], yb[0] - 1, p[1]), (p[0], FY0 + .3, p[1]), .096), g.hole((e[0], ye - .2, e[1]), (e[0], ye + .1, e[1]), .032),
          g.box(e[0] - .032, e[0] + .032, ye - .2, ye + .06, e[1] - .2, e[1]), g.box(e[0] - .2, e[0] + .10, ye - .2, ye + .06, e[1] - .2, e[1] - .050))
    KR = np.unique(np.concatenate([KS, KT, np.arange(SE_DOWN - 5, SE_DOWN + 5, .1), np.arange(SE_RISE, SE_RISE + 8, .1), KBK]))
    A.drive(lv, "ry", "cam", release, KR)
    A.turn(lv, (0, 1, 0))
    A.screw("RE_ReleasingLeverPin", .1875, .62, (p[0], yb[0] - .005, p[1]), (0, 1, 0), "fil", into="FR_FacePlate", parent="FR_FacePlate", hh=.10, hd=.30)
    A.touch(lv.name, "RE_TransferFinger", "鉤擋住滑座凸起、回位時被推開", .05)
    q = (e[0] - 2.44, e[1])
    # 掛耳由面板架頂的後緣伸出、往下彎：鉤在 X-Y 面內，耳只能從上方接
    A.fuse("FR_FacePlate", g.box(q[0] - .07, q[0] + .07, ye - .045, ye + .045, q[1] - .050, q[1] + .34), g.box(q[0] - .07, q[0] + .07, FY1 - .20, ye + .045, q[1] + .22, q[1] + .34))
    A.cut("FR_FacePlate", g.hole((q[0], ye - .2, q[1]), (q[0], ye + .06, q[1]), .032), g.box(q[0] - .032, q[0] + .032, ye - .2, ye + .06, q[1] - .2, q[1]))        # 開口朝下
    A.route(A.spring("RE_ReleasingSpring", lv, (e[0], ye, e[1]), "FR_FacePlate", (q[0], ye, q[1]), .409, .028, 12, {"cam": KR}), [(0, 0, -.085), (0, 1, 0)])


# ── 第二升降臂 ───────────────────────────────────────────────
XSE = sum(P.LANE_SE) / 2
PIN_TOP, PIN_LOW = .25, .125                          # 長桿端銷；鉸銷 111（G-70 1/8 × 2 13/32）


def _se_point(u, v=0.0):
    """長桿上位姿態中，沿支點 → 端銷方向 u×臂長、往後偏 v 的點 (Y, Z)。"""
    a, b = np.array(SE.PIVOT), np.array(SE.TOP)
    e = (b - a) / SE.R
    return tuple(a + e * u * SE.R + np.array((e[1], -e[0])) * v)


def lever_path():
    """長桿 B-488 的中心線：由轂往後上方出去，只有一個大圓弧（C51-2 p.272、EP31 Fig. 3），在全長約 1/3 處轉直，直桿到頂接桿頭。

    EP31 Fig. 6（photo_h6，扣掉軸端的投影差之後）：最彎處在全長約 .29、離「支點－端銷」連線約 6.3 吋，差 ±.5。C51-2 p.272 是斜拍，讀得 4.2，只用它的樣子。
    """
    return g.fillet_path([(XSE, *q) for q in (SE.PIVOT, _se_point(.19, 7.4), SE.TOP)], [0, 17.0, 0])


HEAD_X = .75                                         # 桿頭半寬：連桿兩耳之間
ADJ_S = 2.45                                          # 厚耳離端銷的距離（wp_front：Z 約 70.1）


def _on_lever(s, v=0.0):
    """長桿中心線上離端銷 s 吋（沿桿往下）、往後上方偏 v 的點 (Y, Z)，上位姿態；上段是直的。"""
    p = np.array(lever_path())[-2:, 1:]
    e = (p[0] - p[1]) / np.linalg.norm(p[0] - p[1])
    return np.array(SE.TOP) + e * s + np.array((-e[1], e[0])) * v


SLEEVE_R = 2.17 / 2                                   # B-307、B-488 的轂同外徑（C51-2 p.272 比例）
SE_JOINT = -1.10                                      # 兩件轂的接縫：由 p.272 的 B-307 套管長約 11.7–12.2 推得 C
SE_LEVER_X1 = SE_HUB_R[0] - .08                     # 長桿轂的右端面，離右支架軸轂的端面（鑄件凸出 .05）.03
FORK = ((-7.42, -7.14), (-6.36, -5.95))               # 叉頭兩片的 X；滾子在中間
# 調整螺栓 B-3：軸線垂直於半徑，螺帽在長桿耳的後下方（Fig. 3 #3、LMP Fig. 11-17）；半徑 4.89 為 C
_BW = math.radians(59.8)
BOLT_U, BOLT_D = np.array((math.cos(_BW), math.sin(_BW))), np.array((math.sin(_BW), -math.cos(_BW)))
BOLT_X, BOLT_R = -.25, 4.89


def _bolt(s, x=BOLT_X, u=0.0):
    """調整螺栓軸線上的點：s 沿軸往後下方，0＝長桿耳的下面再過 .04。"""
    return np.array((x, *(np.array(SE.PIVOT) + BOLT_U * (BOLT_R + u) + BOLT_D * s)))


def _i_beam(pts, w, xc, txs, web, n0):
    """沿 (Y, Z) 路徑放樣的工字桿：w 為 Y-Z 面內寬、兩緣厚 2·txs 且圓、中間厚 2·web（w、txs 每點一個值）；最後 n0 吋漸變成實心。"""
    q = np.array(pts, float)
    s = g.cumlen(q)
    out = []
    for i in range(len(q)):
        t = q[min(i + 1, len(q) - 1)] - q[max(i - 1, 0)]
        t /= np.linalg.norm(t)
        m = np.array((-t[1], t[0]))
        h, tx = w[i] / 2, txs[i]
        k = min(1.0, h / .75)
        b = web + (tx - web) * min(1.0, max(0.0, 1 - (s[-1] - s[i] - n0) / 3.0))
        half = [(-h, tx * .55), (-h + .15 * k, tx), (-h + .40 * k, tx), (-h + .60 * k, b), (h - .60 * k, b), (h - .40 * k, tx), (h - .15 * k, tx), (h, tx * .55)]
        sec = half + [(a, -x) for a, x in half[::-1]]
        out.append([(xc + x, *(q[i] + m * a)) for a, x in sec])
    return _solid(g.loft(out))


def _ovals(st, n=36, e=2.6):
    """超橢圓截面放樣：st 為 [(中心 (Y, Z), 法向 (Y, Z), 半寬, X 左, X 右)]。"""
    out = []
    for c, m, h, a, b in st:
        r = []
        for f in np.arange(n) * 2 * math.pi / n:
            u, v = math.cos(f), math.sin(f)
            u, v = math.copysign(abs(u) ** (2 / e), u), math.copysign(abs(v) ** (2 / e), v)
            r.append(((a + b) / 2 + v * (b - a) / 2, *(np.array(c) + np.array(m) * u * h)))
        out.append(r)
    return _solid(g.loft(out))


def _solid(m):
    return m if g.signed_volume(m) > 0 else m.flip()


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
    S = np.array(SE.PIVOT)
    pts = np.array([q[1:] for q in lever_path()])
    d = np.concatenate([[0], np.cumsum(np.linalg.norm(np.diff(pts, axis=0), axis=1))])
    e = (pts[1] - pts[0]) / np.linalg.norm(pts[1] - pts[0])
    q = np.unique(np.concatenate([np.arange(1.0, d[-1], .4), d[d > 1.0]]))      # 由轂裡面開始
    pts, d = np.column_stack([np.interp(q, d, pts[:, i]) for i in (0, 1)]), q
    w = np.interp(d / d[-1], [0, .12, .33, .6, 1], [2.4, 2.4, 2.3, 1.9, .80])
    tx = np.interp(d / d[-1], [0, .33, .75, 1], [.45, .45, .28, .28])              # 上段寬 .56：實機正面照（wp_front）
    m = (-e[1], e[0])
    # 根部在轂上展開（EP31 Fig. 3 看得到；X 4.0 到 −1.1 為 C）：桿身連到轂的左端，右邊是一片薄肋沿轂往右收尖，肋的下方露出圓管
    root = _ovals([(S + e * q, m, h, a, b) for q, h, a, b in ((.20, .98, -1.0, 2.0), (.90, 1.02, -1.0, 2.0), (1.35, 1.04, -.70, 1.98), (1.90, 1.06, -.10, 1.94), (2.60, 1.08, .42, 1.84), (3.30, 1.04, .80, 1.68), (4.30, .96, 1.05, 1.50))])
    # 桿的後緣是一條圓厚的邊，由轂的右端順著一個大弧彎上來接成桿的右緣，邊與桿之間是薄腹板（同圖的亮線）；右端止於安全 pawl 左邊：長桿放下時會轉到 pawl 的位置
    full = np.array([(q[1], q[2]) for q in lever_path()])
    fs = g.cumlen(full)

    def along(q, u):
        """沿桿心線離支點 q、往後緣偏 u 的點 (Y, Z)。"""
        c, t = (np.array([np.interp(v, fs, full[:, k]) for k in (0, 1)]) for v in (q, q + .05))
        t = (t - c) / np.linalg.norm(t - c)
        return c + np.array((-t[1], t[0])) * u
    fin = np.array(g.spline([(3.72, .84), (3.22, .95), (2.68, 1.32), (2.24, 2.05), (1.93, 3.2), (1.73, 4.8), (1.58, 6.7), (1.40, 9.6)], 6))
    edge = g.sweep([(x, *along(q, .78)) for x, q in fin], g.circle(0, 0, .30, 20))
    rib = _solid(g.loft([[(x, *along(q, u)) for x, u in ((1.10, .62), (x1_, .62), (x1_, .94), (1.10, .94))] for x1_, q in fin]))
    ear = [np.array([(x, *(S + BOLT_U * (BOLT_R + u) + BOLT_D * (s + ds))) for ds, u in ((-.22, -hw), (.22, -hw), (.22, hw), (-.22, hw))]) for x, s, hw in ((BOLT_X, -.26, .42), (.75, -.30, .50), (1.30, -.75, .75))]
    # 桿頭：T 形寬頭夾在連桿兩耳之間（wp_front：齒條正下方寬 1.6，往下 1.4 吋收成 .56）；後面的圓轂裝止動銷 B-13（C51-2 p.272 看得到）
    hd = np.array([_on_lever(s) for s in (0, 1)])
    he = hd[1] - hd[0]
    head = _ovals([(_on_lever(s), (-he[1], he[0]), h, XSE - x, XSE + x) for s, h, x in ((-.30, .20, .70), (-.18, .32, HEAD_X), (.30, .40, HEAD_X), (.72, .41, HEAD_X), (.95, .41, .62), (1.18, .41, .44), (1.45, .41, .32), (1.75, .41, .28))], e=5)
    # 左側的厚耳（wp_front：X .05–.9、Z 約 70.1）：調整螺絲 24 直立鎖在耳上，長桿放平時壓下釋放桿
    lug = g.ex("x", g.circle(*_on_lever(ADJ_S), .32, 40), ADJ_X - .32, XSE)
    STOP_PIN = _stop_pin()
    lv = add("RE_SELever", [_i_beam(pts, w, XSE, tx, .13, 9.0), root, rib, edge, head, lug, g.cyl((SE_JOINT, py, pz), (SE_LEVER_X1, py, pz), SLEEVE_R, 64),
                            g.ex("x", g.hull_circles([(hy, hz, .33), (*STOP_PIN, .25)]), XSE - HEAD_X, XSE + HEAD_X),
                            g.cyl(_bolt(-.48), _bolt(-.04), .56, 40), _solid(g.loft([[tuple(p) for p in q] for q in ear]))],
             (XSE, py, pz), parent=sh, cast=dict(fillet=.20, round_=.08, voxel=.10))
    c0, c1 = (np.array((ADJ_X, *_adjust(0.0, s))) for s in (LUG24[0], LUG24[1]))          # 厚耳的兩面（垂直於螺絲 24）銑平
    u = (c1 - c0) / np.linalg.norm(c1 - c0)
    A.cut(lv, g.cyl(c0, c0 - u * .5, .34, 40), g.cyl(c1, c1 + u * .5, .34, 40),
          *[g.box(*(sorted((XSE + k * HEAD_X, XSE + k * (HEAD_X + 1)))), hy - 1.2, hy + 1.8, hz - 1.2, hz + 1) for k in (-1, 1)],      # 桿頭兩側面銑平，貼著連桿的耳
          g.hole((x0 - 1, *STOP_PIN), (x1 + 1, *STOP_PIN), .1255))
    A.cut(lv, g.hole((x0 - 4, py, pz), (SE_LEVER_X1 + 1, py, pz), r), g.hole((x0 - 1, hy, hz), (x1 + 1, hy, hz), PIN_TOP / 2 + .002),
          g.box(SE_JOINT - 1, SE_JOINT, py - 1.6, py + 1.6, pz - 1.6, pz + 1.6), g.box(SE_LEVER_X1, SE_LEVER_X1 + 1, py - 1.6, py + 1.6, pz - 1.6, pz + 1.6))
    # 凸輪桿 B-307（C51-2 p.272 圖）：長套管中段伸出往後拱的粗臂，臂端叉頭夾滾子；右端的耳以螺栓和壓簧接長桿，左端的短尾接起動彈簧。
    # 臂往後拱是因為直臂會切入凸輪 6（cam 299 度最深 1.5 吋）
    ry, rz = SE.roll(0)
    c0, c1 = P.CAM_X[6]
    xm = (c0 + .10, c1 - .10)
    fx = (FORK[0][0], FORK[1][1])
    arm = lambda *q: tuple(S + np.array(K.rot(q, 90 - SE.ARM_UP)))     # 臂的局部座標：(後, 沿支點→滾子) → 上位時的 (Y, Z)
    bow = np.array(g.spline([arm(*q) for q in ((.34, .28), (1.59, 1.01), (2.45, 2.28), (2.69, 3.95), (2.11, 5.49), (1.14, 6.50))], 5))
    neck = arm(1.32, 6.32)                                # 粗臂接叉頭處
    bt = np.gradient(bow, axis=0)
    bt /= np.linalg.norm(bt, axis=1)[:, None]
    bs = np.linspace(0, 1, len(bow))
    bh, bx = np.interp(bs, [0, .25, .6, 1], [1.05, .92, .84, .74]), np.interp(bs, [0, .2, .5, 1], [1.05, .82, .68, .72])
    xf = sum(fx) / 2
    lug = _bolt(-2.06)
    lw = math.atan2(lug[2] - pz, lug[1] - py)
    cl = add("RE_SECamLever", [g.cyl((-12.56, py, pz), (SE_JOINT - .03, py, pz), SLEEVE_R, 64), _ovals([(c, (-t[1], t[0]), h, xf - x, xf + x) for c, t, h, x in zip(bow, bt, bh, bx)]),
                               g.ex("x", g.hull_circles([(*neck, .72), (ry, rz, .62)]), *fx),
                               g.turned((-2.15, py + .45 * math.cos(lw), pz + .45 * math.sin(lw)), lug - (.30, 0, 0) - (-2.15, py + .45 * math.cos(lw), pz + .45 * math.sin(lw)),
                                        [(0, .62), (1.2, .50), (float(np.linalg.norm(lug - (.30, 0, 0) - (-2.15, py + .45 * math.cos(lw), pz + .45 * math.sin(lw)))), .30)], 32),
                               g.cyl(_bolt(-2.28), _bolt(-1.84), .56, 40)],
             (sum(xm) / 2, py, pz), parent=sh, cast=dict(fillet=.20, round_=.08, voxel=.09))
    A.cut(cl, g.hole((-13, py, pz), (SE_JOINT + 1, py, pz), r), g.box(SE_JOINT - .03, SE_JOINT + 1, py - 1.6, py + 1.6, pz - 1.6, pz + 1.6),
          g.ex("x", g.hull_circles([(ry, rz, 1.07), (ry - 2.5, rz - .3, 1.07)]), FORK[0][1], FORK[1][0]),
          *[g.ex("x", g.circle(ry, rz, 1.05, 48), *q) for q in ((fx[0] - .5, fx[0]), (fx[1], fx[1] + .5))],
          *[g.cyl((c0 - .12, *K.rot(P.CAM_AXIS, -a, (py, pz))), (c1 + .12, *K.rot(P.CAM_AXIS, -a, (py, pz))), 9.775, 360) for a in (SE.lever(284), SE.lever(290), SE.lever(294))])      # 臂根讓開凸輪 6 的最大半徑
    # 滾子銷 B-9：右端的翼片以 B-264 平頭螺絲鎖在叉頭右側
    v = np.array(neck) - (ry, rz)
    fs = np.array((ry, rz)) + v / np.linalg.norm(v) * .78
    pn = add("RE_SECamRollPin", g.union(g.cyl((fx[0] + .01, ry, rz), (fx[1] + .05, ry, rz), .25, 32, ch=.02), g.ex("x", g.hull_circles([(ry, rz, .27), (*fs, .22)]), fx[1] + .001, fx[1] + .10)), (fx[1], ry, rz), parent=cl, bevel=0)
    A.cut(cl, g.hole((fx[0] - .5, ry, rz), (fx[1] + .5, ry, rz), .2515))
    A.screw("RE_SECamRollPinScrew", .164, .3125, (fx[1] + .10, *fs), (-1, 0, 0), "flat", through=[pn], into=cl, parent=cl, hd=.30)
    ro = add("RE_SECamRoll", g.cyl((xm[0] - .02, ry, rz), (xm[1] + .02, ry, rz), SE.ROLL_R, 64, ch=.04, bore=.253), (sum(xm) / 2, ry, rz), parent=pn)
    A.drive(ro, "rx", "cam", lambda t: K.spin(6, t), np.arange(0, 361, 1.0))
    A.turn(ro, (1, 0, 0))
    A.cam(6, "DR_Cam06SecondElevator", ro, SE.ROLL_R)
    A.touch("RE_SECamRoll", "DR_Cam06SecondElevator", "第二升降滾子貼著凸輪 6", .05)
    # 調整螺栓 B-3 與壓簧 B-4（LMP Fig. 11-17 的 66–69、EP31 Fig. 3 #3）：凸輪桿的耳在前上、長桿的耳在後下，壓簧夾在兩耳之間；
    # 頭在凸輪桿的耳外側，螺帽 A-116 與鎖緊螺帽 B-205 在長桿的耳外側、朝後下方。滾子被凸輪抬起時，力由凸輪桿的耳經壓簧傳給長桿
    bolt = add("RE_SEBolt", g.union(g.cyl(_bolt(-2.30), _bolt(.62), .25, 28, ch=.04), g.nut_ring(_bolt(-2.281), -np.array((0, *BOLT_D)), .25, .315, .375)), _bolt(0), parent=cl, bevel=0)
    for nm, s, h in (("RE_SEBoltNut", -.037, .375), ("RE_SEBoltCheckNut", .340, .10)):
        add(nm, g.nut_ring(_bolt(s), (0, *BOLT_D), .25, h, .4375), _bolt(s), parent=bolt, bevel=0, minus=[g.hole(_bolt(s - 1), _bolt(s + 1), .2515)])
    A.cut(cl, g.hole(_bolt(-4), _bolt(0), .252), g.cyl(_bolt(-1.8385), _bolt(0), .58, 40), g.cyl(_bolt(-2.2805), _bolt(-5.2), .56, 40))      # 兩面銑平
    A.cut(lv, g.hole(_bolt(-1), _bolt(1), .262), g.cyl(_bolt(-.4815), _bolt(-2.9), .60, 40), g.cyl(_bolt(-2.8), _bolt(-6.0), .56, 40), g.cyl(_bolt(-.0385), _bolt(1.6), .58, 40))
    A.spring("RE_SECushionSpring", cl, _bolt(-1.837), lv, _bolt(-.483), .875, .1875, 5, {}, ends="closed")
    _start_spring(A, cl)


# 起動彈簧：左支架上的座中心（Y, Z）、螺栓中心 X、凸輪桿尾臂的半徑與上位方向角。
# 實機左側照看得到彈簧座在左支架內側約 (−14, 13.5, 21.7)、往後上方斜；X 讓開凸輪 2 左面
START = dict(seat=(14.0, 21.9), x=-14.25, r=2.9, at=282.0, cap=1.07, bolt=14.92)       # 螺栓長 14 1/4、連帽約 15.5：C51-2 p.272 圖以 B-238 自由長 13 為比例尺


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
# 連桿 26（G-1269，C51-2 pp.274–275 列 Model 31、32；LMP Figs. 4-17、11-17）：方框，下端兩腳接鉸銷 111，兩側的耳往後伸出，
# 耳上有接長桿的孔和止動銷的 C 形缺口。下位時框近乎直立，上位時往後倒平、耳在框下面，所以從分類器導軌下面走得過去。
LEG = ((.22, .52), (2.08, 2.38))                      # 連桿兩側板的 X（wp_front 的兩耳外緣寬 2.36；右邊再寬，下位時會碰到間隔楔 pawl）
LINK_TILT = 21.0                                      # 上位時框面離水平的角度


def _frame(s, d=0.0):
    """連桿框上的點（上位，相對鉸銷 111 的 (y, z)）：s 沿框面往後上方，d 由框的前（上）面往耳的方向量。"""
    c, n = math.cos(math.radians(LINK_TILT)), math.sin(math.radians(LINK_TILT))
    return np.array((s * c + d * n, .42 + s * n - d * c))


def _stop_pin():
    """止動銷 B-13 的中心（裝在桿頭後面的圓轂；上位世界座標）。"""
    return np.array(SE.PIN) + _frame(2.95, 1.20)


LUG24 = (.14, .66)                                    # 厚耳兩面離螺絲 24 下端的距離
TAIL = tuple(np.array(SE.PIN) + _frame(3.50, .25) - np.array(SE.TOP))      # 連桿後段 71（框頂端的下側）：相對長桿端銷（上位）
TAIL_R = .09
LINK_HOOK = ((-.38, -.05, .09), (-.11, -.04, .06), (0, .075, .05), (.085, .02, .04), (.085, -.04, .025))       # 連桿上掛彈簧 27 的耳：(沿彈簧往下, 往長桿, 半徑)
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
    nt = (.395, 1.335)                                    # 下導座的寬與位置：實機三張照片交會 X .41–1.32，殘差 .01
    X0, X1 = a + .94, 3.60
    out = [(X0, -.60), (nt[0], -.60), (nt[0], -.392), (nt[1], -.392), (nt[1], -.60), (X1, -.60), (X1, .52), *[(x, y) for x0, x1 in LEG[::-1] for x, y in ((x1 + .05, .52), (x1 + .05, -.26), (x0 - .05, -.26), (x0 - .05, .52))], (X0, .52)]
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
    # 連桿 26（G-1269）：兩側板、上下橫條圍成方框，耳在框後面；框頂端的下側是入座凸塊 71
    w = lambda u, v=0.0: tuple(pn + _frame(u, v))
    stop = _stop_pin()
    cr = K.rot(tuple(stop), -SE._k()[5], SE.TOP)          # 彈簧把連桿拉到底時，止動銷在連桿上的位置＝缺口的底
    prof = [[(*pn, .11), (*w(.35, .14), .14)], [(*w(.35, .14), .14), (*w(3.61, .14), .14)], [(*w(1.7, .14), .14), (*w(2.2, .85), .27), (*w(2.95, 1.15), .28), (*cr, .27), (*w(3.2, .14), .14)]]
    s = [g.ex("x", g.hull_circles(q), *x) for q in prof for x in LEG]
    pq = lambda u0, u1, v0, v1: g.ccw([w(u0, v0), w(u1, v0), w(u1, v1), w(u0, v1)])
    s += [g.ex("x", pq(.55, 1.15, .0, .20), LEG[0][0] + .01, LEG[1][1] - .01), g.ex("x", pq(3.30, 3.74, .0, .27), LEG[0][0] + .01, LEG[1][1] - .01)]
    s.append(g.ex("x", g.hull_circles([(*(tp + TAIL), TAIL_R), (*w(3.3, .15), .12)]), LEG[1][0] + .02, LEG[1][1] + .34))
    lk = add("RE_SEBarLink", g.union(*s), (XSE, *SE.TOP), parent="RE_SELever", bevel=0)
    # 止動銷的缺口：以長桿端銷為圓心的弧形槽，底在彈簧拉到底的位置，另一頭開口朝下
    arc = [np.array(K.rot(cr, -q, SE.TOP)) for q in np.linspace(0, 62, 32)]
    ro_, ri_ = ([tuple(tp + (q - tp) * (1 + k * .126 / np.linalg.norm(q - tp))) for q in arc] for k in (1, -1))
    A.cut(lk, g.hole((-1, *SE.TOP), (4, *SE.TOP), PIN_TOP / 2 + .002), g.hole((-1, *SE.PIN), (4, *SE.PIN), PIN_LOW / 2 + .001),
          g.hole((-1, *cr), (4, *cr), .126), g.ex("x", g.ccw(ro_ + ri_[::-1]), -1, 4))
    A.drive(lk, "rx", "cam", SE.link, KS)
    A.turn(lk, (1, 0, 0))
    A.joint(lk, "RE_SELever", (LEG[0][1], *SE.TOP), "連桿 26 × 長桿 25（銷 G-2053）")
    A.joint(lk, pl, (LEG[0][1], *SE.PIN), "連桿 26 × 板 28（鉸銷 111）")
    A.cut(pl, g.hole((X0 - .1, *SE.PIN), (.07, *SE.PIN), PIN_LOW / 2 + .001))              # 銷由左端插入
    A.pin("RE_SEHingePin", PIN_LOW, (.06, *SE.PIN), (.06 + 2.406, *SE.PIN), through=[pl], parent=pl, fit=.001)
    A.pin("RE_SELinkPin", PIN_TOP, (LEG[0][0] - .02, *SE.TOP), (LEG[1][1] + .02, *SE.TOP), parent="RE_SELever")
    A.pin("RE_SELinkStopPin", .25, (XSE - 2.375 / 2, *stop), (XSE + 2.375 / 2, *stop), parent="RE_SELever")
    A.touch("RE_SELinkStopPin", lk.name, "止動銷 B-13 頂著連桿缺口的底", .05)
    # 彈簧 27（G-183）：連桿框頂端下側的耳 → 沿長桿背面 → 鎖在長桿背面凸台的螺紋鉤 G-139（LMP p.235、Fig. 11-17；C51-2 pp.272–273），把連桿往後拉到止動銷。
    # 彈簧的端圈在 X 與彈簧軸所在的面內；連桿的耳是垂直於 X 的薄片，開口朝後上方；螺紋鉤彎在垂直於 X 的面內
    q0, qa = _on_lever(6.2, 1.12), pn + _frame(3.55, .55)      # 偏 1.12：再小，彈簧離垂直不到 26 度，g.basis 換參考軸，端圈會轉 90 度
    assert abs((q0 - qa)[1]) < .9 * np.linalg.norm(q0 - qa)
    xq = XSE
    sd = (q0 - qa) / np.linalg.norm(q0 - qa)              # 沿彈簧往下；sn 垂直於它、朝前下方（朝長桿）
    sn = np.array((sd[1], -sd[0]))
    at = lambda p, a, b: tuple(p + sd * a + sn * b)
    A.fuse(lk, *[g.ex("x", g.hull_circles([(*at(qa, *u[:2]), u[2]), (*at(qa, *v[:2]), v[2])]), xq - .04, xq + .04)
                 for u, v in zip(LINK_HOOK[:-1], LINK_HOOK[1:])])
    slot = [at(qa, a, b) for a, b in ((-.055, 0), (-.055, -.37), (.055, -.37), (.055, 0))]
    A.cut(lk, g.hole((xq - 1, *qa), (xq + .1, *qa), .055), g.ex("x", g.ccw(slot), xq - .1, xq + .1))
    # 螺紋鉤 G-139：鉤彎托住彈簧端圈，桿身沿彈簧軸鎖進長桿背面的凸台
    rj, rw = .07, .04
    A.fuse("RE_SELever", g.ex("x", g.hull_circles([(*at(q0, .50, 0), .15), (*_on_lever(6.9, .3), .25)]), xq - .16, xq + .16))
    c = rj - rw - .0225 - .002
    J = [(.72, 0), (.24, 0), (.12, rj), (c, rj)] + [(c - rj * math.sin(q), rj * math.cos(q)) for q in np.radians(np.arange(15, 161, 14.5))]
    hk = add("RE_SELinkSpringHook", g.rod([(xq, *at(q0, a, b)) for a, b in J], rw), (xq, *q0), parent="RE_SELever", bevel=0)
    A.cut("RE_SELever", g.hole((xq, *at(q0, .2, 0)), (xq, *at(q0, .8, 0)), rw + .0005))
    A.out(hk, (0, *-sd))
    sp = A.spring("RE_SELinkSpring", lk, (xq, *qa), hk, (xq, *q0), .330, .045, 66, {"cam": KS})
    A.route(sp, [(0, *(sd * .022)), (0, *(sn * -1.6)), (-1, 0, 0)])       # 先離開鉤底（.020–.024 之間兩端都不擦），往後上方退出兩端的開口，越過螺絲 24 的頭再往左拿開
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
    # 螺絲 24（G-910）與螺帽 B-237：鎖在長桿頭下面的厚耳（LMP Fig. 4-17、p.236；C51-2 pp.272–273），轉它調下端高度
    sc = lambda s: np.array((ADJ_X, *_adjust(0.0, s)))
    su = (sc(1) - sc(0)) / np.linalg.norm(sc(1) - sc(0))
    A.screw("RE_ReleasingAdjustScrew", .25, 1.75, sc(1.75), -su, "fil", into="RE_SELever", parent="RE_SELever")
    A.add("RE_ReleasingAdjustNut", g.nut_ring(sc(LUG24[1] + .001), su, .25, .25, .25), sc(LUG24[1]), parent="RE_SELever", bevel=0, minus=[g.hole(sc(0), sc(2), .126)])
    A.touch("RE_ReleasingAdjustScrew", "RE_ReleasingLever", "第二升降坐到底時螺絲壓下釋放桿", .05)
    # 下導座 35：裝在移轉通道前板頂上，舌片進板 28 前緣的缺口
    # 延伸板 D-3147：X −1.72…4.17、Z 46.24…47.84（四張照片交會，殘差 .01–.03），正面與前板的凸邊齊平；兩支大頭螺絲（頭徑 .64）鎖在前板裡的螺紋套圈，可以上下調
    f0, f1 = YL + EXT[0], YL + EXT[1] - .001
    zs, xs = 46.80, (-1.27, 3.76)
    ad = add("RE_SEAdjustPlate", g.ex("y", g.fillet([(-1.72, 46.24), (-.98, 46.24), (-.90, 46.36), (3.16, 46.36), (3.28, 46.24), (4.17, 46.24), (4.17, 47.84), (-1.72, 47.84)], [.04] * 8), f0, f1), (XSE, YL - .92, 47.0), parent="RE_ChannelFront", bevel=0)
    # 左右兩個凹面：上、左、右留邊，下面開到板緣；螺絲處是圓耳座，中間是導座的直座
    dish = [g.ex("y", g.fillet([(a, 46.0), (b, 46.0), (b, 47.57), (a, 47.57)], [0, 0, .14, .14]), f0 - 1, f0 + .05) for a, b in ((-1.42, nt[0] - .06), (nt[1] + .06, 3.87))]
    A.cut(ad, *[g.cut(m, *[g.ex("y", g.hull_circles([(x, zs, .36), (x + (-1 if x < 0 else 1), zs - .3, .5)]), f0 - 2, f1) for x in xs]) for m in dish])
    for x in xs:
        w = add("RE_SEAdjustPlateBushing", g.cyl((x, f1 + .001, zs), (x, f1 + .20, zs), .1875, 32, bore=.126), (x, f1 + .1, zs), parent="RE_ChannelFront", bevel=0)
        A.cut("RE_ChannelFront", g.cyl((x, YL - 1, zs), (x, f1 + .2005, zs), .188, 32), g.hole((x, YL - 1, zs), (x, YL - .3, zs), .14))
        A.screw("RE_SEAdjustPlateScrew", .25, .50, (x, f0, zs), (0, 1, 0), "round", through=[ad], into=w, parent=ad, hh=.13, hd=.64)
    A.pin("RE_SEAdjustPlateDowel", .125, (3.52, f0 + .02, 46.50), (3.52, f0 + .02 + 11 / 32, 46.50), through=[ad, "RE_ChannelFront"], parent="RE_ChannelFront", fit=.0005)      # G-397：D-3147、D-6688 圖版右螺絲孔左下的小孔
    # 下導座 D-1587：高高往上伸的折彎件，頂端 Z 50.19（三張照片交會，殘差 .02–.03），比延伸板高 2.35；寬由 .91 收到 .68。
    # 上段的背面由第二升降板 28 的缺口往上、往前斜，把降下來的板導進缺口；下段薄，一支螺絲 D-5247 鎖在延伸板的直座
    n0, n1, zg, zt = nt[0] + .012, nt[1] - .012, 50.19, ZT + 1.482
    side = [(YL - 1.30, 46.39), (f0 - .001, 46.39), (f0 - .001, zt), (YL - .402, zt), (YL - .402, ZT + 1.80), (YL - .66, zg), (YL - 1.30, zg)]
    lg = add("RE_SELowerGuide", g.common(g.ex("x", g.ccw(side), n0, n1), g.ex("y", g.fillet([(n0, 46.39), (n1, 46.39), (n1, zt), (n1 - .08, zg), (n0 + .15, zg), (n0, zt)], [.03, .03, 0, .08, .08, 0]), YL - 2, YL)),
             (XSE, YL - .6, zt), parent=ad, bevel=0)
    gx = sum(nt) / 2
    A.screw("RE_SELowerGuideScrew", .25, .625, (gx, YL - 1.30, 47.23), (0, 1, 0), "fil", through=[lg], into=ad, parent=lg, hh=.12, hd=.38)
    A.cut("RE_ChannelFront", g.hole((gx, YL - 1, 47.23), (gx, YL - .60, 47.23), .14))
    # 上導座 G-1354（C51-2 p.276）：橫板以兩支 G-152、兩支定位銷 G-2015 裝在分類器梁左臂的背面，中間一支臂往下、往後彎，
    # 臂端的斜面在連桿後段 71 下方，最後幾度把連桿推回入座角；另一支短指頂掣子柱塞
    from . import m09_distributor as DI
    ya = DI.Y_ARM + DI.S[1] + .002 - hy                   # 梁左臂背面（局部 y）
    rp = [tuple(q) for q in _seat_ramp() if q[0] > .75 * SE.LINK[0] + .5]      # 斜面只做後段：前面的部分會擋住還在路上的零件
    d = np.array(rp[-1]) - rp[-2]
    rp.append(tuple(rp[-1] + d / np.linalg.norm(d) * .12))
    y0, z0, y1, z1 = *rp[0], *rp[-1]
    rp = [*rp, (y1, z1 - .24), (y0, z0 - .24)]
    c = LEG[1][1] + .06
    xl = (LEG[1][1] + .38, LEG[1][1] + .71)               # 臂的 X：在 71 右端的外側
    yw = ye - SP_STROKE + .001                            # 頂柱塞的固定面
    ug = add("RE_SEUpperGuide", g.union(g.box(-.05, xl[1], ya, ya + .30, 4.65, 5.60), g.ex("x", g.thick([(ya + .15, 5.0), (ya + .15, 3.55), (y0 - .05, z0 - .12), (y1 - .02, z1 - .13)], .298, .35, cap="flat"), *xl),
                                        g.ex("x", g.ccw(rp), c, xl[1] - .002), g.box(xl[0], xl[1], ya + .002, ya + .296, 2.36, 4.2), g.box(xl[0] + .002, xg + .12, ya + .004, ya + .29, 2.40, 2.72),
                                        g.box(xg - .12, xg + .119, yw, ya + .28, zp - .06, 2.70)).move(*o), (1.5, hy + 1.0, hz + 5.1), parent="DI_Beam", bevel=0)
    A.touch(ug.name, lk.name, "斜面把連桿後段推回入座角", .05)
    yb = hy + ya + .30
    for x in DI.UG_SX:                                    # G-152 3/8-16 × 1、墊圈 H-352：由後面鎖進梁左臂
        w = add("RE_SEUpperGuideWasher", g.cyl((x, yb + .001, DI.UG_SZ), (x, yb + .0635, DI.UG_SZ), .375, 32, bore=13 / 64), (x, yb, DI.UG_SZ), parent=ug, bevel=0)
        A.screw("RE_SEUpperGuideScrew", .375, 1.0, (x, yb + .0645, DI.UG_SZ), (0, -1, 0), "hex", through=[w, ug], into="DI_Beam", parent=ug)
    for x in DI.UG_DX:
        A.pin("RE_SEUpperGuideDowel", .205, (x, yb - .01, 75.30), (x, yb - .01 - .875, 75.30), through=[ug, "DI_Beam"], parent="DI_Beam", fit=.001)


# ── 第二升降安全 pawl（凸輪 10 外帶圓周上的小凸輪片推開） ──────────
# LMP Fig. 11-17 的 72–76、p.244：支點在下端，長臂直立在長桿轂的前面；凸輪片把短臂的圓腳往後推，長臂就往前讓開。
AX = P.CAM_AXIS
SP = PAWL_LUG                                         # 支點 (Y, Z)＝右支架彎臂下緣的小轂（EP31 Fig. 2）。離凸輪軸心要 8.50 以上：停機、安全掣子前端掃到 8.23
SP_RIM = 7.90                                         # 凸輪 10 外帶的外半徑（m10.BAND10）
SP_NR = .22                                           # 圓腳半徑
_n = math.atan2(SP[1] - AX[1], SP[0] - AX[0]) - math.radians(7.4)      # 圓腳的方位：在支點下方，凸輪片往外推時長臂才會往前
SP_NOSE = tuple(np.array(AX) + (SP_RIM + SP_NR + .022) * np.array((math.cos(_n), math.sin(_n))))      # 圓腳中心：平時離外帶圓周 .022
SP_OPEN = 7.6                                         # 推開角：長桿轂上的凸起（半徑 1.85）要能從鉤後面通過
SP_X = (SE_LEVER_X1 - .96, SE_LEVER_X1 - .06)         # 長臂：對著長桿轂右端上的凸起；左面要在掣子（到 X 4.09）的右邊
SP_BAR = tuple(np.array(AX) + 8.58 * np.array((math.cos(_n), math.sin(_n))))       # 圓腳與轂之間的橫桿（半徑 .25）：從掣子掃過的圓外面跨過去
SP_EAR = (PAWL_LUG_X[0] + .03, PAWL_LUG_X[1] - .03)   # 右支架彎臂下緣的小轂，兩面各銑 .03
SP_HUB = (2.80, SP_EAR[0] - .03)                      # 轂：左端到翼形銷 B-20（長 5 1/4）的開口銷；掣子的 X 範圍內側削到半徑 8.27
SN_X = (1.98, 2.72)                                   # 圓腳：掣子的左邊
SP_CAM_X = (1.98, 2.68)                               # 凸輪片
_f_sp = K.T("safety_pawl_se")


def f_sp(t):
    """凸輪片推開的比例。長臂回程（約 301–320 度）把 pawl 頂開的那一段不是凸輪推的，由 safety_pawl() 的接觸幾何決定。"""
    return _f_sp(t) if t < SE_RISE else 0.0


# 鉤（長臂頂端往後伸的部分）與轂上的凸起，都是相對第二升降軸心的 (Y, Z)，正常位置。
# 鉤在支點後面約 .4，頂面往後升高 3 度：長桿壓下來時把鉤往轂的方向帶，不會自己滑開。凸起平時離鉤 .10，凸輪推開 pawl 時才不必先抬起長桿。
# 鉤的底面斜 40 度：長臂回程時凸起由下面把鉤往前推開
_ST = math.tan(math.radians(3.0))
TIP = [(SE.PIVOT[0] + a, SE.PIVOT[1] + b) for a, b in [(-1.20, .88), (-2.40, .88 - 1.2 * _ST), (-2.40, .06), (-1.88, .06), (-1.20, .62)]]
_tf = lambda y: .98 + _ST * (y + 1.20)                # 凸起的底面：與鉤的頂面平行，相隔 .10
TOOTH = ([(-1.64, _tf(-1.64)), (-.55, _tf(-.55)), (-1.40, 1.17)], [(-.93, .45), (-.47, .88), (-.55, _tf(-.55)), (-1.12, _tf(-1.12))])      # 兩塊凸多邊形


def _tooth(t, a=None):
    """長桿轂上的凸起（LMP 72）在凸輪角 t（或長桿轉角 a）時的兩塊輪廓 (Y, Z)。"""
    a = SE.lever(t) if a is None else a
    return [[tuple(K.rot((SE.PIVOT[0] + y, SE.PIVOT[1] + z), a, SE.PIVOT)) for y, z in q] for q in TOOTH]


def _push(t, a=None):
    """凸起把鉤往前推開的角度；不碰時 0。"""
    return -_clear([TIP], np.array(SP), _tooth(t, a), -1, top=16.0)


@lru_cache(None)
def _held(t):
    """pawl 由開的一側往回靠，靠到凸起時的角度；一路都碰不到就是 0。

    和 _push() 不同：凸起升過鉤頂之後，關到底已經有空間，但鉤的後緣在半途比較高，仍被凸起的底面擋著。
    """
    T = _tooth(t)
    hit = lambda a: _clear([[tuple(K.rot(q, a, SP)) for q in TIP]], np.array(SP), T, -1, top=16.0) != 0
    for a in np.arange(5.6, 0, -.05):
        if hit(a):
            lo, hi = a, a + .05
            for _ in range(32):                           # 要很準：Curve.sample 以 1e-4 度的差分取斜率，粗的二分會變成假的斜率
                m = (lo + hi) / 2
                lo, hi = (m, hi) if hit(m) else (lo, m)
            return float(hi)
    return 0.0


@lru_cache(None)
def _slip():
    """長臂回程時凸起完全讓開的角度，與那一刻 pawl 還開著幾度；之後靠自己的重量落回。"""
    last = 0.0
    for t in np.arange(SE_RISE + 28, SE_END, .05):
        a = _held(float(t))
        if last > 1.0 and a == 0.0:
            lo, hi = float(t) - .05, float(t)
            for _ in range(24):
                m = (lo + hi) / 2
                lo, hi = (m, hi) if _held(m) else (lo, m)
            return lo, _held(lo)
        last = a
    raise ValueError("長桿轂上的凸起沒有通過安全 pawl 的鉤")


@lru_cache(None)
def _settle():
    """落回所需的凸輪角：重心在支點後 .47、上 2.36，迴轉半徑平方約 11（由外形估，C），加 15 % 摩擦；轉速同 _fall()。"""
    a = math.radians(_slip()[1])
    arm = .47 - 2.36 * math.sin(a / 2)                    # 半途時重心的水平力臂
    return math.sqrt(2 * a * 11.0 / (386.0 * arm)) * 360 / 9.47 * 1.15


@lru_cache(None)
def safety_pawl(t):
    """搖桿轉角（正＝長臂往前讓開）：凸輪片推開，或長臂回程時被凸起推開、再自由落回。"""
    a = max(SP_OPEN * f_sp(t), _push(t))
    if t > SE_RISE + 28:
        t0, a0 = _slip()
        k = (t - t0) / _settle()
        a = max(a, _held(t) if k < 0 else a0 * (1 - k * k) if k < 1 else 0.0)
    return a


def _safety(A):
    x0, x1 = SP_X
    sy, sz = SE.PIVOT
    ex = lambda q, a, b: g.ex("x", g.ccw(q), a, b)
    polar = lambda r, w, c=SE.PIVOT: (c[0] + r * math.cos(math.radians(w)), c[1] + r * math.sin(math.radians(w)))
    # 凸起先鑄得大一點，再加工到 TOOTH 的輪廓（鑄造圓角會吃掉尖角，鉤就碰不到）
    tx = (x0 + .06, x1 - .06)
    A.fuse("RE_SELever", ex([polar(r, w) for r, w in ((.80, 112), (1.35, 112), (2.0, 136), (2.0, 158), (1.10, 160), (.80, 160))], tx[0], tx[1]))
    zone = ex([polar(1.10, w) for w in range(105, 176, 5)] + [polar(2.5, w) for w in range(175, 104, -5)], tx[0] - .3, tx[1] + .3)
    (a, b, c), (d, e, _, f) = _tooth(0, 0.0)              # 兩塊共用一段邊：併成一個輪廓再切，才不會留下重疊的面
    A.cut("RE_SELever", g.cut(zone, ex([d, e, b, c, a, f], *tx)))
    # pawl B-331（C51-2 p.276 圖）：長轂，右端立著長臂，左端下方是推開用的圓腳，臂中段右側有一支短柱
    arm = g.cut(ex(g.thick(g.spline([SP, (SP[0] + .70, SP[1] + 1.2), (SP[0] + 1.05, SP[1] + 2.5), (sy - 1.55, sz - 1.7), (sy - 1.90, sz - .36), (sy - 1.94, sz + 1.14)]), [.90, .96, 1.0, .90, .90, 1.02]), x0, x1),      # 往後拱：重心要在支點後面，才會自己回位
                g.cyl((x0 - 1, sy, sz), (x1 + 1, sy, sz), max(math.hypot(*q) for p in TOOTH for q in p) + .05, 96),      # 長臂在下位時，凸起停在這塊凹處
                ex([(sy - 4, TIP[1][1] - 1.6 * _ST), (sy - .9, TIP[0][1] + .3 * _ST), (sy - .9, sz + 3), (sy - 4, sz + 3)], x0 - 1, x1 + 1))
    ny, nz = SP_NOSE
    pw = A.add("RE_SESafetyPawl", g.union(arm, ex(TIP, x0 + .001, x1 - .001), g.cyl((SP_HUB[0], *SP), (SP_HUB[1], *SP), .44, 40),
                                          g.ex("x", g.hull_circles([(*SP, .38), (*SP_BAR, .25)]), SP_HUB[0] + .001, SP_HUB[0] + .42), g.cyl((SN_X[0] + .001, *SP_BAR), (SP_HUB[0] + .3, *SP_BAR), .25, 32),
                                          g.ex("x", g.hull_circles([(*SP_BAR, .249), (ny, nz, SP_NR)]), *SN_X),
                                          g.turned((x1 - .3, SP[0] + 1.02, SP[1] + 2.6), (1, 0, 0), [(0, .34), (.3, .32), (.80, .20), (.86, .16)], 28)),
               (sum(SP_X) / 2, *SP), parent="FR_CamBracketR", bevel=0)
    A.cut(pw, g.hole((SP_HUB[0] - 1, *SP), (SP_HUB[1] + 1, *SP), .252), g.cyl((2.76, *AX), (4.15, *AX), 8.27, 360))
    k = np.unique(np.concatenate([K.knots("safety_pawl_se", "second_elevator", step=1.0), np.arange(SPM[0][0] + 4, SPM[1][1] + 5, .25), np.arange(SE_RISE + 12, SE_END + 3, .25), (_slip()[0], _slip()[0] + _settle())]))
    A.drive(pw, "rx", "cam", safety_pawl, k)
    A.turn(pw, (1, 0, 0))
    # 翼形銷 B-20（1/2×5 1/4）：由右往左穿過右支架彎臂下緣的小轂（m11_base），翼片以 BB-148 鎖在小轂右面，左端開口銷 C-123
    br, (e0, e1) = "FR_CamBracketR", SP_EAR
    d = np.array((-1.0, .15))
    ws = np.array(SP) + d * .62 / np.linalg.norm(d)
    A.cut(br, g.ex("x", g.hull_circles([(*SP, .50), (*ws, .24)]), e1, e1 + 1.5), g.cyl((e0 - .8, *SP), (e0, *SP), .56, 40))          # 小轂兩面銑平
    pn = A.add("RE_SESafetyPawlPin", g.union(g.cyl((e1 + .10 - 5.25, *SP), (e1 + .05, *SP), .25, 32, ch=.03), g.ex("x", g.hull_circles([(*SP, .27), (*ws, .19)]), e1 + .001, e1 + .10)), (e1, *SP), parent=br, bevel=0)
    A.cut(br, g.hole((e0 - .5, *SP), (e1 + .5, *SP), .252))
    A.screw("RE_SESafetyPawlPinScrew", .164, .3125, (e1 + .101, *ws), (-1, 0, 0), "round", through=[pn], into=br, parent=br, hh=.09, hd=.28)
    xc = SP_HUB[0] - .11
    A.pin("RE_SESafetyPawlCotter", 5 / 32, (xc, SP[0], SP[1] - .375), (xc, SP[0], SP[1] + .375), through=[pn], parent=pn, ch=.01)
    A.touch("RE_SESafetyPawl", "RE_SELever", "鉤擋住長桿轂上的凸起", .05)
    # 凸輪片：外形由圓腳的路徑包絡得出，貼在凸輪 10 外帶的圓周上
    _, rho = K.radial_profile(lambda t, cam=False: K.rot(SP_NOSE, SP_OPEN * f_sp(t), SP), SP_NR + .012, 1440)
    if rho.max() > 8.33:
        raise ValueError(f"DR_SafetyPawlCam 外半徑 {rho.max():.3f} 會碰到驅動軸")
    i = np.nonzero(rho > SP_RIM + .025)[0]                 # 兩端留 .025 厚，不收成刀口
    if i[-1] - i[0] > 900:                                # 跨過 0 度
        i = np.where(i > 720, i - 1440, i)
    span = np.arange(i.min(), i.max() + 1)
    out = [polar(rho[q % 1440], q * .25, AX) for q in span] + [polar(SP_RIM + .001, q * .25, AX) for q in span[::-1]]
    pc = A.add("DR_SafetyPawlCam", ex(out, *SP_CAM_X), (sum(SP_CAM_X) / 2, *AX), parent="DR_Cam10Delivery", bevel=0)
    A.touch("DR_SafetyPawlCam", "RE_SESafetyPawl", "凸輪片推開安全 pawl", .05)
    return pc


@lru_cache(None)
def _caught():
    """安全 pawl 沒有推開時，長臂轉多少度後凸起碰到鉤。"""
    hit = lambda a: _push(0, a) != 0.0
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
    _fe_guide(A)
    _channel_fittings(A)
    _spaceband(A)
    _slide_guide(A)
    _second(A)
    _second_bar(A)
    _safety(A)
    _oil(A)
