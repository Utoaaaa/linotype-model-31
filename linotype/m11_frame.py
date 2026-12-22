"""11 機架與護蓋：底座、立柱、右側兩件支座、拱架、面板架、凸輪軸支架、軸承座、護蓋與小件。

分件依 EP31 步驟 1–30：
  FR_Column              立柱（左側箱形）：各桿軸、模滑座滑道、夾口鎖柱都在這裡
  FR_ElevSupport         #15 升降軸托架支座：坐在底座右臂上
  FR_ElevBracketSupport  #18 升降軸托架的承座：鎖在 #15 的兩個座面上
  FR_DistSupport         #12 分類器托架支座：坐在底座右臂右端，前接面板架、上接拱架，並承住中間軸右端
  FR_Arch                #25 分類器托架（拱架）：左腳鎖立柱後面，右腳鎖 #12
  FR_FacePlate           面板架：左邊兩支螺絲鎖立柱，右下一支鎖 #12
外形由 LINE49、EP31 p.3 與 Fig. 1、2、6、8、11、C51-1 p.220、三張實機照片以校正相機量得，讀值與誤差見
research/notes/11；緊固件規格見 research/notes/10（Model 5 安裝說明，最高 B 級）。
鑄件以「重疊實體 → 距離場圓角 → 切加工面」建立，其他機構用 A.fuse／A.pad／A.cut 在這些鑄件上加自己的
凸台、座面與孔。底座圖（EP31 p.3）的座標以 P.PLAN0 平移到模型座標。
"""
import math

import numpy as np

from . import geom as g
from . import params as P

# 以下兩表為底座圖座標（原點在圓環中心的地面）
FEET = {"RL": (-14.75, 13.75), "FL": (-13.75, -11.0), "RR": (26.5, 18.375), "FR": (26.5, -16.375)}
FOOT_R = 1.30
# 各腳立腹板的上緣輪廓 (s, z)：由腳端到腰部再往上到台面。FR、FL 由 LINE49 反算；RR、RL 由可見段補齊
WEB = {
    "FR": [(30.1, 2.3), (28.6, 3.9), (26.7, 5.1), (24.6, 5.75), (21.8, 5.6), (18.8, 6.4), (16.5, 7.65), (15.2, 9.5),
           (15.25, 11.6), (15.5, 12.8), (15.5, 19.2)],
    "RR": [(31.3, 3.5), (29.8, 5.3), (27.1, 7.15), (24.5, 7.8), (21.6, 8.2), (18.0, 9.2), (15.6, 11.0), (14.6, 13.4),
           (14.2, 19.2)],
    "FL": [(16.4, 2.3), (15.8, 2.85), (14.7, 4.0), (13.1, 5.0), (11.9, 6.3), (11.1, 8.1), (10.85, 9.9), (11.3, 11.6),
           (12.0, 13.0), (12.0, 19.2)],
    "RL": [(19.0, 3.6), (17.6, 4.4), (15.8, 5.4), (14.0, 7.2), (13.0, 9.6), (13.0, 12.5), (14.0, 14.6), (14.0, 19.2)],
}

# 以下都是模型座標
TOP, ARM = P.BASE_TOP, P.ARM_TOP
C = P.COL
VY, VZ = P.VISE_SHAFT
VISE_X = (-12.10, 2.40)             # 兩個夾口架軸承座的中心 X
FE_BRG = ((-18.35, -16.45), (9.20, 11.10))      # 第一升降臂軸的兩個軸承（底座後臂）
SPRING_AT = ((-10.05, 11.9), (-0.85, 12.0))     # 齊行、夾口閉合彈簧座中心
SPRING_SEAT = 4.90
ARM_X = (15.85, 32.40)              # 右臂墊高段
ARM_Y = (-11.00, -0.97)
P_TR, P_DL, P_SB = (8.50, 32.40), (5.60, 25.60), (6.10, 19.90)     # 與 kin.TR／DL 的軸心一致（build 時核對）

# 面板架的三個鎖點（X, Z）：右、左下由照片與 C51-1 p.220 量得。左上（D-361，5/8×3，C51-1 p.221）在立柱左前上角的長凸台：
# EP31 Fig. 2 量得 Z 44.0、半徑約 .45；X 由左壁位置與移轉長桿的淨空決定，C 級
FP_X = (-11.10, 27.52)              # 面板架左右緣
FP_RH, FP_RH_PIN = (25.92, 32.70), (26.93, 32.28)
FP_LL = (1.94, 34.27)
FP_UL, FP_UL_PIN = (1.70, 44.06), (1.70, 42.90)
FP_UL_Y = -14.20                    # 左上鎖點的接合面 C：照片約 −13.4，但 2 3/8 吋的定位銷（EP5）要能進到立柱
FP_UL_R = (0.44, 0.34)              # 螺絲、定位銷凸台半徑：右緣離移轉長桿 .12
VISE_STUD_R = (1.25, 33.60)         # 右夾口鎖柱軸心（柱本身屬模組 05）

# 拱架腿在各高度的前、後緣（Y, Z）：三張照片的輪廓平滑後
LEG_F = [(-1.92, 40.0), (-1.80, 46.6), (-1.72, 51.0), (-1.60, 57.4), (-1.45, 62.9), (-1.20, 67.0), (-0.95, 71.6), (-0.92, 78.0)]
LEG_R = [(0.70, 40.0), (0.80, 41.4), (0.95, 43.6), (1.27, 45.4), (1.66, 46.5), (2.36, 47.8), (3.03, 49.0), (3.48, 51.0), (3.59, 53.0),
         (3.52, 55.0), (3.28, 57.7), (2.98, 60.0), (2.86, 63.0), (2.80, 65.1), (2.62, 68.1), (2.50, 71.6), (2.45, 73.6),
         (P.ARCH_BACK, 75.3), (P.ARCH_BACK, 78.0)]
LEG_XO = (5.95, 33.95)              # 左、右腿外側面
ARCH_X_IN = (7.75, 32.50)           # 左、右腿內面
LEG_XR = [(32.60, 40.0), (32.60, 55.5), (32.03, 57.0), (32.05, 59.0), (32.21, 60.8), (32.34, 61.9), (32.50, 63.3), (32.50, 78.0)]
ARCH_TOP = 77.40
FOOT_Z = 40.35                      # 拱架右腳坐在 #12 頂面的高度


def _tab(t, z):
    return float(np.interp(z, [p[1] for p in t], [p[0] for p in t]))


def arch_y(z):
    """拱架腿在高度 z 的前、後緣 Y。"""
    return _tab(LEG_F, z), _tab(LEG_R, z)


def _polar(k):
    x, y = FEET[k]
    return math.hypot(x, y), math.degrees(math.atan2(y, x))


def _loft_x(st):
    """沿 +X 的矩形截面放樣：st = [(s, 半寬, z0, z1), …]。"""
    return g.loft([[(s, -w, a), (s, w, a), (s, w, b), (s, -w, b)] for s, w, a, b in st])


# ── 底座 ─────────────────────────────────────────────────────
def base():
    sp = [g.revolve([(0, 1.35), (5.9, 1.35), (5.9, 15.8), (6.7, 17.9), (7.6, 19.2), (0, 19.2)], 96),
          g.revolve([(0, 1.25), (6.85, 1.25), (6.85, 1.95), (0, 1.95)], 96)]
    for k in FEET:
        S, a = _polar(k)
        web = [(1.0, 1.35), (S - .8, 1.35), *WEB[k], (1.0, 19.2)]
        sp.append(g.ex("y", web, -.5, .5).rot("z", a))
        zm = 1.95 if S > 25 else 1.55
        sp.append(_loft_x([(4.0, 1.5, 1.25, 1.95), (9.0, 1.42, zm - .12, zm + .58), (S - 4.4, 1.32, 1.15, 1.85),
                           (S - 3.0, 1.32, .75, 1.95), (S, FOOT_R, .62, 2.10)]).rot("z", a))
        x, y = FEET[k]
        sp.append(g.cyl((x, y, .62), (x, y, 2.10), FOOT_R, 48))
    s = [g.casting(*[m.move(*P.PLAN0) for m in sp], fillet=1.15, round_=.14, voxel=.16)]
    # 台面：左翼與右翼往後承接凸輪軸支架，後方中央留給兩支彈簧，右前伸出承接立柱與右臂
    s.append(g.ex("z", g.fillet([(-16.9, 16.4), (-16.9, 1.6), (-13.4, .2), (-13.4, -8.4), (1.95, -8.4), (1.95, -13.0),
                                 (11.2, -13.0), (11.2, -11.0), (18.4, -11.0), (18.4, 1.9), (12.3, 2.1), (10.7, 4.2), (10.7, 16.4),
                                 (5.7, 16.4), (5.7, 8.3), (-12.2, 8.3), (-12.2, 16.4)],          # 右後緣讓開驅動輪（EP31 Fig. 6：間隙約 1 吋）
                                [.8, 1.2, 1.2, 4.6, .3, .5, .5, .4, 0, 0, .8, .8, .8, .8, 1.5, 1.5, .8]), 17.75, TOP + .06))
    # 縱向大梁（INT Fig. 172 側視形）：左梁與右梁
    beam = [(-8.4, 18.0), (-8.4, 14.4), (-6.6, 13.6), (1.7, 13.6), (3.0, 15.0), (9.3, 15.6), (13.0, 14.4), (16.2, 15.2),
            (16.2, 18.0)]
    for a, b in ((-15.6, -14.4), (7.6, 8.8)):
        s.append(g.ex("x", g.fillet(beam, [0, 1, 1, 1, 1.5, 2, 2, .8, 0]), a, b))
    s.append(g.box(-15.0, -4.0, -1.2, 0, 13.8, 18.0))       # 左梁與圓筒之間的橫肋
    # 後裙板：兩支彈簧前方，下緣拱起
    s.append(g.ex("y", g.fillet([(-15.0, 18.0), (-15.0, 14.6), (-11.6, 15.7), (4.6, 15.7), (8.2, 14.6), (8.2, 18.0)],
                                [0, .8, 2, 2, .8, 0]), 7.4, 8.3))
    # 後臂：由兩翼往下彎到第一升降臂軸的軸承
    fy, fz = P.FE_SHAFT
    arm = g.thick([(13.4, 17.2), (15.6, 15.4), (16.7, 12.6), (fy, fz)], [3.0, 2.4, 2.0, 1.9], 3)
    s += [g.ex("x", arm, 9.35, 10.55), g.ex("x", arm, -16.9, -15.7),
          g.box(-16.9, -14.6, 12.6, 16.2, 14.6, 18.0), g.box(8.0, 10.55, 12.6, 16.2, 14.6, 18.0)]
    for a, b in FE_BRG:
        s.append(g.cyl((a, fy, fz), (b, fy, fz), 1.18))
    # 右臂：前、後立壁＋頂板＋端壁；下緣由正面照與 LINE49 平均
    ax0, ax1 = ARM_X
    ay0, ay1 = ARM_Y
    low = [(13.7, 11.9), (15.6, 13.0), (17.7, 13.7), (20.3, 15.2), (22.3, 16.6), (23.6, 17.7), (24.6, 18.8), (25.6, 19.75),
           (27.5, 20.2), (ax1, 20.7)]
    up = [(ax1, ARM - .3), (ax0, ARM - .3), (ax0, 18.4), (ax0 - .4, 17.9)]
    s += [g.ex("y", [(10.4, 17.9), (10.4, 14.8), (11.7, 12.5)] + low + up, ay0, ay0 + .9),
          g.ex("y", [(9.0, 17.9), (9.0, 14.0), (13.6, 13.4)] + low[2:] + up, ay1 - .9, ay1),
          g.box(12.8, 14.5, ay0 + .2, -8.4, 12.6, 17.9),            # 右前腳腹板接到右臂前壁
          g.box(ax0, ax1, ay0, ay1, ARM - .95, ARM + .06), g.box(ax1 - .9, ax1, ay0, ay1, 20.65, ARM - .1),
          g.box(ax0, ax0 + .9, ay0, ay1, TOP - .9, ARM - .1), g.box(ax0 + .4, ax1 - .4, -6.4, -5.6, ARM - 2.3, ARM - .3)]
    for x in (20.4, 24.6, 28.4):
        s.append(g.box(x, x + .7, ay0 + .5, ay1 - .5, ARM - 2.3, ARM - .3))
    # 夾口架軸承臂：由台面前緣往前下彎
    for x in VISE_X:
        s.append(g.ex("x", g.fillet([(-6.0, 18.0), (-8.6, 18.0), (-10.6, 16.4), (-13.7, 14.9), (-13.9, 14.7), (-13.9, 11.3),
                                     (-13.0, 11.1), (-9.4, 13.0), (-6.0, 13.9)], [0, 0, 2, .6, .1, .2, .8, 2.5, 0]),
                      x - .6, x + .6))
    s += [g.box(1.8, 8.6, -9.0, -7.6, 13.9, 18.0), g.box(-14.8, -11.5, -8.6, -7.0, 14.0, 18.0)]
    # 彈簧座：碗形，左座靠左後腳、右座以肋接圓筒與凸緣環
    for x, y in SPRING_AT:
        s.append(g.revolve([(0, 1.0), (1.35, 1.0), (1.72, 1.9), (1.72, SPRING_SEAT + .55), (0, SPRING_SEAT + .55)], 48).move(x, y, 0))
    bx, by = P.PLAN0[:2]
    dx, dy = SPRING_AT[1][0] - bx, SPRING_AT[1][1] - by
    L, a = math.hypot(dx, dy), math.degrees(math.atan2(dy, dx))
    s += [_loft_x([(5.0, .55, .0, 6.4), (L - .9, .5, 1.1, 4.4)]).rot("z", a).move(bx, by, 0),
          _loft_x([(4.6, 1.5, -.05, .65), (L, 1.3, 1.0, 1.7)]).rot("z", a).move(bx, by, 0),
          g.box(-11.2, -8.8, 8.0, 11.9, 1.0, 4.2)]

    m = [g.revolve([(0, -.8), (4.95, -.8), (4.95, 14.4), (5.6, 16.6), (5.6, 17.0), (0, 17.0)], 96).move(bx, by, 0)]     # 圓筒內部
    # 前窗（正面照、LINE49）；第一升降長桿由左半通過，故左段向上加高
    m.append(g.ex("y", g.fillet([(-5.6, 2.2), (-3.4, 1.55), (2.3, 1.55), (2.3, 7.8), (-3.2, 7.8), (-3.2, 11.9), (-5.6, 11.9)],
                                [1.2, .8, 1.8, 1.7, .6, .7, .7]), -9.0, -3.0))
    m.append(g.ex("y", g.fillet([(-8.2, 1.2), (3.9, 1.2), (4.7, 8.0), (4.7, 13.4), (-9.0, 13.4), (-9.0, 8.0)],
                                [1.8, 1.8, 3, 1.8, 1.8, 3]), 3.0, 9.0))
    for x, y in SPRING_AT:
        m.append(g.cyl((x, y, SPRING_SEAT), (x, y, 9.0), 1.50, 48))
    return s, m


def _frame_base(A):
    s, m = base()
    b = A.add("FR_Base", s, minus=m, cast=dict(fillet=.42, round_=.12, voxel=.13))
    A.cut(b, g.box(-17.4, ARM_X[0] - .02, -13.6, 17.0, TOP, TOP + .3), g.box(ARM_X[0] - .3, ARM_X[1] + .6, ARM_Y[0] - .6, ARM_Y[1] + .6, ARM, ARM + .3))
    fy, fz = P.FE_SHAFT
    for x0, x1 in FE_BRG:
        A.cut(b, g.hole((x0 - .3, fy, fz), (x1 + .3, fy, fz), P.SHAFT_D["fe"] / 2 + .125, 40),
              g.cyl((x0 - .3, fy, fz), (x0, fy, fz), 1.5), g.cyl((x1, fy, fz), (x1 + .3, fy, fz), 1.5))
    for x in VISE_X:
        A.cut(b, g.box(x - .9, x + .9, -14.4, -13.80, 10.6, 15.6))
    for x, y in SPRING_AT:
        A.cut(b, g.hole((x, y, .5), (x, y, 6.0), .20, 20))
    A.cut(b, g.hole((32.0, -5.1, ARM - .9), (32.0, -5.1, ARM + .2), .19, 20))        # 頂面右端的螺孔（實機照片；用途未查到）
    for k in FEET:
        x, y, z = P.plan(*FEET[k])
        A.cut(b, g.hole((x, y, z), (x, y, z + 3), .362, 28), g.box(x - 2, x + 2, y - 2, y + 2, z + 2.10, z + 2.5))
        scr = g.union(g.turned((0, 0, .2), (0, 0, 1), [(0, .26), (.10, .36), (2.4, .36)], 28),
                      g.ex("z", g.circle(0, 0, .60, 6), 2.10, 2.66, ch=.05))
        it = A.add("FR_FootScrew", scr, (x, y, z), local=True, kind="screw", bevel=0)
        A.add("FR_FootPad", g.cut(g.turned((0, 0, 0), (0, 0, 1), [(0, 1.05), (.05, 1.12), (.3, 1.12), (.42, .8)], 40),
                                  g.hole((0, 0, .2), (0, 0, 1), .38)), (x, y, z), local=True, parent=it.name)


# ── 立柱 ─────────────────────────────────────────────────────
WING = (13.85, 38.20, 49.00)            # 右後翼：右緣 X、下緣 Z、上緣 Z（承接拱架左腳的右半）
COL_BOLT = [(10.32, -11.70, 2.0), (10.32, .30, 2.0), (3.95, -1.75, 2.0), (3.95, -10.55, 2.75)]     # X, Y, 長；左前角那支較長、有墊圈
COL_PIN = [(10.32, -9.4), (10.32, -2.0)]
ARCH_BOLT_L = [(12.70, 48.30), (13.20, 39.30), (7.60, 39.00), (8.00, 48.30)]    # 拱架左腳鎖立柱（X, Z）：前三支 EP31 Fig. 1 量得
ARCH_PIN_L = (10.40, 48.40)


def column():
    x0, x1, y0, y1, z1 = (C[k] for k in ("x0", "x1", "y0", "y1", "z1"))
    w = .85
    ring = lambda a, b: g.ex("z", g.rect(x0, y0, x1, y1), a, b, [g.rect(x0 + 1.4, y0 + 1.4, x1 - 1.4, y1 - 1.4)])
    s = [g.box(x0, x1, y0, y0 + w, TOP, z1), g.box(x0, x1, y1 - w, y1 + .06, TOP, z1), g.box(x0, x0 + w, y0, y1, TOP, z1),
         g.box(x1 - w, x1, y0, y1, TOP, z1), g.box(x0, x1, y0, y1, z1 - .8, z1 + .06),
         g.box(x0 - .25, x1 + 1.35, y0 - .35, y1 + 1.0, TOP - .06, TOP + .95), ring(23.0, 23.6), ring(30.85, 31.35)]
    # 三支桿軸的軸承凸台（前、後壁）
    for (x, z), r in ((P_TR, 1.05), (P_DL, 1.05), (P_SB, .98)):
        s += [g.cyl((x, y0 - .30, z), (x, y0 + 1.6, z), r), g.cyl((x, y1 - 1.6, z), (x, y1 + .35, z), r)]
    # 左壁外側的直肋（EP31 Fig. 2）
    s.append(g.box(x0 - .30, x0 + .1, -4.30, -3.35, 32.6, 42.2))
    # 右後翼與兩片三角肋：拱架左腳的右半鎖在它後面
    wx, wz0, wz1 = WING
    s += [g.ex("y", g.fillet([(x1 - 1.6, wz0), (wx, wz0), (wx, wz1), (7.82, wz1), (7.82, z1 - .5), (x1 - 1.6, z1 - .5)], [0, .5, .5, .5, 0, 0]),
               y1 - 1.15, y1 + .06)]                       # 左緣讓開拱架左腿的前翼板（內面 X 7.75）
    for z in (39.5, 43.9):
        s.append(g.ex("z", [(x1 - .5, -4.4), (x1, -4.4), (wx - .35, -1.0), (wx - .35, -.6), (x1 - .5, -.6)], z - .28, z + .28))
    for x, z in ARCH_BOLT_L:
        s.append(g.cyl((x, y1 - (.78 if x < 8.5 and z > 45 else 1.55), z), (x, y1 - .2, z), .72))        # 左上那支前面是拱架左腿的翼板
    s.append(g.cyl((ARCH_PIN_L[0], y1 - 1.5, ARCH_PIN_L[1]), (ARCH_PIN_L[0], y1 - .2, ARCH_PIN_L[1]), .52))
    # 面板架的兩個鎖點與右夾口鎖柱的凸台。左上的長凸台突出在左壁外側，靠立柱前角的實心肋連住
    ux, uz = FP_UL
    s += [g.ex("y", g.hull_circles([(ux, uz, FP_UL_R[0]), (*FP_UL_PIN, FP_UL_R[1])]), FP_UL_Y - .06, -9.4),
          g.box(ux, x0 + .5, y0 + .06, -9.5, FP_UL_PIN[1] - .2, uz + .4)]
    lx, lz = FP_LL
    vx, vz = VISE_STUD_R
    s += [g.cyl((lx, -10.9, lz), (lx, -15.56, lz), .55), g.cyl((vx, -10.9, vz), (vx, -14.06, vz), .62),
          g.ex("y", [(vx, vz - .6), (x0 + .3, vz - .9), (x0 + .3, lz + .9), (lx, lz + .54), (vx - .5, vz + .3)], -12.6, -10.6)]

    lw = lambda poly, r: g.ex("x", g.fillet(poly, r), x0 - 1, x0 + w + .4)
    m = [lw([(-9.3, 38.7), (-4.5, 38.7), (-4.5, 42.0), (-5.2, 42.75), (-7.0, 42.4), (-8.9, 40.6), (-9.3, 40.0)], [.6, .5, .6, .5, .7, .7, .3]),
         lw([(-9.1, 33.2), (-4.4, 33.2), (-4.4, 36.2), (-9.1, 36.2)], .75),
         lw([(-9.7, 27.15), (-4.7, 27.15), (-4.7, 29.8), (-9.7, 29.8)], .5),                          # 模滑座兩滑道之間的窗
         g.ex("x", g.fillet([(-10.6, 24.6), (-2.0, 24.6), (-2.0, 30.8), (-10.6, 30.8)], 1.0), x1 - 1.3, x1 + 1.0)]
    return s, m


def _column(A):
    from . import kin as K
    assert (P_TR, P_DL, P_SB) == (K.TR.SHAFT, K.DL.SHAFT, K.TR.SB_SHAFT)
    s, m = column()
    c = A.add("FR_Column", s, minus=m, cast=dict(fillet=.34, round_=.11, voxel=.12), parent="FR_Base")
    y0, y1, z1 = C["y0"], C["y1"], C["z1"]
    wx, wz0, wz1 = WING
    A.cut(c, g.box(C["x0"] + .85, C["x0"] + 1.65, -10.95, -4.15, 25.2, 31.6),     # 左壁內側的加工座面：推出片導座與選擇器鎖在這裡，上方環板開缺口
          g.box(1.0, 12.0, -14.0, 3.0, TOP - .3, TOP), g.box(1.0, 7.80, -13.2, 1.5, z1, z1 + .4),
          g.box(1.0, wx + .5, y1, y1 + .4, wz0 - .4, wz1 + .4),
          g.box(FP_UL[0] - .8, FP_UL[0] + .8, FP_UL_Y - .6, FP_UL_Y, FP_UL_PIN[1] - .6, FP_UL[1] + .8),
          g.cyl((P_TR[0], y0 + 1.6, P_TR[1]), (P_TR[0], y1 - 1.6, P_TR[1]), P.SHAFT_D["tr"] / 2 + .12),      # 移轉軸貼著右壁，沿軸開槽讓位
          g.box(FP_LL[0] - .8, FP_LL[0] + .8, -16.0, P.FACE_Y[1], FP_LL[1] - .8, FP_LL[1] + .8),
          g.cyl((VISE_STUD_R[0], -14.4, VISE_STUD_R[1]), (VISE_STUD_R[0], -14.0, VISE_STUD_R[1]), .9))
    for (x, z), d in ((P_TR, P.SHAFT_D["tr"]), (P_DL, P.SHAFT_D["dl"]), (P_SB, P.SHAFT_D["sb"])):
        A.cut(c, g.hole((x, y0 - 1, z), (x, y0 + 2.2, z), d / 2 + .125, 36), g.hole((x, y1 - 2.2, z), (x, y1 + 1, z), d / 2 + .125, 36),
              g.box(x - 1.3, x + 1.3, y0 - .6, y0 - .25, z - 1.3, z + 1.3), g.box(x - 1.3, x + 1.3, y1 + .30, y1 + .6, z - 1.3, z + 1.3))
        for a, b in ((y0 - .25, y0 + 1.45), (y1 - 1.45, y1 + .30)):
            A.add("FR_ShaftBearing", g.cyl((x, a, z), (x, b, z), d / 2 + .124, 40, ch=.02, bore=d / 2 + .002), (x, (a + b) / 2, z), parent=c.name)


# ── #15 升降軸托架支座 ───────────────────────────────────────
PAD15 = ((21.9, 26.3, 32.1, 37.8), (15.9, 19.6, 31.2, 35.6))    # 右、左座面 X0, X1, Z0, Z1（後面在 Y −3.64）
PAD15_Y = -3.64
BAR15 = (18.8, 30.9, -3.40, -1.20, 28.1)                        # 肩梁 X0, X1, Y0, Y1, 頂 Z


def elev_support():
    side = [(-9.6, ARM - .06), (-1.2, ARM - .06), (-1.2, 31.0), (-2.3, 32.2), (-3.58, 32.2), (-3.58, 37.8), (-4.75, 37.8), (-4.75, 35.3),
            (-5.7, 35.3), (-6.63, 34.0), (-6.63, 28.6), (-7.2, 27.0), (-8.6, 25.2), (-9.2, 23.9)]
    front = [(-4.45, 37.5), (-4.45, 35.6), (-5.5, 35.0), (-6.36, 33.9), (-6.36, 28.5), (-6.95, 26.9), (-8.33, 25.1), (-8.93, 23.8), (-9.3, 22.9)]
    fl = g.thick(front, .55, .4)
    s = []
    for x0, x1, a, b in ((24.65, 25.15, 23.9, 25.15), (15.90, 16.50, 15.9, 17.2)):
        s += [g.ex("x", side, x0, x1), g.ex("x", fl, a, b)]
    s = [*s]
    for x0, x1, z0, z1 in PAD15:
        s.append(g.box(x0, x1, -4.75, PAD15_Y + .06, z0, z1))
    x0, x1, y0, y1, zt = BAR15
    s += [g.box(16.2, 24.9, -4.75, -4.15, 32.2, 34.8),              # 兩座之間的橫板
          g.box(x0, x1, y0 - .06, y0 + .60, ARM - .06, zt), g.box(x0, x1, y0, y1, zt - .6, zt), g.box(15.9, x1, y0, y1, ARM - .06, ARM + .65),
          g.box(x0, x0 + .6, y0, y1, ARM, zt), g.box(x1 - .6, x1, y0, y1, ARM, zt),
          g.box(22.75, 26.2, -9.6, y0 + .2, ARM - .06, ARM + .75), g.box(15.9, 18.45, -9.6, y0 + .2, ARM - .06, ARM + .75)]
    m = [g.ex("x", g.fillet([(-5.6, 24.6), (-2.6, 28.8), (-2.6, 30.4), (-5.6, 30.4)], .6), 15.0, 25.6)]
    return s, m


def _elev_support(A):
    s, m = elev_support()
    it = A.add("FR_ElevSupport", s, minus=m, cast=dict(fillet=.30, round_=.10, voxel=.11), parent="FR_Base")
    x0, x1, y0, y1, zt = BAR15
    A.cut(it, g.box(15, 32, -11, 0, ARM - .4, ARM), g.box(15.0, 20.0, PAD15_Y, -2.2, 31.35, 38.4), g.box(20.0, 27.0, PAD15_Y, -2.2, 32.25, 38.4),
          g.box(28.6, 31.6, y0 - .4, y0, ARM - .1, zt + .3), g.hole((30.0, -1.74, 26.09), (31.4, -1.74, 26.09), .16, 20))
    # #18：承座。兩片側板夾住升降軸托架的耳（EP31 Fig. 8 前視圖），輪廓由同圖側視量得
    sil = g.fillet([(-3.2, 32.8), (-1.6, 32.8), (2.5, 36.7), (3.4, 38.0), (3.5, 39.3), (-1.55, 45.1), (-2.4, 44.7), (-2.4, 38.1), (-3.2, 37.6)],
                   [0, 1.0, 1.5, .6, .6, .5, .4, .5, 0])
    fy0, fy1 = PAD15_Y - .06, -2.69
    fl = g.fillet([(16.0, 31.4), (19.5, 31.4), (20.2, 32.3), (26.2, 32.3), (26.2, 37.7), (22.0, 37.7), (21.5, 38.4), (19.3, 38.4), (18.6, 35.5), (16.0, 35.5)],
                  [.4, .4, .6, .5, .5, .4, .4, .4, .5, .4])
    b = A.add("FR_ElevBracketSupport", [g.ex("y", fl, fy0, fy1), g.ex("x", sil, 19.2, 20.0), g.ex("x", sil, 21.0, 21.85),
                                        g.box(19.2, 21.85, -3.2, -2.25, 32.8, 37.9), g.box(19.6, 21.5, -2.4, -1.85, 37.6, 40.2)],
              cast=dict(fillet=.28, round_=.10, voxel=.09), parent=it.name)
    A.cut(b, g.box(15, 28, PAD15_Y - .4, PAD15_Y, 30, 39), g.box(20.0, 21.0, -1.8, 4.5, 32.0, 46.0))
    for x, z in ((25.3, 36.7), (25.3, 33.3), (16.9, 34.6), (16.9, 32.3)):
        A.screw("FR_BoltLarge", .5, 1.75, (x, fy1, z), (0, -1, 0), "hex", through=[b.name], into=it.name, hh=.33, spot=1.5)
    for x, y in ((23.40, -8.6), (23.40, -4.6), (17.75, -8.6), (17.75, -4.6)):      # 在前翼板旁邊：螺栓要能直直往上退出
        A.screw("FR_BoltLarge", .5, 1.5, (x, y, ARM + .75), (0, 0, -1), "hex", through=[it.name], into="FR_Base", hh=.33, spot=1.2)
    for x, y in ((25.7, -7.2), (16.9, -6.6)):
        _dowel(A, .3125, 1.375, (x, y, ARM + .72), (0, 0, -1), it.name, "FR_Base")


# ── #12 分類器托架支座 ───────────────────────────────────────
WEB12 = (31.45, 31.90)              # 主腹板 X（左邊是鍵盤皮帶 X 31.03–31.37）
BRG12 = (31.80, 33.90)              # 中間軸右軸承凸台
BRG_ASM = (-14.20, -10.95)          # 組字器短軸軸承凸台的 Y 範圍
HORN_Y = -0.50                      # 角耳後面＝拱架橫腹板前面
ARCH_BOLT_R = [(31.10, 43.70), (29.20, 44.80)]      # 拱架右腳鎖角耳（X, Z）：EP31 Fig. 6
FOOT12 = [(30.50, -10.10, .625), (31.45, -1.95, .5)]        # 腳座螺栓 X, Y, 直徑
BAR_BOLT = [(30.35, 24.70), (30.35, 27.00)]         # 與 #15 肩梁的兩支螺栓（X, Z）


def dist_support():
    iy, iz = P.INTER_AXIS
    ax, az = P.ASM_SHAFT
    rear = [(-3.34, ARM - .06), (-3.34, 27.9), (-3.1, 29.7), (-2.45, 31.2), (-1.55, 32.2), (-.85, 33.1), (-.6, 33.9), (-.6, 35.0)]
    inner = [(-1.05, 35.0), (-1.05, 34.0), (-1.27, 33.27), (-1.92, 32.5), (-2.83, 31.42), (-3.53, 29.85), (-3.85, 27.98), (-3.85, ARM - .06)]
    s = [g.ex("x", [(-9.35, ARM - .06)] + rear + [(-9.35, 35.0)], *WEB12),          # 主腹板
         g.ex("x", rear + inner, 29.75, WEB12[1]),                                   # 後翼板
         g.ex("y", [(31.45, 33.1), (31.44, 31.6), (31.41, 30.2), (31.31, 28.95), (31.03, 27.96), (30.59, 26.7), (30.14, 25.5), (29.77, 24.3),
                    (29.2, 23.2), (29.2, ARM - .06), (31.9, ARM - .06), (31.9, 33.1)], -9.35, -8.85),                      # 前翼板，往下外張
         g.box(29.2, 31.9, -10.75, -3.55, ARM - .06, ARM + .75), g.box(31.02, 32.25, -3.7, -1.35, ARM - .06, ARM + .75),
         g.ex("y", [(31.45, 33.0), (32.0, 33.08), (33.3, 33.9), (33.58, 34.12), (33.58, 34.95), (31.45, 34.95)], -9.3, -.75)]     # 托肩
    # 船形上段：前柱承中間軸軸承，後柱接立板
    boat = g.fillet([(-9.35, 34.7), (-9.35, 36.6), (-7.62, 36.6), (-7.3, 35.9), (-5.95, 35.05), (-3.32, 35.05), (-1.75, 36.63), (-.73, 36.9), (-.73, 34.7)],
                    [0, .1, .3, .3, .8, .8, .4, .2, 0])
    s += [g.ex("x", boat, 31.78, 33.10), g.box(31.78, 33.70, -9.35, -7.7, 34.95, 36.1),
          g.cyl((BRG12[0] - .05, iy, iz), (BRG12[1] + .05, iy, iz), 1.05, 48)]
    # 立板、前緣肋與角耳
    s += [g.box(30.55, 32.90, -.90, .0, 33.9, FOOT_Z + .06), g.box(30.55, 32.90, -.95, .0, 33.6, 35.2),
          g.ex("x", [(-.5, 34.6), (-1.0, 36.4), (-1.7, 37.2), (-2.68, 39.87), (-2.85, 41.2), (-.5, 41.2)], 31.25, 31.90),
          g.ex("x", g.fillet([(HORN_Y + .06, 40.45), (-2.72, 40.45), (-2.85, 42.04), (-2.12, 44.42), (-1.75, 45.4), (HORN_Y + .06, 45.4)], [0, .3, .5, .8, .3, 0]),
               30.75, 31.90),
          g.ex("y", g.fillet([(28.25, 42.6), (29.3, 41.35), (31.2, 41.35), (31.2, 45.4), (28.25, 45.4)], [.5, .6, 0, 0, .5]), -2.0, HORN_Y + .06)]
    # 弧形裙板：由前柱繞過鍵盤皮帶前方，接到組字器短軸的軸承
    ap = [(32.35, -8.7), (32.30, -10.9), (31.60, -12.10), (30.20, -12.45), (28.40, -12.30)]
    s += [g.ex("z", g.thick(ap, .55, .5), 35.38, 36.95), g.ex("z", g.thick(ap, .95, .5), 36.45, 36.95),
          g.ex("y", g.hull_circles([(31.98, 37.0, .24), (31.98, 38.6, .24)]), -11.55, -10.95),       # 皮帶護罩的耳：在鍵盤皮帶輪右側
          g.cyl((ax, BRG_ASM[0] - .05, az), (ax, BRG_ASM[1] + .05, az), .85, 40)]
    # 前臂與面板架座
    s += [g.box(27.25, 28.60, -14.30, -11.60, 31.6, 37.0), g.box(27.25, 28.60, -15.0, -14.2, 31.4, 34.4),
          g.ex("y", g.fillet([(25.2, 32.0), (27.35, 32.0), (27.45, 31.4), (28.7, 31.4), (28.7, 34.4), (27.2, 34.4), (26.9, 33.5), (25.2, 33.5)],
                             [.4, .15, .15, .3, .3, .3, .3, .4]), P.FACE_Y[1] - .06, -14.45)]
    m = [g.ex("x", g.fillet([(-13.7, 32.6), (-12.2, 32.6), (-12.2, 35.6), (-13.7, 35.6)], .4), 27.0, 28.9)]
    return s, m


def _dist_support(A):
    s, m = dist_support()
    it = A.add("FR_DistSupport", s, minus=m, cast=dict(fillet=.28, round_=.10, voxel=.10), parent="FR_Base")
    iy, iz = P.INTER_AXIS
    ax, az = P.ASM_SHAFT
    A.cut(it, g.box(28, 33, -12, 0, ARM - .4, ARM), g.box(29.0, 32.6, -3.40, -3.0, ARM - .1, BAR15[4] + .06),
          g.box(24.8, 29.1, -16.2, P.FACE_Y[1], 31.0, 34.9),
          g.cyl((BRG12[0] - .4, iy, iz), (BRG12[0], iy, iz), 1.3), g.cyl((BRG12[1], iy, iz), (BRG12[1] + .4, iy, iz), 1.3),
          g.cyl((ax, BRG_ASM[0] - .4, az), (ax, BRG_ASM[0], az), 1.1), g.cyl((ax, BRG_ASM[1], az), (ax, BRG_ASM[1] + .4, az), 1.1),
          g.box(27.8, 33.4, HORN_Y, .8, FOOT_Z, 46.0), g.box(31.96, 33.4, -1.4, .8, FOOT_Z, 41.4))      # 承拱架右腳的頂面與角耳後面
    for x, y, d in FOOT12:
        A.screw("FR_BoltLarge", d, 1.75, (x, y, ARM + .75), (0, 0, -1), "hex", through=[it.name], into="FR_Base", hh=.40 if d > .55 else .33, spot=1.4)
    for x, z in BAR_BOLT:
        A.screw("FR_BoltLarge", .5, 1.4, (x, -3.85, z), (0, 1, 0), "hex", through=[it.name], into="FR_ElevSupport", hh=.33, spot=1.0)
    for x, y in ((29.7, -7.0), (31.65, -3.0)):
        _dowel(A, .3125, 1.375, (x, y, ARM + .72), (0, 0, -1), it.name, "FR_Base")


# ── 面板架 ───────────────────────────────────────────────────
def face_plate():
    """外形由 C51-1 p.220 正面照的平面校正讀得（殘差 ≤ .26 吋）；滑道、缺口、開口依各機構的行程。"""
    y0, y1 = P.FACE_Y
    x0, x1 = FP_X
    # 右段上緣 47.9：字模由字模庫下端越過面板上緣，落進前面的組字導片（path.entrance_walls）
    out = [(x0, 39.55), (-2.05, 39.55), (-1.95, 38.45), (-1.45, 38.45), (-.54, 38.19), (.49, 37.68), (1.39, 36.79), (1.75, 35.95),
           (1.40, 34.6), (1.50, 33.93), (1.94, 33.72), (2.40, 33.95), (3.0, 34.10), (3.79, 33.96), (4.35, 33.4), (4.45, 32.7), (4.45, 28.3), (5.70, 28.3),
           (5.70, 31.3), (10.9, 31.3), (11.4, 32.0), (x1, 32.0), (x1, 47.9), (-1.75, 47.9), (-1.75, 50.2), (-8.1, 50.2), (-8.1, 47.9), (x0, 47.9)]
    r = [.3, .1, .1, .1, .5, .6, .6, .3, .3, .25, .3, .3, .3, .4, .3, .2, .3, .2, .1, .4, .4, .5, .4, .1, .3, .3, .1, .4]
    m = g.ex("y", g.fillet(out, r), y0, y1)
    rib = lambda a, b, z0, z1, d=.5: g.box(a, b, y1 - .05, y1 + d, z0, z1)
    m = g.union(m, rib(-10.2, -8.2, 47.45, 47.85), rib(9.95, x1 - .1, 47.35, 47.85),
                g.ex("y", g.hull_circles([(*FP_UL, FP_UL_R[0]), (*FP_UL_PIN, FP_UL_R[1])]), y1 - .05, FP_UL_Y))
    t = [g.ex("y", g.fillet([(-2.4, 46.62), (4.9, 46.62), (4.9, 51), (-2.4, 51)], [.3, .3, 0, 0]), y0 - 1, y1 + 1),  # 第二升降臂帶字模後擺的缺口
         g.box(x0 - .2, 13.2, y0 - 1, y1 + 1, 40.20, 41.14),               # 傳送滑座滑道
         g.box(-10.6, 10.0, y0 - 1, y1 + 1, 46.62, 47.40),                 # 移轉滑座與間隔楔 pawl 的滑道
         g.box(5.7, 10.7, y0 - 1, y1 + 1, 32.4, 39.3),                     # 組字升降架後方開口
         g.ex("y", g.fillet([(16.6, 33.2), (23.0, 33.2), (23.0, 46.4), (19.5, 46.4), (16.6, 42.2)], .8), y0 - 1, y1 + 1)]
    return g.cut(m, *t)


SHIELD_R = 8.18                         # 盤罩下緣弧半徑（以模盤中心為圓心）：C51-1 p.220 三點


def _face_plate(A):
    fp = A.add("FR_FacePlate", face_plate(), bevel=.03, parent="FR_Column")
    y0, y1 = P.FACE_Y
    # 左上：沉孔埋頭，讓前面的中間通道與間隔楔匣貼平；左下、右下露在外面
    A.screw("FR_BoltLarge", .625, 3.0, (FP_UL[0], y0, FP_UL[1]), (0, 1, 0), "hex", through=[fp.name], into="FR_Column", seat=.46, hh=.42, hd=.94)
    A.screw("FR_BoltLarge", .375, 2.625, (FP_LL[0], y0, FP_LL[1]), (0, 1, 0), "hex", through=[fp.name], into="FR_Column", hh=.25, hd=.56)
    A.screw("FR_BoltLarge", .625, 2.5, (FP_RH[0], y0, FP_RH[1]), (0, 1, 0), "hex", through=[fp.name], into="FR_DistSupport", hh=.42, hd=.94)
    _dowel(A, .25, 2.375, (FP_UL_PIN[0], y0 + .02, FP_UL_PIN[1]), (0, 1, 0), fp.name, "FR_Column")
    _dowel(A, .25, 1.9375, (FP_RH_PIN[0], y0 + .02, FP_RH_PIN[1]), (0, 1, 0), fp.name, "FR_DistSupport")
    # 模盤護罩：薄板鎖在面板架左段背面，下緣是與模盤同心的弧，刻有鑄模位置 1–4
    cx, cz = P.DISK_X, P.DISK_Z
    a0, a1 = math.degrees(math.acos((-10.05 - cx) / SHIELD_R)), math.degrees(math.acos((-.35 - cx) / SHIELD_R))
    arc = g.arc(cx, cz, SHIELD_R, a0, a1)
    zl = arc[0][1]
    poly = [(-10.95, 40.12), (-10.95, 34.5), (-10.05, 34.5), (-10.05, max(zl, 34.52)), *arc[1:], (.34, arc[-1][1]), (.34, 36.3), (-1.0, 37.5), (-2.2, 38.3), (-2.2, 40.12)]
    t0, t1 = y1, y1 + .16
    sh = g.ex("y", poly, t0, t1)
    marks = []
    for i, x in enumerate((-6.25, -5.29, -4.33, -3.35)):
        z = cz + math.sqrt((SHIELD_R + .04) ** 2 - (x - cx) ** 2)
        marks.append(g.box(x - .025, x + .025, t0 - .05, t0 + .012, z + .02, z + .72))
        tx = g.text_mesh(str(i + 1), .42, .06).xf([[1, 0, 0], [0, 0, -1], [0, 1, 0]])
        marks.append(tx.move(x - (tx.v[:, 0].max() + tx.v[:, 0].min()) / 2, t0 + .012, z + .80))
    it = A.add("FR_MoldDiskShield", sh, bevel=0, parent=fp.name)
    A.cut(it, *marks)
    for x in (-10.3, -6.4, -2.6):
        A.screw("FR_Screw", .164, .5, (x, t1, 39.85), (0, -1, 0), "fil", through=[it.name], into=fp.name, parent=it.name)


# ── 拱架 ─────────────────────────────────────────────────────
def arch():
    W = .55                                             # 腿的外板與前翼板厚
    levels = [47.0, 48.4, 49.6, 51.0, 53.0, 55.0, 55.9, 57.0, 58.0, 59.0, 60.0, 61.3, 62.6, 64.0, 66.0, 68.1, 70.0, 71.6, 73.6, 74.4, 75.3, ARCH_TOP]
    s = []
    for xo, q, z0 in ((LEG_XO[0], 1, C["z1"] - .06), (LEG_XO[1], -1, FOOT_Z - .06)):
        rings = []
        for z in [z0] + [z for z in ([42.0, 43.6, 45.4] + levels) if z > z0 + .5]:
            f, r = arch_y(z)
            xi = ARCH_X_IN[0] if q > 0 else _tab(LEG_XR, z)
            a = xo + q * W
            rings.append([(xo, f, z), (xi, f, z), (xi, f + W, z), (a, f + W, z), (a, r, z), (xo, r, z)])
        s.append(g.loft(rings))
        # 腿頂蓋板與上梁端部的斜面
        f, r = arch_y(ARCH_TOP)
        xi = ARCH_X_IN[0] if q > 0 else ARCH_X_IN[1]
        lo, hi = sorted((xo, xi))
        s.append(g.box(lo, hi, f, r, ARCH_TOP - .5, ARCH_TOP))
        s.append(g.ex("z", [(xi - q * .3, f + .1), (xi, f + .3), (xi + q * 1.5, 2.05), (xi + q * 1.5, 2.6), (xi - q * .3, 2.6)], 74.9, ARCH_TOP))
    lx, rx = LEG_XO
    bk = P.ARCH_BACK
    # 上梁：前、上、後三壁，下方開口；兩個水滴形凸台是分類器梁的螺栓座
    s += [g.box(lx + .3, rx - .3, 2.05, 2.55, 74.85, ARCH_TOP), g.box(lx + .3, rx - .3, 2.05, bk, ARCH_TOP - .5, ARCH_TOP),
          g.box(lx + .3, rx - .3, bk - .5, bk + .06, 74.7, ARCH_TOP)]
    for x in BEAM_BOLT_X:
        s += [g.ex("y", g.hull_circles([(x, BEAM_BOLT_Z, .62), (x, BEAM_BOLT_Z - .95, .32)]), 1.86, 2.3), g.box(x - .55, x + .55, 2.3, bk, 75.4, ARCH_TOP - .2)]
    # 右腿的兩個高座（庫框導軌與前導支架用）
    s += [g.box(32.6, rx + .30, -1.55, 3.30, 54.3, 57.6), g.box(33.0, rx + .30, -1.75, .9, 43.5, 46.5)]
    # 兩腿之間的橫板與橫腹板；中段讓開升降軸
    s += [g.box(lx + .3, 17.4, -.5, 3.3, 50.1, 50.5), g.box(23.6, rx - .3, -.5, 3.3, 50.1, 50.5), g.box(17.0, 24.0, 2.65, 3.3, 50.1, 50.5),
          g.ex("y", g.fillet([(13.95, 38.4), (14.55, 38.4), (14.6, 42.0), (15.2, 45.0), (16.6, 46.9), (21.5, 46.9), (23.3, 46.0), (24.7, 43.6), (25.6, FOOT_Z - .06),
                              (rx - .3, FOOT_Z - .06), (rx - .3, 50.3), (23.7, 50.3), (23.5, 48.8), (17.5, 48.8), (17.3, 50.3), (13.95, 50.3)],
                             [.2, .2, 3, 2, 1, 1, 2, 2, .3, 0, 0, .3, .3, .3, .3, 0]), HORN_Y - .06, .10),
          g.box(25.6, rx - .3, HORN_Y - .06, .70, FOOT_Z - .06, 41.0), g.box(27.2, 33.0, HORN_Y - .06, .22, 41.6, 46.9)]
    # 左腳：貼在立柱後壁與右後翼背面的腳板，兩片錐形肋接到腿的外板
    y1 = C["y1"]
    s += [g.box(lx, 14.2, y1 - .06, y1 + .75, 38.3, 50.2), g.box(13.95, 14.55, HORN_Y, y1 + .75, 38.4, 50.2),
          g.ex("x", [(y1 - .06, 38.3), (y1 - .06, 45.0), (1.22, 45.0), (1.08, 43.0), (y1 + .75, 41.0), (y1 + .75, 38.3)], lx, lx + W)]
    for z in (40.5, 44.75):
        s.append(g.ex("z", [(lx + .2, y1 + .6), (lx + .2, y1 + 1.25), (lx + .7, y1 + 1.25), (11.7, y1 + .95), (11.7, y1 + .6)], z - .2, z + .2))
    for x, z in ARCH_BOLT_L:
        s.append(g.cyl((x, y1 + .3, z), (x, y1 + .96, z), .68))
    # 右腳外板在底部往內彎成弧形下翼板（EP31 Fig. 11）
    q = [(rx - ARC_FOOT + ARC_FOOT * math.cos(t), FOOT_Z + ARC_FOOT - ARC_FOOT * math.sin(t)) for t in np.linspace(0, math.pi / 2, 13)]
    q2 = [(rx - ARC_FOOT + (ARC_FOOT - W) * math.cos(t), FOOT_Z + ARC_FOOT - (ARC_FOOT - W) * math.sin(t)) for t in np.linspace(0, math.pi / 2, 13)]
    f, r = arch_y(FOOT_Z + ARC_FOOT)
    s.append(g.ex("y", q + q2[::-1], f, r))
    m = [g.ex("y", [(rx + .4, FOOT_Z + ARC_FOOT)] + q + [(rx - ARC_FOOT, FOOT_Z - .5), (rx + .4, FOOT_Z - .5)], -3, 3),
         g.box(ARCH_X_IN[1] - .3, rx - W, HORN_Y - 1.5, HORN_Y - .06, FOOT_Z - .5, FOOT_Z + ARC_FOOT + .3)]
    for xo, q in ((lx, 1), (rx, -1)):                   # 外上角圓弧
        c = (xo + q * 1.2, ARCH_TOP - 1.2)
        p = [(c[0] - q * 1.2 * math.cos(t), c[1] + 1.2 * math.sin(t)) for t in np.linspace(0, math.pi / 2, 9)]
        m.append(g.ex("y", [(xo - q * .4, ARCH_TOP - 1.2)] + p + [(c[0], ARCH_TOP + .4), (xo - q * .4, ARCH_TOP + .4)], -3, 6))
    return s, m


BEAM_BOLT_X, BEAM_BOLT_Z = (10.84, 29.73), 76.34        # 分類器梁鎖在拱架上梁的兩支螺栓：兩張照片交會
ARC_FOOT = 2.60                         # 右腳外板底部的彎弧半徑：EP31 Fig. 11


def _arch(A):
    s, m = arch()
    it = A.add("FR_Arch", s, minus=m, cast=dict(fillet=.38, round_=.12, voxel=.12), parent="FR_Column")
    y1, z1 = C["y1"], C["z1"]
    bk = P.ARCH_BACK
    A.cut(it, g.box(5.4, 7.9, -2.4, y1, z1 - .4, z1), g.box(5.4, 13.92, -1.0, y1, 38.0, z1 + .02), g.box(6.62, 13.92, -.98, y1, z1, WING[2] + .06),
          g.box(24.8, 34.6, -2.4, 1.4, FOOT_Z - .4, FOOT_Z), g.box(27.0, 32.05, -3.0, HORN_Y, FOOT_Z - .1, 47.2),
          g.box(6.8, 33.1, bk, bk + .4, 74.4, ARCH_TOP + .3),
          g.box(ARCH_X_IN[0] + .01, ARCH_X_IN[1] - .01, -1.25, -.52, 49.9, 50.7),      # 庫框導軌的座面
          g.box(19.40, 21.60, -.20, .4, 45.5, 49.0))                                   # 升降止動爪與靴塊的讓位
    for x, z in ARCH_BOLT_L:
        A.screw("FR_BoltLarge", .625, 2.5, (x, y1 + .90, z), (0, -1, 0), "hex", through=[it.name], into="FR_Column", hh=.42, spot=.8)
    _dowel(A, .5, 2.375, (ARCH_PIN_L[0], y1 + .73, ARCH_PIN_L[1]), (0, -1, 0), it.name, "FR_Column")
    for x, z in ARCH_BOLT_R:
        A.screw("FR_BoltLarge", .5, 1.75, (x, .17, z), (0, -1, 0), "hex", through=[it.name], into="FR_DistSupport", hh=.33, spot=.8)
    for x in BEAM_BOLT_X:
        A.cut(it, g.hole((x, 1.5, BEAM_BOLT_Z - .95), (x, bk + .3, BEAM_BOLT_Z - .95), .126, 20), g.box(x - .8, x + .8, 1.5, 1.90, 74.6, 77.2))


# ── 主凸輪軸支架 ─────────────────────────────────────────────
def _hub(p, r, x0, x1):
    return g.cyl((x0, *p), (x1, *p), r)


def bracket(xw, x_main, x_just, x_se, cap):
    """A 字形支架：xw 為腹板 X 範圍；x_* 為三個軸承的 X 範圍；cap=True 時主軸承上半由蓋承接。"""
    a, b = xw
    y, z = P.CAM_AXIS
    ju, se = P.JUST_SHAFT, P.SE_PIVOT
    w0, w1 = a + .30, b - .30
    s = [g.ex("x", g.thick([(3.6, 19.0), (6.0, 22.2), (9.2, 28.0)], [1.7, 1.3, 1.7], 5), a, b),
         g.ex("x", g.thick([(ju[0] - .2, ju[1] - 1.4), (ju[0] + .5, 25.5), se], [2.2, 1.5, 1.5], 6), a, b),
         g.ex("x", g.fillet([(3.0, TOP - .04), (17.6, TOP - .04), (17.6, 19.9), (3.0, 19.9)], .2), a, b),
         g.ex("x", [(4.4, 19.2), (18.4, 19.2), (se[0] - .4, se[1]), (y + .6, z + 1.7), (y - 1.6, z - .6)], w0, w1),
         g.ex("x", g.thick([(y + 1.2, z + 1.2), (16.8, 32.0), (se[0] - .8, se[1] + .1)], [1.1, .9, 1.2], 4), a, b),
         _hub((y, z), 2.35, *x_main), _hub(ju, 1.16, *x_just), _hub(se, 1.16, *x_se)]
    for q in (4.6, 15.3):                                       # 前、後底腳；外側伸出一塊給螺栓，螺栓頭上方沒有腹板才退得出來
        s.append(g.box(min(a, x_main[0]) + .05, max(b, x_main[1]) - .05, q - 1.45, q + 1.45, TOP - .04, 19.75))
    e = -1 if a < 0 else 1
    for yy, _ in (BRK_FIX_L if a < 0 else BRK_FIX_R)["bolt"]:
        xx = (a if e < 0 else b) + e * BRK_BOLT
        s.append(g.box(*sorted((xx + e * .72, xx - e * .9)), yy - .85, yy + .85, TOP - .04, 19.75))
    m = [g.ex("x", g.fillet([(7.4, 20.6), (14.0, 20.6), (12.6, 26.2), (10.2, 26.2)], [.8, .8, 1, 1]), a - 1, b + 1),
         g.ex("x", g.fillet([(15.6, 24.4), (17.5, 24.4), (18.5, 30.0), (14.4, 29.6)], .8), a - 1, b + 1)]
    return s, m


# 各支架底腳的螺栓（Y、長；X 在腹板外緣再往外 BRK_BOLT）與定位銷（在主軸承哪一側、Y、長）：EP5 步驟 3
BRK_BOLT = .70
BRK_FIX_L = dict(bolt=[(3.95, 2.75), (15.5, 2.75)], pin=[(1, 5.3, .875), (1, 14.7, .875)])
BRK_FIX_R = dict(bolt=[(3.95, 2.25), (15.5, 2.75)], pin=[(-1, 4.6, .875), (-1, 15.3, 1.25)])


def _brackets(A):
    y, z = P.CAM_AXIS
    ju, se = P.JUST_SHAFT, P.SE_PIVOT
    rb = P.CAM_SHAFT_D / 2 + .22                                  # 軸承瓦外徑
    out = {}
    for name, xw, xm, xj, xs, ft in (("FR_CamBracketL", (-15.60, -13.95), P.BRK_L, (-16.25, -12.75), (-16.0, -12.6), BRK_FIX_L),
                                     ("FR_CamBracketR", (7.40, 9.05), P.BRK_R, (6.60, 9.85), (6.70, 9.45), BRK_FIX_R)):
        s, m = bracket(xw, xm, xj, xs, name.endswith("R"))
        it = out[name] = A.add(name, s, minus=m, cast=dict(fillet=.32, round_=.10, voxel=.10), parent="FR_Base")
        A.cut(it, g.box(xm[0] - 1, xm[1] + 1, 1, 20, TOP - 4, TOP),              # 斜腿伸到台面以下的部分全部切掉
              g.cyl((xm[0] - 1, y, z), (xm[1] + 1, y, z), rb, 64),
              g.cyl((xm[0] - 1, y, z), (xm[0], y, z), 2.9), g.cyl((xm[1], y, z), (xm[1] + 1, y, z), 2.9))
        for p, d, xr in ((ju, P.SHAFT_D["just"], xj), (se, P.SHAFT_D["se"], xs)):
            A.cut(it, g.hole((xr[0] - 1, *p), (xr[1] + 1, *p), d / 2 + .125, 40),
                  g.cyl((xr[0] - .5, *p), (xr[0], *p), 1.6), g.cyl((xr[1], *p), (xr[1] + .5, *p), 1.6))
            A.add("FR_ShaftBearing", g.cyl((xr[0], *p), (xr[1], *p), d / 2 + .124, 40, ch=.02, bore=d / 2 + .002),
                  ((xr[0] + xr[1]) / 2, *p), parent=name)
        px = {-1: xm[0] + .36, 1: xm[1] - .38}                    # 離開腹板根部的圓角，上方才拔得出來
        for yy, L in ft["bolt"]:
            A.screw("FR_BoltLarge", .75, L, (xw[0] - BRK_BOLT if xw[0] < 0 else xw[1] + BRK_BOLT, yy, 19.75), (0, 0, -1), "hex", through=[name],
                    into="FR_Base", hh=.48, spot=1.0)
        for q, yy, L in ft["pin"]:
            zt = min(TOP + L / 2, 19.73)                          # 一半在底腳、一半在底座；底腳在銷的位置銑低
            _dowel(A, .3125, L, (px[q], yy, zt), (0, 0, -1), name, "FR_Base")
            A.cut(it, g.cyl((px[q], yy, zt), (px[q], yy, 20.6), .30, 28))
    # 右支架上蓋 A-180（C52 p.142）：主軸承由中心水平面分開；拱頂往上收成一支直立的耳，拉桿由耳上的孔穿過
    r = out["FR_CamBracketR"]
    x0, x1 = P.BRK_R
    xm = (x0 + x1) / 2
    zt = z + 4.10                                                 # 拉桿高 B：同頁照片以軸孔 3.25 校正得 4.2
    half = g.box(x0 - .6, x1 + .6, y - 3.1, y + 3.36, z, z + 4)
    A.cut(r, half)
    cap = [g.cut(g.cyl((x0, y, z), (x1, y, z), 2.35, 64), g.box(x0 - 1, x1 + 1, y - 4, y + 4, z - 4, z - .06)),
           g.box(x0 + .25, x1 - .25, y - 3.0, y + 3.0, z - .06, z + .95),
           g.ex("x", [(y - 2.1, z + 1.3), (y - .62, z + 3.1), (y - .56, zt + .82), (y + .56, zt + .82), (y + .62, z + 3.1), (y + 2.1, z + 1.3)], xm - .6, xm + .6)]
    A.add("FR_CamBracketCap", cap, at=((x0 + x1) / 2, y, z), cast=dict(fillet=.3, round_=.08, voxel=.09))
    A.cut("FR_CamBracketCap", g.box(x0 - 1, x1 + 1, y - 4, y + 4, z - .4, z), g.cyl((x0 - 1, y, z), (x1 + 1, y, z), rb, 64),
          g.box(x0 - 1, x0, y - 4, y + 4, z - 1, z + 4), g.box(x1, x1 + 1, y - 4, y + 4, z - 1, z + 4),
          g.box(x0 - 1, x1 + 1, y - 3.2, y - 2.42, z + .85, z + 2), g.box(x0 - 1, x1 + 1, y + 2.42, y + 3.2, z + .85, z + 2))
    A.fuse(r, g.box(x0 + .25, x1 - .25, y - 3.0, y + 3.0, z - 1.3, z + .02))
    for q, xx in ((-2.68, x0 + 1.0), (2.68, x1 - 1.0)):             # 兩支 3/4×3 1/4，對角；一支 1/4 定位銷（EP5 步驟 10）
        A.screw("FR_BoltLarge", .75, 3.25, (xx, y + q, z + .85), (0, 0, -1), "hex", through=["FR_CamBracketCap"],
                into="FR_CamBracketR", hh=.48, hd=1.0, spot=1.2)
    _dowel(A, .25, .875, (x1 - 1.0, y - 2.68, z + .45), (0, 0, -1), "FR_CamBracketCap", "FR_CamBracketR")
    A.cut("FR_CamBracketCap", g.hole((x1 - 1.0, y - 2.68, z + .3), (x1 - 1.0, y - 2.68, z + 1.2), .127, 16))
    # 拉桿 A-14：長六角螺栓，由耳的後面穿過、往前旋入立柱後壁；上方一支 1/4-24×1/2 的小螺絲鎖住（EP5 步驟 10）
    yc, yb = C["y1"], y + .50
    A.add("FR_CapTieRod", g.union(g.cyl((xm, yc - .95, zt), (xm, yb + .06, zt), .25, 28, ch=.03),
                                  g.ex("y", g.circle(xm, zt, .505, 6), yb, yb + .40, ch=.04)), (xm, 5.0, zt))
    A.fuse("FR_Column", g.cyl((xm, yc - 1.2, zt), (xm, yc + .35, zt), .62))
    A.cut("FR_Column", g.hole((xm, yc - 1.1, zt), (xm, yc + 1.0, zt), .252, 28), g.box(xm - .8, xm + .8, yc + .30, yc + .7, zt - .8, zt + .8))
    A.cut("FR_CamBracketCap", g.hole((xm, y - 1.0, zt), (xm, y + 1.0, zt), .26, 28), g.box(xm - 1, xm + 1, yb, yb + .5, zt - .9, zt + 1.0),
          g.box(xm - 1, xm + 1, y - 1, y + 1, zt + .76, zt + 1.2))
    A.screw("FR_Screw", .25, .5, (xm, y, zt + .76), (0, 0, -1), "round", into="FR_CamBracketCap", parent="FR_CamBracketCap")


# ── 軸承座、螺栓、護蓋 ───────────────────────────────────────
def _vise_bearings(A):
    d = P.SHAFT_D["vise"]
    for x in VISE_X:
        s = [g.ex("x", g.hull_circles([(VY, VZ, 1.12), (-14.2, VZ - 1.35, .32), (-14.2, VZ + 1.6, .32)]), x - .62, x + .62),
             g.box(x - .62, x + .62, -14.3, -13.76, VZ - 1.62, VZ + 1.92)]
        it = A.add("FR_ViseShaftBearing", s, (x, VY, VZ), cast=dict(fillet=.18, round_=.08, voxel=.07), parent="FR_Base")
        A.cut(it, g.box(x - 1, x + 1, -13.80, -13.4, VZ - 3, VZ + 3), g.box(x - .8, x - .58, -17, -13, VZ - 3, VZ + 3),
              g.box(x + .58, x + .8, -17, -13, VZ - 3, VZ + 3), g.hole((x - 1, VY, VZ), (x + 1, VY, VZ), d / 2 + .002, 40))
        for zz in (VZ - 1.36, VZ + 1.62):
            A.screw("FR_BoltLarge", .5, 1.9, (x, -14.26, zz), (0, 1, 0), "hex", through=[it.name], into="FR_Base", hh=.33, spot=2.0)


def _dowel(A, d, L, p, n, through, into):
    """定位銷：p 為外端中心、n 為打入方向；外端與零件表面齊平（EP5：對位後打到齊平）。"""
    p, n = np.asarray(p, float), np.asarray(n, float)
    A.add("FR_Dowel", g.cyl(p, p + n * L, d / 2, 20, ch=.02), p + n * L / 2, parent=into)
    for q in (through, into):
        A.cut(q, g.hole(p - n * .06, p + n * (L + .05), d / 2 + .0005, 20))


def _bolts(A):
    zc = TOP + .95
    A.cut("FR_Column", g.box(9.75, 12, -14, 3, zc, zc + .6))
    for x, y, L in COL_BOLT:
        t = .10 if L > 2.5 else 0                       # 左前角墊圈
        b = A.screw("FR_BoltLarge", .75, L, (x, y, zc + t), (0, 0, -1), "hex", through=["FR_Column"], into="FR_Base", hh=.48, spot=.9)
        # 螺栓頭上方要有退出的空間：外側兩支讓開後壁上的座墊；內側兩支穿過橫隔角上的缺口，升到右壁大窗的高度再拿出來
        inner = x < C["x1"]
        A.cut("FR_Column", g.cyl((x, y, zc), (x, y, 23.75 if inner else zc + L + .75), .72, 36))
        if inner:
            legs = [(0, 0, 25.0 - (zc + t - L)), (0, 1.5 if y < -6 else -1.6, 0), (1, 0, 0)]
            A.route(b, legs)
        if t:
            w = A.add("FR_BoltWasher", g.cyl((x, y, zc), (x, y, zc + t), .74, 36, ch=.015, bore=.39), (x, y, zc), parent="FR_Column", bevel=0)
            A.cut("FR_Column", g.cyl((x, y, zc), (x, y, 23.75), .78, 36))
            A.route(w, [(0, 0, 26.5 - zc), *legs[1:]])
    for x, y in COL_PIN:
        _dowel(A, .375, 1.125, (x, y, zc - .02), (0, 0, -1), "FR_Column", "FR_Base")


def _covers(A):
    add = A.add
    y = P.FACE_Y[0]
    # 上梁銘牌：凸字與凸框（實機照片兩端 X 14.36、26.24；長高比 6.4）
    xa, xb, za, zb, yf = 14.36, 26.24, 75.17, 77.02, 2.05
    pl = g.ex("y", g.rrect(xa, za, xb, zb, .90), yf - .13, yf)
    rim = g.ex("y", g.rrect(xa, za, xb, zb, .90), yf - .20, yf - .12, [g.rrect(xa + .13, za + .13, xb - .13, zb - .13, .78)])
    tx = g.text_mesh("LINOTYPE", 1.36, .09)
    w = tx.v[:, 0].max()
    tx = tx.xf([[7.45 / w, 0, 0], [0, 0, -1], [0, 1, 0]]).move((xa + xb) / 2 - 7.45 / 2, yf - .12, 75.62)
    np_ = add("FR_Nameplate", g.union(pl, rim, tx), bevel=0, mat="NamePlate")
    A.cut("FR_Arch", g.box(xa - .06, xb + .06, yf - .4, yf, za - .06, zb + .06))         # 銘牌座面
    for x in (xa + .75, xb - .75):
        A.screw("FR_Screw", .164, .5, (x, yf - .13, (za + zb) / 2), (0, 1, 0), "flat", through=[np_.name], into="FR_Arch", parent=np_.name)
    # 銘板與鑄模名牌（A-826）：左半廠名、右半 MOLD 1–4 與兩條夾片。版面由實機照片 DSC05534（縮成 1500 px 寬）的
    # 像素位置換算；機號欄留白，不抄實機的號碼
    xa, xb, za, zb = -11.05, -1.88, 41.80, 45.75
    X, Z = lambda u: xa + (u - 297) / 110.7, lambda v: zb - (v - 255) / 107.1

    def bd(a, b, c, d, n=.15, w=.05):                    # 四角內凹成階梯的凸框；角落讓給小釘
        o = lambda a, b, c, d: [(a + n, c), (b - n, c), (b - n, c + n), (b, c + n), (b, d - n), (b - n, d - n), (b - n, d), (a + n, d),
                                (a + n, d - n), (a, d - n), (a, c + n), (a + n, c + n)]
        return g.ex("y", o(a, b, c, d), y - .115, y - .07, [o(a + w, b - w, c + w, d - w)])
    parts = [g.ex("y", g.rect(xa, za, xb, zb), y - .08, y), bd(X(317), X(790), Z(661), Z(268)), bd(X(806), X(1292), Z(661), Z(268))]

    def line(t, size, u0, u1, v):                       # 字高、左右像素、底線像素
        q = g.text_mesh(t, size, .04)
        k = (u1 - u0) / 110.7 / q.v[:, 0].max()
        parts.append(q.xf([[k, 0, 0], [0, 0, -1], [0, 1, 0]]).move(X(u0), y - .075, Z(v)))
    frame = lambda u0, u1, v0, v1: g.ex("y", g.rect(X(u0), Z(v1), X(u1), Z(v0)), y - .10, y - .07, [g.rect(X(u0) + .03, Z(v1) + .03, X(u1) - .03, Z(v0) - .03)])
    line("LINOTYPE", .62, 400, 703, 342)
    line("MODEL", .24, 352, 418, 385)
    line("31", .22, 474, 512, 385)
    line("No.", .24, 549, 581, 385)
    parts += [frame(420, 540, 362, 390), frame(583, 747, 362, 390)]
    line("MANUFACTURED BY", .27, 458, 640, 432)
    line("MERGENTHALER LINOTYPE CO.", .40, 352, 750, 478)
    line("NEW YORK, U.S.A.", .32, 461, 637, 518)
    parts.append(g.ex("y", [(X(490), Z(549)), (X(548), Z(552.5)), (X(607), Z(549)), (X(548), Z(545.5))], y - .10, y - .07))
    line("ORIGINATORS AND IMPROVERS", .27, 413, 685, 601)
    line("OF THE LINOTYPE", .27, 469, 630, 631)
    line("MOLD", .48, 973, 1120, 340)
    for i in range(4):
        line(str(i + 1), .40, 897, 916, 415 + 67.5 * i)
    for u0, u1 in ((922, 947), (1150, 1178)):           # 夾片：扁條上沖出四個半圓舌，插鑄模尺寸卡
        parts.append(g.box(X(u0), X(u1), y - .11, y - .07, Z(641), Z(351)))
        xc = (X(u0) + X(u1)) / 2
        parts += [g.ex("y", [(xc + .08 * math.cos(t), Z(404 + 67.5 * i) + .13 * math.sin(t)) for t in np.linspace(0, math.pi, 13)], y - .15, y - .10) for i in range(4)]
    cp = add("FR_CoverUpperLeft", g.union(*parts), at=((xa + xb) / 2, y, 43.8), bevel=0, mat="NamePlate")
    for x in (xa + .125, xb - .125):
        for z in (za + .147, zb - .147):
            A.screw("FR_Screw", .112, .30, (x, y - .08, z), (0, 1, 0), "fil", through=[cp.name], into="FR_FacePlate", parent=cp.name, hh=.05, hd=.17)
    # 第一升降夾口行止動移轉桿護罩（EP31 Fig. 5 #30）：薄殼
    o = g.fillet([(-17.2, 47.35), (-13.0, 46.70), (-8.55, 46.70), (-8.55, 49.25), (-13.0, 49.25), (-17.2, 48.95)],
                 [.4, .5, .2, .2, .5, .4])
    shell = g.cut(g.ex("y", o, -18.6, y), g.ex("y", g.inset(o, .12).tolist(), -18.48, y + 1),
                  g.box(-8.75, -8.3, -18.45, y + 1, 46.85, 49.1))
    add("FR_CoverSlide", shell, bevel=.02, mat="SteelPaint")


def build(A):
    _frame_base(A)
    _column(A)
    _elev_support(A)
    _dist_support(A)
    _face_plate(A)
    _arch(A)
    fy, fz = P.FE_SHAFT
    d = P.SHAFT_D["fe"]
    for a, b in FE_BRG:
        A.add("FR_ShaftBearing", g.cyl((a, fy, fz), (b, fy, fz), d / 2 + .124, 40, ch=.02, bore=d / 2 + .002),
              ((a + b) / 2, fy, fz), parent="FR_Base")
    _brackets(A)
    _vise_bearings(A)
    _bolts(A)
    _covers(A)
