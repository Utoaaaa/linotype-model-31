"""11 機架與護蓋：底座、立柱、面板架、拱架、凸輪軸支架、軸承座、護蓋與小件。

外形依 LINE49 正面照（校正相機反算輪廓）、EP31 p.3 平面圖、Fig. 1、2、6、7、11、INT Fig. 172；
讀值見 research/notes/07、09。鑄件以「重疊實體 → 距離場圓角 → 切加工面」建立，其他機構用
A.fuse／A.pad／A.cut 在這些鑄件上加自己的凸台、座面與孔。
"""
import math

from . import geom as g
from . import params as P

FEET = {"RL": (-14.75, 13.75), "FL": (-13.75, -11.0), "RR": (26.5, 18.375), "FR": (26.5, -16.375)}
FOOT_R = 1.30
TOP, ARM = P.BASE_TOP, P.ARM_TOP
C = P.COL
VY, VZ = P.VISE_SHAFT
VISE_X = (-12.10, 2.40)             # 兩個夾口架軸承座的中心 X
FE_BRG = ((-18.35, -16.45), (9.20, 11.10))      # 第一升降臂軸的兩個軸承（底座後臂）
SPRING_AT = ((-10.05, 11.9), (-0.85, 12.0))     # 齊行、夾口閉合彈簧座中心
SPRING_SEAT = 4.90

# 各腳立腹板的上緣輪廓 (s, z)：由腳端到腰部再往上到台面。FR、FL 由 LINE49 反算；RR、RL 由可見段補齊
WEB = {
    "FR": [(30.1, 2.3), (28.6, 3.9), (26.7, 5.1), (24.6, 5.75), (21.8, 5.6), (18.8, 6.4), (16.5, 7.65), (15.2, 9.5),
           (15.25, 11.6), (15.5, 12.8), (15.5, 17.9)],
    "RR": [(31.3, 3.5), (29.8, 5.3), (27.1, 7.15), (24.5, 7.8), (21.6, 8.2), (18.0, 9.2), (15.6, 11.0), (14.6, 13.4),
           (14.6, 17.9)],
    "FL": [(16.4, 2.3), (15.8, 2.85), (14.7, 4.0), (13.1, 5.0), (11.9, 6.3), (11.1, 8.1), (10.85, 9.9), (11.3, 11.6),
           (12.0, 13.0), (12.0, 17.9)],
    "RL": [(19.0, 3.6), (17.6, 4.4), (15.8, 5.4), (14.0, 7.2), (13.0, 9.6), (13.0, 12.5), (14.0, 14.6), (14.0, 17.9)],
}


def _polar(k):
    x, y = FEET[k]
    return math.hypot(x, y), math.degrees(math.atan2(y, x))


def _loft_x(st):
    """沿 +X 的矩形截面放樣：st = [(s, 半寬, z0, z1), …]。"""
    return g.loft([[(s, -w, a), (s, w, a), (s, w, b), (s, -w, b)] for s, w, a, b in st])


# ── 底座 ─────────────────────────────────────────────────────
def base():
    shell = [g.revolve([(0, 1.35), (5.9, 1.35), (5.9, 14.5), (6.7, 16.6), (7.6, 17.9), (0, 17.9)], 96),
             g.revolve([(0, 1.25), (6.85, 1.25), (6.85, 1.95), (0, 1.95)], 96)]
    for k in FEET:
        S, a = _polar(k)
        top = [(s, z) for s, z in WEB[k]]
        web = [(1.0, 1.35), (S - .8, 1.35)] + top + [(1.0, 17.9)]
        shell.append(g.ex("y", web, -.5, .5).rot("z", a))
        zm = 1.95 if S > 25 else 1.55
        shell.append(_loft_x([(4.0, 1.5, 1.25, 1.95), (9.0, 1.42, zm - .12, zm + .58), (S - 4.4, 1.32, 1.15, 1.85),
                              (S - 3.0, 1.32, .75, 1.95), (S, FOOT_R, .62, 2.10)]).rot("z", a))
        x, y = FEET[k]
        shell.append(g.cyl((x, y, .62), (x, y, 2.10), FOOT_R, 48))
    body = g.casting(*shell, fillet=1.15, round_=.14, voxel=.16)

    s = [body]
    # 台面：左翼與右翼往後承接凸輪軸支架，後方中央留給兩支彈簧，右前伸出承接立柱
    s.append(g.ex("z", g.fillet([(-16.9, 16.4), (-16.9, 1.6), (-13.4, .2), (-13.4, -8.4), (1.95, -8.4), (1.95, -13.0),
                                 (11.2, -13.0), (11.2, -8.4), (18.4, -8.4), (18.4, 2.5), (10.7, 4.2), (10.7, 16.4),
                                 (5.7, 16.4), (5.7, 9.9), (-12.2, 9.9), (-12.2, 16.4)],
                                [.8, 1.2, 1.2, 4.6, .3, .5, .5, .6, 0, 0, 1.2, .8, .8, 1.5, 1.5, .8]), 17.75, TOP + .06))
    # 縱向大梁（INT Fig. 172 側視形）：左梁與右梁
    beam = [(-8.4, 18.0), (-8.4, 14.4), (-6.6, 13.6), (1.7, 13.6), (3.0, 15.0), (9.3, 15.6), (13.0, 14.4), (16.2, 15.2),
            (16.2, 18.0)]
    s.append(g.ex("x", g.fillet(beam, [0, 1, 1, 1, 1.5, 2, 2, .8, 0]), -15.6, -14.4))
    s.append(g.ex("x", g.fillet(beam, [0, 1, 1, 1, 1.5, 2, 2, .8, 0]), 7.6, 8.8))
    s.append(g.box(-15.0, -4.0, -1.2, 0, 13.8, 18.0))       # 左梁與圓筒之間的橫肋
    # 後裙板：兩支彈簧前方，下緣拱起
    s.append(g.ex("y", g.fillet([(-15.0, 18.0), (-15.0, 14.6), (-11.6, 15.7), (4.6, 15.7), (8.2, 14.6), (8.2, 18.0)],
                                [0, .8, 2, 2, .8, 0]), 9.0, 9.9))
    # 後臂：由兩翼往下彎到第一升降臂軸的軸承
    fy, fz = P.FE_SHAFT
    arm = g.thick([(13.4, 17.2), (15.6, 15.4), (16.7, 12.6), (fy, fz)], [3.0, 2.4, 2.0, 1.9], 3)
    s.append(g.ex("x", arm, 9.35, 10.55))
    s.append(g.ex("x", arm, -16.9, -15.7))
    s.append(g.box(-16.9, -14.6, 12.6, 16.2, 14.6, 18.0))
    s.append(g.box(8.0, 10.55, 12.6, 16.2, 14.6, 18.0))
    for a, b in FE_BRG:
        s.append(g.cyl((a, fy, fz), (b, fy, fz), 1.18))
    # 右臂：前、後立壁＋頂板＋端壁
    low = [(13.1, 11.6), (14.05, 12.7), (15.6, 13.35), (17.5, 14.2), (19.7, 15.45), (21.9, 16.8), (23.7, 17.7), (26.4, 18.1)]
    side = [(9.0, 17.9), (9.0, 13.0), (12.9, 9.8)] + low + [(26.4, ARM - .3), (17.6, ARM - .3), (16.9, 18.4)]
    s.append(g.ex("y", side, -8.45, -7.55))
    s.append(g.ex("y", [(9.0, 17.9), (9.0, 14.0), (13.6, 13.4)] + low[2:] + [(26.4, ARM - .3), (17.6, ARM - .3), (16.9, 18.4)],
                  1.6, 2.5))
    s.append(g.box(17.1, 26.4, -8.45, 2.5, ARM - .95, ARM + .06))
    s.append(g.box(25.6, 26.4, -8.45, 2.5, 18.05, ARM - .1))
    s.append(g.box(17.1, 18.0, -8.45, 2.5, TOP - .9, ARM - .1))
    s.append(g.box(12.6, 26.0, -3.4, -2.6, ARM - 2.6, ARM - .3))
    # 夾口架軸承臂：由台面前緣往前下彎
    for x in VISE_X:
        s.append(g.ex("x", g.fillet([(-6.0, 18.0), (-8.6, 18.0), (-10.6, 16.4), (-13.7, 14.9), (-13.9, 14.7), (-13.9, 11.3),
                                     (-13.0, 11.1), (-9.4, 13.0), (-6.0, 13.9)], [0, 0, 2, .6, .1, .2, .8, 2.5, 0]),
                      x - .6, x + .6))
    s.append(g.box(1.8, 8.6, -9.0, -7.6, 13.9, 18.0))
    s.append(g.box(-14.8, -11.5, -8.6, -7.0, 14.0, 18.0))
    # 彈簧座：碗形，左座靠左後腳、右座以肋接圓筒凸緣
    for x, y in SPRING_AT:
        s.append(g.revolve([(0, 1.55), (1.35, 1.55), (1.72, 2.4), (1.72, SPRING_SEAT + .55), (0, SPRING_SEAT + .55)], 48).move(x, y, 0))
    s.append(_loft_x([(5.5, .55, 1.3, 7.0), (11.0, .5, 1.6, 4.6)]).rot("z", math.degrees(math.atan2(12.0, -.85))))
    s.append(_loft_x([(5.5, 1.5, 1.25, 1.95), (12.0, 1.3, 1.6, 2.3)]).rot("z", math.degrees(math.atan2(12.0, -.85))))
    s.append(g.box(-11.2, -8.8, 8.6, 11.9, 1.6, 4.4))

    m = [g.revolve([(0, .5), (4.95, .5), (4.95, 14.4), (5.6, 16.6), (5.6, 17.0), (0, 17.0)], 96)]       # 圓筒內部
    # 前窗（L49：X −3.8…1.8、Z 2.8…9.1）；第一升降長桿由左半通過，故向左、向上加寬
    win = g.fillet([(-5.6, 2.55), (-2.0, 2.95), (1.9, 2.95), (1.9, 9.1), (-3.2, 9.1), (-3.2, 11.9), (-5.6, 11.9)],
                   [1.4, 1, 1.9, 1.7, .6, .7, .7])
    m.append(g.ex("y", win, -9.0, -3.0))
    m.append(g.ex("y", g.fillet([(-8.2, 2.35), (3.4, 2.35), (4.2, 8.0), (4.2, 13.4), (-9.0, 13.4), (-9.0, 8.0)],
                                [1.8, 1.8, 3, 1.8, 1.8, 3]), 3.0, 9.0))
    for x, y in SPRING_AT:
        m.append(g.cyl((x, y, SPRING_SEAT), (x, y, 9.0), 1.42, 48))
    # 右臂減重窗（後壁）
    m.append(g.ex("y", g.fillet([(18.9, 16.6), (24.8, 18.4), (24.8, 18.9), (18.9, 18.9)], .25), 1.2, 3.0))
    return s, m


def _frame_base(A):
    s, m = base()
    b = A.add("FR_Base", s, minus=m, cast=dict(fillet=.42, round_=.12, voxel=.13))
    A.cut(b, g.box(-17.4, 18.0, -13.6, 17.0, TOP, TOP + .3), g.box(17.0, 27.0, -9.0, 3.0, ARM, ARM + .3))
    fy, fz = P.FE_SHAFT
    for x0, x1 in FE_BRG:
        A.cut(b, g.hole((x0 - .3, fy, fz), (x1 + .3, fy, fz), P.SHAFT_D["fe"] / 2 + .125, 40),
              g.cyl((x0 - .3, fy, fz), (x0, fy, fz), 1.5), g.cyl((x1, fy, fz), (x1 + .3, fy, fz), 1.5))
    for x in VISE_X:
        A.cut(b, g.box(x - .9, x + .9, -14.4, -13.80, 10.6, 15.6))
    for x, y in SPRING_AT:
        A.cut(b, g.hole((x, y, 1.0), (x, y, 6.0), .20, 20))
    for k, (x, y) in FEET.items():
        A.cut(b, g.hole((x, y, 0), (x, y, 3), .362, 28), g.box(x - 2, x + 2, y - 2, y + 2, 2.10, 2.5))
        scr = g.union(g.turned((0, 0, .2), (0, 0, 1), [(0, .26), (.10, .36), (2.4, .36)], 28),
                      g.ex("z", g.circle(0, 0, .60, 6), 2.10, 2.66, ch=.05))
        it = A.add("FR_FootScrew", scr, (x, y, 0), local=True, kind="screw", bevel=0)
        A.add("FR_FootPad", g.cut(g.turned((0, 0, 0), (0, 0, 1), [(0, 1.05), (.05, 1.12), (.3, 1.12), (.42, .8)], 40),
                                  g.hole((0, 0, .2), (0, 0, 1), .38)), (x, y, 0), local=True, parent=it.name)


# ── 立柱（含後橫梁與右塔） ───────────────────────────────────
def column():
    x0, x1, y0, y1, z1 = (C[k] for k in ("x0", "x1", "y0", "y1", "z1"))
    s = [g.box(x0, x1, y0, y0 + .85, TOP, z1), g.box(x0, x1, y1 - .85, y1, TOP, z1),
         g.box(x0, x0 + .85, y0, y1, TOP, z1), g.box(x1 - .85, x1, y0, y1, TOP, z1),
         g.box(x0, x1, y0, y1, z1 - .8, z1 + .06),
         g.box(x0 - .25, x1 + 1.3, y0 - .35, y1 + 1.2, TOP - .06, TOP + .95),
         g.box(x0, x1, y0, y1, 23.0, 23.6), g.box(x0, x1, y0, y1, 31.6, 32.1)]
    # 三支桿軸的軸承凸台（前、後壁）
    for (x, z), r in ((P_TR, 1.05), (P_DL, 1.05), (P_SB, .98)):
        s.append(g.cyl((x, y0 - .30, z), (x, y0 + 1.6, z), r))
        s.append(g.cyl((x, y1 - 1.6, z), (x, y1 + .35, z), r))
    # 後橫梁：由立柱到右塔
    s += [g.box(x1 - .6, 34.9, y1 - .75, y1, 32.4, 42.0), g.box(x1 - .6, 34.9, y1 - 2.4, y1 + .5, 41.2, 42.0),
          g.box(x1 - .6, 34.9, y1 - 2.0, y1 + .3, 32.4, 33.2)]
    # 右塔（EP31 Fig. 6）：箱形，後緣呈 S 形往上往後
    side = [(-6.15, ARM), (1.2, ARM), (.6, 25.5), (.3, 28.2), (1.9, 30.8), (3.2, 32.6), (3.4, 34.2), (3.4, 39.0), (-6.15, 39.0),
            (-5.6, 33.0)]
    side = g.fillet(side, [0, 0, 4, 3, 3, 2, 1, .4, .4, 2])
    s += [g.ex("x", side, 19.0, 19.8), g.ex("x", side, 25.0, 25.8),
          g.box(19.0, 25.8, -6.15, -5.4, ARM, 32.0), g.box(19.0, 25.8, -.2, .6, ARM, 29.0),
          g.box(19.0, 34.9, -.75, .2, 32.4, 42.0),
          g.box(18.4, 26.4, -7.5, 1.9, ARM - .06, ARM + .95), g.box(18.7, 26.1, -6.9, 1.6, ARM + .9, ARM + 1.9)]
    # 右側懸臂：拱架右腳座
    s.append(g.ex("y", g.fillet([(25.0, 30.6), (30.2, 33.4), (34.9, 38.6), (34.9, 42.0), (25.0, 42.0)], [0, 5, 3, 0, 0]), -.75, .1))
    # 拱架座（兩腳）
    for a, b in ((5.9, 9.2), (31.7, 35.0)):
        s.append(g.box(a, b, y1 - .5, 5.75, 41.0, 42.06))
        for x in (a + .25, b - .85):
            s.append(g.ex("x", [(y1 - .4, 37.4), (5.5, 40.7), (5.5, 41.4), (y1 - .4, 41.4)], x, x + .6))
    # 面板架的四個接點：右側兩個托座、上方一個托座
    s += [g.box(12.6, 16.0, y0 - 2.7, .1, 32.4, 33.3), g.box(23.6, 27.6, -14.9, .1, 32.4, 33.3),
          g.box(5.4, 9.5, -14.9, y0 + .5, 48.0, 48.92),
          g.box(5.5, 6.3, y0 - .05, y0 + .8, z1 - 2.0, 48.9), g.box(8.5, 9.3, y0 - .05, y0 + .8, z1 - 2.0, 48.9),
          g.box(x1 - .6, 27.6, -7.2, -6.4, 32.4, 35.0), g.box(12.6, 13.4, -14.9, 0, 32.4, 36.5),
          g.box(26.8, 27.6, -14.9, 0, 32.4, 36.5)]
    for a, b in ((12.6, 16.0), (23.6, 27.6)):
        s.append(g.box(a, b, -15.44, -14.6, 32.4, 36.5))
    s.append(g.box(5.4, 9.5, -15.44, -14.6, 48.0, 48.92))
    m = [g.ex("x", g.fillet([(-10.4, 34.6), (-3.2, 34.6), (-1.9, 38.2), (-6.4, 42.6), (-10.4, 42.6)], [1, 1.2, 1.4, 1.4, 1]), x0 - 1, x0 + 1.2),
         g.ex("x", g.fillet([(-10.4, 26.0), (-2.6, 26.0), (-2.6, 30.4), (-10.4, 30.4)], .7), x0 - 1, x0 + 1.2),      # 滑道中間的窗
         g.ex("x", g.fillet([(-10.6, 24.6), (-2.0, 24.6), (-2.0, 30.8), (-10.6, 30.8)], 1.0), x1 - 1.2, x1 + 1.0),
         g.ex("x", g.fillet([(-10.6, 33.4), (-2.0, 33.4), (-2.0, 40.4), (-10.6, 40.4)], 1.0), x1 - 1.2, x1 + 1.0),
         g.ex("y", g.fillet([(11.4, 34.2), (17.6, 34.2), (17.6, 40.4), (11.4, 40.4)], 1.0), -2.0, 1.5),
         g.ex("y", g.fillet([(27.0, 36.6), (30.0, 36.6), (32.6, 39.4), (32.6, 40.4), (27.0, 40.4)], .7), -2.0, 1.5),
         g.ex("y", g.fillet([(6.2, 37.6), (8.0, 37.6), (8.0, 42.6), (3.9, 42.6), (3.9, 37.6)], .6), y0 - .5, y0 + 1.0)]
    return s, m


P_TR, P_DL, P_SB = (4.50, 33.40), (5.60, 25.60), (4.00, 21.30)     # 與 kin.TR／DL 的軸心一致（build 時核對）


def _column(A):
    from . import kin as K
    assert (P_TR, P_DL, P_SB) == (K.TR.SHAFT, K.DL.SHAFT, K.TR.SB_SHAFT)
    s, m = column()
    c = A.add("FR_Column", s, minus=m, cast=dict(fillet=.34, round_=.11, voxel=.12), parent="FR_Base")
    y0, y1 = C["y0"], C["y1"]
    A.cut(c, g.box(1.0, 12.0, -14.0, 3.0, TOP - .3, TOP), g.box(18.0, 27.0, -8.0, 2.4, ARM - .3, ARM),
          g.box(5.0, 10.0, -1.0, 6.2, 42.0, 42.3), g.box(31.0, 35.6, -1.0, 6.2, 42.0, 42.3),
          g.box(2.0, 28.4, -15.8, P.FACE_Y[1], 32.0, 50.0))
    for (x, z), d in ((P_TR, P.SHAFT_D["tr"]), (P_DL, P.SHAFT_D["dl"]), (P_SB, P.SHAFT_D["sb"])):
        A.cut(c, g.hole((x, y0 - 1, z), (x, y0 + 2.2, z), d / 2 + .125, 36), g.hole((x, y1 - 2.2, z), (x, y1 + 1, z), d / 2 + .125, 36),
              g.box(x - 1.3, x + 1.3, y0 - .6, y0 - .25, z - 1.3, z + 1.3), g.box(x - 1.3, x + 1.3, y1 + .30, y1 + .6, z - 1.3, z + 1.3))
        for a, b in ((y0 - .25, y0 + 1.45), (y1 - 1.45, y1 + .30)):
            A.add("FR_ShaftBearing", g.cyl((x, a, z), (x, b, z), d / 2 + .124, 40, ch=.02, bore=d / 2 + .002), (x, (a + b) / 2, z), parent=c.name)


# ── 面板架 ───────────────────────────────────────────────────
def face_plate():
    y0, y1 = P.FACE_Y
    # 右段上緣降到 47.9：字模由字模庫下端越過面板上緣，落進前面的組字導片（path.entrance_walls）
    out = [(-11.4, 37.2), (3.6, 37.2), (4.6, 36.2), (4.6, 31.2), (28.3, 31.2), (28.3, 47.9), (11.3, 47.9),
           (10.5, 49.6), (8.2, 49.6), (7.6, 50.2), (-11.4, 50.2)]
    m = g.ex("y", g.fillet(out, [.4, .6, .6, .4, .4, .4, .4, .4, .3, .3, .4]), y0, y1)
    m = g.union(m, g.box(-10.0, 10.2, y1 - .05, y1 + .5, 49.0, 49.6), g.box(-11.4, -10.8, y1 - .05, y1 + .5, 37.6, 49.9),
                g.box(9.6, 28.3, y1 - .05, y1 + .5, 47.2, 47.8), g.box(9.6, 10.2, y1 - .05, y1 + .5, 47.2, 49.6),
                g.box(16.6, 23.0, y1 - .05, y1 + .5, 31.2, 31.9))
    t = [g.ex("y", g.fillet([(-2.4, 46.62), (4.9, 46.62), (4.9, 51), (-2.4, 51)], [.3, .3, 0, 0]), y0 - 1, y1 + 1),  # 第二升降臂帶字模後擺的缺口
         g.box(-11.6, 13.2, y0 - 1, y1 + 1, 40.20, 41.14),                 # 傳送滑座滑道
         g.box(-10.6, 10.0, y0 - 1, y1 + 1, 46.62, 47.40),                 # 移轉滑座與間隔楔 pawl 的滑道
         g.box(5.7, 10.7, y0 - 1, y1 + 1, 32.4, 39.3),                     # 組字升降架後方開口
         g.ex("y", g.fillet([(16.6, 33.2), (23.0, 33.2), (23.0, 46.4), (19.5, 46.4), (16.6, 42.2)], .8), y0 - 1, y1 + 1)]
    return g.cut(m, *t)


# ── 拱架 ─────────────────────────────────────────────────────
def arch():
    leg = g.fillet([(2.6, 42.0), (5.6, 42.0), (8.3, 49.0), (8.3, 57.5), (8.0, 78.9), (4.6, 78.9), (4.2, 74.0),
                    (2.9, 57.5), (2.6, 49.0)], [.2, .4, 6, 8, .6, .6, 3, 8, 6])
    s = [g.ex("x", leg, 6.1, 8.0), g.ex("x", leg, 33.9, 35.1),
         g.ex("y", g.fillet([(6.1, 75.3), (35.1, 75.3), (35.1, 78.9), (6.1, 78.9)], [0, 0, 1.3, 1.3]), 4.6, 8.0),
         g.box(6.1, 35.1, 2.7, 3.5, 42.6, 45.4), g.box(6.1, 35.1, 2.7, 5.2, 44.7, 45.4)]
    for x, q in ((8.0, 1), (33.9, -1)):
        s.append(g.ex("y", [(x - .1 * q, 45.0), (x + 3.0 * q, 45.0), (x - .1 * q, 49.4)], 2.75, 3.5))
        s.append(g.ex("y", [(x - .1 * q, 75.6), (x + 2.4 * q, 75.6), (x - .1 * q, 72.6)], 5.4, 7.2))
    for a, b in ((5.9, 9.2), (31.7, 35.1)):
        s.append(g.box(a, b, 2.6, 5.7, 41.94, 42.9))
    # 兩腿內側的減重槽與上梁後方的空腔
    pocket = [(3.7, 46.0), (5.4, 46.0), (7.3, 50.5), (7.3, 57.5), (7.0, 73.5), (5.2, 73.5), (3.9, 57.5), (3.6, 49.5)]
    m = [g.ex("x", g.fillet(pocket, .5), 7.35, 9.0), g.ex("x", g.fillet(pocket, .5), 33.0, 34.45),
         g.box(8.8, 33.1, 5.5, 9, 76.1, 78.1)]
    return s, m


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
    for q in (4.6, 15.3):                                       # 前、後底腳
        s.append(g.box(min(a, x_main[0]) + .05, max(b, x_main[1]) - .05, q - 1.45, q + 1.45, TOP - .04, 19.75))
    m = [g.ex("x", g.fillet([(7.4, 20.6), (14.0, 20.6), (12.6, 26.2), (10.2, 26.2)], [.8, .8, 1, 1]), a - 1, b + 1),
         g.ex("x", g.fillet([(15.6, 24.4), (17.5, 24.4), (18.5, 30.0), (14.4, 29.6)], .8), a - 1, b + 1)]
    return s, m


def _brackets(A):
    y, z = P.CAM_AXIS
    ju, se = P.JUST_SHAFT, P.SE_PIVOT
    rb = P.CAM_SHAFT_D / 2 + .22                                  # 軸承瓦外徑
    out = {}
    for name, xw, xm, xj, xs in (("FR_CamBracketL", (-15.60, -13.95), P.BRK_L, (-16.25, -12.75), (-16.0, -12.6)),
                                 ("FR_CamBracketR", (7.40, 9.05), P.BRK_R, (6.60, 9.85), (6.70, 9.45))):
        s, m = bracket(xw, xm, xj, xs, name.endswith("R"))
        it = out[name] = A.add(name, s, minus=m, cast=dict(fillet=.32, round_=.10, voxel=.10), parent="FR_Base")
        A.cut(it, g.box(xm[0] - 1, xm[1] + 1, 1, 20, TOP - .5, TOP),
              g.cyl((xm[0] - 1, y, z), (xm[1] + 1, y, z), rb, 64),
              g.cyl((xm[0] - 1, y, z), (xm[0], y, z), 2.9), g.cyl((xm[1], y, z), (xm[1] + 1, y, z), 2.9))
        for p, d, xr in ((ju, P.SHAFT_D["just"], xj), (se, P.SHAFT_D["se"], xs)):
            A.cut(it, g.hole((xr[0] - 1, *p), (xr[1] + 1, *p), d / 2 + .125, 40),
                  g.cyl((xr[0] - .5, *p), (xr[0], *p), 1.6), g.cyl((xr[1], *p), (xr[1] + .5, *p), 1.6))
            A.add("FR_ShaftBearing", g.cyl((xr[0], *p), (xr[1], *p), d / 2 + .124, 40, ch=.02, bore=d / 2 + .002),
                  ((xr[0] + xr[1]) / 2, *p), parent=name)
        for yy in (3.75, 5.55, 14.5, 16.2):
            for xx in (xm[0] + .45, xm[1] - .45):
                if yy in (3.75, 16.2):
                    A.screw("FR_BoltLarge", .75, 1.95, (xx, yy, 19.75), (0, 0, -1), "hex", through=[name], into="FR_Base", hh=.48, spot=1.0)
                elif xx < xm[0] + 1:
                    A.add("FR_Dowel", g.cyl((xx, yy, 18.0), (xx, yy, 19.70), .1875, 20, ch=.02), (xx, yy, 18.85), parent="FR_Base")
                    A.cut(name, g.hole((xx, yy, 18.5), (xx, yy, 20.5), .188, 20))
                    A.cut("FR_Base", g.hole((xx, yy, 17.95), (xx, yy, 19.0), .188, 20))
    # 右支架上蓋（C52 p.142）：主軸承由中心水平面分開
    r = out["FR_CamBracketR"]
    x0, x1 = P.BRK_R
    half = g.box(x0 - .6, x1 + .6, y - 3.1, y + 3.36, z, z + 4)
    A.cut(r, half)
    cap = [g.cut(g.cyl((x0, y, z), (x1, y, z), 2.35, 64), g.box(x0 - 1, x1 + 1, y - 4, y + 4, z - 4, z - .06)),
           g.box(x0 + .25, x1 - .25, y - 3.0, y + 3.0, z - .06, z + .95),
           g.ex("x", g.hull_circles([(y - 1.2, z + 2.3, .55), (y + .3, z + 2.0, .7)]), x0 + 1.0, x1 - 1.0)]
    A.add("FR_CamBracketCap", cap, at=((x0 + x1) / 2, y, z), cast=dict(fillet=.3, round_=.08, voxel=.09))
    A.cut("FR_CamBracketCap", g.box(x0 - 1, x1 + 1, y - 4, y + 4, z - .4, z), g.cyl((x0 - 1, y, z), (x1 + 1, y, z), rb, 64),
          g.box(x0 - 1, x0, y - 4, y + 4, z - 1, z + 4), g.box(x1, x1 + 1, y - 4, y + 4, z - 1, z + 4),
          g.box(x0 - 1, x1 + 1, y - 3.2, y - 2.42, z + .85, z + 2), g.box(x0 - 1, x1 + 1, y + 2.42, y + 3.2, z + .85, z + 2))
    A.fuse(r, g.box(x0 + .25, x1 - .25, y - 3.0, y + 3.0, z - 1.3, z + .02))
    for q in (-2.72, 2.72):
        for xx in (x0 + .85, x1 - .85):
            A.screw("FR_BoltLarge", .625, 2.0, (xx, y + q, z + .85), (0, 0, -1), "hex", through=["FR_CamBracketCap"],
                    into="FR_CamBracketR", hh=.42, hd=.94, spot=1.2)
    # 拉桿：由上蓋前緣往前旋入立柱後壁
    zt = z + 2.3
    xm = (x0 + x1) / 2
    A.add("FR_CapTieRod", g.union(g.cyl((xm, C["y1"] - .75, zt), (xm, y - .75, zt), .3125, 28, ch=.04),
                                  g.nut_ring((xm, y - 2.05, zt), (0, 1, 0), .3125, .55, .5)), (xm, 4.0, zt))
    A.fuse("FR_Column", g.cyl((xm, C["y1"] - 1.1, zt), (xm, C["y1"] + .3, zt), .8))
    A.cut("FR_Column", g.hole((xm, C["y1"] - 1.2, zt), (xm, C["y1"] + 1.0, zt), .3145, 28), g.box(xm - 1.1, xm + 1.1, C["y1"] + .25, C["y1"] + .7, zt - 1.1, zt + 1.1))
    A.cut("FR_CamBracketCap", g.hole((xm, y - 2.6, zt), (xm, y - .7, zt), .3145, 28), g.box(xm - 1.2, xm + 1.2, y - 2.4, y - 1.50, zt - .8, zt + .8))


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
            A.screw("FR_BoltLarge", .5, 1.9, (x, -14.32, zz), (0, 1, 0), "hex", through=[it.name], into="FR_Base", hh=.33, spot=2.0)


def _bolts(A):
    dn = (0, 0, -1)
    zc = TOP + .95
    A.cut("FR_Column", g.box(1.0, 1.95, -14, 3, zc, zc + .6), g.box(10.05, 12, -14, 3, zc, zc + .6))
    for x, y in ((10.42, -11.9), (10.42, -6.0), (10.42, .4)):
        A.screw("FR_BoltLarge", .75, 1.9, (x, y, zc), dn, "hex", through=["FR_Column"], into="FR_Base", hh=.48, spot=.9)
    for y in (-10.2, -2.0):                                     # 立柱箱內由側窗鎖入
        A.screw("FR_BoltLarge", .75, 1.9, (4.6, y, zc), dn, "hex", through=["FR_Column"], into="FR_Base", hh=.48, spot=.9)
    za = ARM + .95
    for x, y in ((18.72, -5.5), (18.72, -.4), (26.12, -5.5), (26.12, -.4)):
        A.screw("FR_BoltLarge", .5, 1.6, (x, y, za), dn, "hex", through=["FR_Column"], into="FR_Base", hh=.33, spot=1.4)
    for xs in ((6.75, 8.45), (32.55, 34.25)):
        for x in xs:
            A.screw("FR_BoltLarge", .625, 2.4, (x, 4.6, 41.0), (0, 0, 1), "hex", through=["FR_Column"], into="FR_Arch", hh=.42, spot=1.0)
    yf = P.FACE_Y[0]
    for x, z in ((13.4, 33.1), (13.4, 35.7), (26.8, 33.1), (26.8, 35.7), (6.1, 48.5), (8.8, 48.5)):
        A.screw("FR_BoltLarge", .5, 1.45, (x, yf, z), (0, 1, 0), "fil", through=["FR_FacePlate"], into="FR_Column", seat=.30, hh=.28, hd=.75)
    for x, z in ((15.2, 34.4), (24.6, 34.4), (7.45, 48.5)):
        A.add("FR_Dowel", g.cyl((x, yf + .02, z), (x, yf + 1.35, z), .1563, 20, ch=.015), (x, yf + .7, z), parent="FR_Column")
        A.cut("FR_FacePlate", g.hole((x, yf - .1, z), (x, yf + 1, z), .157, 20))
        A.cut("FR_Column", g.hole((x, yf + .5, z), (x, yf + 1.4, z), .157, 20))


def _covers(A):
    add = A.add
    y = P.FACE_Y[0]
    # 銘牌：凸字與凸框
    pl = g.ex("y", g.rrect(14.0, 75.95, 26.9, 77.75, .85), 4.44, 4.62)
    rim = g.ex("y", g.rrect(14.0, 75.95, 26.9, 77.75, .85), 4.36, 4.45, [g.rrect(14.16, 76.11, 26.74, 77.59, .7)])
    tx = g.text_mesh("LINOTYPE", 1.32, .1)
    w = tx.v[:, 0].max()
    tx = tx.xf([[1, 0, 0], [0, 0, -1], [0, 1, 0]]).move(20.45 - w / 2, 4.45, 76.37)
    add("FR_Nameplate", g.union(pl, rim, tx), bevel=0, mat="NamePlate")
    A.cut("FR_Arch", g.ex("y", g.rrect(13.95, 75.90, 26.95, 77.80, .88), 4.2, 4.62))
    add("FR_CoverUpperLeft", g.ex("y", g.rrect(-11.3, 41.75, -1.86, 45.9, .25), y - .14, y, ch0=.03), bevel=0)
    # 移轉滑座錐形蓋（薄殼）
    o = g.fillet([(-16.4, 46.6), (-12.6, 45.95), (-8.5, 45.95), (-8.5, 48.5), (-12.6, 48.5), (-16.4, 48.0)],
                 [.4, .5, .2, .2, .5, .4])
    shell = g.cut(g.ex("y", o, -18.6, y), g.ex("y", g.inset(o, .12).tolist(), -18.48, y + 1),
                  g.box(-8.7, -8.3, -18.45, y + 1, 46.1, 48.35))
    add("FR_CoverSlide", shell, bevel=.02, mat="CastIronPaint")


def build(A):
    _frame_base(A)
    _column(A)
    A.add("FR_FacePlate", face_plate(), bevel=.03, parent="FR_Column")
    s, m = arch()
    A.add("FR_Arch", s, minus=m, cast=dict(fillet=.38, round_=.12, voxel=.12), parent="FR_Column")
    A.cut("FR_Arch", g.box(5, 36, 2, 6.3, 41.6, 42.0))
    fy, fz = P.FE_SHAFT
    d = P.SHAFT_D["fe"]
    for a, b in FE_BRG:
        A.add("FR_ShaftBearing", g.cyl((a, fy, fz), (b, fy, fz), d / 2 + .124, 40, ch=.02, bore=d / 2 + .002),
              ((a + b) / 2, fy, fz), parent="FR_Base")
    _brackets(A)
    _vise_bearings(A)
    _bolts(A)
    _covers(A)
