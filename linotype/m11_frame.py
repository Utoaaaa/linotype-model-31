"""11 機架與護蓋：底座、立柱、面板架、拱架、軸承座、護蓋、踏板。

外形依 LINE49 p.4 正面照與 EP31 Fig. 6、7、10、11；腳位依 EP31 p.3 平面圖。
"""
import math

import numpy as np

from . import geom as g
from . import params as P

BASE_TOP = 18.8         # 主座頂面 B
ARM_TOP = 20.2          # 右臂頂面 B
FEET = {"RL": (-14.75, 13.75), "FL": (-13.75, -11.0), "RR": (26.5, 18.375), "FR": (26.5, -16.375)}
FACE_Y = (-16.20, -15.50)
COL = dict(x0=3.4, x1=9.6, y0=-12.5, y1=0.2)


def _radial(poly_sz, ang, t):
    """在通過原點、方位角 ang 的鉛直面上，以 (s, z) 輪廓做厚 t 的立腹板。"""
    m = g.ex("y", poly_sz, -t / 2, t / 2)
    return m.rot("z", ang)


def base():
    parts = [g.revolve([(4.9, 1.0), (7.2, 1.0), (7.2, 2.1), (6.3, 2.6), (6.3, 17.6), (7.4, 17.9),
                        (7.4, BASE_TOP), (4.9, BASE_TOP)], 72)]
    for k, (x, y) in FEET.items():
        S = math.hypot(x, y)
        a = math.degrees(math.atan2(y, x))
        right = x > 0
        if right:
            top = [(S - 1.2, 2.05), (S - 3.2, 3.3), (S - 5.2, 5.0), (S - 6.2, 4.7), (23.0, 5.4), (19.6, 6.9),
                   (17.2, 9.2), (16.4, 12.0), (16.4, 17.9)]
        else:
            top = [(S - 1.2, 2.05), (S - 3.0, 3.4), (S - 5.0, 5.6), (S - 7.2, 9.0), (11.6, 12.5), (11.4, 17.9)]
        poly = [(5.4, 1.15), (S - 2.0, 1.0)] + top + [(5.4, 17.9)]
        r = [0, 0, .4, 1.5, .3, .3, 4, 4, 4, 3, 0, 0] if right else [0, 0, .4, 1.5, 2, 4, 4, 0, 0]
        parts.append(_radial(g.fillet(poly, r[:len(poly)] + [0] * (len(poly) - len(r))), a, 1.15))
        # 腳底凸緣與腳座
        fl = g.ex("z", g.hull_circles([(6.0, 0, 1.6), (S, 0, 1.55)]), 0.62, 1.55)
        parts.append(fl.rot("z", a))
        parts.append(g.cyl((x, y, 0.62), (x, y, 2.1), 1.55))
    # 右臂：兩片立腹板加頂板，下緣為照片中的弧線
    arm = g.fillet([(6.0, 17.95), (6.0, 6.5), (12.2, 7.6), (14.2, 10.8), (17.8, 13.0), (22.6, 16.6),
                    (26.4, 18.6), (26.4, ARM_TOP - .85), (18.6, ARM_TOP - .85), (17.2, 17.95)],
                   [0, 0, 3, 3, 3, 4, .4, 0, 0, 0])
    for y in (-7.4, 1.5):
        parts.append(g.ex("y", arm, y, y + 1.0))
    parts.append(g.box(17.6, 26.4, -8.5, 2.6, ARM_TOP - .95, ARM_TOP))
    # 主座頂板
    parts.append(g.ex("z", g.fillet([(-13.6, -8.4), (18.4, -8.4), (18.4, 2.6), (10.4, 9.0), (-13.6, 9.0)],
                                    [1.6, 0, 0, 1.6, 1.6]), 17.85, BASE_TOP))
    # 夾口架軸承臂、後方彈簧座
    for x in (-12.1, 2.7):
        parts.append(g.ex("x", g.fillet([(-7.0, 8.4), (-7.0, 17.9), (-8.4, 17.9), (-13.4, 13.1), (-14.6, 12.9),
                                         (-14.6, 11.6), (-13.0, 10.6)], [0, 0, 2, 1, .2, .2, 1.4]), x - .55, x + .55))
        parts.append(g.box(x - .55, x + .55, -8, 0, 14.4, 17.9))
    for x, y in ((-10.05, 11.9), (-0.85, 12.0)):
        parts.append(g.cyl((x, y, 3.3), (x, y, 4.9), 1.75))
        parts.append(g.ex("x", [(3.0, 1.5), (y, 3.4), (y, 4.7), (6.2, 7.5), (3.0, 9.0)], x - .5, x + .5))
        parts.append(g.box(min(x, 0) - .5, max(x, 0) + .5, 5.6, 6.8, 4.6, 7.8))
    # 後方桿軸承耳（第一升降臂與推出桿軸）
    fy, fz = P.FE_SHAFT
    for x in (-13.0, 3.2):
        parts.append(g.ex("x", g.hull_circles([(fy, fz, 1.15), (6.5, 12.0, 2.0)]), x - .6, x + .6))
        parts.append(g.box(min(x, 0) - .6, max(x, 0) + .6, 4.6, 6.6, 10.2, 13.6))
    m = g.union(*parts)
    tools = [g.cyl((x, y, 0), (x, y, 3), .40) for x, y in FEET.values()]
    tools += [g.cyl((-14, fy, fz), (4.6, fy, fz), .515, 40)]
    tools += [g.cyl((x, y, 2), (x, y, 6), .33) for x, y in ((-10.05, 11.9), (-0.85, 12.0))]
    # 正面拱窗（照片 X −3.8…1.8、Z 2.8…8.4）
    tools.append(g.ex("y", g.fillet([(-3.6, 2.9), (1.8, 2.9), (1.8, 8.6), (-3.6, 8.6)], 1.6), -9, -3))
    return g.cut(m, *tools)


def column():
    c = COL
    x0, x1, y0, y1 = c["x0"], c["x1"], c["y0"], c["y1"]
    z0 = BASE_TOP
    p = [g.box(x0 - .3, x1 + 1.4, y0 - .4, y1 + 1.2, z0, z0 + .9),
         g.box(x0, x1, y0, y0 + .95, z0, 44.6),
         g.box(x0, x1, y1 - .95, y1, z0, 44.6),
         g.box(x0 + 5.3, x1, y0, y1, z0, 44.6),
         g.box(x0, x0 + .9, y0, y1, 21.5, 33.2),
         g.box(x0, x1, y0, y1, 43.7, 44.6)]
    # 後橫梁與右塔
    p += [g.box(x1 - .5, 33.6, y1 - 1.7, y1, 31.6, 44.0),
          g.ex("z", g.rrect(19.0, -6.4, 25.0, 0.9, .5), ARM_TOP, 32.4),
          g.box(18.2, 26.0, -8.0, 1.8, ARM_TOP, ARM_TOP + .9),
          g.ex("y", g.fillet([(24.0, 27.0), (25.0, 27.0), (30.6, 31.0), (34.9, 38.4), (34.9, 44.0), (24.0, 44.0)],
                             [0, 2, 5, 3, 0, 0]), y1 - 1.7, y1)]
    # 拱架座與面板架座
    for a, b in ((5.9, 9.2), (31.7, 35.0)):
        p.append(g.box(a, b, y1 - .5, 5.6, 40.7, 42.0))
        p.append(g.ex("x", [(y1 - .4, 36.6), (5.2, 40.8), (y1 - .4, 40.8)], (a + b) / 2 - .5, (a + b) / 2 + .5))
    p.append(g.box(9.2, 26.4, -15.5, -12.0, 31.2, 32.0))
    p.append(g.box(9.0, 9.6, -15.5, -12.0, 31.2, 44.0))
    m = g.union(*p)
    t = [g.box(x0 + 1.5, x0 + 4.4, y0 - 1, y1 + 1, 34.6, 42.6),            # 前後牆窗
         g.box(12.6, 17.2, -3, 1, 33.4, 42.4), g.box(27.2, 31.0, -3, 1, 37.6, 42.4),
         g.ex("x", g.fillet([(-10.6, 21.3), (-2.0, 21.3), (-2.0, 29.6), (-10.6, 29.6)], 1.2), 8, 11),
         g.ex("x", g.fillet([(-10.6, 31.6), (-2.0, 31.6), (-2.0, 42.4), (-10.6, 42.4)], 1.2), 8, 11),
         g.ex("z", g.rrect(19.9, -5.5, 24.1, 0.0, .4), ARM_TOP - 1, 31.5)]
    return g.cut(m, *t)


def face_plate():
    y0, y1 = FACE_Y
    out = [(-11.4, 37.2), (3.6, 37.2), (4.6, 36.2), (4.6, 31.2), (28.3, 31.2), (28.3, 49.6), (8.2, 49.6),
           (7.6, 50.2), (-11.4, 50.2)]
    m = g.ex("y", g.fillet(out, [.4, .6, .6, .4, .4, .4, .3, .3, .4]), y0, y1)
    rib = [g.box(-11.4, 28.3, y1 - .05, y1 + .55, 49.0, 49.6),
           g.box(-11.4, -10.8, y1 - .05, y1 + .55, 37.4, 50.0),
           g.box(5.0, 28.3, y1 - .05, y1 + .55, 31.2, 31.9),
           g.box(27.6, 28.3, y1 - .05, y1 + .55, 31.4, 49.4)]
    m = g.union(m, *rib)
    t = [g.box(-11.6, 11.42, y0 - 1, y1 + 1, 40.20, 41.14),                # 傳送滑座滑道
         g.box(-10.6, 3.2, y0 - 1, y1 + 1, 46.62, 47.40),                  # 移轉滑座滑道
         g.box(5.7, 10.7, y0 - 1, y1 + 1, 32.4, 39.3),                     # 組字升降架後方開口
         g.ex("y", g.fillet([(12.4, 33.2), (26.6, 33.2), (26.6, 47.6), (24.6, 47.6), (12.4, 37.2)], .8), y0 - 1, y1 + 1)]
    return g.cut(m, *t)


def arch():
    leg = g.fillet([(2.6, 42.0), (5.6, 42.0), (8.3, 49.0), (8.3, 57.5), (8.0, 78.9), (4.6, 78.9), (4.2, 74.0),
                    (2.9, 57.5), (2.6, 49.0)], [.2, .4, 6, 8, .6, .6, 3, 8, 6])
    p = [g.ex("x", leg, 6.1, 8.0), g.ex("x", leg, 33.9, 35.1)]
    p.append(g.ex("y", g.fillet([(6.1, 75.3), (35.1, 75.3), (35.1, 78.9), (6.1, 78.9)], [0, 0, 1.3, 1.3]), 4.6, 8.0))
    p.append(g.box(6.1, 35.1, 2.6, 5.4, 42.0, 45.0))
    for x, s in ((8.0, 1), (33.9, -1)):
        p.append(g.ex("y", [(x - .1 * s, 44.9), (x + 3.0 * s, 44.9), (x - .1 * s, 48.4)], 2.7, 5.3))
        p.append(g.ex("y", [(x - .1 * s, 75.4), (x + 2.0 * s, 75.4), (x - .1 * s, 73.2)], 4.8, 7.8))
    m = g.union(*p)
    t = [g.box(9.6, 32.3, 3.4, 9, 42.8, 44.2), g.box(9.0, 33.0, 5.5, 9, 76.0, 78.2)]
    return g.cut(m, *t)


def cam_bracket(x, w):
    y, z = P.CAM_AXIS
    left = x < 0
    if left:
        prof = g.fillet([(y - 4.6, BASE_TOP), (y - 1.9, z - .4), (y - 1.9, z + 1.0), (y, z + 1.9), (y + 1.9, z + 1.0),
                         (y + 1.9, z - .4), (y - 1.9 + .6, BASE_TOP)], [0, 2, 1.2, 1.4, 1.2, 1.5, 0])
        foot = g.box(x - 1.7, x + 1.7, 3.4, 9.0, BASE_TOP, BASE_TOP + .85)
        web = g.ex("x", [(4.0, BASE_TOP + .1), (8.8, BASE_TOP + .1), (y + 1.0, z - .6), (y - 1.6, z - .6)], x - .5, x + .5)
        m = g.union(g.ex("x", prof, x - w / 2 + .3, x + w / 2 - .3), foot, web,
                    g.cyl((x - w / 2, y, z), (x + w / 2, y, z), 1.75, 64))
    else:
        web = g.ex("x", g.fillet([(-.1, 24.8), (-.1, 34.8), (y - 1.0, z + 1.6), (y + 1.0, z + .6), (y + .6, z - 1.4)],
                                 [0, 0, 2, 1, 1]), x - .55, x + .55)
        foot = g.box(x - 1.9, x + 1.9, P.FR_COL_BACK, P.FR_COL_BACK + .8, 24.4, 35.2)
        m = g.union(foot, web, g.cyl((x - w / 2, y, z), (x + w / 2, y, z), 1.75, 64))
    return g.cut(m, g.cyl((x - 4, y, z), (x + 4, y, z), 1.27, 48))


P.FR_COL_BACK = COL["y1"]


def build(A):
    add = A.add
    add("FR_Base", base(), bevel=.05)
    for k, (x, y) in FEET.items():
        s = g.turned((0, 0, 0), (0, 0, 1), [(0, .28), (.12, .36), (2.0, .36), (2.05, .33)], 24)
        hd = g.ex("z", g.circle(0, 0, .62, 6), 2.1, 2.75, ch=.05)
        scr = g.union(s.move(0, 0, .2), g.cyl((0, 0, 1.9), (0, 0, 2.6), .36), hd)
        it = add("FR_FootScrew", scr, (x, y, 0), local=True, kind="screw")
        add("FR_FootPad", g.cut(g.turned((0, 0, 0), (0, 0, 1), [(0, 1.05), (.05, 1.12), (.3, 1.12), (.42, .8)], 40),
                                g.cyl((0, 0, .2), (0, 0, 1), .295)), (x, y, 0), local=True, parent=it.name)
    A.touch("FR_FootScrew", "FR_FootPad", "調平腳螺絲端部坐在腳墊凹窩內")
    add("FR_Column", column(), parent="FR_Base", bevel=.05)
    add("FR_FacePlate", face_plate(), bevel=.03)
    add("FR_Arch", arch(), parent="FR_Column", bevel=.06)
    add("FR_CamBracketL", cam_bracket(-15.6, 1.9), parent="FR_Base", bevel=.05)
    add("FR_CamBracketR", cam_bracket(7.2, 1.9), bevel=.05)
    _fasten(A)
    _covers(A)


def _fasten(A):
    """機架接合螺栓與定位銷：每顆都落在實際接合面上。"""
    n = 0

    def bolt(p, d, thr, into, L=1.9, dia=.5):
        nonlocal n
        n += 1
        A.screw("FR_BoltLarge", dia, L, p, d, "hex", through=[thr], into=into)
    dn = (0, 0, -1)
    zc = BASE_TOP + .9
    for x, y in ((3.6, -12.3), (10.4, -12.3), (3.6, .9), (10.4, .9), (10.4, -5.8)):
        bolt((x, y + (.25 if y < -12 else -.1), zc), dn, "FR_Column", "FR_Base", 1.7) if abs(y) < 8.3 else None
    for x in (18.55, 25.65):
        for y in (-7.5, -3.2, 1.3):
            bolt((x, y, ARM_TOP + .9), dn, "FR_Column", "FR_Base", 1.75)
    for a, b in ((6.6, 8.4), (32.4, 34.3)):
        for x in (a, b):
            bolt((x, 4.4, 40.7), (0, 0, 1), "FR_Column", "FR_Arch", 2.2)
    for x in (10.6, 14.0, 17.5, 21.0, 24.6):
        pass
    for x in (9.9, 26.0):
        bolt((x, FACE_Y[0], 31.6), (0, 1, 0), "FR_FacePlate", "FR_Column", 1.8, .375)
    for z in (34.5, 37.0, 40.0, 42.6):
        bolt((9.3, FACE_Y[0], z), (0, 1, 0), "FR_FacePlate", "FR_Column", 1.8, .375) if z in (34.5, 42.6) else None
    for y in (4.1, 8.3):
        for x in (-16.8, -14.4):
            bolt((x, y, BASE_TOP + .85), dn, "FR_CamBracketL", "FR_Base", 1.6) if x > -13.0 else None
    for z in (25.1, 27.2, 32.6, 34.5):
        for x in (5.75, 8.65):
            bolt((x, P.FR_COL_BACK + .8, z), (0, -1, 0), "FR_CamBracketR", "FR_Column", 1.55)
    A.props_frame = n


def _covers(A):
    add = A.add
    y = FACE_Y[0]
    # 銘牌：凸字與凸框
    pl = g.ex("y", g.rrect(14.0, 75.95, 26.9, 77.75, .85), 4.44, 4.60)
    rim = g.ex("y", g.rrect(14.0, 75.95, 26.9, 77.75, .85), 4.36, 4.45, [g.rrect(14.16, 76.11, 26.74, 77.59, .7)])
    tx = g.text_mesh("LINOTYPE", 1.32, .1)
    w = tx.v[:, 0].max()
    tx = tx.xf([[1, 0, 0], [0, 0, -1], [0, 1, 0]]).move(20.45 - w / 2, 4.45, 76.37)
    add("FR_Nameplate", g.union(pl, rim, tx), bevel=0, mat="NamePlate")
    add("FR_CoverUpperLeft", g.ex("y", g.rrect(-11.3, 41.75, -1.86, 45.9, .25), y - .14, y, ch0=.03), bevel=0)
    # 移轉滑座錐形蓋（薄殼）
    o = g.fillet([(-16.4, 46.6), (-12.6, 45.95), (-8.5, 45.95), (-8.5, 48.5), (-12.6, 48.5), (-16.4, 48.0)],
                 [.4, .5, .2, .2, .5, .4])
    shell = g.cut(g.ex("y", o, -18.6, y), g.ex("y", g.inset(o, .12).tolist(), -18.48, y + 1),
                  g.box(-8.7, -8.3, -18.45, y + 1, 46.1, 48.35))
    add("FR_CoverSlide", shell, bevel=.02, mat="CastIronPaint")
