"""灰模代塊：正式零件尚未建立的機構，用包絡體標出真實軸心與外形。

每個機構的正式模組完成後，對應代塊自動不再產生。代塊的 part 屬性為空，驗收忽略。
"""
import math

import numpy as np

from . import geom as g
from . import params as P


def _slab(p0, p1, thick, x0, x1):
    """(Y,Z) 平面上由 p0 到 p1 的斜板，X 由 x0 到 x1，厚度在法向 -thick。"""
    a, b = np.array(p0, float), np.array(p1, float)
    d = (b - a) / np.linalg.norm(b - a)
    n = np.array([d[1], -d[0]])
    if n[1] > 0:
        n = -n
    return g.ex("x", g.ccw([a, b, b + n * thick, a + n * thick]), x0, x1)


def build(A):
    done = {it.group[:2] for it in A.items.values() if it.part}
    px = A.proxy
    C = g.cyl

    def want(k):
        return f"{k:02d}" not in done
    if want(6):
        yf = P.Y_FACE
        px("ViseCap", g.box(-13.8, 1.4, -20.9, -17.95, 32.8, P.Z_CAP), 6)
        px("ViseFrame", g.union(g.box(-13.4, -8.4, -20.6, -18.0, 11.0, 32.8), g.box(-1.4, 1.4, -20.6, -18.0, 11.0, 32.8),
                                g.box(-13.4, 1.4, -20.6, -18.0, 11.0, 15.0)), 6)
        y = yf + .58 + P.MOLD_STROKE
        px("MoldDisk", g.cut(C((P.DISK_X, y, P.DISK_Z), (P.DISK_X, y + 1.18, P.DISK_Z), P.DISK_OR),
                             *[g.box(P.DISK_X - 3, P.DISK_X + 3, y - 1, y + .6, P.DISK_Z + 5.0, P.DISK_Z + 6.6)
                              .rot("y", 90 * i, (P.DISK_X, 0, P.DISK_Z)) for i in range(4)]), 6, "Steel")
        px("Pinion", C((P.PINION_X, -16.0, P.PINION_Z), (P.PINION_X, -14.9, P.PINION_Z), P.PINION_T / P.DISK_DP / 2 + .11), 6, "Steel")
        px("PinionShaft", C((P.PINION_X, -20.4, P.PINION_Z), (P.PINION_X, 2.4, P.PINION_Z), .5), 6, "Steel")
        px("BlockShaft", C((P.MT_SHORT[0], -3.0, P.MT_SHORT[1]), (P.MT_SHORT[0], 4.7, P.MT_SHORT[1]), .5), 6, "Steel")
        px("MoldGears", C((P.MT_SHORT[0], 1.2, P.MT_SHORT[1]), (P.MT_SHORT[0], 2.0, P.MT_SHORT[1]), 2.3)
           + C((P.PINION_X, 1.2, P.PINION_Z), (P.PINION_X, 2.0, P.PINION_Z), 1.2), 6, "Steel")
        px("MoldSlide", g.box(.3, 2.1, -13.4, 3.6, 25.2, 32.6), 6)
        px("MoldSlideArm", g.box(-6.2, .4, -13.4, -12.2, 26.4, 30.2), 6)
        px("PinionHandle", C((P.PINION_X, -20.4, P.PINION_Z), (P.PINION_X, -18.4, P.PINION_Z), 1.4), 6)
        px("PotJacket", g.union(g.box(-10.0, .6, -10.48, -.99, 24.47, 34.3), g.ex("x", g.fillet(
            [(-.99, 34.2), (-.99, 35.5), (-7.6, 39.3), (-12.0, 39.0), (-14.6, 36.6), (-13.6, 34.2)], 1), -9.4, 0)), 6)
        px("PotLegs", g.union(*[g.ex("x", g.thick([(-11.0, 25.0), (-13.4, 21.0), (-15.0, 16.5), P.VISE_SHAFT], 2.0, 2),
                                     x - .8, x + .8) for x in (-10.4, 1.0)]), 6)
        px("PumpRod", C((-4.7, P.POT_WELL_Y, 32), (-4.7, P.POT_WELL_Y + .3, 45.4), .32), 6, "Steel")
        px("PumpLever", g.ex("x", g.thick([P.PUMP_PIVOT, (1.5, 38.6), P.PUMP_PIN], [2, 1.6, 1.3], 4), -5.4, -4.2), 6)
    if want(5):
        from . import kin as K
        (jy, jz), (fy, fz) = P.JUST_SHAFT, P.FE_SHAFT
        px("JustShaft", C((P.JUST_SHAFT_X[0], jy, jz), (P.JUST_SHAFT_X[1], jy, jz), P.SHAFT_D["just"] / 2), 5, "Steel")
        for i, (xa, xr) in enumerate(zip(K.JU.X_ARM, K.JU.X_ROD)):
            px(f"JustLever{i}", g.ex("x", g.thick([(jy, jz), (11.0, 20.4), (-6.0, 20.0), (-9.0, 18.4), K.JU.PAD1], [2.0, 1.5, 1.4, 1.1, .8], 3),
                                     xa - .45, xa + .45), 5)
            px(f"JustRod{i}", C((xr, -17.0, 11.6), (xr, -17.0, 29.0), .5), 5, "Steel")
            px(f"JustSpring{i}", C((xa, 11.9, 4.9), (xa, 11.9, 19.6), 1.2), 5, "Steel")
        px("ViseShaft", C((-13.2, *P.VISE_SHAFT), (3.5, *P.VISE_SHAFT), P.SHAFT_D["vise"] / 2), 5, "Steel")
    if want(4):
        from . import kin as K
        (jy, jz), (fy, fz) = P.JUST_SHAFT, P.FE_SHAFT
        px("FEShaft", C((P.FE_SHAFT_X[0], fy, fz), (P.FE_SHAFT_X[1], fy, fz), P.SHAFT_D["fe"] / 2), 4, "Steel")
        px("FELever", g.ex("x", g.thick([(fy, fz), (0, 8.6), (-15.2, 6.6), K.FE.PIN0], [2.2, 1.8, 1.4, 1.0], 3), -5.15, -4.25), 4)
        px("FEHub", C((-15.3, fy, fz), (-1.6, fy, fz), 1.05), 4)
        px("FEAux", g.ex("x", g.thick([(fy, fz), (19.4, 18.0), K.FE.ROLL0], [2.2, 1.8, 1.4], 6), -20.3, -19.2), 4)
        px("FELink", g.ex("x", g.thick([K.FE.PIN0, K.FE.SLIDE_PIN0], 1.0), -5.2, -4.2), 4, "Steel")
    if want(4) or want(8):
        px("FE_SlideCover", g.ex("x", g.fillet([(-21.6, 15.0), (-21.1, 15.0), (-21.1, 40.2), (-18.4, 39.7), (-18.4, 40.3),
                                                (-21.6, 41.0)], [0, 0, 0, 0, 0, .5]), -6.34, -3.06), 4)
        px("FE_Jaws", g.box(-7.4, -1.8, -18.3, -16.35, 38.7, 40.3), 4, "Steel")
        px("FE_Guide", g.box(-8.0, -1.86, -19.0, -16.2, 47.2, 49.9), 8)
        px("DeliveryRail", g.box(-1.75, 7.6, -18.0, -17.42, 37.0, 40.18), 4, "Steel")
        px("IntermediateFront", g.box(-1.75, 7.4, -18.1, -17.45, 41.5, 47.7), 8)
        px("SpacebandBox", g.cut(g.ex("y", [(7.66, 41.6), (11.4, 41.6), (11.4, 46.0), (9.6, 47.8), (7.66, 47.8)], -18.1, -16.2),
                                 g.ex("y", [(8.1, 42.2), (10.9, 42.2), (10.9, 45.8), (9.4, 47.3), (8.1, 47.3)], -19, -17.6)), 8)
    if want(8):
        px("SecondElevatorLever", g.ex("x", g.thick([P.SE_PIVOT, (26.0, 41.0), (24.5, 50.0), (17.0, 64.0), (12.6, 73.6)],
                                                    [2.6, 2.2, 2.0, 1.6, 1.2], 6), .2, 1.3), 8)
        px("SecondElevatorShaft", C((P.SE_SHAFT_X[0], *P.SE_PIVOT), (P.SE_SHAFT_X[1], *P.SE_PIVOT), P.SHAFT_D["se"] / 2), 8, "Steel")
        px("SecondElevatorBar", g.box(-1.6, 4.2, 12.2, 13.0, 72.2, 73.4), 8, "Steel")
    if want(9):
        y, z = P.Y_DIST, P.Z_DIST
        px("DistBar", g.box(9.0, 33.0, y - .18, y + .18, z + 1.0, z + 2.8), 9, "Steel")
        for n, dy, zz in (("U", -P.SCREW_DY, P.SCREW_UP_Z), ("B", P.SCREW_DY, P.SCREW_UP_Z), ("L", -P.SCREW_DY, P.SCREW_LO_Z)):
            px("DistScrew" + n, C((8.6, y + dy, zz), (34.0, y + dy, zz), .5), 9, "Steel")
        px("DistBeam", g.box(7.0, 34.6, y - 2.2, y + 2.2, z + 2.9, z + 4.6), 9)
        px("DistEnds", g.box(34.6, 36.4, y - 3.0, y + 1.8, z - 1.2, z + 3.2) + g.box(3.0, 7.0, y - 2.6, y + 1.8, z - .8, z + 3.6), 9)
        kx, ky, kz = P.DIST_KNOB
        px("DistKnob", C((36.4, ky, kz), (kx - 1.4, ky, kz), .9) + C((kx - 1.4, ky, kz), (kx + .6, ky, kz), 1.05), 9, "Steel")
        px("ShifterSlide", g.box(-8.0, 3.0, y - .6, y + .6, z + .6, z + 1.7), 9, "Steel")
        from . import kin as K
        px("ShifterLever", g.ex("y", g.thick([K.SH.HUB, K.SH.top(0)], [1.1, .7]), 12.3, 12.8), 9)
        px("ShifterRod", C((K.SH.top(0)[0], y, K.SH.top(0)[1]), (-8.0, y, z + 1.1), .22), 9, "Steel")
        px("EntranceFrame", _slab((13.6, 70.6), (8.9, 68.3), .9, 8.8, 33.2), 9)
    if want(2):
        s = math.radians(P.MAG_SLOPE)
        n = np.array([math.sin(s), -math.cos(s)])
        for i in range(4):
            a = np.array(P.MAG_LO) + n * P.MAG_GAP * i
            b = np.array(P.MAG_UP) + n * P.MAG_GAP * i
            xs = [(11.4, a), (28.6, a), (32.6, b), (8.4, b)]
            top = [np.array([x, *p]) for x, p in xs]
            off = np.array([0, *(n * P.MAG_T)])
            m = g.loft([np.array(top), np.array(top) + off])
            px(f"Magazine{i}", m, 2, "Brass" if i == 0 else "Proxy")
            for x in (8.0, 32.4):
                px(f"MagRail{i}{x:.0f}", _slab(a + n * 1.05, b + n * 1.05, .8, x, x + .8), 2)
        for x, nm in ((9.3, "L"), (29.4, "R")):
            px("KeyrodSide" + nm, g.ex("x", g.fillet([(-13.6, 53.2), (-7.2, 57.6), (2.2, 46.4), (-1.2, 43.6), (-10.6, 43.6)], .8),
                                       x, x + .7), 2)
    if want(1):
        px("KeyboardBody", g.union(g.ex("x", g.fillet([(-25.6, 23.4), (-17.2, 26.6), (-8.6, 27.4), (-8.6, 23.0), (-25.6, 22.0)], .3),
                                        9.7, 26.9), g.box(9.7, 26.9, -15.6, -8.6, 25.0, 30.6)), 1)
        keys = []
        for r in range(6):
            for c in range(15):
                yy, zz = -18.0 - r * 1.18, 27.35 - r * .46
                keys.append(C((11.0 + c * .98, yy, zz - .5), (11.0 + c * .98, yy, zz + .1), .33, 16))
        px("Keys", sum(keys[1:], keys[0]), 1, "KeyWhite")
        px("KeyboardBar", C((9.4, -24.93, 24.19), (26.92, -24.93, 24.19), .32), 1, "Steel")
        for n, (y, z) in (("F", (-12.36, 27.8)), ("R", (-9.21, 27.5))):
            px("Roll" + n, C((10.0, y, z), (27.0, y, z), .5), 1, "Rubber")
            px("RollGear" + n, C((27.0, y, z), (27.9, y, z), 1.62), 1, "Steel")
        px("CopyTray", _slab((-19.6, 28.4), (-17.2, 32.6), .12, 13.0, 22.6), 1)
    if want(3):
        o = g.fillet([(11.3, 32.7), (28.3, 32.7), (28.3, 44.6), (29.0, 45.4), (29.0, 49.8), (11.3, 49.8)], [.3, .3, .4, .4, .8, .3])
        s = g.fillet([(15.3, 37.6), (17.6, 37.6), (24.9, 44.1), (24.9, 45.0), (22.6, 45.0), (15.3, 38.9)], .4)
        px("AssemblerCover", g.ex("y", o, -18.9, -18.3, [s]), 3)
        px("AssemblerBack", g.box(11.6, 28.0, -18.3, -16.4, 33.0, 49.4), 3)
        px("Entrance", _slab((-17.1, 49.4), (-11.9, 53.2), .5, 11.4, 28.4), 3, "Brass")
        px("AssemblingElevator", g.box(5.3, 10.9, -17.95, -16.05, 30.4, 35.71), 3, "Steel")
        px("Knob", g.sphere((16.15, -19.2, 37.3), .5), 3, "KeyWhite")
    if want(7):
        m = g.box(-16.1, 1.0, -26.0, -21.4, -.12, 0) + g.box(-16.1, 1.0, -21.4, -21.2, -.12, 4.2)
        px("Galley", m.rot("y", -7, (1.0, 0, 0)).move(0, 0, 19.4), 7, "Steel")
        px("KnifeBlock", g.box(-.6, 2.6, -18.6, -16.9, 24.0, 28.6), 7, "Steel")
    if want(10):
        from . import kin as K
        y, z = P.CAM_AXIS
        px("CamShaft", C((P.CAM_SHAFT_X[0], y, z), (P.CAM_SHAFT_X[1], y, z), P.CAM_SHAFT_D / 2), 10, "Steel")
        for k, (x0, x1) in P.CAM_X.items():
            f = K.CAMS.get(k)
            if f and f[2] == "radial":
                b, r = K.radial_profile(f[0], f[1], 180)
                m = g.ex("x", [(y + q * math.cos(math.radians(a)), z + q * math.sin(math.radians(a))) for a, q in zip(b, r)], x0, x1)
            else:
                m = C((x0, y, z), (x1, y, z), {3: 8.6, 9: 8.375, 10: 8.3}[k])
            px(f"Cam{k:02d}", m, 10)
        px("DriveGuide", g.box(1.9, 6.0, y - 8.0, y + 8.0, z - .4, z + .4), 10)
        y, z = P.DRIVE_AXIS
        px("DriveShaft", C((-1.5, y, z), (16.0, y, z), .62), 10, "Steel")
        px("DrivePulley", g.cut(C((12.6, y, z), (14.6, y, z), 8.06), C((13.4, y, z), (15, y, z), 6.9)), 10, "Steel")
        px("Motor", g.union(C((16.8, 12.04, 39.47), (24.6, 12.04, 39.47), 3.9), C((13.4, 12.04, 39.47), (16.9, 12.04, 39.47), 3.5),
                            g.box(17.4, 23.6, 9.2, 15.0, 34.6, 37)), 10)
        px("MotorGuard", g.ex("x", g.hull_circles([(12.0, 37.6, 2.9), (13.6, 29.6, 2.3)]), 12.0, 15.4), 10)
        y, z = P.INTER_AXIS
        px("InterShaft", C((12.6, y, z), (35.6, y, z), .5), 10, "Steel")
        px("InterPulley", C((34.2, y, z), (35.6, y, z), 2.25), 10)
        px("InterPulley2", C((28.4, y, z), (30.0, y, z), 2.0), 10)
        px("Crank", C((29.5, -20.31, 33.89), (30.3, -20.31, 33.89), .9) + g.box(29.6, 30.1, -20.7, -19.9, 27.6, 33.6), 2, "Steel")
