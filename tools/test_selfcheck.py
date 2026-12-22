"""驗證「自我檢查真的抓得到錯」：同一套小機構做一個正確版與多個故意做壞的版本，逐一跑 tools/selfcheck.report()。

blender -b --factory-startup --python-exit-code 1 --python tools/test_selfcheck.py

正確版必須沒有 FAIL；每個做壞的版本必須在指定的項目 FAIL。另外測試模組寫到一半出錯時能完整退回。
只借用 parts.csv 的名稱，不會寫入任何檔案。
"""
import math
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "tools"))

import numpy as np  # noqa: E402

import selfcheck  # noqa: E402
from linotype import geom as g, kin, params as P  # noqa: E402
from linotype.asm import Asm  # noqa: E402

OWN = ["05", "10"]
CAMS = np.arange(0, 361, 2.0)


def plant(bad=""):
    """一對正齒輪（drive）、凸輪 4＋閉合桿（cam）、曲柄－連桿－滑塊（cam）、壓縮彈簧。bad＝故意弄錯的項目。"""
    A = Asm()
    post = [g.box(1.0, 1.5, -4, 22, 0, 13), g.box(-15.6, -14.4, 9, 21.5, 0, 33)]
    base = A.add("FR_Base", [g.box(-20, 20, -10, 24, -2, .1), *post], parent=None, bevel=0)
    # 齒輪 24:36，DP 8
    ax = [np.array((0.0, 0.0, 9.0)), np.array((0.0, 3.75, 9.0))]
    T = (24, 36)
    names = ("DR_InterPulley", "DR_DistPulley")
    shafts = ("DR_InterShaft", "DR_AssemblerShaft")
    for i in (0, 1):
        n = T[i] + (bad == "teeth" and i == 1)
        prof = g.gear_profile(n, 8 * n / T[i], backlash=.01, rot=0.0 if i == 0 else 180.0 + 180.0 / T[i])
        gear = A.add(names[i], g.ex("x", [(y + ax[i][1], z + ax[i][2]) for y, z in prof], .45, .99), at=ax[i], parent=base, bevel=0)
        w = (360.0, -240.0 if bad != "ratio" else -240.5)[i]
        if not (bad == "still" and i == 1):
            A.drive(gear, "rx", "drive", lambda t, w=w: w * t, [0, 1], extend=True)
        if not (bad == "noturn" and i == 1):
            A.turn(gear, (1, 0, 0), ax[i] + (np.array((0, .05 / 25.4, 0)) if bad == "axis" and i == 1 else 0))
        A.pin(shafts[i], .5, ax[i] - (.2, 0, 0), ax[i] + (1.5, 0, 0), through=(base, gear), parent=base)
    A.gear(*names, *T, 1.5, 2.25, (1, 0, 0), (1, 0, 0))
    # 凸輪 4 與閉合桿
    JU, AX = kin.JU, P.CAM_AXIS
    x0, x1 = P.CAM_X[4]
    b, r = kin.radial_profile(lambda t, cam=False: JU.roll("vc", t, cam), JU.ROLL_R)
    r = r + (.15 / 25.4 if bad == "cam" else 0.0)
    q = np.radians(b + (1.0 if bad == "phase" else 0.0))
    cam = A.add("DR_Cam04ViseClosing", g.ex("x", np.stack([AX[0] + r * np.cos(q), AX[1] + r * np.sin(q)], 1), x0, x1),
                at=((x0 + x1) / 2, *AX), parent=base, bevel=0)
    A.drive(cam, "rx", "cam", lambda t: t, [0, 360])
    A.turn(cam, (1, 0, 0))
    A.pin("DR_CamShaft", 3.25, (-16, *AX), (-7, *AX), through=(base, cam), parent=base)
    piv, rol = np.array((-8.925, *JU.PIVOT)), np.array((-8.925, *JU.ROLL0))
    lev = A.add("JU_ViseClosingLever", g.ex("x", g.hull_circles([(*piv[1:], .9), (*rol[1:], .5)]), piv[0] - .3, piv[0] + .3),
                at=piv, parent=base, bevel=0)
    A.drive(lev, "rx", "cam", lambda t: JU.lever("vc", t) - JU.lever("vc", 0), kin.knots("vise_closing", step=1.0))
    A.turn(lev, (1, 0, 0))
    A.pin("JU_LeverShaft", 1.25, (-16, *JU.PIVOT), (-8, *JU.PIVOT), through=(base, lev), parent=base)
    roll = A.add("JU_ViseClosingRoll", g.cyl(rol - (.29, 0, 0), rol + (.29, 0, 0), JU.ROLL_R, 96), at=rol, parent=lev, bevel=0)
    A.cam(4, cam, roll, JU.ROLL_R)
    # 曲柄（半徑 2）－連桿（長 7）－滑塊（沿 X）
    c = np.array((8.0, 0.0, 6.0))
    rad, L = 2.0, 7.0

    def ang(t):
        return 30.0 + 40.0 * math.sin(math.radians(t))

    def pin(t):
        a = math.radians(ang(t))
        return c + (rad * math.cos(a), 0, rad * math.sin(a))

    def x(t):
        p = pin(t)
        return p[0] + math.sqrt(L * L - (p[2] - c[2]) ** 2)
    p0 = pin(0)
    e0 = np.array((x(0), 0.0, c[2]))
    crank = A.add("DR_StartLever", g.ex("y", g.hull_circles([(c[0], c[2], .5), (p0[0], p0[2], .4)]), .2, .5),
                  at=c, parent=base, bevel=0)
    A.drive(crank, "ry", "cam", lambda t: -(ang(t) - ang(0)), CAMS)
    A.turn(crank, (0, 1, 0))
    A.fuse(base, g.box(7, 9, .505, 1.0, 0, 6.6))
    block = A.add("DR_VerticalLever", g.box(e0[0] - .5, e0[0] + .5, .2, .6, c[2] - .5, c[2] + .5), at=e0, parent=base, bevel=0)
    k = 1.01 if bad == "link" else 1.0
    A.drive(block, "x", "cam", lambda t: k * (x(t) - x(0)), CAMS)
    A.fuse(base, g.box(12, 20, .1, 1.5, 0, c[2] - .505))
    link = A.add("DR_StartRod", g.ex("y", g.hull_circles([(p0[0], p0[2], .35), (e0[0], e0[2], .35)]), -.1, .195),
                 at=p0, parent=crank, bevel=0)
    A.aim(link, block, e0, {"cam": CAMS})
    # 彈簧：滑塊與擋板之間
    A.fuse(base, g.box(19.0, 19.5, .1, 1.5, 0, 7))
    A.spring("DR_ClutchSpring", base, (19.0, .4, c[2]), block, (e0[0] + .5, .4, c[2]), .5, .06, 60 if bad == "coil" else 12,
             {} if bad == "stiff" else {"cam": CAMS}, ends="closed")
    A.pin("DR_StopLeverShaft", .3, (8, .19, 6), (8, .9, 6), through=(crank, base), parent=base)
    if bad == "float":
        A.add("DR_StopPawl", g.box(-6, -5, -4, -3, 20, 21), parent=base, bevel=0)
    if bad == "open":
        m = g.box(-6, -5, -4, -3, .1, 1.1)
        A.add("DR_StopPawl", g.Mesh(m.v, list(m.f)[1:], None), parent=base, bevel=0)
    if bad == "many":
        for i in range(3):
            A.add("DR_PinionPin", g.box(-6 - i, -5.5 - i, -4, -3, .1, 1.1), parent=base, bevel=0)
    A.finalize(verbose=False)
    return A


WANT = {"ratio": "齒輪轉速比", "still": "齒輪轉速比", "teeth": "由網格數到的齒數", "cam": "凸輪 4", "phase": "凸輪 4", "link": "銷接",
        "coil": "彈簧沒有壓到併圈", "stiff": "彈簧兩端", "axis": "轉動件原點", "noturn": "轉動件都宣告", "float": "接觸路徑",
        "open": "網格封閉", "many": "超出 parts.csv"}


def sign(A):
    return (list(A.items), {n: (len(i.cuts), len(i.fuses), sorted(i.drv), sorted(i.props), i.want) for n, i in A.items.items()},
            {n: len(getattr(A, n)) for n in A.LISTS}, {k: len(v) for k, v in A.later.items()}, dict(A.count))


def rollback():
    """別人的模組在加工、驅動、甚至 fk() 之後才出錯，退回後要和原本完全一樣。"""
    A = plant()
    A.cut("FR_Column", g.box(0, 1, 0, 1, 0, 1))         # 前一個模組留下的延後加工
    before, snap = sign(A), A.snapshot()
    A.add("DR_StopPawl", g.box(0, 1, 0, 1, 20, 21), parent="FR_Column")
    A.cut("FR_Base", g.box(0, 1, 0, 1, -1, 0))
    A.fuse("FR_Column", g.box(0, 1, 0, 1, 0, 1))
    A.add("FR_Column", g.box(3, 4, 3, 4, 0, 5))
    A.drive("DR_StopLeverShaft", "rx", "cam", lambda t: t, [0, 360])
    A.out("FR_Base", (0, 0, 1))
    A.fk({"cam": 10.0})
    A.restore(snap)
    return sign(A) == before


def main():
    ok = []

    def check(good, name, info=""):
        ok.append(good)
        print(f"{'PASS' if good else 'FAIL'}  {name}  {info}", flush=True)
    log = []
    f = selfcheck.report(plant(), OWN, say=log.append)
    check(not f, "正確版沒有 FAIL", "；".join(f))
    if f:
        print("\n".join(log))
    for bad, key in WANT.items():
        log = []
        f = selfcheck.report(plant(bad), OWN, say=log.append)
        hit = [t for t in f if key in t]
        check(bool(hit), f"做壞「{bad}」被抓到", "；".join(q.strip() for q in log if q.startswith("FAIL"))[:220] or "沒有任何 FAIL")
    check(rollback(), "模組中途失敗後完整退回")
    print(f"{sum(ok)}/{len(ok)} 通過")
    sys.stdout.flush()
    if not all(ok):
        os._exit(1)


if __name__ == "__main__":
    main()
