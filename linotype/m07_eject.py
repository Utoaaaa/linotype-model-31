"""07 推出與修整：推出桿、連桿、滑座、推出片、修刀、背刀、鉛條滑道與收集盤、鉛條的全程動作。

外形依 LMP Figs. 1-14、2-14、1-15、2-15、3-16、4-16、16-12，C52 印刷 p.27、50–79；尺寸與取捨見 docs/modules/07.md。

座標基準：推出片窄道與修刀掛在模盤（P.X_EJ、P.DISK_Z）與鑄模正面（P.Y_FACE）；推出桿掛在 P.FE_SHAFT 與 kin.EJ；
滑道與收集盤由鉛條離開修刀的位置往下推算。正常位置＝cam 0：推出片在後、鉛條隱藏在鑄模內。
"""
import math

import numpy as np

from . import geom as g
from . import kin as K
from . import m05_justify as J5
from . import matrix as M
from . import params as P
from .m04_delivery import SO
from .m05_justify import YF as YF_V
from .m05_justify import Front, LEG_R, OFF, YB, nut, washer

EJ = K.EJ
YF = P.Y_FACE
REST = P.MOLD_STROKE
X0 = P.X_EJ                         # 推出位固定邊（鉛條平滑面、推出片左面）的 X
XT = X0 + P.SLUG_T                  # 鉛條肋面
ZE = P.DISK_Z - 2.5                 # 推出片疊的下緣＝字模行右端轉到推出位後的高度
EM = 12 * P.POINT
BT = .054                           # 推出片厚 A
Y_HOME = YF + REST + .95            # 推出片前緣（後方位置）：在模盤腹板後面的凹部，模盤轉動時不相碰
Y_END = Y_HOME - EJ.STROKE          # 推出片前緣（前端）
# 收集盤往前傾、往左下傾：實機正面與左側照交會得 20–23° 與 1.4–2.0°。22° 時盤面往後延伸正好通過推出片下緣（Y_END、Z 25.84），滑道與盤是同一個斜面。
# C56 p.25 的 31° 沒有採用，理由見 docs/modules/07.md
SLOPE, TILT = 22.0, 1.5
TS, CS = math.tan(math.radians(SLOPE)), math.cos(math.radians(SLOPE))
SS = math.sin(math.radians(SLOPE))
XC = (X0 + XT) / 2
SEL = (-4.86, -4.67)                # 選擇器伸進滑座長槽那一段的 Y（滑座在後方位置）；前面離連接片尾端 .044
ROD_X, ROD_Z = 1.345, 20.20         # 選片圓桿 F-1298 的軸線


ej_lever = EJ.lever                 # 推出桿轉角（度）


def slide(t):
    return EJ.slide_of(ej_lever(t))


KE = sorted(set(K.knots("ejector", step=.5)) | set(np.arange(283, 306, .25)) | set(np.arange(EJ.off() - 1.2, EJ.off(), .05)) | {EJ.off(), EJ.home()} | set(np.arange(333, 345, .25)))


def ex(poly, a, b, holes=(), **kw):
    return g.ex("x", poly, a, b, holes, **kw)


# ── 推出桿、pawl、回位片、連桿 ───────────────────────────────
def _handle(xc, qy, qz):
    """推出桿上端的手柄：由扁的桿身漸變成粗圓柄，Z 39 附近往後折，頂端圓頭在 Z 41.7。

    中心線與粗細由實機左側照 wp_left 量得（桿的中面 X −.675，±.3）：頂端圓柄粗約 .81、折彎以下寬約 1.1。
    Z 36.3–37.6 的後緣留在 Y 17.3 以前：後面是第二升降的緩衝螺栓 RE_SEBolt（最前到 Y 17.39）。每段：(Y, Z, 半厚, 半寬, 截面方圓指數)。
    C52 p.50 BB-420 依比例頂端約 Z 44.6、LMP Fig. 2-14 約 Z 40，三者不合，以 Model 31 實機為準。"""
    path = [(qy, qz + .6, .195, .56, 6), (qy + .24, qz + 2.2, .195, .57, 6), (qy + .48, qz + 3.6, .20, .56, 5), (qy + .64, qz + 4.6, .235, .48, 4),
            (qy + 1.32, qz + 5.6, .32, .48, 2.6), (qy + 2.75, qz + 6.35, .39, .43, 2.1), (qy + 3.70, qz + 6.75, .40, .42, 2), (qy + 4.25, qz + 7.40, .40, .40, 2), (qy + 4.32, qz + 8.28, .405, .405, 2)]
    path = np.array(path)
    k = 8
    c = np.array(g.spline(path[:, :2].tolist(), k))
    at = np.arange(len(c)) / k
    q = np.stack([np.interp(at, np.arange(len(path)), path[:, i]) for i in (2, 3, 4)], 1)
    t = np.gradient(c, axis=0)
    t /= np.linalg.norm(t, axis=1)[:, None]
    e = np.radians(np.arange(15, 90, 15))                   # 頂端的半球
    c = np.vstack([c, c[-1] + t[-1] * (q[-1, 0] * np.sin(e))[:, None]])
    q = np.vstack([q, np.stack([q[-1, 0] * np.cos(e), q[-1, 1] * np.cos(e), np.full(len(e), 2.0)], 1)])
    t = np.vstack([t, np.repeat(t[-1:], len(e), 0)])
    n, v = 32, []
    w = np.arange(n) * 2 * math.pi / n
    for (y, z), (ty, tz), (a, b, p) in zip(c, t, q):
        cx, sx = (np.sign(f) * np.abs(f) ** (2 / p) for f in (np.cos(w), np.sin(w)))
        v.append(np.stack([xc + a * cx, y + b * sx * tz, z - b * sx * ty], 1))
    m = len(c)
    f = [(i * n + j, i * n + (j + 1) % n, (i + 1) * n + (j + 1) % n, (i + 1) * n + j) for i in range(m - 1) for j in range(n)]
    return g.Mesh(np.concatenate(v), f + [tuple(range(n))[::-1], tuple((m - 1) * n + j for j in range(n))])


def _lever(A):
    (py, pz), (ny, nz), (qy, qz), (sy, sz) = EJ.PIVOT, EJ.NOSE0, EJ.PIN0, EJ.SHOE0
    x0, x1 = -.88, -.47                             # 凸塊（X ≤ −.925）掃過的半徑內只用這一段厚度
    xp, xe, xn = (-.885, -.39), (-.385, -.02), -.185        # 掣子、前臂叉端的 X 道（都在凸輪 9 右面 −.905 以右）；叉端的螺帽座面（螺帽、螺絲尾端在凸輪 10 的凸耳 X .29 以左）
    w = math.radians(EJ.face())
    U, F = np.array((math.cos(w), math.sin(w))), np.array((-math.sin(w), math.cos(w)))          # 沿鋼片往外、往前
    at = lambda u, f: tuple(np.array((ny, nz)) + U * u + F * f)
    piv = at(-.65, .25)                             # 掣子樞軸：在下方，大齒輪緣以內（LMP Fig. 2-14）
    # 外形依 C52 p.50 BB-420（以軸、銷、pawl 的高度為比例尺）：桿身直，在連桿銷上方分成 Y 形，前臂承 pawl、後臂是手柄；
    # 手柄見 _handle。桿身與前臂是中間腹板、兩側圓緣
    bp, bw = [(py + (qy - py) * k, pz + (qz - pz) * k) for k in (0, .28, .56, .87, 1.0, 1.07)], [1.9, 1.5, 1.35, 1.25, 1.15, 1.05]
    # 前臂分三段：後段與桿身同一道，前段移到右邊一道承掣子的樞軸，中段兩道都佔、把前後接起來
    # 右邊一道在連桿的正上方，所以前臂往上拱：連桿往上提 2 吋多才碰得到，拆得下來
    fork = (((qy, qz + .5), (15.0, 35.25), (13.3, 36.42)), (1.10, 1.06, 1.0), x0, x1), (((13.3, 36.42), (12.8, 36.62), (12.35, 36.74)), (1.0, .99, .98), x0, xe[1]), \
           (((13.2, 36.46), (12.35, 36.74), (10.8, 36.88), piv), (.99, .98, .96, .92), *xe)
    # 調整螺絲的軸線（u, f 平面）：由掣子前緣的座面往前下方斜 8 度；前端頂住叉端的耳
    t8 = math.radians(8)
    q0, dq, nq = np.array((-.06, .52)), np.array((-math.sin(t8), math.cos(t8))), np.array((math.cos(t8), math.sin(t8)))
    on = lambda s, h=0.0: at(*(q0 + dq * s + nq * h))                               # 沿軸線 s、往外 h
    ear = [on(.4508, -.50), on(.64, -.50), on(.64, .06), on(.60, .125), on(.4508, .125)]
    solid = g.union(ex(g.bow(bp, bw), x0, x1), *[ex(g.bow(p, q), a, b) for p, q, a, b in fork],
                    ex(g.ccw(ear), -.80, xe[1]), ex(g.hull_circles([(*piv, .48), (*on(.545, -.42), .09)]), *xe))
    solid = g.cut(solid, *[ex(g.bow(bp, np.array(bw) - .44), a, b) for a, b in ((x0 - 1, x0 + .10), (x1 - .10, x1 + 1))],
                  ex(g.bow(fork[2][0][:3], [.56, .54, .50]), xe[1] - .09, xe[1] + 1))
    hub = (-1.55, 3.20)                             # 轂往右伸（C52 p.50），再過去是隔套 BB-744
    s = [solid, g.cyl((hub[0], py, pz), (hub[1], py, pz), 1.06, 48), ex(g.hull_circles([(qy, qz, .62)]), x0, x1),
         g.ex("y", g.ccw([(x1 - .2, pz + .9), (1.8, pz + .9), (x1 + .45, pz + 1.25), (x1 + .15, pz + 1.7), (x1 - .2, pz + 3.0)]), py - .45, py - .05),      # 轂與桿身之間的三角筋
         _handle((x0 + x1) / 2, qy, qz),
         g.cyl((x0, qy, qz), (.262, qy, qz), .3125, 28),
         ex(g.hull_circles([(sy, sz + .05, .44), (sy + .7, sz - .2, .62)]), x0, x1),
         g.cyl((x0, sy + .42, sz), (-.06, sy + .42, sz), .30, 28)]
    lev = A.add("TR_EjectorLever", g.cut(g.union(*s), g.hole((-2, py, pz), (4, py, pz), P.SHAFT_D["fe"] / 2 + .003, 48)),
                (-.7, py, pz), parent="FR_Base", bevel=.04, mat="CastIronPaint")     # 空套在會轉的第一升降軸上
    # 拆：軸抽掉、連桿拿走後，連掣子整支往上提到轂高過齊行軸，再往後（掣子的樞軸螺絲往左抽，機上有大齒輪擋著）
    A.route(lev, [(0, 0, 13.2), (0, 1, 0)])
    A.unit("推出桿組", [lev], [(0, 0, 13.2), (0, 1, 0)])
    # 隔套 BB-744：套在軸上，把桿留在左邊；右端離第一升降桿的軸承 .03（C52 p.50–51；長度依同圖比例約 4 1/2 吋，由軸位的空間決定）
    A.add("TR_EjectorLeverSpacer", g.cut(g.cyl((hub[1] + .02, py, pz), (7.85, py, pz), .80, 40, ch=.03), g.hole((0, py, pz), (9, py, pz), P.SHAFT_D["fe"] / 2 + .003, 48)),
          ((hub[1] + 7.85) / 2, py, pz), parent="FR_Base", bevel=0)
    A.drive(lev, "rx", "cam", ej_lever, KE)
    A.turn(lev, (1, 0, 0))
    A.oil(lev, (-1.20, py, pz + 1.06), (0, 0, 1), depth=.45)            # 轂的油孔（A-901，C52 p.51）
    # 掣子 BB-165（LMP Fig. 2-14；C52 p.50）：圓環套在樞軸螺絲上，從樞軸往外伸出方頭；方頭往左伸到大齒輪側面的上方，背面貼一片鋼片。
    # 圓環在凸輪 9 右面以右，凸輪外壁（半徑 7.70）與凸塊都從它左邊通過；方頭下緣在凸塊尖端半徑以外
    head = [at(-.05, .08), at(.38, .08), at(.38, .10), at(.335, .30), at(.285, .52), at(-.05, .52)]
    pw = g.union(ex(g.circle(*piv, .48, 48), *xp), ex(g.ccw(head), -1.36, xp[1]), ex(g.ccw([at(-.62, -.21), at(-.04, .08), at(-.04, .52), at(-.40, .52), at(-.62, .60)]), *xp))
    pw = g.cut(pw, g.hole((-2, *piv), (0, *piv), .2515, 32), g.hole((-2, *piv), (-.73, *piv), .355, 40),
               g.cyl((-.64, *on(0)), (-.64, *on(.6)), .294, 32))                    # 樞軸孔、螺絲頭的沉孔（在左面）、調整螺帽的座面
    pw = A.add("TR_EjectorPawl", pw, (-.63, *piv), parent=lev, bevel=0)
    A.oil(pw, (-.50, *at(-.65, -.23)), (0, *-F), depth=.27)                          # 圓環側面的油孔（C52 p.50 BB-165）
    # 鋼片 BB-129：兩支銷 D-218 釘在方頭背面，被推出凸輪推的就是這一面
    r = EJ.NOSE_R
    pl = g.union(ex(g.circle(ny, nz, r, 32), -1.36, -.905), ex(g.ccw([at(0, -r), at(.38, -r), at(.38, .0785), at(-r, .0785), at(-r, 0)]), -1.36, -.905))
    pl = A.add("TR_EjectorPawlPlate", pl, (-1.13, *at(.17, 0)), parent=pw, bevel=0)
    for h in (.07, .235):
        A.pin("TR_EjectorPawlPin", .125, (-1.13, *at(h, .002 - r)), (-1.13, *at(h, .452)), through=[pl, pw], parent=pw, fit=.0005)
    # 樞軸螺絲（BB-109）由左側穿過掣子與桿，頭沉在掣子的沉孔裡，右側鎖螺帽（C-299 1/2-12×7/8）
    ps = g.cut(g.turned((-.871, *piv), (1, 0, 0), [(0, .30), (.02, .34), (.141, .34), (.141, .25), (.68, .25), (.685, .245), (1.116, .245), (1.146, .22)], 32), g.box(-2, -.816, piv[0] - .03, piv[0] + .03, piv[1] - 1, piv[1] + 1))
    A.cut(lev, g.hole((-.5, *piv), (0, *piv), .252, 32), g.cyl((xn, *piv), (.5, *piv), .53, 40))
    ps = A.add("TR_EjectorPawlScrew", ps, (-.73, *piv), parent=lev, bevel=0, kind="screw", axis=(-1, 0, 0))
    nut(A, "TR_EjectorPawlNut", .5, (xn + .001, *piv), (1, 0, 0), .4375, .875, ps, flat=(0, *F))
    # 調整螺絲（B-236＋B-237）：鎖在掣子頂部的前緣，前端頂住前臂叉端的耳。旋出則掣子往後抬高、行程變短；旋入則放低、行程變長（LMP p.214）
    adj = A.screw("TR_EjectorPawlAdjust", .25, 1.25, (-.64, *on(-.80)), (0, *(np.array(on(1)) - on(0))), "set", into=pw, parent=pw)
    nut(A, "TR_EjectorPawlAdjustNut", .25, (-.64, *on(.0005)), (0, *(np.array(on(1)) - on(0))), .25, .50, adj, flat=(1, 0, 0))
    A.unit("推出掣子", [pw], [(-1.5, 0, 0), (0, 0, 1)])             # 旋下樞軸螺絲、脫開彈簧後，連鋼片與調整螺絲一起往左拿
    A.touch("TR_EjectorPawlPlate", "DR_EjectorCam", "推出凸輪推掣子的鋼片", .05)
    # 彈簧在圓環下方、前臂左側：把圓環的下緣往後拉，掣子的頂部就往前貼住調整螺絲
    a5 = math.radians(-8)
    u, n = np.array((-math.cos(a5), math.sin(a5))), np.array((math.sin(a5), math.cos(a5)))
    b = np.array(piv) - n * .64
    a = b - u * 2.086
    xs = -.66                                       # 鉤平面含 X，掛銷垂直於彈簧、從第一圈離得遠的一側伸入
    # 兩支掛銷都由上方伸進鉤裡，彈簧往下就能脫開；線徑 .031、外徑 1/4（C52 p.163）
    up_ = n
    for q, it, xa, s in ((np.array(a), lev, xe[0] + .05, 1), (np.array(b), pw, xs, -1)):
        c = q + u * s * .0535
        A.fuse(it, g.cyl((xs, *(c - up_ * .055)), (xs, *(c + up_ * .18)), .037, 14), g.cyl((xs - .045, *(c + up_ * .173)), (xa, *(c + up_ * .173)), .042, 14))
    A.spring("TR_EjectorPawlSpring", lev, (xs, *a), pw, (xs, *b), .219, .031, 44, {}, ends="hook")
    # 回位片：伸到凸輪 10 左側凸耳的道上
    sh = g.union(g.cyl((-.05, sy, sz), (.64, sy, sz), EJ.SHOE_R, 40), ex(g.hull_circles([(sy, sz, .30), (sy + .42, sz, .42)]), -.05, .64))
    sh = A.add("TR_EjectorShoe", sh, (.3, sy, sz), parent=lev, bevel=0)
    A.screw("TR_EjectorShoeScrew", .3125, .875, (.34, sy + .42, sz), (-1, 0, 0), "fil", through=[sh], into=lev, parent=lev, spot=.6)
    A.touch("TR_EjectorShoe", "DR_EjectorLug", "凸輪 10 的凸耳把推出桿推回", .05)
    return lev


def _slide(A, lev):
    (qy, qz), z = EJ.PIN0, EJ.SLIDE_Z
    ys = qy - math.sqrt(EJ.LINK ** 2 - (qz - z) ** 2)       # 滑座銷（後方位置）
    s = g.union(g.box(X0 - .18, X0 + .40, ys - 3.6, ys + .26, z - 2.0, z + .45), g.cyl((-.44, ys, z), (X0 - .1, ys, z), .25, 28),
                g.cyl((.27, ys, z), (X0 - .1, ys, z), .38, 32), g.box(X0 + .115, X0 + .165, Y_HOME + 9.694, ys - 3.4, ZE - .10, ZE + 5.35))
    # 橫過連接片尾端的長槽：前緣把選到的連接片拉回，選擇器在槽裡上下、由後面推（Swan p.105；LMP p.215）。下端開口，選擇器才能往下抽
    s = g.cut(s, g.box(X0, X0 + .3, Y_HOME + 10.14, SEL[1] + .03, ZE - 1, ZE + 5.05))
    sl = A.add("TR_EjectorSlide", s, (0, ys, z), parent="FR_Column", bevel=.02)
    A.drive(sl, "y", "cam", lambda t: -slide(t), KE)
    # 連桿：中段隆起跨過主凸輪軸
    ya, za = P.CAM_AXIS
    mid = (ya, max(za + P.CAM_SHAFT_D / 2 + .62, z + (qz - z) * (ya - ys) / (qy - ys)))
    # 平滑的弓形（C52 p.50 BB-384）；後段先沿直線走，鎖鉤貼在那一段
    q, p = np.array((qy, qz)), np.array((ya + 2.4, mid[1] + .72))
    bow = [tuple(q), tuple(q + (p - q) * .5), tuple(p), (ya, mid[1] + .38), (ya - 2.8, mid[1] - .12), (ya - 6.2, z + .66), (ys, z)]
    lk = ex(g.bow(bow, [.80, .76, .72, .72, .72, .72, .70]), -.34, .20)
    lk = g.cut(g.union(lk, ex(g.circle(qy, qz, .60, 40), -.38, .19)), g.box(.19, 1, ya + 2.6, qy + 2, qz - 2, qz + 2))          # 右面讓出鎖鉤的厚度：再過去是凸輪 10 的凸耳（X .29）
    lk = g.union(lk, ex(g.circle(ys, z, .50, 40), -.38, .23))
    # 後端是開口朝下的鉤，掛在推出桿的銷上（C52 p.50 BB-384；EP31 p.12「hooking on Ejector Lever」）：扳開鎖鉤就能往上提起
    lk = A.add("TR_EjectorLink", g.cut(lk, g.hole((-1, qy, qz), (1, qy, qz), .3145, 32), g.box(-1, 1, qy - .3145, qy + .3145, qz - 1, qz), g.hole((-1, ys, z), (1, ys, z), .254, 32), g.box(-1, 1, ys - .254, ys + .254, z - 1, z)),
               (0, qy, qz), parent=lev, bevel=.02)        # 前端也開口朝下，連桿才能直直提起：原機是滑座的缺口朝後、連桿斜著插入（C52 p.52 F-2606），開口方向是簡化
    A.aim(lk, sl, (0, ys, z), {"cam": KE})
    A.route(lk, [(0, 0, 2.5), (0, 9.5, 0), (0, 0, 1.2), (0, 1, 0)])       # 提離兩端的銷後從推出桿前臂下面往後退；正上方有鑄模凸輪桿與泵桿
    A.route(sl, [(.045, 0, 0), (0, .35, 0), (-1, 0, 0)])              # 先往右讓長縫脫開連接片尾端
    _latch(A, lk, q, p, np.array(g.spline(bow, 12)))
    return sl


def _latch(A, lk, q, p, line):
    """連桿鎖鉤 BB-385（C52 p.50–51）：鋼片貼在連桿右面，以銷 D-331 為軸，下顎由下面兜住推出桿的銷；頂上的彈簧 D-994 把上臂往前拉，下顎就往上貼緊。"""
    u = (p - q) / np.linalg.norm(p - q)             # 沿連桿往前
    n = np.array((u[1], -u[0]))                     # 連桿頂面的法向（朝上）
    n = n if n[1] > 0 else -n
    top = lambda s: q + u * s + n * (.40 - .04 * s / np.linalg.norm(p - q))
    xa, xb, xs = .195, .258, .02                  # 鋼片的左右面；彈簧的 X
    pv, lug = q + u * 1.0 - n * .10, top(1.0) + n * .155
    # 彈簧 D-994（外徑 1/4、線徑 .032、圈長 1 7/8，C52 p.163）：後鉤套上臂的掛柱，前鉤套螺絲 G-119 的頸，先旋下螺絲，彈簧才往上拿得走
    sb = top(1.0) + u * 2.24
    sb = np.array((sb[0], np.interp(sb[0], line[::-1, 0], line[::-1, 1]) + .385))        # 連桿中段頂面（line：連桿中心線）
    v = sb + (0, .135) - lug
    v /= np.linalg.norm(v)
    w = np.array((v[1], -v[0]))
    w = w if w[1] > 0 else -w                       # 掛柱、螺絲都垂直於彈簧
    low = lug - w * .088
    s = [ex(g.thick([pv, q + (-.36, -.42), q + (.02, -.4155), q + (.36, -.36), q + (.56, -.16), q + (1.05, -.12)], [.30, .22, .20, .20, .18, .14], 2), xa, xb),
         ex(g.thick([pv, low], [.30, .16]), xa, xb), ex(g.circle(*(q + (1.05, -.12)), .13, 24), xa, xb),
         g.cyl((xs - .04, *low), (xa + .02, *low), .038, 14), g.cyl((xs, *low), (xs, *(lug + w * .07)), .067, 20)]
    lt = A.add("TR_EjectorLinkLatch", g.cut(g.union(*s), ex(g.circle(*q, .3155, 48), xa - 1, xb + 1)), (xa, *pv), parent=lk, bevel=0)
    A.pin("TR_EjectorLinkLatchPin", .125, (xb - .5625, *pv), (xb, *pv), through=[lk, lt], parent=lt, fit=.0005)
    hs = lug + v * ((sb - lug) @ v)                 # 螺絲頸上鉤子的高度
    A.screw("TR_EjectorLinkLatchScrew", .138, .25, (xs, *(hs + w * .018)), (0, *-w), "round", into=lk, parent=lk)
    # 兩端是伸出來的圈（目錄照片），圈套柱、線圈離柱心 .165 才開始，所以網格不用 A.spring 的半圓鉤，只用它登記兩端接點。兩端都不動，只有這一個姿勢
    L, R, e, m = float(np.linalg.norm(hs - lug)), .109, .165, 58
    end = [(.0865 * math.sin(a), -.0865 * math.cos(a), 0) for a in np.radians(np.arange(-135, 91, 15))]
    coil = [(R * math.cos(a), e + (L - 2 * e) * a / (math.tau * m), R * math.sin(a)) for a in np.linspace(0, math.tau * m, 14 * m + 1)]
    loc = end + coil + [(x, L - y, 0) for x, y, _ in end[::-1]]
    sp = A.spring("TR_EjectorLinkLatchSpring", lk, (xs, *hs), lt, (xs, *lug), 2 * R, .032, m, {}, ends="hook")
    sp.mesh = g.rod([sp.R.T @ (np.array((xs + x, *(lug + v * y + w * z))) - sp.t) for x, y, z in loc], .016, 0, 8)
    A.unit("推出連桿鎖鉤", [lt, sp], [(.50, 0, 0), (0, 0, 1)])      # 右邊是凸輪 10：往右脫開銷就往上拿；彈簧的螺絲先退掉，彈簧跟著鎖鉤走
    A.route("TR_EjectorLinkLatchPin", [(.55, 0, 0), (0, 0, 1)])


def _blades(A, sl):
    n_sel = max(1, 1 + int((P.MEASURE / EM - 4 + 1e-6) // 2))       # 行長選到的片數（4 em 一片，其餘各 2 em）
    yb = Y_HOME + 10.15
    # 導座：鎖在模滑座右壁內側的窄道裡（C52 p.52–53 F-2328：上、下緣各三支螺絲），夾住整疊推出片；隨模滑座前後移動，推出片在槽裡滑
    y0, y1 = Y_HOME + 4.75, Y_HOME + 6.75
    gd = g.cut(g.box(X0 - .18, X0 + .458, y0, y1, ZE - .39, ZE + 5.435), g.box(X0 - .0015, X0 + BT + .0015, y0 - 1, y1 + 1, ZE - .003, ZE + 4.995))
    gd = A.add("TR_BladeGuide", gd, (X0 + .3, (y0 + y1) / 2, P.DISK_Z), parent="CA_MoldSlide", bevel=.02)
    for y in (y0 + .30, (y0 + y1) / 2, y1 - .30):       # D-978 10-32×3/4
        for q in (ZE - .195, ZE + 5.215):
            A.screw("TR_BladeGuideScrew", .19, .75, (X0 - .06, y, q), (1, 0, 0), "fil", through=[gd], into="CA_MoldSlide", parent=gd, spot=.3)
    z, yh = ZE, yb - .62
    # 14 片連接片、13 片窄推出片各共用一個網格
    lk = g.union(g.box(0, .024, 0, .64, -.13, .13), g.box(0, .056, .64, .71, -.13, .13), g.cyl((0, 0, 0), (.024, 0, 0), .13, 20))
    narrow = g.box(0, BT, 0, yb - Y_HOME, 0, 2 * EM - .0006)
    for i in range(14):
        h = (4 if i == 0 else 2) * EM - .0006
        sel = i < n_sel
        b = A.add("TR_BladeWide" if i == 0 else "TR_Blade", narrow if i else g.box(0, BT, 0, yb - Y_HOME, 0, h), (X0, Y_HOME, z), parent=sl if sel else "FR_Column", bevel=0, local=True)
        R = g.rotm("z", -2.5) if sel else None           # 選到的片：連接片尾端撥出，卡進滑座的長縫
        A.add("TR_BladeLink", lk, (X0 + BT + .0005 + (.006 if sel else 0), yh, z + h / 2), R, parent=b, bevel=0, local=True)
        A.unit(f"推出片 {i + 1}", [b], [(0, 7.0, 0), (-.36, 0, 0), (0, 0, 1)])          # 連桿、滑座拿走後，由後面抽離導座
        z += (4 if i == 0 else 2) * EM
    # 選擇器 F-2111：直立的扁條，插在推出滑座的長槽裡、連接片尾端的後面，隨滑座前後走；它的高度決定推得到幾片（Swan p.105；LMP pp.215–216）。
    # 頂端的銷 F-1296 往左伸到最上面一片選到的連接片後面；下端扭轉 90 度，圓桿 F-1298 由孔裡穿過，滑座前後走時它沿圓桿滑
    zt = ZE + (4 + 2 * (n_sel - 1)) * EM                # 選到的最上面一片的上緣
    x0, x1 = X0 + .222, X0 + .345                       # 左面離右鍋腳（X 1.20）.02
    c = g.union(g.box(x0, x1, SEL[0], SEL[0] + .44, ROD_Z + .90, zt - .04), g.box(X0 + .10, x0 + .01, *SEL, ZE - .09, zt - .24),
                g.box(x0, x1, SEL[0] + .11, SEL[0] + .29, ROD_Z, ROD_Z + 1.0), g.ex("y", g.circle(ROD_X, ROD_Z, .150, 32), SEL[0] + .11, SEL[0] + .29))
    sel = A.add("TR_BladeController", g.cut(c, g.hole((ROD_X, -6, ROD_Z), (ROD_X, -3, ROD_Z), .0965, 24), g.box(.5, x0, -6, -3, ROD_Z - 1, ROD_Z + .9)), (x0, SEL[0], zt), parent=sl, bevel=.01)
    pn = A.pin("TR_ControllerPin", .17, (X0 - .03, SEL[0] + .08, zt - .105), (x1 - .001, SEL[0] + .08, zt - .105), through=[sel], parent=sel, fit=.0003)
    A.cut("CA_MoldSlide", g.box(X0 - .40, X0 + .495, SEL[0] - EJ.STROKE - .14, SEL[0] + 1.26, 24.2, 25.93))        # 下滑條讓開：選擇器往下伸到圓桿，跟著滑座走 2.35 吋
    A.unit("選片選擇器", [sel, pn], [(0, 0, -1)])       # 圓桿抽掉就能往下抽（LMP p.216）


def _controller(A):
    """選片手柄（C52 p.54–55；LMP p.215、Fig. 2-14 左下；EP31 193–199：導座與托架都裝在底座上）：
    前端手柄卡在扇形齒板，後臂的叉口托著升降桿的滾子，升降桿上端旋著圓桿，圓桿穿過選擇器。整組停在目前行長的位置。"""
    base = "FR_Base"
    n_sel = max(1, 1 + int((P.MEASURE / EM - 4 + 1e-6) // 2))
    ro = (-.17, ROD_Z - 2.75)                       # 滾子中心（Y, Z）
    # ── 升降桿的座：底座井的右壁往內加一塊平台，導座與兩個腳耳坐在上面；台面左緣切出後臂與升降桿走的槽
    zb = 17.0
    A.fuse(base, g.box(.15, 1.47, -2.0, 1.25, 15.9, zb + .04))
    A.cut(base, g.box(.0, 1.46, -2.2, 1.36, zb, 18.9), g.box(.985, 1.72, -13.0, .60, 16.72, 18.9))
    # 導座 F-1690：開口朝右的槽形立柱，腹板有兩段長窗，前後各一個腳耳，用 F-64 往下鎖
    y0, y1 = ro[0] - .30, ro[0] + .30               # 槽內壁
    gd = g.union(g.box(.83, .973, y0 - .14, y1 + .14, zb, 24.1), *[g.box(.83, 1.235, a, b, zb, 24.1) for a, b in ((y0 - .14, y0 - .0015), (y1 + .0015, y1 + .14))],
                 *[g.ex("z", g.ccw(g.fillet([(.30, a), (.975, a), (.975, b), (.30, b)], [.18 if a < -1 else 0, 0, 0, .18 if b > 1 else 0])), zb, zb + .30) for a, b in ((-1.75, y0 - .10), (y1 + .10, 1.20))],
                 *[g.ex("x", g.ccw([(q, zb + .28), (q + s * .62, zb + .28), (q, zb + 1.15)]), .835, .972) for q, s in ((y0 - .13, -1), (y1 + .13, 1))])
    gd = g.cut(gd, *[g.ex("x", g.rrect(ro[0] - .21, a, ro[0] + .21, b, .20), 0, 1.1) for a, b in ((zb + .20, 18.90), (19.40, 23.40))])
    gd = A.add("TR_ControllerLiftGuide", gd, (.9, ro[0], zb), parent=base, bevel=.01, mat="CastIronPaint")
    for k, y in enumerate((-1.36, .86)):
        A.screw("TR_ControllerGuideScrew", .25, .71875, (.56, y, zb + .30), (0, 0, -1), "fil", through=[gd], into=base, parent=gd)
        q = y + (-.12 if y < 0 else .12)
        A.pin("TR_ControllerGuideDowel", .1875, (.84, q, zb + .30), (.84, q, zb + .30 - .625), through=[gd, base], parent=base, fit=.0003)
    # 升降桿 F-1689：扁條，頂端右側是圓桿的轂，下端孔裝滾子螺絲 E-403
    hb = g.cut(g.cyl((ROD_X, y0 - .19, ROD_Z), (ROD_X, y1 - .02, ROD_Z), .150, 32), g.box(.9, 1.245, y0 - 1, y0 + .001, ROD_Z - 1, ROD_Z + 1))
    lf = g.cut(g.union(g.box(.985, 1.225, y0, y1, ro[1] - .35, ROD_Z + .17), hb), g.hole((0, *ro), (2, *ro), .1255, 24), g.turned((.985, *ro), (1, 0, 0), [(-.2, .20), (.09, .20), (.0901, .1255)], 28),
               g.hole((ROD_X, -2, ROD_Z), (ROD_X, y1 - .06, ROD_Z), .0945, 24))
    lf = A.add("TR_ControllerLift", lf, (1.1, *ro), parent=base, bevel=0)
    rs = g.cut(g.turned((.988, *ro), (1, 0, 0), [(0, .19), (.085, .19), (.085, .125), (.50, .125), (.515, .11)], 28), g.box(.9, 1.025, ro[0] - .018, ro[0] + .018, ro[1] - 1, ro[1] + 1))
    rs = A.add("TR_ControllerRollScrew", rs, (.988, *ro), parent=lf, bevel=0, kind="screw", axis=(-1, 0, 0))
    A.add("TR_ControllerRoll", g.cut(g.cyl((1.232, *ro), (1.495, *ro), .1875, 36, ch=.015), g.hole((1, *ro), (2, *ro), .1255, 24)), (1.36, *ro), parent=rs, bevel=0)
    # 圓桿 F-1298：前端起子槽的頭，尾端旋進升降桿的轂
    rd = g.cut(g.turned((ROD_X, -8.04, ROD_Z), (0, 1, 0), [(0, .14), (.02, .155), (.13, .155), (.13, .0935), (8.04 + y1 - .09, .0935), (8.04 + y1 - .07, .08)], 28), g.box(1, 2, -9, -7.99, ROD_Z - .018, ROD_Z + .018))
    A.add("TR_ControllerRod", rd, (ROD_X, -8.04, ROD_Z), parent=lf, bevel=0, kind="screw", axis=(0, -1, 0))
    A.route("TR_ControllerRod", [(0, -1, 0)])
    A.route(gd, [(0, 0, 1)])
    A.route(lf, [(0, 0, 1)])
    # ── 手柄桿 F-4679：樞軸在底座拱臂前上方；橫桿往左走在台面唇下，後臂沿井右緣往後
    pv = (-13.0, 16.72)                             # 樞軸（Y, Z）
    step = .02511                                   # 每檔 2 em（.332 吋）的轉角：後臂長 12.83，14 檔各擺一次，滾輪高度最多差 .037
    r1, dr = 3.70, .075
    pt = lambda r, a: (pv[0] - r * math.cos(a), pv[1] + r * math.sin(a))      # a：手柄在水平以上的角度
    a1 = (6.5 - (n_sel - 1)) * step                 # 手柄現在的角度：往下＝多選（LMP p.215）
    x0, x1 = 4.02, 4.42                             # 前段的厚度
    hx = (ROD_X - .08, ROD_X + .14)                 # 後臂
    rear = [(-12.55, 16.74), (-12.0, 17.30), (-11.2, 17.98), (-10.2, 18.25), (-7.5, 18.36), (-3.0, 18.18), (-1.3, 17.75), (ro[0] - .34, ro[1])]
    s = [ex(g.hull_circles([(*pv, .37), (-12.55, 16.725, .22)]), x0, x1), ex(g.circle(*pv, .37, 48), x0, 4.62),
         ex(g.rrect(-12.76, 16.505, -12.34, 16.945, .12), hx[0], x1 - .1),
         ex(g.bow(rear, [.42, .40, .38, .38, .42, .40, .38, .50]), *hx), ex(g.rrect(ro[0] - .55, ro[1] - .32, ro[0] + .24, ro[1] + .32, .10), *hx),
         ex(g.bow([pv, pt(1.3, a1), pt(2.6, a1), pt(r1 + .20, a1), pt(4.55, a1 + .02), pt(5.0, a1 + .05)], [.62, .50, .44, .42, .36, .30]), x0 + .06, x1 - .06),
         ex(g.circle(*pt(5.0, a1 + .05), .20, 28), x0 + .04, x1 - .04)]
    da = step                                       # 齒距＝一檔
    q = [(r1 + .24, -.50), (r1 + .015, -.50), (r1 + .015, -.30), (r1 - dr + .012, 0.0), (r1 + .015, .30), (r1 + .015, .50), (r1 + .24, .50)]
    s.append(ex(g.ccw([pt(r, a1 + k * da) for r, k in q]), x1 - .10, 4.62))            # 掣子：尖端落在齒槽
    lev = g.cut(g.union(*s), g.hole((3, *pv), (6, *pv), .1885, 28), g.box(1, 2, ro[0] - .26, ro[0] + 1, ro[1] - .1885, ro[1] + .1885))      # 槽底留 .07：手柄轉到兩端時叉口前後移
    # ── 托架 F-2265：腳板是一塊寬板，左緣直、下緣平、右上緣是凹弧，用兩支 D-131 鎖在底座拱臂前面（h5 的 (4.77, −12.31, 14.79)、(6.21, −12.27, 14.17)）。
    # 每支螺絲與一支定位銷共用一個長圓坑，左邊銷在下、右邊銷在上（實機正面照、EP31 Fig. 5、C52 p.54 單件照）。臂往上收窄、彎到樞軸轂；另一臂往前承齒板是推定
    sc, dw = ((4.77, 14.79), (6.21, 14.17)), ((4.76, 14.25), (6.16, 14.79))
    yf = -12.04                                     # 拱臂前面銑平的座
    yp, yr = yf - .44, yf - .30                     # 腳板前面、長圓坑的底
    bx = (4.645, 5.27)
    plate = g.fillet([(4.20, 13.83), (6.61, 13.83), (6.61, 14.95), (6.42, 15.14), (5.62, 15.50), (bx[1], 16.30), (bx[0], 16.30), (4.20, 16.10)],
                     [.22, .16, .12, .12, .75, .10, .10, .15])
    pad = lambda a, b: g.box(4.08, 6.80, a, b, 13.72, 15.34)
    A.fuse(base, pad(yf - .04, yf + .9))
    A.cut(base, pad(yf - 1.2, yf), g.box(4.08, 6.80, yf - 1.2, yf, 15.3, 15.60), g.box(4.08, 5.9, yf - 1.2, yf, 15.3, 16.6))
    ang = np.linspace(9.0, -8.0, 9) * da            # 承齒板那一段弧
    foot = g.cut(g.ex("y", g.ccw(plate), yp, yf - .001), *[g.ex("y", g.hull_circles([(*p, .375), (*q, .23)]), yp - 1, yr) for p, q in zip(sc, dw)])
    br = g.union(foot, ex(g.circle(*pv, .37, 48), *bx),
                 ex(g.bow([(yf - .23, 15.70), (yf - .28, 15.95), (-12.60, 16.25), pv], [.40, .44, .56, .66]), *bx),
                 ex(g.bow([pv, pt(1.4, -.02), pt(r1 - .50, .02)], [.66, .50, .62]), bx[0], bx[0] + .30),
                 ex(g.ccw([pt(r1 - .28, a) for a in ang] + [pt(r1 - .74, a) for a in ang[::-1]]), bx[0], bx[0] + .30))
    br = A.add("TR_ControllerBracket", br, (5.0, *pv), parent=base, bevel=.02, mat="CastIronPaint")
    for x, z in sc:
        washer(A, "TR_ControllerBracketWasher", .375, (x, yr - .001, z), (0, -1, 0), .6875, .035, br)
        A.screw("TR_ControllerBracketScrew", .375, 1.125, (x, yr - .037, z), (0, 1, 0), "fil", through=[br], into=base, parent=br)
    for p in dw:                                        # A-114 1/4×13/16
        A.pin("TR_ControllerBracketDowel", .25, (p[0], yr, p[1]), (p[0], yr + .8125, p[1]), through=[br, base], parent=base, fit=.0003)
    # 扇形齒板 F-1472：21 齒（同頁圖），齒頂、齒底平；一檔一齒
    tooth = []
    for k in range(-10, 11):
        a = (k + .5) * da
        tooth += [pt(r1, a - .5 * da + .003), pt(r1 - dr, a - .004), pt(r1 - dr, a + .004), pt(r1, a + .5 * da - .003)]
    sg = tooth + [pt(r1 - .85, q * da) for q in np.linspace(11.0, -10.0, 12)]
    sg = A.add("TR_ControllerSegment", ex(g.ccw(sg), 4.445, bx[0] - .001), (4.54, *pt(r1 - .4, 0)), parent=br, bevel=0)
    for a in (6.5 * da, -5.5 * da):                     # A-130 1/4-24×1/2，頭沉在板內：手柄才掃得過去
        A.screw("TR_ControllerSegmentScrew", .25, .50, (4.450, *pt(r1 - .52, a)), (1, 0, 0), "set", through=[], into=br, parent=br)
        A.cut(sg, g.hole((4, *pt(r1 - .52, a)), (4.66, *pt(r1 - .52, a)), .127, 20))
    lev = A.add("TR_ControllerLever", lev, (4.2, *pv), parent=br, bevel=.01, handle=1)
    st = A.pin("TR_ControllerStud", .375, (3.93, *pv), (3.93 + 1.4375, *pv), through=[br], parent=br, fit=.0005)
    ss = A.screw("TR_ControllerStudSetScrew", .25, .625, (4.96, pv[0], pv[1] + .1885 + .625), (0, 0, -1), "set", into=br, parent=br)      # A-56 1/4-24×5/8
    A.fuse(br, g.cyl((4.96, pv[0], pv[1] + .2), (4.96, pv[0], pv[1] + .50), .24, 28))
    A.unit("選片手柄與托架", [br], [(0, -2.5, 0), (0, 0, .5), (0, -1, 0)])


# ── 修刀 ─────────────────────────────────────────────────────
Y_KN = YF - .035                    # 刀背（靠鑄模側）
Y_KE = YF - .63                     # 刀前緣
# 選擇盤 E-2342：軸與 X 平行，20 支定位螺絲平行軸線、排在半徑 R_SET 的圓上（LMP Figs. 1-15、2-15；h49 量得周緣 X 3.96–4.65、直徑 4.77）
SEC = (-19.80, P.DISK_Z + 1.0)      # 軸心 (Y, Z)
R_SET, R_DISK = 2.05, 2.38
DX0, DX1 = 3.96, 4.65               # 盤的左右面
X_SET = 3.46                        # 現用字級（P.SLUG_PT）定位螺絲尖端的 X
SIZES = [*range(5, 15), 18, 21, 24, 27, 30, 33, 36, 39, 42, 45]      # 20 種字級（C52 p.65、LMP p.219）
STEP = 9.5                          # 相鄰螺絲的夾角（度）；推定，20 支排滿約半圈
set_x = lambda pt: X_SET + (pt - P.SLUG_PT) * P.POINT     # 各字級螺絲尖端的 X：鉛條厚一點，右刀就往右一點


def _knives(A):
    f = "JU_ViseFrame"
    yb = YB + OFF[1] + .003                         # 修刀座前面貼夾口架後面
    zl = ZE - .92                                   # 夾口架下耳的頂面
    yn = yb - .905                                  # 上下耳的前面：刀座的兩個凸耳由前面貼上來
    A.fuse(f, g.box(.55, 2.75, yb - 1.0, yb + .05, zl - 1.25, zl + .04), g.box(1.20, 2.75, yb - 1.0, yb + .05, 31.90, 32.80))
    A.cut(f, g.box(.76, 4, yb - .003, yb + 1.5, zl - 2, zl + 9), g.box(.765, 4, yb - 2.0, yb + 1, zl, zl + 3),
          g.box(.765, 4, yb - 2.0, yn, zl - 1.5, zl + .1), g.box(1.41, 4, yb - 4.0, yn, 31.0, 33.0))
    zk0, zk1 = ZE - .10, ZE + 5.10
    ch = YF - .67                                   # 鉛條通道兩側的槽底（前面）
    cr = YF - .76                                   # 右刀滑座架的前面
    up, dn = (0, 1, 0), (0, -1, 0)
    # ── 左刀（C52 p.62 E-290）：立邊帶刀口，往左伸出上下兩耳，中間的缺口讓開鎖定座 CA_StudBlockR。
    # 耳是厚塊、有攻牙孔；方頭螺絲 E-53 由夾口架前面穿過間隙孔旋進來（LMP p.219、Fig. 1-15 的 2）
    KW, WR = .10, .12                               # 立邊寬、右腹板厚
    xl, zl2 = -.45, (ZE + 1.10, ZE + 4.10)
    # 耳的後面、螺絲座面。右腿前面這一段是凹的（EP31 Fig. 5：E-53 的方頭陷在腿面後方），凹面到夾口架後面 YB 還有 1.29 厚，由 E-53 的長度決定；螺絲孔周圍後面另加耳座
    ye0, ys = Y_KE + .55, -18.955
    ears = [(ZE + .27, ZE + 1.70), (ZE + 3.30, ZE + 4.73)]
    A.fuse(f, *[g.box(-.80, -.10, yb - .2, Y_KE + .05, z - .50, z + .50) for z in zl2])
    A.cut(f, g.box(-.90, 0, Y_KE - .001, -10, ZE - .2, ZE + 5.2), g.box(LEG_R[0] - .05, .85, -23, ys, 26.40, 31.15))
    kl = g.union(g.box(X0 - KW, X0, Y_KE, Y_KN, ZE - .75, ZE + 5.45), g.box(X0 - .37, X0 - .01, Y_KE, Y_KE + .10, zk0, zk1), *[g.box(-.72, X0 - .02, Y_KE, ye0, *q) for q in ears])
    kl = g.cut(kl, g.ex("z", [(X0 + .001, Y_KN + .001), (X0 - .06, Y_KN + .001), (X0 + .001, Y_KN - .10)], ZE - 1, ZE + 6))
    kl = A.add("TR_KnifeLeft", kl, (X0, Y_KE, ZE), parent=f, bevel=0)
    for z in zl2:                                       # E-53 3/8-16（目錄沒印長度；C52 p.62 以它自己的螺紋徑 3/8 為比例尺，頭下 2.28。同頁各零件縮尺不同，不能拿 E-1836 比）；墊圈 D-107、G-3999
        washer(A, "TR_KnifeLeftWasher", .375, (xl, ys - .001, z), dn, .75, .125, f)
        washer(A, "TR_KnifeLockWasher", .375, (xl, ys - .127, z), dn, .6875, .035, f)
        it = A.screw("TR_KnifeLeftScrew", .375, 2.28,(xl, ys - .163, z), up, "sq", through=[f], into=kl, parent=kl, hd=.42, hh=.56)
        A.fuse(it, g.cyl((xl, ys - .1635, z), (xl, ys - .30, z), .295, 36))       # 方頭根部的圓凸緣（C52 p.62：頭連凸緣高 .56、凸緣徑 .59）

    # ── 刀座本體 E-2346：左半是滑座的導槽，上下兩臂往右繞過選擇盤，右端是後半圓的盤面（C52 p.64；LMP Figs. 1-15、2-15）
    arc = lambda r, a, b, n=40: [(SEC[0] + r * math.cos(q), SEC[1] + r * math.sin(q)) for q in np.linspace(math.radians(a), math.radians(b), n)]      # 0 度朝後（+Y）
    b = [g.ex("y", g.ccw([(1.65, 24.0), (2.75, 24.0), (3.34, 24.9), (3.34, 31.95), (1.65, 31.95)]), -19.05, -18.58),
         g.box(1.65, 2.75, yn - 1.20, yn, 23.70, 24.90), g.box(1.65, 2.75, yn - 1.20, yn, 31.85, 32.78),
         g.box(1.65, 5.12, -19.85, -18.72, 31.85, 32.50), g.box(2.40, 5.12, -19.85, -18.72, 26.15, 26.80),
         g.ex("x", arc(2.62, -95, 95), 4.80, 5.12), g.ex("x", g.circle(*SEC, 1.18, 48), 4.80, 5.12),
         g.box(4.80, 5.12, -19.85, -18.72, 31.4, 32.50), g.box(4.80, 5.12, -19.85, -18.72, 26.15, 27.3),
         g.box(2.42, 3.28, -18.70, -18.06, SEC[1] + .94, SEC[1] + 1.55), g.box(2.42, 3.28, -18.70, -18.06, SEC[1] - 1.50, SEC[1] - .753),
         g.box(1.65, 1.80, -18.70, -18.06, SEC[1] - .78, SEC[1] + .78),
         g.box(2.85, 3.30, -18.70, -16.87, ZE + 5.05, ZE + 5.60), g.box(2.85, 3.30, -18.70, -16.87, ZE - .86, ZE - .34)]
    # 前面凸出的箱形部分，包住滑座與定位螺絲的左段：右側上下是大圓角（EP31 Fig. 5：X 1.15–2.6、Z 26.8–31.0；LMP Fig. 2-15 的剖面）；凸出量依 Fig. 2-15 比例
    b.append(g.common(g.ex("y", g.fillet([(1.25, 26.85), (2.95, 26.85), (2.95, 31.05), (1.25, 31.05)], [.08, .70, .70, .08]), -20.40, -18.90),
                      g.ex("z", g.fillet([(1.25, -20.40), (2.95, -20.40), (2.95, -18.90), (1.25, -18.90)], [.08, .55, .001, .001]), 26, 32)))
    kb = A.add("TR_KnifeBlock", b, (2.2, yn, SEC[1]), parent=f, mat="CastIronPaint", cast=dict(fillet=.12, round_=.05, voxel=.055))
    A.cut(kb, g.cyl((.6, *SEC), (3.40, *SEC), .45, 40))                       # 箱形部分裡的通孔：推桿 E-2348 由盤的左面抽出的路
    A.cut(kb, g.box(1.80, 4.0, -18.60, -17.0, SEC[1] - .753, SEC[1] + .94),g.box(2.2, 3.5, -18.098, -17.0, 27.5, ZE + 5.0), g.box(1.5, 2.0, -18.110, -17.0, 28.3, 30.4),
          g.box(1.5, 3.0, yn - .002, -17.0, 23.0, zl + .003), g.box(1.5, 3.0, yn - .002, -17.0, 31.845, 33.5),
          g.cyl((3.37, *SEC), (4.80, *SEC), 2.45, 96), g.hole((4.7, *SEC), (5.3, *SEC), .9025, 48),
          g.box(4.4, 4.80, -21, -17, SEC[1] - 2.45, SEC[1] + 2.45), g.box(5.118, 5.6, -23, -16, 26, 33), g.box(3.45, 4.80, -20.5, -19.849, 31.7, 33))
    for z in (24.30, 32.32):                            # E-974 1/2-12×2：由前面穿過刀座的凸耳鎖進夾口架
        A.screw("TR_KnifeBlockScrew", .5, 2.0, (2.20, yn - 1.18, z), up, "hex", through=[kb], into=f, parent=kb, hd=.75, hh=.33, spot=.8)

    # ── 右刀滑座 E-2330 與滑座架 E-2340：滑座嵌在導槽裡，後面由外壓條 E-925／E-926 壓住、上緣由內壓條 E-927 調緊
    xr, zr2 = XT + .47, (ZE + .70, ZE + 4.76)       # 右刀螺絲 E-1836
    zs = SEC[1]
    ks = g.cut(g.box(1.90, 3.20, -18.599, -18.10, zs - .75, zs + .75), *[g.hole((1.0, -18.35, zs + s * .50), (3.10, -18.35, zs + s * .50), .20, 28) for s in (-1, 1)])
    ks = A.add("TR_KnifeSlide", ks, (1.90, -18.35, zs), parent=kb, bevel=0)
    kh = g.union(g.box(XT + .09, XT + 1.17, cr + .004, Y_KE - .001, zk0, zk1), g.box(XT + .915, XT + 1.17, cr + .004, YF - .30, zk0, zk1),
                 g.box(XT + .50, 3.20, -18.099, Y_KE - .001, zs - .50, zs + .50), *[g.cyl((xr, cr + .05, z), (xr, -17.80, z), .28, 36) for z in zr2])
    kh = A.add("TR_KnifeSlideBracket", kh, (XT + .9, Y_KE, zs), parent=ks, bevel=.012)
    for x, dz in ((2.52, -.16), (2.72, .16)):           # D-141 1/4-24×1
        A.screw("TR_KnifeSlideScrew", .25, 1.0, (x, Y_KE - .001, zs + dz), dn, "fil", through=[kh], into=ks, parent=kh, hd=.36)
    for s, part in ((1, "TR_KnifeGibUpper"), (-1, "TR_KnifeGibLower")):
        za, zb = sorted((zs + s * .52, zs + s * (1.46 if s > 0 else 1.42)))
        gb = A.add(part, g.box(2.44, 3.24, -18.096, -17.85, za, zb), (2.84, -17.85, zs + s), parent=kb, bevel=.01)
        for x in (2.56, 3.12):                        # G-304 1/4-24×1/2
            A.screw("TR_KnifeGibScrew", .25, .50, (x, -17.85, zs + s * 1.14), dn, "fil", through=[gb], into=kb, parent=gb, hd=.36, hh=.14, seat=.10)
    gi = A.add("TR_KnifeGibInside", g.box(2.44, 3.24, -18.590, -18.105, zs + .752, zs + .936), (2.84, -18.35, zs + .85), parent=kb, bevel=0)
    A.cut(kb, g.box(2.2, 3.09, -18.62, -18.05, zs + 1.55, 31.84))       # 只讓開螺帽，後面的 E-952 上凸台由右側與刀座相連
    for x in (2.84,):                                   # B-236 1/4-24×1 1/4，螺帽 J-463（C52 p.64 的 E-927 只有一個螺絲窩）
        A.add("TR_KnifeGibSetScrew", g.cut(g.cyl((x, -18.38, zs + .937), (x, -18.38, zs + 2.187), .125, 20, ch=.03), g.box(x - .2, x + .2, -18.40, -18.36, zs + 2.11, zs + 3)), (x, -18.38, zs + .937), parent=kb, bevel=0, kind="screw", axis=(0, 0, 1))
        A.cut(kb, g.hole((x, -18.38, zs + .8), (x, -18.38, zs + 1.7), .127, 20))
        nut(A, "TR_KnifeGibNut", .25, (x, -18.38, zs + 1.552), (0, 0, 1), .16, .375, kb)
    for s in (-1, 1):                                   # E-928 ×2：左端頂著刀座、右端在滑座的盲孔裡，把滑座往右推
        A.spring("TR_KnifeSpring", kb, (1.801, -18.35, zs + s * .50), ks, (3.099, -18.35, zs + s * .50), .375 - .051, .051, 22, {}, ends="closed")      # 總圈數 24＝有效 22＋兩端並圈
    # 按鈕 E-2353：頂住選擇盤上的定位螺絲，決定兩刀的間距
    yb2 = SEC[0] + R_SET
    bt = g.turned((2.86, yb2, zs), (1, 0, 0), [(0, .10), (.02, .12), (.34, .12), (.34, .19), (.44, .19), (.52, .13), (X_SET - .001 - 2.86, .10)], 28)
    A.add("TR_KnifeButton", bt, (3.20, yb2, zs), parent=ks, bevel=0, kind="pin", axis=(-1, 0, 0))
    A.cut(kh, g.hole((2.86, yb2, zs), (3.3, yb2, zs), .1205, 28))

    # ── 右刀 E-1530：右緣的矮肋有兩個小孔，穿彈簧螺絲 E-1104（把刀往右拉），由千分螺絲 E-1622 往左頂，兩刀才調得平行（LMP Fig. 1-15 的 11、12）
    kr = g.union(g.box(XT, XT + KW, Y_KE, Y_KN, zk0, zk1), g.box(XT + .01, XT + .91, Y_KE, Y_KE + WR, zk0, zk1), g.box(XT + .83, XT + .91, Y_KE, Y_KE + .30, zk0, zk1), g.box(XT + .70, XT + .91, Y_KE, Y_KE + .30, ZE + 1.12, ZE + 4.40))
    kr = g.cut(kr, g.ex("z", [(XT - .001, Y_KN + .001), (XT - .001, Y_KN - .10), (XT + .06, Y_KN + .001)], ZE - 1, ZE + 6))
    kr = A.add("TR_KnifeRight", kr, (XT, Y_KE, ZE), parent=kh, bevel=0)
    xs, yk = XT + 1.17, Y_KE + .18                      # 滑座架立邊的右面、這排螺絲的 Y
    for z in (ZE + 1.78, ZE + 4.00):
        sc = g.cut(g.turned((XT + .74, yk, z), (1, 0, 0), [(0, .06), (.02, .080), (.175, .080), (.175, .0985), (xs + .33 - XT - .74, .0985), (xs + .33 - XT - .74, .17), (xs + .42 - XT - .74, .17)], 24), g.box(xs + .39, xs + 1, yk - .02, yk + .02, z - 1, z + 1))
        sc = A.add("TR_KnifeSpringScrew", sc, (xs + .33, yk, z), parent=kr, bevel=0, kind="screw", axis=(1, 0, 0))
        A.cut(kr, g.hole((XT + .72, yk, z), (XT + 1.0, yk, z), .0825, 20))
        A.cut(kh, g.hole((XT + .8, yk, z), (XT + 2, yk, z), .101, 20))
        A.spring("TR_KnifePullSpring", kh, (xs + .001, yk, z), sc, (xs + .329, yk, z), .28, .031, 6, {}, ends="closed")
    for z in (ZE + 1.22, ZE + 4.39):
        # 頭是滾花圓柱，外端光滑、開一字槽（C52 p.62：頭徑 .53、頭長 .65；滾花佔內側 2/3）
        tb = g.turned((0, 0, 0), (1, 0, 0), [(0, .09), (.03, .12), (.70, .12), (.70, .24), (.72, .26), (1.32, .26), (1.35, .24)], 48)
        tb = g.cut(tb, g.box(1.23, 2, -.025, .025, -1, 1), *[g.box(.69, 1.14, -.016, .016, .238, .4).rot("x", k * 15) for k in range(24)]).move(XT + .911, yk, z)
        A.add("TR_KnifeAdjustScrew", tb, (XT + .911, yk, z), parent=kh, bevel=0, kind="screw", axis=(1, 0, 0))
        A.cut(kh, g.hole((XT + .8, yk, z), (XT + 2, yk, z), .122, 24))
        nut(A, "TR_KnifeAdjustNut", .25, (xs + .002, yk, z), (1, 0, 0), .14, .375, kh, flat=(0, 1, 0))
    # 左刀調整螺絲 E-952 ×2：由刀座的上下凸台往左伸，頂住左刀立邊的兩端；螺帽 E-539。
    # C52 p.62 以螺紋徑 3/8 為比例尺：全長 3.9、右端是對角 .46、長 .61 的開槽六角頭（p.61 背視圖）、頭下有退刀槽；螺紋往左加長到刀座凸台（圖約 1 吋，模型 1.37）
    for z in (ZE + 5.32, ZE - .60):                     # 上下都讓開刀擦片的行程
        y = Y_KE + .25
        A.add("TR_KnifeLeftAdjust", g.cut(g.union(g.turned((X0 + .001, y, z), (1, 0, 0), [(0, .11), (.02, .12), (1.80, .155), (1.84, .1875), (3.21, .1875), (3.21, .15), (3.31, .15)], 28), g.ex("x", g.circle(y, z, .23, 6), X0 + 3.291, X0 + 3.901)),g.box(X0 + 3.78, X0 + 5, y - .02, y + .02, z - 1, z + 1)), (X0, y, z), parent=kb, bevel=0, kind="screw", axis=(1, 0, 0))
        A.cut(kb, g.hole((2.7, y, z), (3.6, y, z), .1895, 24))
        nut(A, "TR_KnifeLeftAdjustNut", .375, (3.302, y, z), (1, 0, 0), .16, .50, kb, flat=(0, 1, 0))
    for z in zr2:                                       # E-1836 3/8-16×7/8；墊圈 G-1135、G-3999
        washer(A, "TR_KnifeRightWasher", .375, (xr, Y_KE + WR + .001, z), up, .625, .0625, kr)
        washer(A, "TR_KnifeLockWasher", .375, (xr, Y_KE + WR + .0645, z), up, .6875, .035, kr)
        A.screw("TR_KnifeRightScrew", .375, .875, (xr, Y_KE + WR + .1005, z), (0, -1, 0), "hex", through=[kr], into=kh, parent=kr, hd=.5625, hh=.20)
    sp = g.union(g.box(XT + .001, XT + .024, yb + .01, ch - .002, ZE + .05, zk1 - .10), g.box(XT + .001, XT + .088, ch - .020, ch - .001, ZE + .05, zk1 - .10))
    A.add("TR_KnifeSpringPlate", sp, (XT, ch, ZE), parent=kh, bevel=0)
    A.touch("TR_KnifeLeft", "TR_Slug", "左刀修平滑面", .02)
    A.touch("TR_KnifeRight", "TR_Slug", "右刀修肋面、定鉛條厚", .02)
    A.touch("TR_KnifeSpringPlate", "TR_Slug", "彈簧導板貼著鉛條", .05)
    # 鉛條板 E-1804：鉛條通道的左壁，鎖在夾口架右腿的右面；下端由滑道的左壁接手
    sp = A.add("TR_KnifeSlugPlate", g.box(LEG_R[1] + .012, X0 - .002, -18.29, -17.625, ZE + 1.75, ZE + 4.95), (X0, -18, ZE + 3.3), parent=f, bevel=.01)
    for z in (ZE + 2.05, ZE + 4.50):                    # B-99 8-32×3/8，頭沉在板內
        A.screw("TR_KnifeSlugPlateScrew", .164, .375, (X0 - .002, -17.98, z), (-1, 0, 0), "fil", through=[sp], into=f, parent=sp, hd=.26, hh=.09, seat=.10)

    # ── 選擇盤與旋鈕（C52 p.64–65）
    disk = A.add("TR_KnifeSector", g.cyl((DX0, *SEC), (DX1, *SEC), R_DISK, 96, ch=.02), (DX0, *SEC), parent=kb, bevel=0)
    A.turn(disk, (1, 0, 0))
    Lmm = {}
    for i, pt in enumerate(SIZES):
        a = math.radians((i - SIZES.index(P.SLUG_PT)) * STEP)
        x, y, z = set_x(pt), SEC[0] + R_SET * math.cos(a), SEC[1] + R_SET * math.sin(a)
        L, part = min(((15 / 16, "TR_KnifeSetScrew"), (3 / 4, "TR_KnifeSetScrew34"), (9 / 16, "TR_KnifeSetScrew916"), (7 / 16, "TR_KnifeSetScrew716")), key=lambda q: abs(q[0] - (4.38 - x)))
        if L not in Lmm:                                # 尖端在局部 +Z；起子槽在另一端，由盤的右面調整
            Lmm[L] = g.cut(g.cyl((0, 0, -L), (0, 0, 0), .152, 20, ch=.02), g.box(-.2, .2, -.018, .018, -L - .1, -L + .06))
        A.add(part, Lmm[L], (x, y, z), g.basis((-1, 0, 0)), disk, local=True, bevel=0, kind="screw", axis=(-1, 0, 0))
        A.cut(disk, g.hole((DX0 - .1, y, z), (DX1 + .1, y, z), .155, 20))
    A.touch("TR_KnifeButton", "TR_KnifeSetScrew", "滑座的按鈕頂住現用字級的定位螺絲（LMP p.219）", .05)
    # 盤左面另外半圈的弧形凹槽（C52 p.64 的 E-2342）
    ring = lambda r, u: [(SEC[0] + r * math.cos(k), SEC[1] + r * math.sin(k)) for k in u]
    u = np.radians(np.linspace(150, 296, 60))
    A.cut(disk, g.ex("x", ring(R_SET + .16, u) + ring(R_SET - .16, u[::-1]), DX0 - .1, DX0 + .16))
    # 盤蓋 E-2341：弧形架繞過盤的後方，由左邊扣住盤緣；兩耳用 E-2336 5/16-18×1 1/2 鎖在上下臂的前面
    u = np.radians(np.linspace(-97, 97, 90))
    cv = A.add("TR_KnifeCover", g.union(g.ex("x", ring(2.446, u) + ring(2.30, u[::-1]), 3.72, DX0 - .004), *[g.box(3.40, DX0 - .004, -20.30, -19.851, *sorted((SEC[1] + s * 2.36, SEC[1] + s * 3.10))) for s in (-1, 1)]), (3.8, -19.85, SEC[1]), parent=kb, bevel=.012)
    for s in (-1, 1):
        A.screw("TR_KnifeCoverScrew", .3125, 1.5, (3.68, -20.301, SEC[1] + s * 2.82), up, "fil", through=[cv], into=kb, parent=cv, hd=.46, hh=.20)
    # 座面板 E-2345：半圓板，20 個定位孔與盤上的螺絲同一圓周
    u = np.radians(np.linspace(-88, 88, 60))
    fc = g.cut(g.ex("x", ring(2.36, u) + ring(1.30, u[::-1]), DX1 + .012, 4.799),
               *[g.hole((4.5, *q), (4.9, *q), .08, 16) for q in ring(R_SET, np.radians(np.arange(-9, 10) * STEP * .95))])
    fc = A.add("TR_KnifeFacing", fc, (4.8, -17.8, SEC[1]), parent=kb, bevel=0)
    for s in (-1, 1):                                   # D-3067 8-32×7/16 平頭
        q = ring(1.60, [math.radians(62 * s)])[0]
        A.screw("TR_KnifeFacingScrew", .164, .4375, (DX1 + .012, *q), (1, 0, 0), "flat", through=[fc], into=kb, parent=fc, seat=.016)
    # 旋鈕 E-2344：左端凸肩穿過刀座的孔，以兩支 I-883 銷帶動選擇盤；中心的桿 E-2348 由盤的左面穿過，右端用 E-2349 拉緊。
    # 右端是光滑的圓環形把手，中央凹成圓孔（實機右側照、l49：X 6.64–7.34、直徑 3.09）；兩張照片都沒有裝緣套 F-7049。輪轂前面有一塊方形凸墊（實機右側照）
    q = np.linspace(-math.pi / 2, 0, 9)
    kn = g.turned((DX1 + .002, *SEC), (1, 0, 0), [(0, .88), (.02, .90), (.474, .90), (.474, 1.15), (.848, 1.15), (.868, .82), (1.99, .82)]
                  + [(2.29 + .30 * math.sin(k), 1.245 + .30 * math.cos(k)) for k in q] + [(2.388 + .30 * math.sin(k + math.pi / 2), 1.245 + .30 * math.cos(k + math.pi / 2)) for k in q], 72)
    pad = g.cut(g.box(5.68, 6.16, SEC[0] - .90, SEC[0] - .60, SEC[1] - .42, SEC[1] + .06), g.box(5.76, 6.08, SEC[0] - .91, SEC[0] - .87, SEC[1] - .34, SEC[1] - .31))
    kn = A.add("TR_KnifeKnob", g.cut(g.union(kn, pad), g.hole((6.66, *SEC), (8, *SEC), .60, 48)), (6.7, *SEC), parent=disk, bevel=0, handle=1)
    rd = A.add("TR_KnifePusherRod", g.turned((3.858, *SEC), (1, 0, 0), [(0, .40), (.02, .42), (.10, .42), (.10, .30), (2.76, .30), (2.78, .28)], 40), (4, *SEC), parent=disk, bevel=0)
    for it in (disk, kn):
        A.cut(it, g.hole((3.5, *SEC), (8, *SEC), .3015, 40))
    A.screw("TR_KnifeKnobScrew", .375, .50, (6.662, *SEC), (-1, 0, 0), "fil", into=rd, parent=rd, hd=.84, hh=.16)      # E-2349 3/8-16×1/2，頭沉在凹孔底
    for s in (-1, 1):                                   # I-883 3/16×1 1/8
        A.pin("TR_KnifeDrivePin", .1875, (4.0, SEC[0], SEC[1] + s * .62), (5.125, SEC[0], SEC[1] + s * .62), through=[disk, kn], parent=disk, fit=.0005)
    # 旋鈕定位爪 E-4066：繞在輪轂前面的弧形塊，下端是帶方窗的 L 形爪；兩支 I-3207 與兩支 D-218 銷。下方是釋放軸環 E-4064，套在軸肩螺絲 E-4065 上
    # （C52 pp.60、64；角度由實機右側照量，鎖在選擇盤上為推定）
    dg = lambda a, b, n=24: np.radians(np.linspace(a, b, n))
    sect = lambda r0, r1, a, b, xa, xb: g.ex("x", g.ccw(ring(r1, dg(a, b)) + ring(r0, dg(a, b)[::-1])), xa, xb)
    lk = g.cut(g.union(sect(1.20, 1.64, 118, 226, DX1 + .002, 5.02), sect(1.20, 1.64, 196, 226, 5.0, 5.42)), sect(1.34, 1.9, 205, 217, 5.02, 5.26))
    lk = A.add("TR_KnifeLock", lk, (4.9, *ring(1.42, dg(172, 173))[0]), parent=disk, bevel=.012)
    for a in (138, 172):                                # I-3207 1/4-24×5/8，頭沉在板內
        A.screw("TR_KnifeLockScrew", .25, .625, (5.02, *ring(1.42, dg(a, a + 1))[0]), (-1, 0, 0), "fil", through=[lk], into=disk, parent=lk, hd=.36, hh=.12, seat=.13)
    for a in (125, 186):                                # D-218 1/8×1/2
        c = ring(1.42, dg(a, a + 1))[0]
        A.pin("TR_KnifeLockDowel", .125, (4.42, *c), (4.92, *c), through=[lk, disk], parent=lk, fit=.0005)
    c = ring(1.62, dg(243, 244))[0]
    co = A.add("TR_KnifeCollar", g.cut(g.turned((4.67, *c), (1, 0, 0), [(0, .33), (.02, .35), (.14, .35), (.16, .28), (.36, .28), (.38, .40), (.68, .40), (.71, .37)], 40), g.hole((4, *c), (6, *c), .127, 24), g.hole((5.25, *c), (6, *c), .20, 28)), (5.0, *c), parent=disk, bevel=0)
    st = g.cut(g.turned((4.30, *c), (1, 0, 0), [(0, .08), (.02, .095), (.352, .095), (.352, .125), (.952, .125), (.952, .185), (1.06, .185)], 28), g.box(5.31, 6, c[0] - .02, c[0] + .02, c[1] - 1, c[1] + 1))
    A.add("TR_KnifeCollarStud", st, (5.0, *c), parent=disk, bevel=0, kind="screw", axis=(1, 0, 0))
    A.cut(disk, g.hole((4.28, *c), (4.70, *c), .0965, 24))
    # 刻度 E-3284 貼在盤的周緣，指針 E-2329 在上臂前面：轉到刀座後方（0 度）的字級，數字正好在頂上（90 度）
    a0, a1 = (math.radians(90 + STEP * q) for q in (-6.05, 15.05))
    q = np.linspace(a0, a1, 80)
    sc = g.union(g.ex("x", ring(R_DISK + .024, q) + ring(R_DISK + .001, q[::-1]), DX0 + .06, DX1 - .06),
                 *[g.ex("x", ring(R_DISK + .030, (b - .006, b + .006)) + ring(R_DISK + .015, (b + .006, b - .006)), DX0 + .30, DX1 - .10) for b in (math.radians(90 + STEP * (i - SIZES.index(P.SLUG_PT))) for i in range(len(SIZES)))])
    for i, s in enumerate(SIZES):                       # 字級數字（C52 p.64 的 E-3284：每條刻線旁一個數字）
        b = math.radians(90 + STEP * (i - SIZES.index(P.SLUG_PT)))
        d, tz = np.array((0, math.cos(b), math.sin(b))), np.array((0, -math.sin(b), math.cos(b)))
        m = g.text_mesh(str(s), .17, .018)
        R = np.stack([(1.0, 0, 0), -tz, d], 1)              # 數字由前面讀是正的：字頭朝盤轉動的反方向
        w, h = np.ptp(m.v[:, 0]), np.ptp(m.v[:, 1])
        sc = g.union(sc, m.xf(R, np.array((DX0 + .285 - w, *SEC)) + d * (R_DISK + .013) + tz * h / 2))
    sc = A.add("TR_KnifeScale", sc, (DX0, *SEC), parent=disk, bevel=0)
    for q in (-5.7, 14.7):                              # D-713 4-48×5/32
        d = np.array((0, math.cos(math.radians(90 + STEP * q)), math.sin(math.radians(90 + STEP * q))))
        A.screw("TR_KnifeScaleScrew", .112, .15625, np.array((DX0 + .18, *SEC)) + d * (R_DISK + .025), -d, "round", through=[sc], into=disk, parent=sc, hd=.16, hh=.035)
    pt = A.add("TR_KnifePointer", g.ex("y", g.ccw([(4.16, 32.38), (4.16, 31.95), (4.30, 31.79), (4.44, 31.95), (4.44, 32.38)]), -19.91, -19.850), (4.30, -19.85, 32.2), parent=kb, bevel=0)
    A.screw("TR_KnifePointerScrew", .19, .375, (4.30, -19.911, 32.19), up, "round", through=[pt], into=kb, parent=pt, hd=.24, hh=.08)
    return kb


# ── 刀擦桿（LMP p.117 Fig. 6-10、p.118；C52 p.66–69，30 em；EP31 Fig. 5 的 4、11、28） ─────────
# 第一升降滑座下降時，裝在滑座右上側的操作臂壓著長滑桿往下走；快到底時臂後端的柱塞頂到夾口蓋頂面，把前端再壓下一段。
# 滑桿帶著下方的彎臂與直桿，直桿頂端的黃銅片（flag）由上往下走過兩把修刀的刀刃。滑座上升時長壓縮彈簧把滑桿推回。
WR_X, WR_Y = -2.62, -21.95                          # 滑桿軸線（h5：X −2.4…−2.7）
SO_LIP = SO - .20                                   # 右側導條壓唇的前面：滑座外面再往前 .20（m04 的導條）
WR_TOP = 40.17                                     # 滑桿上端軸環頂面（cam 0）
W_PIV = (-20.20, P.Z_CAP + 5.70)                    # 操作臂軸肩螺絲 (Y, Z)，cam 0
W_TIP = (-1.75, -.06, .13)                          # 臂前端圓頭相對軸心 (Y, Z)、半徑
W_PLG = (.90, -.64)                                 # 柱塞底相對軸心
WB = (.892, -17.745, 12.10)                         # 直桿下段的 X、Y 與彎腳的 Z：走在鍋腳螺絲（CA_PotLegScrew，前緣 Y −17.64）前面；Z 由 EP31 Fig. 5 量得約 12.3
WBY = -17.505                                       # 直桿上段的 Y：在鉛條板與滑道後面。Z 19 處往後偏 .24（目錄圖是直桿）


def wiper_lever(t):
    """操作臂的轉角（度）：柱塞碰到夾口蓋頂面之後，後端被頂高、前端往下。"""
    z = W_PIV[1] + K.FE.s(t)
    f = lambda a: z + W_PLG[0] * math.sin(a) + (W_PLG[1] + .125) * math.cos(a) - .125 - P.Z_CAP      # 柱塞底是半徑 .125 的圓頭
    return 0.0 if f(0.0) >= 0 else math.degrees(K.solve(f, 0.0, .6))


def wiper_rod(t):
    """滑桿的位移（≤ 0）。"""
    a = math.radians(wiper_lever(t))
    z = W_PIV[1] + K.FE.s(t) + W_TIP[0] * math.sin(a) + W_TIP[1] * math.cos(a) - W_TIP[2]
    return min(0.0, z - WR_TOP)


def _wiper(A):
    sl, f, gu, gd = "DL_FESlide", "JU_ViseFrame", "DL_FEGibUpperR", "DL_FEGibLowerR"
    # 滑桿、操作臂真的在動的那幾段（由第一升降的時序算出）每 .2 度取樣
    move = [t for t in range(360) if abs(wiper_rod(t + 1) - wiper_rod(t)) + abs(wiper_lever(t + 1) - wiper_lever(t)) > 1e-6]
    kn = {0.0, 360.0} | {round(float(v), 3) for t in move for v in np.arange(max(0, t - 1), min(360, t + 2) + .1, .2)}
    kn = sorted(set(kn) | set(np.asarray(K.knots("first_elevator", step=1.0), float).tolist()))
    for fn in (wiper_lever, wiper_rod):                 # 開始接觸與脫離的瞬間是轉折點，一定要取樣
        on = lambda t: abs(fn(t)) > 1e-9
        for a, b in [(a, b) for a, b in zip(kn, kn[1:]) if on(a) != on(b)]:
            s = on(a)
            for _ in range(40):
                m = (a + b) / 2
                a, b = (m, b) if on(m) == s else (a, m)
            kn = sorted(set(kn) | {a})
    x, y = WR_X, WR_Y
    zc = lambda z0, z1, r, n=32, ch=0.0: g.cyl((x, y, z0), (x, y, z1), r, n, ch=ch)
    # 右側上下導條伸出的滑桿軸承（54、55）
    bu, bd = (32.95, 33.60), (19.42, 20.10)
    for q, (a, b) in ((gu, bu), (gd, bd)):
        A.fuse(q, g.box(x - .33, x + .60, y - .33, SO_LIP + .04, a, b))
        A.cut(q, g.hole((x, y, a - 1), (x, y, b + 1), .1890, 32))
    rod = A.add("TR_WiperRod", zc(13.95, WR_TOP - .005, .1875, ch=.02), (x, y, 25), parent=f, bevel=0)
    A.drive(rod, "z", "cam", wiper_rod, kn)
    # 上端軸環、調整套（頂住上軸承的底面，是滑桿的上止點）、螺帽與長壓縮彈簧
    top = A.add("TR_WiperRodCollar", g.cut(zc(WR_TOP - .22, WR_TOP, .36, ch=.02), g.hole((x, y, 30), (x, y, 50), .1880, 32)), (x, y, WR_TOP), parent=rod, bevel=0)
    s = g.cut(g.union(zc(32.60, bu[0] - .001, .36, 40), zc(31.82, 32.62, .2805, 32)), g.hole((x, y, 30), (x, y, 34), .1880, 32))
    s = A.add("TR_WiperAdjustCollar", s, (x, y, 32.6), parent=rod, bevel=0)
    for it, z in ((top, WR_TOP - .11), (s, 32.77)):
        A.pin("TR_WiperCollarPin", .15625, (x - .355, y, z), (x + .355, y, z), through=[it, rod], parent=rod, fit=.0005)
    nut(A, "TR_WiperLockNut", .5625, (x, y, 32.36), (0, 0, 1), .22, .75, rod, flat=(0, 1, 0))
    an = nut(A, "TR_WiperAdjustNut", .5625, (x, y, 31.80), (0, 0, 1), .54, .75, rod, flat=(0, 1, 0))
    A.spring("TR_WiperRodSpring", gd, (x, y, bd[1] + .001), an, (x, y, 31.799), .475, .060, 80, {"cam": kn}, ends="closed")
    # 彎臂 E-2137：兩個耳套在滑桿下段，由上下兩個螺帽夾住下耳
    # 兩耳中心 Z 16.90、14.60（EP31 Fig. 5），右側直條往下、以大圓弧彎向右後方到修刀座下方（C52 p.66 E-2146／E-4759 照片）
    xe, zb, xb, yb = 1.42, WB[2], WB[0], WB[1] - 1.065
    ln = g.union(zc(16.75, 17.05, .32), zc(14.45, 14.75, .32), g.box(x, x + .58, y - .15, y + .15, 16.75, 17.05), g.box(x, x + .58, y - .15, y + .15, 14.45, 14.75),
                 g.rod([(x + .58, y, 16.90), (x + .58, y, zb + .10), (-1.0, y + 1.1, zb), (-.15, yb, zb), (xb, yb, zb)], .15, .8, 24), g.sphere((x + .58, y, 16.90), .15, 16),
                 g.cyl((xb, yb - .12, zb), (xb, yb + .12, zb), .17, 28), g.box(xb, xe, yb - .10, yb + .10, zb - .11, zb + .11))
    ln = A.add("TR_WiperLink", g.cut(ln, g.hole((x, y, 13), (x, y, 19), .1885, 32), g.hole((xb, yb - .5, zb), (xb, yb + .5, zb), .0960, 24)), (x, y, 14.6), parent=rod, bevel=0)
    A.cut(f, g.box(.66, 1.10, -17.96, -17.50, 12.5, 19.65))                        # 右腿右下角與靠擋銷的腳：直桿通過的槽
    for z in (14.751, 14.259):
        nut(A, "TR_WiperLinkNut", .375, (x, y, z), (0, 0, 1), .19, .625, rod, flat=(0, 1, 0))
    # 直桿 E-5889：下端彎腳往前、插在臂端的孔裡；頂端往後裝黃銅片 E-5888（兩者方向相反，EP31 Fig. 13 的 1）
    zf = ZE + 5.06
    ba = A.add("TR_WiperBar", g.rod([(xb, yb - .34, zb), WB, (WB[0], WB[1], 18.98), (WB[0], WBY, 19.45), (WB[0], WBY, zf + .13)], .0925, .22, 20), WB, parent=ln, bevel=0)
    A.pin("TR_WiperCotter", .09375, (xb, yb - .22, zb - .25), (xb, yb - .22, zb + .25), through=[ba], parent=ba, fit=.001)
    yq = WBY + .0835
    # 頸部穿過兩刀之間（比 5 點的刀距 .069 窄），後面的薄片貼著兩把刀的刃口背面往右伸，所以 5–45 點都掃得到、也都放得下。
    # Harding & Loomis 第 24 章：刀磨短後要把直桿上端往前彎，黃銅片才碰得到刀，表示它在刃口的鑄模側
    fl = g.union(g.box(WB[0] - .085, X0 + .06, yq, -17.355, zf - .28, zf + .13), g.box(X0 + .004, X0 + .060, yq, Y_KN + .030, zf, zf + .13),
                 g.box(X0 - .08, X0 + .70, Y_KN + .002, Y_KN + .030, zf, zf + .13))
    fl = A.add("TR_WiperFlag", g.cut(fl, g.box(X0 - .02, 2, -18, -16, zf - .4, zf)), (WB[0], yq, zf), parent=ba, bevel=0)
    A.cut(ba, g.box(0, 2, yq - .002, -17, zf - .30, zf + 1))
    A.screw("TR_WiperFlagScrew", .112, .1875, (WB[0], WBY - .055, zf - .17), (0, 1, 0), "round", through=[ba], into=fl, parent=fl, hd=.15, hh=.03, spot=.2)
    A.pin("TR_WiperFlagDowel", .0469, (WB[0], WBY + .0074, zf + .02), (WB[0], WBY + .148, zf + .02), through=[ba, fl], parent=fl, fit=.0003)
    A.touch("TR_WiperFlag", "TR_KnifeLeft", "黃銅片走過刀刃（LMP p.117–118）", .05)
    A.touch("TR_WiperFlag", "TR_KnifeRight", "黃銅片走過刀刃（LMP p.117–118）", .05)
    A.cut(f, g.box(.70, 1.30, -17.72, -16, 30.5, 31.33))
    # 扭簧 E-2036：套在彎腳上，一端靠直桿前面、一端壓在臂上
    n, R = 5.75, .150
    q = np.linspace(0, 1, int(20 * n) + 1)
    a = math.pi / 2 + 2 * math.pi * n * q
    coil = np.c_[xb + R * np.cos(a), yb + .165 + .56 * q, zb + R * np.sin(a)]
    pts = np.vstack([[(1.24, yb - .30, zb + .205), (1.24, yb + .02, zb + .205), (1.14, yb + .15, zb + .165)], coil, [(xb + .146, yb + .80, zb + .35), (xb + .122, WB[1] - .01, zb + .62), (xb + .122, WB[1] - .01, zb + 1.0)]])
    A.add("TR_WiperBarSpring", g.sweep([tuple(p) for p in pts], g.circle(0, 0, .024, 8)), (xb, yb, zb), parent=ln, bevel=0)
    # 操作臂 E-2143：樞在滑座右上側，前端壓滑桿、後端夾著可調柱塞 E-2138；前端由 E-2042 擋住不往上翹
    (py, pz), xs, xa = W_PIV, -1.822, -1.42
    A.cut(sl, g.box(xs, xs + 1.2, -21.6, -18.6, pz - .52, pz + .60))
    tip = (x, py + W_TIP[0], pz + W_TIP[1])
    lv = g.union(g.cyl((xs + .003, py, pz), (-1.27, py, pz), .30, 36), g.rod([(xa, py, pz), (xa, -21.40, pz), tip], .13, .25, 20), g.sphere(tip, W_TIP[2], 24),
                 g.box(xa - .16, xa + .14, py, py + 1.16, pz - .17, pz + .17))
    lv = A.add("TR_WiperLever", g.cut(lv, g.hole((-3, py, pz), (0, py, pz), .1925, 32), g.hole((xa, py + W_PLG[0], pz - 1), (xa, py + W_PLG[0], pz + 1), .1255, 24)), (xa, py, pz), parent=sl, bevel=0)
    A.drive(lv, "rx", "cam", wiper_lever, kn)
    A.turn(lv, (1, 0, 0))
    ps = g.turned((xs - .375, py, pz), (1, 0, 0), [(0, .12), (.04, .1555), (.377, .1555), (.377, .1875), (.935, .1875), (.935, .29), (1.05, .29), (1.07, .27)], 32)
    A.add("TR_WiperLeverScrew", g.cut(ps, g.box(xs + .62, xs + 1, py - .025, py + .025, pz - 1, pz + 1)), (xs, py, pz), parent=sl, bevel=0, kind="screw", axis=(1, 0, 0))
    A.cut(sl, g.hole((xs - .45, py, pz), (xs + .1, py, pz), .160, 24))
    pg = A.add("TR_WiperPlunger", g.union(g.cyl((xa, py + W_PLG[0], pz + W_PLG[1] + .125), (xa, py + W_PLG[0], pz + .52), .125, 24, ch=.015), g.sphere((xa, py + W_PLG[0], pz + W_PLG[1] + .125), .1247, 24)), (xa, py + W_PLG[0], pz), parent=lv, bevel=0)
    pn = A.pin("TR_WiperPlungerPin", .125, (xa - .10, py + W_PLG[0], pz), (xa + .494, py + W_PLG[0], pz), through=[lv, pg], parent=lv, fit=.0005)
    A.add("TR_WiperPlungerKnob", g.cut(g.turned((xa + .163, py + W_PLG[0], pz), (1, 0, 0), [(0, .11), (.10, .11), (.12, .17), (.30, .17), (.33, .14)], 28), g.hole((-3, py + W_PLG[0], pz), (0, py + W_PLG[0], pz), .063, 16)), (xa + .2, py + W_PLG[0], pz), parent=pn, bevel=0)
    zs = pz + .13 + .1565 + .002
    A.add("TR_WiperStud", g.cyl((xs - .55, -21.05, zs), (xs + .95, -21.05, zs), .156, 24, ch=.03), (xs, -21.05, zs), parent=sl, bevel=0, kind="screw", axis=(1, 0, 0))
    A.cut(sl, g.hole((xs - .62, -21.05, zs), (xs + .1, -21.05, zs), .1565, 24))
    nut(A, "TR_WiperStudNut", .3125, (xs + .002, -21.05, zs), (1, 0, 0), .19, .50, sl, flat=(0, 0, 1))
    A.touch("TR_WiperPlunger", "JU_ViseCap", "柱塞頂到夾口蓋頂面（LMP p.117）", .05)
    A.touch("TR_WiperLever", "TR_WiperRodCollar", "操作臂壓滑桿（LMP p.117）", .05)


# ── 背刀、擦拭片（模滑座） ───────────────────────────────────
BACK_GAP = .0004                                    # 刀刃離鑄模背面的接觸間隙


def _back(A):
    ms = "CA_MoldSlide"
    d = lambda v: YF + REST + v
    xa = P.DISK_X - (P.DISK_Z - P.Z_CONST) * -1 - P.SLUG_T / 2      # 鉛條通過處（模盤左側）
    ys = -14.0 + (P.Y_FACE + 16.719)
    A.fuse(ms, g.box(xa - .75, P.DISK_X - 3.6, ys, ys + 1.05, P.DISK_Z - 1.5, P.DISK_Z + 1.5))
    A.cut(ms, g.box(xa - 1.0, P.DISK_X - 2.6, ys - .6, ys, P.DISK_Z - 2.4, P.DISK_Z + 2.4))
    # 刀刃剛好不碰鑄模底座與蓋的背面（LGM Part III p.15；EP31），鉛條底修平後連字面凸出的 .043 共 .918。
    # 刀尖 40°（HL）：右側面平行 Y，左下斜面往後退開。鉛條隨模盤轉上來時由右往左掃過刀刃，刃的位置在鉛條內緣再往盤心 .016
    xe, ye, w = xa + P.SLUG_T / 2 + .016, d(P.MOLD_T) + BACK_GAP, .30
    k = g.ex("z", g.ccw([(xe, ye), (xe, ys), (xe - w, ys), (xe - w, ye + w / math.tan(math.radians(40)))]), P.DISK_Z - 2.30, P.DISK_Z + 2.30)
    A.add("TR_KnifeBack", k, (xe, ye, P.DISK_Z), parent=ms, bevel=0)
    A.touch("TR_KnifeBack", "TR_Slug", "背刀修平鉛條底", .02)
    for s in (-1, 1):
        A.screw("TR_KnifeBackScrew", .3125, 1.5, (xe - w / 2, ys + 1.501, P.DISK_Z + s * 1.12), (0, -1, 0), "sq", through=[], into=ms, parent=ms)
        nut(A, "TR_KnifeBackNut", .3125, (xe - w / 2, ys + 1.052, P.DISK_Z + s * 1.12), (0, 1, 0), .25, .50, ms)          # C-297
        # 夾緊螺絲 F-4604 14-24×1，頭與墊圈 H-457 沉在座內
        p = (xe - w / 2, ys + .50, P.DISK_Z + s * .36)
        A.cut(ms, g.hole(p, (p[0], ys + 2, p[2]), .33, 28))
        washer(A, "TR_KnifeBackWasher", .25, p, (0, 1, 0), .625, .0625, ms)
        A.screw("TR_KnifeBackClamp", .25, 1.0, (p[0], p[1] + .0635, p[2]), (0, -1, 0), "fil", through=[ms], into="TR_KnifeBack", parent=ms, hd=.50, hh=.22)
    xw, zw = P.DISK_X - 3.9, P.DISK_Z - 2.85
    A.add("TR_MoldWiper", g.box(xw - .9, xw + .9, d(P.MOLD_T) + BACK_GAP, ys, zw - .22, zw + .22).rot("y", -40, (xw, 0, zw)), (xw, ys, zw), parent=ms, bevel=.02)
    A.touch("TR_MoldWiper", "CA_MoldDisk", "毛氈擦拭片輕壓模盤與鑄模背面", .40)
    A.fuse(ms, g.cyl((xw, ys, zw), (xw, ys + 1.0, zw), .75))
    A.cut(ms, g.cyl((xw, ys - .5, zw), (xw, ys, zw), 1.2))


# ── 滑道、收集盤 ─────────────────────────────────────────────
Z_FLOOR = ZE - .002                                # 滑道底面在推出片前端（Y_END）處的高度
Y_GAL = -24.64                                      # 收集盤後緣（實機正面、左側照交會）
RG = g.rotm("y", -TILT) @ g.rotm("x", SLOPE)        # 盤面座標：x 沿盤長、−y 下坡、z 法向


def floor(y):
    return Z_FLOOR + (y - Y_END) * TS


OG = np.array((XC, Y_GAL, floor(Y_GAL)))
PL = 4.80                                          # 盤深（沿坡，實機照：後左角到前左下角）
GL = 4.50                                          # 盤後緣到前緣導條立邊內面（鉛條停靠面）
# 盤的左右緣（世界 X）。左緣依照片；右緣要托得住鉛條的走道（X 1.00–1.14），所以總長 15.5，比照片量到的 14.85 長 .65
GX = (-14.30, 1.20)


def _galley(A):
    f = "JU_ViseFrame"
    yb = YB + OFF[1] - .004
    x0, x1 = X0 - .20, XT + .30
    ye = Y_GAL + .09
    ym = -21.90                                    # 左壁只到第一升降滑座前面；再往前是開的，只留右壁（實機左側照）
    top = [(yb, floor(yb)), (ye, floor(ye))]
    fl = ex(g.ccw(top + [(y, z - .09) for y, z in top[::-1]]), x0, x1)
    zl = ZE - .92 + .002
    side = lambda y, h: g.ccw([(yb, floor(yb) - .05), (y, floor(y) - .05), (y, floor(y) + h), (yb, floor(yb) + 1.75)])
    c = g.union(fl, ex(side(ym, 1.35), x0, x0 + .06), ex(side(ye, .90), x1 - .06, x1),
                ex([(yb - .05, zl), (yb - .05, floor(yb) - .04), (yb - .90, floor(yb - .90) - .04), (yb - .90, zl)], X0 - .05, XT + .15))
    c = g.cut(c, g.box(x1 - .10, x1 + .1, yb - .40, yb + .1, ZE + .36, ZE + 1.04))      # 右壁後緣的缺口：讓右刀滑座的下螺絲凸台
    A.add("TR_SlugChute", c, (x0, yb, zl), parent=f, bevel=0)
    xl, xr = GX[0] - XC, GX[1] - XC                 # 盤面座標的左右端
    t = .075
    at = lambda *p: OG + RG @ np.array(p)
    # 盤 E-2051 是平板，後緣沒有立邊、左端沒有端板（C52 p.76、實機左側照）。孔與缺口的位置依 C52 p.76 單件照的比例
    pin = (-8.83 - XC, -.83)                        # 定位銷孔：在左托架斜臂上方。X 由實機正面、左側照的銷頭交會；C52 單件照的比例得 −8.52
    m = g.cut(g.box(xl, xr, -PL, 0, -t, 0),
              g.cyl((WR_X - XC + .10, .19, -1), (WR_X - XC + .10, .19, 2), 1.0, 48),      # 後緣的半圓缺口：X 正對刀擦滑桿
              *[g.union(g.cyl((x, y, -1), (x, y, 1), .19, 32), g.ex("z", g.hull_circles([(x, y, .10), (x + dx, y + dy, .10)]), -1, 1))     # 兩個鑰匙孔：裝活動導條 E-1279 的兩顆鈕（兩張照片都沒裝）
                for x, y, dx, dy in ((xl + .043 * (xr - xl), -2.25, 0, -.42), (xl + .889 * (xr - xl), -2.50, .42, 0))])
    gal = A.add("TR_Galley", m.xf(RG, OG), OG, RG, parent="TR_GalleyBracketL", bevel=.012)
    # 前緣導條：E-2051 組件的一部分（C52 p.76 的 E-2051 照片前緣就有）。角條的底邊平放在盤前緣、往外伸，立邊高約 .74，兩者之間是大圓弧（實機左側照、LINE49）
    tr = .06
    arc = [(-GL - tr - .20 * (1 - math.sin(a)), tr + .20 * (1 - math.cos(a)) + .002) for a in np.linspace(0, math.pi / 2, 13)]
    zr = .0005                                      # 底邊貼著盤面，縫要比鉛條底面離盤的 .0013 小
    sec = [(-GL, zr), (-GL, .72), (-GL - tr / 2, .74), (-GL - tr, .72)] + arc[::-1] + [(-PL, tr + .002), (-PL, zr)]
    rail = A.add("TR_GalleyRail", g.ex("x", g.ccw(sec), xl, xr).xf(RG, OG), at(xl, -GL, 0), RG, parent=gal, bevel=0)
    for x in (-1.47, -.98, -.49, 0.0):             # 右端底邊一排四個小孔（世界 X；實機正面、左側照交會，照片上是暗點）。固定方式照片看不到
        h = g.cyl(at(x - XC, -PL + .08, -.3), at(x - XC, -PL + .08, .5), .045, 16)
        A.cut(rail, h)
        A.cut(gal, h)
    A.touch("TR_Slug", "TR_GalleyRail", "鉛條下緣靠在前緣導條", .05)
    A.touch("TR_Slug", "TR_Galley", "鉛條落在收集盤", .05)
    A.touch("TR_Slug", "TR_SlugChute", "鉛條沿滑道下滑", .05)
    # 可調手指 E-861：開長孔的扁條沿坡面放，內緣立起當鉛條端的擋邊；以 D-1386 鎖在盤底
    fg = g.cut(g.union(g.box(-1.02, -.62, -GL + .03, -.12, .003, .055), g.box(-.68, -.62, -GL + .03, -.12, .003, .80)), g.ex("z", g.hull_circles([(-.86, -1.0, .085), (-.86, -2.6, .085)]), -1, .5))
    fg = A.add("TR_GalleyFinger", fg.xf(RG, OG), OG, RG, parent=gal, bevel=0)
    A.screw("TR_GalleyFingerScrew", .164, .1875, OG + RG @ np.array((-.86, -1.8, .056)), -RG[:, 2], "round", into=gal, parent=fg, hd=.34, hh=.10)
    # Galley Slug Adjuster E-1597：掛在上橫梁右端前面的直立長板，上端鉸接、下端往前彎，內面貼皮（EP31 Fig. 5 的 3；C52 p.76–77）
    x, w, yh, zh = .29, .37, -21.03, 31.72                # 中心 X、半寬、鉸鏈軸
    hg = g.union(g.box(x - .25, x + .25, -20.93, YF_V - .003, 31.90, 32.74), g.box(x - .25, x + .25, -20.93, -20.80, zh, 31.95), g.cyl((x - .25, yh, zh), (x - .02, yh, zh), .10, 20), g.box(x - .25, x - .02, yh, -20.80, zh - .10, zh + .10))
    hg = A.add("TR_AdjusterHinge", g.cut(hg, g.ex("y", g.hull_circles([(x, 32.18, .13), (x, 32.50, .13)]), -22, -20), g.hole((x - 1, yh, zh), (x + 1, yh, zh), .0322, 14)), (x, YF_V, 32.3), parent=f, bevel=0)
    ts = g.cut(g.turned((x, -20.931 + .50, 32.36), (0, -1, 0), [(0, .105), (.02, .125), (.50, .125), (.50, .24), (.66, .24), (.66, .17), (.74, .17), (.74, .29), (1.00, .29), (1.02, .27)], 32), g.box(x - .3, x + .3, -30, -21.40, 32.34, 32.38))
    A.add("TR_AdjusterScrew", ts, (x, -20.931, 32.36), parent=hg, bevel=0, kind="screw", axis=(0, -1, 0))
    A.cut(f, g.hole((x, -21, 32.36), (x, -20.40, 32.36), .127, 20))
    lf = g.union(g.cyl((x - .01, yh, zh), (x + .25, yh, zh), .10, 20), g.box(x + .01, x + .25, -21.497, yh, zh - .10, zh + .10), g.box(x - .25, x + .25, -21.497, -21.43, zh - .95, zh + .10))
    lf = A.add("TR_AdjusterLeaf", g.cut(lf, g.hole((x - 1, yh, zh), (x + 1, yh, zh), .0322, 14)), (x, yh, zh), parent=hg, bevel=0)
    A.pin("TR_AdjusterHingePin", .0625, (x - .375, yh, zh), (x + .375, yh, zh), parent=hg)
    pl = g.sweep([(x, -21.53, 31.98), (x, -21.53, 26.75), (x, -22.20, 25.95)], g.rect(-w, -.03, w, .03), (1, 0, 0))
    pl = A.add("TR_GalleyAdjuster", pl, (x, -21.53, zh), parent=lf, bevel=0)
    le = A.add("TR_AdjusterLeather", g.box(x - .30, x + .30, -21.499, -21.42, 27.0, 30.3), (x, -21.5, 28.6), parent=pl, bevel=0)
    for z, into in ((27.25, le), (30.05, le), (31.0, lf), (31.45, lf)):      # D-398 鉚釘
        A.pin("TR_AdjusterRivet", .094, (x, -21.575, z), (x, -21.425, z), through=[pl, into], parent=pl, fit=.0005)
    # 收集盤滑塊 E-865（C52 p.76；大小以盤長為比例尺量實機正面照）：平放的薄片，左上緣是四分之一圓的內凹；右緣立起來擋鉛條，中間有缺口；
    # 前緣左半是跨導條的方塊，彈簧片 E-661 用兩支 D-4383 鎖在上面、折下去夾住導條外側。彈簧的壓力不做成接觸
    gx, gy = -2.0, -GL + .012                          # 右緣在世界 X −.9 附近（實機正面照、LINE49）
    gr = gy + 2.838                                     # 右緣立邊的後端
    arc = [(gx - 3.10 + 2.80 * math.sin(a), gr - 2.45 * math.cos(a)) for a in np.linspace(0, math.pi / 2, 25)]
    gs = g.union(g.ex("z", g.ccw([(gx - 3.10, gy), (gx, gy), (gx, gr)] + arc[::-1]), .003, .065),
                 g.box(gx - .065, gx, gy, gr, .003, .72), g.box(gx - 1.7, gx, gy, gy + .06, .003, .24), g.box(gx - 3.10, gx - 1.60, gy, gy + .36, .003, .765))
    gs = g.cut(gs, g.box(gx - 1, gx + 1, gr - 1.70, gr - 1.25, .32, 2))
    gsl = A.add("TR_GalleySlide", gs.xf(RG, OG), OG + RG @ np.array((gx - 2.35, gy, 0)), RG, parent=gal, bevel=0)
    cl = [(gy + .34, .767), (gy + .34, .807), (-GL - .13, .807), (-GL - .13, .42), (-GL - .09, .42), (-GL - .09, .767)]
    gsp = A.add("TR_GalleySlideSpring", g.ex("x", g.ccw(cl), gx - 3.02, gx - 1.68).xf(RG, OG), OG + RG @ np.array((gx - 2.35, gy, .785)), RG, parent=gsl, bevel=0)
    for x in (gx - 2.75, gx - 1.95):
        A.screw("TR_GalleySlideScrew", .164, .1875, OG + RG @ np.array((x, gy + .18, .808)),-RG[:, 2], "round", into=gsl, through=[gsp], parent=gsp, hd=.29, hh=.09)
    # 托架 E-1796／E-2055（C52 p.76 單件照、LMP Fig. 4-16）：貼著夾口架腿的直條在盤後面往前彎成斜臂托住盤底，前端是往上勾住盤前緣的鉤；
    # 臂下有三角形腹板，腹板下端是一塊貼腿的腳。上面一支 A-38 1/4-24×3/4、腳上一支 E-662 5/16-24×1 1/4，由前面鎖進腿
    under = g.box(-20, 5, -PL - .012, .003, -t, 6).xf(RG, OG)      # 盤佔的範圍
    # 左托架的座比右邊後退 1.35（m05 的 YF_L）：實機正面、左側照交會得圓頂座 X −9.15…−7.90、Y −19.60、頂 Z 30.40，螺絲 (−8.71, −19.63, 28.98)，直條 X −9.18…−8.38
    # 實機的直條在圓頂座下方往前折 1.2（到 Y −20.8）再往下；C52 單件照與 EP31 Fig. 5 是直的，這裡依後兩者
    for part, yf, xm, hw, zt, R, dw, (ux0, ux1), (fx0, fx1) in (("TR_GalleyBracketL", J5.YF_L, -8.78, .40, 28.6, 1.5, 5.4, (-9.18, -8.38), (-9.10, -8.42)),
                                                                ("TR_GalleyBracketR", J5.YF, .44, .16, 28.5, .5, 4.0, (-.02, .62), (-.52, .62))):
        yf += OFF[1]
        ya, yo = yf - .003, yf - .303                  # 直條的後面、前面
        w = lambda y, z: tuple(at(xm - XC, y, z)[1:])
        hit = lambda Y, z: w((Y - Y_GAL + z * SS) / CS, z)                       # 盤面座標高 z 的線在世界 Y 處的點
        zu, zd = -t + .03, -t - .30
        arm = g.fillet([(ya, zt), (yo, zt), hit(yo, zu), w(-PL - .012, zu), w(-PL - .012, .10), w(-PL - .32, .10), w(-PL - .32, zd), hit(ya, zd)],
                       [0, 0, R, 0, 0, .10, .16, R + .3])
        low = lambda Y: hit(Y, zd + .06)
        web = [(yo + .12, 21.7 + OFF[2]), (yo - .02, 22.5 + OFF[2]), low(yo - .75), low(yo - dw), (yo + .12, 21.05 + OFF[2])]
        s = [ex(g.ccw(arm), xm - hw, xm + hw), ex(g.ccw(web), xm - .10, xm + .10), g.box(fx0, fx1, yo, ya, 20.42 + OFF[2], 21.75 + OFF[2])]
        if part.endswith("L"):                          # 左：圓頭寬板，螺絲偏左上（EP31 Fig. 5 的 17、C52 單件照）
            zc = 29.775 + OFF[2]
            s.append(g.ex("y", g.ccw(g.arc(-8.525, zc, .625, 0, 180, 24) + [(-9.15, zc - 1.9), (-8.38, zc - 1.9), (-7.90, zc - 1.42)]), yo, ya))
            top, lo = (-8.71, 28.98), (-8.78, 20.80)
        else:                                           # 右：直條比斜臂寬，沒有圓頭
            s.append(g.box(ux0, ux1, yo, ya, 24.6 + OFF[2], zt))
            top, lo = (.30, 25.40), (-.18, 20.80)
        it = A.add(part, s, (xm, yf, 20.5 + OFF[2]), cast=dict(fillet=.12, round_=.05, voxel=.055), parent=f)
        A.cut(it, under, g.box(xm - 2, xm + 2, ya, yf + 2, 15, 32))
        A.screw("TR_GalleyBracketScrew", .25, .75, (top[0], yo + .02, top[1] + OFF[2]), (0, 1, 0), "fil", through=[it], into=f, parent=it, spot=.5)
        A.screw("TR_GalleyBracketScrewLower", .3125, 1.25, (lo[0], yo + .02, lo[1] + OFF[2]), (0, 1, 0), "fil", through=[it], into=f, parent=it, spot=.5)
    # 定位銷 G-1032 3/16×5/16：壓在左托架斜臂裡，上端插進盤的小孔
    A.pin("TR_GalleyLocatingPin", .1875, at(*pin, -.3175), at(*pin, -.005), through=[gal, "TR_GalleyBracketL"], parent="TR_GalleyBracketL", fit=.001)
    fp = OG + RG @ np.array((-.86, -1.8, 0))          # 手指螺絲的尖端穿出盤底
    A.cut("TR_GalleyBracketR", g.cyl(fp + RG[:, 2] * .2, fp - RG[:, 2] * .30, .15, 20))
    # 修下的鉛屑：薄而捲，落在盤上（同一網格擺兩個方向）
    arc = [(.62 * math.sin(a), .012 * a, .012 + .62 * (1 - math.cos(a))) for a in np.linspace(-.75, .75, 25)]
    fin = g.sweep(arc, g.rect(-.045, -.005, .045, .005), (0, 1, 0))
    fin = fin.move(0, 0, .0012 - fin.v[:, 2].min())
    for x, y, a in ((-6.6, -3.8, 25), (-5.9, -2.9, 110)):
        A.add("TR_SlugFin", fin, OG + RG @ np.array((x, y, 0)), RG @ g.rotm("z", a), parent=gal, bevel=0, local=True)


# ── 推鉛條機構（LMP p.229–230、Fig. 4-16；C52 p.78–79） ─────────────
# 第一升降滑座鑄後上升 → 滑座前面的凸輪片頂操作臂端的滑片往上、往左 → 軸 → 連桿臂 → 連桿往左拉 → 推鉛條桿把盤內鉛條往左送。
# 三支軸都平行世界 Y，在 X–Z 平面解四連桿。操作臂端有單向滑片 B-786，用它的圓頭（半徑 TIP_R）算接觸。
S_AX, V_AX = np.array((-9.30, 18.25)), np.array((-.33, 16.02))      # 操作臂軸、推鉛條桿短軸（X, Z）
ARM_L, CRANK, PIN_L, TIP_R = 3.75, 1.10, 2.60, .09
PHI0, TH_C, TH_L = math.radians(20), math.radians(84), math.radians(91)
polar = lambda r, a: r * np.array((math.cos(a), math.sin(a)))
LINK_L = float(np.linalg.norm(V_AX + polar(PIN_L, TH_L) - S_AX - polar(CRANK, TH_C)))
# 凸輪片外形（cam 0 的世界 X, Z）。左緣與上緣是工作邊；右下方是鎖螺絲的寬板（EP31 Fig. 5：下緣 Z 18.8、右緣 X −4.05）
CAM_LINE = [(-4.66, 22.40), (-5.33, 22.40), (-5.50, 22.355), (-5.63, 22.23), (-5.69, 22.05), (-6.17, 18.40), (-5.50, 18.40), (-5.50, 18.80), (-4.20, 18.80), (-4.05, 18.95), (-4.05, 21.85), (-4.20, 22.15)]
CAM_SCREW = ((-5.35, 19.27), (-4.33, 19.27))        # 兩支並排的螺絲（同圖讀得 X −5.40、−4.36，Z 19.3）；比 K.FE.SLIDE_PIN0 高 1.47


def _poly_gap(p, poly):
    """點到多邊形的距離（在內部為負）。"""
    P0, P1 = np.array(poly), np.roll(np.array(poly), -1, 0)
    e, w = P1 - P0, p - P0
    k = np.clip((w * e).sum(1) / (e * e).sum(1), 0, 1)
    d = float(np.linalg.norm(w - e * k[:, None], axis=1).min())
    c = ((P0[:, 1] > p[1]) != (P1[:, 1] > p[1])) & (p[0] < P0[:, 0] + (p[1] - P0[:, 1]) * e[:, 0] / np.where(e[:, 1] == 0, 1e-12, e[:, 1]))
    return -d if c.sum() % 2 else d


def _arm_on_cam(t):
    """滑片凸點貼著凸輪片時操作臂的角度（弧度，由臂在上方的那一側找）；沒有碰到時為 0。"""
    s = K.FE.s(t)
    f = lambda a: _poly_gap(S_AX + polar(ARM_L, PHI0 + a) - (0, s), CAM_LINE) - TIP_R
    for a in np.arange(.50, -.001, -.01):
        if f(a) < 0:
            return K.solve(f, a, a + .01)
    return 0.0


def _release():
    """凸點滑出凸輪片下端的凸輪角與當時的臂角。"""
    t = next(t for t in np.arange(215.0, 240.0, .05) if _arm_on_cam(t + .05) < _arm_on_cam(t))
    return float(t), _arm_on_cam(t)


T_REL, A_REL = _release()
T_BACK = 2.5                                        # 脫離後彈簧把臂轉回的時間（凸輪角，約 .07 秒；推定）


def arm_turn(t):
    """操作臂往上轉的角度（弧度）：只在鑄後上升段被凸輪片推動；下降時滑片翻開，臂不動。"""
    if not 193 < t < 262:
        return 0.0
    if t <= T_REL:
        return _arm_on_cam(t)
    return A_REL * (1 - K.cyc(min(1.0, (t - T_REL) / T_BACK)))


# 單向滑片 B-786：以軸肩螺絲 D-532 樞在臂端，前端的圓頭（半徑 TIP_R）就是推動時的接觸點；後端較寬較重，靠自重壓在止銷 G-397 上。
# 凸輪片由下往上推時止銷擋住滑片，臂跟著升起；凸輪片下降時把滑片壓得往下翻，通過後滑片落回止銷。
SL_R = .60                                          # 樞軸到圓頭（夠長，翻下時整片都在凸輪片左緣之外）
Q_L = ARM_L - SL_R                                  # 臂軸到滑片樞軸
Q_AX = S_AX + polar(Q_L, PHI0)                      # cam 0、滑片未翻開時的樞軸（X, Z）


def _bar_gap(b, s):
    """滑片翻下 b（弧度）時，圓頭到樞軸這一段（半寬 TIP_R）與凸輪片的最小間隙。"""
    d = polar(1.0, PHI0 - b)
    line = [(x, z + s) for x, z in CAM_LINE]
    m = min(_poly_gap(Q_AX + d * r, line) for r in np.linspace(.09, SL_R, 13))
    for c in line:                                  # 凸輪片的尖角對滑片直邊
        r = float(np.clip(np.dot(np.array(c) - Q_AX, d), 0, SL_R))
        m = min(m, float(np.linalg.norm(np.array(c) - Q_AX - d * r)) if m >= 0 else m)
    return m - TIP_R - .0008


def slide_flip(t):
    """滑片翻下的角度（弧度）：只在滑座下降經過、以及停在下面時被凸輪片撥開。凸輪片離開後滑片用 T_BACK 落回止銷。"""
    t = t % 360.0
    if T_FLIP <= t < 262:
        return B_FLIP * (1 - K.cyc(min(1.0, (t - T_FLIP) / T_BACK)))
    return _flip(t)


def _flip(t):
    if 195 < t < 262:
        return 0.0
    f = lambda b: _bar_gap(b, K.FE.s(t))
    if t > 262:                                     # 凸輪片由上面壓下來：從止銷的位置往下讓，讓到剛好碰著為止
        if f(0.0) >= 0:
            return 0.0
        for b in np.arange(0, 1.95, .02):
            if f(b + .02) >= 0:
                return K.solve(f, b, b + .02)
        raise ValueError(f"cam {t}：滑片讓不開凸輪片")
    for b in np.arange(1.96, .001, -.02):           # 滑座再下降：滑片靠著凸輪片側緣，由下面往回轉，被擋到哪裡就停在哪裡
        if f(b - .02) < 0:
            return K.solve(f, b - .02, b)
    return 0.0


# 凸輪片上端降到滑片下方的凸輪角。_flip 在脫離的那一瞬間（17.4995 度）會直接跳到 0，
# 所以提早一格交接，之後都從接觸時的角度開始落回；不可在跳點附近取樣
T_FLIP = round(float(next(t for t in np.arange(15.0, 25.0, .05) if _flip(t) == 0.0)) - .05, 2)
B_FLIP = _flip(T_FLIP)


def lever_turn(a):
    """推鉛條桿往左轉的角度（弧度）：連桿長度不變。"""
    c = S_AX + polar(CRANK, TH_C + a)
    return K.solve(lambda q: float(np.linalg.norm(V_AX + polar(PIN_L, TH_L + q) - c)) - LINK_L, -.05, .5) if a else 0.0


def _slug_lever(A):
    f, sl = "JU_ViseFrame", "DL_FESlide"
    (sx, sz), (vx, vz) = S_AX, V_AX
    yc = lambda x, z, a, b, r, **kw: g.cyl((x, a, z), (x, b, z), r, **kw)
    kn = sorted({0.0, T_REL, 262.0, 360.0} | set(np.arange(205, 226, .2).tolist()))
    yf = -20.65 + OFF[1]
    # 凸輪片：貼在滑座前面、開窗的下方
    sc = A.add("TR_SlugCam", g.ex("y", g.ccw(CAM_LINE), -21.57, -21.395), (-5.4, -21.395, 21.5), parent=sl, bevel=.008)
    for p in CAM_SCREW:                                 # H-2290 1/4-24×5/8
        A.screw("TR_SlugScrew", .25, .625, (p[0], -21.571, p[1]), (0, 1, 0), "fil", through=[sc], into=sl, parent=sc)
    # 軸托架 B-779：直條鎖在夾口架左腿前面
    A.cut(f, g.box(sx - .45, sx + .45, yf - .5, yf - .001, sz - .55, 20.05))
    br = g.union(g.box(sx - .30, sx + .30, yf - .34, yf - .002, sz, 20.0), yc(sx, sz, yf - .45, yf - .002, .48, n=36))
    br = A.add("TR_SlugArmBracket", g.cut(br, g.hole((sx, -30, sz), (sx, -10, sz), .2515, 32)), (sx, yf, sz), parent=f, bevel=.015)
    for z in (19.08, 19.68):                            # H-2290
        A.screw("TR_SlugScrew", .25, .625, (sx, yf - .341, z), (0, 1, 0), "fil", through=[br], into=f, parent=br)
    y1 = yf - .06
    sh = A.add("TR_SlugArmShaft", yc(sx, sz, y1 - 3.125, y1, .25, n=32, ch=.02), (sx, y1, sz), parent=br, bevel=0)
    A.drive(sh, "ry", "cam", lambda t: -math.degrees(arm_turn(t)), kn)
    A.turn(sh, (0, 1, 0))
    bore = g.hole((sx, -30, sz), (sx, -10, sz), .2505, 32)
    # 操作臂 B-785：端部做成滑片的承座
    ya, yb = -21.94, -21.64
    at_ = lambda r, h: Q_AX + polar(r, PHI0) + polar(h, PHI0 + math.pi / 2)        # 滑片座標（沿臂、垂直於臂）→ 世界 X、Z
    stop = at_(-.42, -.13 - .0632)
    ar = g.union(g.ex("y", g.thick([tuple(S_AX), tuple(S_AX + polar(Q_L - .45, PHI0))], [.62, .44]), ya, yb), g.ex("y", g.thick([tuple(S_AX + polar(Q_L - .62, PHI0)), tuple(S_AX + polar(Q_L + .26, PHI0))], .56, cap="flat"), ya, yb),
                 yc(sx, sz, -22.02, yb, .50, n=40))
    ar = A.add("TR_SlugArm", g.cut(ar, bore, yc(*Q_AX, -23, -21, .1255, n=24)), (sx, ya, sz), parent=sh, bevel=0)
    # 單向滑片 B-786：在臂的後面、與凸輪片同一個平面
    s0, s1 = -21.60, -21.43
    pl = g.union(g.ex("y", g.hull_circles([(*Q_AX, TIP_R), (*at_(SL_R, 0), TIP_R)]), s0, s1), g.ex("y", g.circle(*Q_AX, .135, 32), s0, s1),
                 g.ex("y", g.ccw([tuple(at_(*q)) for q in ((0, -.13), (0, .13), (-.54, .13), (-.54, -.13))]), s0, s1))
    ow = A.add("TR_SlugOneWay", g.cut(pl, yc(*Q_AX, -23, -21, .096, n=20)), (Q_AX[0], s0, Q_AX[1]), parent=ar, bevel=0)
    kf = sorted(set(kn) | set(np.arange(0, 21, .25)) | set(np.arange(315, 319, .1)) | set(np.arange(319, 324, .25)) | set(np.arange(324, 361, 1.0)) | {T_FLIP - .02, T_FLIP, T_FLIP + .02, T_FLIP + T_BACK / 2, T_FLIP + T_BACK})
    A.drive(ow, "ry", "cam", lambda t: math.degrees(slide_flip(t)), kf)
    A.turn(ow, (0, 1, 0))
    A.touch("TR_SlugOneWay", "TR_SlugCam", "凸輪片往上推滑片、往下把滑片撥開（LMP p.229–231）", .05)
    ds = g.cut(g.turned((Q_AX[0], ya - .10, Q_AX[1]), (0, 1, 0), [(0, .15), (.02, .18), (.098, .18), (.098, .1245), (s0 - .002 - ya + .10, .1245), (s0 - .002 - ya + .10, .095), (s1 - ya + .09, .095)], 28), g.box(Q_AX[0] - .02, Q_AX[0] + .02, ya - .2, ya - .065, Q_AX[1] - 1, Q_AX[1] + 1))
    A.add("TR_SlugOneWayScrew", ds, (Q_AX[0], ya, Q_AX[1]), parent=ar, bevel=0, kind="screw", axis=(0, -1, 0))
    A.pin("TR_SlugOneWayPin", .125, (stop[0], s1 - .01 - .34375, stop[1]), (stop[0], s1 - .01, stop[1]), through=[ar], parent=ar, fit=.0005)
    # 連桿臂 B-781
    c = S_AX + polar(CRANK, TH_C)
    cr = g.union(g.ex("y", g.hull_circles([(sx, sz, .46), (*c, .25)]), -22.32, -22.03), yc(*c, -22.52, -22.1, .125, n=20))
    cr = A.add("TR_SlugCrank", g.cut(cr, bore), (sx, -22.03, sz), parent=sh, bevel=0)
    A.screw("TR_SlugCrankScrew", .164, .1875, (sx, -22.175, sz - .452), (0, 0, 1), "set", into=cr, parent=cr)        # G-739 8-32×3/16
    A.fuse(sh, yc(sx, sz, y1 - 3.10, y1 - 2.78, .40, n=36))       # 前端的肩圈
    # 推鉛條桿 B-773：下端短軸插在夾口架右下的軸轂，直臂往上、橫臂往前伸到盤下，上端的推板穿過盤底缺口
    A.fuse(f, yc(vx, vz, yf, yf + 1.5, .55, n=36))
    A.cut(f, yc(vx, vz, yf - .5, yf - .001, .86, n=36), g.hole((vx, yf - 1, vz), (vx, yf + 1.30, vz), .3015, 32))
    ho, hv = math.cos(math.radians(15)), math.sin(math.radians(15))      # 軸轂的油孔（A-901，C52 p.11、79）：上方是夾口架的腿，開在外露的右側
    A.oil(f, (vx + .55 * ho, yf + .55, vz + .55 * hv), (ho, 0, hv), depth=.30)
    q = V_AX + polar(PIN_L, TH_L)
    loc = lambda *p: tuple(OG + RG @ np.array(p))
    xr_ = GX[1] - XC                                    # 盤的右端（盤面座標）
    # 直臂是粗圓的鑄件，由軸轂往右上斜（EP31 Fig. 5 的 10、LINE49：下端是直徑約 1.6 吋的圓盤轂、中心約 Z 15.9；直臂寬約 1.1 吋、上端在 X 1.9、Z 20 附近）；
    # 橫臂往前、往右繞過盤的右端再翻到盤面上，接沿盤右緣的橫梁；橫梁左側是推板，前端的方塊跨過導條垂在前面（實機正面與左側照的紅色件、LMP Fig. 4-16 的 39）
    bt, up = (vx, -21.80, vz), [(1.02, -21.90, 19.52), (1.95, -23.60, 20.25)]
    rx = xr_ + 1.13                                     # 翻上來的立臂：停在盤右端之外，往左擺 .8 時不碰盤
    cone = lambda a, b, ra, rb: g.turned(a, np.subtract(b, a) / np.linalg.norm(np.subtract(b, a)), [(0, ra), (float(np.linalg.norm(np.subtract(b, a))), rb)], 36)
    lv = g.union(yc(vx, vz, yf - .10, yf + 1.25,.30, n=32, ch=.02), yc(vx, vz, -22.30, yf - .003, .80, n=48, ch=.06), g.ex("y", g.thick([(vx, vz), tuple(q)], [.80, .50]), -21.96, -21.60),
                 cone(bt, up[0], .55, .46), g.sphere(up[0], .46, 24), cone(up[0], up[1], .34, .23), g.sphere(up[1], .23, 20), g.rod([up[1], loc(rx, -3.30, -.55), loc(rx, -3.30, .42)], .17, .30, 20),
                 yc(*q, -22.52, -21.8, .125, n=20),
                 g.union(g.box(.235, .315, -GL + .08, -1.60, .09, .68), g.box(.30, .72, -GL + .08, -1.60, .14, .64), g.box(.60, rx + .12, -3.60, -3.00, .16, .54),
                         g.box(.42, .72, -PL - .44, -GL + .40, .84, 1.07), g.box(.42, .72, -GL + .08, -GL + .40, .50, .95), g.box(.42, .72, -PL - .44, -PL - .14, -.15, 1.07)).xf(RG, OG))
    lv = A.add("TR_SlugLever", lv, (vx, yf, vz), parent=f, bevel=0)
    A.drive(lv, "ry", "cam", lambda t: -math.degrees(lever_turn(arm_turn(t))), kn)
    A.turn(lv, (0, 1, 0))
    # 連桿 B-782：左端上彎，跨過第一升降滑座與連桿的前方
    y0, y2 = -22.50, -22.34
    lk = g.union(g.ex("y", g.thick([tuple(c), (sx + 1.0, 18.62), (sx + 2.0, 18.50), (vx - 1.6, 18.62), tuple(q)], .30, .6), y0, y2), *[g.ex("y", g.circle(*p, .21, 28), y0, y2) for p in (c, q)])
    lk = A.add("TR_SlugLink", g.cut(lk, *[g.hole((p[0], -24, p[1]), (p[0], -20, p[1]), .1265, 24) for p in (c, q)]), (c[0], y2, c[1]), parent=cr, bevel=0)
    A.aim(lk, lv, (q[0], y2, q[1]), {"cam": kn})
    # 扭簧 B-775：套在托架與操作臂之間的軸上，兩端插進兩邊的小孔，把臂往下轉回
    y0, y2, R, d, n = yb + .033, yf - .45 - .033, .345, .055, 5
    top = max(arm_turn(t) for t in kn)
    aa, ab = math.radians(100), math.radians(200)

    def coil(w):
        k = np.linspace(0, 1, 24 * n + 1)
        a = aa + (2 * math.pi * n + ab - aa - w) * k          # 由托架端繞到臂端；臂往上轉時兩端相對轉動
        y = y2 + (y0 - y2) * k
        pts = np.c_[sx + R * np.cos(a), y, sz + R * np.sin(a)]
        return g.sweep(np.vstack([pts[0] + (0, .16, 0), pts, pts[-1] - (0, .16, 0)]), g.circle(0, 0, d / 2, 10))
    at = np.array((sx, y2, sz))
    sp = A.add("TR_SlugSpring", coil(0.0), at, parent=br, bevel=0)
    m = coil(-top)
    A.shape(sp, "twist", g.Mesh(m.v - at, m.f, m.m))
    A.drive(sp, "key:twist", "cam", lambda t: arm_turn(t) / top, kn)
    A.cut(br, yc(sx + R * math.cos(aa), sz + R * math.sin(aa), y2, y2 + .24, d / 2 + .004, n=14))
    A.cut(ar, yc(sx + R * math.cos(ab), sz + R * math.sin(ab), y0 - .24, y0, d / 2 + .008, n=14))


# ── 鉛條 ─────────────────────────────────────────────────────
T_FREE = EJ.off()                                   # 推出片停在前端，鉛條離開修刀
SPEED = 360.0 / 9.47
GRAV = 386.1
Y_BASE = YF + P.MOLD_T                              # 鑄模前進時鉛條底的 Y（字面另外凸出模面 .043）


def slug_pose(c):
    """回傳 (dy, dz, rx, ry, dx)：以鉛條底部下緣（Y_BASE＋後退量, ZE）為原點，從推出位（模滑座在後）算起。

    推出片停住後：重心已在滑道斜面上方，鉛條繞下緣往前倒到斜面（SLOPE），站著滑下；前緣碰到盤的擋條後往後倒 90°，
    以底面躺在盤上、字面朝上，再滑到擋條為止。
    """
    if c <= T_FREE:
        push = max(0.0, slide(c) - (Y_HOME - Y_BASE)) if c > EJ.ON else 0.0
        return -K.POT.s(c) - push, 0.0, 0.0, 0.0, 0.0
    d = (c - T_FREE) / SPEED
    y0 = Y_END - (Y_BASE + REST)                    # 離開時的位移
    t1, t3 = .11, .13                               # 前倒、後倒的時間（秒）
    a = GRAV * (SS - .25 * CS)                      # 沿坡加速度（摩擦係數 .25 C；坡度 22° 時要小於 .40 才滑得動）
    L1 = (Y_END - Y_GAL) / CS + GL - P.SLUG_H - .012         # 站著滑到前緣碰擋條的坡長
    L2 = P.SLUG_H + .0124                                    # 躺下後再滑到擋條（停在離擋條約 .03 mm）
    rest = 0.0                                               # 躺平後貼盤的下沉量：站著滑下時不加
    t2, t4 = math.sqrt(2 * L1 / a), math.sqrt(2 * L2 / a)
    rx = SLOPE * min(1.0, d / t1) ** 2
    q = 0.0
    d -= t1
    if d > 0:
        q = L1 * min(1.0, d / t2) ** 2
        d -= t2
        if d > 0:
            rx = SLOPE - 90 * min(1.0, d / t3) ** 2
            rest = .0026 * max(0.0, min(1.0, d / t3) - .9) * 10
            d -= t3
            if d > 0:
                q = L1 + L2 * min(1.0, d / t4) ** 2
    # 滑道段沿 X 水平的斜面走；進盤後沿盤面的 −y 方向走（盤往左下傾，路徑略偏右）
    q0 = (Y_END - Y_GAL) / CS
    y = -min(q, q0) * CS
    yy = Y_END + y
    ry = -TILT * K.cyc(min(1.0, max(0.0, (Y_GAL + 1.6 - yy) / 1.2)))
    v = np.array((0.0, y0 + y, -min(q, q0) * SS)) + RG @ np.array((0, -max(0.0, q - q0), .0012 - rest))
    if q < q0:
        v[2] += P.SLUG_T / 2 * math.sin(math.radians(-ry))
    return v[1], v[2], rx, ry, v[0]


def _slug(A):
    c = (P.DISK_X, YF + REST, P.DISK_Z)
    m = M.slug_mesh().move(0, REST, 0).rot("y", 90, (P.DISK_X, 0, P.DISK_Z))        # 鑄造位 → 推出位（模滑座在後）
    kd = sorted(set(K.knots("mold_disk", step=1.0)) | {147.9, 148.0})
    e = A.empty("TR_SlugDisk", c, group=A.items["TR_Galley"].group)
    A.drive(e, "ry", "cam", lambda t: -(K.mold_angle(t) - 360.0), kd)
    kn = sorted(set(K.knots("mold_slide", step=1.0)) | set(KE) | set((T_FREE + np.arange(0, 1.4, .005) * SPEED).clip(0, 360)) | {360.0})
    o = (XC, Y_BASE + REST, ZE)
    e2 = A.empty("TR_SlugPath", o, parent=e)
    for i, ch in ((0, "y"), (1, "z"), (4, "x")):
        A.drive(e2, ch, "cam", lambda t, i=i: slug_pose(t)[i], kn)
    A.drive(e2, "ry", "cam", lambda t: slug_pose(t)[3], kn)
    s = A.add("TR_Slug", m, o, parent=e2, bevel=0)
    A.drive(s, "rx", "cam", lambda t: slug_pose(t)[2], kn)
    A.turn(s, (1, 0, 0))
    A.drive(s, "hide", "cam", lambda t: min(1.0, max(0.0, (148.0 - t) / .01)), [0, 147.99, 148.0, 360])      # 用斜線不用階梯：階梯的數值斜率會讓驅動曲線外插出錯
    for b in ("TR_BladeWide", "TR_Blade"):
        A.touch(b, "TR_Slug", "推出片推鉛條底", .05)
    A.touch("MG_Matrix", "TR_Slug", "字面鑄在字模凹字內，兩者表面相同", .10)
    for b in ("CA_MoldBody", "CA_MoldCap", "CA_MoldLinerL", "CA_MoldLinerR"):
        A.touch(b, "TR_Slug", "鉛條在鑄模槽內凝固、推出時滑過槽壁", .10)


def build(A):
    lev = _lever(A)
    sl = _slide(A, lev)
    _blades(A, sl)
    _controller(A)
    _knives(A)
    _wiper(A)
    _back(A)
    _galley(A)
    _slug_lever(A)
    _slug(A)
    # 整機拆解時成組拿下（WT 原廠拆機表第三部分、LMP p.388 第 40–42 步）：
    # 鉛條盤先沿盤面法向抬離前鉤與定位銷再往前拿；推鉛條桿與連桿一起往前退；刀擦滑桿穿在右側上下導條的軸承裡，滑座吊走後連導條往前拿，
    # 刀擦片與直桿還夾在刀座後面，抽掉開口銷就留在原處，等夾口架那一組
    A.unit("鉛條盤", ["TR_Galley"], [tuple(.45 * RG[:, 2]), (0, -1, 0)])
    A.unit("推鉛條桿與連桿", ["TR_SlugLever", "TR_SlugLink"], [(0, -1, 0)])
    A.unit("刀擦滑桿與右導條", ["TR_WiperRod", "TR_WiperRodSpring", "DL_FEGibUpperR", "DL_FEGibLowerR"], [(0, -1, 0)], keep=["TR_WiperBar"])
