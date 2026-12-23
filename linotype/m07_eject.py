"""07 推出與修整：推出桿、連桿、滑座、推出片、修刀、背刀、鉛條滑道與收集盤、鉛條的全程動作。

外形依 LMP Figs. 1-14、2-14、1-15、2-15、3-16、4-16、16-12，C52 印刷 p.27、50–79；尺寸與取捨見 docs/modules/07.md。

座標基準：推出片窄道與修刀掛在模盤（P.X_EJ、P.DISK_Z）與鑄模正面（P.Y_FACE）；推出桿掛在 P.FE_SHAFT 與 kin.EJ；
滑道與收集盤由鉛條離開修刀的位置往下推算。正常位置＝cam 0：推出片在後、鉛條隱藏在鑄模內。
"""
import math

import numpy as np

from . import geom as g
from . import kin as K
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
SLOPE, TILT = 31.0, 4.5             # 收集盤往前傾、往左下傾
TS, CS = math.tan(math.radians(SLOPE)), math.cos(math.radians(SLOPE))
SS = math.sin(math.radians(SLOPE))
XC = (X0 + XT) / 2
TAIL = (.36, .47, .14)              # pawl 尾端：樞軸前方、上方、半徑；推到底時離泵下軸（P.PUMP_PIVOT，半徑 .50）.06


ej_lever = EJ.lever                 # 推出桿轉角（度）


def slide(t):
    return EJ.slide_of(ej_lever(t))


KE = sorted(set(K.knots("ejector", step=.5)) | set(np.arange(283, 306, .25)) | {EJ.off(), EJ.home()} | set(np.arange(333, 345, .25)))


def ex(poly, a, b, holes=(), **kw):
    return g.ex("x", poly, a, b, holes, **kw)


# ── 推出桿、pawl、回位片、連桿 ───────────────────────────────
def _lever(A):
    (py, pz), (ny, nz), (qy, qz), (sy, sz) = EJ.PIVOT, EJ.NOSE0, EJ.PIN0, EJ.SHOE0
    x0, x1 = -.88, -.47                             # 凸塊（X ≤ −.925）掃過的半徑內只用這一段厚度
    piv = (ny + 1.0, nz + 1.05)                     # pawl 樞軸
    up = (qy + .55, qz + 5.2)                       # 上端手柄
    body = ex(g.thick([(py, pz), (py - .55, pz + 6.5), (sy + .75, sz), (qy, qz - 3.0), (qy, qz)], [1.9, 1.5, 1.35, 1.25, 1.15], 3), x0, x1)
    arm = ex(g.thick([(qy, qz), (qy - 1.1, qz + 3.6), (piv[0] + 2.0, piv[1] + .55), piv], [1.15, 1.10, .95, .80], 3), x0, x1)
    s = [body, arm, g.cyl((-1.55, py, pz), (-.18, py, pz), 1.06, 48), ex(g.hull_circles([(qy, qz, .62)]), x0, x1),
         ex(g.hull_circles([(*piv, .45), (piv[0] + .8, piv[1] + .25, .45)]), x0, x1),
         ex(g.thick([(qy, qz + .3), (qy + .35, qz + 2.4), up], [.8, .55, .45]), x0 + .05, x1 - .05),
         g.cyl(((x0 + x1) / 2, *up), ((x0 + x1) / 2, up[0] + .12, up[1] + 1.6), .24, 24, ch=.08),
         g.cyl((x0, qy, qz), (.262, qy, qz), .3125, 28),
         g.box(-1.36, -.52, piv[0] + .66, piv[0] + .94, piv[1] + .24, piv[1] + .74),        # 調整螺絲的耳
         ex(g.hull_circles([(sy, sz + .05, .44), (sy + .7, sz - .2, .62)]), x0, x1),
         g.cyl((x0, sy + .42, sz), (-.06, sy + .42, sz), .30, 28)]
    lev = A.add("TR_EjectorLever", g.cut(g.union(*s), g.hole((-2, py, pz), (1, py, pz), P.SHAFT_D["fe"] / 2 + .003, 48)),
                (-.7, py, pz), parent="FR_Base", bevel=.04, mat="CastIronPaint")     # 空套在會轉的第一升降軸上
    A.drive(lev, "rx", "cam", ej_lever, KE)
    A.turn(lev, (1, 0, 0))
    A.oil(lev, (-1.20, py, pz + 1.06), (0, 0, 1), depth=.45)            # 轂的油孔（A-901，C52 p.51）
    # pawl：圓頭在下，樞軸在凸塊尖端半徑之外，彈簧把它拉在止擋上
    neck = ((ny + piv[0]) / 2 - .07, (nz + piv[1]) / 2 + .05)           # 頸部：一側讓出凸塊尖角，另一側在推到底時離泵下軸中心 ≥ .529
    pw = g.cut(g.union(ex(g.circle(*piv, .36, 36), -1.32, x0 - .004), ex(g.circle(ny, nz, EJ.NOSE_R, 36), -1.32, x0 - .004),
                       ex(g.thick([piv, neck, (ny, nz)], [.68, .32, .40], 3), -1.32, x0 - .004), ex(g.hull_circles([(*piv, .30), (piv[0] - TAIL[0], piv[1] + TAIL[1], TAIL[2])]), -1.32, x0 - .004)),
               g.hole((-2, *piv), (0, *piv), .2515, 28))
    pw = A.add("TR_EjectorPawl", pw, (-1.1, *piv), parent=lev, bevel=0)
    # 樞軸螺絲（BB-109）由左側穿過 pawl 與桿，右側鎖螺帽（C-299 1/2-12×7/8）；彈簧與調整螺絲都在外面，拆下螺絲 pawl 就能拿出來
    ps = g.cut(g.turned((-1.465, *piv), (1, 0, 0), [(0, .30), (.02, .34), (.141, .34), (.141, .25), (.99, .25), (.995, .245), (1.45, .245), (1.48, .22)], 32), g.box(-2, -1.41, piv[0] - .03, piv[0] + .03, piv[1] - 1, piv[1] + 1))
    A.cut(lev, g.hole((x0 - .1, *piv), (x1 + .1, *piv), .252, 28))
    ps = A.add("TR_EjectorPawlScrew", ps, (-1.324, *piv), parent=lev, bevel=0, kind="screw", axis=(-1, 0, 0))
    # 推到底時泵下軸的中心在樞軸正前方 .979：螺帽用平邊朝向它，間隙最大
    w = math.radians(5.715)
    v = np.subtract(P.PUMP_PIVOT, (py, pz))
    v = np.array((v[0] * math.cos(w) + v[1] * math.sin(w), v[1] * math.cos(w) - v[0] * math.sin(w))) + (py, pz) - piv
    nut(A, "TR_EjectorPawlNut", .5, (x1 + .001, *piv), (1, 0, 0), .4375, .875, ps, flat=(0, *v))
    # 調整螺絲（B-236＋B-237）：鎖在桿的耳上，前端頂住 pawl 尾端，決定 pawl 的位置
    zt, xt = piv[1] + TAIL[1], -1.14
    yt = piv[0] - TAIL[0] + TAIL[2] + .0008
    A.cut(pw, g.box(-2, 0, yt - .0008, yt + .5, piv[1] + .325, piv[1] + 1))        # 尾端背面銑平，讓螺絲頂著平面
    adj = A.screw("TR_EjectorPawlAdjust", .25, 1.25, (xt, yt + 1.25, zt), (0, -1, 0), "set", into=lev, parent=lev)
    A.route(adj, [(0, -.55, 0), (0, 0, 1)])           # 後面是桿身：pawl 拿走後往前旋出耳座，再往上
    nut(A, "TR_EjectorPawlAdjustNut", .25, (xt, piv[0] + .659, zt), (0, -1, 0), .25, .50, adj, flat=(1, 0, 0))
    A.touch("TR_EjectorPawl", "DR_EjectorCam", "推出凸輪推 pawl 圓頭", .05)
    a, b = (piv[0] + 1.7, piv[1] + .80), (piv[0] - TAIL[0], piv[1] + TAIL[1])
    xs = -1.62                                      # 彈簧在 pawl 左側；鉤平面含 X，掛銷垂直於彈簧、從第一圈離得遠的一側伸入
    u = np.array((b[0] - a[0], b[1] - a[1]))
    u /= np.linalg.norm(u)
    n = np.array((-u[1], u[0]))
    # 兩支掛銷都由下方伸進鉤裡，彈簧往上就能脫開；線徑 .031、外徑 1/4（C52 p.163）
    up_ = n if n[1] < 0 else -n
    for q, it, xa, s in ((np.array(a), lev, x0 + .05, 1), (np.array(b), pw, -1.0, -1)):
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
                g.cyl((.27, ys, z), (X0 - .1, ys, z), .38, 32), g.box(X0 + .115, X0 + .165, Y_HOME + 10.05, ys - 3.4, ZE - .10, ZE + 5.05))
    s = g.cut(s, g.box(X0, X0 + .3, Y_HOME + 10.14, Y_HOME + 10.26, ZE - .02, ZE + 4.99))        # 連接片尾端卡進的長縫
    sl = A.add("TR_EjectorSlide", s, (0, ys, z), parent="FR_Column", bevel=.02)
    A.drive(sl, "y", "cam", lambda t: -slide(t), KE)
    # 連桿：中段隆起跨過主凸輪軸
    ya, za = P.CAM_AXIS
    mid = (ya, max(za + P.CAM_SHAFT_D / 2 + .62, z + (qz - z) * (ya - ys) / (qy - ys)))
    lk = ex(g.thick([(qy, qz), (ya + 2.4, mid[1] + .12), (ya, mid[1] + .22), (ya - 2.8, mid[1] - .12), (ys, z)], [.80, .72, .72, .72, .70], 3), -.34, .20)
    lk = g.cut(g.union(lk, ex(g.circle(qy, qz, .60, 40), -.38, .19)), g.box(.19, 1, ya + 2.6, qy + 2, qz - 2, qz + 2))          # 右面讓出鎖鉤的厚度：再過去是凸輪 10 的凸耳（X .29）
    lk = g.union(lk, ex(g.circle(ys, z, .50, 40), -.38, .23))
    # 後端是開口朝下的鉤，掛在推出桿的銷上（C52 p.50 BB-384；EP31 p.12「hooking on Ejector Lever」）：扳開鎖鉤就能往上提起
    lk = A.add("TR_EjectorLink", g.cut(lk, g.hole((-1, qy, qz), (1, qy, qz), .3145, 32), g.box(-1, 1, qy - .3145, qy + .3145, qz - 1, qz), g.hole((-1, ys, z), (1, ys, z), .254, 32), g.box(-1, 1, ys - .254, ys + .254, z - 1, z)),
               (0, qy, qz), parent=lev, bevel=.02)        # 前端也開口朝下，連桿才能直直提起：原機是滑座的缺口朝後、連桿斜著插入（C52 p.52 F-2606），開口方向是簡化
    A.aim(lk, sl, (0, ys, z), {"cam": KE})
    A.route(sl, [(.045, 0, 0), (0, .35, 0), (-1, 0, 0)])              # 先往右讓長縫脫開連接片尾端
    _latch(A, lk, np.array((qy, qz)), np.array((ya + 2.4, mid[1] + .12)))
    return sl


def _latch(A, lk, q, p):
    """連桿鎖鉤 BB-385（C52 p.50–51）：鋼片貼在連桿右面，以銷 D-331 為軸，下顎由下面兜住推出桿的銷；頂上的彈簧 D-994 把上臂往前拉，下顎就往上貼緊。"""
    u = (p - q) / np.linalg.norm(p - q)             # 沿連桿往前
    n = np.array((u[1], -u[0]))                     # 連桿頂面的法向（朝上）
    n = n if n[1] > 0 else -n
    top = lambda s: q + u * s + n * (.40 - .04 * s / np.linalg.norm(p - q))
    xa, xb, xs = .195, .258, .02                  # 鋼片的左右面；彈簧的 X
    pv, lug = q + u * 1.0 - n * .10, top(1.0) + n * .155
    # 彈簧 D-994（外徑 1/4、線徑 .032、圈長 1 7/8，C52 p.163）：後鉤套上臂的掛柱，前鉤套螺絲 G-119 的頸，先旋下螺絲，彈簧才往上拿得走
    sb = top(1.0) + u * 2.24
    sb = np.array((sb[0], p[1] + .355 + (p[0] - sb[0]) / 2.4 * .10))        # 連桿中段頂面（往前微升）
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
    xw = P.COL["x0"] + .85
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
        b = A.add("TR_BladeWide" if i == 0 else "TR_Blade", narrow if i else g.box(0, BT, 0, yb - Y_HOME, 0, h), (X0, Y_HOME, z), parent=sl if sel else "TR_BladeController", bevel=0, local=True)
        R = g.rotm("z", -2.5) if sel else None           # 選到的片：連接片尾端撥出，卡進滑座的長縫
        A.add("TR_BladeLink", lk, (X0 + BT + .0005 + (.006 if sel else 0), yh, z + h / 2), R, parent=b, bevel=0, local=True)
        A.unit(f"推出片 {i + 1}", [b], [(0, 7.0, 0), (-.36, 0, 0), (0, 0, 1)])          # 連桿、滑座拿走後，由後面抽離導座
        z += (4 if i == 0 else 2) * EM
    # 選擇器 F-2111：擋住沒選到的連接片尾端的直桿；臂穿過模滑座與立柱左壁的窗（m11：Y −9.7…−4.7、Z 27.15…29.8），在壁內往下折，掛在圓桿 F-1298 上
    y0, y1 = yb - 1.25, yb - .72
    c = g.union(g.box(X0 + .20, X0 + .40, y0, y1, ZE - .12, ZE + 5.0), g.box(X0 + .3, xw + .34, y0 + .05, y1 - .05, P.DISK_Z - .7, P.DISK_Z + .7),
                g.box(xw + .05, xw + .34, y0 + .05, y1 - .05, 26.79, P.DISK_Z))
    A.add("TR_BladeController", c, (X0 + .3, y0, P.DISK_Z), parent="FR_Column", bevel=.02)
    A.route("TR_BladeController", [(0, 0, .43), (-2.75, 0, 0), (0, 0, 1)])        # 圓桿抽掉後，提高讓下折段過窗的下緣，再往左、往上


def _controller(A):
    """選片手柄（C52 p.54–55；LMP p.215、Fig. 2-14 左下）：前端手柄鎖在扇形齒板，後端叉口托著升降桿的滾輪，
    升降桿上端的圓桿穿過選擇器。整組停在目前行長的位置。"""
    col, wall = "FR_Column", P.COL["x0"]
    xa, xb = 1.80, 2.10                             # 桿的厚度範圍：立柱左外側、起停連接桿（Z ≥ 22.41）下方
    pv = (-11.6, 21.62)                             # 柱銷（Y, Z）
    ro = (-4.85, 21.92)                             # 升降桿滾輪
    ft = (-16.3, 19.75)                             # 手柄接頭
    # 托架：鎖在立柱左壁的銑平面，往前伸出承扇形齒板的臂
    A.cut(col, g.box(1.6, wall - .010, pv[0] - .75, pv[0] + 1.30, 20.15, 22.40))
    a0 = math.atan2(ft[1] - pv[1], ft[0] - pv[0])
    r1, dr = 4.55, .10
    da = .155 / r1
    pt = lambda r, a: (pv[0] + r * math.cos(a), pv[1] + r * math.sin(a))
    x0, x1 = xb + .03, wall - .012
    br = g.union(ex(g.hull_circles([(*pv, .40), (pv[0] + .02, 20.70, .42), (pv[0] + .78, 20.70, .42)]), x0, x1), ex(g.thick([pv, pt(2.0, a0 + .16), pt(r1 - .62, a0)], [.75, .55, .60], 1), x0, x1))
    br = A.add("TR_ControllerBracket", br, (x0, *pv), parent=col, bevel=.015)
    for y in (pv[0] + .02, pv[0] + .78):                # D-131 3/8-16×1 1/8，墊圈 G-3999；前面有起停托架的螺絲尾端，所以偏後
        washer(A, "TR_ControllerBracketWasher", .375, (x0 - .001, y, 20.70), (-1, 0, 0), .6875, .035, br)
        A.screw("TR_ControllerBracketScrew", .375, 1.125, (x0 - .037, y, 20.70), (1, 0, 0), "fil", through=[br], into=col, parent=br)
    tooth = []                                      # 齒頂平、齒底平的梯形齒；手柄現在卡在正中的齒槽
    for k in range(-10, 11):
        a = a0 + k * da
        tooth += [pt(r1, a - .5 * da + .003), pt(r1 - dr, a - .004), pt(r1 - dr, a + .004), pt(r1, a + .5 * da - .003)]
    sg = tooth + [pt(r1 - .85, a0 + q * da) for q in np.linspace(10.5, -10.5, 12)]
    sg = ex(g.ccw(sg), x0 - .20, x0 - .002)
    sg = A.add("TR_ControllerSegment", sg, (x0 - .1, *pt(r1 - .4, a0)), parent=br, bevel=0)
    for q in (-.045, .045):                             # A-130 1/4-24×1/2，無頭：不突出齒板，手柄才掃得過去
        A.screw("TR_ControllerSegmentScrew", .25, .50, (x0 - .195, *pt(r1 - .56, a0 + q)), (1, 0, 0), "set", through=[], into=br, parent=br)
        A.cut(sg, g.hole((x0 - 1, *pt(r1 - .56, a0 + q)), (x0 + .01, *pt(r1 - .56, a0 + q)), .127, 20))
    # 桿：後段水平、中間往下折、前端接手柄；厚度讓在齒板左側
    xs = x0 - .205
    fk = (ro[0] - .55, ro[1] - .01)
    # 下折近乎垂直、緊接在樞軸前方（C52 p.54 F-4679 單件圖）；起停手柄推到「停」時，連桿 E-149 的後端到 Y −12.65，下折要在它後面
    yd = pv[0] - .76
    s = [ex(g.thick([fk, (-9.6, 21.86), pv, (yd, pv[1] - .06), (yd, pv[1] - 1.55), ft], [.40, .42, .62, .50, .46, .38], .35), xa - .14, xs),
         ex(g.hull_circles([(*pv, .42)]), xa - .16, x0 - .004), ex(g.rrect(fk[0] - .15, ro[1] - .32, ro[0] + .22, ro[1] + .32, .10), xa - .14, xs),
         ex(g.hull_circles([(*ft, .30)]), xa - .20, xs), ex(g.thick([ft, (ft[0] - 1.2, ft[1] - .05), (ft[0] - 3.3, ft[1] + .15)], [.42, .40, .30], .5), xa - .10, xs - .04),
         ex(g.hull_circles([(ft[0] - 3.3, ft[1] + .15, .20)]), xa - .16, xs)]
    q = [(r1 + .30, -.50), (r1 + .02, -.50), (r1 + .02, -.30), (r1 - dr + .012, 0.0), (r1 + .02, .30), (r1 + .02, .50), (r1 + .30, .50)]
    s.append(ex(g.ccw([pt(r, a0 + k * da) for r, k in q]), xs - .05, x0 - .02))          # 掣子：尖端落在齒槽
    lev = g.cut(g.union(*s), g.hole((0, *pv), (4, *pv), .1885, 28), g.box(1, 3, ro[0] - .1885, ro[0] + 1, ro[1] - .1885, ro[1] + .1885))
    A.add("TR_ControllerLever", lev, (xa, *pv), parent=br, bevel=.01, handle=1)
    A.pin("TR_ControllerStud", .375, (xa - .18, *pv), (xa - .18 + 1.4375, *pv), through=[br, col], parent=col, fit=.0005)
    # 升降桿與導座：在立柱左壁內側，滾輪穿過壁上的長槽
    xi, xm = wall + .83, wall + .83 + .19            # 座面比選擇器的座面（m11）再深 .02，避免共面
    A.cut(col, g.box(xi, xi + .75, ro[0] - .50, ro[0] + .74, 21.0, 28.2), g.ex("x", g.rrect(ro[0] - .22, 21.05, ro[0] + .22, 23.6, .2), 2.0, xi + .1))
    gd = g.cut(g.box(xi + .002, xi + .62, ro[0] - .46, ro[0] + .70, 22.6, 26.2), g.box(xi - .1, xi + .375, ro[0] - .2515, ro[0] + .2515, 20, 30),
               *[g.ex("x", g.rrect(ro[0] - .10, a, ro[0] + .10, a + 1.2, .09), xi, xi + 1) for a in (22.95, 24.55)])
    gd = A.add("TR_ControllerLiftGuide", gd, (xi, ro[0], 22.6), parent=col, bevel=.01)
    for z in (23.0, 25.8):                              # F-64 1/4-24×23/32
        A.screw("TR_ControllerGuideScrew", .25, .71875, (xi + .32, ro[0] + .475, z), (-1, 0, 0), "fil", through=[gd], into=col, parent=gd, spot=.5)
    zr = 27.0
    lf = g.union(g.box(xi + .012, xi + .368, ro[0] - .25, ro[0] + .25, 21.62, zr), g.cyl((xm, ro[0] - .25, zr), (xm, ro[0] + .25, zr), .178, 28))
    lf = A.add("TR_ControllerLift", g.cut(lf, g.hole((xm, -8, zr), (xm, 0, zr), .1010, 24), g.hole((1, *ro), (4, *ro), .1255, 24)), (xi + .1, *ro), parent=col, bevel=0)
    A.add("TR_ControllerRoll", g.turned((xa - .20, *ro), (1, 0, 0), [(0, .25), (.05, .27), (.055, .1875), (.52, .1875), (.52, .125), (xi + .368 - xa + .20, .125)], 32), (xa, *ro), parent=lf, bevel=0)
    A.add("TR_ControllerRod", g.cyl((xm, -7.75, zr), (xm, -2.25, zr), .100, 24, ch=.02), (xm, ro[0], zr), parent=lf, bevel=0)
    A.cut("TR_BladeController", g.hole((xm, -8, zr), (xm, 0, zr), .1030, 24))
    A.cut(col, g.hole((xm, P.COL["y0"] - .5, zr), (xm, -8, zr), .125, 24))              # 圓桿往前抽的通道：擦過左前角的內圓角
    A.route("TR_ControllerRod", [(0, -1, 0)])
    A.route(gd, [(1.0, 0, 0), (0, 0, 2.3), (8.0, 0, 0), (0, -1, 0)])
    A.route(lf, [(1.0, 0, 0), (0, 0, 3.1), (8.0, 0, 0), (0, -1, 0)])
    A.route("TR_ControllerGuideScrew_001", [(1.6, 0, 0), (0, 0, 2.8), (7.4, 0, 0), (0, -1, 0)])         # 都由立柱右壁的大窗拿出去
    A.route("TR_ControllerGuideScrew_002", [(9, 0, 0), (0, -1, 0)])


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
    # 耳的後面、螺絲座面。右腿前面這一段是凹的（EP31 Fig. 5：E-53 的方頭陷在腿面後方），凹面到夾口架後面 YB 還有 .64 厚，螺絲孔周圍另加耳座到 .95
    ye0, ys = Y_KE + .55, -18.30
    ears = [(ZE + .27, ZE + 1.70), (ZE + 3.30, ZE + 4.73)]
    A.fuse(f, *[g.box(-.80, -.10, yb - .2, Y_KE + .05, z - .50, z + .50) for z in zl2])
    A.cut(f, g.box(-.90, 0, Y_KE - .001, -10, ZE - .2, ZE + 5.2), g.box(LEG_R[0] - .05, .85, -23, ys, 26.40, 31.15))
    kl = g.union(g.box(X0 - KW, X0, Y_KE, Y_KN, ZE - .75, ZE + 5.45), g.box(X0 - .37, X0 - .01, Y_KE, Y_KE + .10, zk0, zk1), *[g.box(-.72, X0 - .02, Y_KE, ye0, *q) for q in ears])
    kl = g.cut(kl, g.ex("z", [(X0 + .001, Y_KN + .001), (X0 - .06, Y_KN + .001), (X0 + .001, Y_KN - .10)], ZE - 1, ZE + 6))
    kl = A.add("TR_KnifeLeft", kl, (X0, Y_KE, ZE), parent=f, bevel=0)
    for z in zl2:                                       # E-53 3/8-16（目錄沒印長度，依圖與 E-1836 的比例取 1 5/8）；墊圈 D-107、G-3999
        washer(A, "TR_KnifeLeftWasher", .375, (xl, ys - .001, z), dn, .75, .125, f)
        washer(A, "TR_KnifeLockWasher", .375, (xl, ys - .127, z), dn, .6875, .035, f)
        it = A.screw("TR_KnifeLeftScrew", .375, 1.625, (xl, ys - .163, z), up, "sq", through=[f], into=kl, parent=kl, hd=.42, hh=.56)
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
    # 左刀調整螺絲 E-952 ×2：由刀座的上下凸台往左伸，頂住左刀立邊的兩端；螺帽 E-539
    for z in (ZE + 5.32, ZE - .60):                     # 上下都讓開刀擦片的行程
        y = Y_KE + .25
        A.add("TR_KnifeLeftAdjust", g.cut(g.turned((X0 + .001, y, z), (1, 0, 0), [(0, .11), (.02, .12), (1.80, .155), (1.84, .1875), (2.62, .1875), (2.62, .14), (2.86, .14)], 28), g.box(X0 + 2.76, X0 + 4, y - .02, y + .02, z - 1, z + 1)), (X0, y, z), parent=kb, bevel=0, kind="screw", axis=(1, 0, 0))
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
    # 旋鈕 E-2344：左端凸肩穿過刀座的孔，以兩支 I-883 銷帶動選擇盤；中心的桿 E-2348 由盤的左面穿過，右端用 E-2349 拉緊。緣套 F-7049（h49：X 6.64–7.34、直徑 3.09）
    kn = g.turned((DX1 + .002, *SEC), (1, 0, 0), [(0, .88), (.02, .90), (.474, .90), (.474, 1.15), (.848, 1.15), (.868, .82), (1.988, .82), (2.008, 1.417), (2.668, 1.417), (2.688, 1.39)], 64)
    kn = A.add("TR_KnifeKnob", g.cut(kn, g.hole((6.66, *SEC), (8, *SEC), .74, 48)), (6.7, *SEC), parent=disk, bevel=0, handle=1)      # 端面中央的大凹孔（LMP Figs. 1-15、2-15：約外徑的一半）
    co = A.add("TR_KnifeCollar", g.turned((6.661, *SEC), (1, 0, 0), [(0, .53), (.02, .55), (.12, .55), (.14, .45), (.36, .45), (.38, .55), (.48, .55), (.50, .53)], 40), (7.2, *SEC), parent=kn, bevel=0)
    rd = A.add("TR_KnifePusherRod", g.turned((3.858, *SEC), (1, 0, 0), [(0, .40), (.02, .42), (.10, .42), (.10, .30), (3.26, .30), (3.28, .28)], 40), (4, *SEC), parent=disk, bevel=0)
    for it in (disk, kn, co):
        A.cut(it, g.hole((3.5, *SEC), (8, *SEC), .3015, 40))
    A.screw("TR_KnifeKnobScrew", .375, .50, (7.162, *SEC), (-1, 0, 0), "fil", into=rd, parent=rd, hd=.84, hh=.16)      # E-2349 3/8-16×1/2
    for s in (-1, 1):                                   # I-883 3/16×1 1/8
        A.pin("TR_KnifeDrivePin", .1875, (4.0, SEC[0], SEC[1] + s * .62), (5.125, SEC[0], SEC[1] + s * .62), through=[disk, kn], parent=disk, fit=.0005)
    n = 60
    rim = g.ex("x", [(SEC[0] + r * math.cos(q), SEC[1] + r * math.sin(q)) for k in range(n) for r, q in ((1.545, 2 * math.pi * k / n), (1.515, 2 * math.pi * (k + .5) / n))], 6.665, 7.315)
    A.add("TR_KnifeKnobEdge", g.cut(rim, g.hole((6, *SEC), (8, *SEC), 1.4185, 64)), (7, *SEC), parent=kn, bevel=0)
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
Y_GAL = YF - 5.25                                   # 收集盤後緣
RG = g.rotm("y", -TILT) @ g.rotm("x", SLOPE)        # 盤面座標：x 沿盤長、−y 下坡、z 法向


def floor(y):
    return Z_FLOOR + (y - Y_END) * TS


OG = np.array((XC, Y_GAL, floor(Y_GAL)))
GL = 4.90                                          # 盤面到前緣擋條的長度


def _galley(A):
    f = "JU_ViseFrame"
    yb = YB + OFF[1] - .004
    x0, x1 = X0 - .20, XT + .30
    ye = Y_GAL + .09
    top = [(yb, floor(yb)), (ye, floor(ye))]
    fl = ex(g.ccw(top + [(y, z - .09) for y, z in top[::-1]]), x0, x1)
    zl = ZE - .92 + .002
    side = g.ccw([(y, z - .05) for y, z in top] + [(ye, floor(ye) + 1.35), (yb, floor(yb) + 1.75)])
    c = g.union(fl, ex(side, x0, x0 + .06), ex(side, x1 - .06, x1),
                ex([(yb - .05, zl), (yb - .05, floor(yb) - .04), (yb - .90, floor(yb - .90) - .04), (yb - .90, zl)], X0 - .05, XT + .15))
    c = g.cut(c, g.box(x1 - .10, x1 + .1, yb - .40, yb + .1, ZE + .36, ZE + 1.04))      # 右壁後緣的缺口：讓右刀滑座的下螺絲凸台
    A.add("TR_SlugChute", c, (x0, yb, zl), parent=f, bevel=0)
    xl, xr = -16.2, .43                             # 盤面座標的左右端
    t = .075
    m = g.union(g.box(xl, xr, -GL - t, 0, -t, 0), g.box(xl, xr, -GL - t, -GL, -t, .50), g.box(xl, xl + t, -GL, 0, -t, .75),
                g.box(xl, -.45, -t, 0, -t, .45))
    nt = RG.T @ (np.array((WR_X - .10, WR_Y + .45, OG[2])) - OG)
    m = g.cut(m, g.box(-.58, .46, -3.52, -2.92, -1, .3),         # 推鉛條桿穿過的缺口
              g.cyl((nt[0], nt[1], -1), (nt[0], nt[1], 2), .95, 48))      # 後緣的半圓缺口，刀擦滑桿由這裡通過（C52 p.76 E-2051 右上的缺口）
    gal = A.add("TR_Galley", m.xf(RG, OG), OG, RG, parent="TR_GalleyBracketL", bevel=.012)
    A.touch("TR_Slug", "TR_Galley", "鉛條落在收集盤", .05)
    A.touch("TR_Slug", "TR_SlugChute", "鉛條沿滑道下滑", .05)
    # 可調手指 E-861：開長孔的扁條沿坡面放，內緣立起當鉛條端的擋邊；以 D-1386 鎖在盤底
    fg = g.cut(g.union(g.box(-1.02, -.62, -4.7, -.12, .003, .055), g.box(-.68, -.62, -4.7, -.12, .003, .80)), g.ex("z", g.hull_circles([(-.86, -1.0, .085), (-.86, -2.6, .085)]), -1, .5))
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
    gs = g.cut(g.box(-6.3, -5.55, -GL - t - .12, -2.6, .003, .95), g.box(-7, -5.63, -9, 0, .09, 2), g.box(-7, -5, -GL - t - .002, -GL + .002, -1, .505))
    A.add("TR_GalleySlide", gs.xf(RG, OG), OG + RG @ np.array((-5.9, -3, 0)), RG, parent=gal, bevel=0)
    # 托架：鎖在夾口架兩腿前面，托住盤底
    under = g.box(-20, 5, -8, 3, -t, 6).xf(RG, OG)
    yf = -20.65 + OFF[1]
    for part, a, b in (("TR_GalleyBracketL", -8.85, -8.01), ("TR_GalleyBracketR", -.60, .68)):
        zt = lambda y: floor(y) + .1
        xm = -8.68 if a < -5 else .44
        ye = Y_GAL - (2.9 if a < -5 else 2.2)
        zq = (20.40 if a < -5 else 20.2) + OFF[2]       # 左托架的下緣在滑座下導條（D）之上
        s = [ex([(yf - .003, zq), (yf - .003, zt(yf)), (ye, zt(ye)), (ye, zt(ye) - 1.5 - (.6 if a < -5 else 0)), (Y_GAL, zq)],
                xm - .15, xm + .15), ex([(yf - .003, zq), (yf - .003, zt(yf) - .3), (yf - .35, zt(yf) - .3), (yf - .35, zq)], a, b)]
        if a < -5:                                      # 左托架沿左腿前面往上伸到 Z 29.8，圓頭、上寬下窄（EP31 Fig. 5 的 17）
            s += [g.ex("y", g.hull_circles([(-8.42, 29.35, .42), (-8.42, 27.35, .42)]), yf - .30, yf - .003), g.ex("y", g.thick([(-8.42, 27.4), (-8.49, 22.0)], [.80, .66], cap="flat"), yf - .30, yf - .003)]
        it = A.add(part, s, ((a + b) / 2, yf, 20.5 + OFF[2]), cast=dict(fillet=.15, round_=.05, voxel=.06), parent=f)
        # 左托架只切盤子佔到的範圍（盤後緣 Y −21.93 以前），貼著腿往上的長臂才不會斷開
        A.cut(it, g.cut(under, g.box(-30, 10, -21.90 + OFF[1], 5, 0, 60)) if a < -5 else under, g.box(a - 1, b + 1, yf - .003, yf + 2, 15, 30))
        xs = -8.32 if a < -5 else -.18                  # 上 A-38 1/4-24×3/4、下 E-662 5/16-24×1 1/4，由前面鎖進夾口架的腿
        for z in ((22.95, 29.20) if a < -5 else (22.95,)):
            A.screw("TR_GalleyBracketScrew", .25, .75, (xs, yf - (.33 if z < 25 else .28), z + OFF[2]), (0, 1, 0), "fil", through=[it], into=f, parent=it, spot=.5)
        A.screw("TR_GalleyBracketScrewLower", .3125, 1.25, (xs, yf - .33, (20.80 if a < -5 else 20.75) + OFF[2]), (0, 1, 0), "fil", through=[it], into=f, parent=it, spot=3.0 if a < -5 else .5)
    fp = OG + RG @ np.array((-.86, -1.8, 0))          # 手指螺絲的尖端穿出盤底
    A.cut("TR_GalleyBracketR", g.cyl(fp + RG[:, 2] * .2, fp - RG[:, 2] * .30, .15, 20))
    # 修下的鉛屑：薄而捲，落在盤上（同一網格擺兩個方向）
    arc = [(.62 * math.sin(a), .012 * a, .012 + .62 * (1 - math.cos(a))) for a in np.linspace(-.75, .75, 25)]
    fin = g.sweep(arc, g.rect(-.045, -.005, .045, .005), (0, 1, 0))
    fin = fin.move(0, 0, .0012 - fin.v[:, 2].min())
    for x, y, a in ((-3.1, -4.1, 25), (-2.2, -3.0, 110)):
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
    # 直臂是粗圓的鑄件，由軸轂往右上斜（EP31 Fig. 5 的 10、LINE49：下端是直徑約 1.6 吋的圓盤轂、中心約 Z 15.9；直臂寬約 1.1 吋、上端在 X 1.9、Z 20 附近）；橫臂由右托架的肋板下方往前
    bt, up = (vx, -21.80, vz), [(1.02, -21.90, 19.52), (1.30, -24.75, 20.12)]
    cone = lambda a, b, ra, rb: g.turned(a, np.subtract(b, a) / np.linalg.norm(np.subtract(b, a)), [(0, ra), (float(np.linalg.norm(np.subtract(b, a))), rb)], 36)
    lv = g.union(yc(vx, vz, yf - .10, yf + 1.25,.30, n=32, ch=.02), yc(vx, vz, -22.30, yf - .003, .80, n=48, ch=.06), g.ex("y", g.thick([(vx, vz), tuple(q)], [.80, .50]), -21.96, -21.60),
                 cone(bt, up[0], .55, .46), g.sphere(up[0], .46, 24), cone(up[0], up[1], .34, .23), g.sphere(up[1], .23, 20),g.rod([up[1], loc(.34, -3.30, -.42), loc(.34, -3.30, .55)], .10, .15, 16),
                 yc(*q, -22.52, -21.8, .125, n=20), g.box(.215, .295, -4.72, -3.18, .06, .62).xf(RG, OG))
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

    推出片停住後：重心已在滑道斜面上方，鉛條繞下緣往前倒到斜面（+31°），站著滑下；前緣碰到盤的擋條後往後倒 90°，
    以底面躺在盤上、字面朝上，再滑到擋條為止。
    """
    if c <= T_FREE:
        push = max(0.0, slide(c) - (Y_HOME - Y_BASE)) if c > EJ.ON else 0.0
        return -K.POT.s(c) - push, 0.0, 0.0, 0.0, 0.0
    d = (c - T_FREE) / SPEED
    y0 = Y_END - (Y_BASE + REST)                    # 離開時的位移
    t1, t3 = .11, .13                               # 前倒、後倒的時間（秒）
    a = GRAV * (SS - .30 * CS)                      # 沿坡加速度（摩擦係數 .30 C）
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
    kn = sorted(set(K.knots("mold_slide", step=1.0)) | set(KE) | set((T_FREE + np.arange(0, .9, .005) * SPEED).clip(0, 360)) | {360.0})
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
    # 鉛條盤夾在推鉛條桿與連桿後面，三件一起往前退；刀擦滑桿穿在右側上下導條的軸承裡，滑座吊走後連導條往前拿，
    # 刀擦片與直桿還夾在刀座後面，抽掉開口銷就留在原處，等夾口架那一組
    A.unit("鉛條盤與推鉛條桿", ["TR_Galley", "TR_SlugLever", "TR_SlugLink"], [(0, -1, 0)])
    A.unit("刀擦滑桿與右導條", ["TR_WiperRod", "TR_WiperRodSpring", "DL_FEGibUpperR", "DL_FEGibLowerR"], [(0, -1, 0)], keep=["TR_WiperBar"])
