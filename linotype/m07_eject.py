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
from .m05_justify import Front, OFF, YB, nut, washer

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
    s = g.cut(s, g.box(X0 - .10, X0 + .32, ys - 3.0, ys - .7, z - 1.5, z - .55),
              g.box(X0, X0 + .3, Y_HOME + 10.14, Y_HOME + 10.26, ZE - .02, ZE + 4.99))        # 連接片尾端卡進的長縫
    sl = A.add("TR_EjectorSlide", s, (0, ys, z), parent="FR_Column", bevel=.02)
    A.drive(sl, "y", "cam", lambda t: -slide(t), KE)
    # 連桿：中段隆起跨過主凸輪軸
    ya, za = P.CAM_AXIS
    mid = (ya, max(za + P.CAM_SHAFT_D / 2 + .62, z + (qz - z) * (ya - ys) / (qy - ys)))
    lk = ex(g.thick([(qy, qz), (ya + 2.4, mid[1] + .12), (ya, mid[1] + .22), (ya - 2.8, mid[1] - .12), (ys, z)], [.80, .72, .72, .72, .70], 3), -.34, .20)
    lk = g.union(lk, ex(g.circle(qy, qz, .60, 40), -.38, .23), ex(g.circle(ys, z, .50, 40), -.38, .23))
    lk = A.add("TR_EjectorLink", g.cut(lk, g.hole((-1, qy, qz), (1, qy, qz), .3145, 32), g.hole((-1, ys, z), (1, ys, z), .254, 32)), (0, qy, qz), parent=lev, bevel=.02)
    A.aim(lk, sl, (0, ys, z), {"cam": KE})
    return sl


def _blades(A, sl):
    n_sel = max(1, 1 + int((P.MEASURE / EM - 4 + 1e-6) // 2))       # 行長選到的片數（4 em 一片，其餘各 2 em）
    yb = Y_HOME + 10.15
    # 導座：由立柱左壁的窗伸出，夾住整疊推出片
    y0, y1 = Y_HOME + 4.75, Y_HOME + 6.75
    xw = P.COL["x0"] + .85
    gd = g.cut(g.union(g.box(X0 - .18, X0 + .40, y0, y1, ZE - .30, ZE + 5.25), g.box(X0 + .3, xw + .02, -9.42, y1 - .1, 27.27, 29.60),        # 穿過立柱左壁的窗（m11：Y −9.7…−4.7、Z 27.15…29.8）
                       g.box(xw + .002, xw + .40, y0 - .3, y1 + .3, P.DISK_Z - 2.9, P.DISK_Z + 2.7)),
               g.box(X0 - .0015, X0 + BT + .0015, y0 - 1, y1 + 1, ZE - .003, ZE + 4.995))
    gd = A.add("TR_BladeGuide", gd, (X0 + .3, (y0 + y1) / 2, P.DISK_Z), parent="FR_Column", bevel=.02)
    for y in (y0 - .13, y1 + .13):                      # D-978 10-32×3/4
        for q in (-2.65, 2.45):
            A.screw("TR_BladeGuideScrew", .19, .75, (xw + .40, y, P.DISK_Z + q), (-1, 0, 0), "fil", through=[gd], into="FR_Column", parent=gd)
    z, yh = ZE, yb - .62
    # 14 片連接片、13 片窄推出片各共用一個網格
    lk = g.union(g.box(0, .024, 0, .64, -.13, .13), g.box(0, .056, .64, .71, -.13, .13), g.cyl((0, 0, 0), (.024, 0, 0), .13, 20))
    narrow = g.box(0, BT, 0, yb - Y_HOME, 0, 2 * EM - .0006)
    for i in range(14):
        h = (4 if i == 0 else 2) * EM - .0006
        sel = i < n_sel
        b = A.add("TR_BladeWide" if i == 0 else "TR_Blade", narrow if i else g.box(0, BT, 0, yb - Y_HOME, 0, h), (X0, Y_HOME, z), parent=sl if sel else "TR_BladeGuide", bevel=0, local=True)
        R = g.rotm("z", -2.5) if sel else None           # 選到的片：連接片尾端撥出，卡進滑座的長縫
        A.add("TR_BladeLink", lk, (X0 + BT + .0005 + (.006 if sel else 0), yh, z + h / 2), R, parent=b, bevel=0, local=True)
        z += (4 if i == 0 else 2) * EM
    # 選擇器：固定在立柱窗內的直桿，擋住沒選到的連接片尾端
    y0, y1 = yb - 1.25, yb - .72
    c = g.union(g.box(X0 + .20, X0 + .40, y0, y1, ZE - .12, ZE + 5.2), g.box(X0 + .3, xw + .02, y0 + .05, y1 - .05, P.DISK_Z - .7, P.DISK_Z + .7),
                g.box(xw + .002, xw + .35, y0 - .3, y1 + .4, P.DISK_Z - 2.9, P.DISK_Z + 2.7))
    A.add("TR_BladeController", c, (X0 + .3, y0, P.DISK_Z), parent="FR_Column", bevel=.02)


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


# ── 修刀 ─────────────────────────────────────────────────────
Y_KN = YF - .035                    # 刀背（靠鑄模側）
Y_KE = YF - .63                     # 刀前緣


def _knives(A):
    f = "JU_ViseFrame"
    yb = YB + OFF[1] + .003                         # 修刀座前面貼夾口架後面
    z0, z1 = ZE - 2.10, P.Z_CAP - 2.60
    zl = ZE - .92                                   # 夾口架上加的下座頂面
    A.fuse(f, g.box(.55, 2.75, yb - 1.0, yb + .05, zl - 1.25, zl + .04))
    A.cut(f, g.box(.76, 4, yb - .003, yb + 1.5, zl - 2, zl + 9), g.box(.765, 4, yb - 2.0, yb + 1, zl, zl + 3),
          g.box(.765, 4, yb - 2.0, yb - .905, zl - 1.5, zl + .1))
    zk0, zk1 = ZE - .10, ZE + 5.10
    ch = YF - .67                                   # 鉛條通道兩側的槽底（前面）
    cr = YF - .76                                   # 右刀滑座的槽底
    # L 形刀（C52 p.62 單件圖 E-290、E-1530）：立邊帶刀口、腹板在前面平貼座面，螺絲由後面鎖入，頭都沉在鑄模面之前。
    # 左刀腹板往左伸出上下兩耳，中間的缺口讓開鎖定座 CA_StudBlockR，兩端讓開 CA_BankingBlock（m06）
    KW, WL, WR = .10, .10, .12                      # 立邊寬、左右腹板厚
    xl, zl2 = X0 - .48, (ZE + .95, ZE + 4.05)       # 左刀螺絲 E-53
    xr, zr2 = XT + .47, (ZE + .70, ZE + 4.76)       # 右刀螺絲 E-1836
    ears = lambda e: [(ZE + a - e, ZE + b + e) for a, b in ((.27, 1.70), (3.30, 4.73))]
    web = lambda e, y0, y1: g.union(g.box(X0 - .37 - e, X0 - (0 if e else .01), y0, y1, zk0 - e, zk1 + e), *[g.box(X0 - .87 - e, X0 - .02, y0, y1, *q) for q in ears(e)])
    b = g.union(g.box(X0 - .48, X0 + 1.95, yb, YF - .08, z0, z1), *[g.box(X0 - .87, X0 - .40, yb, YF - .20, *q) for q in ears(0)],
                *[g.cyl((xl, yb + .1, z), (xl, YF - 1.90, z), .28, 36) for z in zl2])           # 螺絲座凸台，伸進夾口架的凹孔
    b = g.cut(b, web(.004, Y_KE - .002, -10), *[g.box(-1, X0 - .40, Y_KE - .002, -10, *q) for q in ears(.01)],
              g.box(X0 - .002, XT + .09, ch, -10, zk0 - .003, zk1 + .003),
              g.box(XT + .08, XT + 1.66, cr, -10, zk0 - .003, zk1 + .003),                   # 右刀滑座的槽
              *[g.ex("y", g.hull_circles([(xr, z, .30), (xr + .49, z, .30)]), yb - 1, YF - .5) for z in zr2],     # 滑座螺絲凸台的窗：留到 45 點的行程
              g.box(X0 - .002, XT + .08, yb - 1, -10, ZE - .002, zk1 - .05),               # 鉛條通道
              g.box(XT + .20, XT + .75, yb - .1, -10, P.DISK_Z + .35, P.DISK_Z + 1.65),      # 滑座凸耳的窗
              g.box(X0 + .15, X0 + 1.50, ch, -10, zk1 + .25, zk1 + .80),                     # 彈簧槽
              g.box(XT + .86, XT + 1.66, cr, -10, zk1 - .1, zk1 + .80),
              ex(g.ccw([(Y_END, ZE + .3), (yb - 1, ZE + .3), (yb - 1, floor(yb - 1)), (Y_END, Z_FLOOR)]), X0 - .002, XT + .08))   # 滑道的起點
    kb = A.add("TR_KnifeBlock", b, (X0, yb, ZE), parent=f, bevel=.03, mat="CastIronPaint")
    for z in zl2:
        A.cut(f, g.cyl((xl, yb + .2, z), (xl, YF - 2.04, z), .31, 36))
    kl = g.union(g.box(X0 - KW, X0, Y_KE, Y_KN, zk0, zk1), web(0, Y_KE, Y_KE + WL))
    kl = g.cut(kl, g.ex("z", [(X0 + .001, Y_KN + .001), (X0 - .06, Y_KN + .001), (X0 + .001, Y_KN - .10)], ZE - 1, ZE + 6))
    kl = A.add("TR_KnifeLeft", kl, (X0, Y_KE, ZE), parent=kb, bevel=0)
    up = (0, 1, 0)
    for z in zl2:                                       # E-53 3/8-16（目錄沒印長度，依圖與 E-1836 的比例取 1 5/8）；墊圈 D-107、G-3999
        washer(A, "TR_KnifeLeftWasher", .375, (xl, Y_KE + WL + .001, z), up, .75, .125, kl)
        washer(A, "TR_KnifeLockWasher", .375, (xl, Y_KE + WL + .127, z), up, .6875, .035, kl)
        A.screw("TR_KnifeLeftScrew", .375, 1.625, (xl, Y_KE + WL + .163, z), (0, -1, 0), "fil", through=[kl], into=kb, parent=kl, hd=.50, hh=.28)
    # 右刀滑座：凸耳伸到前面，由扇形輪上的定位螺絲頂住，彈簧往右推
    xk = XT + .22
    lug0 = xk + .10
    ks = g.union(g.box(XT + .09, XT + 1.17, cr + .004, Y_KE - .001, zk0, zk1), g.box(XT + .915, XT + 1.17, cr + .004, YF - .30, zk0, zk1),
                 g.box(lug0 - .06, lug0 + .10, yb - .86, cr + .05, P.DISK_Z + .50, P.DISK_Z + 1.50),
                 g.box(XT + .92, XT + 1.17, cr + .004, YF - .09, zk1 - .1, zk1 + .74), *[g.cyl((xr, cr + .05, z), (xr, YF - 1.20, z), .28, 36) for z in zr2])
    ks = A.add("TR_KnifeSlide", ks, (xk, YF - .3, P.DISK_Z), parent=kb, bevel=.015)
    kr = g.union(g.box(XT, XT + KW, Y_KE, Y_KN, zk0, zk1), g.box(XT + .01, XT + .91, Y_KE, Y_KE + WR, zk0, zk1), g.box(XT + .83, XT + .91, Y_KE, Y_KE + .26, zk0, zk1))
    kr = g.cut(kr, g.ex("z", [(XT - .001, Y_KN + .001), (XT - .001, Y_KN - .10), (XT + .06, Y_KN + .001)], ZE - 1, ZE + 6))
    kr = A.add("TR_KnifeRight", kr, (XT, Y_KE, ZE), parent=ks, bevel=0)
    for z in zr2:                                       # E-1836 3/8-16×7/8；墊圈 G-1135、G-3999
        washer(A, "TR_KnifeRightWasher", .375, (xr, Y_KE + WR + .001, z), up, .625, .0625, kr)
        washer(A, "TR_KnifeLockWasher", .375, (xr, Y_KE + WR + .0645, z), up, .6875, .035, kr)
        A.screw("TR_KnifeRightScrew", .375, .875, (xr, Y_KE + WR + .1005, z), (0, -1, 0), "hex", through=[kr], into=ks, parent=kr, hd=.5625, hh=.20)
    sp = g.union(g.box(XT + .001, XT + .024, yb + .01, ch - .002, ZE + .05, zk1 - .10), g.box(XT + .001, XT + .088, ch - .020, ch - .001, ZE + .05, zk1 - .10))
    A.add("TR_KnifeSpringPlate", sp, (XT, ch, ZE), parent=ks, bevel=0)
    A.touch("TR_KnifeLeft", "TR_Slug", "左刀修平滑面", .02)
    A.touch("TR_KnifeRight", "TR_Slug", "右刀修肋面、定鉛條厚", .02)
    A.touch("TR_KnifeSpringPlate", "TR_Slug", "彈簧導板貼著鉛條", .05)
    A.spring("TR_KnifeSpring", kb, (X0 + .15, YF - .38, zk1 + .525), ks, (XT + .92, YF - .38, zk1 + .525), .375 - .051, .051, 7, {}, ends="closed")
    # 扇形輪：兩排各 10 支定位螺絲
    zs = P.DISK_Z + 1.0
    rt = .9875
    cx = lug0 + .10 + .001 + rt
    y1 = yb - .06
    sec = g.cut(g.turned((cx, y1, zs), (0, -1, 0), [(0, .30), (.02, .80), (.80, .80), (.80, .34), (1.05, .34)], 60), g.hole((cx, y1 + 1, zs), (cx, y1 - 2, zs), .1575, 24))
    sec = A.add("TR_KnifeSector", sec, (cx, y1, zs), parent=kb, bevel=0)
    A.fuse(kb, g.cyl((cx, yb + .17, zs), (cx, y1 - 1.35, zs), .155, 24))
    kn = g.cut(g.turned((cx, y1 - 1.055, zs), (0, -1, 0), [(0, .42), (.06, .50), (.50, .50), (.56, .44)], 40), g.hole((cx, y1, zs), (cx, y1 - 2, zs), .1575, 24))
    A.add("TR_KnifeKnob", kn, (cx, y1 - 1.055, zs), parent=sec, bevel=0, handle=1)
    sm = None
    for i in range(20):
        a = math.pi + i * math.pi / 10
        y = y1 - (.20 if i % 2 == 0 else .60)
        d = np.array((math.cos(a), 0, math.sin(a)))
        off = 0.0 if i == 0 else -.012 * (1 + (i * 7) % 9)      # 其他字級的螺絲旋入深度不同
        p = np.array((cx, y, zs)) + d * (rt + off)
        R = g.basis(d)
        sm = sm or g.cut(g.cyl((0, 0, -.4375), (0, 0, 0), .152, 20, ch=.02), g.box(-.2, .2, -.018, .018, -.06, .1))
        A.add("TR_KnifeSetScrew", sm, p, R, sec, local=True, bevel=0, kind="screw", idx=i + 1)
        A.cut(sec, g.hole(np.array((cx, y, zs)) + d * .42, np.array((cx, y, zs)) + d * 1.2, .155, 20))
    sc = g.cut(g.ex("y", g.circle(cx, zs, 1.02, 60), yb - .055, yb - .001), g.hole((cx, yb + 1, zs), (cx, yb - 1, zs), .157, 24), g.box(cx - 2, lug0 + .20, -40, 0, zs - 2, zs + 2))
    sc = A.add("TR_KnifeScale", sc, (cx, yb, zs), parent=kb, bevel=0)
    for s in (-1, 1):                                   # D-713 4-48×5/32
        q = math.radians(75 * s)                        # 座的右緣在 X0+1.95，螺絲要落在座上
        A.screw("TR_KnifeScaleScrew", .112, .15625, (cx + .925 * math.cos(q), yb - .055, zs + .925 * math.sin(q)), (0, 1, 0), "round", through=[sc], into=kb, parent=kb, hd=.16, hh=.04)
    # 修刀座兩支螺絲（E-974 1/2-12×2）：頭沉在座的背面，穿過下座鎖進夾口架
    for x in (1.00, 2.50):
        A.screw("TR_KnifeBlockScrew", .5, 2.0, (x, yb + .52, zl - .62), (0, -1, 0), "fil", through=[kb], into=f, parent=kb, hd=.72, hh=.30, spot=1.0)
    return kb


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
    m = g.cut(m, g.box(-.58, .46, -3.52, -2.92, -1, .3))         # 推鉛條桿穿過的缺口
    gal = A.add("TR_Galley", m.xf(RG, OG), OG, RG, parent="TR_GalleyBracketL", bevel=.012)
    A.touch("TR_Slug", "TR_Galley", "鉛條落在收集盤", .05)
    A.touch("TR_Slug", "TR_SlugChute", "鉛條沿滑道下滑", .05)
    A.add("TR_GalleyAdjuster", g.union(g.box(-1.02, -.62, -4.7, -.12, .003, .055), g.box(-.68, -.62, -4.7, -.12, .003, .80)).xf(RG, OG), OG, RG, parent=gal, bevel=0)
    gs = g.cut(g.box(-6.3, -5.55, -GL - t - .12, -2.6, .003, .95), g.box(-7, -5.63, -9, 0, .09, 2), g.box(-7, -5, -GL - t - .002, -GL + .002, -1, .505))
    A.add("TR_GalleySlide", gs.xf(RG, OG), OG + RG @ np.array((-5.9, -3, 0)), RG, parent=gal, bevel=0)
    # 托架：鎖在夾口架兩腿前面，托住盤底
    under = g.box(-20, 5, -8, 3, -t, 6).xf(RG, OG)
    yf = -20.65 + OFF[1]
    for part, a, b in (("TR_GalleyBracketL", -9.90, -8.72), ("TR_GalleyBracketR", -.60, .68)):
        zt = lambda y: floor(y) + .1
        xm = -9.68 if a < -5 else .44
        ye = Y_GAL - (2.9 if a < -5 else 2.2)
        s = [ex([(yf - .003, 20.2 + OFF[2]), (yf - .003, zt(yf)), (ye, zt(ye)), (ye, zt(ye) - 1.5 - (.6 if a < -5 else 0)), (Y_GAL, 20.2 + OFF[2])],
                xm - .15, xm + .15), ex([(yf - .003, 20.2 + OFF[2]), (yf - .003, zt(yf) - .3), (yf - .35, zt(yf) - .3), (yf - .35, 20.2 + OFF[2])], a, b)]
        it = A.add(part, s, ((a + b) / 2, yf, 20.5 + OFF[2]), cast=dict(fillet=.15, round_=.05, voxel=.06), parent=f)
        A.cut(it, under, g.box(a - 1, b + 1, yf - .003, yf + 2, 15, 30))
        xs = -9.13 if a < -5 else -.18                  # 上 A-38 1/4-24×3/4、下 E-662 5/16-24×1 1/4，由前面鎖進夾口架的腿
        A.screw("TR_GalleyBracketScrew", .25, .75, (xs, yf - .33, 22.95 + OFF[2]), (0, 1, 0), "fil", through=[it], into=f, parent=it, spot=.5)
        A.screw("TR_GalleyBracketScrewLower", .3125, 1.25, (xs, yf - .33, 20.75 + OFF[2]), (0, 1, 0), "fil", through=[it], into=f, parent=it, spot=.5)
    # 修下的鉛屑：薄而捲，落在盤上（同一網格擺兩個方向）
    arc = [(.62 * math.sin(a), .012 * a, .012 + .62 * (1 - math.cos(a))) for a in np.linspace(-.75, .75, 25)]
    fin = g.sweep(arc, g.rect(-.045, -.005, .045, .005), (0, 1, 0))
    fin = fin.move(0, 0, .0012 - fin.v[:, 2].min())
    for x, y, a in ((-3.1, -4.1, 25), (-2.2, -3.0, 110)):
        A.add("TR_SlugFin", fin, OG + RG @ np.array((x, y, 0)), RG @ g.rotm("z", a), parent=gal, bevel=0, local=True)


# ── 推鉛條機構（LMP p.229–230、Fig. 4-16；C52 p.78–79） ─────────────
# 第一升降滑座鑄後上升 → 滑座前面的凸輪片頂操作臂端的滑片往上、往左 → 軸 → 連桿臂 → 連桿往左拉 → 推鉛條桿把盤內鉛條往左送。
# 三支軸都平行世界 Y，在 X–Z 平面解四連桿。操作臂端有單向滑片 B-786，用它的圓頭（半徑 TIP_R）算接觸。
S_AX, V_AX = np.array((-9.30, 18.25)), np.array((-.33, 17.0))      # 操作臂軸、推鉛條桿短軸（X, Z）
ARM_L, CRANK, PIN_L, TIP_R = 3.75, 1.10, 2.10, .09
PHI0, TH_C, TH_L = math.radians(20), math.radians(84), math.radians(91)
polar = lambda r, a: r * np.array((math.cos(a), math.sin(a)))
LINK_L = float(np.linalg.norm(V_AX + polar(PIN_L, TH_L) - S_AX - polar(CRANK, TH_C)))
CAM_LINE = [(-4.66, 22.40), (-5.33, 22.40), (-5.50, 22.355), (-5.63, 22.23), (-5.69, 22.05), (-6.17, 18.40), (-5.50, 18.40), (-5.50, 20.75), (-5.15, 21.0), (-4.66, 21.0)]      # 凸輪片外形（cam 0 的世界 X, Z）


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
    # 凸輪片：貼在滑座前面，下半段垂在連桿旁
    sc = A.add("TR_SlugCam", g.ex("y", g.ccw(CAM_LINE), -21.57, -21.395), (-5.4, -21.395, 21.5), parent=sl, bevel=.008)
    for p in ((-4.93, 22.12), (-4.93, 21.33)):          # H-2290 1/4-24×5/8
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
                 g.ex("y", g.ccw([tuple(at_(*q)) for q in ((0, -.13), (0, .13), (-.74, .13), (-.74, -.13))]), s0, s1))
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
    A.cut(f, yc(vx, vz, yf - .5, yf - .001, .8, n=36), g.hole((vx, yf - 1, vz), (vx, yf + 1.30, vz), .3015, 32))
    ho, hv = math.cos(math.radians(15)), math.sin(math.radians(15))      # 軸轂的油孔（A-901，C52 p.11、79）：上方是夾口架的腿，開在外露的右側
    A.oil(f, (vx + .55 * ho, yf + .55, vz + .55 * hv), (ho, 0, hv), depth=.30)
    q = V_AX + polar(PIN_L, TH_L)
    loc = lambda *p: tuple(OG + RG @ np.array(p))
    up = [(vx - .02, -21.78, 19.42), (1.28, -24.75, 20.15)]        # 橫臂由右托架的肋板下方斜往右前
    lv = g.union(yc(vx, vz, yf - .002, yf + 1.25, .30, n=32, ch=.02), yc(vx, vz, -21.96, yf - .003, .48, n=36), g.ex("y", g.thick([(vx, vz), tuple(q), up[0][::2]], [.80, .56, .50]), -21.96, -21.60),
                 g.sphere(up[0], .25, 20), g.rod(up, .23, 0, 24), g.sphere(up[1], .23, 20), g.rod([up[1], loc(.34, -3.30, -.42), loc(.34, -3.30, .55)], .10, .15, 16),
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
    _back(A)
    _galley(A)
    _slug_lever(A)
    _slug(A)
