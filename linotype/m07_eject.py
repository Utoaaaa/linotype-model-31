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
from .m05_justify import Front, OFF, YB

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
         g.cyl((x0, qy, qz), (.262, qy, qz), .3125, 28), g.cyl((-1.36, *piv), (x0 + .01, *piv), .1875, 24),
         ex(g.hull_circles([(sy, sz + .05, .44), (sy + .7, sz - .2, .62)]), x0, x1),
         g.cyl((x0, sy + .42, sz), (-.06, sy + .42, sz), .30, 28)]
    lev = A.add("TR_EjectorLever", g.cut(g.union(*s), g.hole((-2, py, pz), (1, py, pz), P.SHAFT_D["fe"] / 2 + .003, 48)),
                (-.7, py, pz), parent="FR_Base", bevel=.04, mat="CastIronPaint")     # 空套在會轉的第一升降軸上
    A.drive(lev, "rx", "cam", ej_lever, KE)
    A.turn(lev, (1, 0, 0))
    # pawl：圓頭在下，樞軸在凸塊尖端半徑之外，彈簧把它拉在止擋上
    neck = ((ny + piv[0]) / 2 - .11, (nz + piv[1]) / 2 + .105)          # 頸部往上彎，讓出凸塊尖角
    pw = g.cut(g.union(ex(g.circle(*piv, .36, 36), -1.32, x0 - .004), ex(g.circle(ny, nz, EJ.NOSE_R, 36), -1.32, x0 - .004),
                       ex(g.thick([piv, neck, (ny, nz)], [.68, .42, .40], 3), -1.32, x0 - .004), ex(g.hull_circles([(*piv, .30), (piv[0] - .55, piv[1] + .45, .16)]), -1.32, x0 - .004)),
               g.hole((-2, *piv), (0, *piv), .1895, 24))
    pw = A.add("TR_EjectorPawl", pw, (-1.1, *piv), parent=lev, bevel=0)
    A.touch("TR_EjectorPawl", "DR_EjectorCam", "推出凸輪推 pawl 圓頭", .05)
    a, b = (piv[0] + 1.7, piv[1] + .80), (piv[0] - .55, piv[1] + .45)
    xs = -1.62                                      # 彈簧在 pawl 左側；鉤平面含 X，掛銷垂直於彈簧、從第一圈離得遠的一側伸入
    u = np.array((b[0] - a[0], b[1] - a[1]))
    u /= np.linalg.norm(u)
    n = np.array((-u[1], u[0]))
    for q, it, xa, s in ((np.array(a), lev, x0 + .05, 1), (np.array(b), pw, -1.0, -1)):
        c = q + u * s * .0635
        A.fuse(it, g.cyl((xs, *(c - n * s * .06)), (xs, *(c + n * s * .26)), .045, 14), g.cyl((xs - .05, *(c + n * s * .25)), (xa, *(c + n * s * .25)), .055, 14))
    A.spring("TR_EjectorPawlSpring", lev, (xs, *a), pw, (xs, *b), .215, .035, 40, {}, ends="hook")
    # 回位片：伸到凸輪 10 左側凸耳的道上
    sh = g.union(g.cyl((-.05, sy, sz), (.64, sy, sz), EJ.SHOE_R, 40), ex(g.hull_circles([(sy, sz, .30), (sy + .42, sz, .42)]), -.05, .64))
    sh = A.add("TR_EjectorShoe", sh, (.3, sy, sz), parent=lev, bevel=0)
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
    A.add("TR_BladeGuide", gd, (X0 + .3, (y0 + y1) / 2, P.DISK_Z), parent="FR_Column", bevel=.02)
    z = ZE
    for i in range(14):
        h = (4 if i == 0 else 2) * EM - .0006
        m = g.box(X0, X0 + BT, Y_HOME, yb, z, z + h)
        sel = i < n_sel
        b = A.add("TR_BladeWide" if i == 0 else "TR_Blade", m, (X0, Y_HOME, z), parent=sl if sel else "TR_BladeGuide", bevel=0)
        zc = z + h / 2
        yh = yb - .62
        lk = g.union(g.box(X0 + BT + .0005, X0 + BT + .0245, yh, yb + .02, zc - .13, zc + .13), g.box(X0 + BT + .0005, X0 + BT + .0565, yb + .02, yb + .09, zc - .13, zc + .13),
                     g.cyl((X0 + BT + .0005, yh, zc), (X0 + BT + .0245, yh, zc), .13, 20))
        R = g.rotm("z", -2.5) if sel else np.eye(3)      # 選到的片：連接片尾端撥出，卡進滑座的長縫
        o = np.array((X0 + BT + .0005, yh, zc))
        if sel:
            lk = lk.move(*(-o)).xf(R, o + np.array((.006, 0, 0)))
        A.add("TR_BladeLink", lk, o, R if sel else None, parent=b, bevel=0)
        z += (4 if i == 0 else 2) * EM
    # 選擇器：固定在立柱窗內的直桿，擋住沒選到的連接片尾端
    y0, y1 = yb - 1.25, yb - .72
    c = g.union(g.box(X0 + .20, X0 + .40, y0, y1, ZE - .12, ZE + 5.2), g.box(X0 + .3, xw + .02, y0 + .05, y1 - .05, P.DISK_Z - .7, P.DISK_Z + .7),
                g.box(xw + .002, xw + .35, y0 - .3, y1 + .4, P.DISK_Z - 2.9, P.DISK_Z + 2.7))
    A.add("TR_BladeController", c, (X0 + .3, y0, P.DISK_Z), parent="FR_Column", bevel=.02)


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
    b = g.box(X0 - .48, X0 + 1.95, yb, YF - .08, z0, z1)
    zk0, zk1 = ZE - .10, ZE + 5.10
    ch = YF - .67                                   # 滑座槽的底（前面）
    b = g.cut(b, g.box(X0 - .20, XT + 1.42, ch, -10, zk0 - .003, zk1 + .003),               # 兩刀與滑座的槽
              g.box(X0 - .002, XT + .08, yb - 1, -10, ZE - .002, zk1 - .05),               # 鉛條通道
              g.box(XT + .20, XT + .75, yb - 1, -10, P.DISK_Z + .35, P.DISK_Z + 1.65),       # 滑座凸耳的窗
              g.box(X0 + .15, X0 + 1.50, ch, -10, zk1 + .25, zk1 + .80),                     # 彈簧槽
              g.box(XT + .74, XT + 1.10, ch, -10, zk1 - .1, zk1 + .80),
              ex(g.ccw([(Y_END, ZE + .3), (yb - 1, ZE + .3), (yb - 1, floor(yb - 1)), (Y_END, Z_FLOOR)]), X0 - .002, XT + .08))   # 滑道的起點
    kb = A.add("TR_KnifeBlock", b, (X0, yb, ZE), parent=f, bevel=.03, mat="CastIronPaint")
    kl = ex([(Y_KN, zk0), (Y_KE, zk0), (Y_KE, zk1), (Y_KN, zk1)], X0 - .198, X0)
    kl = g.cut(kl, g.ex("z", [(X0 + .001, Y_KN + .001), (X0 - .06, Y_KN + .001), (X0 + .001, Y_KN - .10)], ZE - 1, ZE + 6))
    A.add("TR_KnifeLeft", kl, (X0, Y_KE, ZE), parent=kb, bevel=0)
    # 右刀滑座：凸耳伸到前面，由扇形輪上的定位螺絲頂住，彈簧往右推
    xk = XT + .22
    lug0 = xk + .10
    ks = g.union(g.box(xk, XT + 1.05, ch + .004, YF - .09, zk0, zk1), g.box(lug0 - .06, lug0 + .10, yb - .86, ch + .1, P.DISK_Z + .50, P.DISK_Z + 1.50),
                 g.box(xk + .55, xk + .80, ch + .004, YF - .09, zk1 - .1, zk1 + .74))
    ks = A.add("TR_KnifeSlide", ks, (xk, YF - .3, P.DISK_Z), parent=kb, bevel=.015)
    kr = ex([(Y_KN, zk0), (Y_KE, zk0), (Y_KE, zk1), (Y_KN, zk1)], XT, xk)
    kr = g.cut(kr, g.ex("z", [(XT - .001, Y_KN + .001), (XT - .001, Y_KN - .10), (XT + .06, Y_KN + .001)], ZE - 1, ZE + 6))
    A.add("TR_KnifeRight", kr, (XT, Y_KE, ZE), parent=ks, bevel=0)
    sp = g.union(g.box(XT + .001, XT + .024, yb + .01, ch - .002, ZE + .05, zk1 - .10), g.box(XT + .001, XT + .070, ch - .020, ch - .001, ZE + .05, zk1 - .10))
    A.add("TR_KnifeSpringPlate", sp, (XT, ch, ZE), parent=ks, bevel=0)
    A.touch("TR_KnifeLeft", "TR_Slug", "左刀修平滑面", .02)
    A.touch("TR_KnifeRight", "TR_Slug", "右刀修肋面、定鉛條厚", .02)
    A.touch("TR_KnifeSpringPlate", "TR_Slug", "彈簧導板貼著鉛條", .05)
    A.spring("TR_KnifeSpring", kb, (X0 + .15, YF - .38, zk1 + .525), ks, (xk + .55, YF - .38, zk1 + .525), .375 - .051, .051, 7, {}, ends="closed")
    # 扇形輪：兩排各 10 支定位螺絲
    zs = P.DISK_Z + 1.0
    rt = .9875
    cx = lug0 + .10 + .001 + rt
    y1 = yb - .06
    sec = g.cut(g.turned((cx, y1, zs), (0, -1, 0), [(0, .30), (.02, .80), (.80, .80), (.80, .34), (1.05, .34)], 60), g.hole((cx, y1 + 1, zs), (cx, y1 - 2, zs), .1575, 24))
    sec = A.add("TR_KnifeSector", sec, (cx, y1, zs), parent=kb, bevel=0)
    A.fuse(kb, g.cyl((cx, yb + .3, zs), (cx, y1 - 1.35, zs), .155, 24))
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
    A.add("TR_KnifeScale", sc, (cx, yb, zs), parent=kb, bevel=0)
    return kb


# ── 背刀、擦拭片（模滑座） ───────────────────────────────────
def _back(A):
    ms = "CA_MoldSlide"
    d = lambda v: YF + REST + v
    xa = P.DISK_X - (P.DISK_Z - P.Z_CONST) * -1 - P.SLUG_T / 2      # 鉛條通過處（模盤左側）
    ys = -14.0 + (P.Y_FACE + 16.719)
    A.fuse(ms, g.box(xa - .75, P.DISK_X - 3.6, ys, ys + 1.05, P.DISK_Z - 1.5, P.DISK_Z + 1.5))
    A.cut(ms, g.box(xa - 1.0, P.DISK_X - 2.6, ys - .6, ys, P.DISK_Z - 2.4, P.DISK_Z + 2.4))
    k = ex([(d(.9195), P.DISK_Z - 2.30), (ys + .0, P.DISK_Z - 2.30), (ys + .0, P.DISK_Z + 2.30), (d(.9195), P.DISK_Z + 2.30)], xa - .10, xa + .30)
    k = g.cut(k, g.ex("z", [(xa + .05, d(.90)), (xa + .32, d(.90)), (xa + .32, d(1.12))], P.DISK_Z - 3, P.DISK_Z + 3))
    A.add("TR_KnifeBack", k, (xa, d(.9195), P.DISK_Z), parent=ms, bevel=0)
    for s in (-1, 1):
        A.screw("TR_KnifeBackScrew", .3125, 1.5, (xa + .1, ys + 1.501, P.DISK_Z + s * 1.12), (0, -1, 0), "sq", through=[], into=ms, parent=ms)
        A.screw("TR_KnifeBackClamp", .3125, 1.35, (xa + .1, ys + 1.05, P.DISK_Z + s * .36), (0, -1, 0), "sq", through=[ms], into="TR_KnifeBack", parent=ms)
    xw, zw = P.DISK_X - 3.9, P.DISK_Z - 2.85
    A.add("TR_MoldWiper", g.box(xw - .9, xw + .9, d(.8905), ys, zw - .22, zw + .22).rot("y", -40, (xw, 0, zw)), (xw, ys, zw), parent=ms, bevel=.02)
    A.fuse(ms, g.cyl((xw, ys, zw), (xw, ys + 1.0, zw), .75))
    A.cut(ms, g.cyl((xw, ys - .5, zw), (xw, ys, zw), 1.2))


# ── 滑道、收集盤 ─────────────────────────────────────────────
Z_FLOOR = ZE - .002                                # 滑道底面在推出片前端（Y_END）處的高度
Y_GAL = YF - 5.25                                   # 收集盤後緣
RG = g.rotm("y", -TILT) @ g.rotm("x", SLOPE)        # 盤面座標：x 沿盤長、−y 下坡、z 法向


def floor(y):
    return Z_FLOOR + (y - Y_END) * TS


OG = np.array((XC, Y_GAL, floor(Y_GAL)))
XA = -1.12                                          # 推鉛條軸（盤面座標 x；盤面下 .80）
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
    A.add("TR_SlugChute", c, (x0, yb, zl), parent=f, bevel=0)
    xl, xr = -16.2, .43                             # 盤面座標的左右端
    t = .075
    m = g.union(g.box(xl, xr, -GL - t, 0, -t, 0), g.box(xl, xr, -GL - t, -GL, -t, .50), g.box(xl, xl + t, -GL, 0, -t, .75),
                g.box(xl, -.45, -t, 0, -t, .45))
    m = g.cut(m, g.box(-.30, .46, -3.52, -3.08, -1, .3))         # 推鉛條桿穿過的缺口
    gal = A.add("TR_Galley", m.xf(RG, OG), OG, RG, parent="TR_GalleyBracketL", bevel=.012)
    A.touch("TR_Slug", "TR_Galley", "鉛條落在收集盤", .05)
    A.touch("TR_Slug", "TR_SlugChute", "鉛條沿滑道下滑", .05)
    A.add("TR_GalleyAdjuster", g.union(g.box(-1.02, -.62, -4.7, -.12, .003, .055), g.box(-.68, -.62, -4.7, -.12, .003, .80)).xf(RG, OG), OG, RG, parent=gal, bevel=0)
    gs = g.cut(g.box(-6.3, -5.55, -GL - t - .12, -2.6, .003, .95), g.box(-7, -5.63, -9, 0, .09, 2), g.box(-7, -5, -GL - t - .002, -GL + .002, -1, .505))
    A.add("TR_GalleySlide", gs.xf(RG, OG), OG + RG @ np.array((-5.9, -3, 0)), RG, parent=gal, bevel=0)
    # 托架：鎖在夾口架兩腿前面，托住盤底
    under = g.box(-20, 5, -8, 3, -t, 6).xf(RG, OG)
    yf = -20.65 + OFF[1]
    out = []
    for part, a, b in (("TR_GalleyBracketL", -9.85, -9.05), ("TR_GalleyBracketR", -.55, .68)):
        zt = lambda y: floor(y) + .1
        xm = (a + b) / 2 if a < -5 else .44
        ye = Y_GAL - (2.9 if a < -5 else 2.2)
        s = [ex([(yf - .003, 20.2 + OFF[2]), (yf - .003, zt(yf)), (ye, zt(ye)), (ye, zt(ye) - 1.5 - (.6 if a < -5 else 0)), (Y_GAL, 20.2 + OFF[2])],
                xm - .15, xm + .15), ex([(yf - .003, 20.2 + OFF[2]), (yf - .003, zt(yf) - .3), (yf - .35, zt(yf) - .3), (yf - .35, 20.2 + OFF[2])], a, b)]
        if part.endswith("R"):
            s.append(g.cyl((XA, -.75, -.80), (XA, -2.75, -.80), .36, 32).xf(RG, OG))
        it = A.add(part, s, ((a + b) / 2, yf, 20.5 + OFF[2]), cast=dict(fillet=.15, round_=.05, voxel=.06), parent=f)
        A.cut(it, under, g.box(a - 1, b + 1, yf - .003, yf + 2, 15, 30))
        if part.endswith("R"):                       # 軸轂兩端讓出推桿臂與操作桿的擺動
            A.cut(it, *[g.box(XA - .7, XA + .335, *q, -3.4, .2).xf(RG, OG) for q in ((-.75, -.1), (-3.6, -2.75))],
                  g.box(XA - .7, XA + .85, -.75, -.36, -2.5, -.85).xf(RG, OG))
        out.append(it)
    br = out[1]
    # 推鉛條軸、桿、操作臂：第一升降滑座鑄後上升時推一下，把盤內鉛條往左送
    ax = RG @ np.array((0, 1.0, 0))
    loc = lambda *p: tuple(OG + RG @ np.array(p))
    A.cut(br, g.hole(loc(XA, 1, -.80), loc(XA, -5, -.80), .2515, 32))
    sh = A.add("TR_SlugArmShaft", g.cyl((XA, -.40, -.80), (XA, -3.525, -.80), .25, 32, ch=.02).xf(RG, OG), loc(XA, -2, -.80), RG, parent=br, bevel=0)

    def push(t):
        s = K.FE.s(t)
        if not 193 < t < 262:
            return 0.0
        return -15.0 * K.cyc(min(1, max(0, (s + 1) / 3))) * (1 - K.cyc(min(1, max(0, (s - 4) / 2.5))))
    A.drive(sh, "ry", "cam", push, np.arange(192, 263, .5).tolist() + [0, 360])
    A.turn(sh, ax)
    lv = g.union(g.ex("y", g.thick([(XA, -.80), (-.05, -.55), (.28, .10), (.30, .55)], [.60, .36, .20, .16]), -3.42, -3.18), g.box(.215, .295, -4.72, -3.18, .06, .62))
    A.add("TR_SlugLever", g.cut(lv, g.hole((XA, -5, -.80), (XA, 0, -.80), .2505, 28)).xf(RG, OG), loc(XA, -3.3, -.80), RG, parent=sh, bevel=0)
    ar = g.cut(g.ex("y", g.thick([(XA, -.80), (-1.08, -2.0)], [.62, .36]), -.70, -.42), g.hole((XA, -5, -.80), (XA, 1, -.80), .2505, 28))
    A.add("TR_SlugArm", ar.xf(RG, OG), loc(XA, -.55, -.80), RG, parent=sh, bevel=0)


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
    L2 = P.SLUG_H + .008                                     # 躺下後再滑到擋條
    t2, t4 = math.sqrt(2 * L1 / a), math.sqrt(2 * L2 / a)
    rx = SLOPE * min(1.0, d / t1) ** 2
    q = 0.0
    d -= t1
    if d > 0:
        q = L1 * min(1.0, d / t2) ** 2
        d -= t2
        if d > 0:
            rx = SLOPE - 90 * min(1.0, d / t3) ** 2
            d -= t3
            if d > 0:
                q = L1 + L2 * min(1.0, d / t4) ** 2
    # 滑道段沿 X 水平的斜面走；進盤後沿盤面的 −y 方向走（盤往左下傾，路徑略偏右）
    q0 = (Y_END - Y_GAL) / CS
    y = -min(q, q0) * CS
    yy = Y_END + y
    ry = -TILT * K.cyc(min(1.0, max(0.0, (Y_GAL + 1.6 - yy) / 1.2)))
    v = np.array((0.0, y0 + y, -min(q, q0) * SS)) + RG @ np.array((0, -max(0.0, q - q0), .0012))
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
    _knives(A)
    _back(A)
    _galley(A)
    _slug(A)
