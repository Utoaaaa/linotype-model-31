"""11 機架與護蓋（二）：疊字器 D-3302 與它的傳動、雜字盒、雜字軟管。

疊字器的位置由 EP31 Fig. 9、12、LINE49 與型錄組立圖（C51-2 p.360）一起解出，±.1 吋；
單件外形照 C51-2 p.362、368、372，比例由列有尺寸的螺絲與銷換算。決定與依據見 docs/modules/12.md。

疊字器局部座標 (s, h, f)：原點在蓋板左螺絲；s 沿滑槽往右下、h 沿槽壁往上、f 朝前（操作者）。
"""
import math

import numpy as np

from . import geom as g
from . import params as P
from .asm import Curve
from .m11_frame import LEG_XO, STACK_FIX, arch_y

D2R = math.pi / 180
X = np.array((1.0, 0, 0))

# ── 疊字器座標系 ─────────────────────────────────────────────────
O = np.array((29.762, -15.940, 41.623))
_a, _b = np.array((.5444, -.8193, -.1801)), np.array((.4600, .1121, .8808))
E1 = _a / np.linalg.norm(_a)
NF = np.cross(E1, _b) / np.linalg.norm(np.cross(E1, _b))
E3 = np.cross(NF, E1)
M = np.stack([E1, E3, NF], 1)

F_W, F_B = -.87, -1.17              # 槽壁前、後面
F_C = -.062                         # 蓋板背面的座面
CREASE, LEAN = 1.52, 17.5           # 蓋板彎折線高、上段前傾角：C51-2 p.360，EP31 Figs. 9、12 兩個方向量得 B
STAR = (.19, .365)                  # 星輪軸心
R_STAR, W_STAR = .825, .475         # 星輪半長、半寬 C
F_STAR = (-.60, -.30)
T_J = 1.25                          # 蓋板前面到萬向接頭中心 B：D-2504 單件圖
R_HEAD = .25                        # 叉頭外半徑：銷 D-2182 長 15/32 → 外徑 1/2 B
E_HEAD = .573                       # 接頭中心到叉頭環圈末端；環圈長：星輪軸 .168、驅動軸 .247（單件圖比例） B
BOSS_L = E_HEAD + .207              # 接頭中心到軸承座左端 C（背面看不到）
H_RAIL = .075                       # 軌條頂面
F_RAIL = (-1.15, -.20)


def W(s, h, f=0.0):
    return O + M @ np.array((s, h, f), float)


def L(m):
    """局部網格 → 世界。"""
    return m.xf(M, O)


def pl(poly, f0, f1, holes=(), **k):
    """局部 (s, h) 輪廓，f0 到 f1。"""
    return L(g.extrude(poly, f0, f1, holes, **k))


J = W(*STAR) - NF * T_J             # 萬向接頭中心；皮帶輪軸由這裡沿 +X
XP = P.PI_BELT_X
PUL = np.array((XP, J[1], J[2]))    # 疊字器皮帶輪中心
R_PUL, RP_PUL, W_PUL = .625, .616, .37  # 外半徑（組立圖兩個輪緣擬合，均方根 1.4 px）、皮帶中心半徑、寬（單件圖寬徑比 .30） B
R_SH = .125                         # 驅動軸半徑（1/4 吋）：D-2512、D-1280 單件圖 C
R_BOSS = .34                        # 軸承座外半徑：組立圖左側輪廓線 B
R_BELT = .125                       # 圓皮帶半徑 C：Fig. 9、11 為分類器皮帶（5/16）的 .83 倍
W_RING = P.RPM["inter"] * 6         # 環輪轉速，度／秒
W_PI = -W_RING * (P.PI_RING_D[1] / 2) / RP_PUL      # 交叉皮帶：反向


def _clip(poly, h, up):
    """(s, h) 輪廓只留 h 以上或以下。"""
    out = []
    for i in range(len(poly)):
        a, b = np.array(poly[i - 1], float), np.array(poly[i], float)
        ia, ib = (a[1] >= h) == up, (b[1] >= h) == up
        if ia != ib:
            out.append(tuple(a + (b - a) * (h - a[1]) / (b[1] - a[1])))
        if ib:
            out.append(tuple(b))
    return out


def lean(m, up=0.0):
    """局部網格繞彎折線前傾（上段用）。"""
    return m.rot("x", LEAN, (0, CREASE, up))


# ── 托座鑄件 D-3293 ──────────────────────────────────────────────
WALL = [(-.62, .06), (10.14, .06), (9.84, 2.44), (9.50, 2.73), (4.07, 2.17), (2.82, 2.02), (1.95, 1.89), (1.42, 1.89), (1.07, 2.03), (.90, 2.31),
        (.80, 2.96), (.56, 3.61), (.34, 3.73), (-.96, 3.58), (-1.10, 3.50)]
LIN = ((-.27, .07), (-.92, 3.55))       # 左壁內面（滑槽板 D-3297 貼在上面）
LOUT = ((-.47, .07), (-1.10, 3.50))     # 左壁外面
RIN = ((.43, 2.05), (.08, 3.72))        # 右壁內面（D-3298）
F_R = -.38                              # 右壁前緣
FOOT = [(27.66, 43.0), (27.76, 44.11), (28.53, 44.18), (28.81, 44.26), (29.42, 44.78), (31.1, 44.70), (30.9, 44.0), (30.35, 42.2), (30.05, 41.55), (29.47, 41.70), (28.68, 41.69),
        (28.18, 41.72), (27.72, 41.80)]                 # 腳的正面輪廓（X, Z），由照片量得；STACK_FIX 的兩個孔必須落在裡面
Y_FOOT = (STACK_FIX[0][1] - .43, STACK_FIX[0][1] - .0015)
PADS = ((2.86, 4.06, 2.25), (8.56, 9.78, 2.93))     # 雜字盒托架的兩個座：s 範圍、頂高
F_PAD = -1.30
S_RAIL = (1.66, 10.26)

# 雜字盒的座標 (u, v, n)：原點在盒口左下角，u 沿寬、v 沿長、n 朝盒口外。LINE49 與 EP31 Figs. 11、12 三個方向解出 B（±.2 吋）
BOX0, BOX_W, BOX_L, BOX_D = np.array((2.95, 2.78, -.50)), 6.45, 7.45, 1.5
BOX_A = g.rotm((0, 0, 1), 6.6)                      # (u, h', f')（與槽壁平行）→ (s, h, f)
BOX_TILT = -18.0                                    # 盒子向後傾 18°
BOX_R = BOX_A @ g.rotm((1, 0, 0), BOX_TILT)         # (u, v, n) → (s, h, f)


def _at(line, h):
    (a, b), (c, d) = line
    return a + (c - a) * (h - b) / (d - b)


def _bracket(A):
    left = [LOUT[0], LIN[0], LIN[1], LOUT[1]]
    foot = g.ex("y", FOOT, Y_FOOT[0] - .03, Y_FOOT[1] + .03)
    # 皮帶輪軸的軸承座：由槽壁背面沿 +X 伸到皮帶輪左面，加一片肋。左端離叉頭 D-2505 .20 吋：叉頭要能往右退這麼多，十字塊的銷才脫得出來
    x0, x1 = J[0] + BOSS_L, XP - W_PUL / 2 - .035
    boss = g.turned((x0 - .02, *J[1:]), X, [(0, .42), (.4, R_BOSS + .02), (x1 - x0 + .04, R_BOSS)], 40)
    ca = math.hypot(E1[0], E3[0])                   # X 軸在槽壁上的投影長
    u, sa = np.array((E1[0], E3[0])) / ca, -NF[0]
    rib = g.extrude([(.35, F_B + .06), (2.02, F_B + .06), (2.0, -2.1), (1.72, -T_J - 2.45 * sa), (1.40, -T_J - 2.1 * sa), (.55, -T_J - .76 * sa)], -.17, .17)
    Rr = np.array([[u[0], 0, u[1]], [u[1], 0, -u[0]], [0, 1, 0]], float)        # (a, f, 厚) → (s, h, f)
    rib = L(rib.xf(Rr, (*STAR, 0)))
    if g.signed_volume(rib) < 0:
        rib = rib.flip()
    body = [pl(WALL, F_B, F_W + .03), pl(left, F_B + .001, .85), foot, boss, rib]
    for (s0, s1, h1) in PADS:
        body.append(pl([(s0, h1 - 1.35), (s1, h1 - 1.35), (s1, h1), (s0, h1)], F_PAD - .03, F_B + .05))
    # 槽內與槽前清空，再加右壁、星輪前後的橫條
    inner = [LIN[0], LIN[1], (-.95, 4.3), (13, 4.3), (13, -1.0), (LIN[0][0], -1.0)]
    body = g.cut(g.union(*body), pl(inner, F_W + .03, 3.0))
    right = pl([RIN[0], (.62, 1.85), (1.05, 1.92), (1.07, 2.03), (.90, 2.31), (.80, 2.96), (.56, 3.61), (.34, 3.73), RIN[1]], F_W - .05, F_R + .03)
    ledge = pl([(-.45, -.17), (1.63, -.17), (1.63, H_RAIL + .02), (-.45, H_RAIL + .02)], F_B + .002, -.66)
    web = pl([(1.00, -.19), (1.62, -.19), (1.62, -.03), (1.00, -.03)], -.70, F_C + .02)
    bar = pl([(-.46, -.24), (1.59, -.20), (1.61, H_RAIL + .02), (-.46, H_RAIL + .02)], -.235, F_C + .03)
    hub = L(g.cyl((*STAR, F_B + .01), (*STAR, F_STAR[0] - .03), .39, 40))                # 星輪軸的軸承座
    it = A.add("FR_PiBracket", [body, right, ledge, web, bar, hub], cast=dict(fillet=.16, round_=.05, voxel=.05))
    seat = [(_at(LOUT, h) - .01, h) for h in (4.2, 0.0)] + [(-.47, -2), (14, -2), (14, 4.2)]        # 蓋板座面；左壁以左是往前伸的腳，不切
    A.cut(it, L(g.extrude(_clip(seat, CREASE, False), F_C, 4)), L(lean(g.extrude(_clip(seat, CREASE - .001, True), F_C, 4), F_C)))
    A.cut(it, pl([(1.66, .0), (12, .0), (12, 2.9), (1.66, 1.7)], F_W, F_W + .30))        # 軌條上方的槽壁磨平
    A.cut(it, g.ex("y", g.rect(27.2, 41.2, 29.3, 45.0), Y_FOOT[1], Y_FOOT[1] + .5))
    A.cut(it, L(g.box(-.45, 1.655, H_RAIL, H_RAIL + .3, F_W, F_C + .5)))                 # 前後兩條的頂面與軌條齊平
    A.cut(it, L(g.box(1.652, 11, -.6, H_RAIL + .0015, F_B - .3, 1)))                     # 軌條座
    A.cut(it, L(g.box(.955, 1.70, -.055, H_RAIL + .05, -.305, -.1985)))                  # 軌條左前舌的槽
    A.cut(it, L(g.cyl((*STAR, -.655), (*STAR, -.245), R_STAR + .05, 72)))                # 星輪掃過的空間
    A.cut(it, L(g.cyl((*STAR, -1.5), (*STAR, 0), R_HEAD + .0015, 40)))                   # 星輪軸叉頭的環圈轉在這個孔裡
    for (s0, s1, h1) in PADS:
        A.cut(it, L(g.box(s0 - .2, s1 + .2, h1 - 1.55, h1 + .6, F_PAD - .6, F_PAD)))
    a = [(_at(LIN, h) + .3, h) for h in (CREASE - .3, 3.8)] + [(_at(LOUT, h) - .3, h) for h in (3.8, CREASE - .3)]       # 左壁前緣讓出滑槽板摺邊的厚度
    A.cut(it, L(g.extrude(_clip(a, CREASE + .03, False), F_C - .0415, .3)), L(lean(g.extrude(_clip(a, CREASE, True), F_C - .0415, .3), F_C)))
    A.cut(it, pl([(RIN[0][0] - .2, 2.02), (1.2, 2.02), (1.0, 3.9), (-.2, 3.9)], F_R, F_R + .6))
    # 槽內三面加工成平面：滑槽板貼得平，角落的鑄造圓角也要清掉
    lx, rx = (lambda h: _at(LIN, h)), (lambda h: _at(RIN, h))
    A.cut(it, pl([(lx(.09), .09), (lx(4.0), 4.0), (rx(4.0), 4.0), (rx(2.04), 2.04), (.62, 1.86), (.80, 1.60), (.80, 1.00), (lx(.95) + .30, .95), (lx(.85) + .06, .85), (lx(.09) + .06, .09)], F_W, .4))
    A.cut(it, L(g.cyl((*HINGE, F_W - .001), (*HINGE, F_R + .1), .085, 32)))              # 導片捲耳與彈簧線圈轉動的空間
    # 後面讓出叉頭與接頭
    A.cut(it, L(g.cyl((*STAR, F_B - .6), (*STAR, -.90), .53, 48)), g.cyl(J - X * .1, J + X * (BOSS_L - .005), .50, 48))
    # 皮帶輪軸孔、油孔
    A.cut(it, g.hole((x0 - .3, *J[1:]), (x1 + .5, *J[1:]), R_SH + .0015), g.box(x1, x1 + .3, J[1] - .7, J[1] + .7, J[2] - .7, J[2] + .7))
    A.oil(it, (x0 + 1.35, J[1], J[2] + R_BOSS + .005), (0, 0, 1), d=.125, depth=R_BOSS - .06)
    for p in STACK_FIX:
        A.screw("FR_PiScrew", .25, .625, (p[0], Y_FOOT[0], p[2]), (0, 1, 0), "fil", through=[it.name], into="MG_FrontGuideBracketR", parent=it.name, seat=.18, spot=.3)
    A.unit("疊字器", [it.name], [(0, -1, 0)])                                           # 兩支 D-142 鬆開後整組往前拿下
    return it


# ── 滑槽：蓋板、襯板、導片、軌條 ─────────────────────────────────
COVER = [(-.97, 3.48), (-.09, 3.57), (.47, 2.05), (.62, 1.72), (.74, 1.39), (.69, 1.10), (.64, .83), (.75, .59), (1.19, .44), (1.41, -.20), (-.05, -.37), (-.24, .25), (-.26, .55),
         (-.06, .79), (-.01, .98), (-.05, 1.25), (-.21, 1.49)]
HINGE = (.30, 2.46)                 # 導片銷 I-299
A_GUIDE = 25.0                      # 導片下端往左壁斜掛的角度：Fig. 9 彈簧下臂的方向 B


def _chute(A, br):
    out = g.fillet(COVER, [.03, .03, .3, .3, .2, .3, .15, .15, .2, .05, .05, .05, .08, .1, .15, .15, .3])
    lo = g.extrude(_clip(out, CREASE, False), F_C + .002, 0)
    up = lean(g.extrude(_clip(out, CREASE - .015, True), F_C + .002, 0), F_C + .002)
    cv = A.add("FR_PiCover", L(g.cut(g.union(lo, up), g.hole((*STAR, -1), (*STAR, 1), .2115, 40))), W(*STAR), parent=br.name, bevel=.008)
    # 星輪軸襯套 D-1271：嵌在蓋板的孔裡、前面齊平，後面的凸緣靠住蓋板背面，承住星輪軸的圓端
    A.add("FR_PiBushing", L(g.cut(g.turned((*STAR, 0), (0, 0, -1), [(0, .200), (.01, .210), (.0615, .210), (.0616, .240), (.185, .240), (.20, .225)], 48),
                                  g.hole((*STAR, 1), (*STAR, -1), .0965, 28))), W(*STAR), parent=cv.name, bevel=0)
    for s in (0.0, 1.09):
        A.screw("FR_PiCoverScrew", .138, .1875, W(s, 0, 0), -NF, "round", through=[cv.name], into=br.name, parent=cv.name)

    # 長滑槽板 D-3297：貼左壁內面，下端分叉讓星輪通過，前緣摺邊壓在左壁前緣上
    a, b = np.array(LIN[0]), np.array(LIN[1])
    ln = float(np.linalg.norm(b - a))
    d = (b - a) / ln
    n2 = np.array((d[1], -d[0]))                    # 朝槽內
    t = .040
    ff = lambda q: F_C - .003 + max(0.0, (a + d * q)[1] - CREASE) * math.tan(LEAN * D2R)
    qs = [.02, 1.30, 1.55, 2.6, ln + .14]           # 頂緣高出槽壁一點：Fig. 9 從右前方看得到整條頂緣
    face = [(q, -.858) for q in qs] + [(q, ff(q)) for q in qs[::-1]]
    slot = [(-.2, -.66), (1.02, -.66), (1.10, -.58), (1.10, -.33), (1.02, -.25), (-.2, -.25)]
    Rp = np.array([[d[0], 0, n2[0]], [d[1], 0, n2[1]], [0, 1, 0]], float)           # (q, f, 厚) → (s, h, f)
    p0 = np.array((*(a + n2 * .0015), 0.0))
    pm = g.extrude(face, 0, t).xf(Rp, p0)
    if g.signed_volume(pm) < 0:
        pm = pm.flip()
    sm = g.extrude(slot, -.1, t + .1).xf(Rp, p0)
    if g.signed_volume(sm) < 0:
        sm = sm.flip()
    strip = [(_at(LIN, h) + .02, h) for h in (1.24, 3.34)] + [(_at(LOUT, h) + .02, h) for h in (3.34, 1.24)]
    tn, th_ = math.tan(LEAN * D2R), .038                                            # 摺邊：先直後斜的一片折彎板，剖面在 (h, f)
    f1, bk = F_C - .002, th_ * (1 / math.cos(LEAN * D2R) - 1) / tn
    bent = [(1.0, f1 - th_), (CREASE + bk, f1 - th_), (4.0, f1 - th_ + (4.0 - CREASE - bk) * tn), (4.0, f1 + (4.0 - CREASE) * tn), (CREASE, f1), (1.0, f1)]
    bent = g.extrude(bent, -2, 2).xf(np.array([[0, 0, 1], [1, 0, 0], [0, 1, 0]], float))
    fl = g.common(bent, g.extrude(strip, -1.5, 1.5))
    lp = A.add("FR_PiChuteLong", L(g.union(g.cut(pm, sm), fl)), W(*(a + d * 1.8), -.4), parent=br.name, bevel=0)
    A.out(lp, NF)                                                                   # 摺邊壓在左壁前緣上，只能往前拿
    hs = 3.22
    pf = lean(g.Mesh(np.array([[(_at(LIN, hs) + _at(LOUT, hs)) / 2 - .02, hs, F_C - .002]]), []), F_C - .002).v[0]         # 頭要避開蓋板左緣
    nf = M @ g.rotm((1, 0, 0), LEAN) @ np.array((0, 0, -1.0))
    A.screw("FR_PiChuteScrewShort", .112, .09375, W(*pf), nf, "fil", through=[lp.name], into=br.name, parent=lp.name, hh=.055)

    # 短滑槽板 D-3298：貼右壁內面，下緣兩個捲耳套導片銷，前緣摺邊用一長一短兩支螺絲
    a, b = np.array(RIN[0]), np.array(RIN[1])
    ln = float(np.linalg.norm(b - a))
    d = (b - a) / ln
    n2 = np.array((-d[1], d[0]))
    q0 = (HINGE[1] + .10 - a[1]) / d[1]
    Rp = np.array([[d[0], 0, n2[0]], [d[1], 0, n2[1]], [0, 1, 0]], float)
    p0 = np.array((*(a + n2 * .0015), 0.0))
    pm = g.extrude([(q0, -.858), (ln - .06, -.858), (ln - .06, F_R + .043), (q0, F_R + .043)], 0, t).xf(Rp, p0)
    if g.signed_volume(pm) < 0:
        pm = pm.flip()
    strip = g.fillet([(_at(RIN, h) - .03, h) for h in (2.12, 3.66)] + [(_at(RIN, h) + .20, h) for h in (3.66, 2.12)], [0, 0, .09, .09])
    fl = g.extrude(strip, F_R + .0015, F_R + .0415)
    ears = [g.cyl((*HINGE, f0), (*HINGE, f0 + .06), .065, 20) for f0 in (-.858,)] + \
           [g.box(_at(RIN, HINGE[1] + .14) - .0415, _at(RIN, HINGE[1] + .14) - .0025, HINGE[1], HINGE[1] + .14, f0, f0 + .06) for f0 in (-.858,)]      # 板往下捲成耳
    sp = A.add("FR_PiChuteShort", L(g.union(pm, fl, *ears)), W(.3, 3.0, F_R), parent=br.name, bevel=0)
    for part, ln_, h in (("FR_PiChuteScrewLong", .1875, 3.50), ("FR_PiChuteScrewShort", .09375, 2.26)):
        A.screw(part, .112, ln_, W(_at(RIN, h) + .095, h, F_R + .0415), -NF, "fil", through=[sp.name], into=br.name, parent=sp.name, hh=.055)

    # 導片 D-3299：掛在銷 I-299 上，彈簧 D-3300 把下端推向左邊；字模被星輪推過去時讓開
    A.pin("FR_PiGuidePin", .0625, W(*HINGE, F_W - .15), W(*HINGE, F_W + .85), through=[br.name, sp.name], parent=br.name)
    pl_ = g.extrude([(-.435, -.10), (-.32, -1.24), (.27, -1.24), (.435, -.10)], -t / 2, t / 2)              # (f 相對中心, h, 厚)
    pl_ = pl_.xf(np.array([[0, 0, 1], [0, 1, 0], [-1, 0, 0]], float))                                       # 厚 → s，寬 → −f
    fc = -.41
    kn = [g.cut(g.cyl((0, 0, f0), (0, 0, f1), .052, 20), g.hole((0, 0, f0 - .1), (0, 0, f1 + .1), .0332)) for f0, f1 in ((-.385, -.085), (.085, .385))]
    neck = [g.box(-.02, .02, -.13, -.036, f0, f1) for f0, f1 in ((-.385, -.085), (.085, .385))]
    gm = g.union(pl_, *kn, *neck).rot("z", -A_GUIDE)
    gd = A.add("FR_PiGuide", L(gm.move(*HINGE, fc)), W(*HINGE, fc), M, parent=br.name, bevel=0)
    gd.props["axis"] = tuple(NF)
    # 彈簧：線圈套在銷上，一臂壓導片右面、一臂抵右壁；Fig. 9 從開口看得到這條亮線，兩臂夾角與單件圖相同
    th = np.linspace(-A_GUIDE * D2R, 2 * 360 * D2R + 150 * D2R, 66)         # 由導片右側切入線圈，壓臂和導片平行，只有末端碰到
    rc, rw = .056, .014
    f0, f1 = fc - .066, fc + .014                                           # 線圈夾在兩個捲耳之間、短滑槽板的摺邊後面
    coil = [(HINGE[0] + rc * math.cos(q), HINGE[1] + rc * math.sin(q), f0 + (f1 - f0) * i / (len(th) - 1)) for i, q in enumerate(th)]
    c6, s6 = math.cos(-(90 + A_GUIDE) * D2R), math.sin(-(90 + A_GUIDE) * D2R)
    nx, ny = -s6, c6                                                    # 導片右面的法向
    arm = lambda ln, off: np.array(HINGE) + np.array((c6, s6)) * ln + np.array((nx, ny)) * off
    e0, em = arm(.82, .02 + rw + .001), arm(.62, rc)
    e1 = np.array((_at(RIN, 3.36) - .0445 - rw, 3.36))
    wire = [(e0[0], e0[1], f0), (em[0], em[1], f0), coil[0]] + coil[1:-1] + [coil[-1], (e1[0], e1[1], f1)]
    A.add("FR_PiGuideSpring", L(g.sweep(wire, g.circle(0, 0, rw, 8), ref=(0, 0, 1))), W(*HINGE, fc), parent=br.name, bevel=0)

    # 軌條 D-3294：後段墊在槽壁下面，三支螺絲由下往上；左前舌托住剛離開星輪的字模前腳
    r = .35
    rail = [(S_RAIL[0], F_RAIL[0]), (S_RAIL[1], F_RAIL[0]), (S_RAIL[1], F_RAIL[1] - r)] + \
           [(S_RAIL[1] - r + r * math.cos(q), F_RAIL[1] - r + r * math.sin(q)) for q in np.linspace(0, math.pi / 2, 10)[1:]] + \
           [(.965, F_RAIL[1]), (.965, F_RAIL[1] - .10), (S_RAIL[0], F_RAIL[1] - .10)]
    rm = g.extrude([(s, -f) for s, f in rail], -.050, H_RAIL, ch=.012).xf(np.array([[1, 0, 0], [0, 0, 1], [0, -1, 0]], float))
    rl = A.add("FR_PiRail", L(rm), W(5.9, 0, -.7), parent=br.name, bevel=0)
    A.route(rl, [E1 * .75, -E3])                    # 左前舌插在托座的槽裡：先往右抽出舌長，再往下拿
    for s in (1.95, 5.96, 9.96):
        A.screw("FR_PiRailScrew", .164, .375, W(s, -.05, -1.0), E3, "round", through=[rl.name], into=br.name, parent=rl.name)

    # 摩擦塊 D-1273：跨在軌條上，擋住疊好的字模；底下的彈簧片 D-1274 勾住軌條前緣
    s0, s1, h0, h1, f0, f1 = 1.97, 2.92, H_RAIL + .002, 1.14, F_W + .004, -.12
    cup = [(s0 - .1, .20)] + [(s0 + .84 * (1 - q * q), .635 + .425 * q) for q in np.linspace(-1, 1, 19)] + [(s0 - .1, 1.07)]
    bl = g.cut(g.box(s0, s1, h0, h1, f0, f1, ch=.02), g.extrude(cup, f0 + .14, f1 + 1), g.box(s0 + .20, s1 - .19, h0 - .1, .180, f0 - 1, f1 + 1),
               g.box(-.3, .3, -.3, .3, f0 - 1, f1 + 1).rot("z", 45).move(s0, h1 + .16, 0))
    fb = A.add("FR_PiFriction", L(bl), W((s0 + s1) / 2, .6, -.5), parent=rl.name, bevel=0)
    path = [(-.74, .160), (-.17, .160)] + [(-.17 + .125 * math.cos(q), .035 + .125 * math.sin(q)) for q in np.linspace(math.pi / 2, -math.pi / 2, 13)[1:-1]] + \
           [(-.17, -.090), (-.42, -.0665), (-.52, -.105)]
    cl = g.strap([((s0 + s1) / 2, h, f) for f, h in path], .52, .030, ref=(1, 0, 0))
    ck = A.add("FR_PiFrictionSpring", L(cl), W((s0 + s1) / 2, .16, -.5), parent=fb.name, bevel=0)
    A.screw("FR_PiFrictionScrew", .112, .1875, W((s0 + s1) / 2, .145, -.62), E3, "flat", through=[ck.name], into=fb.name, parent=fb.name, hd=.165)      # 錐頭不可深過 .030 的彈簧片
    A.unit("疊字器摩擦塊", [fb.name], [E1])                                          # 彈簧片勾著軌條前緣：整組沿軌條滑出右端，螺絲才轉得到
    return cv


# ── 星輪與萬向接頭 ───────────────────────────────────────────────
A1, A2 = -NF, X                     # 星輪軸（往後）、皮帶輪軸（往右）
_p2 = np.cross(A1, A2) / np.linalg.norm(np.cross(A1, A2))      # drive＝0 時皮帶輪軸叉頭的銷軸
_p1 = np.cross(A1, _p2)                                         # 星輪軸叉頭的銷軸
R_PRONG = .22                       # 叉臂外半徑 B：單件圖
S_PRONG = .157                      # 叉臂內面離軸：大於 .22/√2，兩個叉頭的叉臂才不會相碰


def cardan(deg):
    """皮帶輪軸轉 deg 度時：(星輪軸轉角, 十字塊繞星輪軸銷的擺角)。萬向接頭兩軸夾角 45.5°，星輪忽快忽慢，每半圈一次。"""
    k = math.floor((deg + 180) / 360)
    p2 = g.rotm(A2, deg) @ _p2
    p1 = np.cross(A1, p2)
    p1 /= np.linalg.norm(p1)
    th = math.degrees(math.atan2(np.cross(_p1, p1) @ A1, _p1 @ p1))
    r = np.cross(p1, A1)
    phi = math.degrees(math.atan2(-(p2 @ A1), p2 @ r))
    d = deg - 360 * k
    return 360 * k + th + (360 if d - th > 180 else -360 if d - th < -180 else 0), phi


def _fork(c, bore=0.0):
    """叉頭（局部）：接頭中心在原點，桿往 +Z，兩片叉臂各有一個朝 −Z 開口的 U 形槽，槽心沿 X；c 為環圈長。"""
    e, w = E_HEAD, .047
    m = g.turned((0, 0, -.08), (0, 0, 1), [(0, R_PRONG - .03), (.03, R_PRONG), (e - c + .08, R_PRONG), (e - c + .081, R_HEAD), (e + .07, R_HEAD), (e + .08, R_HEAD - .01)], 40)
    u = [(-w, -.2), (w, -.2)] + [(w * math.cos(q), w * math.sin(q)) for q in np.linspace(0, math.pi, 11)]
    # 臂端繞銷軸倒圓、內側四條稜倒角：兩軸夾角 45.5°，轉到銷軸之間的方位時兩個叉頭的稜角才不會相碰（整圈逐 3° 取樣確認）
    hy, ch = math.sqrt(R_PRONG ** 2 - S_PRONG ** 2), .05
    tip = g.cut(g.box(-1, 1, -1, 1, -1, 0), g.cyl((-2, 0, 0), (2, 0, 0), .13, 40))
    bev = [g.extrude([(x, y) for x, y in p], -1, .255) for p in ([(a * (S_PRONG - .01), b * (hy - ch - .01)), (a * (S_PRONG - .01), b * (hy + .1)), (a * (S_PRONG + ch + .1), b * (hy + .1))][::a * b] for a in (1, -1) for b in (1, -1))]
    bev = [q.flip() if g.signed_volume(q) < 0 else q for q in bev]
    m = g.cut(m, g.box(-S_PRONG, S_PRONG, -1, 1, -1, .255), g.ex("x", u, -1, 1), tip, *bev)
    return g.cut(m, g.hole((0, 0, .1), (0, 0, e + .1), bore)) if bore else m


def _drive_train(A, br):
    R1 = np.stack([_p1, np.cross(A1, _p1), A1], 1)          # 星輪軸：局部 Z＝往後；叉頭開口朝後
    R2 = np.stack([_p2, np.cross(A2, _p2), A2], 1)
    T = 360.0 / W_PI                                        # 皮帶輪一圈的秒數
    xs = np.linspace(0, T, 61)
    star = Curve.sample(lambda t: cardan(W_PI * t)[0], xs, eps=1e-6, extend="cycle")
    tilt = Curve.sample(lambda t: cardan(W_PI * t)[1], xs, eps=1e-6, extend="cycle")

    # 星輪軸 D-2504：叉頭（環圈轉在托座的孔裡）、方身（套星輪）、圓端（轉在蓋板的襯套裡）
    fz = lambda f: T_J + f                                  # f → 離接頭中心（往前）
    m = _fork(.168).xf(np.diag((1.0, -1.0, -1.0)))          # 桿往前＝局部 −Z
    aq = math.degrees(math.atan2(E3 @ np.cross(A1, _p1), E3 @ _p1))         # 方身的方位：主控為 0 時星輪直立（型錄看不出方身與叉頭的夾角 C）
    sq = g.box(-.125, .125, -.125, .125, -fz(-.205), -(E_HEAD - .01)).rot("z", aq)
    rd = g.cyl((0, 0, -fz(-.03)), (0, 0, -fz(-.215)), .0955, 28, ch=.015)
    ss = A.add("FR_PiStarShaft", g.union(m, sq, rd), J, R1, parent=br.name, local=True, bevel=0)
    A.drive(ss, "rz", "drive", star)
    A.turn(ss, A1)
    A.route(ss, [A1 * 1.2, -E3])                            # 往後退出方孔與槽壁的孔，再往下拿
    # 星輪 D-3301：兩瓣的鏡片形，端面平頭
    aa = math.degrees(math.asin(R_STAR * 2 * W_STAR / (R_STAR ** 2 + W_STAR ** 2)))
    rr = (R_STAR ** 2 + W_STAR ** 2) / (2 * W_STAR)
    q = np.linspace(-aa, aa, 41) * D2R
    e_ = [(rr * math.cos(v) - (rr - W_STAR), rr * math.sin(v)) for v in q]
    lens = [p for p in e_ if abs(p[1]) < R_STAR - .055] + [(-p[0], -p[1]) for p in e_ if abs(p[1]) < R_STAR - .055]
    st = g.cut(g.extrude(lens, F_STAR[0], F_STAR[1], ch=.02), g.box(-.1265, .1265, -.1265, .1265, -1, 1))
    it = A.add("FR_PiStar", L(st.move(*STAR, 0)), W(*STAR, sum(F_STAR) / 2), parent=ss.name, bevel=0)
    A.route(it, [E3 * .6, NF])                              # 軸退走之後，直立的星輪往上提過前橫條，再往前拿

    # 驅動軸 D-2512 ＋ 叉頭 D-2505，以銷 D-2182 固定
    xe = XP + W_PUL / 2 - J[0]
    sh = A.add("FR_PiDriveShaft", g.cyl((0, 0, .30), (0, 0, xe), R_SH, 32, ch=.015), J, R2, parent=br.name, local=True, bevel=0)
    A.drive(sh, "rz", "drive", lambda t: W_PI * t, [0, 1], extend=True)
    A.turn(sh, X)
    hd = A.add("FR_PiDriveHead", _fork(.247, R_SH + .001), J, R2, parent=sh.name, local=True, bevel=0)
    A.route(hd, [X * .2, np.cross(X, _p2)])                 # 軸抽走後先往右退出十字塊的銷，再沿兩叉臂之間的開口方向拿走
    v = R2 @ np.array((0, 1.0, 0))
    c = J + X * (E_HEAD - .1235)
    A.pin("FR_PiHeadPin", .09375, c - v * .2344, c + v * .2344, through=[hd.name, sh.name], parent=hd.name, fit=.0005)
    # 十字塊 D-2503：圓角方塊，四支銷落在兩個叉頭的開口槽裡
    cb = g.common(g.box(-.148, .148, -.148, .148, -.148, .148), g.sphere((0, 0, 0), .200, 40))
    cb = g.union(cb, g.cyl((-.214, 0, 0), (.214, 0, 0), .045, 20, ch=.008), g.cyl((0, -.214, 0), (0, .214, 0), .045, 20, ch=.008))
    Rc = np.stack([_p1, np.cross(_p1, A1), np.cross(_p1, np.cross(_p1, A1))], 1)
    jt = A.add("FR_PiJoint", cb, J, Rc, parent=ss.name, local=True, bevel=0)
    A.drive(jt, "rx", "drive", tilt)
    A.turn(jt, _p1)
    A.joint(jt, ss, J + _p1 * .16, "十字塊銷—星輪軸叉頭")
    A.joint(jt, hd, J + _p2 * .16, "十字塊銷—驅動軸叉頭")

    # 皮帶輪 D-1280 與環輪 D-1282
    pu = _vee(A, "FR_PiPulley", PUL, W_PUL / 2, R_PUL, RP_PUL, R_SH + .001, sh.name)
    ax = np.array((XP, *P.INTER_AXIS))
    ro, rp, ri = (d / 2 for d in P.PI_RING_D)
    xa, xb = P.PI_RING_X
    dr = _vee(A, "FR_PiDrivePulley", ax, (xb - xa) / 2, ro, rp, ri + .001, "DR_DistPulley")
    # 止付螺絲 D-1535 都在槽底：星輪皮帶輪的頂住軸；環輪的穿過環壁與雙槽輪輪轂的薄壁（.107＋.078＝3/16），頂住中間軸
    A.screw("FR_PiPulleyScrew", .164, .1875, PUL + (0, 0, R_SH + .1885), (0, 0, -1), "set", into=pu, parent=pu)
    A.cut(pu, g.hole(PUL + (0, 0, R_SH + .1875), PUL + (0, 0, 1.2), .088))
    rb = rp - R_BELT / math.sin(V_ANG * D2R) + V_BOT / math.tan(V_ANG * D2R)
    A.screw("FR_PiPulleyScrew", .164, .1875, ax + (0, 0, rb + .006), (0, 0, -1), "set", through=["DR_DistPulley"], into=dr, parent=dr)
    A.cut(dr, g.hole(ax + (0, 0, rb), ax + (0, 0, ro + .2), .088))          # 螺絲由槽外旋入：孔要切開槽壁
    _belt(A, PUL[1:], RP_PUL, np.array(P.INTER_AXIS, float), rp)


V_ANG, V_BOT = 41.0, .03            # V 槽半角、槽底半寬 B：Fig. 9 環輪輪廓（槽底直徑 1.37、槽深約 .165）


def _vee(A, part, c, hw, ro, rp, bore, parent):
    """單槽 V 皮帶輪，輪緣幾乎是刃口（單件圖）；圓皮帶中心在 rp，約一半露在槽外（Fig. 11）。"""
    tv = math.tan(V_ANG * D2R)
    rb = rp - R_BELT / math.sin(V_ANG * D2R) + V_BOT / tv   # 槽底半徑
    e = V_BOT + (ro - rb) * tv
    prof = [(-hw, ro - .008), (-e - .002, ro), (-e, ro), (-V_BOT, rb), (V_BOT, rb), (e, ro), (e + .002, ro), (hw, ro - .008)]
    m = g.cut(g.turned((c[0], c[1], c[2]), X, prof, 72), g.hole((c[0] - 2, *c[1:]), (c[0] + 2, *c[1:]), bore, 48))
    return A.add(part, m, c, parent=parent, bevel=0)


def _belt(A, c1, r1, c2, r2):
    """交叉圓皮帶 D-4480：兩股在交叉處沿 X 錯開。實機是一條、用鉤 C-476 接成圈；為了拆解動畫在交叉處分成兩段，各包住一個輪子。

    拆的時候包住輪子的弧撐大到兩股平行（皮帶可撓，弧長不變），再背著對面的輪子抽出來，全程不碰 V 槽。"""
    r1, r2 = r1 + .002, r2 + .002
    D = float(np.hypot(*(c2 - c1)))
    u, s = (c2 - c1) / D, (r1 + r2) / D
    wrap, run = math.pi / 2 + math.asin(s), D * math.sqrt(1 - s * s)        # 由輪子背面到切點的張角、一股的長度
    tc = r1 / (r1 + r2)                                     # 交叉點在一股上的位置（由疊字器端量）
    gm = math.log(.5) / math.log(tc)                        # 讓錯開量的峰值落在交叉點上
    k0 = -(R_BELT + .012)                                   # 哪一股在左：照 Figs. 11、12 的股線（反過來時殘差大一倍）
    off = lambda t: k0 * math.sin(math.pi * t ** gm) ** 2
    grow = wrap / (math.pi / 2)

    def half(c, back, r, dc, tt):
        """一段的中心線：(正常位置, 撐開的位置, 每點切線轉的角度)。dc：切點到交叉點的長度；tt：離切點的距離 → 股上的位置。"""
        e2 = np.array((-back[1], back[0]))                  # X × back
        out = []
        legs = np.linspace(dc - .006, 0, 15)[:-1]
        for side, ds in ((-1, legs), (0, np.linspace(-wrap, wrap, 45)), (1, legs[::-1])):
            for q in ds:
                a, d, x = (q, 0.0, 0.0) if side == 0 else (side * wrap, q, side * off(tt(q)))
                row = []
                for b, rr, kx in ((a, r, 1), (a / grow, r * grow, .3)):         # 撐開後兩股已分開，錯開量收回，才過得了輪槽
                    p = c + back * (r - rr) + (back * math.cos(b) + e2 * math.sin(b)) * rr + (e2 * math.cos(b) - back * math.sin(b)) * d * (side or 1)
                    row.append((XP + x * kx, *p))
                out.append((*row, a / grow - a))
        return np.array([o[0] for o in out]), np.array([o[1] for o in out]), np.array([o[2] for o in out])

    def loosen(p, q, a):
        """正常位置的頂點 → 撐開的位置：每個頂點屬於離它最近的那個截面。"""
        def fn(w):
            i = np.array([int(np.argmin(((p - v) ** 2).sum(1))) for v in w])
            d, ca, sa = w - p[i], np.cos(a[i]), np.sin(a[i])
            return q[i] + np.stack([d[:, 0], d[:, 1] * ca - d[:, 2] * sa, d[:, 1] * sa + d[:, 2] * ca], 1)
        return fn
    for c, back, r, dc, tt in ((c1, -u, r1, tc * run, lambda d: d / run), (c2, u, r2, (1 - tc) * run, lambda d: 1 - d / run)):
        p, q, a = half(c, back, r, dc, tt)
        it = A.add("FR_PiBelt", g.sweep([tuple(v) for v in p], g.circle(0, 0, R_BELT, 14), ref=(1, 0, 0)), at=(XP, *(c + back * r)), bevel=0, parent="FR_PiBracket")
        A.snap(it, loosen(p, q, a))
        A.route(it, [(0, *back)])
        A.unit("雜字皮帶" + ("疊字器端" if c is c1 else "中間軸端"), [it.name], [(0, *back)])    # 皮帶先脫開，兩個輪子才走得了
    A.touch("FR_PiBelt", "FR_PiPulley", "圓皮帶壓在 V 槽裡", .10)
    A.touch("FR_PiBelt", "FR_PiDrivePulley", "圓皮帶壓在 V 槽裡", .10)


# ── 雜字軟管 D-4584 ──────────────────────────────────────────────
# 中心線的三次 B 樣條控制點：四張照片的讀數（±.3 吋）加上型錄長度 29 7/8 吋一起擬合，最小彎曲半徑 6.4 吋 B
# 中段再往右 .24 吋讓開分類器皮帶的惰輪（右面 X 35.67；皮帶右面 X 35.50），上端對正滑槽 J-1869 的出口
HOSE_CP = np.array([(31.114, -15.262, 44.293), (31.485, -14.977, 46.832), (32.584, -12.821, 49.267), (34.757, -8.909, 52.84), (36.38, -3.90, 57.05), (36.42, 1.919, 60.316),
                    (35.60, 5.33, 63.60), (33.96, 5.34, 66.95)])
Z_MOUTH = 66.85                                    # 上口（斗）頂緣，罩住滑槽出口 .15 吋
S_EXT = .47                                        # 下口末端
S_HOSE, L_LOWER, L_UPPER = 1.15, 13.5, 16.375      # 軟管下端 B；下節 D-2743、上節 D-2965 的長度 A
R_HOSE, RI_HOSE, HOSE_PITCH = .47, .405, .19       # 外、內半徑、螺旋節距 B：照片與 C51-2 p.374
S_LOW, S_MID, S_UP = 2.02, 21.11, 29.3             # 下、中、上夾的弧長位置 B：照片
SNAP = 1.15                                        # 彈性夾拆裝時撐開的倍率（最大應變約 .65 %，彈簧鋼片的彈性範圍內）


class _Path:
    """管中心線：s 為弧長，at(s) 回傳 (點, 切線, u, v)，u、v 不扭轉。"""

    def __init__(self, C, u0, m=2401):
        n = len(C)
        t = np.linspace(0, 1, m)
        kn = np.r_[[0.0] * 3, np.linspace(0, 1, n - 2), [1.0] * 3]
        N = [((t >= kn[i]) & (t < kn[i + 1])).astype(float) for i in range(len(kn) - 1)]
        N[n - 1] = N[n - 1] + (t >= 1)
        for p in range(1, 4):
            N = [(0 if kn[i + p] == kn[i] else (t - kn[i]) / (kn[i + p] - kn[i]) * N[i]) +
                 (0 if kn[i + p + 1] == kn[i + 1] else (kn[i + p + 1] - t) / (kn[i + p + 1] - kn[i + 1]) * N[i + 1]) for i in range(len(N) - 1)]
        self.p = np.stack(N, 1) @ C
        self.s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(self.p, axis=0), axis=1))]
        T = np.gradient(self.p, self.s, axis=0)
        self.t = T / np.linalg.norm(T, axis=1)[:, None]
        u = np.asarray(u0, float)
        self.u = np.empty_like(self.p)
        for i, q in enumerate(self.t):
            u = u - q * (u @ q)
            u = u / np.linalg.norm(u)
            self.u[i] = u
        self.L = float(self.s[-1])

    def at(self, s):
        q = min(max(s, 0.0), self.L)
        T, u = (np.array([np.interp(q, self.s, a[:, k]) for k in range(3)]) for a in (self.t, self.u))
        T = T / np.linalg.norm(T)
        u = u - T * (u @ T)
        u = u / np.linalg.norm(u)
        return np.array([np.interp(q, self.s, self.p[:, k]) for k in range(3)]) + T * (s - q), T, u, np.cross(T, u)


HOSE = _Path(HOSE_CP, E1)


def _hose(s0, s1, n=20, k=7):
    """螺旋紋金屬軟管一節：外面有淺螺旋溝，內面光滑。"""
    m = int(round((s1 - s0) / HOSE_PITCH * k))
    ang = np.arange(n) / n
    cu, su = np.cos(2 * math.pi * ang)[:, None], np.sin(2 * math.pi * ang)[:, None]
    v, f = [], []
    for s in np.linspace(s0, s1, m + 1):
        p, T, a, b = HOSE.at(s)
        r = R_HOSE - .026 * (.5 + .5 * np.cos(2 * math.pi * (s / HOSE_PITCH - ang))) ** 2
        v.append(p + (a * cu + b * su) * r[:, None])
    k_ = max(2, int((s1 - s0) / .4))
    for s in np.linspace(s0, s1, k_ + 1):
        p, T, a, b = HOSE.at(s)
        v.append(p + (a * cu + b * su) * RI_HOSE)
    q = lambda i, j: i * n + j % n
    o = m + 1
    for j in range(n):
        f += [(q(i, j), q(i, j + 1), q(i + 1, j + 1), q(i + 1, j)) for i in range(m)]
        f += [(q(o + i, j), q(o + i + 1, j), q(o + i + 1, j + 1), q(o + i, j + 1)) for i in range(k_)]
        f.append((q(0, j + 1), q(0, j), q(o, j), q(o, j + 1)))
        f.append((q(m, j), q(m, j + 1), q(o + k_, j + 1), q(o + k_, j)))
    return g.Mesh(np.vstack(v), f)


def _shell(c, T, ref, a0, a1, r0, r1, h0, h1, n=28):
    """圓筒殼的一段：軸 T、角度由 ref 起算（度）、內外半徑、軸向範圍。"""
    T = np.asarray(T, float)
    u = np.asarray(ref, float) - T * (np.asarray(ref, float) @ T)
    u = u / np.linalg.norm(u)
    B = np.stack([u, np.cross(T, u), T], 1)
    q = np.linspace(a0, a1, n) * D2R
    poly = [(r1 * math.cos(t), r1 * math.sin(t)) for t in q] + [(r0 * math.cos(t), r0 * math.sin(t)) for t in q[::-1]]
    return g.extrude(poly, h0, h1).xf(B, c), B


def _strip(*secs):
    """扭轉的扁條：每個截面是 (中心, 半寬向量, 半厚向量)。"""
    m = g.loft([[tuple(np.asarray(c) + np.asarray(w) * i + np.asarray(t) * j) for i, j in ((-1, -1), (1, -1), (1, 1), (-1, 1))] for c, w, t in secs])
    return m.flip() if g.signed_volume(m) < 0 else m


def _wing(B, c, e, r, ln, w, gp, t, fr):
    """半圓箍一側（e＝±1，沿 B 第二軸）的耳片：平行分模面、離分模面 gp、厚 t，伸到半徑 r + ln。根部只到箍的厚度裡，不伸進管子。"""
    q = g.fillet([(r + .004, -w / 2), (r + ln, -w / 2), (r + ln, w / 2), (r + .004, w / 2)], [0, fr, fr, 0])
    m = g.extrude(q, gp, gp + t).xf(np.stack([B[:, 1] * e, B[:, 2], B[:, 0]], 1), c)
    return m.flip() if g.signed_volume(m) < 0 else m


def _tube(A, br):
    arch = "FR_Arch"
    sj, se = S_HOSE + L_LOWER, S_HOSE + L_LOWER + L_UPPER
    lo = A.add("FR_PiTubeLower", _hose(S_HOSE, sj - .001), HOSE.at(7.4)[0], parent=arch, bevel=0)
    up = A.add("FR_PiTubeUpper", _hose(sj + .001, se), HOSE.at(22.3)[0], parent=arch, bevel=0)

    def oval(s, a, b, e=2.0, n=36, swap=False):
        p, T, u, v = HOSE.at(s)
        if swap:                                            # 上口：長軸沿前後（Y）
            v = np.array((0, 1.0, 0)) - T * T[1]
            v = v / np.linalg.norm(v)
            u = np.cross(v, T)
        out = []
        for q in np.linspace(0, 2 * math.pi, n, endpoint=False):
            cq, sq = math.cos(q), math.sin(q)
            k = (abs(cq) ** e + abs(sq) ** e) ** (-1 / e)
            out.append(tuple(p + u * a * cq * k + v * b * sq * k))
        return out

    # 下口 D-2228：圓端插在管內，往下張成前後長的橢圓（寬 .77、深 1.04，Figs. 9、12 兩個方向量得），停在滑槽口上緣
    # 上口 D-2227：下端插在管內，斜口罩住滑槽 J-1869 的出口
    th = .035
    rs = .3965                                              # 插入段外半徑：軟管內壁是 20 邊形，內切半徑 .400
    rg = [(S_EXT, .385, .52), (S_EXT + .34, .39, .47), (S_HOSE - .02, rs, rs), (S_HOSE + .40, rs, rs)]
    ex = g.cut(g.loft([oval(*q) for q in rg]), g.loft([oval(s + d, a - th, b - th) for (s, a, b), d in zip(rg, (-.1, 0, 0, .1))]))
    A.out(A.add("FR_PiTubeExtension", ex, HOSE.at(S_HOSE - .3)[0], parent=lo.name, bevel=0), -HOSE.at(S_HOSE + .2)[1])
    rg = [(se - .45, rs, rs, 2.0), (se + .02, rs, rs, 2.0), (se + .60, .42, .50, 2.4), (se + 1.2, .455, .65, 3.4), (HOSE.L, .49, .78, 5.0), (HOSE.L + .5, .49, .80, 5.0)]
    fu = g.cut(g.loft([oval(s, a, b, e, swap=True) for s, a, b, e in rg]),
               g.loft([oval(s + d, a - th, b - th, e, swap=True) for (s, a, b, e), d in zip(rg, (-.1, 0, 0, 0, 0, .1))]), g.box(30, 38, 0, 10, Z_MOUTH, 70))
    A.out(A.add("FR_PiTubeEntrance", fu, HOSE.at(se + .5)[0], parent=up.name, bevel=0), HOSE.at(se - .2)[1])

    # 接合夾 D-3281：兩片相同的半圓夾，各有兩道半圓箍（各夾一節管端）與一片連板；四支螺絲穿過兩側耳片把兩片夾緊，
    # 各帶一個方螺帽、一個鎖緊螺帽（C51-2 pp.372、374 的圖）
    c, T, _, _ = HOSE.at(sj)
    r0, t, gp, w, dz = R_HOSE + .003, .035, .020, .35, .52
    nc = np.array((-.39, -.505, .768))                      # 螺絲頭的朝向：EP31 Fig. 11
    ae = 90 - math.degrees(math.asin((gp + .008) / r0))
    cl, hs = [], []
    for sg in (1, -1):
        ms = [_shell(c, T, nc * sg, -28, 28, r0 + .006, r0 + t - .006, -dz, dz)[0]]         # 連板內外面都不和兩道箍共面（共面會切出碎邊）
        for q in (-dz, dz):                                 # 管子在這裡是彎的：兩道箍各自對準所在位置的管軸
            cb, Tb, _, _ = HOSE.at(sj + q)
            sh, B = _shell(cb, Tb, nc * sg, -ae, ae, r0, r0 + t, -w / 2, w / 2, 40)
            ms += [sh] + [_wing(B, cb, e, r0, .405, .33, gp, t, .07) for e in (1, -1)]
            if sg > 0:
                hs += [(cb + B[:, 1] * e * (r0 + .225), B) for e in (1, -1)]
        cl.append(A.add("FR_PiTubeClamp", g.union(*ms), c + nc * sg * r0, parent=up.name, bevel=0).name)
    q = gp + t
    for h, B in hs:
        v = B[:, 0]
        A.screw("FR_PiTubeClampScrew", .125, .375, h + v * q, -v, "round", through=cl, parent=cl[0])
        for part, z0, z1, af, k in (("FR_PiTubeClampNut", q + .001, q + .096, 7 / 64, 4), ("FR_PiTubeLockNut", q + .098, q + .1605, .125, 6)):
            R = np.stack([B[:, 2], np.cross(-v, B[:, 2]), -v], 1)
            hr = af / math.cos(math.pi / k)
            nt = g.cut(g.extrude([(hr * math.cos(2 * math.pi * (i + .5) / k), hr * math.sin(2 * math.pi * (i + .5) / k)) for i in range(k)], z0, z1, ch=.008), g.hole((0, 0, 0), (0, 0, .4), .0645, 20))
            A.add(part, nt.xf(R, h), h - v * z0, parent=cl[1], bevel=0)

    _clip_lower(A, br)
    _clip_mid(A, arch)
    _clip_upper(A, arch)
    # 拆法：接合夾鬆開後，下節由撐開的下夾往前退出（開口撐開後略偏左）；上節穿在分類器皮帶的左邊，要等皮帶褪下，
    # 再連同上夾、中夾一起離開拱架：先往下讓斗口離開滑槽，再往右退出（型錄把軟管歸在分類機構，所以排在第 3 組）
    A.unit("雜字軟管下節", [lo.name], [(-.15, -1, 0)])
    A.unit("雜字軟管上節", [up.name, "FR_PiTubeClipUpper", "FR_PiTubeClipMid"], [(0, -.1, -.5), (1, 0, 0)])


def _clip_lower(A, br):
    """下夾 D-2767：梯形板由背面鎖在滑槽後壁上，過了壁頂往前彎，頂端是開口朝前的 U 形彈簧夾。

    板寬 1.54 吋與槽壁外側同寬、孔距 1 吋，都由單件圖（C51-2 p.372）以夾圈外徑換算；位置由 Figs. 9、11、12 量得。"""
    c, T, _, _ = HOSE.at(S_LOW)
    t, r0, hc = .050, R_HOSE + .017, .41                    # 夾圈是直的、管子是彎的：半徑要多留 hc²／2R
    A.cut(br, pl([(-1.4, 2.5), (.75, 2.5), (.75, 4.2), (-1.4, 4.2)], F_B - .3, F_B + .004))          # 壁背面銑平當座面
    f1 = F_B + .0025
    # 夾圈：半圓再加兩支略為內收的直臂，左長右短
    o = NF * math.cos(52 * D2R) + E1 * math.sin(52 * D2R)
    o = o - T * (o @ T)
    o = o / np.linalg.norm(o)
    B = np.stack([o, np.cross(T, o), T], 1)
    rm, dv = r0 + t / 2, 9.0
    e = lambda q, k, ln: (rm * math.cos(q * D2R) + ln * math.cos(dv * D2R), k * (rm * math.sin(q * D2R) - ln * math.sin(dv * D2R)))
    path = [e(90 - dv, 1, .27)] + g.arc(0, 0, rm, 90 - dv, 270 + dv, 40) + [e(90 - dv, -1, .48)]
    sh = g.extrude(g.thick(path, t, cap="flat"), -hc, hc).xf(B, c)
    # 板：背面的平段、過壁頂的彎段、頸部
    hb, h1, h2 = 2.64, 3.60, 3.80
    foot = L(g.extrude(g.fillet([(-1.02, hb), (.50, hb), (.50, h1), (.42, 3.70), (-1.005, 3.70), (-1.02, h1)], [.05, .05, 0, 0, 0, 0]), f1 - t, f1))
    q = 160 * D2R
    dr = NF * math.cos(q) + E1 * math.sin(q)
    dr = dr - T * (dr @ T)
    dr = dr / np.linalg.norm(dr)
    wv = np.cross(T, dr)
    wv = wv * math.copysign(1, wv @ E1)
    p1, p3 = W(-.325, h2, f1 - t / 2), c - T * (hc - .02) + dr * rm
    u = (p3 - p1) / np.linalg.norm(p3 - p1)
    n1 = np.cross(E1, u)
    n1 = n1 * math.copysign(1, n1 @ NF)
    bis = (NF + n1) / np.linalg.norm(NF + n1)
    bis = bis / (bis @ NF)
    lk = _strip((W(-.2925, 3.69, f1 - t / 2), E1 * .7125, NF * t / 2), (p1, E1 * .665, bis * t / 2), (p1 + (p3 - p1) * .82, (E1 + wv) / 2 * .21, n1 * t / 2),
                (p3, wv * .19, -dr * t / 2 * .96), (c - T * .10 + dr * rm, wv * .17, -dr * t / 2 * .90))
    it = A.add("FR_PiTubeClipLower", g.union(foot, lk, sh), c, parent=br.name, bevel=0)
    A.snap(it, g.spring_open(c, T, -o, rm, ((90 + dv) * D2R,) * 2, SNAP, t / 2 + .01, math.atan2(dr @ np.cross(T, -o), -(dr @ o))))      # 頸部接在夾圈側面，那裡不動
    for s in (-.69, .31):
        A.screw("FR_PiTubeScrew", .164, .25, W(s, 3.10, f1 - t), NF, "round", through=[it.name], into=br.name, parent=it.name)


def _clip_mid(A, arch):
    """中夾 D-4575：長板鎖在拱架右腿前面，右端扭轉接到 C 形夾圈（Fig. 11 的 10 號）。"""
    c, T, _, _ = HOSE.at(S_MID)
    z = c[2] - .05
    y0 = arch_y(z)[0]
    t, r0 = .0625, R_HOSE + .004
    x0, x1 = 33.05, 34.95
    A.cut(arch, g.box(x0 - .1, LEG_XO[1] + .3, y0 - .5, y0, z - .5, z + .5))
    y1 = y0 - .0015
    nx = -X + T * T[0]
    nx = nx / np.linalg.norm(nx)
    sh, B = _shell(c, T, nx, -125, 125, r0, r0 + .05, -.22, .22, 40)
    pt = g.ex("y", g.fillet([(x0, z - .37), (x1, z - .37), (x1, z + .37), (x0, z + .37)], [.06, 0, 0, .06]), y1 - t, y1)
    n = np.array((0, t / 2, 0))
    p1 = c + nx * (r0 + .025)
    lk = _strip(((x1 - .1, y1 - t / 2, z), (0, 0, .37), n), ((x1, y1 - t / 2, z), (0, 0, .37), n), ((x1 + .32, y1 - t / 2 + .10, z), np.array((0, .06, .29)), n * .95 + X * .010),
                (p1 - np.array((0, .16, 0)) + nx * .03, T * .21, nx * .025), (p1, T * .20, nx * .022))
    it = A.add("FR_PiTubeClipMid", g.union(pt, lk, sh), (x0 + .5, y1, z), parent=arch, bevel=0)
    A.snap(it, g.spring_open(c, T, nx, r0 + .025, (125 * D2R,) * 2, SNAP, .035))
    for dz in (-.185, .185):
        A.screw("FR_PiTubeScrew", .164, .25, (x0 + .30, y1 - t, z + dz), (0, 1, 0), "round", through=[it.name], into=arch, parent=it.name)


def _clip_upper(A, arch):
    """上夾 D-5175 與壓板 D-5179：窄板鎖在拱架右腿外側面，頸部彎向後方托住軟管，壓板從另一側用兩支 G-118 夾緊（Fig. 11 的 11 號）。"""
    c, T, _, _ = HOSE.at(S_UP)
    t, r0, w = .065, R_HOSE + .013, .55
    xf = LEG_XO[1] + .0015
    nd = np.array((-.80, -.60, .0))                         # 托側朝拱架腿
    nd = nd - T * (nd @ T)
    nd = nd / np.linalg.norm(nd)
    hs = []
    for sg, part in ((1, "FR_PiTubeClipUpper"), (-1, "FR_PiTubeClipPlate")):
        sh, B = _shell(c, T, nd * sg, -87.5, 87.5, r0, r0 + t, -w / 2, w / 2, 30)
        ms = [sh]
        for e in (1, -1):                                   # 兩側耳片：離中心面 .012
            ms.append(_wing(B, c, e, r0, .36, w - .008, .012, t, .16))
            if sg < 0:
                hs.append(c + B[:, 1] * e * (r0 + .19) + nd * sg * (.012 + t))
        if sg > 0:
            yz = [(.45, 61.62), (2.25, 62.62)]              # 窄板在腿外側面上的中線（Y, Z）
            d = np.array((0, yz[1][0] - yz[0][0], yz[1][1] - yz[0][1]))
            d = d / np.linalg.norm(d)
            wd = np.cross(X, d)
            a, b = np.array((xf + t / 2, *yz[0])), np.array((xf + t / 2, *yz[1]))
            n = X * t / 2
            top = c + nd * (r0 + t / 2)
            ms.append(_strip((a, wd * .315, n), (b, wd * .315, n), (b + d * .35 + X * .10, wd * .30, n), (top + nd * .32 - T * .12 - d * .30, wd * .22 + T * .06, n * .8 - nd * .01),
                             (top + nd * .02, T * .25, -nd * t * .45), (top - nd * .012, T * .24, -nd * t * .25)))
            it = A.add(part, g.union(*ms), b, parent=arch, bevel=0)
            A.out(it, nd)                                   # 壓板拆掉後，托側往背面離開軟管
            for k in (.32, 1.62):
                A.screw("FR_PiTubeScrew", .164, .25, a + d * k + X * t / 2, -X, "round", through=[it.name], into=arch, parent=it.name)
        else:
            pt = A.add(part, g.union(*ms), c + nd * sg * r0, parent=it.name, bevel=0)
    for h in hs:
        A.after(A.screw("FR_PiTubeClipScrew", .138, .625, h, nd, "round", through=[pt.name], into=it.name, parent=pt.name), "FR_PiTubeScrew")      # 上夾的固定螺絲拆掉、夾著軟管離開拱架之後才鬆


# ── 雜字盒 J-3198 與托架 J-3550 ──────────────────────────────────
def _sorts(A, br):
    """盒子放在托架下緣的托條上，四角有角耳，上緣中央鉤耳的銷插進盒子頂壁的孔。

    尺寸由單件圖（C51-2 p.368）以 3/8 螺絲孔與盒寬換算；托架的兩隻腳由背面鎖在疊字器槽壁的座上。"""
    w, ln, d = BOX_W, BOX_L, BOX_D
    bx = lambda m: L(m.xf(BOX_R, BOX0))                         # (u, v, n) → 世界
    wl = lambda m: L(m.xf(BOX_A, BOX0))                         # (u, h', f') → 世界
    at = lambda *p: W(*(BOX0 + BOX_R @ np.array(p, float)))
    cq, sq = math.cos(BOX_TILT * D2R), math.sin(BOX_TILT * D2R)
    vn = lambda h, f: (h * cq + f * sq, f * cq - h * sq)        # (h', f') → (v, n)

    # 盒子：薄壁盒，五片斜隔片（上緣在盒口下 .6 吋、下緣到底），上面四層再用四片直隔片隔開，右端是一條窄欄
    t, tb, nt = .13, .10, -.62
    ms = [g.cut(g.box(0, w, 0, ln, -d, 0, ch=.02), g.box(t, w - t, t, ln - t, tb - d, 1))]
    for k in range(5):
        a, b = np.array((1.59 + 1.41 * k, nt)), np.array((.57 + 1.41 * k, tb - d - .03))
        q = (b - a) / np.linalg.norm(b - a)
        q = np.array((-q[1], q[0])) * .022
        ms.append(g.ex("x", [tuple(p) for p in (a + q, b + q, b - q, a - q)], t - .02, w - t + .02))
    for k in range(1, 5):
        u = t + 1.33 * k
        ms.append(g.box(u - .02, u + .02, 1.52, ln - t + .02, tb - d - .02, nt))
    tx = g.text_mesh("LINOTYPE", 1.0, .05)                      # 右側面的凸字：由下往上讀，字頂朝盒口
    k = np.array((3.64 / tx.v[:, 0].max(), .72 / tx.v[:, 1].max(), 1.0))
    tx = g.Mesh(tx.v * k, tx.f).xf(np.array([[0, 0, 1], [1, 0, 0], [0, 1, 0]], float), (w - .02, 3.80 - 1.82, -d / 2 - .36))
    np_ = -d + .26                                              # 銷的位置（離盒口）
    box = g.cut(g.union(*ms, tx), g.hole((w / 2, ln - t - .1, np_), (w / 2, ln + .1, np_), .120))

    # 托架
    e, nf, top = .20, -d - .003, ln - .13                       # 側壁厚、框面、框頂
    fp = F_PAD - BOX0[2] - .0015                                # 腳的正面（與槽壁的座貼合）
    f1, f2 = fp - .06, fp - .30                                 # 托條前板的正面、腳與前板的背面
    h0 = -f1 * sq / cq                                          # 托條頂面前緣的高度
    h1, h2, hs = h0 - .60, h0 - 1.58, h0 - 1.22                 # 前板下緣＝腳的上緣、腳的下緣、螺絲
    nw = vn(h0, f1)[1]                                          # 托條前緣
    win = [g.rrect(u0, v0, u1, v1, .42) for u0, u1 in ((0, w / 2 - .28), (w / 2 + .28, w)) for v0, v1 in ((.02, 3.0), (3.72, top - .67))]
    bs = [g.extrude([(-e, -.2), (w + e, -.2), (w + e, top), (-e, top)], nf - .22, nf, holes=win),
          g.box(-e, w + e, -.2, -.002, nf - .22, nw)]
    side = [(-.002, nw), (.74, nw), (.74, nf), (top, nf), (top, nf - .24), (3.6, nf - .42), (.5, nf - .62), (-.3, nf - .54), (-.85, nf - .28), vn(h2, f2), vn(h2, fp), vn(h1, fp), vn(h1, f1)]
    hook = [(-e, ln - .95), (-.02, ln - .80), (-.02, ln + .15), (.45, ln + .15), (.45, ln + .34), (-e, ln + .34)]
    for m in (0, 1):
        fx = (lambda u: w - u) if m else (lambda u: u)
        u0, u1 = sorted((fx(-e), fx(-.02)))
        bs.append(g.ex("x", side, u0, u1))
        u0, u1 = sorted((fx(-.05), fx(.32)))
        bs.append(g.box(u0, u1, 0, .74, nf - .22, nf))
        hk = g.fillet(hook, [0, 0, .06, .05, .05, .25])
        bs.append(g.extrude([(fx(u), v) for u, v in hk], nf - .22, nf + .45))
        u0, u1 = sorted((fx(-e), fx(1.04)))
        bs.append(g.ex("x", [(h1, f2), (h1, fp), (h2, fp), (h2, f2)], u0, u1).xf(BOX_R.T @ BOX_A, (0, 0, 0)))
    bs.append(g.ex("x", [(h0 - .02, f1), (h1 - .1, f1), (h1 - .1, f2), (h0 - .02, f2)], -e, w + e).xf(BOX_R.T @ BOX_A, (0, 0, 0)))
    c0, c1 = w / 2 - .42, w / 2 + .42
    bs += [g.box(c0, c1, top - .1, ln + .38, nf - .22, nf - .03), g.box(c0, c1, ln + .15, ln + .38, nf - .22, nf + .45)]
    it = A.add("FR_SortsBracket", [bx(q) for q in bs], at(w / 2, ln / 2, nf), parent=br, cast=dict(fillet=.15, round_=.05, voxel=.05))
    A.cut(it, bx(g.box(-.02, w + .02, -.0015, ln + .15, nf, 2)))                                    # 盒子的位置加工成平面
    for u0, u1 in ((-.5, 1.3), (w - 1.3, w + .5)):
        A.cut(it, wl(g.box(u0, u1, h2 - .3, h1 - .01, fp, fp + .6)))                               # 兩隻腳的貼合面
    A.add("FR_SortsBox", bx(box), at(w / 2, ln / 2, -d / 2), parent=it.name, bevel=0)
    A.pin("FR_SortsPin", 7 / 32, at(w / 2, ln + .38, np_), at(w / 2, ln - .12, np_), through=[it.name], parent=it.name)
    for u in (.42, w - .42):
        p = W(*(BOX0 + BOX_A @ np.array((u, hs, f2))))
        A.screw("FR_SortsScrew", .375, 19 / 32, p, NF, "fil", through=[it.name], into=br, parent=it.name, spot=.35)


def build(A):
    br = _bracket(A)
    _chute(A, br)
    _drive_train(A, br)
    _tube(A, br)
    _sorts(A, br.name)
