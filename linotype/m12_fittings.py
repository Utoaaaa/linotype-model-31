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
COV, CREASE, LEAN = .06, 1.52, 20.0     # 蓋板厚、彎折線高、上段前傾角：C51-2 p.360、EP31 Fig. 12 B
STAR = (.19, .365)                  # 星輪軸心
R_STAR, W_STAR = .825, .475         # 星輪半長、半寬 C
F_STAR = (-.60, -.30)
T_J = 1.25                          # 蓋板前面到萬向接頭中心 B：D-2504 單件圖
R_HEAD = .25                        # 叉頭外半徑：銷 D-2182 長 15/32 → 外徑 1/2 B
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
R_PUL, RP_PUL, W_PUL = .75, .70, .44    # 外半徑、節圓半徑 C、寬
R_SH = .15625                       # 驅動軸半徑（5/16 吋）：D-2512 單件圖 C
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
WALL = [(-.62, .06), (10.14, .06), (9.99, 2.50), (9.62, 2.79), (4.07, 2.17), (2.82, 2.02), (1.95, 1.89), (1.42, 1.89), (1.07, 2.03), (.90, 2.31),
        (.80, 2.96), (.56, 3.61), (.34, 3.73), (-.96, 3.58), (-1.10, 3.50)]
LIN = ((-.27, .07), (-.92, 3.55))       # 左壁內面（滑槽板 D-3297 貼在上面）
LOUT = ((-.47, .07), (-1.10, 3.50))     # 左壁外面
RIN = ((.43, 2.05), (.08, 3.72))        # 右壁內面（D-3298）
F_R = -.38                              # 右壁前緣
FOOT = [(27.66, 43.0), (27.76, 44.11), (28.53, 44.18), (28.81, 44.26), (29.42, 44.78), (31.1, 44.70), (30.9, 44.0), (30.35, 42.2), (30.05, 41.55), (29.47, 41.70), (28.68, 41.69),
        (28.18, 41.72), (27.72, 41.80)]
Y_FOOT = (STACK_FIX[0][1] - .43, STACK_FIX[0][1] - .0015)
PADS = ((2.86, 4.06, 2.25), (8.70, 9.94, 2.93))     # 雜字盒托架的兩個座：s 範圍、頂高
F_PAD = -1.30
SCR_PAD = ((3.46, 1.78), (9.30, 2.46))
S_RAIL = (1.66, 10.26)


def _at(line, h):
    (a, b), (c, d) = line
    return a + (c - a) * (h - b) / (d - b)


def _bracket(A):
    left = [LOUT[0], LIN[0], LIN[1], LOUT[1]]
    foot = g.ex("y", FOOT, Y_FOOT[0] - .03, Y_FOOT[1] + .03)
    # 皮帶輪軸的軸承座：由槽壁背面沿 +X 伸到皮帶輪左面，加一片肋
    x0, x1 = J[0] + .66, XP - W_PUL / 2 - .035
    boss = g.turned((x0 - .02, *J[1:]), X, [(0, .50), (.6, .48), (x1 - x0 + .04, .37)], 40)
    ca = math.hypot(E1[0], E3[0])                   # X 軸在槽壁上的投影長
    u, sa = np.array((E1[0], E3[0])) / ca, -NF[0]
    rib = g.extrude([(.35, F_B + .06), (2.02, F_B + .06), (2.0, -2.1), (1.72, -T_J - 2.45 * sa), (1.40, -T_J - 2.1 * sa), (.45, -T_J - .62 * sa)], -.17, .17)
    Rr = np.array([[u[0], 0, u[1]], [u[1], 0, -u[0]], [0, 1, 0]], float)        # (a, f, 厚) → (s, h, f)
    rib = L(rib.xf(Rr, (*STAR, 0)))
    if g.signed_volume(rib) < 0:
        rib = rib.flip()
    body = [pl(WALL, F_B, F_W + .03), pl(left, F_B + .001, .85), foot, boss, rib]
    for (s0, s1, h1) in PADS:
        body.append(pl([(s0, h1 - 1.0), (s1, h1 - 1.0), (s1, h1), (s0, h1)], F_PAD - .03, F_B + .05))
    # 槽內與槽前清空，再加右壁、星輪前後的橫條
    inner = [LIN[0], LIN[1], (-.95, 4.3), (13, 4.3), (13, -1.0), (LIN[0][0], -1.0)]
    body = g.cut(g.union(*body), pl(inner, F_W + .03, 3.0))
    right = pl([RIN[0], (.62, 1.85), (1.05, 1.92), (1.07, 2.03), (.90, 2.31), (.80, 2.96), (.56, 3.61), (.34, 3.73), RIN[1]], F_W - .05, F_R + .03)
    ledge = pl([(-.45, -.17), (1.63, -.17), (1.63, H_RAIL + .02), (-.45, H_RAIL + .02)], F_B + .002, -.66)
    web = pl([(1.00, -.19), (1.62, -.19), (1.62, -.03), (1.00, -.03)], -.70, F_C + .02)
    bar = pl([(-.46, -.24), (1.59, -.20), (1.61, H_RAIL + .02), (-.46, H_RAIL + .02)], -.235, F_C + .03)
    bush = L(g.cyl((*STAR, F_W - .02), (*STAR, F_STAR[0] - .02), .60, 40))
    it = A.add("FR_PiBracket", [body, right, ledge, web, bar], cast=dict(fillet=.16, round_=.05, voxel=.05), parent="MG_FrontGuideBracketR" if "MG_FrontGuideBracketR" in A.bom else "FR_Arch")
    front = g.box(-3, 14, -2, CREASE, F_C, 4)                                           # 蓋板座面，下段
    slope = lean(g.box(-3, 14, CREASE - .001, 8, F_C, 4), F_C)
    A.cut(it, L(front), L(slope))
    A.cut(it, pl([(1.66, .0), (12, .0), (12, 2.9), (1.66, 1.7)], F_W, F_W + .30))        # 軌條上方的槽壁磨平
    A.cut(it, g.ex("y", g.rect(27.2, 41.2, 29.3, 45.0), Y_FOOT[1], Y_FOOT[1] + .5))
    A.cut(it, L(g.box(-.45, 1.655, H_RAIL, H_RAIL + .3, F_W, F_C + .5)))                 # 前後兩條的頂面與軌條齊平
    A.cut(it, L(g.box(1.652, 11, -.6, H_RAIL + .0015, F_B - .3, 1)))                     # 軌條座
    A.cut(it, L(g.box(.955, 1.70, -.055, H_RAIL + .05, -.305, -.1985)))                  # 軌條左前舌的槽
    A.cut(it, L(g.cyl((*STAR, -.655), (*STAR, -.245), R_STAR + .05, 72)))                # 星輪掃過的空間
    A.cut(it, L(g.cyl((*STAR, F_W + .04), (*STAR, -.655), .62, 48)))
    for (s0, s1, h1) in PADS:
        A.cut(it, L(g.box(s0 - .2, s1 + .2, h1 - 1.2, h1 + .6, F_PAD - .6, F_PAD)))
    for h0, h1, f0 in ((CREASE - .3, 3.8, F_C - .0415),):                               # 左壁前緣讓出滑槽板摺邊的厚度
        a = [(_at(LIN, h) + .3, h) for h in (h0, h1)] + [(_at(LOUT, h) - .3, h) for h in (h1, h0)]
        A.cut(it, L(g.extrude(_clip(a, CREASE, False), f0, .3)), L(lean(g.extrude(_clip(a, CREASE, True), f0, .3), F_C)))
    A.cut(it, pl([(RIN[0][0] - .2, 2.02), (1.2, 2.02), (1.0, 3.9), (-.2, 3.9)], F_R, F_R + .6))
    # 後面讓出叉頭與接頭
    A.cut(it, L(g.cyl((*STAR, F_B - .6), (*STAR, -.985), .53, 48)), g.cyl(J - X * .1, J + X * .655, .50, 48))
    # 皮帶輪軸孔、油孔
    A.cut(it, g.hole((x0 - .3, *J[1:]), (x1 + .5, *J[1:]), R_SH + .0015), g.box(x1, x1 + .3, J[1] - .7, J[1] + .7, J[2] - .7, J[2] + .7))
    A.oil(it, (x0 + 1.35, J[1], J[2] + .425), (0, 0, 1), d=.125, depth=.30)
    for p in STACK_FIX:
        A.screw("FR_PiScrew", .25, .625, (p[0], Y_FOOT[0], p[2]), (0, 1, 0), "fil", through=[it.name], into="MG_FrontGuideBracketR" if "MG_FrontGuideBracketR" in A.bom else None,
                parent=it.name, seat=.18, spot=.3)
    return it


# ── 滑槽：蓋板、襯板、導片、軌條 ─────────────────────────────────
COVER = [(-.97, 3.48), (-.09, 3.57), (.47, 2.05), (.62, 1.72), (.74, 1.39), (.69, 1.10), (.64, .83), (.75, .59), (1.19, .44), (1.41, -.20), (-.05, -.37), (-.24, .25), (-.26, .55),
         (-.06, .79), (-.01, .98), (-.05, 1.25), (-.21, 1.49)]
HINGE = (.30, 2.46)                 # 導片銷 I-299


def _chute(A, br):
    out = g.fillet(COVER, [.03, .03, .3, .3, .2, .3, .15, .15, .2, .05, .05, .05, .08, .1, .15, .15, .3])
    lo = g.extrude(_clip(out, CREASE, False), F_C + .002, 0)
    up = lean(g.extrude(_clip(out, CREASE - .015, True), F_C + .002, 0), F_C + .002)
    boss = g.cyl((*STAR, -.01), (*STAR, .055), .25, 40, ch=.02)
    cv = A.add("FR_PiCover", L(g.cut(g.union(lo, up, boss), g.hole((*STAR, -1), (*STAR, 1), .1045))), W(*STAR), parent=br.name, bevel=.008)
    for s in (0.0, 1.09):
        A.screw("FR_PiCoverScrew", .138, .1875, W(s, 0, 0), -NF, "round", through=[cv.name], into=br.name, parent=cv.name)

    # 長滑槽板 D-3297：貼左壁內面，下端分叉讓星輪通過，前緣摺邊壓在左壁前緣上
    a, b = np.array(LIN[0]), np.array(LIN[1])
    ln = float(np.linalg.norm(b - a))
    d = (b - a) / ln
    n2 = np.array((d[1], -d[0]))                    # 朝槽內
    t = .040
    ff = lambda q: F_C - .003 + max(0.0, (a + d * q)[1] - CREASE) * math.tan(LEAN * D2R)
    qs = [.02, 1.30, 1.55, 2.6, ln - .10]
    face = [(q, -.858) for q in qs] + [(q, ff(q)) for q in qs[::-1]]
    face = [(face[0][0], face[0][1])] + face[1:]
    slot = [(-.2, -.66), (1.02, -.66), (1.10, -.58), (1.10, -.33), (1.02, -.25), (-.2, -.25)]
    Rp = np.array([[d[0], 0, n2[0]], [d[1], 0, n2[1]], [0, 1, 0]], float)           # (q, f, 厚) → (s, h, f)
    p0 = np.array((*(a + n2 * .0015), 0.0))
    pm = g.extrude(face, 0, t).xf(Rp, p0)
    if g.signed_volume(pm) < 0:
        pm = pm.flip()
    sm = g.extrude(slot, -.1, t + .1).xf(Rp, p0)
    if g.signed_volume(sm) < 0:
        sm = sm.flip()
    strip = [(_at(LIN, h) + .02, h) for h in (1.24, 3.44)] + [(_at(LOUT, h) + .02, h) for h in (3.44, 1.24)]
    fl = [g.extrude(_clip(strip, CREASE, False), F_C - .040, F_C - .002), lean(g.extrude(_clip(strip, CREASE - .012, True), F_C - .040, F_C - .002), F_C - .002)]
    lp = A.add("FR_PiChuteLong", L(g.union(g.cut(pm, sm), *fl)), W(*(a + d * 1.8), -.4), parent=br.name, bevel=0)
    hs = 3.22
    pf = lean(g.Mesh(np.array([[(_at(LIN, hs) + _at(LOUT, hs)) / 2, hs, F_C - .002]]), []), F_C - .002).v[0]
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
           [g.box(HINGE[0] - .02, HINGE[0] + .10, HINGE[1], HINGE[1] + .14, f0, f0 + .06) for f0 in (-.858,)]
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
    gm = g.union(pl_, *kn, *neck).rot("z", -6.0)
    gd = A.add("FR_PiGuide", L(gm.move(*HINGE, fc)), W(*HINGE, fc), M, parent=br.name, bevel=0)
    gd.props["axis"] = tuple(NF)
    # 彈簧：線圈套在銷上，一臂壓導片右面、一臂抵右壁
    th = np.linspace(-100 * D2R, 2 * 360 * D2R + 80 * D2R, 60)
    rc, rw = .056, .014
    coil = [(HINGE[0] + rc * math.cos(q), HINGE[1] + rc * math.sin(q), fc - .055 + .11 * i / (len(th) - 1)) for i, q in enumerate(th)]
    c6, s6 = math.cos(-96 * D2R), math.sin(-96 * D2R)
    nx, ny = -s6, c6                                                    # 導片右面的法向
    e0 = np.array(HINGE) + np.array((c6, s6)) * .82 + np.array((nx, ny)) * (.02 + rw + .001)
    e1 = np.array((_at(RIN, 3.02) - .045 - rw, 3.02))
    wire = [(e0[0], e0[1], fc - .055), coil[0]] + coil[1:-1] + [coil[-1], (e1[0], e1[1], fc + .055)]
    A.add("FR_PiGuideSpring", L(g.sweep(wire, g.circle(0, 0, rw, 8), ref=(0, 0, 1))), W(*HINGE, fc), parent=br.name, bevel=0)

    # 軌條 D-3294：後段墊在槽壁下面，三支螺絲由下往上；左前舌托住剛離開星輪的字模前腳
    r = .35
    rail = [(S_RAIL[0], F_RAIL[0]), (S_RAIL[1], F_RAIL[0]), (S_RAIL[1], F_RAIL[1] - r)] + \
           [(S_RAIL[1] - r + r * math.cos(q), F_RAIL[1] - r + r * math.sin(q)) for q in np.linspace(0, math.pi / 2, 10)[1:]] + \
           [(.965, F_RAIL[1]), (.965, F_RAIL[1] - .10), (S_RAIL[0], F_RAIL[1] - .10)]
    rm = g.extrude([(s, -f) for s, f in rail], -.050, H_RAIL, ch=.012).xf(np.array([[1, 0, 0], [0, 0, 1], [0, -1, 0]], float))
    rl = A.add("FR_PiRail", L(rm), W(5.9, 0, -.7), parent=br.name, bevel=0)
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
    A.screw("FR_PiFrictionScrew", .112, .1875, W((s0 + s1) / 2, .145, -.62), E3, "flat", through=[ck.name], into=fb.name, parent=fb.name)
    return cv


# ── 星輪與萬向接頭 ───────────────────────────────────────────────
A1, A2 = -NF, X                     # 星輪軸（往後）、皮帶輪軸（往右）
_p2 = np.cross(A1, A2) / np.linalg.norm(np.cross(A1, A2))      # drive＝0 時皮帶輪軸叉頭的銷軸
_p1 = np.cross(A1, _p2)                                         # 星輪軸叉頭的銷軸
S_PRONG = .136                      # 叉臂內面離軸：大於 .19/√2，兩個叉頭任何角度都不相碰
R_PRONG = .19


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


def _fork(L_, bore=0.0):
    """叉頭（局部）：接頭中心在原點，桿往 +Z；銷軸沿 X。回傳 (網格, 末端 z)。"""
    e = L_ - .07
    m = g.turned((0, 0, -.07), (0, 0, 1), [(0, R_PRONG - .03), (.03, R_PRONG), (e - .218 + .07, R_PRONG), (e - .218 + .071, R_HEAD), (e + .06, R_HEAD), (e + .07, R_HEAD - .01)], 40)
    m = g.cut(m, g.box(-S_PRONG, S_PRONG, -1, 1, -1, .235), g.ex("x", [(-.0425, -.2), (.0425, -.2)] + [(.0425 * math.cos(q), .0425 * math.sin(q)) for q in np.linspace(0, math.pi, 9)], -1, 1))
    return (g.cut(m, g.hole((0, 0, e - .30), (0, 0, e + .1), bore)) if bore else m), e


def _drive_train(A, br):
    R1 = np.stack([_p1, np.cross(A1, _p1), A1], 1)          # 星輪軸：局部 Z＝往後；叉頭開口朝後
    R2 = np.stack([_p2, np.cross(A2, _p2), A2], 1)
    T = 360.0 / W_PI                                        # 皮帶輪一圈的秒數
    xs = np.linspace(0, T, 61)
    star = Curve.sample(lambda t: cardan(W_PI * t)[0], xs, eps=1e-6, extend="cycle")
    tilt = Curve.sample(lambda t: cardan(W_PI * t)[1], xs, eps=1e-6, extend="cycle")

    # 星輪軸襯套 D-1271（凸緣在前）
    fb0, fb1 = F_STAR[0] - .010, -.93
    bu = A.add("FR_PiBushing", L(g.cut(g.turned((*STAR, fb0), (0, 0, -1), [(0, .50), (.02, .515), (.08, .515), (.081, .43), (fb0 - fb1 - .02, .43), (fb0 - fb1, .41)], 48),
                                       g.hole((*STAR, 0), (*STAR, -2), R_HEAD + .0015, 40))), W(*STAR, fb0), parent=br.name, bevel=0)
    A.cut(br.name, L(g.cyl((*STAR, fb0 + .3), (*STAR, fb1 - .2), .4315, 48)), L(g.cyl((*STAR, fb0 + .3), (*STAR, fb0 - .0815), .53, 48)))
    # 星輪軸 D-2504：叉頭、方身（套星輪）、圓端（轉在蓋板的孔裡）
    hd, e = _fork(.475 + .218)
    fz = lambda f: T_J + f                                  # f → 離接頭中心（往前）
    m = hd.xf(np.diag((1.0, -1.0, -1.0)))                   # 桿往前＝局部 −Z
    sq = g.box(-.125, .125, -.125, .125, -fz(-.155), -(e - .01))
    rd = g.cyl((0, 0, -fz(.045)), (0, 0, -fz(-.165)), .1025, 28, ch=.015)
    ss = A.add("FR_PiStarShaft", g.union(m, sq, rd), J, R1, parent=br.name, local=True, bevel=0)
    A.drive(ss, "rz", "drive", star)
    A.turn(ss, A1)
    # 星輪 D-3301：兩瓣的鏡片形，端面平頭
    aa = math.degrees(math.asin(R_STAR * 2 * W_STAR / (R_STAR ** 2 + W_STAR ** 2)))
    rr = (R_STAR ** 2 + W_STAR ** 2) / (2 * W_STAR)
    q = np.linspace(-aa, aa, 41) * D2R
    e_ = [(rr * math.cos(v) - (rr - W_STAR), rr * math.sin(v)) for v in q]
    lens = [p for p in e_ if abs(p[1]) < R_STAR - .055] + [(-p[0], -p[1]) for p in e_ if abs(p[1]) < R_STAR - .055]
    st = g.cut(g.extrude(lens, F_STAR[0], F_STAR[1], ch=.02), g.box(-.1265, .1265, -.1265, .1265, -1, 1))
    ang = math.atan2(M[:, 1] @ _p1, M[:, 0] @ _p1)          # 方身的方向
    A.add("FR_PiStar", L(st.rot("z", math.degrees(ang)).move(*STAR, 0)), W(*STAR, sum(F_STAR) / 2), parent=ss.name, bevel=0)

    # 驅動軸 D-2512 ＋ 叉頭 D-2505，以銷 D-2182 固定
    hd2, e2 = _fork(.475 + .218, R_SH + .001)
    xe = XP + W_PUL / 2 - J[0]
    sh = A.add("FR_PiDriveShaft", g.cyl((0, 0, e2 - .28), (0, 0, xe), R_SH, 32, ch=.015), J, R2, parent=br.name, local=True, bevel=0)
    A.drive(sh, "rz", "drive", lambda t: W_PI * t, [0, 1], extend=True)
    A.turn(sh, X)
    hd = A.add("FR_PiDriveHead", hd2, J, R2, parent=sh.name, local=True, bevel=0)
    v = R2 @ np.array((0, 1.0, 0))
    c = J + X * (e2 - .11)
    A.pin("FR_PiHeadPin", .09375, c - v * .2344, c + v * .2344, through=[hd.name, sh.name], parent=hd.name, fit=.0005)
    # 十字塊 D-2503：圓角方塊，四支銷落在兩個叉頭的開口槽裡
    cb = g.common(g.box(-.128, .128, -.128, .128, -.128, .128), g.sphere((0, 0, 0), .172, 40))
    cb = g.union(cb, g.cyl((-.186, 0, 0), (.186, 0, 0), .0405, 20, ch=.008), g.cyl((0, -.186, 0), (0, .186, 0), .0405, 20, ch=.008))
    Rc = np.stack([_p1, np.cross(_p1, A1), np.cross(_p1, np.cross(_p1, A1))], 1)
    jt = A.add("FR_PiJoint", cb, J, Rc, parent=ss.name, local=True, bevel=0)
    A.drive(jt, "rx", "drive", tilt)
    A.turn(jt, _p1)
    A.joint(jt, ss, J + _p1 * .16, "十字塊銷—星輪軸叉頭")
    A.joint(jt, hd, J + _p2 * .16, "十字塊銷—驅動軸叉頭")

    # 皮帶輪 D-1280 與環輪 D-1282
    pu = _vee(A, "FR_PiPulley", PUL, W_PUL / 2, R_PUL, RP_PUL, R_SH + .001, sh.name)
    A.screw("FR_PiPulleyScrew", .164, .1875, PUL + (0, 0, RP_PUL - .14), (0, 0, -1), "set", into=pu, parent=pu)
    A.cut(pu, g.hole(PUL + (0, 0, RP_PUL - .2), PUL + (0, 0, R_PUL + .3), .088))
    A.cut(sh, g.hole(PUL + (0, 0, R_SH - .035), PUL + (0, 0, R_SH + .1), .083))
    ax = np.array((XP, *P.INTER_AXIS))
    ro, rp, ri = (d / 2 for d in P.PI_RING_D)
    host = "DR_DistPulley" if "DR_DistPulley" in A.bom else None
    xa, xb = P.PI_RING_X
    dr = _vee(A, "FR_PiDrivePulley", ax, (xb - xa) / 2, ro, rp, ri + .001, host, dx=(xa + xb) / 2 - XP)
    A.screw("FR_PiPulleyScrew", .164, .1875, ax + (0, 0, ri + .19), (0, 0, -1), "set", into=dr, parent=dr)
    A.cut(dr, g.hole(ax + (0, 0, ri + .1), ax + (0, 0, ro + .3), .088))
    if host:
        A.cut(host, g.hole(ax + (0, 0, ri - .035), ax + (0, 0, ri + .1), .083))
    _belt(A, PUL[1:], RP_PUL, np.array(P.INTER_AXIS, float), rp, pu.name, dr.name)


V_ANG = 20.0


def _vee(A, part, c, hw, ro, rp, bore, parent, dx=0.0):
    """單槽 V 皮帶輪：槽中心在 c；dx 為輪身中心相對槽中心的偏移。"""
    v = R_BELT / math.cos(V_ANG * D2R)                      # 節圓處槽的半寬：圓皮帶中心剛好在節圓
    tv = math.tan(V_ANG * D2R)
    bt = .055                                               # 槽底半寬
    prof = [(dx - hw, ro - .03), (dx - hw + .03, ro), (-(v + (ro - rp) * tv), ro), (-bt, rp - (v - bt) / tv), (bt, rp - (v - bt) / tv), (v + (ro - rp) * tv, ro), (dx + hw - .03, ro), (dx + hw, ro - .03)]
    m = g.cut(g.turned((c[0], c[1], c[2]), X, prof, 64), g.hole((c[0] - 2, *c[1:]), (c[0] + 2, *c[1:]), bore, 48))
    return A.add(part, m, c, parent=parent, bevel=0)


def _belt(A, c1, r1, c2, r2, p1, p2):
    """交叉圓皮帶 D-4480：分成兩段（各包一個輪子的弧加一股直線），拆解時才脫得出 V 槽；兩股在交叉處沿 X 錯開。"""
    r1, r2 = r1 + .002, r2 + .002
    d = c2 - c1
    D = float(np.hypot(*d))
    u = d / D
    n = np.array((-u[1], u[0]))
    s = (r1 + r2) / D
    mp, mm = u * s + n * math.sqrt(1 - s * s), u * s - n * math.sqrt(1 - s * s)

    def arc(c, r, m0, mid, m1):
        a0, am, a1 = (math.atan2(q[1], q[0]) for q in (m0, mid, m1))
        d1 = (am - a0 + math.pi) % (2 * math.pi) - math.pi
        d2 = (a1 - am + math.pi) % (2 * math.pi) - math.pi
        return [(XP, c[0] + r * math.cos(a0 + d1 * t), c[1] + r * math.sin(a0 + d1 * t)) for t in np.linspace(0, 1, 28)] + \
               [(XP, c[0] + r * math.cos(am + d2 * t), c[1] + r * math.sin(am + d2 * t)) for t in np.linspace(0, 1, 28)[1:]]

    def run(p, q, off):
        return [(XP + off * math.sin(math.pi * t) ** 2, *(p + (q - p) * t)) for t in np.linspace(0, 1, 26)[1:-1]]
    k0 = R_BELT + .012
    pts = arc(c1, r1, mp, -u, mm) + run(c1 + mm * r1, c2 - mm * r2, k0) + arc(c2, r2, -mm, u, -mp) + run(c2 - mp * r2, c1 + mp * r1, -k0)
    na, nr, k = 55, 24, 4
    up, dn = pts[k:na + nr + k + 1], pts[na + nr + k:] + pts[:k + 1]
    v1, v2 = (c2 - mm * r2) - (c1 + mm * r1), (c1 + mp * r1) - (c2 - mp * r2)
    v1, v2 = v1 / np.linalg.norm(v1), v2 / np.linalg.norm(v2)
    a = 7 * D2R
    v1, v2 = (np.array((q[0] * math.cos(a) - q[1] * math.sin(a), q[0] * math.sin(a) + q[1] * math.cos(a))) for q in (v1, v2))
    for q, c, w in ((up, c1, -v1), (dn, c2, -v2)):
        q = [np.array(p) for p in q]
        for i, j in ((0, 1), (-1, -2)):
            q[i] = q[i] + (q[j] - q[i]) * .006 / np.linalg.norm(q[j] - q[i])
        A.route(A.add("FR_PiBelt", g.sweep([tuple(p) for p in q], g.circle(0, 0, R_BELT, 14), ref=(1, 0, 0)), at=(XP, *c), bevel=0, parent="FR_PiBracket"), [(0, *(w * 4))])
    A.touch("FR_PiBelt", "FR_PiPulley", "圓皮帶壓在 V 槽裡", .30)
    A.touch("FR_PiBelt", "FR_PiDrivePulley", "圓皮帶壓在 V 槽裡", .30)


def build(A):
    br = _bracket(A)
    _chute(A, br)
    _drive_train(A, br)
