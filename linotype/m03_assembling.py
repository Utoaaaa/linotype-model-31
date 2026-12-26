"""組字機構（03）：入口與導片、輸送帶、星輪與傳動、滑槽、組字滑座、組字升降架、手柄組、間隔楔盒。

所有動作取自 path.py（elev_slide、asm_slide、kbd_pose）與 demo.py（星輪相位）；尺寸與依據見 docs/modules/03.md。
位置一律相對於中央常數：YL（字模中心面）、FY（面板前後面）、C1（皮帶輪軸）、C2（惰輪）、STAR、bt()（輸送帶座標）、
XA／XB（最左、最右槽道中心）、P.Z_ASM、P.MAG_LO。中央座標平移後只需重跑檢查。
角度慣例：由正面看，(X, Z) 平面逆時針為正＝ry 負值。
"""
import math

import numpy as np

from . import demo, geom as g, m01_keyboard as KB, m11_frame as FR, params as P, path as W, sbfall as SF

D = math.pi / 180
YL = P.Y_L
FY = P.FACE_Y                               # 面板前面、背面
ONE = [0, 1]                                # 連續旋轉的兩個取樣點
AY = (0, 1, 0)
C1, R1 = tuple(P.BELT_LO[:2]), P.BELT_LO[2]
C2 = tuple(map(float, P.IDLER))
C3 = tuple(map(float, P.TENSION))
STAR = tuple(P.STAR[:2])
XA, XB = P.ch_x_lo(0), P.ch_x_lo(P.CH_N - 1)

# ── 共用平面（Y） ────────────────────────────────────────────────
CLR = 0.014                                 # 導板與字模的間隙
YB = YL + P.MAT_EARS / 2 + CLR              # 入口下板、組字座的前面（字模後耳之後）
YC = YL - P.MAT_EARS / 2 - .037             # 入口蓋內面（字模前耳之前）

# ── 輸送帶座標：u 沿帶（往右上）、n 為帶面法向（往左上） ─────────
BU, BN = -W.BELT_DIR, W.BELT_N
T0 = W.BELT_TAN


def bt(u, n):
    """輸送帶座標 → (X, Z)。"""
    return tuple(map(float, T0 + BU * u + BN * n))


LATCH = 6.38                                # 入口蓋鎖扣在輸送帶座標的 u（LINE49 照片 X 18.7、Z 40.55）
COV_N = -1.40                               # 入口蓋斜邊離上帶外表面的法向距離（LINE49：(23.3, 44.4)、(15.2, 38.1) 兩點）
COV_Z = 38.07                               # 入口蓋左段的下緣（LINE49）


def bbox(u0, u1, n0, n1, y0, y1):
    """輸送帶座標中的方塊。"""
    return g.ex("y", g.ccw([bt(u0, n0), bt(u1, n0), bt(u1, n1), bt(u0, n1)]), y0, y1)


def bline(x, n):
    """離上帶外表面法向 n 的平行線在 x 處的 Z。"""
    return W.belt_z(x) + n / math.cos(P.BELT_ANGLE * D)


def at(c, dx, dz):
    return c[0] + dx, c[1] + dz


def pol(r, a, c=(0.0, 0.0)):
    return c[0] + r * math.cos(a * D), c[1] + r * math.sin(a * D)


def ang(a, b):
    return math.degrees(math.atan2(b[1] - a[1], b[0] - a[0]))


def ycyl(c, y0, y1, r, **kw):
    """沿 Y 的圓柱，c＝(X, Z)。"""
    return g.cyl((c[0], y0, c[1]), (c[0], y1, c[1]), r, **kw)


def yhole(c, y0, y1, r):
    return g.hole((c[0], y0, c[1]), (c[0], y1, c[1]), r)


# ── 1 入口板、導片、蓋 ───────────────────────────────────────────
GT = W.GT                                   # 導片厚
PT = 0.215                                  # 入口斜板厚（含鎖桿後不超過通道壁外 .35）
Z_SPLIT = P.MAG_LO[1] - 2.15                # 上、下入口板的接縫
X_LW, X_RW = (11.365, 11.485), (XB + .09, XB + .32)         # 左、右側牆：左牆夾在間隔楔盒（右緣 11.332）與第 0 槽導片之間
RELIEF = FR.RAIL_Y - .002                   # 入口下板背面靠在上軌耳座加工面的高度


def guide_mesh(x, a, b, n=48):
    """導片的板身；a、b 為後緣、前緣由上往下的 (Y, Z) 點列。"""
    def arc(w):
        s = np.concatenate([[0], np.cumsum(np.linalg.norm(np.diff(w, axis=0), axis=1))])
        return s / s[-1]
    ua, ub = arc(a), arc(b)
    u = np.unique(np.round(np.concatenate([ua, ub, np.linspace(0, 1, n)]), 7))      # 保留原來的折點，邊緣才不會切進底板
    even = lambda w, s: np.stack([np.interp(u, s, w[:, k]) for k in (0, 1)], 1)
    ring = []
    for p, q in zip(even(a, ua), even(b, ub)):
        c, d = W.guide_at(x, p), W.guide_at(x, q)
        k = GT / 2 * math.sqrt(1 + ((W.guide_at(x, q - (0, .01)) - W.guide_at(x, q + (0, .01))) / .02) ** 2)       # 斜的地方水平量較厚，板厚才一致
        ring.append([(c - k, *p), (c + k, *p), (d + k, *q), (d - k, *q)])
    return g.loft(ring)


def cut_wall(w, z, up):
    """牆面點列在高度 z 處截斷；up＝True 取上段。"""
    k = int(np.argmax(w[:, 1] < z))
    p = w[k - 1] + (w[k] - w[k - 1]) * (z - w[k - 1, 1]) / (w[k, 1] - w[k - 1, 1])
    return np.vstack([w[:k], p]) if up else np.vstack([p, w[k:]])


def offset(w, d):
    """點列往行進方向右側的反側（板背面）平移 d。"""
    t = np.gradient(w, axis=0)
    t /= np.linalg.norm(t, axis=1, keepdims=True)
    return w + np.stack([-t[:, 1], t[:, 0]], 1) * d


def on_wall(w, y):
    """牆面上 Y＝y 處的點與單位切線、朝背面的法線。"""
    k = int(np.argmin(np.abs(w[:, 0] - y)))
    p = np.array([y, np.interp(-y, -w[:, 0], w[:, 1])])
    t = w[k + 1] - w[k - 1]
    t = t / np.linalg.norm(t)
    return p, t, np.array([-t[1], t[0]])


def entrance(A):
    lo, hi = W.entrance_walls(0, CLR)
    es = np.array(W.ES)
    lo = np.vstack([lo[0] + es * .6, lo])
    hi = np.vstack([hi[0] + es * .6, hi])
    m = np.array(P.MAG_LO) - es * .035      # 離字模庫下端 .035（EP31 p.28）
    end = g.box(XA - 4, XB + 4, 0, 3, -4, 4).rot("x", P.MAG_SLOPE).move(0, float(m[0]), float(m[1]))
    xm = (XA + XB) / 2

    # 上板（傾斜段）
    w = cut_wall(lo, Z_SPLIT, True)
    s = [g.ex("x", g.ccw([*w, *offset(w, PT)[::-1]]), X_LW[0], X_RW[1])]
    top = cut_wall(hi, Z_SPLIT + .66, True)
    for a, b in (X_LW, X_RW):               # 兩側牆：擋住最外側的字模
        s.append(g.ex("x", g.ccw([*offset(w, .06), *top[::-1]]), a + .003, b - .003))
    up = A.add("AS_EntrancePlateUpper", s, at=(xm, *lo[4]), parent="AS_EntrancePlateLower", bevel=0)
    A.cut(up, end)

    # 下板（傾斜段下半、轉彎、垂直段）
    zv = float(W.ENT.at(W.ENT.s[-2])[0][1]) - 1.25           # 此高度以下完全垂直（圓弧終點再往下一個字模高）
    zb = STAR[1] - .2
    yb = YB + .28
    w = cut_wall(lo, Z_SPLIT - .012, False)
    w = np.vstack([w[w[:, 1] > zv + .1], [YB, zv], [YB, zb]])
    o = offset(w, PT)
    o = np.vstack([o[o[:, 1] > zv + .4], [yb, zv + .1], [yb, zb]])
    body = g.ex("x", g.ccw([*w, *o[::-1]]), STAR[0] + .60, X_RW[1])
    xl, x1 = STAR[0] + .60, C2[0] - 2.03
    keep = [(xl, bline(xl, -.55)), (x1, bline(x1, -.55)), at(C2, -1.03, -.96), at(C2, .77, -.96), at(C2, 1.32, -.41),
            (X_RW[1], C2[1] + .49), (X_RW[1], Z_SPLIT + 3), (X_LW[0], Z_SPLIT + 3), (X_LW[0], zv + .4), (xl, zv - .4)]
    body = g.common(body, g.ex("y", keep, YL - 1, YL + 6))
    s = [body]
    ww, top = cut_wall(lo, Z_SPLIT - .012, False), cut_wall(hi, Z_SPLIT + .64, False)
    for (a, b), z in ((X_LW, zv + .5), (X_RW, C2[1] + R1 + P.BELT_T + .22)):
        p, q = cut_wall(ww, z, True), cut_wall(top, z, True)
        s.append(g.ex("x", g.ccw([*offset(p, .06), *q[::-1]]), a + .003, b - .003))
    # 鎖處一：上軌的兩個耳座（約定表 41；右耳在皮帶下緣之下，下板往下多伸一個圓耳）
    ex, ez, er = FR.EARS[1]
    s.append(g.ex("y", g.hull_circles([(ex, ez, .33), (ex, FR.EAR_PIN_Z, .22), (ex + .5, ez + .55, .3)]), YB, RELIEF))
    # 鎖處二：兩側的耳片往後伸到前導引托架的座面（FR.GUIDE_FIX）
    gy = FR.GUIDE_FIX["L"][0][1] - .002
    s.append(g.ex("x", g.ccw([(-16.40, 48.0), (gy, 48.0), (gy, 49.40), (-16.0, 49.40), (-16.12, 49.1)]), 11.24, 11.72))
    (ax, _, az), (bx, _, bz) = FR.GUIDE_FIX["R"]
    wy = (-16.17, -15.93)                   # 右耳片的腹板：從右托架 J-5499（X 26.46–29.16、Z 45.90–46.83）與它的螺絲前面跨過去
    s.append(g.ex("y", g.hull_circles([(ax, az, .24), (bx, bz, .24), (27.35, 47.30, .24), (27.15, 45.75, .24)]), *wy))
    s += [ycyl(c, wy[0] + .05, gy, .235) for c in ((ax, az), (bx, bz))]
    for x, z0, z1 in ((26.45, 47.05, 47.50), (26.52, 45.62, 46.00)):
        s.append(g.ex("z", g.ccw([(x, YB + .02), (X_RW[1], YB + .02), (27.40, wy[0]), (27.40, wy[1] - .02), (27.00, wy[1] - .02), (x, yb)]), z0, z1))
    s.append(bbox(LATCH - .17, LATCH + .17, -.95, -.52, YB + .02, yb - .02))        # 蓋鎖扣托架（D-4403）的座：斜邊往下伸一塊
    lowr =A.add("AS_EntrancePlateLower", g.union(*s), at=(xm, YB, zv), bevel=0)
    A.cut(lowr, g.box(XA - 1, FR.SLOT_X[1] + 1, RELIEF, YL + 6, zb - 1, 42.75))        # 背面讓開上軌與耳座
    for x, z, _ in FR.EARS:                 # A-38 ¼-24 × ¾：頭沉到字模後耳滑過的面以下
        A.screw("AS_Screw", .25, .75, (x, YB + .165, z), AY, "fil", through=[lowr], into="FR_FacePlate", parent=lowr, hd=.36, hh=.15)
        A.cut(lowr, yhole((x, z), YL - 1, YB + .165, .185))
        A.pin("AS_EntranceDowel", .125, (x, YB + .03, FR.EAR_PIN_Z), (x, YB + .53, FR.EAR_PIN_Z), through=[lowr, "FR_FacePlate"], parent=lowr)
    for side, tgt in (("L", "MG_FrontGuideBracketL"), ("R", "MG_FrontGuideBracketR")):
        for x, y, z in FR.GUIDE_FIX[side]:  # A-38（左）、H-2290 ¼-24 × 5/8（右）
            A.screw("AS_Screw", .25, .625, (x, gy - .25, z), AY, "fil", through=[lowr], into=tgt if tgt in A.bom else None, parent=lowr, hd=.32)
            A.cut(lowr, yhole((x, z), YL - 1, gy - .25, .165))      # 起子由正面進來：左邊穿過側牆與底板

    # 導片：外形、位置與下端都由 path 的導槽中心線函式決定（字模就是順著它滑下去）；以凸片穿過下板的槽，由上、下鎖桿串住
    xs = W.guide_x()
    tabs, rods = [], []
    r = .055
    for y in (P.MAG_LO[0] - .35, YL + .95):
        p, t, n = on_wall(lo, y)
        c = p + n * (PT + r + .002)
        rods.append(c)
        tabs.append([p - n * .05 - t * .09, p - n * .05 + t * .09, c + n * (r + .018) + t * .09, c + n * (r + .018) - t * .09])
    slot = []
    for x in xs:
        z = W.guide_end(x)[1]
        a, b = cut_wall(lo[1:], z, True), cut_wall(hi[1:], z, True)            # 上端：字模庫下緣之後 .25
        xt = [W.guide_at(x, np.mean(p, 0)) for p in tabs]
        m = g.union(guide_mesh(x, offset(a, -.003), offset(b, .003)), *[g.ex("x", g.ccw(p), q - GT / 2, q + GT / 2) for p, q in zip(tabs, xt)])
        m = g.cut(m, *[g.hole((x - 1, *c), (x + 1, *c), r + .002, 16) for c in rods])
        gd = A.add("AS_Guide", m, at=(x, *rods[1]), bevel=0)
        nt = on_wall(lo, YL + .95)[2]
        A.route(gd, [(0.0, -float(nt[0]), -float(nt[1]))])          # 上板退出後，順著下凸片往前上方抽
        for p, q in zip(tabs, xt):
            pc = np.mean(p, 0)
            slot.append(g.ex("x", g.ccw([pc + (np.array(k) - pc) * 1.12 for k in p]), q - GT / 2 - .004, q + GT / 2 + .004))
    A.cut(lowr, *slot)
    A.cut(up, *slot)
    # 拆法：抽掉上鎖桿後，上板順著凸片的方向（垂直於斜面）往後下方退出；接縫留出這個方向的斜度
    n = on_wall(lo, P.MAG_LO[0] - .35)[2]
    p0, q0 = cut_wall(lo, Z_SPLIT, True)[-1], cut_wall(hi, Z_SPLIT + .66, True)[-1]
    p1 = offset(cut_wall(lo, Z_SPLIT, True), PT)[-1]
    A.cut(lowr, *[g.ex("x", g.ccw([a, b, b + n * .55, a + n * .55]), x0, x1) for a, b, x0, x1 in
                  ((p0, p1, X_LW[0] - 1, X_RW[1] + 1), (q0, p0 + (p1 - p0) * .3, X_LW[0], X_LW[1] + .003), (q0, p0 + (p1 - p0) * .3, X_RW[0] - .003, X_RW[1]))])
    A.route(up, [(0.0, float(n[0]), float(n[1]))])
    for c, nm, L in zip(rods, ("AS_GuideRodUpper", "AS_GuideRodLower"), (15.875, 15.375)):
        x0 = xs[0] - .055                   # 左端停在左側鎖孔（FR.GUIDE_FIX）之右
        A.cut(lowr, g.hole((x0 - .01, *c), (x0 + .5, *c), r + .006))
        A.add(nm, g.cyl((x0, *c), (x0 + L, *c), r, 16, ch=.01), at=(x0, *c), parent=lowr)
        assert x0 + L > xs[-1] + .01 or L < 15.5

    entrance_cover(A, lowr, up, hi)
    return lowr


COV_X = (11.47, 28.65)                      # 入口蓋左、右緣（LINE49）
COV_T = 49.10                               # 上緣（LINE49）
FR_YZ = (-16.25, 51.45)                     # 蓋架轉軸（Z 由 LINE49；Y 由臂長 2.7 吋推得）
HG_X = (12.04, 19.05, 25.70)                # 三支臂下端的 X（C51-1 p.208 圖與 LINE49 一致）


BAR_FIX = (13.20, 25.40)                    # 托條鎖在蓋架上的兩處（C51-1 p.208 圖上靠兩端的孔）


def frame_arm(a, b, side, w=.12, t=.075, r=.42):
    """蓋架的臂：下端 a、上端 b；側面是平滑的曲線，上端在 side＝(左, 右) 為 1 的一側以半徑 r 的凹圓角展開，接進橫桿。"""
    a, b = np.array(a, float), np.array(b, float)
    p = np.array(g.fillet_path([a, a + (0, 0, .30), b], .30))
    s = g.cumlen(p)
    u = np.linspace(0, s[-1], 48)
    p = np.stack([np.interp(u, s, p[:, k]) for k in range(3)], 1)
    ph = np.linspace(0, 2 * np.pi, 24, endpoint=False)
    c, q = np.sign(np.cos(ph)) * np.abs(np.cos(ph)) ** .6, np.sign(np.sin(ph)) * np.abs(np.sin(ph)) ** .6       # 圓角矩形斷面
    rings = []
    for k, x in enumerate(p):
        v = p[min(k + 1, 47)] - p[max(k - 1, 0)]
        n = np.array([0, v[2], -v[1]]) / np.hypot(v[1], v[2])
        d = min(max(r - (s[-1] - u[k] - .08), 0), r)            # 進入圓角的深度；橫桿下緣在上端之下約 .08
        e = r - np.sqrt(max(r * r - d * d, 0))
        v = w - .034 * np.clip(1 - (u[k] - .15) / .5, 0, 1)      # 下端收窄，放進兩個鉸鏈塊之間（間隔 .188）
        wx = np.where(c < 0, v + side[0] * e, v + side[1] * e)
        rings.append(x + np.outer(c * wx, (1, 0, 0)) + np.outer(q * t, n))
    return g.loft(rings)


def entrance_cover(A, lowr, up, hi):
    """入口蓋總成 D-5024：蓋以三個鉸鏈掛在架 D-3548 下，架的兩端繞銷 D-3557 轉；架上另掛橡膠緩衝片 D-4489（C51-1 pp.208–209、LINE49）。"""
    yw = lambda z: float(np.interp(-z, -hi[:, 1], hi[:, 0]))
    ys = (YC - .09, YC)
    fy, fz = FR_YZ
    x0, x1 = COV_X
    A.cut(lowr, g.box(X_LW[0] - 1, X_RW[1] + 1, YL - 2, YC + .004, 44.5, 53))
    # 左支架 D-4571：下端以肩螺絲 G-1194 鎖在側牆往前伸的凸座左面（EP31 p.24、EP5 步驟 33d），上端的孔座托住架的左端
    # 螺絲是頭 5/8、肩 3/8 × .40、螺紋 1/4（C51-1 p.208 圖）；墊圈 E-525 孔 .255（C52 Table 28），套在螺紋段、夾在肩與凸座之間
    by, bz = -17.80, 48.25                  # 轂與螺絲頭離 RE_PawlStopScrew .13 以上：拆蓋時不必先動它
    A.fuse(lowr, g.box(11.14, 11.44, by - .22, by + .24, bz - .24, bz + .24), g.box(11.20, 11.44, by + .1, -17.0, bz - .2, bz + .2))
    arm = g.fillet_path([(10.875, by, bz), (10.875, -17.70, 49.0), (10.95, -17.35, 49.95), (11.165, -16.62, 50.95), (11.165, fy, fz)], .4)
    sp = A.add("AS_CoverSupport", g.cut(g.union(g.sweep(arm, g.circle(0, 0, .135, 16), ref=(1, 0, 0)), g.cyl((10.68, by, bz), (11.07, by, bz), .30, ch=.02),
                                                g.cyl((11.0, fy, fz), (11.33, fy, fz), .22, ch=.02), g.cyl((11.05, -17.0, 50.43), (10.72, -17.0, 50.43), .07, ch=.01)),
                                        g.hole((10.5, by, bz), (11.2, by, bz), .1895)), at=(10.875, by, bz), parent=lowr, bevel=0)
    A.add("AS_CoverSupportWasher", g.cut(g.cyl((11.0765, by, bz), (11.139, by, bz), .21875), g.hole((11, by, bz), (11.3, by, bz), .1275)), at=(11.11, by, bz), parent=lowr, bevel=0)
    m = g.turned((10.505, by, bz), (1, 0, 0), [(0, .28), (.03, .3125), (.173, .3125), (.1731, .1875), (.57, .1875), (.5701, .125), (.92, .125)], 32)
    A.add("AS_CoverSupportScrew", g.cut(m, g.box(10.4, 10.565, by - .03, by + .03, bz - 1, bz + 1)), at=(10.505, by, bz), parent=lowr, bevel=0, kind="screw", axis=(-1.0, 0.0, 0.0))
    A.cut(lowr, g.hole((11.1, by, bz), (11.44, by, bz), .1255))
    # 右端的轉軸耳在側牆上段
    xr = (27.11, 27.42)
    A.fuse(up, g.box(26.52, xr[1], -15.85, -15.45, 51.02, 51.48), g.ex("x", g.hull_circles([(fy, fz, .22), (-15.68, 51.25, .23)]), *xr))
    # 架 D-3548：橫桿、兩端轉軸套、三支彎到蓋上緣的臂；內側兩個小耳掛緩衝片托條
    ey, ez = YC - .25, 48.98
    # 橫桿是扁鑄條：高 .49、兩端降低並收窄成 .35（讓 D-3554 的端頭從上面跨過去）；臂寬 .24，以大圓角接進橫桿（C51-1 p.208 單件圖 81 像素／吋、博物館機右側照）
    bar = g.bow([(11.60, fz - .04), (11.95, fz - .25), (12.45, fz - .28), (12.85, fz - .16), (15.5, fz - .16), (19.05, fz - .16), (22.6, fz - .16), (25.45, fz - .16),
                 (25.85, fz - .28), (26.45, fz - .25), (26.86, fz - .04)], [.42, .35, .35, .49, .49, .49, .49, .49, .35, .35, .42])
    s = [g.ex("y", bar, fy - .12, fy + .11, ch=.03), g.cyl((11.36, fy, fz), (11.74, fy, fz), .26, ch=.03), g.cyl((26.72, fy, fz), (27.07, fy, fz), .26, ch=.03)]
    for x, xt, side in zip(HG_X, (11.88, 19.05, 26.64), ((0, 1), (1, 1), (1, 0))):
        s += [frame_arm((x, ey, ez), (xt, fy, fz - .20), side, r=.42 if side == (1, 1) else .20), g.cyl((x - .09, ey, ez), (x + .09, ey, ez), .12)]
    by0, bz0 = -15.945, 51.44
    s += [g.box(q - .20, q + .20, fy + .05, by0 - .077, bz0 - .36, bz0 + .12, ch=.02) for q in BAR_FIX]      # 托條的座：螺絲由托條背面鎖進來
    fr =A.add("AS_CoverFrame", g.union(*s), at=(xm_c(), fy, fz), parent=sp, bevel=0)
    for a, b, hub, d in ((11.0, 11.74, sp, 11.165), (xr[1], 26.72, up, 27.265)):
        pn = A.pin("AS_CoverFramePin", .25, (a, fy, fz), (b, fy, fz), through=[hub, fr], parent=hub)
        A.cut(pn, ycyl((d, fz), fy - .30, fy - .055, .085))      # 止付螺絲的座孔
        A.screw("AS_Screw", .164, .1875, (d, fy - .245, fz), AY, "set", into=hub, parent=hub)      # D-1535 8-32 × 3/16
    # 蓋板：外形、左緣兩個小缺口、鉸鏈塊的鉚孔
    zs = 44.46
    sol = lambda z: (z - bt(0, COV_N)[1]) / BU[1]
    e0, e1 = bt(sol(COV_Z), COV_N), bt(sol(zs), COV_N)
    xs = x0 + .17                           # 左緣在 Z 46.25 以下往右退一階，Z 42.30 有一個半圓缺口（C51-1 p.208 圖）
    o = g.fillet([(xs, COV_Z), e0, e1, (x1, zs), (x1, COV_T), (x0, COV_T), (x0, 46.25), (xs, 46.25)], [.1, .3, .6, .9, .15, .1, 0, 0])
    cv = A.add("AS_EntranceCover", g.ex("y", o, *ys), at=((x0 + x1) / 2, YC, COV_T), parent=fr, bevel=.015)
    A.cut(cv, yhole((xs, 42.30), YC - 1, YC + 1, .16))
    # 鉸鏈塊 D-3162：方塊加短圓柱，鉚在蓋的正面；銷：中央 D-327 1/8 × 5/8、兩側 D-331 1/8 × 9/16
    for i, x in enumerate(HG_X):
        w = .215 if i == 1 else .185
        bl = []
        for q in (-1, 1):
            c = x + q * (.094 + w / 2)
            bl.append(A.add("AS_CoverHinge", g.union(g.box(c - w / 2, c + w / 2, ey - .12, ys[0] - .001, ez - .12, ez + .12), ycyl((c, ez), ys[0] - .05, YC - .001, .07)), at=(c, ey, ez), parent=cv, bevel=0))
            A.cut(cv, yhole((c, ez), YC - 1, YC + 1, .071))
        L = .625 if i == 1 else .5625
        A.pin("AS_CoverHingePinLong" if i == 1 else "AS_CoverHingePin", .125, (x - L / 2, ey, ez), (x + L / 2, ey, ez), through=[*bl, fr], parent=cv, ch=.01)
    # 緩衝片托條 D-3554、緩衝片總成 D-4489：U 形鋼條（兩端的耳往上鎖在托條）鉚住橡膠片 D-4488，橡膠片順著導片前緣垂到蓋的背後
    # 托條兩端是 T 形頭（C51-1 p.208 D-3554），從橫桿降低的兩端上方跨到前面，緩衝片的耳鎖在它的前端
    head = ((12.17, 12.41), (25.96, 26.20))
    bb = A.add("AS_BufferBar", g.union(g.box(12.30, 26.08, by0 - .075, by0 + .075, bz0 - .11, bz0 + .11), *[g.box(*q, -16.45, by0 + .075, bz0 - .05, bz0 + .20, ch=.02) for q in head]),
               at=(xm_c(), by0, bz0), parent=fr, bevel=0)
    for x in BAR_FIX:
        A.screw("AS_Screw", .112, .3125, (x, by0 + .075, bz0), (0, -1, 0), "round", through=[bb], into=fr, parent=bb, hh=.045)
    w = np.array([(yw(z) - .012, z) for z in np.linspace(50.60, 48.40, 16)])
    rub = g.ex("x", g.ccw([*w, *offset(w, -.055)[::-1]]), 11.83, 28.40)
    rub = g.cut(rub, ycyl((28.0, 51.40), YL - 1, YL + 2, 1.75, n=64))          # 右上角的四分之一圓缺口
    k = w[w[:, 1] > 50.25]
    i0, i1 = offset(k, -.056), offset(k, -.100)
    top = (i0[0] + i1[0]) / 2
    prof = g.thick([top + (top - (i0[-1] + i1[-1]) / 2) * -.25, top + (-.06, .07), (-16.475, 50.86), (-16.475, 51.64)], .040, cap="flat")
    full = g.ccw([*i0[::-1], *i1])
    st = g.union(g.ex("x", full, head[0][0], head[1][1]), *[g.ex("x", prof, a + .02, b - .02) for a, b in head])
    pm = k[len(k) // 2]
    t = k[1] - k[0]
    nn = np.array([t[1], -t[0]]) / np.linalg.norm(t)
    nn = nn if nn[0] < 0 else -nn
    riv = [(pm + nn * .002, pm + nn * .12, x) for x in (12.9, 16.1, 19.3, 22.5, 25.7)]
    st = g.union(st, *[g.cyl((x, *a), (x, *b), .05, 16) for a, b, x in riv])
    bs = A.add("AS_BufferStrip", st, at=(xm_c(), *pm), parent=bb, bevel=0)
    A.add("AS_CoverBuffer", g.cut(rub, *[g.hole((x, *(a - nn * .1)), (x, *(b + nn * .1)), .051) for a, b, x in riv]), at=(xm_c(), *pm), parent=bs, bevel=0)
    for q in head:                          # D-177 4-48 × 3/16
        A.screw("AS_Screw", .112, .1875, (sum(q) / 2, -16.497, bz0 + .075), AY, "round", through=[bs], into=bb, parent=bs, hh=.045)
    # 鎖扣：裝在托架前面，上端壓住蓋的斜邊（LINE49 照片斜邊中段的白色小塊）
    n, a, b = COV_N, LATCH - .17, LATCH + .17
    br = A.add("AS_LatchBracket", g.union(bbox(a, b, -.95, -.62, YC + .008, YB + .018), bbox(a, b, n - .55, -.62, YC + .008, YB - .14), bbox(a, b, n - .55, n - .03, YC - .093, YB - .14)),
               at=(bt(LATCH, -.78)[0], YB, bt(LATCH, -.78)[1]), parent=lowr, bevel=.01)
    for u in (LATCH - .085, LATCH + .085):          # 頭沉入托架，由正面鎖進下板斜邊的座
        c = bt(u, -.785)
        A.screw("AS_Screw", .112, .36, (c[0], YB - .16, c[1]), AY, "fil", through=[br], into=lowr, parent=br, hd=.15, hh=.08)
        A.cut(br, yhole(c, YC - 1, YB - .16, .08))
    c = bt(LATCH, n - .28)
    la =A.add("AS_CoverLatch", g.union(bbox(LATCH - .20, LATCH + .20, n - .55, n + .22, YC - .165, YC - .094), bbox(LATCH - .20, LATCH + .20, n - .55, n - .43, YC - .23, YC - .15)),
               at=(c[0], YC - .13, c[1]), parent=br, bevel=.01)
    A.screw("AS_Screw", .138, .30, (c[0], YC - .165, c[1]), AY, "round", through=[la], into=br, parent=la)
    # 字體名稱條的框：蓋是整片，沒有開孔（C51-1 p.208 D-5024）；五條橫格與兩條直壓條，四條白片由側面插入
    # （LINE49：X 12.42–16.18、Z 44.2–47.95，橫格線在 Z 44.56、45.34、46.16、47.05；華盛頓郵報機同一位置是卡片框）
    y = ys[0]
    zg = [44.54 + .83 * k for k in range(5)]
    A.fuse(cv, *[g.box(12.44, 16.16, y - .05, y + .01, z - .035, z + .035) for z in zg],
           *[g.box(q, q + .22, y - .085, y - .045, 44.20, 47.95) for q in (12.44, 15.94)])
    for k in range(4):
        A.add("AS_FontStrip", g.box(12.46, 16.14, y - .042, y - .002, zg[k] + .040, zg[k + 1] - .040), at=(14.3, y, zg[k] + .4), parent=cv, bevel=0, mat="KeyWhite")


def xm_c():
    return (XA + XB) / 2


# ── 2 輸送帶與兩個輪 ─────────────────────────────────────────────
BY = (YL - P.BELT_W / 2, YL + P.BELT_W / 2)


def spoke_wheel(c, r, y0, y1, hub, bore, hy):
    """三輻輪：薄輪緣、三支梯形輻、輪轂（C51 p.230 D-3245）。"""
    ym = (y0 + y1) / 2
    s = [g.ex("y", g.circle(*c, r, 96), y0, y1, [g.circle(*c, r - .14, 72)]), ycyl(c, *hy, hub)]
    for a in (90, 210, 330):
        q = [(*pol(hub * .6, a, c), .26), (*pol(r - .08, a, c), .17)]
        s.append(g.ex("y", g.hull_circles([(x, z, k) for x, z, k in q], 20), ym - .09, ym + .09))
    m = g.union(*s)
    m = g.common(m, ycyl(c, y0 - 1, y1 + 1, r))
    return g.cut(m, yhole(c, hy[0] - 1, hy[1] + 1, bore))


def belt(A, lowr):
    # 三輪皮帶：主動輪 → 上帶 → 惰輪 → 張力輪（帶的外側，反向繞） → 主動輪（EP31 Fig. 12、步驟 152）
    sg = P.belt_loop(P.BELT_C)[1]
    rt = P.BELT_TENSION[2]
    h = P.BELT_T / 2 - .003

    def loop(e):
        """中線往外 e 的封閉輪廓；貼著輪面的那一側以外切折線避免切進輪緣。"""
        def wrap(c, p, q, r, s, k):
            a0, a1 = ang(c, p), ang(c, q)
            a1 = a0 + s * ((s * (a1 - a0)) % 360)
            f = 1 / math.cos((a1 - a0) / k / 2 * D) if s * e > 0 else 1.0
            return [pol(r * f, a0 + (a1 - a0) * i / k, c) for i in range(k + 1)]
        rm = R1 + P.BELT_T / 2
        return g.ccw(wrap(C2, sg[0][1], sg[1][0], rm + e, -1, 40) + wrap(C3, sg[1][1], sg[2][0], rt + P.BELT_T / 2 - e, 1, 20)
                     + wrap(C1, sg[2][1], sg[0][0], rm + e, -1, 48))
    q = bt(6, 0)
    A.add("AS_Belt", g.ex("y", loop(h), *BY, [loop(-h)]), at=(q[0], YL, q[1]), parent="AS_BeltPlate", bevel=0)

    # 張力輪、軸柱與托座：托座鎖在入口下板右下端的背面（D-5454 屬組字入口，C51-1 p.204–205）
    x, z = C3
    yb = YB + .28                           # 下板背面
    pads = ((25.55, 45.93), (26.15, 45.93))
    s = [g.ex("y", g.hull_circles([(x, z, .34), *[(a, b, .24) for a, b in pads]], 24), yb + .002, yb + .22), ycyl(C3, YB + .10, yb + .30, .30)]
    tb = A.add("AS_TensionBracket", g.union(*s), at=(x, yb, z), parent=lowr, bevel=.015)
    for a, b in pads:                       # 由正面鎖入：頭沉在下板裡，在惰輪後面
        A.screw("AS_Screw", .25, .375, (a, YB + .13, b), AY, "fil", through=[lowr], into=tb, parent=tb, hd=.36, hh=.12)
        A.cut(lowr, yhole((a, b), YL, YB + .13, .185))
    ts = A.add("AS_TensionStud", g.union(ycyl(C3, BY[0] - .10, BY[0] - .03, .34), ycyl(C3, BY[0] - .05, yb + .30, .1875)), at=(x, YL, z), parent=tb, bevel=0)
    A.cut(tb, yhole(C3, YL, YL + 2, .189))
    w = g.cut(g.union(ycyl(C3, BY[0], BY[1], rt), ycyl(C3, BY[0] - .025, YB + .08, .32)), yhole(C3, YL - 1, YL + 1, .1895),
              *[g.ring([(a, .36), (a, rt - .12), (b, rt - .12), (b, .36)], (x, YL, z), AY, 64) for a, b in ((-.6, -.10), (.10, .6))])
    tp = A.add("AS_TensionPulley", w, at=(x, YL, z), parent=ts, bevel=0)
    vt = 6 * P.BELT_RPM * (R1 + P.BELT_T / 2) / (rt + P.BELT_T / 2)
    A.drive(tp, "ry", "drive", lambda t: vt * t, ONE, extend=True)
    A.turn(tp, AY)

    # 支撐板：角鋼形，托住上帶，鎖在入口下板的斜邊（C51 p.202、205）
    L = 14 + 15 / 64
    a = (P.BELT_C - L) / 2
    n1 = -P.BELT_T - .004                   # 皮帶內面之下
    q = [bt(a, n1 - .105), bt(a + L, n1 - .105), bt(a + L, n1), bt(a, n1)]
    f = [bt(a + .3, -.53), bt(a + L - .8, -.53), bt(a + L - .5, n1 - .01), bt(a, n1 - .01)]
    pl = g.union(g.ex("y", q, YL - .24, YB - .002), g.ex("y", f, YB - .092, YB - .002))
    A.add("AS_BeltPlate", pl, at=(bt(a, 0)[0], YB, bt(a, 0)[1]), parent=lowr, bevel=.008)

    y0, y1 = BY
    it = A.add("AS_IdlerPulley", spoke_wheel(C2, R1, y0, y1, .46, .252, (y0 - .02, y1 + .02)), at=(C2[0], YL, C2[1]), bevel=.008)
    A.drive(it, "ry", "drive", lambda s: -6 * P.BELT_RPM * s, ONE, extend=True)
    A.turn(it, AY)
    # 軸柱：前端帽、輪軸段、壓在下板前面的肩、穿過調整槽的 3/8 螺紋段與螺帽（LMP Fig. 3-5）
    ya = y0 - .125
    sh = YB - ya
    prof = [(0, .36), (.09, .36), (.0901, .25), (sh - .002, .25), (sh - .0019, .1875), (sh + .597, .1875)]      # 後端不碰 MG_LeverSupport 的正面（Y −16.0）
    st = A.add("AS_IdlerStud", g.turned((C2[0], ya, C2[1]), AY, prof, 32), at=(C2[0], YB, C2[1]), parent=lowr, bevel=0)
    bore = yhole(C2, YL, YL + 2, .1885)
    A.add("AS_IdlerWasher", g.cut(ycyl(C2, YB + .282, YB + .407, .375, ch=.008), yhole(C2, YL, YL + 2, 13 / 64)), at=(C2[0], YB + .3, C2[1]), parent=st, bevel=0)      # D-107：孔 13/32、外徑 3/4、厚 1/8（C52 p.163 Table 28）
    A.add("AS_IdlerNut", g.cut(g.nut_ring((C2[0], YB + .408, C2[1]), AY, .1875, .18, .28), bore), at=(C2[0], YB + .4, C2[1]), parent=st, bevel=0)      # E-165
    u = BU * .55                            # 張力調整槽，與皮帶直線平行
    A.cut(lowr, g.ex("y", g.hull_circles([(C2[0] - u[0], C2[1] - u[1], .192), (C2[0] + u[0], C2[1] + u[1], .192)], 24), YL, YL + .75))


# ── 3 組字座、傳動齒輪、星輪 ─────────────────────────────────────
TG = P.AS_GEARS                             # 皮帶輪齒輪、複合齒輪大／小、惰輪一、惰輪二、星輪小齒輪
RG = [t / P.AS_GEAR_DP / 2 for t in TG]
CI, CJ, CK = P.AS_AXES[1:4]                 # 複合齒輪、惰輪一、惰輪二的軸
YD = P.BELT_ASM_Y                           # 圓皮帶、固定輪的平面
YE = YD + .32                               # 空轉輪的平面：軸的最後端（C51-1 p.229 背面照）
YG = (YD - .67, YD - .51)                   # 前排齒輪（複合小齒、兩惰輪、星輪小齒輪）：緊接面板背面
YH = (YD - .49, YD - .33)                   # 後排齒輪（皮帶輪齒輪、複合大齒）：在固定輪前方
BS = at(C1, 2.03, .97)                      # 撥叉桿軸：開關鈕 (16.08, 37.29)，四張照片交會（notes/14）


def mesh_rot(ca, ra, ta, cb, tb):
    """齒輪 a（第 0 齒在 ra 度）與 b 在連心線上嚙合時，b 第 0 齒的角度。"""
    f = ang(ca, cb)
    return f + 180 + ((f - ra) % (360 / ta)) * ta / tb + 180 / tb


def spur(c, T, rot, y, bore, hub=None):
    m = g.ex("y", [(c[0] + x, c[1] + z) for x, z in g.gear_profile(T, P.AS_GEAR_DP, backlash=.006, rot=rot * D)], *y)
    if hub:
        m = g.union(m, ycyl(c, *hub))
    return g.cut(m, yhole(c, y[0] - 1, y[1] + 2, bore))


def star_mesh():
    """四臂星輪。臂尖在第 k·90 度、半徑 .499；臂往前彎成勺形：字模站定時，前一支臂（207 度）要從右下角下方繞過。"""
    pts = []
    for k in range(P.STAR_ARMS):
        for r, a in SF.ARM:                 # 間隔楔尾端的路徑由同一個外形解出
            pts.append(pol(r, 90 * k + a, STAR))
    m = g.union(g.ex("y", pts, YL - .27, YL + .27), ycyl(STAR, YL + .2, YL + .40, .143), ycyl(STAR, YL + .387, YL + .58, .20))      # 轂的前段收細：升降架下軌右端由旁邊升上去
    s = .102
    return g.cut(m, g.box(STAR[0] - s, STAR[0] + s, YL + .405, YL + .7, STAR[1] - s, STAR[1] + s), yhole(STAR, YL - 1, YL + 1, .058))


def grooved(yc, bore, hub):
    """圓皮帶輪：半圓底槽（節圓 3.00）、兩側腹板減薄（C51 p.230 D-1896、D-6653）。"""
    r, q, rp = 1.64, .132, P.ASM_PULLEY_D[1] / 2
    prof = [(-.15, bore), (-.15, r), (-.137, r)] + [(-q * math.cos(a * D), rp - q * math.sin(a * D)) for a in np.linspace(0, 180, 13)] + \
        [(.137, r), (.15, r), (.15, bore)]
    w = g.ring(prof, (C1[0], yc, C1[1]), AY, 96)
    for a, b in ((-.4, -.07), (.07, .4)):
        w = g.cut(w, g.ring([(a, hub), (a, 1.22), (b, 1.22), (b, hub)], (C1[0], yc, C1[1]), AY, 64))
    return w


def drive_train(A):
    # 組字座（C51 p.230 D-6435）：上緣沿輸送帶，右上耳座承接撥叉桿
    xr = C1[0] + 1.4
    o = [at(STAR, -.10, -1.48), at(C1, 2.15, -2.57), at(C1, 2.15, .58), at(BS, .55, -.54), at(BS, .55, .46), at(BS, -.1, .66),
         (xr, bline(xr, -.60)), (STAR[0] + .58, bline(STAR[0] + .58, -.60)), at(STAR, .28, .38), (EX1 + .015, STAR[1] + .38), (EX1 + .015, STAR[1] - .5)]      # 左緣在升降架右端之外
    s = [g.ex("y", g.fillet(o, [.15, .3, .3, .2, .3, .2, .3, .1, .1, .05, .05]), YB, FY[0]),
         ycyl(STAR, FY[0] - .02, YG[0] - .14, .275),        # 星輪軸承筒，穿過面板；前端不可超過組字座背面太多，升降架後板從旁邊通過
         ycyl(CI, FY[0] - .05, YH[1] + .06, .1875),        # 複合齒輪與兩惰輪的軸柱（D-3019、D-3024，壓入組字座，視為一體）
         *[ycyl(c, FY[0] - .05, YG[1] - .002, .1875) for c in (CJ, CK)],
         ycyl(BS, FY[0] - .05, FY[0] + .25, .30)]
    top = (15.50, 38.48)                    # 右上耳座的板螺絲孔：C51-1 p.230 D-6435 圖，以驅動軸孔與撥叉桿孔的距離換算
    s.insert(1, g.ex("y", g.hull_circles([(*top, .34), (top[0] + .1, top[1] - .9, .34)], 24), YB, FY[0]))
    blk = A.add("AS_Block", s[0], at=(STAR[0], FY[0], STAR[1]), bevel=.015)
    A.fuse(blk, *s[1:])
    A.screw("AS_Screw", .375, .75, (top[0], YB + .20, top[1]), AY, "fil", through=[blk], into="FR_FacePlate", parent=blk, hd=.54, hh=.18)     # D-31 3/8-16 × ¾
    A.cut(blk, yhole(top, YL, YB + .20, .275))
    low = (12.95, 33.30)                    # I-3207 ¼-24 × 5/8；下方螺絲與定位銷 D-218 的位置圖上看不清楚，C
    A.screw("AS_Screw", .25, .625, (low[0], YB + .16, low[1]), AY, "fil", through=[blk], into="FR_FacePlate", parent=blk, hh=.14)
    A.cut(blk, yhole(low, YL, YB + .16, .20))
    for c in ((12.30, 33.25), (14.80, 38.15)):
        A.pin("AS_BlockDowel", .125, (c[0], FY[0] - .25, c[1]), (c[0], FY[0] + .25, c[1]), through=[blk, "FR_FacePlate"], parent=blk)
    A.cut(blk, yhole(STAR, YL, YG[0], .172), yhole(STAR, YL, YL + .60, .215), yhole(C1, YL, FY[1], .252), yhole(BS, YL, FY[1], .190))
    a, b = FY[0] - .4, FY[1] + .3
    A.cut("FR_FacePlate", yhole(STAR, a, b, .29), yhole(STAR, YG[0] - .13, b, .44), *[yhole(c, a, b, .20) for c in (CI, CJ, CK)],
          yhole(C1, a, b, .27), yhole(BS, a, FY[0] + .3, .32), yhole(BS, a, b, .20))

    # 皮帶輪軸：前端皮帶輪，後端由前往後是齒輪、固定輪、空轉輪、墊圈（C51-1 p.229 背面照）
    sh = A.add("AS_PulleyShaft", ycyl(C1, YL - .32, YE + .155, .25, ch=.02), at=(C1[0], YL, C1[1]), bevel=0)
    A.drive(sh, "ry", "drive", lambda t: -6 * P.BELT_RPM * t, ONE, extend=True)
    A.turn(sh, AY)
    A.add("AS_BeltPulley", spoke_wheel(C1, R1, *BY, .42, .252, (BY[0] - .05, YB - .012)), at=(C1[0], YL, C1[1]), bevel=.008)
    A.add("AS_PulleyGear", spur(C1, TG[0], 0, YH, .252, (YH[1] - .02, YD - .151, .42)), at=(C1[0], YH[0], C1[1]), bevel=0)
    A.add("AS_TightPulley", grooved(YD, .252, .42), at=(C1[0], YD, C1[1]), bevel=0)
    A.add("AS_LoosePulley", grooved(YE, .255, .42), at=(C1[0], YE, C1[1]), parent=blk, bevel=0)
    wa = A.add("AS_PulleyWasher", ycyl(C1, YE + .156, YE + .206, .40, ch=.008), at=(C1[0], YE + .18, C1[1]), parent=sh, bevel=0)
    # 油孔（General Maintenance Part II：驅動輪背面有油孔；升降架升起時露出星輪軸的油孔）
    A.oil("AS_LoosePulley", (C1[0], YE + .11, C1[1] + .42), (0, 0, 1), .0625, .25)
    A.oil(blk, (C1[0], YB, C1[1] + .50), (0, -.8, .6), .125, .43)          # 驅動軸前軸承：由組字座正面斜鑽到軸面，從驅動輪的輪輻之間注油（潤滑圖 120 號）
    # 星輪軸襯套 D-3013（C51-1 p.232；同頁組 D-5662 註明 oilite）：由後面壓入組字座的軸承筒，油孔通到軸面
    A.cut(blk, yhole(STAR, YL + .604, YL + 3, .2125))
    bu = A.add("AS_StarBushing", g.cut(ycyl(STAR, YL + .605, YG[0] - .142, .212),yhole(STAR, YL, YL + 3, .172)), at=(STAR[0], YL + .605, STAR[1]), parent=blk, bevel=0)
    A.oil(blk, (STAR[0] + .06, YB + .30, STAR[1] + .38), (0, 0, 1), .125, .30)
    A.cut(bu, g.hole((STAR[0] + .06, YB + .30, STAR[1] + .10), (STAR[0] + .06, YB + .30, STAR[1] + .5), .0625))
    A.screw("AS_Screw", .164, .375, (C1[0], YE + .206, C1[1]), (0, -1, 0), "flat", through=[wa], into=sh, hd=.25)

    # 齒輪系：皮帶輪齒輪 → 複合齒輪大齒‖小齒 → 惰輪一 → 惰輪二 → 星輪小齒輪；四次外嚙合，星輪與皮帶輪同向
    w = 6 * P.STAR_RPM
    ri = mesh_rot(C1, 0, TG[0], CI, TG[1])
    m = g.union(spur(CI, TG[2], 0, YG, .190), spur(CI, TG[1], ri, YH, .190, (YG[1] - .01, YH[0] + .01, .42)))
    it = A.add("AS_IntermediateGear", m, at=(CI[0], YG[0], CI[1]), bevel=0)
    A.drive(it, "ry", "drive", lambda t: 6 * P.BELT_RPM * TG[0] / TG[1] * t, ONE, extend=True)
    A.turn(it, AY)
    rj = mesh_rot(CI, 0, TG[2], CJ, TG[3])
    rk = mesh_rot(CJ, rj, TG[3], CK, TG[4])
    for i, (c, r, s) in enumerate(((CJ, rj, -1), (CK, rk, 1))):
        q = A.add("AS_IdlePinion", spur(c, TG[3 + i], r, YG, .190), at=(c[0], YG[0], c[1]), parent=blk, bevel=0, idx=i + 1)
        A.drive(q, "ry", "drive", lambda t, s=s: s * w * t, ONE, extend=True)
        A.turn(q, AY)
    # 星輪軸總成：小齒輪由彈簧壓在摩擦片上，摩擦片鎖在軸上（LMP Fig. 1-5 的 3、5、6、7）
    # 小齒輪永遠隨齒輪轉；間隔楔落下擋住星輪臂時，摩擦片打滑，星輪軸落後（path.star_slip）
    x, z = STAR
    y0 = YL + .42
    y1 = y0 + 2.215                         # D-6596 全長 A
    c0 = YG[1] + .50
    sm = [ycyl(STAR, YL + .59, y1, .170), g.box(x - .10, x + .10, y0, YL + .62, z - .10, z + .10), ycyl(STAR, c0, c0 + .09, .30)]
    ss = A.add("AS_StarShaft", g.union(*sm), at=(x, YL, z), bevel=0)
    A.drive(ss, "ry", "drive", lambda t: -w * t, ONE, extend=True)
    A.drive(ss, "ry", "kbd", lambda t: -W.star_slip(t), W.star_knots())
    A.turn(ss, AY)
    A.add("AS_StarWheel", star_mesh(), at=(x, YL, z), bevel=0)
    pn = A.add("AS_StarPinion", spur(STAR, TG[5], mesh_rot(CK, rk, TG[4], STAR, TG[5]), (YG[0], YG[1] - .003), .173), at=(x, YG[0], z), parent=blk, bevel=0)
    A.drive(pn, "ry", "drive", lambda t: -w * t, ONE, extend=True)
    A.turn(pn, AY)
    A.add("AS_FrictionDisk", g.cut(ycyl(STAR, YG[0] - .11, YG[0] - .003, .40, ch=.01), yhole(STAR, YG[0] - 1, y1, .1705)), at=(x, YG[0], z), bevel=0)
    A.route("AS_FrictionDisk", [(0, .35, 0), (.7, 0, .7)])        # 往後退出面板背面的沉孔，再往右上抽走；正後方 .5 吋就是傳送桿 DL_Lever
    A.spring("AS_FrictionSpring", ss, (x, c0 - .002, z), "AS_StarPinion", (x, YG[1] + .002, z), .50, .10, 1, {}, ends="closed")
    A.gear("AS_PulleyGear", "AS_IntermediateGear", TG[0], TG[1], RG[0], RG[1], AY, AY)
    A.gear("AS_IntermediateGear", "AS_IdlePinion_001", TG[2], TG[3], RG[2], RG[3], AY, AY)
    A.gear("AS_IdlePinion_001", "AS_IdlePinion_002", TG[3], TG[4], RG[3], RG[4], AY, AY)
    A.gear("AS_IdlePinion_002", "AS_StarPinion", TG[4], TG[5], RG[4], RG[5], AY, AY)
    A.touch("AS_StarWheel", "MG_Matrix", "星輪臂把字模推入升降架", .05)
    A.touch("AS_StarWheel", "AS_SBSleeve", "星輪臂把間隔楔推入升降架", .05)
    A.touch("AS_StarWheel", "AS_SBWedge", "星輪臂把間隔楔推入升降架", .05)
    drive_belt(A, blk)
    return blk


# ── 4 圓皮帶與撥叉 ───────────────────────────────────────────────
def tangent():
    """圓皮帶兩輪的外公切線：(中心連線角, 錐角)。"""
    a, b = np.array(C1), np.array(P.ASM_SHAFT)
    d = float(np.linalg.norm(b - a))
    return ang(a, b), math.degrees(math.asin((P.ASM_PULLEY_D[0] - P.ASM_PULLEY_D[1]) / 2 / d))


def drive_belt(A, blk):
    f, k = tangent()
    r1, r2 = P.ASM_PULLEY_D[1] / 2 - .009, P.ASM_PULLEY_D[0] / 2           # 槽底半徑 .132、皮帶 .122：皮帶坐到固定輪的槽底
    c2 = P.ASM_SHAFT
    a0, a1 = f + 90 + k, f + 270 - k
    A.touch("AS_DriveBelt", "AS_TightPulley", "圓皮帶繃緊在輪槽裡，靠摩擦帶動", .10)
    A.touch("AS_DriveBelt", "DR_AssemblerPulley", "圓皮帶繃緊在輪槽裡，靠摩擦帶動", .10)
    pts = [pol(r1, a, C1) for a in np.linspace(a0, a1, 40)] + [pol(r2, a, c2) for a in np.linspace(a1, a0 + 360, 48)]
    # 實機是一條；另一端繞在傳動組的輪上，拆解時分成兩段（接縫在兩股直線的中點），各包住一個輪子
    hi, lo = (np.array(pts[87]) + pts[0]) / 2, (np.array(pts[39]) + pts[40]) / 2

    def loose(v):                           # 拆裝時皮帶鬆開：整圈由兩輪心的連線往外撐，離開輪槽
        a, b = np.array(C1), np.array(c2)
        q = v[:, [0, 2]]
        t = np.clip((q - a) @ (b - a) / ((b - a) @ (b - a)), 0, 1)
        w = q - (a + t[:, None] * (b - a))
        out = v.copy()
        out[:, [0, 2]] += w / np.maximum(np.linalg.norm(w, axis=1), 1e-6)[:, None] * .32
        return out
    for i, (q, c) in enumerate((([hi, *pts[:40], lo], (C1[0] - r1, C1[1])), ([lo, *pts[40:], hi], (c2[0] + r2, c2[1])))):
        q = [np.array(p, float) for p in q]
        for a, b in ((0, 1), (-1, -2)):
            q[a] = q[a] + (q[b] - q[a]) * .003 / np.linalg.norm(q[b] - q[a])
        A.snap(A.add("AS_DriveBelt", g.sweep([(p[0], YD, p[1]) for p in q], g.circle(0, 0, .122, 12), ref=(0, 1, 0)), at=(c[0], YD, c[1]), parent=None, bevel=0, idx=i + 1), loose)
    x, z = BS
    p, q = pol(r1, a0, C1), pol(r2, a0, c2)
    zb = float(np.interp(x, [p[0], q[0]], [p[1], q[1]]))
    # 撥叉桿 D-3242：前端是開關鈕，靠鋼珠與彈簧停在「接上」「脫開」兩個位置；撥叉 D-1973 以銷 D-181 固定在後端
    yp = YD - .44                           # 固定銷
    rod = A.add("AS_ShifterRod", g.union(ycyl(BS, YL - 1.10, YD - .28, .1875, ch=.02), ycyl(BS, YL - 1.28, YL - 1.04, .42, ch=.05)), at=(x, FY[0], z), parent=blk, bevel=0, handle=1)
    lp = (x, z - .42)                       # 定位銷 B-338：不讓撥叉轉動
    s = [ycyl(BS, YD - .60, YD - .27, .31), g.ex("y", g.hull_circles([(*BS, .20), (*lp, .14)], 20), YD - .60, YD - .40),
         g.box(x - .15, x + .15, YD - .36, YD - .26, z - .1, zb),
         g.box(x - .22, x + .22, YD - .30, YD + .26, zb - .30, zb - .15),
         g.box(x - .22, x + .22, YD - .30, YD - .15, zb - .30, zb + .22), g.box(x - .22, x + .22, YD + .15, YD + .26, zb - .30, zb + .22)]
    fk = A.add("AS_BeltShifter", g.union(*s), at=(x, yp, z), parent=rod, bevel=.01)
    A.cut(fk, yhole(BS, YD - 1, YD - .268, .189))
    A.pin("AS_ShifterPin", .125, (x - .3125, yp, z), (x + .3125, yp, z), through=[fk, rod], parent=fk)
    A.pin("AS_ShifterGuidePin", .15625, (lp[0], YD - 1.285, lp[1]), (lp[0], YD - .41, lp[1]), through=[fk], parent=fk)
    y1, yb = FY[1] + .02, FY[1] - .22       # 珠掣的平面（面板的窗裡）
    A.fuse(blk, g.ex("y", g.hull_circles([(*BS, .30), (*lp, .16)], 24), FY[0] - .05, y1 - .10), g.cyl((x + .1, yb, z), (x + .78, yb, z), .16))
    A.cut(blk, yhole(BS, YL, FY[1] + .5, .190), yhole(lp, FY[0] + .05, FY[1] + .5, .080), g.hole((x, yb, z), (x + .9, yb, z), .080))
    for d in (0, YD - YE):                  # 兩個停留位置的環槽
        A.cut(rod, g.ring([(-.07, .148), (.07, .148), (.07, .25), (-.07, .25)], (x, yb + d, z), AY, 40))
    bl = A.add("AS_ShifterBall", g.sphere((x + .2275, yb, z), .078), at=(x + .2275, yb, z), parent=blk, bevel=0)
    A.screw("AS_Screw", .19, .12, (x + .78, yb, z), (-1, 0, 0), "set", into=blk, parent=blk)
    A.spring("AS_ShifterSpring", blk, (x + .307, yb, z), blk, (x + .658, yb, z), .115, .018, 8, {}, ends="closed")
    A.touch("AS_ShifterSpring", "AS_ShifterBall", "彈簧壓著鋼珠", .05)


# ── 5 滑槽：軌、彈簧片、彈片、擋止片、組字器蓋板 ─────────────────
def lane(d, u0, zend):
    """字模右面滑過的曲線往內（右下）偏 d 的點列，由皮帶側到升降架端；最後垂直延伸到 zend。"""
    c = T0 + W.BELT_DIR * W.CHUTE_L - BN * W.CHUTE_R
    out = [bt(u0, -d), bt(-W.CHUTE_L, -d)]
    for a in np.linspace(90 + P.BELT_ANGLE, 180, 25)[1:]:
        out.append(pol(W.CHUTE_R - d, a, c))
    return out + [(out[-1][0], zend)]


def flight_top(xs):
    """皮帶與滑槽段中，所有槽道的字模掃過範圍的上緣 Z(x)。"""
    zm = np.full(len(xs), -99.0)
    for ch in sorted({*range(0, P.CH_N, 6), *[c for c in P.DEMO_CHANNELS if c], P.CH_N - 1, 31}):
        w = P.mat_w(ch)
        for t in np.linspace(W._fall(ch)[0].t, W._ride(ch)[3], 140):
            q = W.drop_pose(ch, t)
            c, s = math.cos(q[4] * D), math.sin(q[4] * D)
            v = [(q[0] + a * c + b * s, q[2] - a * s + b * c) for a, b in ((-w, 0), (0, 0), (0, P.MAT_H), (-w, P.MAT_H))]
            for (xa, za), (xb, zb) in zip(v, v[1:] + v[:1]):
                if abs(xa - xb) > 1e-9:
                    u = (xs - xa) / (xb - xa)
                    ok = (u >= 0) & (u <= 1)
                    zm[ok] = np.maximum(zm[ok], (za + u * (zb - za))[ok])
    return zm


def swing(arr0, arr1):
    """每次有字模經過時讓開的進度（0–1）與取樣點：到站前 arr0 秒已讓開、到站後 arr1 秒開始彈回。"""
    s = demo.schedule()
    dt = .008

    def f(t):
        return max(min(1.0, max(0.0, (t - a + arr0 + dt) / dt), max(0.0, (a + arr1 + dt - t) / dt)) for a in s["arrive"])
    xs = [0.0, s["kbd_end"]] + [t for a in s["arrive"] for t in (a - arr0 - dt, a - arr0, a + arr1, a + arr1 + dt)]
    return f, xs


def chute(A, blk, lowr):
    fr, bk = (YL - .400, YL - .290), (YL + .290, YB)
    za = P.Z_ASM
    o = g.ccw(lane(.026, .5, za - .08) + [at(STAR, -.04, -.62), at(STAR, .78, -.62), at(STAR, 1.28, .45), bt(.2, -.42)])
    sp = at(STAR, .94, .72)                 # 前、後軌之間的隔塊（D-5016）
    b = A.add("AS_ChuteRailBack", g.union(g.ex("y", o, *bk), ycyl(sp, fr[1], bk[0] + .05, .24)), at=(sp[0], YB, sp[1]), parent=blk, bevel=0)
    A.cut(b, yhole(STAR, YL, YL + 1, .215))
    ft = A.add("AS_ChuteRailFront", g.ex("y", o, *fr), at=(sp[0], fr[1], sp[1]), parent=blk, bevel=0)
    end = g.box(EX1 - 2, EX1 + .012, YL - 2, YL + 2, za - 2, za + 3)        # 左端收在升降架右端之外
    A.cut(b, end)
    A.cut(ft, end)
    A.screw("AS_Screw", .19, .60, (sp[0], fr[0], sp[1]), AY, "flat", through=["AS_ChuteRailFront"], into=b)
    # 彈簧片：貼在軌面上，字模實際滑過的面
    up, dn = lane(.004, .45, za - .04), lane(.024, .45, za - .04)
    for i, (y, p) in enumerate(((fr, "AS_ChuteRailFront"), (bk, "AS_ChuteRailBack"))):
        q = A.add("AS_ChuteRailSpring", g.ex("y", g.ccw(up + dn[::-1]), y[0] + .002, y[1] - .002), at=(up[2][0], sum(y) / 2, up[2][1]),
                  parent=p, bevel=0, idx=i + 1)
        A.cut(q, end)

    # 彈片：沿字模掃過範圍的上緣；夾在間隔楔落道（長板外面 11.332）與第 0 槽落下的字模（11.63）之間，
    # 上端往後伸到入口下板的左緣，由左側鎖入
    xe = STAR[0] + .60                      # 下板的左緣
    xs = np.linspace(SBX[1] + .040, xe - .060, 9)
    zf = np.maximum(flight_top(xs), np.maximum(flight_top(xs - .04), flight_top(xs + .04))) + .02
    zf = np.maximum.accumulate(zf)
    zm = zf[-1] + 1.15
    f = [*zip(xs, zf), (xs[-1], zm)]
    n = np.gradient(np.array(f), axis=0)
    n /= np.linalg.norm(n, axis=1, keepdims=True)
    q = np.array(f) + np.stack([-n[:, 1], n[:, 0]], 1) * .025
    x0 = xs[-1]
    m = [g.ex("y", g.ccw([*f, *map(tuple, q[::-1])]), YL - .34, YL + .34),
         g.box(x0, x0 + .026, YL + .30, YB + .26, zm - .45, zm)]
    fgr = A.add("AS_ChuteFinger", g.union(*m), at=(x0, YB, zm - .2), parent=lowr, bevel=0)
    A.fuse(lowr, g.box(x0 + .027, xe + .05, YB + .003, YB + .275, zm - .47, zm + .02))
    for dz in (.10, .34):
        A.screw("AS_Screw", .112, .25, (x0, YB + .14, zm - dz), (1, 0, 0), "fil", through=[fgr], into=lowr, parent=fgr)

    # 擋止彈片：尖端伸進後耳的路徑 1/32，防止字模彈回滑槽；字模經過時被推開
    px, zc = STAR[0] + .58, STAR[1] + .485
    piv = (px, YB + .055)
    ye = YL + P.MAT_EARS / 2 - 1 / 32
    ps = [piv, (px - .60, YB + .035), (W.STAND_X + .105, ye + .012), (W.STAND_X + .035, ye + .011)]
    it = A.add("AS_CatchSpring", g.union(g.ex("z", g.thick(ps, .022), zc - .055, zc + .055), ycyl((px, zc), piv[1] - .011, piv[1] + .011, .10)), at=(*piv, zc), parent=blk, bevel=0)
    A.cut(it, g.hole((px, YB - .1, zc), (px, YB + .2, zc), .066))
    A.screw("AS_Screw", .112, .20, (px, piv[1] - .020, zc), AY, "pan", into=blk, parent=blk, hh=.03, hd=.19)      # B-217
    fn, ts = swing(.016, .002)
    A.drive(it, "rz", "kbd", lambda t: -4.2 * fn(t), ts)
    A.turn(it, (0, 0, 1))
    w = g.box(STAR[0] - .42, px - .13, YL + .28, YB + .115, zc - .095, zc + .095)
    end = g.box(px - .131, px + .13, YL + .28, piv[1] + .019, zc - .13, zc + .13)        # 根部的座
    A.cut(blk, w, end)
    A.cut(b, w, end)
    A.cut("AS_ChuteRailSpring_002", w)

    covers(A, blk)


def covers(A, blk):
    """正面的兩片護板（LINE49 正面照；C51-1 p.220、p.230，C51-2 p.238）。"""
    # 面板右段的大護板 D-4425：斜邊沿輸送帶、中段缺口讓開蓋鎖扣；右緣、下緣折邊靠在面板上
    x0, x1, z0, z1 = C1[0] + 1.35, FR.FP_X[1] - .58, 33.98, C3[1] + .65          # 下緣停在滑座後面（EP31 Fig. 12：D-54 與右邊兩個空孔都露在下緣以下）
    n = -.64
    xa = float(np.interp(z1, [bline(x0, n), bline(C2[0], n)], [x0, C2[0]]))
    uu = lambda x: (x - T0[0] - BN[0] * n) / BU[0]
    o = [(x0, z0), (x1, z0), (x1, z1), (xa, z1), bt(uu(xa) - .6, n), bt(LATCH + .20, n), bt(LATCH + .20, -.98), bt(LATCH - .20, -.98), bt(LATCH - .20, n), (x0, bline(x0, n))]        # 缺口讓鎖扣托架的根部通過
    yf, yk = YB - .065, YB - .003
    s = [g.ex("y", g.fillet(o, [.2, .3, .3, .2, 0, 0, .08, .08, 0, .1]), yf, yk),
         g.box(x1 - .08, x1, yf + .005, FY[0], 34.75, C3[1] - 1.15), g.box(x0 + 1.9, 24.05, yf + .005, FY[0], z0 + .01, z0 + .09)]
    # 左上的三角形板面往前折一階，讓開後面的入口下板與它的定位銷：斜面寬 .33、外角 (22.2, 39.8) 尖、內角圓
    # （EP31 Fig. 12、LINE49 與博物館機正面照；水平那段斜面最暗，表示朝下）。高度量不到，取前面輸送帶容得下的 .055 C
    rx, rz, w, dp = 22.04, 39.96, .165, -.055

    def step(c, r, y):                                          # 折階的一圈邊線：右下角以半徑 r 圓角，往左上開到板外
        a = np.radians(np.linspace(-90, 0, 17))
        p = [(15.0, rz - c), *zip(rx + c - r + r * np.cos(a), rz - c + r + r * np.sin(a)), (rx + c, 47.0), (15.0, 47.0)]
        return np.array([(u, y, v) for u, v in p])
    ro, ri = step(w, .05, 0), step(-w, .80, dp)
    tray = g.loft([ro + (0, yk, 0), ro + (0, yf, 0), ri + (0, yf, 0)])
    s[0] = g.cut(g.union(s[0], g.common(tray, g.ex("y", g.fillet(o, [.2, .3, .3, .2, 0, 0, .08, .08, 0, .1]), yf + dp - .01, yk + .01))),
                 g.loft([ro + (0, yk + .1, 0), ro + (0, yk, 0), ri + (0, yk, 0)]))
    pc = A.add("AS_FacePlateCover", s[0], at=((x0 + x1) / 2, YB, (z0 + z1) / 2), parent="FR_FacePlate", bevel=.01)
    A.fuse(pc, *s[1:])
    A.cut(pc, yhole(C3, YL, FY[0], .38), yhole(BS, YL, FY[0], .45))            # 開關鈕（直徑 .84）由這個孔通過，護板可以直接往前拿
    # 柱 D-4505：鎖在面板的圓凸台與缺口左下的圓座（FR.FP_BOSS、SPOTS）；護板以 BB-148 8-32 × 5/16 鎖在柱端
    for (px, pz), y0, hr in ((FR.FP_BOSS, FY[0] - .08, .095), (FR.SPOTS[1][:2], FY[0] - .05, .085)):
        po = A.add("AS_CoverPost", g.union(ycyl((px, pz), yk + .002, y0 - .002, .19, ch=.01), ycyl((px, pz), y0 - .05, FY[0] + .35, hr - .002)), at=(px, y0, pz), parent="FR_FacePlate", bevel=0)
        A.screw("AS_Screw", .164, .3125, (px, yf, pz), AY, "round", through=[pc], into=po, parent=pc)

    # 組字器護板 D-5963：外形照 C51-1 p.230 的單件圖，圖上的點換算到機器座標（比例由左下耳孔與上緣兩處定）。
    # EP31 Fig. 12 是同一片護板繞左下耳孔順時針轉開約 29° 的樣子（十點殘差 ≤ .14 吋）；這裡是關上的位置，與 LINE49 相同
    yf, yk = YC - .255, YC - .165           # 在間隔楔滑槽桿（前緣 Y −17.555）前面通過 C
    ear, z1 = (11.20, 33.39), COV_Z - .03
    k = (z1 - ear[1]) / 944
    q = lambda u, v: (ear[0] + (u - 245) * k, ear[1] + (1060 - v) * k)
    o = g.fillet([q(*p) for p in ((275, 116), (985, 116), (1060, 165), (1130, 245), (1180, 330), (1205, 430), (1212, 860), (1190, 910), (1130, 915), (545, 932), (440, 950), (370, 975), (325, 1030),
                                  (245, 1100), (172, 1060), (172, 880), (152, 880), (152, 708), (165, 708), (165, 490), (180, 460), (255, 445), (272, 300))],
                 [.05, .12, .3, .3, .3, .3, .15, .1, .05, .06, .06, .1, .1, .1, .05, .03, .03, .03, .03, .1, .1, .1, .1])
    slot = q(440, 860)                      # 斜槽：圓端在上，口往右下敞開；護板轉開時讓開柱 D-5009
    m = g.union(g.ex("y", o, yf, yk), ycyl(ear, yf, yk, 72 * k), ycyl(q(1155, 922), yf, yk, .07), g.box(q(275, 0)[0], q(985, 0)[0], yf - .05, yf + .02, z1 - .41, z1 - .002))        # 右下角的小凸點；上緣折邊高 .41
    m = g.cut(m, g.ex("y", g.hull_circles([(*slot, 47 * k), (*q(494, 942), 50 * k), (*q(540, 1010), 50 * k)], 24), YL - 1, YL), yhole(q(910, 858), YL - 1, YL, .22),
              g.box(9, EX1 + .03, YL - 1, YL, 30, 40))                          # 左緣讓開升降架
    ac = A.add("AS_AssemblerCover", m, at=(*(np.array(q(690, 0))[:1]), yk, (ear[1] + z1) / 2), parent=blk, bevel=.01)
    A.fuse(blk, ycyl(ear, yk + .001, FY[0] - .1, .11))
    A.screw("AS_Screw", .164, .30, (ear[0], yf, ear[1]), AY, "pan", through=[ac], into=blk, parent=ac, hd=.36, hh=.07)
    # 把手 D-1582
    c = (13.33, 37.38)
    A.add("AS_CoverHandle", g.union(ycyl(c, yf - .22, yf - .10, .17, ch=.03), ycyl(c, yf - .12, yf - .001, .085), ycyl(c, yf - .05, yk - .002, .06)), at=(c[0], yf, c[1]), parent=ac, bevel=0)
    A.cut(ac, yhole(c, YL - 1, YL, .061))
    # 扣桿 D-5687：彎月形，繞組字座上的螺絲 D-1386 轉，弧端扣在護板的滾柱 D-5010 下面；彈簧 D-5015 拉住。
    # 護板轉開時扣桿與柱 D-5009 都留在原位（EP31 Fig. 12），所以樞軸和柱屬於組字座，滾柱鉚在護板上
    piv, roll, post = (12.40, 33.26), q(320, 870), slot
    yl = (yf - .062, yf - .004)
    A.fuse(blk, ycyl(piv, yl[1] + .002, FY[0] - .1, .15))
    st = A.add("AS_LeverStud", ycyl(post, yf - .03, YB + .30, .08, ch=.01), at=(post[0], YB, post[1]), parent=blk, bevel=0)
    A.cut(blk, yhole(post, YL, YB + .302, .0805))
    A.add("AS_LeverRoll", g.union(ycyl(roll, yf - .098, yf - .002, .13, ch=.01), ycyl(roll, yf - .01, yk - .002, .06)), at=(roll[0], yf, roll[1]), parent=ac, bevel=0)
    A.cut(ac, yhole(roll, YL - 1, YL, .061))
    arc = [piv, (12.13, 33.62), (11.90, 33.95), (roll[0] + .165, roll[1] - .125)]
    lv = A.add("AS_CoverLever", g.union(g.ex("y", g.thick(arc, [.30, .30, .25, .12]), *yl), g.ex("y", g.thick([piv, (12.86, 33.58), (13.02, 33.98)], .11), *yl)), at=(piv[0], yf, piv[1]), parent=blk, bevel=0)
    A.screw("AS_Screw", .164, .30, (piv[0], yl[0], piv[1]), AY, "pan", through=[lv], into=blk, parent=blk, hh=.06)
    # 拉簧 D-5015：扣桿右臂 → 裝在柱端的簧眼 G-2790；往左上拉，讓弧端鉤進滾柱下（簧眼位置 C，S039）
    pa, pb = np.array((12.916, 33.93)), np.array(post)
    u = (pb - pa) / np.linalg.norm(pb - pa)
    w = np.array((u[1], -u[0]))             # 掛腳是 L 形：柱在彈簧旁邊，橫臂沿 w 穿過鉤（鉤的平面含 Y 軸）
    pb = pb - w * .09
    ys = yf - .117                         # 鉤的後緣在扣桿正面之前

    def foot(c, y1):
        q = c + w * .09
        e = c - w * .03
        return g.union(ycyl(q, ys - .02, y1, .02), g.cyl((q[0], ys, q[1]), (e[0], ys, e[1]), .015, 16))
    A.fuse(lv, foot(pa, yl[0] + .01))
    ey = A.add("AS_CoverSpringEye", foot(pb, yf + .07), at=(pb[0], yf, pb[1]), parent=st, bevel=0)
    A.cut(st, yhole(pb + w * .09, YL - 1, yf + .072, .021))
    hk = .015 + .009 + .003                 # 鉤的鋼絲中心在橫臂的外側
    e0, e1 = pa - u * hk, pb + u * hk
    A.spring("AS_CoverSpring", lv, (e0[0], ys, e0[1]), ey, (e1[0], ys, e1[1]), .100, .018, 24, {})
    A.route("AS_CoverSpring", [(-w[0] * .16, 0, -w[1] * .16), (0, -1, 0)])       # 兩端的鉤沿橫臂往開口側脫出，再往前
    # 滑座指針 D-2605：兩孔的尖片，鎖在護板下段的凸座上，尖端指著滑座上緣（G-121 6-48 × 5/32；位置 C，S039）
    px, zt = 13.30, P.Z_ASM - .35 + .05
    yp = (yf - .073, yf - .046)
    A.fuse(ac, g.box(px - .10, px + .10, yf - .045, yf + .01, zt + .22, zt + .70))
    pt = A.add("AS_SlidePointer", g.ex("y", g.ccw([(px, zt), (px + .095, zt + .24), (px + .095, zt + .68), (px - .095, zt + .68), (px - .095, zt + .24)]), *yp), at=(px, yf, zt), parent=ac, bevel=0)
    for z in (zt + .34, zt + .56):
        A.screw("AS_Screw", .138, .15625, (px, yp[0], z), AY, "pan", through=[pt], into=ac, parent=ac, hh=.05, hd=.19)
    # 止擋方塊 D-5011 與螺絲 D-5641：護板右下角的小凸點靠在螺絲頂上（位置 C）
    z0 = q(0, 922)[1] - .073
    q = (q(1155, 0)[0], z0)
    A.fuse(blk, ycyl((q[0], z0 - .23), YB, FY[0], .22))
    sb = A.add("AS_CoverStop", g.box(q[0] - .14, q[0] + .14, yf + .01, YB - .002, z0 - .36, z0 - .10), at=(q[0], YB, z0 - .2), parent=blk, bevel=.01)
    A.screw("AS_Screw", .164, .34, (q[0], (yf + yk) / 2 + .02, z0 - .003), (0, 0, -1), "set", into=sb, parent=sb)
    A.screw("AS_Screw", .164, .625, (q[0], YB - .33, z0 - .23), AY, "fil", through=[sb], into=blk, parent=sb, hh=.1, hd=.22)
    A.cut(sb, yhole((q[0], z0 - .23), YL - 1, YB - .33, .118))


# ── 6 組字升降架 ─────────────────────────────────────────────────
ZA = P.Z_ASM                                # 組字位置的字模底面
EX0, EX1 = P.ELEV_X
LIPX = P.X_LINE_ASM - .02                   # 右端這之後沒有唇：字模與耳由上方落進來
WALL, LIP, BEAR = P.MAT_EARS / 2 + .004, .569 / 2, P.BAND_EARS / 2 + .007      # 下耳槽壁、唇面（前後板間距 .569，C51-2 p.243）、間隔楔耳壁
TOP = P.BAND_SLEEVE - P.BAND_EAR_H - .004   # 間隔楔耳坐的高度
COLX = (EX0 + .15, EX0 + 2.30)              # 後板往下伸的柱身
FX0, FX1 = 5.50, 10.645                     # 前板橫樑的左、右端 B：單件照的耳與軸座對實機照換算，左 5.50、右 10.72；右端再讓開間隔楔滑槽 .08
LEGX = 5.80                                 # 前板左直腳的左緣 B
RODY, RODZ = -.75, -.70                     # 軌桿 D-2211 的軸：高度由 EP31 Fig. 5；前後實機照讀 −.81
HINGE = (-.3925, -.38)                      # 閘門鉸桿 D-82 的軸：直徑 5/32（Harding & Loomis p.75），橫穿前板的橫樑；高度由 p.241、p.244 的側臂比例
EM0 = 10.93                                 # 閘門刻度的零點：實機照的數字 28、8 換算 B
BASE = (-6.30, -5.50)                       # 柱底連接塊（相對 ZA）
LINKP = (YL, ZA - 6.30)                     # 升降架底部凸耳上的連桿柱 (Y, Z 28.10) B：EP31 Fig. 5
GIB = EX0 + .33                             # 左導條中心 X
GIBR = EX1 - .155                           # 右導條中心 X 10.715：實機照讀 10.88，再往右窄舌會碰到星輪襯套（X 10.808），殘差 .17 吋
GIB_Z = ((28.55, 39.72), (33.45, 39.20))    # 左、右導條的下、上端。左：Fig. 5 讀頂端 39.65–39.7，下端由升降架能往下滑出決定 C；右：長 5 3/4（C51-2 p.249），實機照頂端 39.2 B
GIBW = (.255, .205)                         # 導條前、後緣的半寬：螺絲頭（半徑 .13）四周離升降架 .12 以上，升降架往下滑出時螺絲留在導條裡


def sec(pts, s, a, b):
    """升降架截面：pts 為 (|y|, z)，s＝+1 後、−1 前；沿 X 由 a 拉到 b。"""
    return g.ex("x", g.ccw([(YL + s * y, ZA + z) for y, z in pts]), a, b)


def ebox(x0, x1, y0, y1, z0, z1):
    """相對 (YL, ZA) 的方塊。"""
    return g.box(x0, x1, YL + y0, YL + y1, ZA + z0, ZA + z1)


def dovetail(xc, d, z0, z1):
    """導條的鳩尾斷面：窄邊貼面板、寬邊朝前。d 為四周間隙。"""
    y0, y1 = YL + .535 - d, FY[0] - .003 + (0 if d == 0 else .1)
    return g.ex("z", g.ccw([(xc - GIBW[0] - d, y0), (xc + GIBW[0] + d, y0), (xc + GIBW[1] + d, y1), (xc - GIBW[1] - d, y1)]), z0, z1)


def elevator(A):
    yo = .735                               # 後板背面（面板前面在 .80）
    xm = (EX0 + EX1) / 2
    low = [(LIP, -.002), (WALL, -.002), (WALL, P.MAT_LEAR + .004), (LIP, P.MAT_LEAR + .004)]
    right = g.box(LIPX, EX1 + 1, YL - WALL, YL + WALL, ZA - .002, ZA + 2)
    # 後板：下軌、下耳槽、唇、上耳區（由後上軌補足）
    # T 形（C51-2 p.242 D-5140）：上橫樑高 1.2，左段多 .6 接柱身；柱身兩條直肋夾著凹槽，凹槽底斜切（單件照以全高 7.34 吋換算）
    b = [sec([(LIP, -.32), *low, (LIP, .885), (.531, .885), (.531, 1.30), (yo, 1.30), (yo, -.32)], 1, EX0, EX1),
         ebox(EX0, EX0 + 2.60, LIP, yo, -.95, -.30), ebox(*COLX, LIP, yo, BASE[0], -.90)]
    bk = A.add("AS_ElevBack", g.union(*b), at=(xm, YL + LIP, ZA), parent=None, bevel=0)
    A.drive(bk, "z", "kbd", W.elev_slide, W.kbd_marks())
    A.cut(bk, sec([(LIP - .01, .883), (.533, .883), (.533, 1.6), (LIP - .01, 1.6)], 1, EX0 - .1, EX1 + .1),       # 後上軌的座：別人加的凸座也不可進來（與本體的面錯開 .002，共面的布林運算會留下碎片）
          ebox(EX1 - .10, EX1 + .1, WALL - .003, 1, -3, .80),              # 右緣下段讓開星輪的轂與軸、擋止彈片
          ebox(EX1 - .07, EX1 + .1, .532, 1, .79, 1.6), ebox(EX1 - .10, EX1 + .1, WALL - .003, .534, .79, .89),        # 右緣上段讓開星輪與它的襯套：拆下時整組往下滑出導條
          right, dovetail(GIB, .004, ZA - 8, ZA + 3), dovetail(GIBR, .004, ZA - 8, ZA + 3), ebox(GIBR, EX1 + 1, .531, 1, -8, 3),      # 右導條只有左邊的斜面夾住後板，右邊敞開
          ebox(EX0 + .50, EX0 + 1.85, .56, 1, -1.2, .88), ebox(EX0 + .50, EX0 + 1.85, .531, 1, .87, 2))     # 鎖扣的空間
    # 右端止於 X 10.69（行的右端在 10.52）：升降架往下拆時由擋止彈片（X 10.704 起）與星輪轂的左邊滑過
    A.add("AS_RailBack", sec([(WALL, .888), (WALL, TOP), (BEAR, TOP), (BEAR, 1.30), (.528, 1.30), (.528, .888)], 1, EX0, EX1 - .18),
          at=(xm, YL + .55, ZA + 1), parent=bk, bevel=0)
    A.cut(bk, g.ex("y", g.fillet([(5.98, ZA - .40), (5.98, ZA - 4.98), (6.88, ZA - 5.45), (6.88, ZA - .40)], .06), YL + LIP - .01, YL + .50))        # 柱身前面的凹槽
    # 前板 D-5139：低矮的橫樑露出字模的字，下面是空心框：左邊直腳、右邊彎臂，底部的腳與後板相連（C51-2 p.242；EP31 Fig. 5、LINE49 看得到彎臂）。
    # 橫樑長 5.15，比後板短：左、右兩端是閘門的側臂（實機照右臂 X 10.79–10.84）。
    # 彎臂與橫樑的接點比圖往左 .5 吋，讓滑座手指的橫臂在示範行的範圍內不會碰到
    zb = ZA - .88
    def curve(p, n=8):                      # 通過各點的平滑曲線（Catmull–Rom）
        q = np.array([p[0], *p, p[-1]], float)
        c = [.5 * (2 * q[i] + (q[i + 1] - q[i - 1]) * t + (2 * q[i - 1] - 5 * q[i] + 4 * q[i + 1] - q[i + 2]) * t * t + (3 * q[i] - q[i - 1] - 3 * q[i + 1] + q[i + 2]) * t ** 3)
             for i in range(1, len(q) - 2) for t in np.linspace(0, 1, n, endpoint=False)]
        return [tuple(v) for v in c] + [p[-1]]
    out = [(LEGX, 28.60), *curve([(8.28, 28.60), (8.34, 29.20), (8.42, 30.13), (8.50, 31.20), (8.54, 32.00), (8.70, 32.85), (9.20, zb)]), (LEGX, zb)]          # 右緣：Fig. 5 讀 (8.33, 29.1)、(8.40, 30.1)、(8.50, 32.1)
    hole = curve([(6.08, zb - .16), (6.12, 32.30), (6.28, 30.30), (6.57, 29.45), (7.05, 29.22), (7.62, 29.55), (7.98, 30.50), (8.12, 31.90), (8.28, 32.80), (8.55, zb - .16)])
    # 底部（C51-2 p.242 D-5139 的底塊、D-5140 底面的缺口；EP31 Fig. 5）：右端是往下伸的凸耳 X 7.7–8.5、Z 27.75 起；
    # 凸耳左半的背後挖空，連桿的上端由下面伸進去，掛在往左的短柱上。前壁厚與凹槽深是 C
    zk = LINKP[1] + .30 - ZA
    foot = [ebox(LEGX, 7.30, -.50, LIP - .001, *BASE), ebox(7.25, 8.50, -.50, LIP - .001, zk, BASE[1]), ebox(7.25, 7.58, -.50, LIP - .001, BASE[0], zk + .05),
            ebox(7.72, 8.50, -.50, -.37, -6.65, zk + .05), ebox(7.98, 8.50, -.50, LIP - .001, -6.65, zk + .05), g.cyl((7.77, *LINKP), (8.10, *LINKP), .125)]
    f = [sec([(LIP, -.90), *low, (LIP, .185), (.50, .185), (.50, -.90)], -1, FX0, FX1),
         g.ex("y", out, YL - .50, YL - LIP, [hole]),
         ebox(FX0, FX0 + .40, -.50, -.30, -4.12, -3.28),                 # 左腳外側的耳：閘門彈簧的座
         *foot]
    fr = A.add("AS_ElevFront", g.union(*f), at=(xm, YL - LIP, ZA), parent=bk, bevel=0)
    A.cut(fr, right)
    for x, z in ((6.34, -5.70), (6.98, -6.00)):          # E-38 3/8-16 × 7/8，沉頭。一高一低（C51-2 p.242 D-5139、D-5140 的孔）；左孔比圖低 .2，螺絲才不會露出底塊頂面、碰到緩衝指
        A.screw("AS_Screw", .375, .875, (x, YL - .50, ZA + z), AY, "fil", through=[fr], into=bk, seat=.17, hh=.16, hd=.50)
    # 右端的緩衝塊：下軌的末段，字模落下時先碰到它
    for it, s, nm, xe in ((fr, -1, "AS_BufferFront", FX1), (bk, 1, "AS_BufferBack", EX1)):
        q = sorted((s * (LIP + .001), s * (WALL - .001)))
        A.add(nm, ebox(xe - .25, xe, *q, -.102, -.002), at=(xe, YL + s * .33, ZA), parent=it, bevel=0)
        q = sorted((s * (LIP - .1), s * WALL))
        A.cut(it, ebox(xe - .252, xe + .1, *q, -.103, .05))
    # 擋止彈片的尖端伸進後耳的路徑 1/32：升降架上升時，右端由缺口讓它通過
    A.cut(bk, ebox(EX1 - .19, EX1 + .1, .335, .50, -3, .001), ebox(EX1 - .19, EX1 + .1, WALL - .003, .50, -.01, .80))
    A.cut("AS_BufferBack", ebox(EX1 - .19, EX1 + .1, .335, .50, -1, .5))
    # duplex rail：退出位置，移入時托住字模的下耳（LMP Fig. 1-8）
    duplex(A, fr)
    gate(A, fr, xm)
    # 右端擋 pawl：字模推過後彈出，擋住行尾
    piv = (EX1 - .66, YL + .465)
    zc = ZA + 1.05
    ps = [piv, (EX1 - .20, YL + .455), (P.X_LINE_ASM + .055, YL + WALL + .003), (P.X_LINE_ASM + .055, YL + P.MAT_EARS / 2 - .012)]
    eye = g.cut(g.union(g.ex("z", g.thick(ps, .030), zc - .045, zc + .045), g.cyl((*piv, zc - .045), (*piv, zc + .045), .046)), g.hole((*piv, zc - 1), (*piv, zc + 1), .024))
    pw = A.add("AS_ElevPawl", eye, at=(*piv, zc), parent=bk, bevel=0)
    fn, ts = swing(.03, .024)
    A.drive(pw, "rz", "kbd", lambda t: 5.5 * fn(t), ts)
    A.turn(pw, (0, 0, 1))
    slot = ebox(EX1 - .74, EX1 + .1, .30, .57, .98, 1.125)
    A.cut("AS_RailBack", slot)
    A.cut(bk, slot)
    A.add("AS_ElevPawlPin", g.cyl((*piv, ZA + .94), (*piv, ZA + TOP - .008), .022, 16), at=(*piv, zc), parent="AS_RailBack", bevel=0)
    A.cut("AS_RailBack", g.hole((*piv, ZA + .80), (*piv, ZA + TOP + .1), .023, 16))        # 後板托住銷；拆的時候由上面抽出
    # 導條：鳩尾形，鎖在面板前面。左：D-34 8-32 × ½ 平頭 ×3
    (l0, l1), (r0, r1) = GIB_Z
    gl = A.add("AS_GibL", dovetail(GIB, 0, l0, l1), at=(GIB, FY[0], l0), parent="FR_FacePlate", bevel=0)
    for z in (l0 + .5, (l0 + l1) / 2, l1 - .4):
        A.screw("AS_Screw", .164, .50, (GIB, YL + .535, z), AY, "flat", through=[gl], into="FR_FacePlate", parent=gl, seat=.03, hd=.26)
    # 右 D-5964（C51-2 p.248 單件照，依長 5 3/4 換算）：下端是偏左的窄舌，寬 .33。單件照的窄舌長 1.3、到 1.55 恢復全寬；
    # 這裡 1.58、1.90，讓開組字座的左上角。舌背避開星輪軸承筒，右緣避開滑槽後桿。
    # BB-148 8-32 × 5/16 圓頭兩支在頂端下 .30、4.06，定位銷在 .62、3.17、偏左 .09。沉頭深 C
    xl, xr = GIBR - GIBW[0], 10.960
    gr = A.add("AS_GibR", g.cut(g.common(dovetail(GIBR, 0, r0, r1), g.ex("y", g.fillet([(xl - .1, r0 - .1), (xl + .33, r0 - .1), (xl + .33, r0 + 1.58), (xr, r0 + 1.90), (xr, r1 + .1), (xl - .1, r1 + .1)],
                                                                                       [0, 0, .12, 0, 0, 0]), YL, YL + 1.5)), ycyl(STAR, FY[0] - .03, FY[0] + .1, .285)), at=(GIBR, FY[0], r0), parent="FR_FacePlate", bevel=0)
    for z in (r1 - .30, r1 - 4.06):
        A.screw("AS_Screw", .164, .3125, (GIBR, YL + .535, z), AY, "round", through=[gr], into="FR_FacePlate", parent=gr, seat=.12)
    for it, x, z in ((gl, GIB, l0 + 1.0), (gl, GIB, l1 - .67), (gr, GIBR - .09, r1 - .62), (gr, GIBR - .09, r1 - 3.17)):       # D-601 1/8 × 13/32
        A.pin("AS_GibDowel", .125, (x, FY[0] - .20, z), (x, FY[0] + .20625, z), through=[it, "FR_FacePlate"], parent=it)
    shield(A)
    return bk


def duplex(A, fr):
    """長、短軌與操作桿（C51-2 p.241、p.248–249）。X 位置由實機照正面與右側照交會，殘差 ≤ .09 吋；高度由 EP31 Fig. 5。

    長軌的兩支短臂與扳手 D-3142 一起鎖在軌桿上，短軌的扳手 D-571 另外繞短銷 D-572；上端的 T 形頭穿過軌板的方孔。示範行裡不動。"""
    y, z = YL + RODY, ZA + RODZ
    rod = lambda a, b, r, n=24: g.cyl((a, y, z), (b, y, z), r, n)
    bore = lambda a, b, r: g.hole((a, y, z), (b, y, z), r)
    lugs = ((6.50, 6.85), (9.14, 9.52), (9.92, 10.24), (10.45, FX1))          # 前板的四個軸座：左一、右三
    A.fuse(fr, *[ebox(a, b, RODY, -.49, RODZ - .125, RODZ + .125) for a, b in lugs], *[rod(a, b, .125) for a, b in lugs])
    A.cut(fr, bore(6.4, 9.6, .064), bore(9.90, 10.8, .0955))
    def arm(x, w):                          # 軸環、短臂、T 形頭
        return [rod(x - w, x + w, .118), ebox(x - .045, x + .045, RODY - .045, RODY + .045, RODZ, .16), ebox(x - .065, x + .065, RODY - .032, RODY + .032, .10, .28)]
    slot = lambda x: ebox(x - .075, x + .075, RODY - .045, RODY + .045, .1, .3)
    def handle(x, path, w, hw):             # 扳手：側面是彎的扁桿，正面往下稍窄、末端圓
        q = [(YL + a, ZA + b) for a, b in path]
        zt, zb = path[0][1], path[-1][1]
        return g.common(g.ex("x", g.thick(q, w), x - .2, x + .2), g.ex("y", g.hull_circles([(x, ZA + zt, hw), (x, ZA + zb + .75 * hw, .75 * hw)]), YL - 2, YL))
    # 右邊的短臂壓在軌桿上、另成一件：兩支臂都固定的話，軌桿穿不過前板的軸座
    rl = A.add("AS_RailLeverRod", g.union(rod(6.06, 9.90, .062), *arm(6.285, .20)), at=(8, y, z), parent=fr, bevel=0)
    A.add("AS_RailLeverArm", g.cut(g.union(*arm(9.72, .185)), bore(9.4, 10, .0624)), at=(9.72, y, z), parent=rl, bevel=0)
    lv = A.add("AS_RailLever", g.cut(g.union(*arm(7.30, .18), handle(7.30, [(-.75, -.60), (-.70, -1.3), (-.63, -2.0), (-.65, -2.75), (-.80, -3.42)], [.15, .11, .09, .08, .07], .125)), bore(7, 7.6, .064)),
               at=(7.30, y, z), parent=rl, bevel=0)
    A.pin("AS_RailLeverPin", .0625, (7.40, y - .125, z), (7.40, y + .125, z), through=[lv, rl], parent=lv)
    A.add("AS_RailLeverFulcrum", rod(9.925, FX1 - .005, .09375), at=(10.3, y, z), parent=fr, bevel=0)      # 型錄長 13/16，這裡 .715：右邊是閘門側臂
    # 扳手下端比照片短 1 吋：滑座手指的橫臂在 Z 33.2–33.4 經過
    A.add("AS_RailLever", g.cut(g.union(*arm(10.345, .095), handle(10.345, [(-.75, -.60), (-.76, -.95)], [.15, .12], .085)), bore(10, 10.7, .0955)), at=(10.345, y, z), parent=fr, bevel=0)
    # 軌：平板，內緣退在下耳槽外；軌蓋 D-1361 壓在上面，兩端各一支 D-567
    y0, y1 = -.86, -WALL - .003
    A.add("AS_RailLong", g.cut(g.union(ebox(5.90, 10.13, y0, y1, .188, .222), ebox(5.72, 5.95, -.70, y1, .188, .222)), *[slot(x) for x in (6.285, 7.30, 9.72)]), at=(8, YL - .6, ZA + .2), parent=fr, bevel=0)
    A.add("AS_RailShort", g.cut(ebox(10.17, 10.47, y0, y1, .188, .222), slot(10.345)), at=(10.3, YL - .6, ZA + .2), parent=fr, bevel=0)
    cap = A.add("AS_RailCap", ebox(FX0 + .01, FX1 - .01, -.50, -.39, .224, .335), at=(8.1, YL - .44, ZA + .28), parent=fr, bevel=0)
    for x in (5.60, 10.555):
        A.screw("AS_RailCapScrew", .112, .34375, (x, YL - .445, ZA + .335), (0, 0, -1), "fil", through=[cap], into=fr, parent=cap)
    # 輔助行安全凸輪 D-5126：鎖在長軌左端上面（p.241）。外形照單件照，前後位置 C
    c = A.add("AS_SafetyCam", g.box(5.74, 6.15, YL - .94, YL - .51, ZA + .224, ZA + .30), at=(5.95, YL - .7, ZA + .26), parent="AS_RailLong", bevel=0)
    A.screw("AS_SafetyCamScrew", .112, .34375, (6.02, YL - .62, ZA + .30), (0, 0, -1), "fil", through=[c], into="AS_RailLong", parent=c)


def gate(A, fr, xm):
    """閘門 D-5147（C51-2 p.244–245）：細橫條兩端各一支往下的側臂，繞穿過前板橫樑的鉸桿往前翻開。

    橫條與刻度的上下緣由 EP31 Fig. 5（Z 35.16–35.50）與實機照；字模由橫條下面到軌蓋之間的空隙看得到。
    側臂上的調整螺絲 J-182 抵住前板，閘門停在離字模耳 .011 吋（FP -24-：.002–.015）。推開閘門的凸輪 D-6068 查不到裝在哪裡，所以閘門在示範行裡不動。"""
    hy, hz = HINGE
    c = (YL + hy, ZA + hz)
    X0, X1 = FX0 - .095, EX1 - .13
    leg = lambda a, b: g.ex("x", g.fillet([(YL + y, ZA + z) for y, z in ((-WALL - .007, .90), (-.53, .90), (-.56, .10), (-.56, -.33), (-.50, -.53), (-.29, -.53), (-.29, -.25), (-WALL - .007, -.02))],
                                          [0, 0, .2, .1, .1, .1, .1, .1]), a, b)
    y, z = -.60, -.16                       # 彈簧滾輪 D-923 的軸
    tab = .07
    m = g.union(sec([(WALL + .007, .74), (WALL + .007, TOP), (BEAR + .003, TOP), (BEAR + .003, 1.314), (.53, 1.314), (.53, .74)], -1, X0, X1),
                leg(X0, X0 + .085), leg(X1 - .085, X1), g.ex("x", g.hull_circles([(YL - .45, ZA + z, .08), (YL + y, ZA + z, .08)]), X0, X0 + .085),
                ebox(X0 + .05, 5.665, -.58, -.515, tab - .10, tab + .10), ebox(10.475, X1 - .05, -.58, -.515, tab - .10, tab + .10))
    gt = A.add("AS_ElevGate", m, at=(xm, *c), parent=fr, bevel=0)
    A.cut(gt, g.hole((X0 - 1, *c), (X1 + 1, *c), .080))
    A.cut(fr, g.hole((FX0 - .1, *c), (FX1 + .1, *c), .0791))
    A.add("AS_ElevGateRod", g.cyl((X0 + .002, *c), (X1 - .002, *c), .078, 24), at=(xm, *c), parent=fr, bevel=0)
    for x in (5.575, 10.565):
        s = A.screw("AS_GateStopScrew", .112, .1875, (x, YL - .689, ZA + tab), AY, "set", into=gt, parent=gt)
        A.add("AS_GateStopNut", g.cut(g.nut_ring((x, YL - .582, ZA + tab), (0, -1, 0), .057, .055, .094), yhole((x, ZA + tab), YL - 1, YL, .0575)), at=(x, YL - .6, ZA + tab), parent=s, bevel=0)
    st = A.add("AS_GateRollStud", g.cyl((X0, YL + y, ZA + z), (5.66, YL + y, ZA + z), .045, 20), at=(X0, YL + y, ZA + z), parent=gt, bevel=0)
    A.cut(gt, g.hole((X0 - .1, YL + y, ZA + z), (X0 + .12, YL + y, ZA + z), .046))
    A.add("AS_GateRoll", g.cut(g.cyl((5.495, YL + y, ZA + z), (5.65, YL + y, ZA + z), .084, 28), g.hole((5, YL + y, ZA + z), (6, YL + y, ZA + z), .047)), at=(5.57, YL + y, ZA + z), parent=st, bevel=0)
    # 片簧 D-5132（長 4 1/16、往上漸窄）：下端兩支螺絲鎖在左腳外側的耳上（實機照的孔 X 5.71），上端從前面壓住滾輪；力在鉸桿上方，閘門往後關
    p = [(YL + a, ZA + b) for a, b in ((-.513, -4.08), (-.513, -3.22), (-.6965, z), (-.704, -.035))]
    sp = A.add("AS_ElevGateSpring", g.common(g.ex("x", g.thick(p, .022), 5.4, 6), g.ex("y", [(5.54, ZA - 4.2), (5.87, ZA - 4.2), (5.63, ZA), (5.53, ZA)], YL - 1, YL)), at=(5.7, YL - .5, ZA - 3.6), parent=fr, bevel=0)
    for b in (-3.92, -3.50):
        A.screw("AS_Screw", .164, .21, (5.70, YL - .524, ZA + b), AY, "fil", through=[sp], into=fr, parent=fr, hd=.25, hh=.09)
    A.touch("AS_ElevGateSpring", "AS_GateRoll", "片簧壓著滾輪", .05)
    # 刻度 D-1453：黑底白字，偶數 em，26 與 6 的位置是長孔；鋼條 D-6529 在它後面，上緣露出，給指針滑動（C56 p.65）
    ye = lambda n: EM0 - n / 6
    x0, x1 = 5.63, 10.33
    slots = [g.ex("y", g.hull_circles([(ye(n) - .11, ZA + .95, .06), (ye(n) + .11, ZA + .95, .06)]), YL - .7, YL - .531) for n in (26, 6)]
    st = A.add("AS_ElevScaleStrip", g.cut(ebox(5.90, 10.15, -.547, -.531, .78, 1.17), *slots), at=(8, YL - .54, ZA + .9), parent=gt, bevel=0)
    sc = g.cut(ebox(x0, x1, -.575, -.548, .76, 1.10), *slots)
    ink = [ebox(ye(n) - .006, ye(n) + .006, -.577, -.574, .78, .86) for n in range(4, 32) if x0 + .02 < ye(n) < x1 - .02]
    for n in range(4, 31, 2):
        if n not in (6, 26):
            tx = g.text_mesh(str(n), .13, .003).xf([[1, 0, 0], [0, 0, -1], [0, 1, 0]])
            w = (tx.v[:, 0].max() + tx.v[:, 0].min()) / 2
            ink.append(tx.move(ye(n) - w, YL - .574, ZA + .93))
    sc = g.union(sc, sum(ink[1:], ink[0]))
    sc.m = [int(max(sc.v[i, 1] for i in p) < YL - .5752) for p in sc.f]        # 凸出 .002 的刻線與數字是白的
    sc = A.add("AS_ElevScale", sc, at=(8, YL - .56, ZA + .93), parent=st, bevel=0, mat=["InkBlack", "InkWhite"])
    for n in (26, 6):                       # D-120 4-48 × .145
        A.screw("AS_ElevScaleScrew", .112, .145, (ye(n), YL - .575, ZA + .95), AY, "pan", through=[], into=gt, parent=sc, hd=.19, hh=.045)
    # 滑動指針 D-670：彎片夾在鋼條的上緣，尖端指著刻度；排懸垂大字的第二行時用來標位置（C56 p.65）。
    # 橫條在鋼條上緣後面退 .02，讓指針的後鉤通過 C；Fig. 5 的橫條上沒有指針，停放位置 C
    A.cut(gt, ebox(5.85, 10.20, -.54, -.51, 1.08, 1.32))
    x = ye(18)
    A.add("AS_ElevPointer", g.union(ebox(x - .14, x + .14, -.60, -.514, 1.171, 1.187), ebox(x - .14, x + .14, -.529, -.514, 1.095, 1.187), ebox(x - .14, x + .14, -.60, -.582, 1.10, 1.187),
                                    g.ex("y", [(x - .05, ZA + 1.12), (x - .05, ZA + .96), (x, ZA + .87), (x + .05, ZA + .96), (x + .05, ZA + 1.12)], YL - .60, YL - .582)), at=(x, YL - .55, ZA + 1.18), parent=gt, bevel=0)
    # 右端的掣子 D-5143（銷 D-664 .069 × 3/8、片簧 D-5131）：和後軌的擋 pawl 對稱，擋住行尾的上耳
    piv, zc = (EX1 - .66, YL - .465), ZA + 1.05
    A.cut(gt, ebox(EX1 - .74, FX1 + .005, -.54, -.30, .98, 1.125), g.cyl((*piv, ZA + 1.2), (*piv, ZA + 1.4), .037))      # 銷孔開到橫條頂面，銷由上面抽出
    q = [piv, (10.62, YL - .455), (P.X_LINE_ASM + .055, YL - WALL - .003), (P.X_LINE_ASM + .055, YL - P.MAT_EARS / 2 + .012)]
    pw = A.add("AS_GatePawl", g.cut(g.union(g.ex("z", g.thick(q, .030), zc - .045, zc + .045), g.cyl((*piv, zc - .045), (*piv, zc + .045), .058)), g.hole((*piv, zc - 1), (*piv, zc + 1), .036)), at=(*piv, zc), parent=gt, bevel=0)
    fn, ts = swing(.03, .024)
    A.drive(pw, "rz", "kbd", lambda t: -5.5 * fn(t), ts)
    A.turn(pw, (0, 0, 1))
    A.pin("AS_GatePawlPin", .069, (*piv, ZA + .870), (*piv, ZA + 1.245), through=[gt], parent=gt, fit=.0005)
    ps = A.add("AS_GatePawlSpring", g.union(ebox(10.36, 10.64, -.556, -.541, 1.00, 1.10), ebox(10.50, 10.64, -.556, -.531, .78, .97), ebox(10.50, 10.64, -.556, -.541, .78, 1.10)), at=(10.57, YL - .55, ZA + .9), parent=gt, bevel=0)
    A.screw("AS_GatePawlSpringScrew", .112, .125, (10.57, YL - .556, ZA + .87), AY, "pan", through=[ps], into=gt, parent=ps, hd=.17, hh=.04)


def shield(A):
    """升降架護板 D-4413：升降架後面的沖壓薄板，擋住後面的傳送桿與立柱。

    外形、凹窩與四個孔由 C51-2 p.242 的單件照讀得（以兩個上孔的間距 1.66 吋定比例，照片轉 180 度），和 EP31 Figs. 5、12 相符，B。
    板厚、凹窩深（往後凸）沒有資料，C：深度取到後面傳送桿之前。
    """
    T, D = .048, .25
    y1 = FR.ELEV_WEB_Y - .002               # 板背貼著面板架退後的腹板
    y0 = y1 - T
    out = g.fillet([(5.92, 34.13), (8.43, 34.13), (8.43, 35.01), (9.20, 35.01), (9.20, 34.13), (10.455, 34.13), (10.455, 39.56), (5.92, 39.56)],
                   [.2, .06, .1, .1, .06, .2, .2, .2])
    def dish(a, b, ra, rb, dy):             # 凹窩：口（板面）a、底 b，壁是斜的
        def ring(r, q, y, n=12):            # 圓角矩形，每角固定 n+1 點，上下兩圈才接得起來
            cs = ((r[2] - q, r[3] - q), (r[0] + q, r[3] - q), (r[0] + q, r[1] + q), (r[2] - q, r[1] + q))
            return [(cx + q * math.cos(t), y, cz + q * math.sin(t)) for i, (cx, cz) in enumerate(cs) for t in np.linspace(i, i + 1, n + 1) * math.pi / 2]
        return g.loft([ring(a, ra, y0 - .02 + dy), ring(a, ra, y0 + dy), ring(b, rb, y0 + D + dy)])
    big = ((4.9, 32.9, 8.42, 38.58), (5.0, 33.0, 8.17, 38.39), .40, .34)       # 往左、往下通到板邊
    sml = ((9.12, 36.83, 10.05, 38.06), (9.26, 37.14, 9.88, 37.96), .16, .12)
    m = g.union(g.ex("y", out, y0, y1), *[g.common(dish(*q, T), g.ex("y", out, y0 + .01, y1 + 1)) for q in (big, sml)])
    m = g.cut(m, *[dish(*q, 0) for q in (big, sml)])
    it = A.add("AS_ElevShield", m, at=(8.2, y1, 36.9), parent="FR_FacePlate", bevel=0)
    for x, z in ((7.95, 39.11), (9.61, 39.11), (10.21, 35.86), (6.11, 35.90)):      # E-119 6-48 × 1/4；左下那支在大凹窩底，鎖在直立鑄件上
        A.screw("AS_ElevShieldScrew", .138, .25, (x, y0 + (D if x < 7 else 0), z), AY, "flat", through=[it], into="FR_FacePlate", parent=it, hd=.23)


# ── 7 組字滑座 ───────────────────────────────────────────────────
def slide(A):
    x0 = P.X_LINE_ASM - .004                # 手指右面（起點）
    bx0, bx1 = STAR[0] + 2.02, STAR[0] + 13.8
    y0, y1, z0, z1 = -1.25, -.85, -1.15, -.35                # 滑桿斷面（相對 YL、ZA）
    # 托架：躲在滑桿後面的長板，右端往後伸一塊座，靠在面板右腳的凸墊上（FR.PAD_Y）；D-54 的兩支螺絲穿過它鎖進凸墊的第 2、3 孔。
    # EP31 Fig. 12 只看得到 D-54 的這兩支螺絲，右邊兩孔（X 25.71、26.20）是空的，滑桿下方露出的是面板
    xr = 23.58 - .012                       # 滑桿右端：離 D-54 的斜尖（Fig. 12：X 23.58）.012
    pb = FR.PAD_Y - .002
    # 各件的位置由 EP31 Fig. 9 量（X＝14.4＋(px−378)/147.6），作用照 LMP Fig. 1-7、pp.90–92（括號是圖上的號碼）
    bpv, tpv, lpv = (17.0, 35.80), (17.45, 32.68), (12.47, 32.65)              # 煞車 (3)、釋放桿 (6)、長桿 (7) 的樞軸
    px0, px1 = 17.56, 17.90                 # 托架 (20) 的夾口與擋桿 (15)
    zr = ZA - .70                           # 滾輪 (16)
    front, back = (YL - .78, YL - .62), (YL - .61, YL - .45)                   # 托架板：左段在前、右段退後，讓出煞車與釋放桿的平面
    br = g.union(ebox(bx0 + .12, 16.30, -.78, -.62, z0 + .03, -.46), ebox(16.14, 16.30, -.78, -.45, z0 + .03, -.46), ebox(16.14, 23.44, -.61, -.45, z0 + .03, -.46),
                 ebox(23.28, 23.44, -.78, -.45, z0 + .03, -.50), g.box(23.30, 25.10, *front, 33.30, 33.90), g.box(24.22, 25.08, YL - .70, pb, 33.30, 33.90),
                 g.ex("y", g.hull_circles([(*bpv, .17), (bpv[0], 33.70, .25)], 24), *back), g.ex("y", g.hull_circles([(*tpv, .16), (tpv[0], 33.45, .20)], 24), *back),
                 g.ex("y", g.thick([(13.55, 33.60), (13.55, lpv[1]), lpv], .28), *front),
                 g.box(px0, px1, *back, 33.88, 34.22), g.box(px0, px1, YL - 1.28, back[1], 34.062, 34.22), g.box(px0, px1, YL - 1.28, back[1], 32.88, 33.236),
                 g.cyl((17.66, YL - 1.0, 32.72), (17.66, YL - 1.0, 32.90), .028, 16))        # 夾口上下抱住滑桿；下唇底面的短銷掛煞車彈簧，讓開釋放桿的樞軸螺絲
    bk = A.add("AS_SlideBracket", br, at=(bx0 + 5, YL - .7, ZA - .7), parent="FR_FacePlate", bevel=.012)
    A.cut(bk, g.box(15.38, 15.86, YL - .70, YL, 33, 34))        # 背面讓開護板止擋方塊
    for i in (0, 1, 4, 5):                  # 凸墊上其餘的孔
        A.cut("FR_FacePlate", yhole(FR.PAD_HOLES[i], FR.PAD_Y - .1, FY[0] + .35, .10 if i < 2 else .063))
    # C 形斷面：上、下唇往內收，扣住滾輪；拆的時候先拿掉 D-54，滑桿往右滑出滾輪
    c = sec([(-y0, z0), (-y0, z1), (-y1, z1), (-y1, z1 - .15), (-y1 + .06, z1 - .15), (-y1 + .06, z1 - .06), (-y0 - .06, z1 - .06),
             (-y0 - .06, z0 + .06), (-y1 + .06, z0 + .06), (-y1 + .06, z0 + .15), (-y1, z0 + .15), (-y1, z0)], -1, x0 - .25, xr)
    sl = A.add("AS_Slide", c, at=(x0, YL + y1, ZA + z0), parent=bk, bevel=0)
    ts = sorted({*W.kbd_marks(), *(t for a in demo.schedule()["arrive"] for t in np.linspace(a, a + .03, 61))})      # 星輪推入只有 .02 秒，取樣要密
    A.drive(sl, "x", "kbd", lambda t: W.asm_slide(t) - P.X_LINE_ASM, ts)
    fg = g.union(ebox(x0 - .25, x0, y1 - .10, .20, z0 - .05, z0 + .15), ebox(x0 - .25, x0, -.27, .27, z0 - .05, .55),
                 ebox(x0 - .25, x0, y1 - .10, y1 + .02, z0 - .05, z0 + .30))
    A.add("AS_SlideFinger", g.cut(fg, ebox(x0 - .3, x0 + .1, y0 - .1, y1 + .003, z0 - .003, z1), ebox(x0 - .3, x0 + .1, -.10, .10, z0 - .1, -.12)),      # 中間的缺口讓被推起的緩衝指通過
          at=(x0, YL, ZA), parent=sl, bevel=0)
    # 刻度 (9) 與它下面的齒 (10) 在滑桿右端，每格 6 點、共 30 em（LMP p.91；EP31 Fig. 9、12）
    pt, n = 6 * P.POINT, 60
    xs = xr - .52 - n * pt
    pts = [(xs - .14, ZA - .80), (xs - .14, ZA - .57), (xs + n * pt + .02, ZA - .57), (xs + n * pt + .02, ZA - .80)]
    for k in reversed(range(n)):
        a = xs + k * pt
        pts += [(a + pt * .95, ZA - .80), (a + pt * .85, ZA - 1.10), (a + pt * .45, ZA - 1.10), (a + pt * .35, ZA - .80)]
    sc = A.add("AS_SlideScale", g.ex("y", g.ccw(pts), YL + y0 - .032, YL + y0 - .001), at=(xs, YL + y0, ZA - .7), parent=sl, bevel=0)
    for x in (xs - .07, xs + n * pt - .06):                                     # E-192 4-48 × 1/8
        A.screw("AS_Screw", .112, .088, (x, YL + y0 - .032, ZA - .685), AY, "flat", through=[sc], into=sl, parent=sc, hd=.16)
    # 行寬夾塊 (11) D-1659：只有一個，扣在滑桿上；調整螺絲 (13) 的尖端碰到擋桿 (15) 就是行滿，所以起點時兩者相距一個行寬
    tip = px1 + P.MEASURE
    cx, cw, zs = tip + .03, .54, 34.335
    m = g.union(g.ex("y", g.fillet([(cx, 33.07), (cx + cw - .08, 33.07), (cx + cw, 33.40), (cx + cw, 34.49), (cx + .06, 34.49), (cx, 34.20)], .05), YL - 1.42, YL - 1.287),
                g.box(cx + .01, cx + cw - .01, YL - 1.40, YL - .90, 34.053, 34.47), g.box(cx + .01, cx + cw - .10, YL - 1.40, YL - 1.05, 33.08, 33.247))
    m = g.cut(m, g.ex("y", g.hull_circles([(cx + .33, 33.98, .055), (cx + .24, 33.55, .055)], 20), YL - 2, YL - 1.2))
    cl = A.add("AS_SlideClamp", m, at=(cx, YL + y0, ZA + z1), parent=sl, bevel=.008)
    A.screw("AS_Screw", .164, 1.0, (tip + 1.0, YL - 1.10, zs), (-1, 0, 0), "fil", into=cl, parent=cl)      # D-1660 8-32 × 1
    A.cut(cl, g.hole((cx - .1, YL - 1.10, zs), (cx + cw + .1, YL - 1.10, zs), .084))
    nut = A.add("AS_SlideNut", g.nut_ring((cx + cw + .002, YL - 1.10, zs), (1, 0, 0), .084, .10, .14), at=(cx + cw, YL - 1.10, zs), parent=cl, bevel=0)     # D-802
    A.cut(nut, g.hole((cx, YL - 1.10, zs), (cx + 1, YL - 1.10, zs), .084))
    A.add("AS_ClampTrigger", g.union(ycyl((cx + .24, 33.55), YL - 1.52, YL - 1.424, .165, ch=.02), ycyl((cx + .24, 33.55), YL - 1.43, YL - 1.286, .050)),
          at=(cx + .24, YL - 1.42, 33.55), parent=cl, bevel=0)                  # 扳機 (12)：壓下就脫開齒
    # 滾輪：在 C 形斷面內。右邊一個 (16) 在托架夾口裡，左邊一個代替組字升降架下面的滾輪 (24)（位置 C）
    for x, yb in ((bx0 + 1.2, YL - .70), ((px0 + px1) / 2, YL - .54)):
        p = (x, zr)
        rl = A.add("AS_SlideRoll", g.union(ycyl(p, YL - 1.17, YL - .925, .285, ch=.01), ycyl(p, YL - .94, yb, .09)), at=(p[0], YL - 1, p[1]), parent=bk, bevel=0)
        A.drive(rl, "ry", "kbd", lambda t: math.degrees((W.asm_slide(t) - P.X_LINE_ASM) / .285), W.kbd_marks())
        A.turn(rl, AY)
        A.cut(bk, yhole(p, YL - .9, yb + .02, .092))
    # 擋桿 (15) D-1662：夾在托架夾口前面，繞下端的銷往前翻，讓開調整螺絲；圓柄朝前（Fig. 9：X 17.36、Z 32.67）
    hd = (17.36, 32.67)
    pw = A.add("AS_SlidePawl", g.union(g.box(px0, px1, YL - 1.42, YL - 1.30, 32.92, 34.43, ch=.01), g.box(px0, px1, YL - 1.40, YL - .95, 34.24, 34.43),
                                       *[g.ex("x", g.hull_circles([(YL - 1.36, 32.97, .05), (YL - 1.18, 32.97, .055)], 20), a, a + .055) for a in (px0 - .060, px1 + .005)],
                                       g.box(px0 - .060, px1 + .060, YL - 1.42, YL - 1.32, 32.92, 33.02), g.ex("y", g.hull_circles([(*hd, .11), (17.72, 32.99, .10)], 20), YL - 1.42, YL - 1.32),
                                       ycyl(hd, YL - 1.85, YL - 1.32, .125, ch=.03)), at=(px0, YL - 1.18, 32.97), parent=bk, bevel=0)
    A.pin("AS_SlidePawlPin", .0625, (px0 - .062, YL - 1.18, 32.97), (px1 + .062, YL - 1.18, 32.97), through=[pw, bk], parent=bk)        # G-167 1/16 × .439
    # 煞車 (3) D-4390：直立的桿在滑桿後面，由上端的眼吊著；上、下兩塊纖維 (4) 咬住滑桿的上下緣，彈簧 (5) 把下端往右拉
    q = (YL - .79, YL - .64)
    bb = A.add("AS_Brake", g.union(g.box(16.50, 16.90, *q, 32.90, 34.42), g.ex("y", g.thick([(16.70, 34.30), (16.78, 35.0), bpv], .30), *q), g.ex("y", g.circle(*bpv, .20, 32), *q),
                                   g.box(16.50, 16.90, YL - 1.10, q[1], 34.362, 34.42), g.box(16.50, 16.90, YL - 1.10, q[1], 32.90, 32.955), g.cyl((16.70, YL - 1.0, 32.72), (16.70, YL - 1.0, 32.92), .028, 16)),
               at=(bpv[0], q[0], bpv[1]), parent=bk, bevel=0)
    A.screw("AS_Screw", .164, .30, (bpv[0], q[0] - .003, bpv[1]), AY, "fil", through=[bb], into=bk, parent=bk)             # D-215
    for z in (ZA + z1 + .003, ZA + z0 - .003 - .29):
        b = A.add("AS_BrakeBlock", g.box(16.52, 16.88, YL - 1.15, q[0] - .002, z, z + .29), at=(16.70, YL - 1, z), parent=bb, bevel=0)
        A.screw("AS_Screw", .138, .48, (16.70, YL - 1.15, z + .145), AY, "fil", through=[b], into=bb, parent=b)             # G-125 6-48 × 1/2
    hk = .028 + .0094 + .004                # 鉤的鋼絲中心在掛腳的外側
    A.spring("AS_BrakeSpring", bb, (16.70 - hk, YL - 1.0, 32.785), bk, (17.66 + hk, YL - 1.0, 32.785), .145, .0188, 24, {})
    A.route("AS_BrakeSpring", [(0, 0, -.16), (0, -1, 0)])                       # 兩端的鉤往下脫出掛腳，再往前
    # 釋放桿 (6) D-1966：直臂頂著煞車的右緣，左端的塊鎖調整螺絲 (8)；升降架抬起長桿 (7) 的左端，右端就壓下螺絲，放開煞車
    tr = A.add("AS_BrakeTrip", g.union(g.ex("y", g.hull_circles([(*tpv, .13), (16.15, 32.60, .09)], 24), *q), g.ex("y", g.thick([tpv, (17.41, 33.78)], [.24, .14]), *q),
                                       g.ex("y", g.hull_circles([(17.41, 33.78, .07), (16.995, 33.80, .06)], 20), *q), g.box(16.0, 16.30, YL - .97, q[1], 32.46, 32.72)), at=(*tpv[:1], q[0], tpv[1]), parent=bk, bevel=0)
    A.screw("AS_Screw", .19, .30, (tpv[0], q[0] - .003, tpv[1]), AY, "fil", through=[tr], into=bk, parent=bk)               # D-1377
    A.screw("AS_Screw", .164, .8125, (16.15, YL - .875, 32.12), (0, 0, 1), "set", into=tr, parent=tr)                       # D-2172 8-32 × 13/16
    nut = A.add("AS_SlideNut", g.nut_ring((16.15, YL - .875, 32.458), (0, 0, -1), .084, .10, .14), at=(16.15, YL - .875, 32.45), parent=tr, bevel=0)
    for it in (tr, nut):
        A.cut(it, g.hole((16.15, YL - .875, 32.0), (16.15, YL - .875, 33.0), .084))
    # 長桿 (7) D-5727：左端在組字升降架下面。升降架底部推它的凸塊沒有圖，左端停在升降架右緣外，不帶動作（C）
    lv = A.add("AS_BrakeLever", g.union(g.ex("y", g.thick([(10.99, 32.56), (13.6, 32.62), (16.05, 33.055)], .15), YL - .95, YL - .80), ycyl(lpv, YL - .95, YL - .80, .14)), at=(lpv[0], YL - .8, lpv[1]), parent=bk, bevel=0)
    A.screw("AS_Screw", .164, .30, (lpv[0], YL - .953, lpv[1]), AY, "fil", through=[lv], into=bk, parent=bk)                # D-354
    # 手動釋放桿 (18) D-4499：鉸在大護板上，和滑桿平行（EP31 Fig. 12：X 17.2–24.2、Z 35.2 的細長件）；右端往上抬，左下的螺絲就把煞車推開
    hp = (17.42, 35.52)
    A.fuse("AS_FacePlateCover", ycyl(hp, YL - .628, YB - .03, .13))
    fg = A.add("AS_ReleaseFinger", g.union(g.ex("y", g.hull_circles([(*hp, .17), (17.32, 34.80, .10)], 24), YL - .71, YL - .632), g.box(17.19, 17.42, YL - .79, YL - .632, 34.67, 34.89),
                                           g.box(17.40, 24.0, YL - .71, YL - .66, 35.10, 35.30), g.box(17.62, 24.0, YL - .71, YL - .45, 35.25, 35.30)), at=(hp[0], YL - .63, hp[1]), parent="AS_FacePlateCover", bevel=0)
    A.screw("AS_Screw", .164, .28, (hp[0], YL - .713, hp[1]), AY, "fil", through=[fg], into="AS_FacePlateCover", parent=fg)  # D-4502
    p = (17.625, YL - .71, 34.78)
    A.screw("AS_Screw", .164, .6875, p, (-1, 0, 0), "set", into=fg, parent=fg)                                              # I-681 8-32 × 11/16
    nut = A.add("AS_SlideNut", g.nut_ring((17.422, p[1], p[2]), (1, 0, 0), .084, .10, .14), at=(17.43, p[1], p[2]), parent=fg, bevel=0)
    A.cut(fg, g.box(17.4205, 17.70, YL - .95, YL - .60, 34.55, 34.965))                                                     # 螺帽的座面：臂在這裡銑平
    for it in (fg, nut):
        A.cut(it, g.hole((16.9, *p[1:]), (18.0, *p[1:]), .084))
    # 右端止擋 D-54（30 em）：兩孔的平板帶斜凸塊，滑座回到起點時右端靠在凸塊的左尖上（EP31 Fig. 12 的 5 號）
    # Fig. 12：左尖 X 23.58、右緣 25.13、Z 33.30–33.88；兩支螺絲在 X 24.50、24.98，就是凸墊的第 2、3 孔
    q, za, zb = 23.58, 33.31, 33.88
    st = A.add("AS_SlideStop", g.union(g.box(q + .15, q + 1.55, YL - .86, YL - .782, za, zb),
                                       g.ex("y", [(q, za), (q + .22, za), (q + .72, zb), (q + .50, zb)], YL + y0 + .005, YL - .782)),
               at=(q, YL - .78, (za + zb) / 2), parent=bk, bevel=0)
    for c in FR.PAD_HOLES[2:4]:
        A.screw("AS_Screw", .19, 1.95, (c[0], YL - .86, c[1]), AY, "fil", through=[st, bk], into="FR_FacePlate", parent=st, hh=.10, hd=.30)
    # 間隔楔緩衝指 D-6389：在長楔下端的正下方，長楔落下時碰到它；肩螺絲 D-1386 當樞軸，升降架上升時由柱底連接塊把它往上推開
    # （EP31 Fig. 5 的 1 號；Harding & Loomis；Linotype Finishing Procedure (G)）。托架 D-4351 的安裝位置為推定
    pv, h = (10.45, 31.30), .045
    pl = g.fillet([(10.95, 31.38), (12.00, 31.38), (12.00, 32.50), (10.95, 32.50)], .12)
    rb = A.add("AS_RollBracket", g.union(g.ex("y", pl, FY[0] - .25, FY[0] - .002), g.ex("y", g.hull_circles([(*pv, .15), (11.20, 31.60, .20)], 24), FY[0] - .25, FY[0] - .05),
                                         ycyl(pv, YL + .085, FY[0] - .10, .15), ycyl((10.86, 31.552), YL - .07, FY[0] - .10, .06)), at=(11.5, FY[0], 32), parent="FR_FacePlate", bevel=0)
    for c in ((11.70, 31.62), (11.28, 32.26)):
        A.screw("AS_Screw", .25, .75, (c[0], FY[0] - .25, c[1]), AY, "fil", through=[rb], into="FR_FacePlate", parent=rb)
    zt = ZA - P.BAND_DOWN - .012            # 頂面在長楔下端之下一點
    xt = 6.00                               # 左尖：EP31 Fig. 5 量得 X 6.0；升降架在上位時尖端抬到 Z 35.33，從傳送長指下端（35.50）底下讓過
    o = [(10.98, zt), (xt + .50, zt), (xt, zt - .28), (xt + .06, zt - .38), (xt + .55, zt - .16), (9.60, pv[1] - h), (10.98, pv[1] - h)]
    bf = A.add("AS_BandBuffer", g.union(g.ex("y", g.fillet(o, [.05, .3, .04, .04, .3, .3, .05]), YL - .08, YL + .08), ycyl(pv, YL - .08, YL + .08, .145)), at=(pv[0], YL, pv[1]), parent=rb, bevel=.008)
    A.screw("AS_Screw", .164, .50, (pv[0], YL - .083, pv[1]), AY, "fil", through=[bf], into=rb, parent=rb)
    A.cut(bf, yhole(pv, YL - 1, YL + .083, .085))

    def tilt(t):                            # 由升降架底塊頂面的右角推開
        s, r = W.elev_slide(t), 0.0
        for x, z in ((8.50, ZA + BASE[1]),):
            d = math.hypot(x - pv[0], z + s - pv[1])
            r = max(r, math.atan2(z + s - pv[1], pv[0] - x) + math.asin((h + .006) / d))
        a, b = pv[0] - xt - .06,pv[1] - (zt - .38)          # 指尖往下彎，連接塊的頂面先碰到這裡
        dz = ZA + BASE[1] + s + .010 - pv[1]
        r = max(r, math.asin(min(dz / math.hypot(a, b), 1.0)) + math.atan2(b, a))
        return math.degrees(r)
    s = demo.schedule()
    A.drive(bf, "ry", "kbd", tilt, sorted({*W.kbd_marks(), *np.linspace(s["up0"], s["up1"], 141), *np.linspace(W.elev_free(), W.elev_free() + W.ELEV_BACK, 141)}))
    A.turn(bf, AY)
    band_return(A, sl, xr, (bx1 + .45, ZA + .60))


def band_return(A, sl, xr, c):
    """滑座右端的手柄、回復帶與發條鼓（LMP Fig. 1-7 的 21、22；C51-2 pp.236–239；LINE49 照片 (25.27, 35.1)）。

    織帶由滑桿右端拉到鼓的下緣。帶長固定：滑座往左走多少，鼓就放出多少，轉角＝滑座行程／帶在鼓上的半徑。
    外面看得到的是固定的蓋 D-4436，鼓 D-4430 在裡面；鼓裡的發條 D-4431 看不到，沒有建。"""
    zt, y0 = ZA - .35, YL - 1.25            # 滑桿頂面、前面
    u = lambda t: P.X_LINE_ASM - W.asm_slide(t)                 # 滑座往左的行程
    ts = W.kbd_marks()
    bz, th = 34.282, .02                    # 帶的底面、厚
    r = c[1] - bz - th / 2                  # 帶中心的半徑
    yw = (YL - .225, YL + .025)             # 帶寬 ¼ 吋
    # 滑桿右端的實心段：手柄 D-3292 與帶夾的螺絲孔
    A.fuse(sl, g.box(22.86, xr - .01, y0 + .05, YL - .90, zt - .24, zt - .05), g.box(23.10, xr - .01, y0 + .05, y0 + .25, 33.45, zt - .05))
    h = (23.34, 33.62)
    kn = A.add("AS_SlideHandle", g.union(ycyl(h, y0 - .52, y0 - .003, .12, ch=.02), ycyl(h, y0 - .02, y0 + .20, .08)), at=(h[0], y0, h[1]), parent=sl, bevel=0)
    A.cut(sl, yhole(h, y0 - .1, y0 + .21, .082))
    # 帶夾 D-4435：鎖在滑桿頂面，往後折到帶的平面；夾蓋 D-5212 壓住帶端
    cp = A.add("AS_BandClip", g.union(g.box(22.95, 23.50, YL - 1.22, YL - .87, zt + .002, zt + .034), g.box(22.95, 23.50, YL - .90, YL - .87, zt + .002, bz - .002),
                                      g.box(22.95, 23.50, YL - .90, YL + .04, bz - .034, bz - .002), ycyl_z((23.03, YL - .10), bz - .12, bz - .03, .07)), at=(23.2, YL - 1, zt), parent=sl, bevel=0)
    for x in (23.08, 23.37):                # D-4495 4-48 × .140
        A.screw("AS_Screw", .112, .14, (x, YL - 1.06, zt + .034), (0, 0, -1), "pan", through=[cp], into=sl, parent=cp)
    x0 = 23.12                              # 帶的左端
    cap = A.add("AS_BandCap", g.union(g.box(22.95, 23.36, yw[0] - .02, yw[1] + .01, bz + th + .002, bz + th + .034), g.box(22.95, x0 - .01, yw[0] - .02, yw[1] + .01, bz, bz + th + .034)), at=(23.1, YL, bz), parent=cp, bevel=0)
    A.screw("AS_Screw", .112, .14, (23.03, YL - .10, bz + th + .034), (0, 0, -1), "pan", through=[cap], into=cp, parent=cap)       # F-6155 4-48 × 3/16
    # 帶：固定在帶夾與切點之間的一段（長度由形狀鍵跟著滑座變化），以及繞在鼓上的一圈
    # 直段的右端在蓋裡面、離鼓上那一圈 .05 就停（外面看不到），兩段才能分開拆
    fix = A.add("AS_ReturnBand", g.box(x0, c[0] - .26, *yw, bz, bz + th), at=(c[0], YL, bz), parent="AS_FacePlateCover", bevel=0)
    v = np.array(fix.mesh.v)
    v[v[:, 0] < -.5, 0] -= 1.0
    A.shape(fix, "len", g.Mesh(v, fix.mesh.f, fix.mesh.m))
    A.drive(fix, "key:len", "kbd", u, ts)
    s = lambda q: [(a - YL, b) for a, b in q]
    prof = [(YL - .29, .52), (YL - .29, .80), (YL - .235, .80), (YL - .235, .66), (YL + .035, .66), (YL + .035, .80), (YL + .09, .80), (YL + .09, .52)]
    dr = A.add("AS_ReturnDrum", g.cut(g.union(g.ring(s(prof), (c[0], YL, c[1]), AY, 64), ycyl(c, YL + .04, YL + .09, .60), ycyl(c, YL - .29, YL + .09, .20)), yhole(c, YL - 1, YL + 1, .127),
                                      g.box(c[0] - .15, c[0] + .15, yw[0] + .02, yw[1] - .02, c[1] + .585, c[1] + .70)), at=(c[0], YL, c[1]), parent="AS_FacePlateCover", bevel=0)
    A.drive(dr, "ry", "kbd", lambda t: math.degrees(u(t) / r), ts)
    A.turn(dr, AY)
    lap = A.add("AS_ReturnBand", g.ring([(yw[0] - YL, .662), (yw[0] - YL, r + th / 2 - .022), (yw[1] - YL, r + th / 2 - .022), (yw[1] - YL, .662)], (c[0], YL, c[1]), AY, 64), at=(c[0], YL, c[1]), parent=dr, bevel=0)

    def loose(v):                           # 拆的時候把帶從鼓上鬆開，過得了兩片凸緣（半徑 .80）
        w = v[:, [0, 2]] - np.array(c)
        out = v.copy()
        out[:, [0, 2]] += w / np.maximum(np.linalg.norm(w, axis=1), 1e-6)[:, None] * .16
        return out
    A.snap(lap, loose)
    A.touch("AS_ReturnBand", "AS_ReturnDrum", "帶繞緊在鼓面上", .10)
    ft = A.add("AS_BandFastener", g.box(c[0] - .14, c[0] + .14, yw[0] + .03, yw[1] - .03, c[1] + .587, c[1] + .638), at=(c[0], YL, c[1] + .6), parent=dr, bevel=0)       # D-5479：帶端在鼓上的固定件；平的，兩角也要在鼓面半徑 .66 之內
    A.screw("AS_Screw", .086, .06, (c[0], YL - .10, c[1] + .638), (0, 0, -1), "flat", through=[ft], into=dr, parent=ft, hd=.13)
    # 蓋 D-4436：左邊開口讓帶通過，左下的耳鎖在大護板上；旋鈕 D-4437 在柱端，轉它調發條的鬆緊
    prof = [(YL - .50, .21), (YL - .50, .96), (YL - .46, 1.0), (YL + .30, 1.0), (YL + .30, .95), (YL - .45, .95), (YL - .45, .21)]
    e = (c[0] - 1.09, c[1] - .30)
    cv = A.add("AS_DrumCover", g.union(g.cut(g.ring(s(prof), (c[0], YL, c[1]), AY, 64), g.box(c[0] - 1.1, c[0] - .4, yw[0] - .03, yw[1] + .03, bz - .06, bz + .08)),
                                       g.cut(g.ex("y", g.hull_circles([(*e, .13), (c[0] - .90, c[1] - .24, .16)], 24), YL + .26, YL + .30), ycyl(c, YL, YL + 1, .96))), at=(c[0], YL, c[1]), parent="AS_FacePlateCover", bevel=0)
    A.fuse("AS_FacePlateCover", ycyl(c, YL - .60, YB - .03, .125), ycyl(c, YL + .095, YB - .03, .30), ycyl(e, YL + .302, YB - .03, .12))
    A.screw("AS_Screw", .112, .125, (e[0], YL + .26, e[1]), AY, "pan", through=[cv], into="AS_FacePlateCover", parent=cv)       # E-192 4-48 × 1/8
    A.add("AS_DrumKnob", g.cut(g.union(ycyl(c, YL - .76, YL - .60, .30, ch=.04), ycyl(c, YL - .62, YL - .504, .19)), yhole(c, YL - .605, YL, .127)), at=(c[0], YL - .5, c[1]), parent="AS_FacePlateCover", bevel=0)


def ycyl_z(c, z0, z1, r):
    """直立圓柱，c＝(X, Y)。"""
    return g.cyl((*c, z0), (*c, z1), r)


# ── 8 手柄組（C51 p.250–251；軸位見約定表 25b，屬鍵盤群） ─────────
HA = (KB.KB_Y[0] - .45, KB.Z1 - 4.05)       # 軸心 (Y, Z) ＝ (−27.10, 24.70)：Y 由側面照（鍵盤前緣之前），Z 由 LINE49 正面照與 EP31 Fig. 6
HX = (9.30, 29.0)
LINKL = 3.38                                # 連桿孔距 B：EP31 Fig. 5、12（下端與軸同高、上端 Z 28.1）；C51-2 p.250 的長寬比相符


def lever_geo():
    """槓桿臂長：升降架在下位時臂水平、連桿垂直（EP31 Figs. 5、12），升起時往上轉約 26°。"""
    return LINKP[0] - HA[0]


def handle_angle(dz, r):
    """升降架升高 dz 時槓桿的仰角（度）：兩圓相交，取下方解。"""
    y, z = LINKP[0] - HA[0], LINKP[1] + dz - HA[1]
    d = math.hypot(y, z)
    c = (r ** 2 + d ** 2 - LINKL ** 2) / (2 * r * d)
    return math.degrees(math.atan2(z, y) - math.acos(c))


def handle(A, bk):
    r = lever_geo()
    a0 = handle_angle(0.0, r)
    ts = W.kbd_marks()

    def xc(x0, x1, y, z, q, **k):
        return g.cyl((x0, y, z), (x1, y, z), q, **k)
    sh = A.add("AS_ElevLeverShaft", xc(*HX, *HA, .22, ch=.03), at=(HX[0], *HA), parent=None, bevel=0)
    A.drive(sh, "rx", "kbd", lambda t: handle_angle(W.elev_slide(t), r) - a0, ts)
    A.turn(sh, (1, 0, 0))
    # 兩個軸承座：接在鍵盤本體前壁兩端。EP31 Fig. 12 與博物館機右側照：左端是一段淺色的套，右端是直徑 1.6 的圓凸台（X 26.74–27.85），手柄的轂貼著它
    b0, b1 = (KB.XL[0], KB.XL[0] + .75), (KB.XR[1] - .41, KB.XR[1] + .70)
    # 套管 BB-713：直徑 .81（照片是原來 .60 的 1.35 倍），左端 1 吋是較粗的亮套
    A.add("AS_ElevShaftSleeve", g.cut(g.union(xc(b0[1] + .02, b1[0] - .03, *HA, .405, ch=.02), xc(b0[1] + .02, b0[1] + 1.0, *HA, .435, ch=.03)), g.hole((0, *HA), (40, *HA), .2215)), at=(b0[1] + .05, *HA), parent=sh, bevel=0)
    for (a, b), rb, x1 in ((b0, .47, b0[1]), (b1, .80, KB.XR[1])):
        A.fuse("KB_Body", g.union(xc(a + .001, b - .001, *HA, rb, ch=.04), g.ex("x", g.hull_circles([(*HA, .42), (HA[0] + .55, HA[1] - .15, .36), (HA[0] + .55, HA[1] - .75, .30)]), a + .001, x1 - .001)))
        A.cut("KB_Body", g.hole((a - .5, *HA), (b + .5, *HA), .286))
        c = min((a + b) / 2, b - .375)
        bu = A.add("AS_ElevBushing", xc(c - .371, c + .371, *HA, .285, bore=.2215), at=(a, *HA), parent="KB_Body", bevel=0)       # BB-433：管壁一端有小孔（C51-2 p.250），當油孔
        xo = c
        A.oil("KB_Body", (xo, HA[0], HA[1] + rb), (0, 0, 1), .125, rb - .12)
        A.cut(bu, g.hole((xo, HA[0], HA[1] + .1), (xo, HA[0], HA[1] + .5), .0625))
    # 左端槓桿 → 連桿 → 升降架底銷
    lx = (HX[0] - .15, HX[0] + .08)
    q = (HA[0] + r * math.cos(a0 * D), HA[1] + r * math.sin(a0 * D))
    ax = np.array([math.cos(a0 * D), math.sin(a0 * D)])
    on = lambda s, o=0.0: tuple(np.array(HA) + ax * s + np.array([-ax[1], ax[0]]) * o)
    # BB-478（C51-2 p.250）：由轂出來先直（約全長 46%，左右各有凸緣），接著往左彎成 S 形，末端再直；末端右側有小凸耳。
    # 末端 X 由 EP31 Figs. 5、12 讀（7.6–7.9），在鍵盤止擋（KB_StopBracket，X 8.1 起）的左外側；臂的高度 .7 → .45 由 Fig. 5、12 量，凸緣的厚度 C
    xm, xe = sum(lx) / 2, 7.73
    at = lambda s: HA[0] + s
    plan = g.thick([(xm, at(0)), *g.spline([(xm, at(4.35)), (xm - .10, at(5.05)), (xm - .55, at(5.80)), (xm - 1.12, at(6.60)), (xe + .06, at(7.35)), (xe, at(7.95))], 6), (xe, at(r + .4))], .22, cap="flat")
    side = g.union(g.ex("x", g.hull_circles([(*on(.2), .33), (*on(4.8), .35)]), 7, 10), g.ex("x", g.hull_circles([(*on(4.8), .35), (*on(7.8), .24)]), 7, 10), g.ex("x", g.hull_circles([(*on(7.8), .24), (*q, .23)]), 7, 10))
    wt = g.turned((xm - .06, HA[0] - .55, HA[1]), (0, -1, 0), [(0, .24), (.12, .25), (.30, .38), (.55, .49), (.80, .53), (1.05, .49), (1.30, .35), (1.45, .17), (1.50, .03)], 36)
    v = np.array(wt.v)
    v[:, 2] = HA[1] + (v[:, 2] - HA[1]) * .72                   # 扁橢圓的配重：寬 1.06、長約 1.5，高 C
    m = g.union(g.common(g.ex("z", plan, HA[1] - 1, HA[1] + 1), side), g.ex("z", g.hull_circles([(xm, at(.45), .20), (xm, at(4.45), .20)]), HA[1] - .06, HA[1] + .06),
                g.box(xe, xe + .32, at(8.30), at(8.90), HA[1] - .28, HA[1] + .10, ch=.03),                    # 小凸耳：在止擋頂面（Z 24.2）之上
                xc(lx[0], lx[1] + .30, *HA, .40, ch=.03), g.cyl((xm - .06, HA[0] - .28, HA[1]), (xm - .06, HA[0] - .80, HA[1]), .20), g.Mesh(v, wt.f, wt.m))
    # BB-47 ¼ × 1 3/8：把槓桿、手柄釘在軸上；轂沿銷的方向加長成橫筒
    xh, un = lx[1] + .05, np.array([0, -ax[1], ax[0]])
    m = g.union(m, g.cyl(np.array([xh, *HA]) - un * .66, np.array([xh, *HA]) + un * .66, .20, ch=.03))
    lv = A.add("AS_ElevLever", g.cut(m, g.hole((lx[0] - 1, *HA), (lx[1] + 1, *HA), .2205)), at=(xe - .11, *q), parent=sh, bevel=0)
    A.pin("AS_ElevLeverPin", .25, np.array([xh, *HA]) - un * .6875, np.array([xh, *HA]) + un * .6875, through=[lv, sh], parent=sh)
    # 連桿 D-5392 在槓桿左側：下半 X 7.45–7.59、上半 X 7.80–7.94，折彎在 Z 26.55–26.85（Fig. 5；型錄的折彎也在上端起約 45%）
    kx, ku = (7.45, 7.59), (7.80, 7.94)
    # H-139：連桿下端的階級螺絲，由左側鎖進槓桿
    A.add("AS_ElevLinkScrew", g.turned((kx[0] - .12, *q), (1, 0, 0), [(0, .19), (.115, .19), (.1151, .125), (.285, .125), (.2851, .095), (.48, .095)], 24), at=(kx[0], *q), parent=lv, bevel=0)
    A.cut(lv, g.hole((xe - .5, *q), (xe + .5, *q), .0955))
    c0, c1 = sum(kx) / 2, sum(ku) / 2
    m = g.common(g.ex("y", g.thick([(c0, q[1] - .3), (c0, 26.52), (c1, 26.88), (c1, LINKP[1] + .3)], .14, r=.12, cap="flat"), YL - 1, YL + 1), g.ex("x", g.hull_circles([(*q, .20), (*LINKP, .20)]), 7, 8.5))
    lk = A.add("AS_ElevLink", g.cut(m, *[g.hole((7, *p), (8.5, *p), .127) for p in (q, LINKP)]), at=(kx[0], *q), parent=lv, bevel=0)
    A.aim(lk, bk, (kx[0], *LINKP), {"kbd": ts})
    # 扣簧 BB-479：鎖在升降架凸耳前面（G-119 6-48 × 1/4 兩支；Fig. 5 在 (8.09, 28.21) 看得到一支），左端往後彎到連桿外側擋住，免得連桿從短柱滑出
    yq, zs = YL - .50, 28.21
    rs = A.add("AS_ElevLinkSpring", g.ex("z", g.thick([(8.49, yq - .015), (7.685, yq - .015), (7.685, YL - .02)], .025, cap="flat"), zs - .09, zs + .09),
               at=(8.2, yq, zs), parent="AS_ElevFront", bevel=0)
    for x in (8.09, 8.36):
        A.screw("AS_Screw", .138, .25, (x, yq - .028, zs), AY, "pan", through=[rs], into="AS_ElevFront", parent="AS_ElevFront", hh=.06, hd=.21)
    # 右端手柄與平衡彈簧
    hx = (KB.XR[1] + .72 + HX[1]) / 2        # 轂 X 27.87–29.0，貼著右端的圓凸台（交辦單量自 Fig. 12）
    p1 = (HA[0] - 5.8, HA[1] - .55)         # 尾端：LINE49 與華盛頓郵報機右側照各得 Z 24.2、24.3（Y −32.6）
    e =(HA[0], HA[1] - 1.4)
    th = (handle_angle(P.Z_DEL - P.Z_ASM, r) - a0) / 2 * D
    pt = (-math.sin(th), -math.cos(th))     # 掛鉤銷預傾半個擺角，行程中點時直立
    ud = (np.array(p1) - HA) / np.linalg.norm(np.array(p1) - HA)
    on2 = lambda s: tuple(np.array(HA) + ud * s)                # 短粗的圓把手，尾端是半球；軸端是夾塊（華盛頓郵報機右側照、LINE49）
    m = g.union(g.ex("x", g.hull_circles([(*HA, .52), (*on2(.75), .50)]), hx - .31, hx + .31), g.ex("x", g.hull_circles([(*on2(.9), .46), (*on2(1.75), .36)]), hx - .31, hx + .31),
                g.turned((hx, *on2(1.6)), (0, *ud), [(0, .34), (.3, .36), (2.0, .43), (3.9, .47), (4.10, .44), (4.24, .35), (4.33, .22), (4.37, .06)], 32),
                g.ex("x", g.hull_circles([(*HA, .40), (*e, .17)]), hx - .16, hx + .16), xc(hx - .55, hx, e[0] + pt[0] * .52, e[1] + pt[1] * .52, .07),
                g.ex("x", g.hull_circles([(*e, .17), (e[0] + pt[0] * .52, e[1] + pt[1] * .52, .12)]), hx - .16, hx + .16),
                g.cyl((hx - .48, e[0] + pt[0] * .54, e[1] + pt[1] * .54), (hx - .48, e[0] - pt[0] * .14, e[1] - pt[1] * .14), .028))      # 直立短銷掛彈簧鉤
    un = np.array([0, *(np.array(p1) - HA)]) / math.hypot(p1[0] - HA[0], p1[1] - HA[1])
    un = np.array([0, -un[2], un[1]])       # 與手柄垂直
    m = g.union(m, g.cyl(np.array([hx, *HA]) - un * .66, np.array([hx, *HA]) + un * .66, .18, ch=.02), xc(KB.XR[1] + .72, HX[1] - .01, *HA, .50, ch=.04))
    hd =A.add("AS_ElevHandle", g.cut(m, g.hole((hx - 1, *HA), (hx + 1, *HA), .2205)), at=(hx, *HA), parent=sh, bevel=0, handle=1)
    A.pin("AS_ElevLeverPin", .25, np.array([hx, *HA]) - un * .6875, np.array([hx, *HA]) + un * .6875, through=[hd, sh], parent=sh)
    sx = hx - .48
    pb = (sx, HA[0] + 6.15, HA[1] - 1.4)
    # 彈簧固定端：可調的鉤 H-375 穿過鍵盤本體的耳片，用兩面的螺帽 BB-221 定位。
    # EP31 Fig. 6（16 號的右端）：耳片是側板底緣以下、本體側壁外面伸出的一片直立薄耳，Y −20.1、Z 24.1–23.2；側板在它上面，不碰它
    A.fuse("KB_Body", g.box(KB.XR[1] - .15, sx + .28, pb[1] + .66, pb[1] + .85, pb[2] - .30, KB.WALL - .02))
    y0, rk = pb[1], .045
    path = [(sx, y0 + .60, pb[2]), (sx, y0 + .34, pb[2]), (sx, y0 + .24, pb[2] - .12), (sx, y0 + .06, pb[2] - .13), (sx, y0, pb[2] - .06), (sx, y0, pb[2] + .06), (sx, y0 + .05, pb[2] + .12)]
    hk2 = A.add("AS_ElevSpringHook", g.union(g.sweep(g.fillet_path(path, .05), g.circle(0, 0, rk, 12), ref=(1, 0, 0)), g.cyl((sx, y0 + .52, pb[2]), (sx, y0 + 1.12, pb[2]), .095, ch=.02)), at=(sx, y0, pb[2]), parent="KB_Body", bevel=0)
    A.cut("KB_Body", g.hole((sx, y0 + .6, pb[2]), (sx, y0 + 1.2, pb[2]), .0965))
    nt = A.add("AS_ElevSpringNut", g.nut_ring((sx, y0 + .851, pb[2]), (0, 1, 0), .095, .13, .15625), at=(sx, y0 + .9, pb[2]), parent=hk2, bevel=0)
    A.cut(nt, g.hole((sx, y0 + .5, pb[2]), (sx, y0 + 1.5, pb[2]), .0955))
    fix = "KB_Body" if "KB_Body" in A.items else "FR_FacePlate"           # 鍵盤還沒建立時，先掛在同樣固定的面板
    hk = .028 + .037 + .005                 # 鉤的鋼絲中心在銷的外側
    A.spring("AS_ElevSpring", hd, (sx, e[0] - hk, e[1]), fix, (pb[0], pb[1] + rk + .042, pb[2]), .426, .074, 45, {"kbd": ts}, ends="hook")


# ── 9 間隔楔盒 ───────────────────────────────────────────────────
SBX = (7.50, 11.30)                         # 盒的左右端（左端之外是移轉通道） B：照片（notes/14）
BXY = (.475, .565)                          # 前、後板的 |y|
HOOK = 0.055                                # 擋板 6 高過第一支長楔下端的量：3/64–1/16（Harding p.87）
EARZ = P.BAND_SLEEVE - P.BAND_EAR_H         # 耳底離參考點的高度
SBPIN = (sum(W.SB_PAWL) / 2, W.SB_PAWL_SHAFT[1])      # pawl 掛在 pawl 桿上的銷（長螺絲的尖端），平時與桿軸同高
KY = (.570, .635)                           # 橫桿左臂的 |y|：組字入口下板背面的溝內、上軌耳座加工面之前


def boxline(x):
    """盒前、後板的上緣：X 8.9 以左平，以右平行於耳軌（照片兩角 47.24、46.2，notes/14）。"""
    return 47.24 - max(0.0, x - 8.90) * math.tan(W.SB_SLOPE * D)


def spaceband(A):
    """LMP Fig. 1-6、pp.85–88；C51-1 印刷 p.224–227。d＝離字模行中心面的距離。"""
    ze = W.SB_Z0 + EARZ                     # 最前面那支的耳底
    xm = sum(SBX) / 2
    tn = math.tan(W.SB_SLOPE * D)
    et = P.BAND_EAR_T
    xl, zf = W.SB_X1 - et - .012, P.Z_TRF + EARZ - .003
    ln = lambda x: ze - .003 - (x - (W.SB_X0 - et)) * tn        # 耳軌面
    x0, x1 = SBX
    d0, d1 = BXY
    zb = 41.40
    fy = lambda s, a, b: sorted((YL + s * a, YL + s * b))
    # 前板 D-782、後板 D-783：輪廓由 C51-1 p.224 單件照對外框換算，再以 EP31 Fig. 5 核對（B）；各層的厚度、凹凸深度照片讀不出（C）。
    # 由前往後：前板的框、前板的實板 web、後板往前凸的大孔板、間隔楔、後板的框。web 與大孔板的左端都伸出盒外 .25 接移轉通道
    c3 = (9.42, 44.05)                      # 盒固定螺絲 3 B：p.224 換算 (9.40, 44.17)、Fig. 5 扣掉框邊殘差 (9.45, 44.05)
    posts = ((7.80, 42.28), (10.35, 41.66))                     # D-164：Fig. 5 (7.77, 42.2)、(10.3, 41.7)，p.224 (7.81, 42.42)、(10.34, 41.72)
    doz = ((7.72, 44.9), (11.05, 45.3))     # 後板對面板的定位銷
    dw = .31                                # 實板內面：長楔半寬 .28；pawl（.368–.404）在實板右端之外 C
    ear = [(x1, zb), (x1, 46.47), (x1 - .15, 46.47), (x1 - .15, boxline(x1 - .15)), (8.90, 47.24), (x0, 47.24)]          # 右柱頂端高出斜邊
    top = lambda w: [(w, boxline(w) - .42), (8.90, 46.80), (x0 + .36, 46.80)]
    # 後板：窗的下緣在大孔上方鼓起；底下是左腳、弧形薄條、右腳，右腳與右柱之間有一條窄縫。實板與底條之間是漆黑的凹面，不透光
    out = g.ccw(g.fillet([(x0, 41.90), (8.05, 41.90), (8.24, 42.06), (8.34, 42.40), (9.20, 42.15), (10.13, 41.93), (10.15, 41.62), (10.32, zb), (10.89, zb), (10.89, 42.08), (10.955, 42.08), (10.955, zb), *ear],
                         [.08, .1, .1, .06, .3, .04, .05, .05, .03, .03, .03, 0, .03, .06, .05, 0, .3, .05]))
    win = g.fillet([(x0 + .36, 44.80), (8.90, 44.45), (9.18, 44.66), (9.68, 44.68), (9.98, 44.40), (10.14, 44.20), (10.73, 44.20), *top(10.73)], [.05, .3, .4, .4, .4, .3, .2, .2, .2, .12])
    # 大孔板：D-783 往前凸到間隔楔「前面」的那一片（三張實機照交會 Y −17.2…−17.35；LMP Fig. 1-6 的楔由它上緣露出）。
    # 楔由左邊沿軌滑進來，所以它不能在左上方橫接後板；這裡由楔下端以下的左腳往上接，接法是 C
    slab = g.union(g.ex("y", g.ccw(g.fillet([(7.25, 45.33), (7.25, 44.05), (7.49, 43.93), (8.18, 43.93), (8.50, 43.70), (8.76, 43.49), (9.53, 43.18), (10.07, 43.00), (10.60, 42.95), (10.60, 44.04), (10.50, 44.05), (10.33, 44.24)],
                                            [.03, .03, .03, .4, .9, .9, .9, .9, .02, .02, .04, .1])), YL - .40, YL - dw),
                   ycyl(c3, YL - .40, YL - dw, .62), g.ex("y", [(7.56, 42.80), (8.10, 42.80), (8.10, 44.10), (7.56, 44.10)], YL - .40, YL - dw))
    foot = ([(7.56, 41.93), (8.04, 41.93), (8.20, 42.08), (8.22, 42.85), (8.00, 42.98), (7.56, 42.98)], [(10.17, 41.63), (10.32, 41.46), (10.65, 41.46), (10.65, 41.78), (10.58, 41.91), (10.17, 41.99)])        # 兩腳抵住前板，D-164 由前板鎖進來
    strip = [(8.10, 42.90), (8.36, 42.42), (9.20, 42.17), (10.18, 41.93), (10.18, 42.02), (9.20, 42.36), (8.40, 42.72)]
    back = A.add("AS_SBBoxBack", g.union(g.ex("y", out, YL + d0, YL + d1, [win]), g.cut(slab, yhole(c3, YL - 1, YL, .33)),
                                         g.ex("y", g.ccw(strip), YL + .38, YL + d0 + .02), *[g.ex("y", g.ccw(f), YL - d0, YL + d0 + .02) for f in foot],
                                         ycyl(c3, YL + d0 + .02, FY[0], .30), *[ycyl(c, YL + d0 + .02, FY[0], .17) for c in doz]),
                 at=(xm, FY[0], zb), parent="FR_FacePlate", bevel=0)
    # 前板：窗開到 pawl 桿下面，下緣是由左上往右下的弧；實板在大孔左邊降下來讓出螺絲刀，下緣與底條之間是貫穿的斜長縫
    out = g.ccw(g.fillet([(x0, 41.75), (9.72, 41.75), (10.02, zb), *ear], [.05, .15, .12, .05, .06, .05, 0, .3, .05]))
    win = g.fillet([(x0 + .36, 43.33), (8.45, 42.92), (9.24, 42.46), (10.15, 42.16), (10.88, 42.08), *top(10.88)], [.03, .9, 1.5, 1.5, .05, .12, .2, .12])
    web = g.fillet([(7.25, 45.42), (7.25, 44.12), (7.50, 43.98), (7.94, 43.62), (10.62, 42.50), (10.62, 43.04), (9.81, 43.41), (9.08, 43.74), (8.82, 43.97), (8.60, 44.42), (8.34, 44.84), (7.94, 45.10)],
                   [.03, .03, .03, .05, 0, 0, .9, .7, .5, .6, .5, .6])
    link = lambda b: g.ccw([(10.30, 43.18), (10.30, 42.64), (b, 42.64 - (b - 10.30) * .418), (b, 43.18 - (b - 10.30) * .457)])
    bar = [(8.35, 42.93), (8.30, 42.24), (9.40, 41.80), (10.10, 41.80), (10.10, 42.16), (9.24, 42.45)]
    front = A.add("AS_SBBoxFront", g.cut(g.union(g.ex("y", out, YL - d1, YL - d0 - .002, [win]), g.ex("y", g.ccw(web), YL - .50, YL - .404), g.ex("y", g.ccw(bar), YL - .50, YL - .38),
                                                 g.ex("y", link(10.62), YL - d1 + .002, YL - .49), g.ex("y", link(10.95), YL - d1 + .002, YL - .534)),           # 實板右端從鉸鏈板前面接到右柱
                                         g.ex("y", g.fillet([(7.96, 41.60), (8.16, 41.90), (8.26, 42.18), (8.80, 41.94), (9.40, 41.72), (9.40, 41.60)], [0, .1, .04, .1, 0, 0]), YL - 1, YL - .52)),    # 底條下方退後的三角面
                  at=(xm, YL - d0, zb), parent=back, bevel=.01)
    A.screw("AS_Screw", .375, .625, (c3[0], YL + d0, c3[1]), AY, "fil", through=[back], into="FR_FacePlate", hh=.17, hd=.56, parent=back)
    for c in posts:                         # D-164 ¼-24 × 15/16
        A.screw("AS_Screw", .25, .9375, (c[0], YL - d1, c[1]), AY, "fil", through=[front], into=back)
    c = (10.55, 41.53)                      # D-332 1/8 × 3/4：前板右腳螺絲右下的小孔（p.224）
    A.pin("AS_SBDowel", .125, (c[0], YL - d1 + .001, c[1]), (c[0], YL - d1 + .75, c[1]), through=[front, back], parent=back)
    for c in doz:                           # D-401 1/8 × 7/16
        A.pin("AS_SBDowel", .125, (c[0], FY[0] - .22, c[1]), (c[0], FY[0] + .2175, c[1]), through=[back, "FR_FacePlate"], parent=back)
    # 側板 5 的斜軌：右端直立的擋肩擋住最前面那支，pawl 抬起時越過擋肩，再順短斜面滑進落道
    xs = W.SB_LANE - et - .004              # 落道左壁：擋肩的垂直面
    xw = W.SB_X0 + .009                     # 擋肩的左面：耳往左下傾，下稜比 SB_X0 再往右 .007
    p = [(x0 + .01, zf), (xl, min(zf, ln(xl))), (xw, ln(xw)), (xw, ze + .078), (xs, ze + .055), (xs, ze - .95), (xl, ln(xl) - .95), (x0 + .01, zf - .95)]
    for s, nm, par in ((-1, "AS_SBRailFront", front), (1, "AS_SBRailBack", back)):
        r = A.add(nm, g.ex("y", p, *fy(s, .408, d0 - .001)), at=(xm, YL + s * .47, ze), parent=par, bevel=0)      # 套片臂外緣 .364、耳外緣 .45：內側給 pawl，外側給軌
        for x in (7.68, 8.95, 10.35):       # D-177 4-48 × 3/16
            A.screw("AS_Screw", .112, .14, (x, YL + s * .408, boxline(x) - .16), (0, s, 0), "flat", through=[r], into=par, hd=.20, parent=par)
        c = (9.70, boxline(9.70) - .17)     # BB-134
        A.pin("AS_SBDowel", .125, (c[0], YL + s * .409, c[1]), (c[0], YL + s * (d1 - .002), c[1]), through=[r, par], parent=par)

    # pawl 7（D-186）：尖端 12 薄而窄，肩部 13 往左鼓出，下端圓孔 15 套在長螺絲上、直槽 14 給片簧。
    # 平時在最高處、被第一支的耳往右推開；凸輪動作時先落到耳下，片簧把尖端推進耳底，回程才把第一支抬過擋肩
    marks = W.sb_marks()
    px, pz = SBPIN
    R = px - W.SB_PAWL_SHAFT[0]
    xt, xr = W.SB_PAWL[0] + .004, W.SB_PAWL[1]                  # 尖端左緣離第二支的耳 .009
    tz = ze + W.SB_LIFT - .003
    q = np.array([(xt, tz), (xr, tz), (xr, pz - .20), (xr - .31, pz - .20), (xr - .31, ze - .72), (xr - .335, ze - .62), (xr - .31, ze - .50), (xt, ze - .26)])
    lean = lambda s: math.degrees(math.asin((W.SB_SIDE + .010) * (1 - s) / (tz - pz)))       # 繞長螺絲往右傾的角度；.010 是耳下稜往右凸出的量
    k, w = math.cos(lean(0) * D), math.sin(lean(0) * D)
    q = [(px + (x - px) * k + (z - pz) * w, pz - (x - px) * w + (z - pz) * k) for x, z in q]
    slot = g.ex("y", g.hull_circles([(px - .002, pz - W.SB_LIFT - W.SB_DIP - .02, .09), (px, pz + .42, .09)], 20), YL - 1, FY[0] - .01)
    la = lambda t: -W.sb_levers(t)[0]
    ps = []
    for s, par in ((-1, front), (1, back)):
        y = fy(s, .368, .404)
        pw = A.add("AS_SBPawl", g.ex("y", q, *y), at=(px, sum(y) / 2, pz), parent=par, bevel=0)
        A.cut(pw, yhole(SBPIN, YL - 1, YL + 1, .057), g.box(px - .045, px + .06, YL - 1, YL + 1, pz + .25, pz + .47))
        A.drive(pw, "z", "kbd", lambda t: W.sb_pawl(t)[0], marks)
        A.drive(pw, "x", "kbd", lambda t: math.sqrt(R * R - W.sb_pawl(t)[0] ** 2) - R, marks)
        A.drive(pw, "ry", "kbd", lambda t: lean(W.sb_pawl(t)[1] / W.SB_SIDE) - lean(0), marks)
        A.turn(pw, AY)
        A.cut(par, slot)
        ps.append(pw)

    # pawl 桿 1（D-462：前桿、後桿以銷鎖在軸 8 上）。只靠自重落下；端部的片簧 2 與長螺絲穿過盒板接 pawl
    pv = W.SB_PAWL_SHAFT
    sh = A.add("AS_SBPawlShaft", ycyl(pv, YL - .72, YL + .72, .125, ch=.02), at=(pv[0], YL, pv[1]), parent=back, bevel=0)
    A.drive(sh, "ry", "kbd", la, marks)
    A.turn(sh, AY)
    A.cut(front, yhole(pv, YL - 1, YL, .127))
    A.cut(back, yhole(pv, YL - .5, FY[0] - .01, .127))
    for s, nm, y1 in ((-1, "AS_SBPawlLever", .72), (1, "AS_SBPawlLeverBack", .72)):
        arm = g.ex("y", g.hull_circles([(*pv, .13), (px, pz, .115)], 20), *fy(s, .578, .635))
        rib = g.ex("y", g.ccw([(pv[0] + .1, pz - .035), (px - .42, pz - .025), (px - .42, pz + .025), (pv[0] + .1, pz + .035)]), *fy(s, .62, .70))
        m = [arm, rib, ycyl(pv, *fy(s, .578, y1), .21, ch=.02)]
        if s > 0:                           # 後桿往右伸出盒外，端部的座鎖調整螺絲 4
            tx = W.SB_TOUCH[0]
            m += [g.ex("y", g.hull_circles([(px, pz + .02, .09), (tx - .12, 42.99, .07)], 20), *fy(s, .578, .635)), g.cyl((tx, YL + .605, 42.92), (tx, YL + .605, 43.08), .125, 28)]
        lv = A.add(nm, g.union(*m), at=(pv[0], YL + s * .6, pv[1]), parent=sh, bevel=0)
        A.cut(lv, yhole(pv, YL - 1, YL + 1, .126))
        A.pin("AS_SBLeverPin", .0625, (pv[0], YL + s * .66, pv[1] - .208), (pv[0], YL + s * .66, pv[1] + .208), through=[lv, sh], parent=sh)
        # 片簧：貼在桿端前面，上端的舌片彎進盒板的槽、插在 pawl 的直槽裡把它往左推
        y2, y3 = .637, .655
        sp = g.union(g.ex("y", g.fillet([(px - .37, pz - .085), (px + .085, pz - .085), (px + .085, pz + .10), (px - .37, pz + .085)], .03), *fy(s, y2, y3)),
                     g.box(px - .035, px + .045, *fy(s, y2, y3), pz + .05, pz + .37), g.box(px - .025, px + .025, *fy(s, .366, y3), pz + .345, pz + .37))
        it = A.add("AS_SBPawlSpring", sp, at=(px, YL + s * y2, pz), parent=lv, bevel=0)
        A.screw("AS_Screw", .112, .073, (px - .25, YL + s * y3, pz), (0, -s, 0), "fil", through=[it], into=lv, parent=lv)
        A.screw("AS_Screw", .112, y3 - .366, (px, YL + s * y3, pz), (0, -s, 0), "fil", through=[it], into=lv, parent=lv)
        A.joint(lv, ps[0 if s < 0 else 1], (px, YL + s * .386, pz), "長螺絲尖端套在 pawl 的孔 15")
    y = YL + .605
    adj = A.pin("AS_SBAdjustScrew", .164, (tx, y, W.SB_TOUCH[1] + .0005), (tx, y, 43.45), parent=lv, ch=.012)
    A.cut(lv, g.hole((tx, y, 42.7), (tx, y, 43.6), .083))
    nut = A.add("AS_SBAdjustNut", g.nut_ring((tx, y, 43.082), (0, 0, 1), .084, .10, .13), at=(tx, y, 43.13), parent=adj, bevel=0)
    A.cut(nut, g.hole((tx, y, 42.7), (tx, y, 43.6), .083))

    # 擋板 6：勾住第一支長楔的下端，pawl 抬高約一半時才讓開（LMP p.88：太短的間隔楔會勾不住）
    e = W.kbd_pose(W.I_SB, 0.0)
    c, s = math.cos(e[4] * D), math.sin(e[4] * D)
    lo = lambda x, z: (e[0] + x * c + z * s, e[2] - x * s + z * c)
    zq, xq = lo(P.BAND_RIGHT, -P.BAND_DOWN)[1], lo(P.BAND_RIGHT, -P.BAND_DOWN + .07)[0] + .006      # 第一支的下端高度、右下稜
    w = .034                                # D-677 滑槽短板：長 3.45 吋，中段兩側有耳鎖在滑槽兩桿的左面，上端收窄往左彎成唇（C51-1 p.224）
    xd = 10.964 - w / 2                     # 左面 10.930：傳送滑座的短指座右面到 10.920
    q = [(xq + w / 2, zq + HOOK), (xq + w / 2, zq - .10), (xd - .03, zq - .70), (xd, zq - 1.05), (xd, zq + HOOK - 3.45)]
    lip = g.ex("y", g.thick(q, w, cap="flat"), YL - .28, YL + .28)
    zt = zq + HOOK - 3.45
    body = [(-.37, zt), (.37, zt), (.37, zt + .55), (.54, zt + .55), (.54, 41.37), (-.54, 41.37), (-.54, zt + .55), (-.37, zt + .55)]
    detain = g.union(lip, g.ex("x", [(YL + a, b) for a, b in body], xd - w / 2, xd + w / 2))
    # 中央托架 11（D-170）：由後板背面往上、往前伸，懸在右端斜軌上方；下面掛中央桿 D-487 與三支銷 D-402。
    # 銷伸在第二至第四支長楔頂端上方（套片兩臂之間），抬起第一支時後面的不會被帶起來
    a, b = 10.22, x1 - .02
    lo = lambda x: ln(x) + .003 + P.BAND_EAR_H + .235
    leg = [(10.45, 45.78), (11.22, 45.78), (11.22, lo(11.22) + .05), (10.45, lo(10.45) + .05)]
    br = A.add("AS_SBCenterBracket", g.union(g.ex("y", g.ccw([(a, lo(a)), (b, lo(b)), (b, lo(b) + .10), (a, lo(a) + .10)]), YL - .18, YL + .655), g.ex("y", g.ccw(leg), YL + d1 + .002, YL + .655)),
               at=(10.8, YL + d1, 46.0), parent=back, bevel=.008)
    for x in (10.62, 11.08):                # D-4455 ½ 吋的座在實機較厚，這裡只到後板內面
        A.screw("AS_Screw", .164, .165, (x, YL + .655, 45.95), (0, -1, 0), "fil", through=[br], into=back, parent=back)
    a, b = 10.24, W.SB_X0 - .107
    bar = A.add("AS_SBCenterBar", g.union(g.ex("y", g.ccw([(a - .35, lo(a - .35) - .22), (b, lo(b) - .22), (b, lo(b) - .001), (a, lo(a) - .001)]), YL - .13, YL + .13)),
                at=((a + b) / 2, YL, lo((a + b) / 2)), parent=br, bevel=0)        # 左端削尖（C51-1 p.224）
    up = np.array([math.sin(W.SB_SLOPE * D), 0, math.cos(W.SB_SLOPE * D)])
    for x in (a + .13, a + .33):            # BB-148、D-5589 8-32 × 5/16；三支銷的左邊
        A.screw("AS_Screw", .164, .29, np.array([x, YL, lo(x) + .10 / up[2] * up[2]]), -up, "flat", through=[br], into=bar, parent=br, hd=.19)
    for k in (1, 2, 3):
        x = W.SB_X0 - et - .03 - k * W.SB_PITCH
        z = ln(x) + .003 + P.BAND_EAR_H + .075
        A.pin("AS_SBCenterPin", .095, (x, YL - .289, z), (x, YL + .289, z), through=[bar], parent=bar, ch=.01)

    # 滑槽（D-2417）：前桿、後桿接在盒板右柱下方，長板鎖在兩桿與盒板的右面。
    # 字模在 Z 38.0 以下由兩桿之間往左通過，所以桿的內面一律退到間隔楔耳外（d .457），長板中段止於 Z 38.02
    dc = (BEAR + .0, .540)
    cx, zc = (10.966, x1), (36.50, zb - .002)
    bars = []
    for s, nm, par in ((-1, "AS_SBChuteFront", front), (1, "AS_SBChuteBack", back)):
        bars.append(A.add(nm, g.box(*cx, *fy(s, *dc), *zc, ch=.012), at=(cx[1], YL + s * .5, zc[1]), parent=par, bevel=0))
        A.pin("AS_SBDowel", .066, (11.205, YL + s * .512, zb - .125), (11.205, YL + s * .512, zb + .125), through=[bars[-1], par], parent=par)     # D-396：避開傳送滑座掣子 DL_Pawl（到 X 11.13）
    pt, zl, zu = .030, 38.02, zc[0] + 5.76                        # 長板長 5.76 吋（p.224 比例）；盒的右面由鉸鏈板以上敞開
    face = g.cut(g.union(g.box(x1 + .002, x1 + .002 + pt, YL - .555, YL + .555, zl, zu), *[g.box(x1 + .002, x1 + .002 + pt, *fy(s, *dc), zc[0], zl + .1) for s in (-1, 1)]),
                 g.box(x1 - 1, x1 + 1, YL - .21, YL + .21, zl + .45, zu - .80), *[g.box(x1 - 1, x1 + 1, *fy(s, .27, .30), zl - 1, zl + .5) for s in (-1, 1)],
                 g.box(x1 - 1, x1 + 1, YL - .60, YL - .40, 41.96, zu + 1))      # 窗、下端彈舌兩側的縫、右前上角讓鉸鏈板的缺口
    lp = A.add("AS_SBChutePlate", face, at=(x1, YL, 41), parent=back, bevel=0)
    for s, par, it in ((-1, front, bars[0]), (1, back, bars[1])):
        for z in (41.7, 40.75, 38.8, 36.8):                       # D-177 4-48 × 3/16 平頭
            c = it if z < zb else par
            A.screw("AS_Screw", .086, .1875, (x1 + .002 + pt, YL + s * (.4985 if z < zb else .520), z), (-1, 0, 0), "flat", through=[lp], into=c, parent=c, hd=.135)
    dp = A.add("AS_SBDetainPlate", detain, at=(xd, YL, zt), parent=bars[1], bevel=0)
    for s, it in ((-1, bars[0]), (1, bars[1])):
        for z in (39.95, 41.10 if s < 0 else 40.30):       # 後桿的上螺絲放低：左邊 Z 40.42 以上是傳送滑座的短指座，螺絲要能往左退出
            A.screw("AS_Screw", .086, .14, (xd - w / 2, YL + s * .4985, z), (1, 0, 0), "flat", through=[dp], into=it, parent=it, seat=.012, hd=.10)
    # 鉸鏈板 9（D-547）：1.04 × 3.65 吋、中央長窗、頂緣右高（C51-1 p.224）；嵌在盒前板右柱背面的淺槽，右邊伸出盒外 .37（EP31 Fig. 5 盒右側的黑色直條 X 11.3–11.7、Z 42.3–45.6）。
    # 繞右下的螺絲 D-4719 往右翻開；底緣左端靠在止擋螺絲 D-548；左緣有 V 形缺口；把手 D-549 在右上。窗讓 pawl 的長螺絲通過
    hx, hy = (10.65, 11.67), (.508, .530)
    hs, hk, hh = (11.51, 42.34), (10.72, 41.94), (11.51, 45.25)
    A.cut(front, g.box(hx[0] - .012, x1 + 1, *fy(-1, .40, hy[1] + .003), 41.985, 45.72))
    A.fuse(front, g.ex("y", g.fillet([(x1 - .10, 42.05), (hx[1], 42.05), (hx[1], 42.60), (x1 - .10, 42.60)], [0, .1, .1, 0]), *fy(-1, hy[1] + .003, d1)))
    o = [(hx[0], 42.00), (hx[1], 42.00), (hx[1], 45.65), (hx[0], 45.30), (hx[0], 44.20), (hx[0] + .075, 44.10), (hx[0], 44.00)]
    hp = A.add("AS_SBHingePlate", g.ex("y", g.fillet(o, [.05, .08, .12, .05, 0, 0, 0]), *fy(-1, *hy), [g.fillet([(10.985, 42.36), (11.32, 42.52),(11.32, 45.10), (10.985, 45.10)], .02)]),
               at=(hs[0], YL - hy[0], hs[1]), parent=front, bevel=0)
    A.screw("AS_Screw", .138, .09, (hs[0], YL - d1, hs[1]), AY, "pan", through=[front], into=hp, hd=.24, hh=.05, parent=front)
    A.screw("AS_Screw", .086, .05, (hk[0], YL - d0 - .001, hk[1]), (0, -1, 0), "pan", into=front, hd=.13, hh=.02, parent=front)
    A.add("AS_SBHandle", g.union(ycyl(hh, YL - d1 - .32, YL - d1 - .10, .13, ch=.05), ycyl(hh, YL - d1 - .12, YL - hy[1] - .001, .06), ycyl(hh, YL - hy[1] - .01, YL - hy[0] - .002, .04)), at=(hh[0], YL - hy[1], hh[1]), parent=hp, bevel=0)
    A.cut(hp, yhole(hh, YL - 1, YL, .041))
    # 盒鎖 D-3634：滾花鈕、長圓板、柱；摩擦墊圈 D-3635、止付螺絲 E-1265
    c = (10.92, 41.73)
    lk = A.add("AS_SBLock", g.union(ycyl(c, YL - d1 - .33, YL - d1 - .06, .13, ch=.02), g.ex("y", g.hull_circles([(c[0] - .17, c[1], .13), (c[0] + .17, c[1], .13)]), YL - d1 - .07, YL - d1 - .022), ycyl(c, YL - d1 - .03, YL - d0 - .004, .06)), at=(c[0], YL - d1, c[1]), parent=front, bevel=0)
    A.add("AS_SBLockWasher", g.cut(ycyl(c, YL - d1 - .021, YL - d1 - .001, .15), yhole(c, YL - 1, YL, .062)), at=(c[0], YL - d1, c[1]), parent=front, bevel=0)
    A.cut(front, yhole(c, YL - 1, YL, .062))
    A.screw("AS_Screw", .086, .10, (c[0], YL - d1 - .20, c[1] - .131), (0, 0, 1), "set", into=lk, parent=lk)
    keylever(A, marks)


def keylever(A, marks):
    """橫桿 H-874、支架 H-3795（C51-1 印刷 p.226；EP31 Fig. 9）。左臂在組字入口下板背面，右臂在面板後面，以短管相連；
    支架掛在導引托架 J-4807 的缺口頂面（FR.KEYBRK）。立桿升起時左端下降，pawl 桿靠自重跟著落下。"""
    hx, hz = W.SB_KEY_HINGE
    tx, tt = W.SB_TOUCH
    rx, r = W.SB_ROD_X, W.SB_TIP_R
    ya, yb = (YL + KY[0], YL + KY[1]), (-14.950, -14.885)
    tip = (tx, tt - r)
    left = g.ccw([(tx, tt - .19), (hx - .4, 42.70), (hx, hz - .19), (hx, hz + .19), (hx - .4, 43.12), (tx, tt - .025)])
    right = g.ccw([(hx, hz - .19), (rx + .1, 42.66), (rx + .1, 42.88), (hx + .3, 43.30), (hx, 43.34)])
    m = g.union(g.ex("y", left, *ya), g.ex("y", g.circle(*tip, r, 40), *ya), g.ex("y", g.circle(hx, hz, .20, 40), *ya), ycyl((hx, hz), ya[0], yb[1], .14),
                g.ex("y", right, *yb), g.ex("y", g.circle(hx, hz, .20, 40), *yb),
                g.ex("y", g.fillet([(rx - .05, 42.8), (rx - .05, 42.36), (rx + .32, 42.36), (rx + .32, KB.SB_HOOK[1]), (rx + .10, KB.SB_HOOK[1]), (rx + .10, 42.8)], [0, .05, .03, .03, .04, 0]), *yb))     # 右端的鉤：鉤住立桿
    q = FR.KEYBRK
    sup = "MG_LeverSupport" if int(A.bom["MG_LeverSupport"]["數量"]) == 1 else "MG_LeverSupport_002"      # F 把導引托架改成一件（約定表 39）之前先掛在右件
    e0, e1 = (YL + .49, ya[0] - .008), (yb[1] + .008, yb[1] + .215)
    s = [g.box(q["x"][0], q["x"][1] - .02, e0[0], e1[1], q["z"] - .15, q["z"])]
    for e in (e0, e1):
        s.append(g.ex("y", g.ccw([(q["x"][0], q["z"] - .02), (hx - .22, hz), (hx - .16, hz - .16), (hx + .16, hz - .16), (hx + .22, hz), (q["x"][0] + 1.3, q["z"] - .02)]), *e))
    s.append(g.box(hx - .46, hx, *e1, hz - .13, hz + .16))      # 止付螺絲 D-99 的凸座
    kb = A.add("AS_SBKeyBracket", g.union(*s), at=(hx, YL + 1, q["z"]), parent=sup, bevel=0)
    for x, y in q["screws"]:                # A-38 ¼-24 × ¾
        A.screw("AS_Screw", .25, .75, (x, y, q["z"] - .15), (0, 0, 1), "fil", through=[kb], into=sup, parent=kb)
    kp = A.add("AS_SBKeyPin", g.union(ycyl((hx, hz), e0[0] + .004, e1[1] + .07, .0625), g.cyl((hx, e1[1] + .07, hz + .055), (hx, e1[1] + .07, hz - .30), .0625)), at=(hx, e1[1], hz), parent=kb, bevel=0)    # H-1240 彎鉸銷
    kl = A.add("AS_SBKeyLever", g.cut(m, yhole((hx, hz), YL, e1[1] + 1, .064)), at=(hx, ya[0], hz), parent=kb, bevel=0)
    A.cut(kb, yhole((hx, hz), YL, e1[1] + 1, .0635))
    A.screw("AS_Screw", .164, .375, (hx - .44, (e1[0] + e1[1]) / 2, hz), (1, 0, 0), "set", into=kb, parent=kb)      # D-99 8-32 × 3/8
    A.drive(kl, "ry", "kbd", lambda t: -W.sb_levers(t)[1], marks)
    A.turn(kl, AY)
    # 組字入口下板背面讓開左臂與支架前耳
    A.cut("AS_EntrancePlateLower", g.ex("y", g.ccw([(11.0, 42.37), (12.4, 42.40), (hx - .4, 42.60), (hx + .5, 42.60), (hx + .5, 43.34), (11.0, 43.34)]), ya[0] - .012, YL + .9),
          g.box(11.0, tx + .28, YL, YL + .9, 42.385, 43.65),            # 左下角整個缺掉：讓調整螺絲與它的螺帽
          g.box(hx - .75, q["x"][1] + .1, e0[0] - .012, YL + .9, hz - .45, 44.9))
    # 導座 H-3221：夾在左臂後面，不讓它前後晃；鎖在面板兩耳之間的腹板上（前面 Y −15.95），螺絲在左臂下面、由正面鎖。
    # 不可以鎖在入口下板背面：左臂夾在中間，入口就拿不下來
    x, yw = 15.54, FY[0] + .25             # 兩片導片中間：螺絲由正面退出
    gd = A.add("AS_SBKeyGuide", g.box(x - .09, x + .09, YL + KY[1] + .006, yw - .002, 41.95, 43.20), at=(x, YL + .67, 42.6), parent="FR_FacePlate", bevel=0)
    A.cut("AS_EntrancePlateLower", g.box(x - .17, x + .17, YL + KY[1] - .25, YL + .9, 41.5, 44.0))
    A.screw("AS_Screw", .138, .65, (x, YL + KY[1] + .006, 42.21), AY, "fil", through=[gd], into="FR_FacePlate", parent=gd)
    A.touch("AS_SBKeyLever", "KB_SpacebandRod", "立桿拉住橫桿右端的鉤", .05)
    A.touch("AS_SBKeyLever", "AS_SBAdjustScrew", "調整螺絲靠 pawl 桿的自重壓在橫桿左端", .10)


def build(A):
    lowr = entrance(A)
    belt(A, lowr)
    blk = drive_train(A)
    chute(A, blk, lowr)
    bk = elevator(A)
    slide(A)
    handle(A, bk)
    spaceband(A)
    teardown(A)


def teardown(A):
    """整機拆解時整組拿下的組合件，依先後（tools/plan_whole.py --rank 4 驗證）。

    入口蓋遮住間隔楔盒前半與護板的螺絲，所以最先走；輸送帶壓著大護板的斜邊；入口整組拿走以後，鍵桿架（m01）才出得來；
    升降架照 Harding & Loomis（1958）的步驟：連桿、緩衝指托架、滑座先拆，再往下滑出兩支導條；下面是起動桿，前面是刀座旋鈕，所以往右讓開再往前。"""
    F = (0, -1, 0)
    low = (0, 0, -.7)                       # 讓開傳送機構的 RE_PawlLatch
    A.unit("圓皮帶右段", ["AS_DriveBelt_002"], [(0, 0, .3), (1, 0, 0)])
    A.unit("入口蓋", ["AS_CoverSupport"], [(0, 0, 1)])
    A.unit("入口蓋鎖扣", ["AS_LatchBracket"], [F])
    A.unit("間隔楔 pawl 前桿", ["AS_SBPawlLever"], [F])
    A.unit("間隔楔盒前半", ["AS_SBBoxFront"], [(0, -.28, 0), low, F])
    A.unit("回復帶與帶夾", ["AS_BandClip", "AS_ReturnBand_001"], [(-1.2, 0, 0), F])            # 帶夾鬆開後往左，把帶拉出發條蓋的開口
    A.unit("組字滑座的滑桿", ["AS_Slide"], [(1, 0, 0)])                                        # 止擋 D-54 與手指先拆，滑桿往右抽出托架的夾口
    A.unit("手動釋放桿", ["AS_ReleaseFinger"], [F])
    A.unit("護蓋扣桿", ["AS_CoverLever"], [F])
    A.unit("組字器護蓋", ["AS_AssemblerCover"], [F])
    A.unit("滑座托架", ["AS_SlideBracket"], [F])
    A.unit("滑槽前軌", ["AS_ChuteRailFront"], [F])
    A.unit("輸送帶", ["AS_Belt"], [F])
    A.unit("輸送帶支撐板", ["AS_BeltPlate"], [F])
    A.unit("皮帶輪", ["AS_BeltPulley"], [F])
    A.unit("大護板", ["AS_FacePlateCover"], [F])
    A.unit("滑槽後軌", ["AS_ChuteRailBack"], [F])
    A.unit("組字入口", ["AS_EntrancePlateLower", "AS_Guide"], [F])
    A.unit("間隔楔盒後半", ["AS_SBBoxBack", "AS_SBWedge", "AS_SBSleeve"], [(0, -1.1, 0), low, F])
    A.unit("橫桿", ["AS_SBKeyLever"], [(1, 0, 0)])
    A.unit("緩衝指與托架", ["AS_RollBracket"], [F])
    A.unit("手柄軸", ["AS_ElevLeverShaft"], [F])
    # 鎖扣的樞軸由後面插在後板上，後面有護板與腹板擋著，跟著升降架一起下來（面板下橫條有讓它通過的淺槽）
    A.unit("組字升降架", ["AS_ElevBack", "AS_ReleasePin", "AS_ElevLatch"], [(0, 0, -7.16), (0, -.36, 0), (.1, 0, 0), (0, 0, 2.46), (2.3, 0, 0), F])     # 脫出導條後往前 .36（前面 .4 就是刀座旋鈕），升回來高過底座的鍵盤左耳，再往右讓開旋鈕
    A.unit("升降架護板", ["AS_ElevShield"], [F])
    A.unit("圓皮帶左段", ["AS_DriveBelt_001"], [(0, .3, 0), (.7, 0, .7)])
    A.unit("複合齒輪", ["AS_IntermediateGear"], [(0, .6, 0), (0, .7, .7)])                    # 齒輪都由面板背面沿軸柱退出
    A.unit("惰輪一", ["AS_IdlePinion_001"], [(0, .6, 0), (0, 0, 1)])
    A.unit("惰輪二", ["AS_IdlePinion_002"], [(0, .6, 0), (0, .7, .7)])
    A.unit("組字座", ["AS_Block"], [F])
    A.unit("左導條", ["AS_GibL"], [(0, -1.0, 0), (1, 0, 0)])
