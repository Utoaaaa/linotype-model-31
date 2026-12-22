"""組字機構（03）：入口與導片、輸送帶、星輪與傳動、滑槽、組字滑座、組字升降架、手柄組、間隔楔盒。

所有動作取自 path.py（elev_slide、asm_slide、kbd_pose）與 demo.py（星輪相位）；尺寸與依據見 docs/modules/03.md。
位置一律相對於中央常數：YL（字模中心面）、FY（面板前後面）、C1（皮帶輪軸）、C2（惰輪）、STAR、bt()（輸送帶座標）、
XA／XB（最左、最右槽道中心）、P.Z_ASM、P.MAG_LO。中央座標平移後只需重跑檢查。
角度慣例：由正面看，(X, Z) 平面逆時針為正＝ry 負值。
"""
import math

import numpy as np

from . import demo, geom as g, params as P, path as W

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
GT = 0.018                                  # 導片厚 C
N_GUIDE = 28
PT = 0.215                                  # 入口斜板厚（含鎖桿後不超過通道壁外 .35）
Z_SPLIT = P.MAG_LO[1] - 2.15                # 上、下入口板的接縫
X_LW, X_RW = (XA - .45, XA - .15), (XB + .09, XB + .35)     # 左、右側牆


def spans():
    """91 個槽道的字模在入口內（離開字模庫、轉正之後）佔用的 X 範圍。"""
    return [(W.fall_x(c) + P.ear_t(c) / 2 - P.mat_w(c), W.fall_x(c) + P.ear_t(c) / 2) for c in range(P.CH_N)]


def guide_dx(x, p):
    """導片在 p＝(Y, Z) 處的側移：靠字模庫的一段順著槽道的斜度，字模才能直直滑出槽口（path.EXIT_LO）。"""
    c = (P.CH_N - 1) / 2
    c += (x - W.fall_x(c)) / (W.fall_x(c + 1) - W.fall_x(c))        # 導片所在的槽道號（小數）
    return W.ch_x(c, float((np.asarray(p) - W.C0) @ W.ES)) - W.fall_x(c)


def guide_mesh(x, a, b, n=36):
    """導片的板身；a、b 為後緣、前緣由上往下的 (Y, Z) 點列。"""
    def arc(w):
        s = np.concatenate([[0], np.cumsum(np.linalg.norm(np.diff(w, axis=0), axis=1))])
        return s / s[-1]
    ua, ub = arc(a), arc(b)
    u = np.unique(np.round(np.concatenate([ua, ub, np.linspace(0, 1, n)]), 7))      # 保留原來的折點，邊緣才不會切進底板
    even = lambda w, s: np.stack([np.interp(u, s, w[:, k]) for k in (0, 1)], 1)
    ring = []
    for p, q in zip(even(a, ua), even(b, ub)):
        d = x + guide_dx(x, (p + q) / 2)
        ring.append([(d - GT / 2, *p), (d + GT / 2, *p), (d + GT / 2, *q), (d - GT / 2, *q)])
    return g.loft(ring)


def guide_x():
    """28 片導片的中心 X：最左、最右各一片，中間 26 片放在最寬的槽間空隙，間距 < 3/4 吋（LMP p.79）。"""
    iv = spans()
    gap = [((iv[i][1] + iv[i + 1][0]) / 2, iv[i + 1][0] - iv[i][1]) for i in range(P.CH_N - 1)]
    a, b = iv[0][0] - .008 - GT / 2, iv[-1][1] + .008 + GT / 2
    n = N_GUIDE - 1
    pts = [(a, 9.0)] + gap + [(b, 9.0)]
    best = {0: (0.0, [0])}                  # 動態規劃：間距限制下讓最窄處餘隙最大，並略偏好等距
    for _ in range(n):
        new = {}
        for i, (c, path) in best.items():
            for j in range(i + 1, len(pts)):
                d = pts[j][0] - pts[i][0]
                if d >= .745:
                    break
                k = c + 1 / max(pts[j][1] - GT, 1e-3) ** 2 + 400 * (d - (b - a) / n) ** 2
                if j not in new or k < new[j][0]:
                    new[j] = (k, path + [j])
        best = new
    xs = [pts[i][0] for i in best[len(pts) - 1][1]]
    assert len(xs) == N_GUIDE and max(np.diff(xs)) < .75
    for x in xs:                            # 每一片都不進入任何槽道的字模範圍
        assert min(max(p - (x + GT / 2), (x - GT / 2) - q) for p, q in iv) >= .005
    return xs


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
    for x, z in ((XA - .75, zv - 1.6), (XA - .75, bline(XA - .75, .9)), (C2[0] - 7.3, zv - 2.1), (C1[0] + 1.3, bline(C1[0] + 1.3, 1.2)),
                 at(C2, -.75, -.55)):       # 貼面板的安裝凸座
        s.append(ycyl((x, z), yb - .05, FY[0], .27))
    latch = (XA - .93, C1[1] + 3.98)
    s.append(ycyl(latch, YL + .05, YB + .05, .11))              # 蓋鎖扣的短柱
    lowr = A.add("AS_EntrancePlateLower", g.union(*s), at=(xm, YB, zv), bevel=0)

    # 導片：下緣停在皮帶上方（字模倒平時頂端會往右掃）；以凸片穿過下板的槽，由上、下鎖桿串住
    xs = guide_x()
    tabs, rods = [], []
    r = .055
    for y in (P.MAG_LO[0] - .35, YL + .95):
        p, t, n = on_wall(lo, y)
        c = p + n * (PT + r + .002)
        rods.append(c)
        tabs.append([p - n * .05 - t * .09, p - n * .05 + t * .09, c + n * (r + .018) + t * .09, c + n * (r + .018) - t * .09])
    slot = []
    for x in xs:
        z = W.belt_z(min(x, W.BELT_END[0])) + 1.31
        if x > C2[0] - 2.9:
            z = max(z, C2[1] + R1 + P.BELT_T + .35)
        a, b = cut_wall(lo[1:], z, True), cut_wall(hi[1:], z, True)            # 上端：字模庫下緣之後 .25
        xt = [x + guide_dx(x, np.mean(p, 0)) for p in tabs]
        m = g.union(guide_mesh(x, offset(a, -.003), offset(b, .003)), *[g.ex("x", g.ccw(p), q - GT / 2, q + GT / 2) for p, q in zip(tabs, xt)])
        m = g.cut(m, *[g.hole((x - 1, *c), (x + 1, *c), r + .002, 16) for c in rods])
        A.add("AS_Guide", m, at=(x, *rods[1]), bevel=0)
        for p, q in zip(tabs, xt):
            pc = np.mean(p, 0)
            slot.append(g.ex("x", g.ccw([pc + (np.array(k) - pc) * 1.06 for k in p]), q - GT / 2 - .004, q + GT / 2 + .004))
    A.cut(lowr, *slot)
    A.cut(up, *slot)
    for c, nm, L in zip(rods, ("AS_GuideRodUpper", "AS_GuideRodLower"), (15.875, 15.375)):
        x0 = min((xs[0] + xs[-1] - L) / 2, xs[0] - .02)
        A.add(nm, g.cyl((x0, *c), (x0 + L, *c), r, 16, ch=.01), at=(x0, *c), parent=lowr)
        assert x0 + L > xs[-1] + .01 or L < 15.5

    # 鉸鏈條與入口蓋
    zh = P.ENT_BEND_Z - .50                 # LINE49 照片鉸鏈 Z 49.06
    yh = YL - .12                           # 鉸鏈條背面：在上方導槽線之前
    hb = A.add("AS_CoverHinge", g.box(X_LW[0], X_RW[1], YC - .06, yh, zh, zh + .34), at=(xm, YC, zh), parent=lowr, bevel=.02)
    far = g.box(X_LW[0] - 1, X_RW[1] + 1, YL - 2, yh, zh, zh + .8)
    A.cut(lowr, far, g.box(X_LW[0] - 1, X_RW[1] + 1, YL - 2, YC + .004, zh - 9, zh + 3))
    A.cut(up, far)
    zt = zh - .02
    zs = C2[1] - 1.44
    e0, e1 = bt(2.24, -.57), bt(12.30, -.57)
    o = g.fillet([(STAR[0] + .46, e0[1]), e0, e1, (e1[0] + .75, zs), (XB + .08, zs), (XB + .08, zt), (STAR[0] + .46, zt)],
                 [.1, .3, .3, .3, .3, .1, .1])
    cv = A.add("AS_EntranceCover", g.ex("y", o, YC - .09, YC), at=(xm, YC, zt), parent=hb, bevel=.015)
    hx = (XA + .5, xm, XB - 1.4)
    for x in hx:                            # 鉸鏈葉：包住鉸鏈條前緣
        A.fuse(cv, g.box(x - .35, x + .35, YC - .15, YC - .06, zh - .6, zh + .38))
    A.cut(hb, *[g.box(x - .37, x + .37, YC - .3, YC - .058, zh - .7, zh + .42) for x in hx])
    z0 = zh - 2.25
    A.cut(cv, g.box(xm - 7.02, xm + 7.02, YC - .05, YC + .1, z0, z0 + 1.02))
    A.add("AS_CoverBuffer", g.box(xm - 7, xm + 7, YC - .05, YC, z0 + .02, z0 + 1), at=(xm, YC, z0 + .5), bevel=0, idx=1)
    A.add("AS_CoverBuffer", g.box(xm - 7, xm + 7, YC, YC + .07, zt - .54, zt - .06), at=(xm, YC, zt - .3), bevel=0, idx=2)
    x, z = latch
    A.add("AS_CoverLatch", g.union(g.box(x - .22, x + .22, YC - .15, YC - .09, z - .7, z + .8),
                                   g.box(x - .12, x + .12, YC - .14, YL + .048, z - .12, z + .12)), at=(x, YC - .09, z), bevel=.01)
    A.cut(cv, g.box(x - .14, x + .14, YC - .2, YC + .1, z - .14, z + .14))
    return lowr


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

    # 張力輪、軸柱與托座：托座鎖在面板右緣
    x, z = C3
    s = [g.ex("y", g.hull_circles([(x, z, .34), (x + .95, z + .45, .30), (x + .95, z - .75, .30)], 24), FY[0] - .20, FY[0] - .002), ycyl(C3, YB + .10, FY[0] - .1, .30)]
    tb = A.add("AS_TensionBracket", g.union(*s), at=(x + .9, FY[0], z), parent="FR_FacePlate", bevel=.015)
    for dz in (.45, -.75):
        A.screw("AS_Screw", .25, .75, (x + .95, FY[0] - .20, z + dz), AY, "fil", through=[tb], into="FR_FacePlate", parent=tb)
    ts = A.add("AS_TensionStud", g.union(ycyl(C3, BY[0] - .10, BY[0] - .03, .34), ycyl(C3, BY[0] - .05, FY[0] - .03, .1875)), at=(x, YL, z), parent=tb, bevel=0)
    A.cut(tb, yhole(C3, YL, FY[0] - .028, .189))
    w = g.cut(g.union(ycyl(C3, BY[0], BY[1], rt), ycyl(C3, BY[0] - .025, YB + .08, .32)), yhole(C3, YL - 1, YL + 1, .1895),
              *[g.ring([(a, .36), (a, rt - .12), (b, rt - .12), (b, .36)], (x, YL, z), AY, 64) for a, b in ((-.6, -.10), (.10, .6))])
    tp = A.add("AS_TensionPulley", w, at=(x, YL, z), parent=ts, bevel=0)
    vt = 6 * P.BELT_RPM * (R1 + P.BELT_T / 2) / (rt + P.BELT_T / 2)
    A.drive(tp, "ry", "drive", lambda t: vt * t, ONE, extend=True)
    A.turn(tp, AY)

    # 支撐板：角鋼形，托住上帶，鎖在入口下板的斜邊（C51 p.202、205）
    L = 14 + 15 / 64
    a = (P.BELT_C - L) / 2
    q = [bt(a, -.215), bt(a + L, -.215), bt(a + L, -.110), bt(a, -.110)]
    f = [bt(a + .3, -.50), bt(a + L - .8, -.50), bt(a + L - .5, -.12), bt(a, -.12)]
    pl = g.union(g.ex("y", q, YL - .24, YB - .002), g.ex("y", f, YB - .092, YB - .002))
    A.add("AS_BeltPlate", pl, at=(bt(a, 0)[0], YB, bt(a, 0)[1]), parent=lowr, bevel=.008)

    y0, y1 = BY
    it = A.add("AS_IdlerPulley", spoke_wheel(C2, R1, y0, y1, .46, .252, (y0 - .02, y1 + .02)), at=(C2[0], YL, C2[1]), bevel=.008)
    A.drive(it, "ry", "drive", lambda s: -6 * P.BELT_RPM * s, ONE, extend=True)
    A.turn(it, AY)
    # 軸柱：前端帽、輪軸段、壓在下板前面的肩、穿過調整槽的 3/8 螺紋段與螺帽（LMP Fig. 3-5）
    ya = y0 - .125
    sh = YB - ya
    prof = [(0, .36), (.09, .36), (.0901, .25), (sh - .10, .25), (sh - .0999, .33), (sh - .002, .33), (sh - .0019, .1875), (sh + .56, .1875)]
    st = g.union(g.turned((C2[0], ya, C2[1]), AY, prof, 32), g.nut_ring((C2[0], YB + .282, C2[1]), AY, .1875, .22, .28))
    A.add("AS_IdlerStud", st, at=(C2[0], YB, C2[1]), parent=lowr, bevel=0)
    u = BU * .55                            # 張力調整槽，與皮帶直線平行
    A.cut(lowr, g.ex("y", g.hull_circles([(C2[0] - u[0], C2[1] - u[1], .192), (C2[0] + u[0], C2[1] + u[1], .192)], 24), YL, YL + 1))
    A.cut("FR_FacePlate", yhole(C2, FY[0] - .1, FY[1] + .2, .42))


# ── 3 組字座、傳動齒輪、星輪 ─────────────────────────────────────
TG = P.AS_GEARS
RG = [t / P.AS_GEAR_DP / 2 for t in TG]
YD = P.BELT_ASM_Y                           # 圓皮帶、固定輪的平面
YE = YD - .32                               # 空轉輪的平面（在固定輪前方）
YG = (YD - .67, YD - .51)                   # 齒輪平面：緊接面板背面，在兩輪前方
BS = at(C1, 2.10, 1.57)                     # 撥叉桿軸：LINE49 照片白色圓鈕（MOP 照片換算相同）


def idler_c():
    """中間齒輪中心：與皮帶輪齒輪、星輪小齒輪同時嚙合的上方交點。"""
    a, b = np.array(STAR), np.array(C1)
    ra, rb = RG[1] + RG[2], RG[0] + RG[1]
    d = np.linalg.norm(b - a)
    x = (ra ** 2 - rb ** 2 + d ** 2) / (2 * d)
    if ra <= abs(x):
        raise ValueError(f"星輪與皮帶輪軸相距 {d:.3f}，超過三個齒輪能連接的 {ra + rb:.3f} 吋")
    e = (b - a) / d
    return tuple(map(float, a + e * x + np.array([-e[1], e[0]]) * math.sqrt(ra ** 2 - x ** 2)))


CI = idler_c()


def spur(c, T, rot, y, bore, hub=None):
    m = g.ex("y", [(c[0] + x, c[1] + z) for x, z in g.gear_profile(T, P.AS_GEAR_DP, backlash=.006, rot=rot * D)], *y)
    if hub:
        m = g.union(m, ycyl(c, *hub))
    return g.cut(m, yhole(c, y[0] - 1, y[1] + 2, bore))


def star_mesh():
    """四臂星輪。臂尖在第 k·90 度、半徑 .499；臂往前彎成勺形：字模站定時，前一支臂（207 度）要從右下角下方繞過。"""
    pts = []
    for k in range(P.STAR_ARMS):
        for r, a in ((.20, -28), (.29, -8), (.36, 0), (.398, 4.6), (P.STAR[2] - .001, 0), (.42, 10), (.33, 20), (.22, 38)):
            pts.append(pol(r, 90 * k + a, STAR))
    m = g.union(g.ex("y", pts, YL - .27, YL + .27), ycyl(STAR, YL + .2, YL + .58, .20))
    s = .102
    return g.cut(m, g.box(STAR[0] - s, STAR[0] + s, YL + .28, YL + .7, STAR[1] - s, STAR[1] + s), yhole(STAR, YL - 1, YL + 1, .058))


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
    o = [at(STAR, -.30, -1.25), at(C1, 1.6, -2.57), at(C1, 1.9, .58), at(BS, .55, -.54), at(BS, .55, .46), at(BS, -.1, .66),
         (xr, bline(xr, -.60)), (STAR[0] + .58, bline(STAR[0] + .58, -.60)), at(STAR, .28, .38), at(STAR, -.30, .38)]
    s = [g.ex("y", g.fillet(o, [.15, .3, .3, .2, .3, .2, .3, .1, .1, .05]), YB, FY[0]),
         ycyl(STAR, FY[0] - .05, YG[0] - .14, .275),        # 星輪軸承筒，穿過面板
         ycyl(CI, FY[0] - .05, YG[1] + .02, .1875),        # 中間齒輪的軸柱（D-3024，壓入組字座，視為一體）
         ycyl(BS, FY[0] - .05, FY[0] + .25, .30)]
    blk = A.add("AS_Block", s[0], at=(STAR[0], FY[0], STAR[1]), bevel=.015)
    A.fuse(blk, *s[1:])
    A.cut(blk, yhole(STAR, YL, YG[0], .172), yhole(STAR, YL, YL + .60, .215), yhole(C1, YL, FY[1], .252), yhole(BS, YL, FY[1], .190))
    a, b = FY[0] - .4, FY[1] + .3
    A.cut("FR_FacePlate", yhole(STAR, a, b, .29), yhole(STAR, YG[0] - .13, b, .44),yhole(CI, a, b, .20), yhole(C1, a, b, .27), yhole(BS, a, FY[0] + .3, .32), yhole(BS, a, b, .20))
    # 立柱：軸孔與傳動件的凹口（側壁上半段讓開齒輪、皮帶輪；圓皮帶下段穿過右側壁）
    a, b = FY[1] - .3, FY[1] + 1.2
    f, k = tangent()
    xw = P.ASM_SHAFT[0] - 1.75
    zl = np.interp(xw, [pol(P.ASM_PULLEY_D[1] / 2, f + 270 - k, C1)[0], pol(P.ASM_PULLEY_D[0] / 2, f + 270 - k, P.ASM_SHAFT)[0]],
                   [pol(P.ASM_PULLEY_D[1] / 2, f + 270 - k, C1)[1], pol(P.ASM_PULLEY_D[0] / 2, f + 270 - k, P.ASM_SHAFT)[1]])
    A.cut("FR_Column", yhole(C1, a, b, .252), yhole(CI, a, b, .20), yhole(BS, a, b, .20),
          g.box(C1[0] - 2.7, C1[0] + 2.0, YG[0] - .08, YD + .32, C1[1] - 1.97, C1[1] + 1.8),
          g.box(xw - 3.0, xw + 1.5, YD - .3, YD + .3, zl - .45, zl + .5))

    # 皮帶輪軸：前端皮帶輪，後端固定輪、空轉輪；齒輪在固定輪前方（LMP Fig. 1-5）
    sh = A.add("AS_PulleyShaft", ycyl(C1, YL - .32, YD + .22, .25, ch=.02), at=(C1[0], YL, C1[1]), bevel=0)
    A.drive(sh, "ry", "drive", lambda t: -6 * P.BELT_RPM * t, ONE, extend=True)
    A.turn(sh, AY)
    A.add("AS_BeltPulley", spoke_wheel(C1, R1, *BY, .42, .252, (BY[0] - .05, YB - .012)), at=(C1[0], YL, C1[1]), bevel=.008)
    f1 = ang(C1, CI)
    A.add("AS_PulleyGear", spur(C1, TG[0], f1, YG, .252, (YG[1] - .02, YG[1] + .025, .42)), at=(C1[0], YG[0], C1[1]), bevel=0)
    A.add("AS_TightPulley", grooved(YD, .252, .42), at=(C1[0], YD, C1[1]), bevel=0)
    A.add("AS_LoosePulley", grooved(YE, .255, .42), at=(C1[0], YE, C1[1]), parent=blk, bevel=0)

    T = TG[1]
    ri = f1 + 180 + 180 / T
    it = A.add("AS_IntermediateGear", spur(CI, T, ri, YG, .190), at=(CI[0], YG[0], CI[1]), bevel=0)
    A.drive(it, "ry", "drive", lambda t: 6 * P.STAR_RPM * t, ONE, extend=True)
    A.turn(it, AY)
    f2 = ang(CI, STAR)
    dl = (f2 - ri) % (360 / T)
    # 星輪軸總成：小齒輪由彈簧壓在摩擦片上，摩擦片鎖在軸上（LMP Fig. 1-5 的 3、5、6、7）
    # 小齒輪永遠隨齒輪轉；間隔楔落下擋住星輪臂時，摩擦片打滑，星輪軸落後一格（path.star_slip）
    x, z = STAR
    y0 = YL + .42
    y1 = y0 + 2.440
    c0 = YG[1] + .50
    sm = [ycyl(STAR, YL + .59, y1, .170), g.box(x - .10, x + .10, y0, YL + .62, z - .10, z + .10), ycyl(STAR, c0, c0 + .09, .30)]
    ss = A.add("AS_StarShaft", g.union(*sm), at=(x, YL, z), bevel=0)
    A.drive(ss, "ry", "drive", lambda t: -6 * P.STAR_RPM * t, ONE, extend=True)
    A.drive(ss, "ry", "kbd", lambda t: -W.star_slip(t), W.star_knots())
    A.turn(ss, AY)
    A.add("AS_StarWheel", star_mesh(), at=(x, YL, z), bevel=0)
    pn = A.add("AS_StarPinion", spur(STAR, TG[2], f2 + 180 + dl + 180 / TG[2], (YG[0], YG[1] - .003), .173), at=(x, YG[0], z), parent=blk, bevel=0)
    A.drive(pn, "ry", "drive", lambda t: -6 * P.STAR_RPM * t, ONE, extend=True)
    A.turn(pn, AY)
    A.add("AS_FrictionDisk", g.cut(ycyl(STAR, YG[0] - .11, YG[0] - .003, .40, ch=.01), yhole(STAR, YG[0] - 1, y1, .1705)), at=(x, YG[0], z), bevel=0)
    A.spring("AS_FrictionSpring", ss, (x, c0 - .002, z), "AS_StarPinion", (x, YG[1] + .002, z), .50, .10, 1, {}, ends="closed")
    A.gear("AS_PulleyGear", "AS_IntermediateGear", TG[0], TG[1], RG[0], RG[1], AY, AY)
    A.gear("AS_IntermediateGear", "AS_StarPinion", TG[1], TG[2], RG[1], RG[2], AY, AY)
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
    r1, r2 = P.ASM_PULLEY_D[1] / 2, P.ASM_PULLEY_D[0] / 2
    c2 = P.ASM_SHAFT
    a0, a1 = f + 90 + k, f + 270 - k
    pts = [pol(r1, a, C1) for a in np.linspace(a0, a1, 40)] + [pol(r2, a, c2) for a in np.linspace(a1, a0 + 360, 48)]
    A.add("AS_DriveBelt", g.sweep([(x, YD, z) for x, z in pts], g.circle(0, 0, .122, 12), ref=(0, 1, 0), closed=True),
          at=(C1[0], YD, C1[1] + r1), parent=blk, bevel=0)
    x, z = BS
    p, q = pol(r1, a0, C1), pol(r2, a0, c2)
    zb = float(np.interp(x, [p[0], q[0]], [p[1], q[1]]))
    s = [ycyl(BS, YL - .75, YD - .16, .1875), ycyl(BS, YL - .95, YL - .70, .50, ch=.05), g.box(x - .15, x + .15, YD - .26, YD - .16, z - .1, zb),
         g.box(x - .22, x + .22, YD - .26, YD + .26, zb - .48, zb - .15),
         g.box(x - .22, x + .22, YD - .26, YD - .15, zb - .48, zb + .22), g.box(x - .22, x + .22, YD + .15, YD + .26, zb - .48, zb + .22)]
    A.add("AS_BeltShifter", g.union(*s), at=(x, FY[0], z), parent=blk, bevel=.01, handle=1)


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
    A.add("AS_ChuteRailFront", g.ex("y", o, *fr), at=(sp[0], fr[1], sp[1]), parent=blk, bevel=0)
    A.screw("AS_Screw", .19, .60, (sp[0], fr[0], sp[1]), AY, "flat", through=["AS_ChuteRailFront"], into=b)
    # 彈簧片：貼在軌面上，字模實際滑過的面
    up, dn = lane(.004, .45, za - .04), lane(.024, .45, za - .04)
    for i, (y, p) in enumerate(((fr, "AS_ChuteRailFront"), (bk, "AS_ChuteRailBack"))):
        A.add("AS_ChuteRailSpring", g.ex("y", g.ccw(up + dn[::-1]), y[0] + .002, y[1] - .002), at=(up[2][0], sum(y) / 2, up[2][1]),
              parent=p, bevel=0, idx=i + 1)

    # 彈片：沿字模掃過範圍的上緣，端部停在間隔楔落道右側（X > 站定位置）
    xs = np.linspace(W.STAND_X + .055, XA - .35, 15)
    zf = np.maximum(flight_top(xs), np.maximum(flight_top(xs - .04), flight_top(xs + .04))) + .02
    zf = np.maximum.accumulate(zf)
    zm = zf[-1] + 1.15
    f = [*zip(xs, zf), (xs[-1], zm)]
    n = np.gradient(np.array(f), axis=0)
    n /= np.linalg.norm(n, axis=1, keepdims=True)
    q = np.array(f) + np.stack([-n[:, 1], n[:, 0]], 1) * .025
    x0 = xs[-1]
    m = [g.ex("y", g.ccw([*f, *map(tuple, q[::-1])]), YL - .34, YL + .34),
         g.box(x0 - .42, x0 - .003, YL - .34, YB, zm - .08, zm - .005), g.box(x0 - .42, x0 - .003, YB - .07, YB, zm - .08, zm + .65)]
    A.add("AS_ChuteFinger", g.union(*m), at=(x0 - .2, YB, zm + .3), parent=lowr, bevel=0)
    A.screw("AS_Screw", .19, .25, (x0 - .22, YB - .07, zm + .35), AY, "fil", through=["AS_ChuteFinger"], into=lowr)

    # 擋止彈片：尖端伸進後耳的路徑 1/32，防止字模彈回滑槽；字模經過時被推開
    px, zc = STAR[0] + .58, STAR[1] + .485
    piv = (px, YB + .055)
    ye = YL + P.MAT_EARS / 2 - 1 / 32
    ps = [piv, (px - .60, YB + .035), (W.STAND_X + .105, ye + .012), (W.STAND_X + .035, ye + .011)]
    it = A.add("AS_CatchSpring", g.ex("z", g.thick(ps, .022), zc - .055, zc + .055), at=(*piv, zc), parent=blk, bevel=0)
    fn, ts = swing(.016, .002)
    A.drive(it, "rz", "kbd", lambda t: -4.2 * fn(t), ts)
    A.turn(it, (0, 0, 1))
    w = g.box(STAR[0] - .42, px + .06, YL + .28, YB + .115, zc - .095, zc + .095)
    A.cut(blk, w)
    A.cut(b, w)
    A.cut("AS_ChuteRailSpring_002", w)

    # 蓋板（C51 p.230 D-5963；LINE49 下面板）：右緣、下緣折邊靠在面板上
    x1, z0 = XB - 1.95, C1[1] - 2.94        # 右緣讓開字模庫升降曲柄座（照片上到 X 26.9）
    e0, e1 = bt(3.0, -2.55), bt(11.0, -2.5)           # 上緣停在張力輪托座下方
    o = [(C1[0] + 1.2, z0), (x1, z0), (x1, e1[1]), e1, e0, (e0[0], e0[1] - .5), at(C1, 1.2, -.7)]
    c = g.union(g.ex("y", g.fillet(o, [.2, .3, .3, .3, .3, .2, .2]), YB - .065, YB - .003), g.box(x1 - .08, x1, YB - .06, FY[0], z0 + .4, e1[1] - .4),
                g.box(C1[0] + 3.1, x1 - .4, YB - .06, FY[0], z0 + .01, z0 + .09))
    A.add("AS_AssemblerCover", c, at=(C1[0] + 7, YB, C1[1] + 2), parent=blk, bevel=.01)


# ── 6 組字升降架 ─────────────────────────────────────────────────
ZA = P.Z_ASM                                # 組字位置的字模底面
EX0, EX1 = P.ELEV_X
LIPX = P.X_LINE_ASM - .02                   # 右端這之後沒有唇：字模與耳由上方落進來
WALL, LIP, BEAR = P.MAT_EARS / 2 + .004, P.MAT_BODY / 2 + .013, P.BAND_EARS / 2 + .007     # 下耳槽壁、唇面（長楔寬 .575）、間隔楔耳壁
TOP = P.BAND_SLEEVE - P.BAND_EAR_H - .004   # 間隔楔耳坐的高度
COLX = (EX0 + .15, EX0 + 2.65)              # 往下伸的柱身
BASE = (-6.30, -5.50)                       # 柱底連接塊（相對 ZA）
LINKP = (YL, ZA - 5.95)                     # 升降架底部的連桿銷 (Y, Z)
GIB = EX0 + .26                             # 左導條中心 X
GIBR = EX1 - .50


def sec(pts, s, a, b):
    """升降架截面：pts 為 (|y|, z)，s＝+1 後、−1 前；沿 X 由 a 拉到 b。"""
    return g.ex("x", g.ccw([(YL + s * y, ZA + z) for y, z in pts]), a, b)


def ebox(x0, x1, y0, y1, z0, z1):
    """相對 (YL, ZA) 的方塊。"""
    return g.box(x0, x1, YL + y0, YL + y1, ZA + z0, ZA + z1)


def dovetail(xc, d, z0, z1):
    """導條的鳩尾斷面：窄邊貼面板、寬邊朝前。d 為四周間隙。"""
    y0, y1 = YL + .535 - d, FY[0] - .003 + (0 if d == 0 else .1)
    return g.ex("z", g.ccw([(xc - .20 - d, y0), (xc + .20 + d, y0), (xc + .13 + d, y1), (xc - .13 - d, y1)]), z0, z1)


def elevator(A):
    yo = .735                               # 後板背面（面板前面在 .80）
    xm = (EX0 + EX1) / 2
    low = [(LIP, -.002), (WALL, -.002), (WALL, P.MAT_LEAR + .004), (LIP, P.MAT_LEAR + .004)]
    right = g.box(LIPX, EX1 + 1, YL - WALL, YL + WALL, ZA - .002, ZA + 2)
    # 後板：下軌、下耳槽、唇、上耳區（由後上軌補足）
    b = [sec([(LIP, -2.2), *low, (LIP, .885), (.531, .885), (.531, 1.30), (yo, 1.30), (yo, -2.2)], 1, EX0, EX1),
         ebox(*COLX, LIP, yo, BASE[0], -2.1)]
    bk = A.add("AS_ElevBack", g.union(*b), at=(xm, YL + LIP, ZA), parent=None, bevel=0)
    A.drive(bk, "z", "kbd", W.elev_slide, W.kbd_marks())
    A.cut(bk, sec([(LIP, .885), (.531, .885), (.531, 1.6), (LIP, 1.6)], 1, EX0 - .1, EX1 + .1),       # 後上軌的座：別人加的凸座也不可進來
          right, dovetail(GIB, .004, ZA - 8, ZA + 3), dovetail(GIBR, .004, ZA - 8, ZA + 3),
          ebox(EX0 + .50, EX0 + 1.85, .56, 1, -1.2, .88), ebox(EX0 + .50, EX0 + 1.85, .531, 1, .87, 2))     # 鎖扣的空間
    A.add("AS_RailBack", sec([(WALL, .888), (WALL, TOP), (BEAR, TOP), (BEAR, 1.30), (.528, 1.30), (.528, .888)], 1, EX0, EX1),
          at=(xm, YL + .55, ZA + 1), parent=bk, bevel=0)
    # 前板：低矮，露出字模的字；中段以下由柱身與後板相連
    f = [sec([(LIP, -.90), *low, (LIP, .185), (.50, .185), (.50, -.90)], -1, EX0, EX1), ebox(EX0, EX0 + 3.7, -.50, -LIP, -2.15, -.85),
         ebox(*COLX, -.50, -LIP, BASE[0], -2.1), ebox(COLX[0], EX0 + 3.85, -.50, LIP - .001, *BASE)]
    fr = A.add("AS_ElevFront", g.union(*f), at=(xm, YL - LIP, ZA), parent=bk, bevel=0)
    A.cut(fr, right, ebox(EX1 - .12, EX1 + .1, -.6, -.452, -1, .3))       # 升起時從間隔楔滑槽旁通過
    for x in (COLX[0] + .4, COLX[1] - .4):
        A.screw("AS_Screw", .25, 1.0, (x, YL - .50, ZA - 5.9), AY, "fil", through=[fr], into=bk)
    # 右端的緩衝塊：下軌的末段，字模落下時先碰到它
    for it, s, nm in ((fr, -1, "AS_BufferFront"), (bk, 1, "AS_BufferBack")):
        q = sorted((s * (LIP + .001), s * (WALL - .001)))
        A.add(nm, ebox(EX1 - .25, EX1, *q, -.102, -.002), at=(EX1, YL + s * .33, ZA), parent=it, bevel=0)
        q = sorted((s * (LIP - .1), s * WALL))
        A.cut(it, ebox(EX1 - .252, EX1 + .1, *q, -.103, .05))
    # duplex rail：退出位置，移入時托住字模的下耳（LMP Fig. 1-8）
    xs = EX1 - .95
    for nm, a, c, xl in (("AS_RailLong", EX0 + .02, xs - .03, EX0 + 1.55), ("AS_RailShort", xs, EX1 - .15, xs + .06)):
        m = g.union(ebox(a, c, -.475, -WALL - .003, .188, .222), ebox(xl - .05, xl + .10, -.57, -.45, .188, .222))
        A.add(nm, m, at=(a, YL - .43, ZA + .2), parent=fr, bevel=0)
        lv = g.union(ebox(xl - .08, xl + .08, -.565, -.503, -.60, .185), ebox(xl - 1.0, xl + .08, -.565, -.503, -.60, -.42),
                     g.cyl((xl - .55, YL - .63, ZA - .51), (xl - .55, YL - .503, ZA - .51), .07))
        A.add("AS_RailLever", lv, at=(xl, YL - .503, ZA - .5), parent=fr, bevel=.004)
    # 閘門：繞下緣鉸桿往前翻開
    yr, zr = -.67, .05
    A.add("AS_ElevGateRod", g.cyl((EX0 + .04, YL + yr, ZA + zr), (EX1 - .06, YL + yr, ZA + zr), .075, 20), at=(xm, YL + yr, ZA + zr), parent=fr)
    s = [sec([(WALL + .007, .232), (WALL + .007, TOP), (BEAR + .003, TOP), (BEAR + .003, 1.314), (.56, 1.314), (.56, .232)], -1, EX0 + .03, EX1 - .12)]
    lug, knu = [], []
    for a, c in ((EX0 + .06, EX0 + .55), (EX0 + 2.1, EX0 + 2.7), (EX1 - .60, EX1 - .13)):       # 閘門的鉸鏈環
        s += [ebox(a, c, -.70, -.60, .02, .34), ebox(a, c, -.70, -.50, .24, .34),
              g.cyl((a, YL + yr, ZA + zr), (c, YL + yr, ZA + zr), .125, 24)]
    for a in (EX0 + .57, EX0 + 2.72, EX1 - .785):                      # 前板承接鉸桿的耳座
        lug.append(ebox(a, a + .17, yr - .12, -.49, -.09, .17))
        knu.append(g.hole((a - .1, YL + yr, ZA + zr), (a + .3, YL + yr, ZA + zr), .077))
    gt = A.add("AS_ElevGate", g.union(*s), at=(xm, YL + yr, ZA + zr), parent=fr, bevel=0)
    A.cut(gt, g.hole((EX0 - 1, YL + yr, ZA + zr), (EX1 + 1, YL + yr, ZA + zr), .078))
    A.fuse(fr, *lug)
    A.cut(fr, *knu)
    # 片簧：鎖在前板，上端把閘門往後壓
    x = EX0 + 3.35
    p = [(YL - .515, ZA - .30), (YL - .515, ZA - .20), (YL - .80, ZA - .12), (YL - .80, ZA + .24), (YL - .574, ZA + .62)]
    A.add("AS_ElevGateSpring", g.ex("x", g.thick(p, .022), x - .15, x + .15), at=(x, YL - .5, ZA - .2), parent=fr, bevel=0)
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
    A.cut("AS_RailBack", g.hole((*piv, ZA + .938), (*piv, ZA + 1.167), .023, 16))
    # 導條：鳩尾形，鎖在面板前面
    zt = P.Z_DEL + 1.65
    for nm, xc, z0, z1 in (("AS_GibL", GIB, zt - 9.1, zt), ("AS_GibR", GIBR, ZA - 2.75, ZA + 3.0)):
        it = A.add(nm, dovetail(xc, 0, z0, z1), at=(xc, FY[0], z0), parent="FR_FacePlate", bevel=0)
        for z in (z0 + .5, z1 - .4):
            A.screw("AS_Screw", .19, .60, (xc, YL + .535, z), AY, "flat", through=[it], into="FR_FacePlate", parent=it, seat=.03)
    return bk


# ── 7 組字滑座 ───────────────────────────────────────────────────
def slide(A):
    x0 = P.X_LINE_ASM - .004                # 手指右面（起點）
    bx0, bx1 = STAR[0] + 2.02, STAR[0] + 13.8
    y0, y1, z0, z1 = -1.25, -.85, -1.15, -.35                # 滑桿斷面（相對 YL、ZA）
    br = g.union(ebox(bx0, bx1, -.78, -.62, -2.2, -.30), *[ebox(x, x + .8, -.78, FY[0] - YL, -2.9, -1.9) for x in (bx0 + 3.6, bx1 - 1.6)],
                 ebox(bx1 - .8, bx1 + 1.2, -.78, -.62, -1.4, 1.0))
    bk = A.add("AS_SlideBracket", br, at=(bx0 + 5, FY[0], ZA - 2.4), parent="FR_FacePlate", bevel=.02)
    c = sec([(-y0, z0), (-y0, z1), (-y1, z1), (-y1, z1 - .06), (-y0 - .06, z1 - .06), (-y0 - .06, z0 + .06), (-y1, z0 + .06), (-y1, z0)],
            -1, x0 - .25, x0 + 12.6)
    sl = A.add("AS_Slide", c, at=(x0, YL + y1, ZA + z0), parent=bk, bevel=0)
    ts = sorted({*W.kbd_marks(), *(t for a in demo.schedule()["arrive"] for t in np.linspace(a, a + .03, 61))})      # 星輪推入只有 .02 秒，取樣要密
    A.drive(sl, "x", "kbd", lambda t: W.asm_slide(t) - P.X_LINE_ASM, ts)
    fg = g.union(ebox(x0 - .25, x0, y1 - .10, .20, z0 - .05, z0 + .15), ebox(x0 - .25, x0, -.27, .27, z0 - .05, .55),
                 ebox(x0 - .25, x0, y1 - .10, y1 + .02, z0 - .05, z0 + .30))
    A.add("AS_SlideFinger", g.cut(fg, ebox(x0 - .3, x0 + .1, y0 - .1, y1 + .003, z0 - .003, z1)), at=(x0, YL, ZA), parent=sl, bevel=0)
    # 刻度齒條：每格 6 點
    xs, pt = x0 + 1.0, 6 * P.POINT
    n = 60
    pts = [(xs, ZA - .55), (xs, ZA - .80)]
    for k in range(n):
        a = xs + k * pt
        pts += [(a + pt * .5, ZA - .80), (a + pt * .55, ZA - .845), (a + pt * .95, ZA - .845), (a + pt, ZA - .80)]
    pts.append((xs + n * pt, ZA - .55))
    A.add("AS_SlideScale", g.ex("y", pts, YL + y0 - .032, YL + y0 - .001), at=(xs, YL + y0, ZA - .7), parent=sl, bevel=0)
    xc = xs + P.MEASURE
    A.add("AS_SlideClamp", g.union(ebox(xc, xc + 1.2, y0 - .20, y0 - .035, z0 + .02, z1 + .10), ebox(xc, xc + 1.2, y0 - .20, y0 + .12, z1 + .003, z1 + .10)),
          at=(xc, YL + y0, ZA + z1), parent=sl, bevel=.01)
    # 滾輪：在 C 形斷面內，軸裝在托架上
    for x in (bx0 + 1.2, bx1 - 4.0):
        p = (x, ZA - .70)
        rl = A.add("AS_SlideRoll", g.union(ycyl(p, YL - 1.17, YL - .90, .285, ch=.01), ycyl(p, YL - .92, YL - .70, .09)), at=(p[0], YL - 1, p[1]), parent=bk, bevel=0)
        A.drive(rl, "ry", "kbd", lambda t: math.degrees((W.asm_slide(t) - P.X_LINE_ASM) / .285), W.kbd_marks())
        A.turn(rl, AY)
        A.cut(bk, yhole(p, YL - 1, YL - .5, .092))
    # 煞車：上、下兩塊纖維夾住滑桿上緣
    a = bx0 + 2.2
    bd = g.union(ebox(a, a + 1.5, y0 + .05, -.783, z1 + .105, z1 + .25), ebox(a, a + 1.5, -.845, -.783, -.65, z1 + .25), ebox(a, a + 1.5, y0 + .10, -.80, -.65, -.555))
    bb = A.add("AS_Brake", bd, at=(a, YL - .78, ZA - .3), parent=bk, bevel=0)
    A.add("AS_BrakeBlock", ebox(a + .1, a + 1.4, y0 + .06, -.86, z1 + .003, z1 + .103), at=(a + .7, YL - 1, ZA + z1), parent=bb, bevel=0)
    A.add("AS_BrakeBlock", ebox(a + .1, a + 1.4, y0 + .11, -.86, -.553, z1 - .063), at=(a + .7, YL - 1, ZA + z1), parent=bb, bevel=0)
    A.add("AS_BrakeLever", g.union(ebox(a + .3, a + 6.3, -.95, -.80, -1.50, -1.25), g.cyl((a + 3.2, YL - .96, ZA - 1.375), (a + 3.2, YL - .70, ZA - 1.375), .09)),
          at=(a + 3.2, YL - .78, ZA - 1.375), parent=bk, bevel=.02)
    A.cut(bk, yhole((a + 3.2, ZA - 1.375), YL - 1, YL - .5, .092))
    # 回位發條鼓：半徑 1，轉角＝滑座行程／半徑
    c = (bx1 + .45, ZA + .60)
    dr = A.add("AS_ReturnDrum", g.union(ycyl(c, YL - .55, YL + .10, 1.0, ch=.03), ycyl(c, YL - .70, YL - .50, .15)), at=(c[0], YL, c[1]), parent=bk, bevel=0)
    A.drive(dr, "ry", "kbd", lambda t: math.degrees(W.asm_slide(t) - P.X_LINE_ASM), W.kbd_marks())
    A.turn(dr, AY)
    A.cut(bk, yhole(c, YL - 1, YL - .5, .152))


# ── 8 手柄組（C51 p.250–251；軸位見約定表 25b，屬鍵盤群） ─────────
HA = (-26.35, 24.55)                        # 軸心 (Y, Z)
HX = (9.30, 29.30)
LINKL = 6.0                                 # 連桿孔距


def lever_geo():
    """槓桿臂長與正常位置角度：行程中點時臂水平、連桿近乎垂直。"""
    y, z = LINKP
    zm = z + (P.Z_DEL - P.Z_ASM) / 2 - LINKL
    r = math.hypot(y - HA[0], zm - HA[1])
    return r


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
    b0, b1 = (HX[0] + .45, HX[0] + 1.20), (HX[1] - 3.2, HX[1] - 2.45)          # 兩個軸承座
    A.add("AS_ElevShaftSleeve", xc(b0[1] + .05, b1[0] - .05, *HA, .30, bore=.2215), at=(b0[1] + .05, *HA), parent=sh, bevel=0)
    for a, b in (b0, b1):
        A.fuse("KB_Body", g.union(g.ex("x", g.hull_circles([(*HA, .42), (HA[0] + .55, HA[1], .50)]), a, b)))
        A.cut("KB_Body", g.hole((a - .5, *HA), (b + .5, *HA), .2225))
    # 左端槓桿 → 連桿 → 升降架底銷
    lx = (HX[0] - .15, HX[0] + .08)
    q = (HA[0] + r * math.cos(a0 * D), HA[1] + r * math.sin(a0 * D))
    m = g.ex("x", g.hull_circles([(*HA, .42), (*q, .26)]), *lx)
    m = g.union(m, xc(lx[1] - .05, lx[1] + .30, *q, .125))
    lv = A.add("AS_ElevLever", g.cut(m, g.hole((lx[0] - 1, *HA), (lx[1] + 1, *HA), .2205)), at=(lx[0], *q), parent=sh, bevel=0)
    kx = (lx[1] + .03, lx[1] + .23)
    m = g.ex("x", g.hull_circles([(*q, .22), (*LINKP, .22)]), *kx)
    lk = A.add("AS_ElevLink", g.cut(m, *[g.hole((kx[0] - 1, *p), (kx[1] + 1, *p), .127) for p in (q, LINKP)]), at=(kx[0], *q), parent=lv, bevel=0)
    A.fuse("AS_ElevFront", xc(EX0 + 3.3, kx[1] + .03, *LINKP, .125))
    A.aim(lk, bk, (kx[0], *LINKP), {"kbd": ts})
    # 右端手柄與平衡彈簧
    hx = HX[1] - 1.1
    p1 = (HA[0] - 5.7, HA[1] - 2.4)
    e = (HA[0], HA[1] - 1.4)
    th = (handle_angle(P.Z_DEL - P.Z_ASM, r) - a0) / 2 * D
    pt = (-math.sin(th), -math.cos(th))     # 掛鉤銷預傾半個擺角，行程中點時直立
    m = g.union(g.ex("x", g.hull_circles([(*HA, .42), (*p1, .22)]), hx - .16, hx + .16),
                g.turned((hx, *(np.array(HA) + (np.array(p1) - HA) * .62)), (0, *(np.array(p1) - HA)), [(0, .24), (.3, .33), (2.2, .38), (2.6, .30), (2.75, .12)]),
                g.ex("x", g.hull_circles([(*HA, .40), (*e, .17)]), hx - .16, hx + .16), xc(hx - .55, hx, e[0] + pt[0] * .52, e[1] + pt[1] * .52, .07),
                g.ex("x", g.hull_circles([(*e, .17), (e[0] + pt[0] * .52, e[1] + pt[1] * .52, .12)]), hx - .16, hx + .16),
                g.cyl((hx - .48, e[0] + pt[0] * .54, e[1] + pt[1] * .54), (hx - .48, e[0] - pt[0] * .14, e[1] - pt[1] * .14), .028))      # 直立短銷掛彈簧鉤
    hd = A.add("AS_ElevHandle", g.cut(m, g.hole((hx - 1, *HA), (hx + 1, *HA), .2205)), at=(hx, *HA), parent=sh, bevel=0, handle=1)
    sx = hx - .48
    pb = (sx, HA[0] + 5.35, HA[1] - 1.4)
    A.fuse("KB_Body", g.union(xc(sx - .9, sx + .07, pb[1], pb[2] - .52, .07), g.cyl((sx, pb[1], pb[2] - .54), (sx, pb[1], pb[2] + .14), .028),
                              g.box(sx - .9, sx - .4, pb[1] - .2, pb[1] + .3, pb[2] - .65, pb[2] + .6)))
    fix = "KB_Body" if "KB_Body" in A.items else "FR_FacePlate"           # 鍵盤還沒建立時，先掛在同樣固定的面板
    hk = .028 + .037 + .005                 # 鉤的鋼絲中心在銷的外側
    A.spring("AS_ElevSpring", hd, (sx, e[0] - hk, e[1]), fix, (pb[0], pb[1] + hk + .018, pb[2]), .426, .074, 45, {"kbd": ts}, ends="hook")


# ── 9 間隔楔盒 ───────────────────────────────────────────────────
SBX = (7.70, 11.40)                         # 盒的左右端（左端之外是移轉通道）
BXY = (.475, .565)                          # 前、後板的 |y|
EARZ = P.BAND_SLEEVE - P.BAND_EAR_H         # 耳底離參考點的高度
ROD = (11.75, FY[1] + .30, P.Z_TRF - 5.87)  # KB_SpacebandRod 上端（約定表 33）
ROD_LIFT = .25


sb_u = W.sb_lift                            # pawl 抬起的進度：與 path.kbd_pose(間隔楔)、m01 的直立連桿同一條曲線


def sb_marks():
    s = demo.schedule()
    k = s["keys"][W.I_SB]
    return [0.0, s["kbd_end"], *(k + np.linspace(W.SB_T0, W.SB_FREE, 13)), *(k + np.linspace(W.SB_FREE, W.SB_BACK, 13))]


def spaceband(A):
    ze = W.SB_Z0 + EARZ                     # 最前面那支的耳底
    zb, zt = P.Z_TRF - 4.35, P.Z_TRF + 1.62
    xm = sum(SBX) / 2
    pads = [g.box(x - .3, x + .3, YL + BXY[0] + .02, FY[0], z - .3, z + .3) for x in (SBX[0] + .5, SBX[1] - .35) for z in (zt - .4, zb + 1.35)]
    back = A.add("AS_SBBoxBack", g.union(g.box(*SBX, YL + BXY[0], YL + BXY[1], zb, zt), *pads,
                                         *[g.box(SBX[1] - .25, SBX[1] - .02, YL - BXY[0], YL + BXY[0] + .02, z - .2, z + .2) for z in (zt - .4, zb + 1.2)]),
                 at=(xm, FY[0], zb), parent="FR_FacePlate", bevel=0)
    front = A.add("AS_SBBoxFront", g.box(*SBX, YL - BXY[1], YL - BXY[0] - .002, zb, zt), at=(xm, YL - BXY[0], zb), parent=back, bevel=.01)
    for z in (zt - .4, zb + 1.2):
        A.screw("AS_Screw", .19, .5, (SBX[1] - .13, YL - BXY[1], z), AY, "fil", through=[front], into=back)
    # 斜軌：右端的斜肩擋住最前面那支，pawl 抬起時沿斜肩滑出
    tn = math.tan(W.SB_SLOPE * D)
    et = P.BAND_EAR_T
    xl, zf = W.SB_X1 - et - .012, P.Z_TRF + EARZ - .003
    ln = lambda x: ze - .003 - (x - (W.SB_X0 - et)) * tn
    xs = W.SB_LANE - et - .004              # 落道左側：擋肩的垂直面
    p = [(SBX[0] + .01, zf), (xl, min(zf, ln(xl))), (W.SB_X0 + .005, ln(W.SB_X0 + .005)), (xs, ze + .070), (xs, ze - .16),
         (W.SB_X0 - .1, ze - .16), (xl, ln(xl) - .22), (SBX[0] + .01, zf - .22)]
    for s, nm, par in ((-1, "AS_SBRailFront", front), (1, "AS_SBRailBack", back)):
        y = sorted((YL + s * .408, YL + s * (BXY[0] - .001)))      # 套片臂外緣 .364、耳外緣 .45：內側給 pawl，外側給軌
        A.add(nm, g.ex("y", p, *y), at=(xm, YL + s * .47, ze), parent=par, bevel=0)
    # pawl：尖端在最前面那支的耳下，柱身往下到橫銷
    xt, x1 = W.SB_X0 - .075, W.SB_LANE - et - .0035
    pin = (x1 - .24, zb + .40)
    q = [(xt, ze - .002), (x1, ze - .002), (x1, pin[1] - .16), (x1 - .44, pin[1] - .16), (x1 - .44, ze - .8), (xt, ze - .5)]
    marks = sb_marks()
    lift = lambda t: W.SB_LIFT * sb_u(t)
    for s, par in ((-1, front), (1, back)):
        y = sorted((YL + s * .368, YL + s * .404))
        pw = A.add("AS_SBPawl", g.ex("y", q, *y), at=(pin[0], sum(y) / 2, pin[1]), parent=par, bevel=0)
        A.drive(pw, "z", "kbd", lift, marks)
        A.cut(pw, g.ex("y", g.hull_circles([(pin[0] - .015, pin[1], .062), (pin[0] + .015, pin[1], .062)], 16), YL - 1, YL + 1))
        y = sorted((YL + s * .406, YL + s * .422))
        A.add("AS_SBPawlSpring", g.box(pin[0] - .10, pin[0] + .06, *y, pin[1] + .15, pin[1] + 1.5), at=(pin[0], y[0], pin[1] + .3), parent=pw, bevel=0)
    # pawl 桿：盒前的擺桿，橫銷穿過前、後板同時帶動兩個 pawl
    pv = (SBX[0] + .55, pin[1])
    R = pin[0] - pv[0]
    m = g.union(g.ex("y", g.hull_circles([(pv[0] - .35, pv[1], .13), (*pv, .2), (pin[0] + .08, pin[1], .12)], 20), YL - BXY[1] - .11, YL - BXY[1] - .01),
                ycyl(pin, YL - BXY[1] - .05, FY[0] - .02, .06), ycyl(pv, YL - BXY[1] - .16, YL - BXY[0] - .004, .10))
    lv = A.add("AS_SBPawlLever", m, at=(pv[0], YL - BXY[1], pv[1]), parent=front, bevel=0)
    A.drive(lv, "ry", "kbd", lambda t: -math.degrees(math.asin(lift(t) / R)), marks)
    A.turn(lv, AY)
    sl = g.ex("y", g.hull_circles([(pin[0], pin[1] - .02, .075), (pin[0], pin[1] + W.SB_LIFT + .02, .075)], 20), YL - 1, FY[0] - .01)
    A.cut(front, sl, yhole(pv, YL - 1, YL, .102))
    A.cut(back, sl)
    # 中央板：落道右側，間距只容一支通過
    lw = W.SB_LANE + P.BAND_RIGHT           # 落下時長楔尾端右緣
    A.add("AS_SBCenterBar", g.union(g.box(lw + .008, lw + .056, YL - .25, YL + .25, zb + 1.0, ze - .1),
                                    g.box(lw + .008, lw + .30, YL + .20, YL + .26, zb + 2.0, zb + 3.0),
                                    g.box(lw + .24, lw + .30, YL + .20, YL + BXY[0] - .002, zb + 2.0, zb + 3.0)),
          at=(lw + .03, YL + BXY[0], zb + 2.5), parent=back, bevel=0)
    # 滑槽：前片由盒底到星輪上方，後片在盒內（盒底以下是傳送滑座的通路）
    a, b = lw + .010, lw + .10
    z0 = ZA + P.BAND_SLEEVE + .62
    A.add("AS_SBChuteFront", g.union(g.box(max(a, EX1 + .008), b, YL - .53, YL - .305, z0, zb - .02),          # 右壁在升降架右端之外
                                     g.box(W.SB_LANE - et - .020, b, YL - .53, YL - BEAR - .003, z0, zb - .02),
                                     g.box(a, b + .3, YL - .53, YL - .47, zb - .4, zb - .02), g.box(a, b + .3, YL - .64, YL - BXY[1] - .002, zb - .4, zb + .3),
                                     g.box(a, b + .3, YL - .64, YL - .50, zb - .4, zb - .3)),
          at=(b, YL - BXY[1], zb), parent=front, bevel=0)
    A.add("AS_SBChuteBack", g.box(a, b, YL + .305, YL + BXY[0] - .002, zb - .28, ze + .1), at=(b, YL + BXY[0], zb + 1), parent=back, bevel=0)
    # 橫桿：右端由 KB_SpacebandRod 頂起，中段推 pawl 桿的橫銷；支點左側只留短尾（左邊是移轉通道）
    r = W.SB_LIFT / ROD_LIFT
    px = (pin[0] - r * ROD[0]) / (1 - r)
    y0, y1 = YL + .60, FY[0] - .025
    zl = pin[1] - .062
    m = g.union(g.ex("y", [(SBX[0] + .05, zl - .28), (ROD[0] + .15, zl - .28), (ROD[0] + .15, zl), (SBX[0] + .05, zl)], y0, y1),
                g.box(ROD[0] - .15, ROD[0] + .15, y0, y1, ROD[2] + .85, zl - .1), g.box(ROD[0] - .10, ROD[0] + .10, y0, ROD[1] + .09, ROD[2] + .85, ROD[2] + 1.0),
                g.box(ROD[0] - .10, ROD[0] + .10, ROD[1] - .09, ROD[1] + .09, ROD[2] + .15, ROD[2] + 1.0),
                ycyl((ROD[0], ROD[2] + .155), ROD[1] - .09, ROD[1] + .09, .150))          # 圓頭壓在直立連桿上端
    kb = A.add("AS_SBKeyBracket", g.union(g.box(px - .75, px + .75, FY[0] - .022, FY[0] - .002, zl - .29, zl + .55), ycyl((px, zl - .14), y0 - .028, FY[0] - .01, .09),
                                          ycyl((px, zl - .14), y0 - .028, y0 - .004, .16)), at=(px, FY[0], zl), parent="FR_FacePlate", bevel=0)
    kl = A.add("AS_SBKeyLever", g.cut(m, yhole((px, zl - .14), YL, FY[0] + 1, .092)), at=(px, y0, zl - .14), parent=kb, bevel=0)
    A.drive(kl, "ry", "kbd", lambda t: -math.degrees(math.asin(ROD_LIFT * sb_u(t) / (ROD[0] - px))), marks)
    A.turn(kl, AY)
    A.cut("FR_FacePlate", g.box(ROD[0] - .28, ROD[0] + .28, FY[0] - .3, FY[1] + .1, ROD[2] + .75, ROD[2] + 1.40))
    A.cut("AS_EntrancePlateLower", g.box(ROD[0] - .5, ROD[0] + .30, y0 - .02, FY[0] + .1, ROD[2] + .75, pin[1] + .55))
    A.touch("AS_SBKeyLever", "KB_SpacebandRod", "連桿頂起橫桿", .05)
    A.touch("AS_SBKeyLever", "AS_SBPawlLever", "橫桿推起 pawl 桿的橫銷", .10)


def build(A):
    lowr = entrance(A)
    belt(A, lowr)
    blk = drive_train(A)
    chute(A, blk, lowr)
    bk = elevator(A)
    slide(A)
    handle(A, bk)
    spaceband(A)
