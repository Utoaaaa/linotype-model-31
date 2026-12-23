"""04 傳送滑座與通道、第一升降臂（外加組字升降架與傳送滑座的連鎖五件）。

傳送：C51 印刷 p.254–261、LMP ch9；第一升降：C52 印刷 p.2–5、LMP ch10。尺寸決定見 docs/modules/04.md。
動作全部由 kin.DL、kin.FE、path 算出；pawl 與鎖扣的角度由接觸幾何解出（_clear）。

位置一律相對於中央常數（中央座標平移時不必改這個檔）：
  前側群  Z 以滑座頭銷 ZP＝kin.DL.Z_PIN、字模底 P.Z_DEL 為準；Y 以字模行 P.Y_L、面板架 P.FACE_Y 為準
  柱內群  以 kin.DL.SHAFT、P.COL 為準；長桿的 Y 道以 P.LANE_DLLEV 為準
  跨群的連桿、長桿由兩端位置算出長度
"""
import math
from functools import lru_cache

import numpy as np

from . import demo, geom as g, kin as K, params as P, path as W

FY0, FY1 = P.FACE_Y                                  # 面板架前、後面
YL, YF = P.Y_L, P.Y_FACE
ZD, ZP = P.Z_DEL, K.DL.Z_PIN
TR = P.DELIVERY_TRAVEL
UP = P.Z_DEL - P.Z_ASM                               # 升降架行程
X0 = P.X_DEL_FINGER                                  # 短指左面（右端位置）
XL = W.line_left(demo.schedule()["kbd_end"]) - 0.006  # 長指右面（右端位置）：整行（含間隔楔）左端再往左
BAR = (K.DL.head_x() + .21, X0 + 2.306)              # 滑座橫桿左右端（右端位置）
BACK0, BACK1 = K.moves("delivery_return")[0][:2]      # 凸輪把滑座送回右端的角度
CD = np.concatenate([[0.0], np.arange(BACK0, BACK1 + .01, 0.5), [360.0]])
CF = K.knots("first_elevator", step=1.0)
FE_TOP = max(m[1] for m in K.moves("first_elevator") if m[3] > m[2] + 1)        # 第一升降到達移轉高度的角度
FE_DOWN = next(m[0] for m in K.moves("first_elevator") if m[0] > FE_TOP)        # 離開移轉高度的角度
T1A, T1B = K.TR.STEP[0]                              # 移轉第一行程


EAR = P.BAND_SLEEVE - P.BAND_EAR_H                   # 間隔楔耳底離字模底的高度
YR0 = 3.05                                           # 傳送滾子叉頭的前面（A 的上停止桿尾端在 Y 2.97 以前）


@lru_cache(None)
def marks():
    """kbd 主控的取樣點：升降架、滑座動作段加密（pawl 與鎖扣的接觸轉折在裡面）。"""
    s = demo.schedule()
    q = [W.kbd_marks(), np.arange(s["up0"], s["up1"], 1 / 480), np.arange(s["del0"], s["kbd_end"], 1 / 480)]
    return np.unique(np.round(np.clip(np.concatenate(q), 0, s["kbd_end"]), 6))


# ── 位移函數 ─────────────────────────────────────────────────
def left_k(t):
    """kbd 段：滑座離右端的距離。"""
    return max(0.0, X0 - W.del_x(t))


def back_c(t):
    """cam 段：滑座已送回的距離。"""
    return TR - K.DL.left_cam(t)


def ang_k(t):
    return K.DL.angle_of(left_k(t))


def ang_c(t):
    return K.DL.angle_of(K.DL.left_cam(t)) - K.DL.angle_of(TR)


def elev(t):
    """升降架相對上位的高度（≤ 0）。"""
    return W.elev_slide(t) - UP


def _slide(A, it):
    A.drive(it, "x", "kbd", lambda t: -left_k(t), marks())
    A.drive(it, "x", "cam", back_c, CD)


# ── 接觸幾何：轉動件最少要轉多少才不碰到障礙 ─────────────────
def _dense(poly, h=0.012):
    p = np.asarray(poly, float)
    out = []
    for a, b in zip(p, np.roll(p, -1, 0)):
        n = max(1, int(np.linalg.norm(b - a) / h))
        out.append(a + (b - a) * (np.arange(n) / n)[:, None])
    return np.concatenate(out)


def _depth(pts, conv):
    """點進入凸多邊形的最大深度；正＝有點在內。"""
    c = np.asarray(g.ccw(conv), float)
    e = np.roll(c, -1, 0) - c
    n = np.stack([e[:, 1], -e[:, 0]], 1) / np.linalg.norm(e, axis=1)[:, None]
    d = np.einsum("ij,kj->ki", n, pts) - np.einsum("ij,ij->i", n, c)
    return float(-(d.max(1)).min())


def _clear(polys, piv, obst, sgn, dz=0.0, top=20.0):
    """polys 為轉動件的凸輪廓清單（正常位置），繞 piv 往 sgn 方向轉到不碰 obst（凸多邊形清單）的最小角度。

    _depth 只對凸多邊形成立（凹的會漏掉內凹處以外的材料），所以凹的輪廓要先拆成幾塊凸的；轉到 top 度還碰著就是座標錯了。
    """
    for q in (*polys, *obst):
        e = np.roll(np.asarray(g.ccw(q), float), -1, 0) - np.asarray(g.ccw(q), float)
        k = np.roll(e, -1, 0)
        if (e[:, 0] * k[:, 1] - e[:, 1] * k[:, 0] < -1e-9).any():
            raise ValueError(f"_clear 只接受凸多邊形：{np.round(q, 3).tolist()}")
    M = [(_dense(q) - piv, np.asarray(q, float) - piv) for q in polys]
    O = [(np.asarray(o, float), _dense(o)) for o in obst]

    def turn(m, s, c):
        return np.stack([m[:, 0] * c + m[:, 1] * s, m[:, 1] * c - m[:, 0] * s], 1) + piv + (0, dz)

    def hit(a):
        s, c = math.sin(math.radians(sgn * a)), math.cos(math.radians(sgn * a))
        for m, q in M:
            r = turn(m, s, c)
            lo, hi = r.min(0), r.max(0)
            for o, od in O:
                if (hi < o.min(0)).any() or (lo > o.max(0)).any():
                    continue
                if _depth(r, o) > 0 or _depth(od, turn(q, s, c)) > 0:
                    return True
        return False
    if not hit(0.0):
        return 0.0
    a = 0.5
    while hit(a):
        a += 0.5
        if a > top:
            raise ValueError(f"轉到 {top} 度仍碰到障礙，樞軸 {np.round(piv, 3).tolist()}")
    lo, hi = a - 0.5, a
    for _ in range(34):
        m = (lo + hi) / 2
        lo, hi = (m, hi) if hit(m) else (lo, m)
    return sgn * hi


def _at(x, z, pts):
    """局部輪廓 → 世界 (x, z)。"""
    return [(x + a, z + b) for a, b in pts]


# 傳送 pawl：樞軸、鉤、尾端；凸起在短指座上，銷在升降架上（X 相對短指左面、Z 相對滑座頭銷）
PW = np.array((X0 - 1.144, ZP + .88))
PIN_X, PIN_Y, PIN_TOP = P.ELEV_X[1] - .18, FY0 - .14, ZP - .27    # 升降架右端以內；頂端在短指座頸部之下
_r = math.hypot(1.135, 0.27)
PW_BODY = _at(*PW, [(-.10, -.11), (1.61, -.11), (1.61, .01), (1.15, .07), (-.10, .13)])
PW_HOOK = _at(*PW, [(.67, -.09), (1.05, -.39), *[(math.sqrt(_r ** 2 - d * d), -d) for d in (.39, .33, .27, .2, .12)]])
# 尾端繞過停在右端的短指座頸部右邊往下，再往左伸到銷的上方；頸部往左離開時從這個 C 形開口出去
PW_LEG = _at(*PW, [(1.44, -1.31), (1.61, -1.31), (1.61, .01), (1.44, .01)])
PW_FOOT = _at(*PW, [(.60, -1.31), (1.50, -1.31), (1.50, -1.19), (.60, -1.19)])
LUG = _at(X0, ZP, [(.004, .35), (.246, .35), (.246, .61), (.206, .65), (.046, .65), (.004, .61)])


def _pin_top(e):
    return _at(PIN_X, PIN_TOP + e, [(-.0625, -.3), (.0625, -.3), (.0625, -.03), (.03, 0), (-.03, 0), (-.0625, -.03)])


def _lug(d):
    return [(x - d, z) for x, z in LUG]


@lru_cache(None)
def pawl_k(t):
    return min(_clear([PW_FOOT], PW, [_pin_top(elev(t))], -1), _clear([PW_BODY, PW_HOOK], PW, [_lug(left_k(t))], -1))


@lru_cache(None)
def pawl_c(t):
    return _clear([PW_BODY, PW_HOOK], PW, [_lug(K.DL.left_cam(t))], -1)


# 升降架鎖扣（升降架在上位時的座標）：鉤尖朝右坐在停止條的唇上，尾端伸進滑道讓 trail 往下壓
LT = np.array((P.ELEV_X[0] + .80, ZP - 1.17))
LT_TAIL = (LT[0] + .70, LT[1] + 1.04)
LT_NOSE = _at(*LT, [(-.26, -1.53), (.02, -1.53), (.02, -1.44), (-.04, -1.34), (-.26, -.90)])
_NOSE = [LT_NOSE[:4] + _at(*LT, [(-.26, -1.34)]), _at(*LT, [(-.26, -1.34)]) + LT_NOSE[3:]]     # 外形在 (−.04, −1.34) 內凹，拆成兩塊凸的給 _clear
LIP =_at(*LT, [(-.20, -1.90), (.15, -1.90), (.15, -1.538), (-.20, -1.538)])
_free = X0 - (P.ELEV_X[0] - W.ELEV_CLEAR)            # 升降架可以落下時滑座已走的距離
TRAIL = (LT_TAIL[0] + .17 + _free - .5, LT_TAIL[0] + TR + .35, ZP - .20, ZP + .38)   # 前端 X、後端 X、下緣 Z、上緣 Z
_TIP = [(LT_TAIL[0] + .06 * math.cos(a), LT_TAIL[1] + .06 * math.sin(a)) for a in np.linspace(0, 2 * math.pi, 25)[:-1]]


def _trail(d):
    a, b, z0, z1 = TRAIL
    return [(a - d, z0 + .20), (a + .5 - d, z0), (b - d, z0), (b - d, z1), (a - d, z1)]


@lru_cache(None)
def latch(t):
    e = elev(t)
    return max(_clear([_TIP], LT, [_trail(left_k(t))], 1, e), _clear(_NOSE, LT, [LIP], 1, e))


def tapered(path, rx, ry, bend=1.2, n=28):
    """沿路徑放樣的橢圓截面桿：rx＝X-Z 面內半寬、ry＝前後半厚，依 path 各點給值，中間內插。"""
    q = g.fillet_path(path, bend)
    s = np.concatenate([[0], np.cumsum([np.linalg.norm(b - a) for a, b in zip(q[:-1], q[1:])])])
    k = np.array([s[int(np.argmin([np.linalg.norm(a - b) for a in q]))] for b in np.asarray(path, float)])
    k[0], k[-1] = 0, s[-1]
    out = []
    for i, c in enumerate(q):
        t = q[min(i + 1, len(q) - 1)] - q[max(i - 1, 0)]
        t = t / np.linalg.norm(t)
        u = np.cross((0, 1, 0), t)
        u /= np.linalg.norm(u)
        w = np.cross(t, u)
        a, b = np.interp(s[i], k, rx), np.interp(s[i], k, ry)
        out.append([tuple(c + u * a * math.cos(f) + w * b * math.sin(f)) for f in np.arange(n) * 2 * math.pi / n])
    return g.loft(out)


def bearing(A, p, far=2.5):
    """機架軸承套（11）裡中心最靠近點 p 的那一個；離太遠就是座標對不上。"""
    d, nm = min((float(np.linalg.norm(np.asarray(it.t) - np.asarray(p))), n) for n, it in A.items.items() if n.startswith("FR_ShaftBearing"))
    if d > far:
        raise ValueError(f"{np.round(p, 2).tolist()} 附近沒有 FR_ShaftBearing（最近 {nm} 離 {d:.2f}）")
    return nm


def oil_covers(A, part, axis, r, phi=(0, 0)):
    """立柱前、後軸承的斜油孔與油孔蓋（潤滑手冊 48、49、50 號：前後各一；蓋為 A-901、F-6195）。

    孔由軸承上方的立柱面往下斜（離垂直 40 度）通到軸面；蓋是短管加掀蓋，坐在鑄件上的小凸台。axis＝(x, z)、r＝軸半徑。
    """
    x, z = axis
    faces = ((P.COL["y0"], -1), (P.COL["y1"], 1))
    w = math.radians(40)
    for (yc, s), ph in zip(faces, np.radians(phi)):
        brg = bearing(A, (x, yc, z))
        ro = np.array((math.sin(ph), 0, math.cos(ph)))
        n = ro * math.cos(w) + np.array((0, s * math.sin(w), 0))
        q = np.array((x, yc, z)) + ro * (r + .62)
        p = q + n * .25                                   # 凸台面：在軸承凸台（半徑 1.1）之外，蓋的上緣離立柱面 .03
        A.fuse("FR_Column", g.cyl(q - n * .25, p + n * .06, .26, 28))
        A.cut("FR_Column", g.cyl(p, p + n * .5, .185, 28))          # 鑄好後銑平的座面，切掉鑄造圓角爬上來的料
        A.oil("FR_Column", p, n, .125, 1.10)
        A.cut(brg, g.hole(p, p - n * 1.14, .0625))
        A.add(part, g.union(g.ring([(.001, .10), (.001, .16), (.066, .16), (.066, .10)], p, n, 28), g.cyl(p + n * .06, p + n * .087, .165, 28)), p, parent="FR_Column", bevel=0)


# ── 傳送：滑座、連桿、長桿、滾子、彈簧、氣缸 ──────────────────
def _delivery(A):
    add = A.add
    hx = K.DL.head_x()
    bf, bb = FY1 - .36, FY1 - .04                         # 橫桿前、後面（在面板架滑道內）
    bar = add("DL_SlideBar", g.box(*BAR, bf, bb, ZP - .465, ZP + .465), (X0, FY1 - .2, ZP), parent=None)
    _slide(A, bar)
    # 前面 1 em 間距的齒槽（C51-2 p.254 D-5487；EP31 Fig. 5 裡看起來像線圈的就是這排齒）
    A.cut(bar, *[g.box(x, x + .08, bf - .05, bf + .06, ZP - .6, ZP + .6) for x in np.arange(X0 - 6.04, X0 - .4, 1 / 6)])
    add("DL_SlideHead", [g.ex("y", g.rrect(hx - .389, ZP - .42, hx + 1.311, ZP + .42, .12), FY1 + .01, FY1 + .23),
                         g.box(hx + .271, hx + 1.271, bb, FY1 + .10, ZP - .40, ZP + .40)], (hx, FY1 + .12, ZP), parent=bar)
    # 短指座與短指
    yf, yb = YL - .30, YL + .48
    zb, zr = ZP - .25, ZP + .43                           # 指座下緣、導桿中心
    sb = add("DL_ShortFingerBlock", [g.ex("y", g.fillet([(X0, zb), (X0 + .256, zb), (X0 + .256, zr), (X0, zr)], .03), yf, YL + .50),
                                     g.box(X0, X0 + .256, yb, FY0 - .01, ZP - .01, ZP + .41), g.box(X0, X0 + .256, FY0 - .04, bf, ZP - .01, ZP + .41),
                                     g.ex("y", LUG, FY0 - .22, FY0 - .03)], (X0, YL, ZP), parent=bar)
    fz = ZD + .19
    add("DL_ShortFinger", g.ex("y", g.fillet([(X0, fz), (X0 + .126, fz), (X0 + .206, fz + .12), (X0 + .206, zb), (X0, zb)], [.02, .05, .05, 0, 0]),
                               YL - .24, YL + .24), (X0, YL, fz + .8), parent=sb)
    # 長指座：在導桿上滑動，頸部伸入橫桿的缺口
    lb = add("DL_LongFingerBlock", [g.ex("y", g.fillet([(XL - 1.0, zb), (XL, zb), (XL, ZP + .59), (XL - 1.0, ZP + .59)], .06), yf, yb),
                                    g.box(XL - .8, XL - .1, yb - .03, bf, ZP - .01, ZP + .41)], (XL, YL, ZP), parent=bar)
    zh = ZD + .95                                         # 長指上下段的分界
    up = add("DL_LongFingerUpper", g.ex("y", g.fillet([(XL - .95, zb), (XL - .95, zb - .12), (XL - .26, zh), (XL, zh), (XL, zb)],
                                                      [0, .05, .1, 0, 0]), YL - .24, YL + .24), (XL, YL, zh + .4), parent=lb)
    lo = add("DL_LongFingerLower", g.ex("y", g.fillet([(XL - .24, fz), (XL, fz), (XL, zh - .005), (XL - .24, zh - .005)], [.08, .02, 0, 0]),
                                        YL - .24, YL + .24), (XL, YL, fz + .4), parent=up)
    # 鉸銷：上段下伸的耳片夾住下段
    A.fuse(lo, g.box(XL - .20, XL - .04, YL - .10, YL + .10, zh - .10, zh + .20))
    A.cut(up, g.box(XL - .5, XL + .1, YL - .105, YL + .105, zh - .05, zh + .215))
    A.pin("DL_LongFingerPin", .125, (XL - .12, YL - .22, zh + .10), (XL - .12, YL + .22, zh + .10), through=[up, lo], parent=up)
    # 導桿：穿過兩個指座的頸部，在字模行後面，讓間隔楔由盒子落下時從短指左邊通過（Y −17.45…−16.55）
    yq, zq = FY0 - .245, ZP + .20
    A.add("DL_SlideRod", g.cyl((X0 - 5.7, yq, zq), (X0 + .2, yq, zq), .078, ch=.02), (X0, yq, zq), parent=sb)
    A.cut(lb, g.hole((XL - 2, yq, zq), (XL + 1, yq, zq), .0805))
    A.cut(sb, g.hole((X0 - 1, yq, zq), (X0 + .21, yq, zq), .0785))
    # 調整行寬的夾扣 D-1436：夾在導桿與橫桿齒上，擋住長指座的左邊；前面是扳機 D-1657
    cxl = XL - 1.30
    cl = add("DL_SlideClamp", [g.box(cxl - .17, cxl + .17, yq - .13, FY0 - .04, ZP + .03, ZP + .37), g.box(cxl - .14, cxl + .14, FY0 - .06, bf, ZP + .03, ZP + .37),
                               g.cyl((cxl, yq - .12, zq), (cxl, yq - .32, zq), .05, 20), g.cyl((cxl, yq - .30, zq), (cxl, yq - .37, zq), .11, 24, ch=.015)], (cxl, yq, zq), parent=bar)
    A.cut(cl, g.hole((cxl - 1, yq, zq), (cxl + 1, yq, zq), .0795))
    # 連桿：面板架後面，夾在長桿頂端的叉口裡
    (sx, sz), a0 = K.DL.SHAFT, K.DL._a0()
    l0, l1 = P.LANE_DLLEV
    ym = (l0 + l1) / 2
    top0 = K.roty((sx, sz + K.DL.LEVER), a0, (sx, sz))
    y0, y1 = l0 + .165, l0 + .335                         # 間隔楔直立連桿（約定表 33，Y＝FY1+.30）在滑座頭與連桿之間通過
    lk = add("DL_Link", g.ex("y", g.thick([(hx, ZP), top0], [.56, .56], 0), y0, y1,
                             [g.hcircle(hx, ZP, .1565), g.hcircle(*top0, .1565)], ch=.03), (hx, (y0 + y1) / 2, ZP), parent=bar)
    A.fuse("DL_SlideHead", g.cyl((hx, FY1 + .20, ZP), (hx, y0 - .008, ZP), .27, 32))       # 頭上的凸台把銷孔帶到連桿平面
    A.screw("DL_LinkScrew", .31, .52, (hx, y1 + .008, ZP), (0, -1, 0), "fil", into="DL_SlideHead", hh=.10, hd=.46)

    def at(u, off=0.0):
        """沿長桿方向 u×桿長、往右偏 off 的點（正常位置）。"""
        return K.roty((sx + off, sz + u * K.DL.LEVER), a0, (sx, sz))
    # S 形（C51-2 p.258 B-919）：下段略往左、中段往右彎。滑座在左端時要繞過面板架左下鎖點的凸台（m11 FP_LL，離軸 9.4、偏右 .36、半徑 .55）
    # 圖版量得中段偏約 2.2–2.4；這裡只能偏 1.14：右端位置的星輪軸 AS_StarShaft（離軸 10.45、偏右 1.09）穿過長桿的道，長桿一定要從它左邊過
    path = [(q[0], ym + dy, q[1]) for q, dy in ((at(.033), .03), (at(.17, -.30), .03), (at(6.6 / K.DL.LEVER, .55), .02), (at(9.2 / K.DL.LEVER, 1.138), 0), (at(10.8 / K.DL.LEVER, .22), 0), (at(.875, .05), 0), (at(.93), 0))]
    # 右端位置的右邊是星輪軸（離軸 10.45、偏右 1.09、半徑 .30）與鍵盤側板角（7.36、1.14），只能斜著從兩者之間通過；
    # 凸台在長桿的道內也切薄（螺栓半徑 .19）
    from .m11_frame import FP_LL, FP_X
    A.cut("FR_Column", g.cut(g.box(FP_LL[0] - .9, FP_LL[0] + .9, l0 - .05, l1 + .05, FP_LL[1] - .9, FP_LL[1] + .9), g.cyl((FP_LL[0], l0 - 1, FP_LL[1]), (FP_LL[0], l1 + 1, FP_LL[1]), .31, 40)))
    lv = add("DL_Lever", [tapered(path, [.42, .38, .32, .245, .24, .25, .26], [.26, .25, .25, .25, .25, .25, .25], .8), g.cyl((sx, l0 + .01, sz), (sx, l1 + .92, sz), 1.02),
                          g.ex("y", g.hull_circles([(*top0, .40), (*at(.905), .30)]), l0, l1)],
             (sx, ym, sz), parent="DL_LeverShaft", cast=dict(fillet=.14, round_=.05, voxel=.06))
    A.cut(lv, g.hole((sx, l0 - 1, sz), (sx, l1 + 2, sz), .502),
          g.box(top0[0] - 1.1, top0[0] + .6, y0 - .01, y1 + .01, top0[1] - .33, top0[1] + .9), g.box(top0[0] - 1.1, top0[0] - .1, y0 - .01, y1 + .01, top0[1] - .46, top0[1] + .9),
          g.cyl((top0[0], l0 - .5, top0[1]), (top0[0], l0 + .075, top0[1]), .275, 32))
    A.screw("DL_LinkScrew", .31, .50, (top0[0], l0 + .075, top0[1]), (0, 1, 0), "fil", through=[lk], into=lv, parent=lv, hh=.07, hd=.50)
    A.aim(lk, lv, (top0[0], (y0 + y1) / 2, top0[1]), {"kbd": marks(), "cam": CD})
    # 桿軸：長桿以銷 B-44（.539×2 5/16）、彈簧臂以銷 B-366（.539×1 3/4）橫穿轂與軸；只有滾子臂用夾緊螺絲 B-295（C51-2 p.258–259）
    cy0, cy1 = P.COL["y0"], P.COL["y1"]
    sh = add("DL_LeverShaft", g.cyl((sx, l0 - .05, sz), (sx, YR0 + .15, sz), .5, 48, ch=.04), (sx, cy0 / 2, sz), parent=None)
    yq = l1 + .45                                         # 長桿的轂往後加長到立柱前軸承之前，銷才放得下
    A.pin("DL_LeverPin", .539, (sx - 2.3125 / 2, yq, sz), (sx + 2.3125 / 2, yq, sz), through=[lv, sh], parent=sh, fit=.001)
    A.drive(sh, "ry", "kbd", ang_k, marks())
    A.drive(sh, "ry", "cam", ang_c, CD)
    A.turn(sh, (0, 1, 0))
    A.unit("傳送長桿與連桿", ["DL_Lever", "DL_Link"], [(14.0, 0, 0), (0, 0, 1)])         # 夾在立柱與面板架之間：軸抽走後往右、再往上
    # 滾子臂：向上一臂帶滾子（凸輪 10 外帶），另一臂斜向右下連氣缸
    rx, rz = K.DL.roll_at(0.0)
    be = math.radians(-38.0)                              # 氣缸臂在正常位置的方向：p.258 B-326 兩臂夾角約 108 度，送到左端時約轉到水平以上 12 度
    ex, ez = sx + 6.0 * math.cos(be), sz + 6.0 * math.sin(be)      # 臂長 6 吋：p.258 圖版比例（滾子叉端到軸心 3.4、氣缸臂 6.0）
    # 氣缸中心線：EP31 Fig. 1 #29 在後壁圓角窗的右邊（讀值 X 13.2–13.9、Z 33.5–42）。往右的極限是平皮帶左緣（X 14.15）；
    # 再往右到 13.15，連桿送到左端時也會碰到缸口。所以缸身左半仍在窗的右緣前面
    cx, cy = P.BELT_MAIN_X - P.BELT_MAIN[0] / 2 - .07 - 1.38, cy1 + 2.45                    # Y：缸身與固定螺絲的頭之間留得下退出螺牙的行程
    ya, yh = YR0 + .17, cy1 + .36                        # 滾子臂前叉後面、轂前面
    # 叉頭（C51-2 p.258 B-917）：前叉由轂伸上來，後叉在外帶與內帶之間，兩叉在離凸輪較遠的一側相連
    m = .52
    mid, far = (sx + (rx - sx) * m, sz + (rz - sz) * m), (rx + 1.02, rz + .10)
    yb0, yb1 = YR0 + .58, YR0 + .78
    arm = add("DL_CamRollArm", [g.cyl((sx, yh, sz), (sx, ya, sz), .88), g.ex("y", g.hull_circles([(sx, sz, .70), (*mid, .50)]), YR0 - .50, ya), g.ex("y", g.hull_circles([(*mid, .50), (rx, rz, .42)]), YR0, ya),
                                *[g.ex("y", g.hull_circles([(rx, rz, .42), (*far, .20)]), *q) for q in ((YR0, ya), (yb0, yb1))], g.ex("y", g.hull_circles([(*far, .20), (far[0] - .02, far[1] - .35, .20)]), YR0, yb1),
                                tapered([(sx, cy, sz), *[(sx + u * math.cos(be) - v * math.sin(be), cy, sz + u * math.sin(be) + v * math.cos(be)) for u, v in ((1.6, .28), (3.6, .30), (5.2, .05))], (ex, cy, ez)],
                                        [.52, .46, .36, .32, .30], [.30, .28, .24, .24, .24], .8),
                                g.cyl((ex, cy - .40, ez), (ex, cy + .40, ez), .34, 32),
                                g.box(sx - 1.22, sx - .2, ya - .91, ya - .05, sz - .75, sz + .75)],              # 前面 Y ≥ 2.31：依賴 m10 起停機構的 DR_Nut（後端 Y 1.902＋.375＝2.28，沒有共用常數），螺帽移動時要一起改
              (sx, (yh + ya) / 2, sz), parent=sh, cast=dict(fillet=.16, round_=.06, voxel=.06))
    A.cut(arm, g.hole((sx, yh - 1, sz), (sx, ya + 1, sz), .502), g.box(sx - 1.4, sx, ya - 1.2, ya + .2, sz - .05, sz + .05))
    A.screw("DL_LeverClampScrew", .5, 1.5, (sx - .81, ya - .54, sz - .75), (0, 0, 1), "hex", through=[arm], hh=.375, hd=.75, parent=arm, spot=.45)
    A.cut(arm, g.cyl((rx, ya, rz), (rx, yb0, rz), K.DL.ROLL_R + .03, 64),
          g.common(g.cyl((0, *P.CAM_AXIS), (9, *P.CAM_AXIS), 8.29, 120), g.box(0, rx + .7, YR0 - .5, YR0 + .5, rz - 2.2, rz - .40)))      # 前叉的腰部讓開外帶的外緣
    pn = A.pin("DL_CamRollPin", .5, (rx, YR0 - .02, rz), (rx, yb1 + .02, rz), through=[arm], parent=arm)
    ro = add("DL_CamRoll", g.cyl((rx, ya + .01, rz), (rx, yb0 - .01, rz), K.DL.ROLL_R, 64, ch=.03, bore=.253), (rx, K.DL.ROLL_Y, rz), parent=pn)
    A.drive(ro, "ry", "cam", lambda t: K.spin(10, t), np.arange(0, 361, 1.0))
    A.turn(ro, (0, 1, 0))
    A.cam(10, "DR_Cam10Delivery", ro, K.DL.ROLL_R)
    A.touch("DL_CamRoll", "DR_Cam10Delivery", "傳送滾子貼著凸輪 10 外帶", .05)
    # 彈簧臂與大拉簧：立柱箱內，往上拉臂端使長桿往左
    ys = cy0 + 5.10                                       # 在移轉彈簧（08）後面
    qx, qz = K.roty((sx + 1.8, sz), a0, (sx, sz))
    sa = add("DL_SpringArm", [g.cyl((sx, ys - .45, sz), (sx, ys + .45, sz), .85), g.ex("y", g.thick([(sx, sz), K.roty((sx + 1.10, sz - .16), a0, (sx, sz)), (qx, qz)], [1.1, .50, .50], 0), ys - .16, ys + .16)],
             (sx, ys, sz), parent=sh, cast=dict(fillet=.16, round_=.06, voxel=.06))
    A.cut(sa, g.hole((sx, ys - 1, sz), (sx, ys + 1, sz), .502), g.hole((qx, ys - 1, qz), (qx, ys + 1, qz), .112),
          g.box(qx - .084, qx + .084, ys - 1, ys + 1, qz - .6, qz), g.box(qx - .30, qx + 1, ys - 1, ys + 1, qz - .6, qz - .085))          # 臂端是開口鉤（C51-2 p.258 B-364）：彈簧往上拉，開口朝下
    A.pin("DL_SpringArmPin", .539, (sx, ys, sz - .875), (sx, ys, sz + .875), through=[sa, sh], parent=sh, fit=.001)
    # 從立柱右壁的大窗拿出來：銷往上退出軸，再往後避開彈簧、往右出窗；臂先往下脫離彈簧的鉤圈（軸已抽走）
    A.route("DL_SpringArmPin", [(0, 0, 2.0), (0, 1.1, 0), (7.0, 0, 0), (0, 0, 1)])
    A.route(sa, [(0, 0, -.3), (0, 1.8, 0), (0, 0, 1.1), (6.2, 0, 0), (0, 0, 1)])
    zc = P.COL["z1"]
    hz, kx = zc - 2.70, sx + 1.5
    sp = A.spring("DL_Spring", sa, (qx, ys, qz), "DL_SpringHook", (kx, ys, hz), 1.229, .146, 81, {"kbd": marks(), "cam": CD})
    # 比右壁的窗長：拆裝時把兩端的鉤撥開，立柱吊離底座以後由底板的鑄孔往下拿（同 06 的泵彈簧）
    A.snap(sp, g.spring_unhook((qx, ys, qz), (kx, ys, hz), 1.229, .92))
    A.route(sp, [(0, 0, -.9), (-.4, 1.35, 0), (0, 0, -1)])
    rj = .17                                              # 鉤彎的半徑：要小到能在彈簧的鉤圈與第一圈之間轉出來
    hk = [(0, 2.05), (0, .95), (.03, .85), (.14, .60), (rj, .46)] + [(rj * math.cos(q), .020 + rj * math.sin(q)) for q in np.radians(np.arange(0, -181, -15))]   # J 形鉤
    rw = .085                                             # 鉤的線材半徑：彎內半徑 .085 才容得下 .146 的彈簧線
    dz = rj - .020 - rw - .073 - .005                     # 端圈坐在鉤底（.005 是端圈、鉤彎折線化的高差）
    sh_ = add("DL_SpringHook", [g.rod([(kx + a, ys, hz + b + dz) for a, b in hk], rw),
                                g.cyl((kx, ys, hz + 2.0), (kx, ys, zc + .35), .13)], (kx, ys, zc - .4), parent="FR_Column", bevel=0)
    add("DL_SpringHookNut", g.nut_ring((kx, ys, zc - .025), (0, 0, 1), .131, .22, .40), (kx, ys, zc), parent=sh_, bevel=0, minus=[g.hole((kx, ys, zc - 1), (kx, ys, zc + 1), .131)])
    A.touch("DL_Spring", "DL_SpringHook", "彈簧端圈掛在 J 形鉤底", .05)
    A.route("DL_SpringHook", [(0, 0, -1.7), (-.4, 1.35, 0), (0, 0, -1)])       # 彈簧拿掉、螺帽旋掉以後，鉤桿往下退出柱頂，同樣由底板的鑄孔拿出
    A.cut("FR_Column", g.hole((kx, ys, hz + 1.1), (kx, ys, zc + .4), .132), g.hole((kx + .02, ys, sz + 4), (kx + .02, ys, hz), .88),
          g.box(kx - .5, kx + .5, ys - .5, ys + .5, zc - .025, zc + .6))                # 螺帽座面：低於柱頂，不與柱頂共面
    # 氣缸（C51-2 p.260–261）：以側面的座鎖在立柱右側壁，開口朝下；活塞由滾子臂的另一臂經 11 吋連桿推動
    L = 11.0

    def piston(left):
        q = K.roty((ex, ez), K.DL.angle_of(left), (sx, sz))
        return q[1] + math.sqrt(L * L - (cx - q[0]) ** 2)
    p0 = piston(0.0)
    ztop = piston(TR) + .95
    # 缸內徑 2.50 由活塞銷 D-697（1/4×2 7/16）推得；外形高約 7.7、頂蓋外徑約 3.0（p.260 圖版比例，以連桿 11 吋校正）
    bore, zb = 1.25, ztop + .25 - 7.7
    # 固定座（p.260 D-1888）：缸身旁兩片帶開口槽的耳，鎖在後壁窗右邊的展寬部分；槽口朝上，螺絲放鬆後氣缸往下脫出
    from .m11_frame import REAR_WIN, WING_LOW
    yw, zm = cy1 + .06, sum(REAR_WIN[2:4]) / 2 - .35      # 後壁背面、固定座中心高
    xs0, xs1 = REAR_WIN[1] + .14, WING_LOW[0] - .05       # 耳的左右緣：窗的右緣與後壁右緣之間
    xb = xs1 - .42                                        # 螺絲 X
    cyl = add("DL_AirCylinder", [g.cyl((cx, cy, zb), (cx, cy, ztop + .25), 1.38, 64), g.cyl((cx, cy, ztop - .40), (cx, cy, ztop + .25), 1.50, 64),
                                 *[g.box(xs0, xs1, yw - .05, yw + .30, zm + q0, zm + q1) for q0, q1 in ((-1.70, -.62), (.80, 1.70))],
                                 g.box(xs0, xb - .46, yw - .05, cy - .9, zm - 1.70, zm + 1.70)],
              (cx, cy, p0), parent="FR_Column", cast=dict(fillet=.12, round_=.05, voxel=.06))
    A.cut(cyl, g.hole((cx, cy, zb - 1), (cx, cy, ztop), bore, 64), g.box(xs0 - 1, xs1 + 1, yw - 1, yw, zm - 3, zm + 3), g.hole((cx, cy + .28, ztop - .1), (cx, cy + .28, ztop + .7), .07),
          g.cyl((cx, cy, ztop + .25), (cx, cy, ztop + 1), .72))                 # 缸頂的氣孔與銑平的座面
    A.cut("FR_Column", g.box(xs0 - .02, xs1 + .2, yw, yw + .6, zm - 1.9, zm + 1.9))                 # 後壁背面的銑平座面
    for z in (zm - 1.25, zm + 1.25):                      # D-1889 3/8-16×3/4，墊圈 D-1890
        A.cut(cyl, g.box(xb - .20, xb + .20, yw - .1, yw + .5, z, z + .9), g.box(xb - .42, xs1 + .1, yw + .30, yw + .70, z - .42, z + 1.0))
        A.add("DL_AirCylinderWasher", g.cyl((xb, yw + .301, z), (xb, yw + .361, z), .38, 32, bore=.195), (xb, yw + .33, z), parent=cyl, bevel=0)
        A.screw("DL_AirCylinderScrew", .375, .75, (xb, yw + .362, z), (0, -1, 0), "hex", through=[cyl], into="FR_Column", parent=cyl, hh=.22, hd=.5625)
    A.route(cyl, [(0, 0, -1), (0, 1, 0)])
    ps = add("DL_AirPiston", g.cut(g.cyl((cx, cy, p0 - .90), (cx, cy, p0 + .55), bore - .01, 64, ch=.02), g.cyl((cx, cy, p0 - 1), (cx, cy, p0 + .28), .98, 48)),
             (cx, cy, p0), parent=None)
    A.drive(ps, "z", "kbd", lambda t: piston(left_k(t)) - p0, marks())
    A.drive(ps, "z", "cam", lambda t: piston(K.DL.left_cam(t)) - piston(TR), CD)
    pk = add("DL_AirPacking", g.cut(g.cyl((cx, cy, p0 + .551), (cx, cy, p0 + .80), bore, 64), g.cyl((cx, cy, p0 + .62), (cx, cy, p0 + 1), bore - .07, 64), g.cyl((cx, cy, p0), (cx, cy, p0 + 1), .50, 40)), (cx, cy, p0 + .6), parent=ps, bevel=0)
    A.touch("DL_AirPacking", "DL_AirCylinder", "皮墊圈撐在缸壁上", .10)
    rg = add("DL_AirRing", g.cyl((cx, cy, p0 + .621), (cx, cy, p0 + .701), 1.12, 48, bore=.52), (cx, cy, p0 + .66), parent=ps, bevel=0)
    for w in (90, 210, 330):                              # B-96 4-48×1/4
        A.screw("DL_AirRingScrew", .112, .25, (cx + .82 * math.cos(math.radians(w)), cy + .82 * math.sin(math.radians(w)), p0 + .702), (0, 0, -1), "round", through=[rg, pk], into=ps, parent=ps, hh=.07, hd=.20)
    A.screw("DL_AirValve", .125, .30, (cx, cy, p0 + .551), (0, 0, -1), "flat", through=[ps], parent=ps, hd=.25)
    al = add("DL_AirLink", g.ex("y", g.thick([(ex, ez), (cx, p0)], [.42, .42], 0), cy - .09, cy + .09, [g.hcircle(ex, ez, .127), g.hcircle(cx, p0, .127)]),
             (ex, cy, ez), parent=arm)
    A.cut(arm, g.cyl((ex, cy - .10, ez), (ex, cy + .10, ez), .62, 40))         # 臂端的叉口
    A.aim(al, ps, (cx, cy, p0), {"kbd": marks(), "cam": CD})
    A.screw("DL_AirFulcrumScrew", .25, .80, (ex, cy + .40, ez), (0, -1, 0), "fil", through=[arm], parent=arm, hh=.16, hd=.42)
    A.pin("DL_AirPin", .25, (cx, cy - 2.4375 / 2, p0), (cx, cy + 2.4375 / 2, p0), through=[ps], parent=ps, fit=.0005)
    for s in (-1, 1):
        A.add("DL_AirPinCollar", g.cyl((cx, cy + s * .10, p0), (cx, cy + s * .92, p0), .21, 28, bore=.127), (cx, cy + s * .5, p0), parent=ps, bevel=0)
    A.unit("氣墊活塞與連桿", ["DL_AirPiston", "DL_AirLink"], [(0, 0, -2.4), (1, 0, 0)])        # 銷在缸內：先整組往下退出氣缸，氣缸才能從螺絲上放下來
    # 通氣調整片 D-3325：蓋住缸頂的氣孔，推尾端改變開度；中心以 B-217（8-32×1/4）鎖住
    vz = ztop + .251
    vt = add("DL_AirVent", g.cut(g.union(g.cyl((cx, cy, vz), (cx, cy, vz + .06), .40, 40), g.box(cx + .3, cx + .92, cy - .10, cy + .06, vz, vz + .06)), g.cyl((cx + .06, cy + .28, vz - 1), (cx + .06, cy + .28, vz + 1), .06, 20)),
             (cx, cy, vz), parent=cyl, bevel=0)
    A.screw("DL_AirVentScrew", .164, .25, (cx, cy, vz + .061), (0, 0, -1), "round", through=[vt], into=cyl, parent=cyl, hh=.09, hd=.30)
    # 左端止擋：滑座橫桿左端碰到螺絲
    xs = BAR[0] - TR
    xe = FP_X[0]                                          # 面板架左緣（m11）
    st = add("DL_SlideStop", [g.box(xs - .95, xe + .98, FY0 - .32, FY0, ZP - 1.25, ZP - .55), g.box(xs - .95, xs - .45, FY0 - .32, FY1 - .02, ZP - 1.25, ZP + .35)],
             (xs - .5, FY0 - .1, ZP - .9), parent="FR_FacePlate")
    q = (xs - .003 - 1.1875, (bf + bb) / 2, ZP)
    A.screw("DL_SlideStopScrew", .375, 1.1875, q, (1, 0, 0), "set", into=st)          # E-194 是有槽無頭的螺絲（C51-2 p.252）
    A.add("DL_SlideStopNut", g.cut(g.nut_ring((xs - .952, *q[1:]), (-1, 0, 0), .19, .125, .25), g.hole((xs - 2, *q[1:]), (xs, *q[1:]), .1895)), (xs - 1.05, *q[1:]), parent=st, bevel=0)
    q = (xe + .35, FY0 - .32, ZP - .9)                    # E-90 3/8-16×1 1/4：尖端穿出面板背面，模盤護罩讓孔
    A.screw("DL_SlideStopBolt", .375, 1.25, q, (0, 1, 0), "hex", through=[st], into="FR_FacePlate", hh=.25, hd=.5625, parent=st)
    A.cut("FR_MoldDiskShield", g.hole((q[0], FY1 - .3, q[2]), (q[0], FY1 + .5, q[2]), .21))
    A.pin("DL_SlideStopDowel", .1875, (xe + .80, FY0 - .31, ZP - .9), (xe + .80, FY0 + .19, ZP - .9), through=[st, "FR_FacePlate"], parent=st, fit=.001)
    # 長桿頂端的夾板 B-328：蓋住連桿的柱端，兩支 8-32×3/8（C51-2 p.258–259）
    # 長方片 1.2×.42、孔距 .76（p.258 圖版比例）；長桿頂端往上開口的叉只有柱端那一段，所以兩支螺絲都在開口以下
    pc = [at(1 - u / K.DL.LEVER) for u in (.52, 1.28)]
    e0, e1 = at(1 - .30 / K.DL.LEVER), at(1 - 1.50 / K.DL.LEVER)
    pt = add("DL_LeverPlate", g.ex("y", g.thick([e0, e1], [.42, .42], 0), l1 + .002, l1 + .072), (pc[0][0], l1, pc[0][1]), parent=lv, bevel=0)
    for c in pc:
        A.screw("DL_LeverPlateScrew", .164, .375, (c[0], l1 + .072, c[1]), (0, -1, 0), "round", through=[pt], into=lv, parent=pt, hh=.07, hd=.27)
    oil_covers(A, "DL_OilCover", (sx, sz), .5, (-40, 0))    # 前面往左轉，讓間隔楔長桿通過


# ── 升降架與傳送滑座的連鎖（約定 25） ────────────────────────
def _interlock(A):
    dz = (0, 0, -UP)                                      # 升降架件建在下位（正常位置）
    a, b, z0, z1 = TRAIL
    ty0, ty1 = FY0 + .08, FY1 - .362                      # 釋放條的橫緣、鎖扣尾端的 Y 道
    # 釋放條 D-1886（EP31 Fig. 9）：下半是到底的長條（橫緣加前面的立邊，鎖扣尾端由下面伸到橫緣底下），上半空著看得到後面的鍵桿，右端一塊高到滑道頂。
    # 右端 19.92 離貫穿滑道的右端 20.30 還有 .38，滑座只往左走
    w0, w1, zf = FY0 + .004, FY0 + .052, z0 + .13
    tr = A.add("DL_ReleasingBar", g.union(g.ex("y", [(a, z0 + .20), (a + .5, z0), (b, z0), (b, zf), (a + 1.10, zf), (a + 1.0, z1), (a, z1)], w0, ty1),
                                          g.box(a + .5, b, w0, w1, ZP - .44, z0 + .02), g.box(18.80, b, w0, ty1, z0 + .02, 41.04)), (a, (ty0 + ty1) / 2, ZP), parent="DL_SlideBar")
    bb = FY1 - .04                                        # 滑座橫桿背面；螺帽沉在裡面，不碰面板後面的零件
    for x in (a + .30, a + .77):
        p = (x, w0, ZP + .19)
        A.screw("DL_ReleasingBarScrew", .164, .64, p, (0, 1, 0), "flat", through=[tr, "DL_SlideBar"], parent=tr, hd=.28)
        A.cut("DL_SlideBar", g.hole((x, bb - .185, p[2]), (x, bb + 1, p[2]), .188))
        A.add("DL_ReleasingBarWasher", g.cyl((x, bb - .184, p[2]), (x, bb - .144, p[2]), .15, 28, bore=.086), (x, bb - .18, p[2]), parent=tr, bevel=0)
        A.add("DL_ReleasingBarNut", g.cut(g.nut_ring((x, bb - .143, p[2]), (0, 1, 0), .082, .125, .156), g.hole((x, bb - 1, p[2]), (x, bb + 1, p[2]), .084)), (x, bb - .1, p[2]), parent=tr, bevel=0)
    # 鎖扣上下通過的窗
    A.cut("FR_FacePlate", g.box(LT[0] - .70, LT[0] + 1.25, FY0 - 1, FY1 + 1, LT[1] - .3, ZP - .42),
          g.box(LT[0] - .70, LT[0] - .20, FY0 - 1, FY1 + 1, LT[1] - 2.6, LT[1] - .2))
    y0, y1 = FY0 - .21, FY0 - .035
    pw = A.add("DL_Pawl", g.union(*[g.ex("y", q, y0, y1) for q in (PW_BODY, PW_HOOK, PW_LEG, PW_FOOT)], g.cyl((PW[0], y0, PW[1]), (PW[0], FY0 - .01, PW[1]), .17)),
               (PW[0], FY0 - .12, PW[1]), parent="FR_FacePlate", bevel=0)
    A.cut(pw, g.hole((PW[0], y0 - .5, PW[1]), (PW[0], FY0 + .2, PW[1]), .096))
    xc = np.unique(np.concatenate([CD, np.arange(BACK1 - 8, BACK1, .05)]))
    A.drive(pw, "ry", "kbd", pawl_k, marks())
    A.drive(pw, "ry", "cam", pawl_c, xc)
    A.turn(pw, (0, 1, 0))
    A.screw("DL_PawlScrew", .1875, .62, (PW[0], y0 - .005, PW[1]), (0, 1, 0), "fil", into="FR_FacePlate", hh=.10, hd=.30)
    # 彈片：根部鎖在面板架上，尖端壓著 pawl 上緣
    yc = (y0 + y1) / 2
    root = _at(*PW, [(-.90, .47), (-.55, .47), (-.35, .43)])

    def leaf(ang):
        q = K.roty((PW[0] + 1.0, PW[1] + .092), ang, tuple(PW))
        return g.strap([(x, yc, z) for x, z in [*root, (PW[0] + .35, (PW[1] + .35 + q[1]) / 2 + .02), q]], .16, .025, ref=(0, 1, 0))
    lf = A.add("DL_PawlSpring", leaf(0.0), (root[0][0], yc, root[0][1]), parent="FR_FacePlate", bevel=0)
    amax = min(min(pawl_k(float(t)) for t in marks()), min(pawl_c(float(t)) for t in xc))
    for ms, f, xs in (("kbd", pawl_k, marks()), ("cam", pawl_c, xc)):
        A.shape(lf, "up_" + ms, g.Mesh(leaf(amax).v - lf.t, lf.mesh.f, lf.mesh.m))
        A.drive(lf, "key:up_" + ms, ms, lambda t, f=f: f(t) / amax, xs)
    A.fuse("FR_FacePlate", g.box(root[0][0] - .1, root[1][0] - .05, y0, FY0 + .1, root[0][1] - .16, root[0][1] - .015))
    A.touch("DL_PawlSpring", "DL_Pawl", "彈片壓著 pawl", .05)
    # 升降架上的兩件：升降架（G）比本模組晚建立，先直接用 elev_slide 驅動，動作與升降架相同
    zb = PIN_TOP - .733                                   # 線短、座高：升降架在下位時整個座在組字擋塊 AS_Block（Z 34.98）以上
    pin = A.pin("AS_ReleasePin", .125, np.add((PIN_X, PIN_Y, zb), dz), np.add((PIN_X, PIN_Y, PIN_TOP), dz), parent=None, ch=.03)
    # 釋放線 D-87 就是這支銷：上段穿過襯套 D-88，下端坐在調整螺絲 D-4381 上（轉螺絲調高低）
    A.fuse("AS_ElevBack", g.box(PIN_X - .112, PIN_X + .11, FY0 - .268, FY0 - .03, zb - .36, zb + .53).move(*dz))
    A.cut("AS_ElevBack", g.hole(np.add((PIN_X, PIN_Y, zb - .05), dz), np.add((PIN_X, PIN_Y, zb + 1.6), dz), .0635),
          g.hole(np.add((PIN_X, PIN_Y, zb + .10), dz), np.add((PIN_X, PIN_Y, zb + 1.6), dz), .0855))
    A.add("DL_ReleasingWireBushing", g.cyl((PIN_X, PIN_Y, zb + .101), (PIN_X, PIN_Y, zb + .545), .085, 24, bore=.0633).move(*dz), np.add((PIN_X, PIN_Y, zb + .3), dz), parent=pin, bevel=0)
    A.screw("DL_ReleasingWireScrew", .164, .375, np.add((PIN_X, PIN_Y, zb - .377), dz), (0, 0, 1), "set", into="AS_ElevBack", parent=pin)
    f0, f1 = ty0 - .02, ty0 + .14
    body = [g.ex("y", g.thick([tuple(LT), (LT[0] + .30, LT[1] + .52), LT_TAIL], [.34, .24, .12], 0), f0, f1),
            g.ex("y", g.thick([tuple(LT), (LT[0] - .14, LT[1] - 1.05)], [.34, .24], 0), f0, f1), g.ex("y", LT_NOSE, f0, f0 + .34),
            g.cyl((LT[0], FY0 - .22, LT[1]), (LT[0], f1, LT[1]), .11), g.cyl((LT[0], FY0 - .42, LT[1]), (LT[0], FY0 - .20, LT[1]), .05, 24)]      # 前端的細軸插在升降架後板裡
    lt = A.add("AS_ElevLatch", g.union(*body).move(*dz), np.add((LT[0], (f0 + f1) / 2, LT[1]), dz), parent=None, bevel=0)
    A.cut("AS_ElevBack", g.hole(np.add((LT[0], FY0 - .43, LT[1]), dz), np.add((LT[0], FY0 + .3, LT[1]), dz), .0515))
    A.drive(lt, "ry", "kbd", latch, marks())
    A.turn(lt, (0, 1, 0))
    for it in (pin, lt):
        A.drive(it, "z", "kbd", W.elev_slide, marks())
    (lx0, lz0), (lx1, lz1) = LIP[0], LIP[2]
    sbar = A.add("AS_ElevStopBar", [g.box(lx0 - 1.5, lx1, FY1, FY1 + .28, lz1 - .64, lz1), g.box(lx0, lx1, f1 + .02, FY1 + .28, lz0, lz1)],
                 (lx0 - .8, FY1 + .1, lz1), parent="FR_FacePlate")
    for x in (lx0 - 1.2, lx0 - .78):
        A.screw("DL_StopBarScrew", .19, .55, (x, FY1 + .28, lz1 - .34), (0, -1, 0), "fil", through=[sbar], into="FR_FacePlate", hh=.10, hd=.30, parent=sbar)
    A.touch("AS_ElevLatch", "AS_ElevStopBar", "升降架掛在停止條上", .05)
    A.touch("AS_ElevLatch", "DL_ReleasingBar", "trail 壓下鎖扣尾端", .05)
    A.touch("AS_ReleasePin", "DL_Pawl", "銷頂起 pawl", .05)
    A.touch("DL_Pawl", "DL_ShortFingerBlock", "pawl 擋住滑座、送回時被凸起推開", .05)


# ── 傳送通道 ─────────────────────────────────────────────────
def _channel(A):
    a, b = P.X_CHANNEL + .01, P.ELEV_X[0] - .05
    top = ZD + EAR                                        # 間隔楔耳坐在兩板上緣
    lo = ZD - P.BAND_DOWN - .11                           # 長楔下端之下
    zb = lo - 1.26                                        # 兩板的下緣（EP31 Fig. 5 讀 34.31）
    # 外形（C51-2 p.256 D-1477、D-5563，以通道長 6.89 吋定比例；弧的位置與 EP31 Fig. 5 讀值相差 .3 吋以內）：
    # 左下角是一大段弧，讓開夾口架上來的件；前板是挖空的框，後板左端留一支往下的尖角
    rx, rz = 4.15, 3.52                               # 前板弧（四分之一橢圓）的半軸

    def bow(d, x0, z0):
        """離前板弧 d 的曲線：由高度 z0 往左上走到 X＝x0。"""
        e = 2.35 / 2                                      # 超橢圓指數 2.35：照片的弧比橢圓飽滿
        w0, w1 = math.acos(((z0 - zb) / (rz + d)) ** e), math.asin(((x0 - a) / (rx + d)) ** e)
        return [(a + (rx + d) * max(math.sin(w), 0) ** (1 / e), zb + (rz + d) * max(math.cos(w), 0) ** (1 / e)) for w in np.linspace(w0, w1, 32)]
    out = [(b, zb), (b, top), (a, top), *bow(0, a, zb)[::-1]]
    zl, zo = zb + .75, ZD - .40                          # 開口下緣、上緣（上緣留給前軌）
    hole = [*bow(.42, a + 2.79, zl), *[(a + 3.09 - .30 * math.cos(w), zo - .30 + .30 * math.sin(w)) for w in np.linspace(0, math.pi / 2, 8)], (b - .60, zo), (b - .60, zl)]
    dish = [*bow(.30, a + .34, zl), (a + .34, top - .50), (b - .35, top - .50), (b - .35, zl)]
    # 後板左端的垂耳：寬 .5、圓底在頂緣以下 3.64（EP31 Fig. 5：X −1.70…−1.21、底 Z 36.29）
    ends = [(b, zb), (b, top), (a, top), *[(a + x, top - z) for x, z in ((.03, 3.40), (.10, 3.56), (.28, 3.64), (.45, 3.56), (.53, 3.40), (.56, 2.90), (.66, 2.50), (.88, 2.26), (1.36, 2.02), (1.95, 1.92), (2.60, 2.05), (3.35, 2.60), (3.85, 3.35), (4.10, 4.30))], (a + 4.15, zb)]
    y0, y1 = YL - .70, YL - .385
    xr = (a + .31, a + 3.36)                              # 前軌兩支螺絲 D-34（同圖 X −1.43、1.62），頭下有小凸台
    bk =A.add("DL_ChannelBack", g.union(g.ex("y", ends, YL + .385, FY0), g.common(g.box(a, b, YL + .297, YL + .40, ZD - .60, ZD - .30), g.ex("y", ends, YL, FY0))), (0, YL + .6, ZD), parent="FR_FacePlate")
    fr = A.add("DL_ChannelFront", g.cut(g.union(g.ex("y", out, y0, y1), g.box(a, b, YL - .40, YL - .297, ZD - .60, ZD - .30), g.box(2.62, 5.0, y0, YL + .383, zb, zb + .73), *[g.cyl((x, y0 - .10, ZD - .15), (x, y0 + .2, ZD - .15), .20, 28) for x in xr]),
                                        g.ex("y", g.ccw(hole), y0 - 1, YL - .2), g.ex("y", g.ccw(dish), y0 - 1, y0 + .10)), (0, YL - .5, ZD), parent="FR_FacePlate")
    # 前板 E-38 3/8-16×7/8 與定位銷 D-572：由下緣的實心腳鎖過後板進面板；後板 E-100 3/8-16×3/4 兩支
    A.fuse("FR_FacePlate", g.box(3.1, 4.85, FY0, FY1, zb - .02, ZD - 1.2))
    q = (3.60, FY0 - .60, zb + .37)
    A.cut(fr, g.cyl((q[0], y0 - 1, q[2]), q, .30, 32))
    A.screw("DL_ChannelFrontScrew", .375, .875, q, (0, 1, 0), "fil", through=[fr, bk], into="FR_FacePlate", parent=fr, hh=.22, hd=.5625)
    A.pin("DL_ChannelFrontDowel", .1875, (4.55, FY0 - .60, q[2]), (4.55, FY0 + .2125, q[2]), through=[fr, bk, "FR_FacePlate"], parent=bk, fit=.001)
    A.cut(fr, g.hole((4.55, y0 - 1, q[2]), (4.55, FY0 - .5, q[2]), .0955))
    for x, z in ((a + 3.55, top - 2.04), (b - .85, top - 3.99)):
        A.screw("DL_ChannelScrew", .375, .75, (x, YL + .385, z), (0, 1, 0), "fil", through=[bk], into="FR_FacePlate", parent=bk, hh=.18, hd=.5625, seat=.20)
    # 後板的刻度窗 D-5767（C51-2 p.256 D-5769）：小框加兩支鉚入的 D-5768
    (xs, zs), ys = (b - 1.90, top - 3.82), YL + .385
    st = A.add("DL_ScaleSight", g.ex("y", g.rrect(xs - .46, zs - .42, xs + .46, zs + .42, .10), ys - .05, ys - .001, [g.rrect(xs - .30, zs - .24, xs + .30, zs + .24, .04)[::-1]]), (xs, ys, zs), parent=bk, bevel=0)
    A.cut(bk, g.box(xs - .22, xs + .22, ys - 1, ys + .12, zs - .16, zs + .16))
    for x in (xs - .385, xs + .385):
        A.screw("DL_ScaleSightScrew", .07, .18, (x, ys - .051, zs), (0, 1, 0), "round", through=[st], into=bk, parent=st, hh=.035, hd=.12)
    for it, y0, y1, nm in ((fr, YL - .384, YL - .297, "DL_ChannelRailFront"), (bk, YL + .297, YL + .384, "DL_ChannelRailBack")):
        A.add(nm, g.box(a + .003, b - .003, y0, y1, ZD - .30, ZD - .003), (0, (y0 + y1) / 2, ZD - .15), parent=it)
    for x in xr:
        A.screw("DL_ChannelRailScrew", .164, .50, (x, YL - .80, ZD - .15), (0, 1, 0), "fil", through=[fr], into="DL_ChannelRailFront", parent=fr, hh=.10, hd=.27)
    A.add("DL_AligningPiece", g.ex("x", g.fillet([(YL + .50, top), (FY0, top), (FY0, top + .345), (YL + .64, top + .345), (YL + .50, top + .205)], [0, 0, 0, .03, .03]), a, a + 1.0),
          (a, YL + .6, top), parent=bk)


# ── 第一升降臂：滑座與夾板 ───────────────────────────────────
FX = (P.X_JAW[0], P.X_JAW[1] - .40)                   # 滑座左右緣＝導條所在
XC = (FX[0] + FX[1]) / 2                              # 滑座中心＝連桿、長桿中心
S_LOW, S_TOP = min(K.FE.s(t) for t in range(361)), max(K.FE.s(t) for t in range(361))
SI = K.FE.SLIDE_PIN0[0] - .23                         # 滑座內面 Y（夾口架前面之前 .48）
SO = SI - .26                                         # 滑座外面 Y
VF = SI + .48                                         # 夾口架前面 Y
SI_LOW = K.FE.SLIDE_PIN0[1] + S_TOP - .5              # 夾口架直槽上緣（連桿上端銷在移轉高度之下）
BODY = .50                                            # 滑座中段隆起的高度：C52 p.4 斜視圖約 .6–.7，這裡留 .04 給後面的落條盤 TR_Galley（Y −21.93）
WIN_LOW = 4.75                                        # 開窗下緣（連桿上端銷以上）：照片、圖版都是 2.45；推鉛條凸輪片 TR_SlugCam（07）的兩支螺絲還在 4.32，等它依照片移到 .93 再放低
GIB_HI = (P.Z_CAP - 1.97, P.Z_CAP - .64)              # 上導條的高度：鎖在夾口蓋前面（EP31 Fig. 5 #24），上緣讓開 em 刻度尺
GIB_LO = (P.Z_CAP - 15.57, P.Z_CAP - 14.42)                         # 下導條的高度：鎖在夾口架下橫檔（Z 19.0–20.3）前面
STOP_AT = (XC + 1.60, SI + .06)                       # 止擋塊固定螺絲 E-90 的 X、Y（右腿下端）
STOP_UP = (XC + 2.18, SI + .31)                     # 止擋調整螺絲 BB-175 的 X、Y
CZ = P.Z_CAP - S_LOW                                 # 滑座在傳送高度時，夾口蓋頂相對滑座的高度
JAW_LEVER = (YL - .70, ZD + .95)                      # duplex rail 桿的支點 (Y, Z)
JAW_LEVER_TOP = 1.16                                  # 桿上端到支點：到前夾板頂下一點點
JAW_TOP = 2.21                                        # 夾板頂離字模底：LMP Fig. 1-10
JAW_TOP_B = ZP - .25 - ZD - .02                       # 後夾板頂：傳送滑座的指座（下緣 ZP−.25）要從上面走過
FJ_FRONT = .30 + 11 / 16                              # 前夾板前面離字模中心面（厚 11/16，LMP Fig. 1-10）
FJ_LOW = .94                                          # 前夾板下段的前面：夾口蓋後緣在 .95
FE_LEVER_X = (P.X_JAW[0] + .45, P.X_JAW[1] - .20)     # 兩支桿的 X
JAW_TURN = 5.0                                        # 退開時的轉角
JAW_AT = .45                                          # 到移轉高度前多少開始推開


def duplex(t):
    """duplex rail 桿的轉角：升到移轉高度前 .45 吋起，上端被移轉通道上的塊推向後，下端把軌往前帶開。"""
    u = (K.FE.s(t) - (S_TOP - JAW_AT)) / JAW_AT
    return -JAW_TURN * min(max(u, 0.0), 1.0)


# 行擋塊右面：STOP_R 為移轉桿推到的右端（正常位置），STOP_LX 為長指推到的左端
FINGER_UP = -.33                                      # 移轉手指上段右面，相對手指右面
STOP_L = .19                                          # 行擋塊的長度（X）
STOP_TAIL = 6.90                                      # 右端擋塊右面到左端彎頭 C：目錄圖版與夾板同比例約 6.2，移轉桿反推約 7
STOP_R = P.X_TRF_FINGER + FINGER_UP + STOP_L + .002 + K.TR.s(T1B)
STOP_LX = XL - TR - .60


def stop_k(t):
    """kbd 段：長指左面的斜面推著行擋塊往左。"""
    return min(0.0, XL - .60 - left_k(t) - STOP_R)


def stop_c(t):
    """cam 段：移轉第一行程時，移轉桿 E-3839 的爪推著行擋塊的彎頭往右，之後靠摩擦停在右端。"""
    f = P.X_TRF_FINGER + FINGER_UP + STOP_L + .002
    return max(0.0, f + K.TR.s(min(t, T1B)) - STOP_LX)


def _cross(f, xs):
    """開始動作的那一點：在相鄰取樣點之間找 f 由 0 變非 0 的時刻。"""
    for a, b in zip(xs[:-1], xs[1:]):
        if f(float(a)) == 0.0 and f(float(b)) != 0.0:
            for _ in range(40):
                m = (a + b) / 2
                a, b = (m, b) if f(float(m)) == 0.0 else (a, m)
            return [a]
    return []


def _fe_knots():
    """第一升降行程的取樣點，加上 duplex 開始與結束的時刻。"""
    f = np.arange(0, 360.01, .05)
    s = np.array([K.FE.s(float(t)) - (S_TOP - JAW_AT) for t in f])
    i = np.nonzero(np.sign(s[1:]) != np.sign(s[:-1]))[0]
    near = np.concatenate([f[j] + np.arange(-.1, .21, .02) for j in i])          # 起動的轉角前後加密
    return np.unique(np.concatenate([CF, f[i], f[i + 1], near, np.arange(FE_TOP - 23, FE_TOP + 4, .25), np.arange(FE_DOWN - 1, FE_DOWN + 15, .25)]))


LEG_END = -7.65                                      # 滑座腿端相對連桿上端銷的高度


def _first_slide(A):
    add = A.add
    x0, x1 = FX
    py, pz = K.FE.SLIDE_PIN0
    # E-4249 是一件長鑄件（C52 p.4、EP31 Fig. 5 #13、LINE49）。高度都由連桿上端銷量起，圖版與照片一致：
    # 頂 +23.2、指槽 +12.57…13.87、開窗 +2.45…6.88、兩腿之間的開口由 −.42 往下、腿端 −7.65
    top, low = ZD + 2.28, pz + LEG_END
    bx, by = 1.67, SO - BODY                             # 中間隆起的半寬、前面
    body = g.common(g.ex("x", [(SO + .05, top), (by, top), (by, pz + 8.3), (SO - .02, pz + 7.5), (SO + .05, pz + 7.5)], XC - bx, XC + bx), g.ex("y", g.rrect(XC - bx, pz + 7, XC + bx, top, .50), SO - 2, SO + 2))
    zp, hp = pz + 12.57, 1.30                             # 指槽：上緣直、往下是一段圓弧斜出來，兩下角半徑約 .45
    scoop = [(by + .40 * math.cos(w), zp + .85 - .85 * math.sin(w)) for w in np.linspace(math.pi / 2, 0, 10)]
    grip = g.common(g.ex("x", g.ccw([(by - .3, zp), *scoop, (by + .40, zp + hp), (by - .3, zp + hp)]), XC - 1.36, XC + 1.36),
                    g.ex("y", g.fillet([(XC - 1.36, zp), (XC + 1.36, zp), (XC + 1.36, zp + hp), (XC - 1.36, zp + hp)], [.45, .45, .22, .22]), SO - 2, SO + 2))
    ears = [g.box(XC + s * .45 - .205, XC + s * .45 + .205, SO, py + .28, pz - .30, pz + .502) for s in (-1, 1)]
    ex, ey = STOP_AT
    boss = (ex - .35, ex + .27, SO, ey + .32, low, low + 1.25)      # 右腿背面的凸台：止擋塊 E-792 由下面鎖上來
    # 右肋上的加工座（C52 p.4：開窗右側的長條座，兩個孔；EP31 Fig. 5 看得到它的側影 Z 21–24）
    lug = g.ex("x", [(SO + .05, pz + 2.5), (SO - .26, pz + 2.9), (SO - .26, pz + 5.7), (SO + .05, pz + 6.1)], XC + 1.47, XC + 1.80)
    sl = add("DL_FESlide",
             [g.ex("y", g.fillet([(x0, low), (x1, low), (x1, top), (x0, top)], .12), SO, SI), body, *ears, g.box(*boss), lug,
              g.box(x0 + .02, x1 + .38, SO, YL - FJ_FRONT - .002, CZ + .04, CZ + .98)],
             (XC, SI, ZD), parent=None, minus=[g.ex("y", g.rrect(XC - 1.02, pz + WIN_LOW, XC + 1.02, pz + 6.88, .42), SO - 1, SI + 1), g.ex("y", g.rrect(XC - 1.1, low - 1, XC + 1.1, pz - .42, .35), SO - 1, SI + 1), grip,
                                               *[g.box(XC + s * 1.61 - .11, XC + s * 1.61 + .11, SO - 1, SO + .10, low - 1, pz + 7.2) for s in (-1, 1)]],
             cast=dict(fillet=.12, round_=.05, voxel=.09))
    # 背面加工面，留下連桿的耳與止擋塊的凸台
    back = g.cut(g.box(x0 - .5, x1 + .5, SI, VF + .8, low - 1, CZ - .5), g.box(XC - .70, XC + .70, SI - 1, VF + 1, pz - .36, pz + .56), g.box(boss[0] - .04, boss[1] + .02, SI - 1, VF + 1, low - 2, boss[5] + .06))
    A.cut(sl, *[g.cyl((XC + 1.64, SO - .5, z), (XC + 1.64, SO + .05, z), .08, 20) for z in (pz + 3.7, pz + 4.9)])
    A.cut(sl, back, g.hole((XC - 1, py, pz), (XC + 1, py, pz), .1885),
          g.box(XC - .245, XC + .245, py - .37, py + .6, pz - .6, pz + .60), g.box(x0 - .5, x1 + .5, SI, YL + 1, CZ - 1, CZ + .035),
          g.box(x0 - .5, x1 + .5, YL - FJ_FRONT - .002, YL + 1, CZ - 1, CZ + 2), g.box(boss[0] - .2, x1 + .2, SO - .2, SI + 1, low - 1, low))
    A.drive(sl, "z", "cam", K.FE.s, CF)
    # 中央止擋螺絲 E-429（1/2-12 有槽、無頭）與鎖緊螺帽 E-430：下端坐在夾口蓋頂
    yc = YF - 1.55
    A.screw("DL_FECenterScrew", .5, 1.32, (XC, yc, CZ + 1.32), (0, 0, -1), "set", into=sl)
    A.cut(sl, g.cyl((XC, yc, CZ + .98), (XC, yc, CZ + 2), .48, 32))
    A.add("DL_FECenterScrewNut", g.cut(g.nut_ring((XC, yc, CZ + .981), (0, 0, 1), .25, .1875, .34375), g.hole((XC, yc, CZ), (XC, yc, CZ + 2), .2515)), (XC, yc, CZ + 1.07), parent=sl, bevel=0)
    A.touch("DL_FECenterScrew", "JU_ViseCap", "滑座坐在夾口蓋上", .05)
    # 前夾板（LMP Fig. 1-10，厚 11/16）：下段托鑄造面，中段的唇托前上耳，再上面是間隔楔耳的槽；下緣的溝裝 duplex rail
    a, b = P.X_JAW
    jaw = lambda s, *q: g.ex("x", [(YL + s * y, ZD + z) for y, z in q], a, b)
    slot = [(.386, .984), (.386, EAR - .0015), (.48, EAR - .0015), (.48, EAR + .145), (.386, EAR + .145), (.386, 1.50), (.305, 1.50)]
    cap = CZ - ZD + .035                                  # 這個高度以下的前面退進，鑄造位置時才不碰夾口蓋的後緣
    fj = add("DL_FEJawFront", jaw(-1, (FJ_LOW, -.138), (.385, -.138), (.385, .86), (.315, .93), (.315, .981), *slot, (.305, JAW_TOP), (FJ_FRONT, JAW_TOP), (FJ_FRONT, cap), (FJ_LOW, cap)), (XC, YL - .6, ZD), parent=sl)
    for x in (XC - .92, XC + .92):
        # 沿 Y 鎖住前夾板；頭部上方的開口袋給扳手。X 讓開中央止擋螺絲與安全停機螺絲的座（05），螺絲才能退出後往上拿
        A.cut(sl, g.box(x - .40, x + .40, YL - 2.72, YL - 1.42, CZ + .20, CZ + 1.5))
        A.route(A.screw("DL_FEJawScrew", .375, 1.0, (x, YL - 1.42, CZ + .60), (0, 1, 0), "fil", through=[sl], into=fj, hh=.25, hd=.5625, parent=sl), [(0, -1.03, 0), (0, 0, 1)])
    # 後夾板：唇托住後上耳；其下留給鑄模
    q = YF
    bj = add("DL_FEJawBack", jaw(1, (.315, .933), (.51, .933), (.51, 1.09), (.571, 1.15), (.571, JAW_TOP_B), (.305, JAW_TOP_B), *slot[::-1], (.315, .981)), (XC, q + .2, ZD + 1.2), parent=sl)
    # 左端隔塊把前後夾板連起來
    # 俯視為 U 形，開口朝右：移轉手指停在 U 形裡，升起時不相碰，之後往右走
    xs = a - 1.12
    sp = add("DL_FESeparatingBlock", [g.box(xs, xs + .34, YL - FJ_LOW, YL + .571, ZD + 1.10, ZD + 1.55), g.box(xs, a - .002, YL - FJ_LOW, YL - .48, ZD + 1.10, ZD + 1.55),
                                      g.box(xs, a - .002, YL + .386, YL + .571, ZD + 1.10, ZD + 1.55)],
             (a, YL, ZD + 1.3), parent=sl)
    A.fuse(sl, g.box(xs, x0 + .9, SO + .02, YL - 1.10, CZ + .32, CZ + .98), g.box(xs, a - .012, YL - 1.3, YL - .50, CZ + .32, CZ + .98))
    A.cut(sl, g.box(xs - .1, a + .02, YL - FJ_FRONT - .002, YL + .5, CZ - .3, ZD + 1.552), g.box(xs - .1, x0 + .016, SO - .5, YL + .5, CZ - .3, CZ + .305))
    A.screw("DL_SeparatingBlockScrew", .19, .85, (xs + .17, YL - .72, CZ + .98), (0, 0, -1), "fil", through=[sl], into=sp, hh=.10, hd=.30, parent=sl)
    for y, z in ((YL - .72, ZD + 1.18), (YL + .479, ZD + 1.185)):
        A.screw("DL_JawEndScrew", .086, 1.45, (xs, y, z), (1, 0, 0), "flat", through=[sp], into=fj if y < YL else bj, parent=sp, hd=.15)
    # 行擋塊：在前夾板的槽內滑動；傳送時被長指推到左邊，移轉時被移轉桿（08）推回右端。中央 V 口讓開中間齒條
    # 只有前半：後半會碰到鑄模蓋；左夾口在下面（Z_CAST 以上約 .75）
    s = g.ex("x", [(YL - .37, ZD + 1.02), (YL - .135, ZD + 1.02), (YL - .25, ZD + 1.21), (YL - .25, ZD + EAR + .135), (YL - .465, ZD + EAR + .135), (YL - .465, ZD + EAR + .002), (YL - .37, ZD + EAR + .002)], STOP_R - STOP_L, STOP_R)
    # 長條尾端由夾板左端伸出去（C52 p.2 E-5882 的長條與左端彎頭），移轉桿 E-3839 從左邊推彎頭
    xl = STOP_R - STOP_TAIL
    st = add("DL_FELineStop", g.union(s, g.box(xl, STOP_R, YL - .465, YL - .400, ZD + EAR + .010, ZD + EAR + .133), g.box(xl, xl + .08, YL - .465, YL - .30, ZD + EAR + .010, ZD + EAR + .133)),
             (STOP_R, YL, ZD + 1.2), parent=fj, bevel=0)
    A.cut(sp, g.box(xs - 1, a + 1, YL - .475, YL - .375, ZD + EAR - .004, ZD + EAR + .148))
    A.drive(st, "x", "kbd", stop_k, np.unique(np.concatenate([marks(), _cross(stop_k, marks())])))
    ks = np.arange(T1A, T1B + 1, .25)
    c0 = _cross(stop_c, ks)[0]      # 移轉桿剛碰到彎頭的角度：前後加密，曲線才不會把起動的轉角磨圓
    A.drive(st, "x", "cam", stop_c, np.unique(np.concatenate([CF, ks, c0 + np.array([-.01, 0, .005, .01, .02, .04, .08, .15])])))
    A.touch("DL_FELineStop", "DL_FEJawFront", "行擋塊在前夾板的槽內滑動", .02)
    # duplex rail：下前耳坐在上面；桿與彈簧
    kn = _fe_knots()
    ly, lz = JAW_LEVER
    r0, r1 = YL - .80, YL - .30
    rail = add("DL_FEDuplexRail", g.box(a + .002, b - .002, r0, r1, ZD - .075, ZD - .003), (XC, YL - .4, ZD - .04), parent=fj)
    A.cut(fj, g.box(a - 1, b + 1, r0 - .095, YL, ZD - .077, ZD - .001))
    zr = ZD - .039                                        # 軌厚的中央
    arm = lz - zr
    A.drive(rail, "y", "cam", lambda t: arm * math.sin(math.radians(duplex(t))), kn)
    for i, x in enumerate(FE_LEVER_X):
        lv = add("DL_FEDuplexLever", g.ex("x", g.thick([(ly, zr + .012), (ly, lz), (ly, lz + JAW_LEVER_TOP)], [.09, .20, .12], 0), x - .06, x + .06), (x, ly, lz), parent=fj)
        A.cut(lv, g.hole((x - 1, ly, lz), (x + 1, ly, lz), .0485))
        A.drive(lv, "rx", "cam", duplex, kn)
        A.turn(lv, (1, 0, 0))
        # 上半加寬：移轉通道上的操作塊由這裡進來推桿的上端
        A.cut(fj, g.box(x - .068, x + .068, ly - .16, ly + .19, ZD - .078, ZD + 3), g.box(x - .125, x + .125, ly - .345, ly + .19, ZD + 1.45, ZD + 3))
        A.cut(sl, g.box(x - .13, x + .13, ly - .36, ly + .24, CZ - .1, CZ + 2))
        if i:                                             # 右側操作塊的橫臂由夾板右端外面伸進來：凹口往右開
            for q in (fj, sl):
                A.cut(q, g.box(x, b + 1, ly - .36, ly - .08, lz + JAW_LEVER_TOP - .44, ZD + 3))
        A.cut(rail, g.ex("x", [(ly - .049, ZD - .2), (ly + .049, ZD - .2), (ly + .054, ZD + .1), (ly - .054, ZD + .1)], x - .066, x + .066))
        A.pin("DL_FEDuplexLeverPin", .094,(x - .19, ly, lz), (x + .19, ly, lz), through=[fj], parent=fj)
        A.cut(fj, g.hole((x, ly, lz), (b + .1 if i else a - .1, ly, lz), .049))      # 銷由夾板端面裝入
        xq = x + (.45 if not i else -.45)
        sg = A.spring("DL_FEDuplexSpring", fj, (xq, YL - .915, zr), rail, (xq, r0 + .10, zr), .040, .008, 10, {"cam": kn}, ends="closed")
        if i:                                             # 兩支相同，共用網格
            sg.mesh = A["DL_FEDuplexSpring_001"].mesh
        A.cut(fj, g.hole((xq, YL - .915, zr), (xq, YL - .4, zr), .034))
        A.cut(rail, g.box(xq - .027, xq + .027, r0 - .1, r0 + .10, ZD - .2, ZD + .1))        # 軌只厚 .072：彈簧座做成上下貫通的槽，彈簧由前夾板的孔導引
    A.touch("DL_FEDuplexRail", "MG_Matrix", "下前耳坐在 duplex rail 上", .02)
    A.touch("DL_FEDuplexLever", "DL_FEDuplexRail", "桿端在軌的槽內", .05)


def _first_gibs(A):
    """四塊短導條（C52 p.4 E-819、E-2043；EP31 Fig. 5 #24）：各一支螺絲。前唇壓住滑座邊、後條墊在滑座後面；上面兩塊鎖在夾口蓋、下面兩塊鎖在夾口架下橫檔。"""
    x0, x1 = FX
    f = "JU_ViseFrame"
    for part, side, (z0, z1), base, yb in (("DL_FEGibUpperR", 1, GIB_HI, "JU_ViseCap", SI + .28), ("DL_FEGibLowerR", 1, GIB_LO, f, VF), ("DL_FEGibL", -1, GIB_HI, "JU_ViseCap", SI + .28), ("DL_FEGibL", -1, GIB_LO, f, VF)):
        e = x1 if side > 0 else x0

        def bx(p, q, y0, y1):
            u, v = sorted((e + side * p, e + side * q))
            return g.box(u, v, y0, y1, z0, z1)
        ys = SO + .10                                     # 螺絲座面：外半部比壓唇低一階
        lip = -.08 if side < 0 and base == f else -.26    # 左下導條的前唇較短：推鉛條的滑片 TR_SlugOneWay（07）由旁邊掃過
        it = A.add(part, g.union(bx(.005, .84, ys, yb), bx(.005, .20, SO - .20, yb), bx(lip, .20, SO - .20, SO - .005), bx(-.26, .20, SI + .005, yb)),(e, SI, (z0 + z1) / 2), parent=base, bevel=.03)
        x, zc = e + side * .50, (z0 + z1) / 2
        if base == f:                                     # 下橫檔的前面比夾口架上部退後 .25
            A.pad(f, (e + side * .29, yb, zc), (0, -1, 0), (1.12, z1 - z0), .35, sides=(1, 0, 0))
        A.add("DL_FEGibWasher", g.cyl((x, ys - .001, zc), (x, ys - .041, zc), .24, 32, bore=.162), (x, ys, zc), parent=it, bevel=0)
        lift = .083 if side < 0 and base != f else .042   # 左上這支還壓著填片軸的吊片 E-1649
        A.screw("DL_FEGibScrew", .3125, .875, (x, ys - lift, zc), (0, 1, 0), "fil", through=[it], into=base, hh=.18, hd=.50, parent=it)
    # 填片 E-1480（C52 p.6–7；LMP p.114–117；EP31 Fig. 5 #26）：鉸座 E-1479 以兩支 G-274 鎖在夾口蓋頂（EP5 步驟 49b），
    # 前後向的軸 E-1564 前端是旋鈕 E-2837，由吊片 E-1649 掛在左上導條的螺絲上。厚 .218 的長片 E-1475 平時往左翻平在蓋上；
    # 換大字模時轉半圈，墊到中央止擋螺絲底下。滑座在下位時左翼底面離蓋頂只有 .305，所以全部壓在 .29 以內
    cp, zt = "JU_ViseCap", P.Z_CAP
    xk, zk = x0 - .40, zt + .155                          # 軸：照片 X −7.58、Z 34.89
    hb = A.add("DL_FEFillingHinge", g.box(xk - 1.55, xk + .20, -19.50, -18.95, zt + .001, zt + .285), (xk - .7, -19.2, zt), parent=cp, bevel=.01)
    for x in (xk - 1.30, xk - .82):                       # G-274 8-32×3/8：頭沉在座裡
        A.screw("DL_FEFillingHingeScrew", .164, .375, (x, -19.22, zt + .285), (0, 0, -1), "fil", through=[hb], into=cp, parent=hb, hh=.08, hd=.28, seat=.09)
    fp = A.add("DL_FEFillingPiece", g.union(g.box(xk - 2.35, xk - .03, -18.55, -18.0, zt + .012, zt + .230), g.cyl((xk, -18.55, zk), (xk, -18.0, zk), .135, 32)), (xk, -18.3, zk), parent=hb, bevel=0)
    fs = A.pin("DL_FEFillingStud", .15, (xk, -21.72, zk), (xk, -18.0, zk), through=[fp, hb], parent=hb)
    A.add("DL_FEFillingKnob", g.cyl((xk, -21.74, zk), (xk, -21.50, zk), .33, 40, ch=.04, bore=.0755), (xk, -21.6, zk), parent=fs, bevel=0)
    zg = sum(GIB_HI) / 2
    ys = SO + .10 - .0415
    A.add("DL_FEFillingSupport", g.ex("y", g.thick([(xk, zk), (x0 - .50, zg)], [.32, .34], 0), ys - .040, ys, [g.hcircle(xk, zk, .078), g.hcircle(x0 - .50, zg, .165)]), (xk, ys, zk), parent=hb, bevel=0)
    # 上位止擋（LMP p.112「滑座右下端的方頭調整螺絲頂到夾口架」）：止擋塊 E-792 以 E-90、定位銷 B-338 鎖在右腿下端，BB-175 朝上，滑座升到移轉高度時頂到夾口架下橫檔的凸耳
    sl, low = "DL_FESlide", K.FE.SLIDE_PIN0[1] + LEG_END
    (ex, ey), (ux, uy) = STOP_AT, STOP_UP
    zl = GIB_LO[0] - .15                                  # 凸耳底面
    A.fuse(f, g.box(ux - .24, ux + .24, SI + .04, VF + .40, zl - .04, zl + .55))
    A.cut(f, g.box(ux - .5, ux + .5, SI - .2, VF + .2, zl - .4, zl), g.box(ux - .6, ux + .5, SI - .3, SI + .04, zl - .2, zl + .8))
    tip, zb = zl - S_TOP - .002, low - .45
    dx, dy = ex + .25, SI - .125                          # 定位銷：在腿的板厚內
    st = A.add("DL_FEStop", g.ex("z", g.hull_circles([(ex, ey, .30), (ux, uy, .30), (dx, dy, .12)]), zb, low - .001), (ex, ey, low), parent=sl, bevel=.03)
    A.add("DL_FEStopWasher", g.cyl((ex, ey, zb - .001), (ex, ey, zb - .095), .27, 32, bore=.195), (ex, ey, zb), parent=st, bevel=0)
    A.screw("DL_FEStopBolt", .375, 1.25, (ex, ey, zb - .096), (0, 0, 1), "hex", through=[st], into=sl, parent=st, hh=.25, hd=.5625)
    A.pin("DL_FEStopDowel", .15625, (dx, dy, zb + .02), (dx, dy, zb + .895), through=[st, sl], parent=st, fit=.0005)
    A.screw("DL_FEStopScrew", .375, 1.5, (ux, uy, tip - 1.5), (0, 0, 1), "sq", into=st, parent=st, hh=.25, hd=.50)
    A.add("DL_FEStopScrewNut", g.cut(g.nut_ring((ux, uy, low + .001), (0, 0, 1), .19, .25, .25), g.hole((ux, uy, low - 1), (ux, uy, low + 1), .189)), (ux, uy, low + .1), parent=st, bevel=0)


def _first_lever(A):
    from .m11_frame import FE_BRG
    add = A.add
    (fy, fz), (py, pz), (sy, szz) = P.FE_SHAFT, K.FE.PIN0, K.FE.SLIDE_PIN0
    xa, xb = P.FE_SHAFT_X
    sh = add("DL_FELeverShaft", g.cyl((xa, fy, fz), (xb, fy, fz), P.SHAFT_D["fe"] / 2, 64, ch=.05), (XC, fy, fz), parent=None)
    A.drive(sh, "rx", "cam", K.FE.lever, CF)
    A.turn(sh, (1, 0, 0))
    r = P.SHAFT_D["fe"] / 2 + .002
    # 轂是長套管（EP31 Fig. 1 #14，C52 p.4 BB-276）：照片 X −15.65…−.40、外徑約 2.5–2.9；右端讓開同軸的推出桿轂（07，X −1.55 起）
    hx = (-15.60, -1.62)
    # 套管左端往上的臂（EP31 Fig. 1、C52 p.4）：先往左斜出，臂頂凸台在凸輪 1 右邊，輔助桿就鎖在這裡。
    # at(x, 徑向, 往前) 以臂的中心線為準；臂頂中心由 Fig. 1 在 (Y 16.15, Z 18.03)，離軸 8.4
    RA = math.hypot(16.15 - fy, 18.03 - fz)
    ua = ((16.15 - fy) / RA, (18.03 - fz) / RA)
    at = lambda x, q, t=0.0: (x, fy + q * ua[0] - t * ua[1], fz + q * ua[1] + t * ua[0])
    OCT = [(1, .5), (.6, 1), (-.6, 1), (-1, .5), (-1, -.5), (-.6, -1), (.6, -1), (1, -.5)]
    # 長桿：由軸往前，經底座前窗、夾口架軸下方，再上彎到連桿下端
    vy, vz = P.VISE_SHAFT
    dip = vz - 8.75
    path = [(fy, fz), (fy - 6.0, fz - .5), (fy - 17.5, fz - 1.9), (vy + 4.6, dip + 1.3), (vy + .4, dip), (vy - 2.9, dip + .7), (py, pz)]
    lv = add("DL_FELever", [g.ex("x", g.thick(path, [2.1, 1.9, 1.8, 1.6, 1.4, 1.2, .62], 3), XC - .36, XC + .36),
                            g.cyl((hx[0], fy, fz), (hx[1], fy, fz), 1.30), g.cyl((XC - .45, py, pz), (XC + .45, py, pz), .34),
                            g.loft([[at(x + a * hw, q, b * ht) for a, b in OCT] for q, x, hw, ht in ((.6, -15.05, .42, .66), (1.7, -15.35, .38, .64), (4.6, -16.36, .32, .60), (6.5, -16.36, .32, .60), (7.3, -15.92, .37, .60), (RA, -15.87, .40, .62))]),     # r 4.6–6.5 讓開後踏板支桿的套座與螺栓頭（到 X −15.98）
                            g.cyl(at(-16.34, RA), at(-15.44, RA), .72, 40)],
             (XC, fy, fz), parent=sh, cast=dict(fillet=.22, round_=.08, voxel=.10))
    A.cut(lv, g.hole((hx[0] - 1, fy, fz), (hx[1] + 1, fy, fz), r), g.box(XC - .24, XC + .24, py - .8, py + .42, pz - .42, pz + 1.0),
          g.hole((XC - 1, py, pz), (XC + 1, py, pz), .1895))
    # 底座：軸全長的通孔，以及長桿擺動經過圓筒壁的直槽（套管在敞開的井裡與左後臂右邊，不必再切）
    # 槽是長桿輪廓在實際擺角內掃過的範圍，四周留 .10
    slot = g.thick(path[:4], [2.3, 2.1, 2.0, 1.8], 3)
    lo, hi = min(map(K.FE.lever, CF)), max(map(K.FE.lever, CF))
    A.cut("FR_Base", g.hole((xa - .5, fy, fz), (xb + .5, fy, fz), r + .03),
          *[g.ex("x", g.ccw([K.rot(q, w, (fy, fz)) for q in slot]), XC - .48, XC + .48) for w in np.linspace(lo, hi, 12)])
    # 夾口架：連桿在移轉高度往後擺時的直槽
    A.cut("JU_ViseFrame", g.box(XC - .62, XC + .62, VF - .5, VF + 1.16, P.VISE_SHAFT[1] + 3.0, SI_LOW))
    # 連桿：下眼螺栓銷在長桿上，管與上眼螺栓跟著它；緩衝彈簧在管內
    L = K.FE.LINK
    e0 = add("DL_FEEyeboltLower", g.union(g.cyl((XC - .235, py, pz), (XC + .235, py, pz), .32, 40), g.cyl((XC, py, pz + .1), (XC, py, pz + 6.0), .165),
                                          g.nut_ring((XC, py, pz + .92), (0, 0, 1), .17, .26, .36)), (XC, py, pz), parent=lv, bevel=0)
    A.cut(e0, g.hole((XC - 1, py, pz), (XC + 1, py, pz), .1895))
    zb, zt = pz + 1.20, pz + L - 1.05
    tb = add("DL_FELinkTube", g.cut(g.cyl((XC, py, zb), (XC, py, zt), .52, 48, ch=.05), g.hole((XC, py, zb - .1), (XC, py, zt - .55), .415, 40)), (XC, py, pz + 4), parent=e0)
    A.fuse(e0, g.cyl((XC, py, zb + .004), (XC, py, zb + .295), .413, 40))      # 管的下塞（螺紋鎖入）：旋下後彈簧由下端取出
    e1 = add("DL_FEEyeboltUpper", g.union(g.cyl((XC - .235, sy, szz), (XC + .235, sy, szz), .32, 40), g.cyl((XC, sy, szz - 1.70), (XC, sy, szz - .1), .185),
                                          g.nut_ring((XC, sy, szz - 1.03), (0, 0, 1), .17, .24, .36)), (XC, sy, szz), parent=tb, bevel=0)
    A.cut(tb, g.hole((XC, py, zt - .7), (XC, py, zt + .2), .187))
    A.cut(e1, g.hole((XC - 1, sy, szz), (XC + 1, sy, szz), .1895))
    A.spring("DL_FELinkSpring", e0, (XC, py, zb + .297), tb, (XC, py, zb + 5.05), .563, .187, 21, {}, ends="closed")
    A.aim(e0, "DL_FESlide", (XC, sy, szz), {"cam": CF})
    # 上端銷 E-88（3/8×1 5/16）與止付螺絲 G-156；下端銷 BB-24 的一端帶扁片，由 BB-148 鎖在長桿叉口側面（C52 p.4–5）
    A.pin("DL_FELinkPin", .375, (XC - .65625, sy, szz), (XC + .65625, sy, szz), parent="DL_FESlide")
    A.screw("DL_FELinkPinScrew", .164, .3125, (XC + .45, sy, szz + .5005), (0, 0, -1), "set", into="DL_FESlide", parent="DL_FESlide")
    xe = XC + .45
    lp = A.pin("DL_FELinkPinLower", .375, (XC - .46, py, pz), (xe + .002, py, pz), parent=lv)
    A.fuse(lp, g.cut(g.ex("x", g.hull_circles([(py, pz, .22), (py + .72, pz - .22, .15)]), xe + .002, xe + .072), g.hole((xe - 1, py + .72, pz - .22), (xe + 1, py + .72, pz - .22), .084)))
    A.fuse(lv, g.cyl((XC + .1, py + .72, pz - .22), (xe, py + .72, pz - .22), .20, 28))
    A.screw("DL_FELinkPinLowerScrew", .164, .3125, (xe + .073, py + .72, pz - .22), (-1, 0, 0), "round", through=[lp], into=lv, parent=lv, hh=.08, hd=.28)
    # 輔助桿 BB-117：套在同一根軸的左端、左軸承外側，桿身往右斜到凸輪 1 與左支架之間（實機左側照、C52 p.5 圖），上端帶凸輪 1 的滾子。
    # 前方的環形凸耳以長圓孔套在 BB-276 臂頂，BB-28 頂住臂頂調好位置，BB-122 加墊圈 BB-123 鎖緊（EP5 p.11）
    ry, rz = K.FE.ROLL0
    c0, c1 = P.CAM_X[1]
    xm = c1 + .08, P.JUST_SHAFT_X[0] - .08                # 桿身的 X：凸輪 1 右面與推桿軸左端之間
    xr = -16.345                                          # 凸耳右面貼臂頂凸台左面（−16.34）
    hub = (-19.40, FE_BRG[0][0] - .04)
    lane = [(z, x, hw, y, ht) for z, x, hw, y, ht in ((fz + .4, -18.12, .60, 16.92, 1.02), (fz + 1.7, -18.10, .60, 17.05, 1.00), (14.0, -17.92, .50, 17.36, .98), (16.2, -17.26, .42, 17.62, .96),
                                                      (fz + 8.4, sum(xm) / 2, .42, 17.85, .95), (24.0, sum(xm) / 2, .42, 18.53, .80), (rz, sum(xm) / 2, .42, ry, .58))]
    slot = g.hull_circles([(at(0, RA, t)[1], at(0, RA, t)[2], .415) for t in (-.21, .21)])
    ax = add("DL_FEAuxLever", [g.loft([[(x + a * hw, y + b * ht, z) for a, b in OCT[::-1]] for z, x, hw, y, ht in lane]),
                               g.cyl((hub[0], fy, fz), (hub[1], fy, fz), 1.12), g.cyl((xm[0], ry, rz), (xm[1], ry, rz), .62),
                               g.ex("x", g.hull_circles([(*at(0, RA)[1:], .90), (17.95, 17.0, .55), (18.05, 19.1, .55)]), xm[0], xr),
                               g.ex("x", g.ccw([at(0, RA + a, t)[1:] for a, t in ((-.62, .70), (.62, .70), (.62, 1.65), (-.62, 1.65))]), xm[0], xr),
                               g.ex("x", g.ccw([at(0, RA + a, t)[1:] for a, t in ((-.62, .95), (.62, .95), (.62, 1.65), (-.62, 1.65))]), xm[0], -15.46)],
             (sum(xm) / 2, fy, fz), parent=sh, cast=dict(fillet=.16, round_=.07, voxel=.07))
    A.cut(ax, g.hole((hub[0] - 1, fy, fz), (hub[1] + 1, fy, fz), r), g.ex("x", slot, xm[0] - 1, xr + .3),
          g.cyl(at(xr, RA), at(xr + 1.2, RA), .80, 48))
    wa = add("DL_FEAuxWasher", g.cyl(at(xm[0] - .125, RA), at(xm[0] - .005, RA), .70, 40, bore=.33), at(xm[0], RA), parent=ax, bevel=0)
    A.screw("DL_FEAuxScrew", .625, 1.75, at(xm[0] - .127, RA), (1, 0, 0), "hex", through=[wa], into=lv, parent=ax, hh=.42, hd=.9375)
    back = np.array(at(0, 0, -1)) - np.array(at(0, 0))
    A.screw("DL_FEAuxAdjustScrew", .625, 1.5, at(-16.05, RA, .722 + 1.5), back, "sq", into=ax, parent=ax, hh=.42, hd=.875)
    p = np.array(at(-16.05, RA, 1.652))
    add("DL_FEAuxAdjustNut", g.nut_ring(p, -back, .3125, .50, .53), p, parent=ax, bevel=0, minus=[g.hole(p + back, p - 2 * back, .3135)])
    A.touch("DL_FEAuxAdjustScrew", "DL_FELever", "輔助桿的調整螺絲頂著長桿臂頂（EP5 p.11）", .01)
    q = np.array((sum(hub) / 2, fy, fz))
    A.fuse(ax, g.cyl(q - (0, .9, 0), q - (0, 1.34, 0), .40, 32))
    A.screw("DL_FEAuxSetScrew", .375, .75, q - (0, P.SHAFT_D["fe"] / 2 + .752, 0), (0, 1, 0), "sq", into=ax, parent=ax, hh=.25, hd=.50)      # C52 p.4 圖是方頭
    # 滾子軸柱 BB-118：頭在滾子左邊，右端以螺帽 A-116 鎖在桿眼
    sd = A.pin("DL_FECamRollStud", .625, (c0 + .02, ry, rz), (xm[1] - .02, ry, rz), through=[ax], parent=ax)
    A.fuse(sd, g.cyl((c0 - .10, ry, rz), (c0 + .06, ry, rz), .45, 40, ch=.03), g.cyl((xm[1] - .04, ry, rz), (xm[1] + .50, ry, rz), .25, 28))
    add("DL_FECamRollStudNut", g.nut_ring((xm[1] + .002, ry, rz), (1, 0, 0), .25, .4375, .4375), (xm[1], ry, rz), parent=ax, bevel=0, minus=[g.hole((xm[1] - 1, ry, rz), (xm[1] + 1, ry, rz), .251)])
    ro = add("DL_FECamRoll", g.cyl((c0 + .08, ry, rz), (c1 - .08, ry, rz), K.FE.ROLL_R, 64, ch=.04, bore=.3155), ((c0 + c1) / 2, ry, rz), parent=sd)
    A.drive(ro, "rx", "cam", lambda t: K.spin(1, t), np.arange(0, 361, 1.0))
    A.turn(ro, (1, 0, 0))
    A.cam(1, "DR_Cam01FirstElevator", ro, K.FE.ROLL_R)
    A.touch("DL_FECamRoll", "DR_Cam01FirstElevator", "第一升降滾子貼著凸輪 1", .05)
    # 油孔（潤滑手冊 67、84 號）：滾子軸柱的轂、軸的左右軸承
    A.oil(ax, (sum(xm) / 2, ry, rz + .65), (0, 0, 1), .125, .36)
    c = math.sqrt(.5)
    for ends, n, h in zip(FE_BRG, ((0, 0, 1.0), (0, c, c)), (1.18, 1.10)):      # h＝m11_base 兩個軸承座的外半徑（寫在 _left、_rear 裡，沒有常數可讀）
        x = sum(ends) / 2
        brg = bearing(A, (x, fy, fz))
        q = np.array((x, fy, fz)) + np.array(n) * h
        A.oil("FR_Base", q, n, .125, h - .70)
        A.cut(brg, g.hole(q, q - np.array(n) * (h - .68), .0625))


def build(A):
    _delivery(A)
    _interlock(A)
    _channel(A)
    _first_slide(A)
    _first_gibs(A)
    _first_lever(A)
