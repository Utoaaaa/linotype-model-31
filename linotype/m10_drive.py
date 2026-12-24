"""10 傳動與控制：主凸輪軸與十個凸輪、驅動軸、離合器、停機連桿、馬達、中間軸、皮帶輪。

外形依 C52 印刷 p.126–145、LMP ch21（Fig. 1-21、2-21…7-21）、ch22、EP31 Fig. 1、6、11。
位置一律由 params／kin 的軸心推出（主控可能整群平移）；本檔的常數只有局部尺寸與 X 向配置。
正常位置＝cam 0＝離合器脫開（LMP p.278：每循環一次停在 pawl 壓住上停止桿的位置）。
決定與尺寸依據見 docs/modules/10.md。
"""
import math
from functools import lru_cache

import numpy as np

from . import demo
from . import geom as g
from . import kin as K
from . import params as P
from .m11_frame import BRG12, BRG_ASM

D2R = math.pi / 180
CY, CZ = P.CAM_AXIS
DY, DZ = P.DRIVE_AXIS
IY, IZ = P.INTER_AXIS
MY, MZ = P.MOTOR_AXIS
C = P.COL
X, X_ = (1, 0, 0), (-1, 0, 0)
R_CAM = P.CAM_SHAFT_D / 2
R_HUB = 2.90                        # 凸輪輪轂外半徑 C
R_DRV = 0.75                        # 驅動軸半徑（1 1/2 吋） B：C52 p.128 C-1188 的軸孔對齒輪外徑（256 齒、16 徑節）1.4–1.5；EP31 Fig. 1 對小齒輪外徑 1.52（S080）
R_ARM = 0.70                        # 右端裝離合器臂的一段，車細一階 B：C52 p.128 C-1478 圖（103／110 像素）

# ── 離合器軸向配置（X；脫開位置） ────────────────────────────────
DX = P.PULLEY_GEAR_X[0] - 13.06     # 驅動輪、離合器、小齒輪的右移量：P.DRIVE2 打開時 2.75，關閉時 0
BRG_XL = (-4.80, -3.56)             # 底座左端的驅動軸承 C
BRG_X = (K.ST.BRG_END, 10.64 + DX / 3)      # DR_DriveBearing（LMP Fig. 1-21 的 19）；長 2.44 B：C52 p.130 A-600 以螺栓孔 11/16 為比例量得 2.2–2.5（S080）
THROW = K.ST.THROW                  # 凸緣行程：小於 15/32 的間隙 C
FLG_R = BRG_X[0] - (15 / 32 - THROW)    # 凸緣右面（脫開）；接合時離軸承 15/32（A）
FLG_L = FLG_R - 0.40
X_COL = 16.75 + DX                  # 連桿環銷的 X（脫開）
X_SHOE = 15.60 + DX                 # 摩擦蹄銷的 X
R_COL = 0.62                        # 連桿環銷離軸心
R_RIM = 6.90                        # 驅動輪內緣（摩擦面）半徑 C
LEATHER = 0.125                     # A
RHO_ENG = 5.55                      # 接合時摩擦蹄銷離軸心
L_LINK = math.hypot(RHO_ENG - R_COL, X_COL - THROW - X_SHOE)


def shoe_rho(dx):
    """桿位移 dx 時摩擦蹄銷離軸心的距離：由固定長的連桿解出。"""
    return R_COL + math.sqrt(L_LINK ** 2 - (X_COL + dx - X_SHOE) ** 2)


# ── 小工具 ───────────────────────────────────────────────────────
def P3(x, p):
    return (x, p[0], p[1])


def polar(b, r, c=(CY, CZ)):
    b, r = np.broadcast_arrays(np.atleast_1d(np.asarray(b, float)), np.asarray(r, float))
    return np.stack([c[0] + r * np.cos(b * D2R), c[1] + r * np.sin(b * D2R)], 1)


def erode(b, r, w, n=180):
    """輪廓 r(β) 向內等距 w 的曲線（輪緣內側）：回傳 (β, r)。"""
    q = polar(b, r, (0, 0))
    a = np.arange(n) * 360.0 / n
    rr = np.interp(a, np.append(b, 360.0), np.append(r, r[0])) - w
    u = polar(a, 1.0, (0, 0))
    for _ in range(80):
        d = np.sqrt(((u[:, None] * rr[:, None, None] - q[None]) ** 2).sum(2)).min(1)
        rr = rr - np.maximum(0.0, w - d)
    return a, rr


def windows(n, r0, rout, spoke, start=0.0, c=(CY, CZ), fil=.35):
    """輻間的減重窗：內半徑 r0、外緣函數 rout(β)、輻寬 spoke。"""
    out = []
    for i in range(n):
        a0, a1 = start + 360 / n * i, start + 360 / n * (i + 1)
        m = 14
        o = []
        lo, hi = rout(a0 + 4), rout(a1 - 4)
        e0, e1 = (math.degrees(math.asin(spoke / 2 / max(q, spoke))) for q in (lo, hi))
        for j in range(m + 1):
            a = a0 + e0 + (a1 - a0 - e0 - e1) * j / m
            o.append((a, rout(a)))
        ei = math.degrees(math.asin(spoke / 2 / r0))
        inn = [(a1 - ei - (a1 - a0 - 2 * ei) * j / 6, r0) for j in range(7)]
        if a1 - a0 - 2 * ei < 4:
            inn = [((a0 + a1) / 2, r0)]
        pts = [tuple(polar(a, r, c)[0]) for a, r in o + inn]
        fr = [0.0] * len(pts)
        for k in {0, m, m + 1, len(pts) - 1}:
            fr[k] = fil
        out.append(g.fillet(pts, fr))
    return out


def span_window(a0, a1, r0, rout, spoke, fil=.6):
    """方位 a0…a1 之間的窗：兩側離輻的中心線 spoke/2，四角是大圓弧（EP31 Fig. 4 的窗形）；內半徑 r0、外緣 rout(β)。"""
    u = np.unique(np.concatenate([np.linspace(0, 1, 41), [.004, .012, .035, .07, .93, .965, .988, .996]]))

    def e(r):
        return math.degrees(math.asin(spoke / 2 / r))

    def wide(r):
        return (a1 - a0 - 2 * e(r)) * D2R * r
    f = min(fil, .48 * (min(rout(a) for a in np.linspace(a0 + e(r0), a1 - e(r0), 60)) - r0), .48 * wide(r0))
    assert f > .1, f"窗 {a0:.0f}–{a1:.0f} 太窄：圓角只剩 {f:.3f}"

    def inset(q, w):
        s = min(q, 1 - q) * w
        return f - math.sqrt(f * f - (f - s) ** 2) if s < f else 0.0

    def at(q, r):
        return tuple(polar(a0 + e(r) + (a1 - a0 - 2 * e(r)) * q, r)[0])
    out = []
    for q in u:
        r = rout(a0 + (a1 - a0) * q)
        for _ in range(3):
            r = rout(a0 + e(r) + (a1 - a0 - 2 * e(r)) * q)
        out.append(at(q, r - inset(q, wide(r))))
    return out + [at(q, r0 + inset(q, wide(r0))) for q in u[::-1]]


def rib_bar(az, r0, r1, x0, x1, w):
    """沿半徑的直肋：方位 az、半徑 r0…r1、寬 w。"""
    return g.ex("x", g.ccw([cam_rt(az, r, t) for r, t in ((r0, -w / 2), (r1, -w / 2), (r1, w / 2), (r0, w / 2))]), x0, x1)


def lobe_span(r0, rout, need=.7):
    """外緣 rout(β) 比 r0 高出 need 以上的最長一段方位（起點, 長度）。"""
    t = np.arange(0, 360, .5)
    ok = np.array([rout(a) > r0 + need for a in t])
    k = int(np.argmin(ok))                                  # 由低段開始繞一圈，找最長的一段
    best, run = (0, 0), None
    for i in range(721):
        if i < 720 and ok[(k + i) % 720]:
            run = i if run is None else run
        elif run is not None:
            best, run = max(best, (i - run, run)), None
    return (k + best[1]) * .5, best[0] * .5


def closed_loft(rings):
    """兩個方向都封閉的環面網格（每環點數相同）。"""
    k, m = len(rings[0]), len(rings)
    v = np.vstack(rings)
    f = [(i * k + q, i * k + (q + 1) % k, (i + 1) % m * k + (q + 1) % k, (i + 1) % m * k + q) for i in range(m) for q in range(k)]
    out = g.Mesh(v, f)
    return out if g.signed_volume(out) > 0 else out.flip()


def tube(x0, x1, c, ro, ri, n=None, ch=.02):
    return g.cyl(P3(x0, c), P3(x1, c), ro, n, ch=ch, bore=ri)


def nut(A, part, p, n, af, h, r, parent, **kw):
    """六角螺帽：由座面 p 往 n 疊出 h；af＝對邊。"""
    m = g.extrude(g.circle(0, 0, af / 2 / math.cos(math.pi / 6), 6), 0, h, [g.hcircle(0, 0, r + .002, 24)], ch=.012, chh=.005)
    it = A.add(part, m, p, g.basis(n), parent, local=True, bevel=0, **kw)
    it.props["axis"] = tuple(np.asarray(n, float) / np.linalg.norm(n))
    return it


def washer(A, part, p, n, ro, ri, t, parent, **kw):
    it = A.add(part, g.cyl((0, 0, 0), (0, 0, t), ro, 32, bore=ri), p, g.basis(n), parent, local=True, bevel=0, **kw)
    it.props["axis"] = tuple(np.asarray(n, float) / np.linalg.norm(n))
    return it


LW = (11 / 32, .197, .035)          # G-3999：外半徑、內半徑、厚（C52 p.162 Table 25）
E165 = (5 / 8, 3 / 8, 3 / 16)       # 對邊、厚、螺紋半徑（C52 p.163 Table 27）
BB247 = (17 / 16, 3 / 8, 5 / 16)


def cam_rt(az, r, t=0.0):
    """凸輪軸周圍的 (徑向, 切向) → (Y, Z)。"""
    c, s = math.cos(az * D2R), math.sin(az * D2R)
    return CY + r * c - t * s, CZ + r * s + t * c


def cam_key(A, sh, cs, az, x0, x1):
    """凸輪鍵：一半在軸、一半在輪轂；輪轂的鍵槽開通，輪子才能沿軸推入。"""
    w, h = .25, .19

    def bar(e, a, b, lo=0.0):
        return g.ex("x", g.ccw([cam_rt(az, r, t) for r, t in ((R_CAM - h - e + lo, -w - e), (R_CAM + h + e, -w - e), (R_CAM + h + e, w + e), (R_CAM - h - e + lo, w + e))]), a, b)
    A.add("DR_CamKey", bar(0, x0, x1), P3((x0 + x1) / 2, cam_rt(az, R_CAM)), parent=sh, bevel=.01)
    A.cut(sh, bar(.002, x0 - .002, x1 + .002))
    for c in cs:
        A.cut(c, bar(.002, x0 - 1.5, x1 + 1.5, lo=.10))


def cam_set(A, part, d, L, sh, c, az, x, r):
    """凸輪止付螺絲：由輪轂外徑沿徑向鎖到軸面。"""
    n = np.array((0, *(-np.array((math.cos(az * D2R), math.sin(az * D2R))))))
    A.screw(part, d, L, P3(x, cam_rt(az, r)), n, "set", into=c, parent=sh)
    A.cut(sh, g.hole(P3(x, cam_rt(az, r)), P3(x, cam_rt(az, r - L - .02)), d / 2 + .002, 20))
    A.cut(c, g.hole(P3(x, cam_rt(az, r - .001)), P3(x, cam_rt(az, R_HUB + .1)), d / 2 + .012, 20))


# ── 主凸輪軸與凸輪 ───────────────────────────────────────────────
N_CAM = 1440                        # 徑向輪廓點數：凸輪 1 用 720 點時尖端附近差 .13 mm


RIM = .45                           # 徑向凸輪輪緣的厚度 B：EP31 Fig. 4 的泵凸輪，以軸徑 3.25 換算 .47


def cam_solids(k, hub, web, spans, r0=R_HUB + .35, spoke=.95, r_hub=R_HUB, rib=.32):
    """徑向凸輪：薄輪緣（輪廓由滾子包絡算出）＋帶窗輻板＋輻上的肋＋輪轂（EP31 Fig. 4；C52 p.136）。

    spans＝輻中心線的方位（度，依序繞一圈），相鄰兩支之間各開一個窗；或整數 n：只在高段開 n 個窗，低段輪緣靠近輪轂、輻板是實心的。
    """
    rim = RIM
    f, r, _ = K.CAMS[k]
    b, p = K.radial_profile(f, r, n=N_CAM)
    a, q = erode(b[::4], p[::4], rim)
    x0, x1 = P.CAM_X[k]

    outer = polar(b, p)
    if k == 6:                                              # 回升面同一方位有兩個半徑，極座標輪廓會切掉約 1 mm
        outer = np.asarray(K.SE.outline()) + (CY, CZ)
        for _ in range(400):                               # 內緣往內退到離真正的外形至少 rim
            d = np.sqrt(((polar(a, q)[:, None] - outer[None]) ** 2).sum(2)).min(1)
            q = q - np.maximum(rim - d, 0)
        assert d.min() > rim - .02 and q.min() > R_HUB - .2, f"凸輪 6 輪緣最薄 {d.min():.3f}、內緣最小半徑 {q.min():.3f}"
    qw = np.min([np.roll(q, i) for i in range(-2, 3)], 0)   # 陡坡處窗的邊線是弦，會穿出輻板外緣：取前後各 2 格（±4°）內最小的半徑

    def rout(t):
        return float(np.interp(t % 360, np.append(a, 360.0), np.append(qw, qw[0]))) - .12
    if isinstance(spans, int):
        s0, w = lobe_span(r0, rout)
        spans = [s0 + w * i / spans for i in range(spans + 1)]
        ribs = spans[1:-1]
    else:
        ribs, spans = list(spans), [*spans, spans[0] + 360]
    plate = g.ex("x", polar(a, q + .2), *web, holes=[g.hcircle(CY, CZ, R_CAM + .2, 64)] +
                 [span_window(u, v, r0, rout, spoke) for u, v in zip(spans, spans[1:])])
    s = [g.ex("x", outer, x0, x1, holes=[polar(a, q)]), plate, tube(*hub, (CY, CZ), r_hub, R_CAM + .002, 64)]
    for t in ribs:                                          # 肋比輪轂端面凸出的部分從輪轂外才開始：鄰接凸輪的輪轂就貼在端面上
        u, v = max(x0 + .15, hub[0] + .02), min(x1 - .15, hub[1] - .02)
        s.append(rib_bar(t, r_hub - .12, rout(t) + .30, u, v, rib))
        s += [rib_bar(t, r_hub + .05, rout(t) + .28, lo, hi, rib - .004) for lo, hi in ((x0 + .15, u + .02), (v - .02, x1 - .15)) if hi - lo > .021]
    m = g.union(*s)                                         # 有一片破邊時聯集會整片丟掉，凸輪只剩輪轂
    got, want = (np.hypot(v[:, -2] - CY, v[:, -1] - CZ).max() for v in (m.v, np.asarray(outer)))
    assert not any(map(g.edge_defects, s)) and abs(got - want) < .01, f"凸輪 {k}：聯集後最大半徑 {got:.3f}，輪廓 {want:.3f}"
    return s


def shifter_plate(inset=0.0):
    """凸輪 2 C-132：貼在凸輪 3 左側面的小板（C52 p.136；LMP Fig. 12-17 的 80；Swan：兩支定位銷、一支螺絲）。

    外緣只在圓頭會貼著凸輪的方位沿輪廓，兩端以圓弧收進來；內緣半徑 3.2、帶一個缺口。外形的比例 C（看圖）；角度由 kin.SH 的時序推出。
    回傳（外形, 螺絲中心, 兩支銷中心, 板的中心方位）；inset＝往內縮多少（承座用）。
    """
    b, p = K.radial_profile(*K.CAMS[2][:2], n=N_CAM)
    at = [math.degrees(math.atan2(K.SH.roll(t)[1] - CZ, K.SH.roll(t)[0] - CY)) - t for t in np.arange(0, 360, .5) if not K.SH.free(t)]
    b0, b1 = (round(v) % 360 for v in (min(at) - 2.5, max(at) + 2.5))       # 圓頭中心的方位，兩頭各多留 2.5°
    mid, ce = (b0 + b1) / 2, .60                            # 兩端圓弧的半徑

    def cap(az, s):
        """端部圓弧：與輪廓相切，往板外的方向轉 100°。s＝＋1 方位大的一端。"""
        c = np.array(cam_rt(az, float(np.interp(az, b, p)) - ce))
        return [tuple(c + (ce - inset) * (np.array(cam_rt(az + s * q, 1.0)) - (CY, CZ))) for q in np.linspace(5, 100, 16)]
    q = np.arange(b0, b1 + .01, .5)
    n0 = mid - 8                                            # 缺口的中心方位
    c, s = math.cos(n0 * D2R), math.sin(n0 * D2R)
    r0, wn, dn = 3.2 + inset, .27 + inset, .62              # 內緣半徑、缺口半寬、缺口底的圓心離內緣
    e = math.degrees(math.asin(wn / r0))
    notch = [(3.2 + dn + wn * math.sin(v), wn * math.cos(v)) for v in np.linspace(0, math.pi, 13)]         # (徑向, 切向)
    inner = [tuple(polar(v, r0)[0]) for v in np.linspace(mid + 19, n0 + e, 10)] + [(CY + r * c - t * s, CZ + r * s + t * c) for r, t in notch] + \
            [tuple(polar(v, r0)[0]) for v in np.linspace(n0 - e, mid - 19, 6)]
    pts = [*map(tuple, polar(q, np.interp(q, b, p) - inset)), *cap(b1, 1), *inner, *cap(b0, -1)[::-1]]
    return g.ccw(pts), cam_rt(mid + 1, 5.05), (cam_rt(mid + 16, 4.35), cam_rt(mid - 21, 4.45)), mid


def band(roll, r, r0, r1, xb, m=7):
    """端面凸輪帶：半徑 r0–r1 的環，右面為滾子包絡（每一圈半徑各算一次）、左面在 xb。"""
    rho = np.linspace(r0, r1, m)
    n = 720
    b = np.arange(n) * 360.0 / n

    def ring(q, x):
        yz = polar(b, q)
        return np.column_stack([np.broadcast_to(x, n), yz])
    face = [ring(q, K.axial_profile(roll, r, q, n)[1]) for q in rho]
    return closed_loft([ring(r0, xb), *face, ring(r1, xb)])


def band_window(k, rim, az, xl, r0, r1, foot=0.0, fil=.4):
    """端面凸輪帶側壁的開窗（刀具）：方位 az、左界 xl，右緣跟著滾道、留 rim 厚的輪緣；foot 為左側兩角的圓角。"""
    n = 720
    face = np.minimum(*[np.asarray(K.axial_profile(*K.CAMS[k][:2], q, n)[1]) for q in (BAND10 if k == 10 else BAND11)])
    face = np.min([np.roll(face, i) for i in range(-8, 9)], 0)             # 陡坡處取鄰近最低點，輪緣才夠厚
    rm, span = (r0 + r1) / 2, az[1] - az[0]
    e = np.degrees(max(fil, foot) * np.array([0, .03, .12, .3, .6, 1.0]) / rm)
    a = np.unique(np.concatenate([az[0] + e, np.linspace(az[0] + e[-1], az[1] - e[-1], max(4, int(span / 2.7))), az[1] - e]))

    def inset(f, t):
        s = min(t - az[0], az[1] - t) * D2R * rm
        return f - math.sqrt(max(0.0, f * f - (f - s) ** 2)) if s < f else 0.0
    rings = []
    for t in a:
        x0 = xl + (inset(foot, t) if foot else 0.0)
        x1 = float(np.interp(t, np.arange(n) * 360 / n, face)) - rim - inset(fil, t)
        rings.append(_strip_ring(t, x0, x1, r0, r1))
    return g.loft(rings)


def _strip_ring(t, x0, x1, r0, r1):
    c, s = math.cos(t * D2R), math.sin(t * D2R)
    return [(x, CY + r * c, CZ + r * s) for x, r in ((x0, r0), (x1, r0), (x1, r1), (x0, r1))]


def band_strip(az, xl, xr, r0, r1):
    """凸輪 10 外帶左側的刀具：方位 az、左界 xl，右界 xr(方位, 該處滾道面的 X)。"""
    face = K.axial_profile(*K.CAMS[10][:2], sum(BAND10) / 2, 720)[1]
    return g.loft([_strip_ring(t, xl, xr(t, float(np.interp(t, np.arange(720) / 2, face))), r0, r1) for t in np.linspace(*az, 16)])


BAND10 = (7.32, 7.90)              # 外帶（傳送滾子）內外半徑 B：EP31 Fig. 3 反投影 7.2–7.9、C52 p.136 以齒輪為比例 8.0
BAND11 = (5.80, 6.40)               # 內帶（移轉滾子） B：Fig. 3 反投影外緣 6.2–6.4（端面 X 6.4）、C52 p.136 為 6.4
R_HUB10 = 2.10                      # 凸輪 10 右段輪轂 B：C52 p.136 直徑 4.2；Fig. 3 反投影半徑 1.83
X_WEB10 = P.CAM_X[10]               # 凸輪 10 輻板
# 外帶後半的方位（度），由 EP31 Fig. 3 反投影到半徑 7.9 的圓柱：缺口的直角在 50.5；50.5–60.5 是整片實面；60.5–81 是方窗（X 2.7–5.6）
NOTCH10, SOLID10, WIN10 = 50.5, 60.5, 81.0


def cams(A):
    ax = (CY, CZ)
    x0, x1 = P.CAM_SHAFT_X
    sh = A.add("DR_CamShaft", g.cyl(P3(x0, ax), P3(x1, ax), R_CAM, 64, ch=.06), P3(0, ax), bevel=0)
    A.drive(sh, "rx", "cam", lambda t: t, [0, 360])
    A.turn(sh, X)
    for (a, b), n in ((P.BRK_L, "FR_CamBracketL"), (P.BRK_R, "FR_CamBracketR")):
        bb = A.add("DR_CamBearing", tube(a, b, ax, R_CAM + .219, R_CAM + .003, 64), P3((a + b) / 2, ax), parent=n, bearing=1, bevel=0)
        # 主軸承的油孔：由軸承座頂面打到軸；右側讓開上蓋中央的拉桿耳
        top, (xo, _, _), _ = CUP_SEATS["cam_l" if n.endswith("L") else "cam_r"]
        cup_port(A, "cam_l" if n.endswith("L") else "cam_r", .60, top)
        zo = CUP_SEATS["cam_l" if n.endswith("L") else "cam_r"][1][2]
        A.cut(top, g.cyl((xo, CY, zo - .003), (xo, CY, zo + .3), .34, 32))                # 座面
        A.cut(bb, g.hole((xo, CY, CZ + R_CAM - .1), (xo, CY, CZ + R_CAM + .4), .0625, 16))
    # 第二升降軸兩端軸承的油孔（潤滑手冊 87；軸承在左、右支架上）
    brg = [i for i in A.items.values() if i.name.startswith("FR_ShaftBearing") and np.allclose(i.t[1:], P.SE_PIVOT, atol=.01)]
    assert sorted(np.sign(i.t[0]) for i in brg) == [-1, 1], f"第二升降軸的 FR_ShaftBearing 應左、右各一，找到 {[(i.name, i.t[0]) for i in brg]}"
    for it in brg:
        x = float(it.t[0])
        n, r = ("FR_CamBracketL" if x < 0 else "FR_CamBracketR"), P.SHAFT_D["se"] / 2
        A.oil(n, (x, P.SE_PIVOT[0], P.SE_PIVOT[1] + 1.16), (0, 0, 1), depth=.45)
        A.cut(it, g.hole((x, P.SE_PIVOT[0], P.SE_PIVOT[1] + r - .1), (x, P.SE_PIVOT[0], P.SE_PIVOT[1] + r + .3), .0625, 16))
    # 擋圈 C-91：左件嵌在凸輪 3 凹面內，右件靠右支架軸承
    for a, b, d in ((P.BRK_L[1] + .008, P.BRK_L[1] + 2.008, 1), (P.BRK_R[0] - 2.008, P.BRK_R[0] - .008, -1)):
        e = a if d > 0 else b
        x_ = sorted((e - .1 * d, e + .30 * d))                              # 凸緣端面四個方槽（C52 p.142 圖）
        m = g.cut(g.turned(P3(e, ax), (d, 0, 0), [(0, 2.25), (.42, 2.25), (.42, 2.02), (2.0, 2.02)], 64), g.hole(P3(a - 1, ax), P3(b + 1, ax), R_CAM + .002, 64),
                  g.box(*x_, CY - 3, CY + 3, CZ - .30, CZ + .30), g.box(*x_, CY - .30, CY + .30, CZ - 3, CZ + 3))
        A.add("DR_CamCollar", m, P3((a + b) / 2, ax), parent=sh)

    def add(part, solids, x, **kw):
        return A.add(part, solids, P3(x, ax), bevel=0, **kw)
    # 凸輪 1：高段是一圈敞開的環，靠起、訖兩支輻與下方第三支輻撐住（Y 形），左、下另有兩個開口；轂小、端面一圈細環
    # （C52 p.136 的總成圖；EP31 Fig. 3 右上角）。輻的方位由 p.136 以橢圓短長軸比 .64 換算 C
    c1 = add("DR_Cam01FirstElevator", [*cam_solids(1, (P.CAM_X[1][0] + .08, P.CAM_X[1][1] + .05), (-18.2, -17.8), (47, 167, 303), 2.75, r_hub=2.35),
                                       tube(P.CAM_X[1][0], P.CAM_X[1][0] + .2, (CY, CZ), 2.05, R_CAM + .002, 64),
                                       tube(P.CAM_X[1][1], P.BRK_L[0] - .06, (CY, CZ), 2.6, R_CAM + .002, 64)], -18.0)
    # 凸輪 3：盤形輻板把環板帶到左側，讓出傘齒輪與方塊的空間（給模組 06）
    hb = g.outer(R_CAM + .002, 96)
    dish = g.ring([(-10.84, hb), (-9.005, hb), (-9.005, R_HUB), (-10.42, R_HUB), (-10.62, 3.05), (-11.82, 4.75), (-11.82, 8.9), (-12.25, 8.9),
                   (-12.25, 4.55), (-10.84, 2.62)], P3(0, ax), X, 96)
    # 六支帶肋的輻，窗開到環板內圈（C52 p.136）；其中一支正對凸輪 2 的小板。半徑 6.2 以外是模組 06 的齒段、shoe 與環板，不動
    outline2, screw2, dowel2, mid2 = shifter_plate()
    sp3 = [mid2 + 60 * i for i in range(7)]
    dish = g.cut(dish, *[g.ex("x", span_window(u, v, 3.5, lambda t: 6.05, 1.0), -13, -10) for u, v in zip(sp3, sp3[1:])])
    rib3 = []
    for t in sp3[:6]:
        c_, s_ = math.cos(t * D2R), math.sin(t * D2R)
        prof = [(-10.70, 2.75), (-12.18, 3.70), (-12.18, 6.40), (-11.90, 6.40), (-10.36, 2.98)]
        rib3.append(g.loft([[(x, CY + r * c_ - q * s_, CZ + r * s_ + q * c_) for x, r in prof] for q in (-.17, .17)]))
    seat = shifter_plate(.16)[0]                            # 小板的承座：比板小一圈，壓在輻與肋上
    c3 = add("DR_Cam03MoldTurning", [dish, *[m if g.signed_volume(m) > 0 else m.flip() for m in rib3], g.ex("x", seat, P.CAM_X[2][1], -12.0)], -11.8)
    c2 = add("DR_Cam02Shifter", g.ex("x", outline2, *P.CAM_X[2]), P3(-13.2, screw2)[0])
    A.screw("DR_ShifterCamScrew", .375, .75, P3(P.CAM_X[2][0], screw2), X, "fil", through=[c2], into=c3, parent=c3, hh=.19, hd=.56, seat=.50)
    for q in dowel2:                                        # A-114 1/4×13/16：一半在承座、一半在板裡；板上的孔開通，銷由左面退出
        A.pin("DR_ShifterCamDowel", .25, P3(P.CAM_X[2][1] - .4125, q), P3(P.CAM_X[2][1] + .40, q), through=[c2, c3], parent=c3, fit=.0005)
        A.cut(c2, g.hole(P3(P.CAM_X[2][0] - .1, q), P3(P.CAM_X[2][1] + .1, q), .1255, 24))
    add("DR_Cam04ViseClosing", cam_solids(4, (-8.995, -8.45), (-8.98, -8.62), (45, 135, 225, 315)), -8.9)
    add("DR_Cam05Justification", cam_solids(5, (-8.44, -7.33), (-8.1, -7.7), (45, 135, 225, 315)), -7.9)
    add("DR_Cam06SecondElevator", cam_solids(6, (-7.32, -5.96), (-6.95, -6.55), 3), -6.75)
    c7 = add("DR_Cam07Pump", cam_solids(7, (-5.95, -4.58), (-5.6, -5.25), (42, 132, 222, 312)), -5.2)      # 陡降段對著開口、輻在兩旁：EP31 Fig. 4（圖上約 37°，多轉 5° 讓止付螺絲抽得出來）
    c8 = add("DR_Cam08Pot", cam_solids(8, (-4.57, -3.36), (-4.2, -3.8), (45, 135, 225, 315)), -3.97)
    # 泵凸輪片 C-1138：右半寬、陡降段，與本體同一輪廓
    b, p = K.radial_profile(*K.CAMS[7][:2], n=N_CAM)
    q = np.arange(-25.0, 27.1, 1.0)                         # 片與扣件凸輪這一段輪緣加厚，承螺絲與銷
    A.fuse(c7, g.ex("x", np.vstack([polar(q, np.interp(q % 360, b, p) - .10), polar(q[::-1], 5.05)]), P.CAM_X[7][0], P.CAM_X[7][1]))
    sec = (b < 24) | (b > 338)
    o = np.argsort((b[sec] + 180) % 360)
    top = polar(b[sec][o], p[sec][o])
    low = polar(b[sec][o][::-10], 5.62)
    xm = sum(P.CAM_X[7]) / 2
    pcs = add("DR_PumpCamShoe", g.ex("x", np.vstack([top, low]), xm, P.CAM_X[7][1]), xm)
    for a, r in ((15.0, 6.22), (348.0, 5.88)):
        A.screw("DR_Screw", .25, 1.0, P3(P.CAM_X[7][1], cam_rt(a, r)), X_, "flat", through=[pcs], into=c7, parent=c7, hd=.40, seat=.025)
    q = b[sec][o]
    A.cut(c7, g.ex("x", np.vstack([polar(np.linspace(q[0] - 360 - .05, q[-1] + .05, 40), 7.2), polar(np.linspace(q[-1] + .05, q[0] - 360 - .05, 40), 5.609)]),
                   xm - .001, P.CAM_X[7][1] + .5))
    latch_cam(A, add, c7)
    gear9(A, add)
    c10 = cam10(A, add)
    # 鍵與止付螺絲（C52 p.137、143）：凸輪 1、泵鍋凸輪、凸輪 10
    e1 = P.BRK_L[0] - .06                                   # 凸輪 1 輪轂右端
    cam_key(A, sh, [c1], 45, P.CAM_X[1][0] + .1, e1 - .1)
    cam_set(A, "DR_CamSetScrew", .5, 1.0, sh, c1, 135, (P.CAM_X[1][1] + e1) / 2, 2.6)
    cam_key(A, sh, [c7, c8], 150, -5.85, -3.46)
    cam_set(A, "DR_PotCamSetScrew", .625, 1.25, sh, c7, 30, -4.90, R_HUB - .01)
    cam_key(A, sh, [c10], 45, .80, P.BRK_R[0] - 2.2)
    cam_set(A, "DR_CamSetScrew", .5, 1.0, sh, c10, 135, 3.4, R_HUB - .27)          # 頭端露在輪轂 Ø4.2 之外（C52 p.136 C-87）
    # 三支長螺栓 C-1567：由大齒輪右側穿過 7+8、5+6、4，旋入凸輪 3 的輪轂
    for a in (90, 210, 330):
        y, z = polar(a, 2.28)[0]
        A.screw("DR_CamBolt", .5, 7 + 15 / 16, (P.CAM_X[9][1], y, z), (-1, 0, 0), "hex", hh=.30,
                through=["DR_Cam09MoldGear", "DR_Cam08Pot", "DR_Cam07Pump", "DR_Cam06SecondElevator", "DR_Cam05Justification",
                         "DR_Cam04ViseClosing"], into="DR_Cam03MoldTurning", parent=sh)
    # 整組垂直吊起（LMP p.390 第 61 步、WT p.36 第 60 步）：右軸承蓋、左支架、馬達先拿走，泵彈簧桿已跟著鑄造機構離開
    A.unit("主凸輪軸總成", [sh], [(0, 0, 1)])
    A.after("FR_CamBracketR", sh)                           # 右支架要等凸輪組吊走（LMP p.390：61 凸輪、65 右架）；先拿的話軸只剩左端撐著
    return sh


# 泵桿扣件凸輪 B-898（30 em）的位置（給模組 06 的扣件 BB-210 用，請 import，不要抄數字）
LATCH_CAM_T = next(b for _, b, v0, v1 in K.moves("pump") if v1 > v0)       # 泵陡降段的終點（凸輪角）
LATCH_CAM_AZ = 146.5                # 扣件扳下時尖端的方位 C：由模組 06 的扣件位置得出
LATCH_CAM_R = 6.40                  # 上緣圓弧半徑 C：上下界在 latch_cam() 裡由輪廓檢查
LATCH_CAM_X = (P.CAM_X[7][1] + .001, P.CAM_X[7][1] + .281)         # 片的左、右面
LATCH_CAM_W = 2.74                  # 弧長 B：C52 p.140 圖上是 C-807（2.4）的 1.14 倍；前緣有一段 LATCH_CAM_BEVEL 斜切
LATCH_CAM_BEVEL = .30


def latch_cam(A, add, c7):
    """泵桿扣件凸輪 B-898（快速落下；C52 p.100–101、140–141；General Maintenance III p.26「固定在泵凸輪片正下方」）。

    30 em 用 B-898，42 em 用 C-807（C52 p.141）。比 C-807 長出來的部分與斜切放在前緣（扣件先碰到的那端） C：後緣的位置由釋放時刻決定，不能動。
    扣件扳下時尖端在方位 LATCH_CAM_AZ；片的後緣（最後離開扣件的那端）放在凸輪方位 LATCH_CAM_AZ − LATCH_CAM_T：
    滾子已完全讓開，扣件才突然滑出。前緣在陡降段開始之前就到扣件下面。
    上緣要高於落下後的泵凸輪面，並低於鍋凸輪輪緣的內面。
    """
    r1, h, wide = LATCH_CAM_R, 1.35, LATCH_CAM_W
    a0 = LATCH_CAM_AZ - LATCH_CAM_T
    a1 = a0 + wide / r1 / D2R
    x, xr = LATCH_CAM_X
    thk = xr - x
    low = K.radial_profile(*K.CAMS[7][:2], n=N_CAM)[1].min()
    b8, p8 = K.radial_profile(*K.CAMS[8][:2], n=N_CAM)
    b8, q8 = erode(b8[::4], p8[::4], RIM)
    rim = np.interp(np.linspace(a0, a1, 24) % 360, np.append(b8, 360.0), np.append(q8, q8[0])).min()
    assert low + .10 < r1 < rim - .02, f"B-898 上緣 {r1} 應介於泵凸輪低面 {low:.3f} 與鍋凸輪輪緣內面 {rim:.3f} 之間"

    def seg(q0, q1, lo, hi, xa, xb):
        t = np.linspace(q0, q1, 24)
        return g.ex("x", np.vstack([polar(t, hi), polar(t[::-1], lo)]), xa, xb)
    A.fuse(c7, seg(a0, a1, r1 - h - .05, 6.0, -5.55, P.CAM_X[7][1]))            # 輪緣內側的安裝座
    ab = a1 - LATCH_CAM_BEVEL / r1 / D2R                    # 前緣上角斜切；下段由尖端一路斜到內緣（C52 p.140 B-898）
    al = a1 - .34 / (r1 - h) / D2R
    out = np.vstack([polar(np.linspace(a0, ab, 24), r1), polar(a1, r1 - .35), polar(np.linspace(al, a0, 24), r1 - h)])
    it = add("DR_PumpLatchCam", g.ex("x", out, x, x + thk), x + thk / 2)
    for a in (a0 + 4.5, a0 + 14.0):
        A.screw("DR_PumpLatchCamScrew", .375, .75, P3(x + thk, cam_rt(a, 5.50)), X_, "fil", through=[it], into=c7, parent=c7, hh=.19, hd=.56, seat=.12)
        q = cam_rt(a, 5.50)
        A.cut("DR_PumpCamShoe", g.hole(P3(x, q), P3(x - 1.0, q), .20, 24))              # 泵凸輪片下緣讓開螺絲
        p = P3(x + thk, cam_rt(a + 4.6, 5.25))
        A.pin("DR_PumpLatchCamDowel", .1875, p, (p[0] - .625, *p[1:]), through=[it, c7], parent=c7, fit=.0005)


GEAR_AT = math.degrees(math.atan2(DZ - CZ, DY - CY))       # 大齒輪軸 → 驅動軸的方位
R_GEAR = P.CAM_GEAR_T / P.DRIVE_DP / 2
R_PIN = P.CAM_PINION_T / P.DRIVE_DP / 2


def gear9(A, add):
    x0, x1 = P.CAM_X[9]
    xs = -.905                                              # 溝槽外口
    prof = g.gear_profile(P.CAM_GEAR_T, P.DRIVE_DP, shift=-.25, backlash=.012, k=3, rot=(GEAR_AT + 180 / P.CAM_GEAR_T) * D2R)
    toothed = g.ex("x", [(y + CY, z + CZ) for y, z in prof], x0, x1, holes=[g.hcircle(CY, CZ, 7.35, 96)])
    b, near = K.radial_profile(*K.CAMS[9][:2], n=N_CAM)
    _, far = K.radial_profile(*K.CAMS[9][:2], n=N_CAM, side="far", clear=.012)
    plate = g.ex("x", polar(np.arange(0, 360, 3.0), 7.5), -2.62, -2.16, holes=[g.hcircle(CY, CZ, R_CAM + .2, 64)] +
                 windows(5, R_HUB + .3, lambda t: 4.55, 1.1))
    inner = g.ex("x", polar(b, near), -2.26, xs, holes=[g.hcircle(CY, CZ, 4.75, 96)])
    c9 = add("DR_Cam09MoldGear", [toothed, plate, inner, tube(-3.35, x1, (CY, CZ), R_HUB, R_CAM + .002, 64)], -2.55)
    # 溝槽外壁：大小兩片（C-1560、C-1651）鎖在大齒輪右面
    small = (196.0, 222.0)
    ej = K.EJ.lug() % 360

    def wall(a0, a1):
        t = np.arange(a0, a1 + .01, .5)
        return g.ex("x", np.vstack([polar(t, 7.70), polar(t[::-1], np.interp(t[::-1] % 360, np.append(b, 360), np.append(far, far[0])))]), x1, xs)
    big = add("DR_MoldShoeLarge", wall(small[1] + .1, small[0] + 360 - .1), -1.3)
    sm = add("DR_MoldShoeSmall", wall(*small), -1.3)
    # 凸輪片螺絲（C52 p.137：10-32×7/8）：沉頭，頭在推出掣子的走道以下
    for s, a in ((big, 60.0), (big, 150.0), (big, 240.0), (big, 330.0), (sm, small[0] + 4), (sm, small[1] - 4)):
        A.screw("DR_Screw", .19, .875, P3(xs, cam_rt(a, 7.545)), X_, "flat", through=[s], into=c9, parent=c9, hd=.24, seat=.35)
    # 推出凸輪 C-183：徑向面在方位 lug()、尖端半徑 tip()，頂面往後降
    tip, foot = K.EJ.tip(), 7.52
    pts = [(ej, foot), (ej, tip), (ej - 1.2, tip - .012), (ej - 6, tip - .13), (ej - 9, foot + .05)] + [(ej - 9 + i, foot) for i in range(9)]
    ex = [(a, r) for a, r in pts]
    blk = g.ex("x", [tuple(polar(a, r)[0]) for a, r in ex[::-1]], x1, xs - .02)
    ec = add("DR_EjectorCam", blk, -1.3)
    q = np.array(cam_rt(ej - 4.6, tip - .012 - .118 * 3.4 / 4.8))
    A.screw("DR_Screw", .375, .875, P3((x1 + xs) / 2, q), (0, *(np.array((CY, CZ)) - q)), "flat", through=[ec], into=big, parent=c9, hd=.60, seat=.045)
    A.cut(big, g.ex("x", np.vstack([polar(np.linspace(ej - 9.05, ej + .03, 8), 8.2), polar(np.linspace(ej + .03, ej - 9.05, 19), foot - .004)]),
                    x1 - .1, xs + .1))
    return c9


def cam10(A, add):
    x0, x1 = X_WEB10
    # 四支輻，其中兩支在兩個掣子的位置，承掣子的鉸耳
    disc = g.ex("x", polar(np.arange(0, 360, 2.5), R_GRV), x0, x1,holes=[g.hcircle(CY, CZ, R_CAM + .2, 64)] +
                windows(4, R_HUB + .3, lambda t: 7.2, 2.5, start=187))
    # 輪轂左段粗（推出桿回位凸耳鎖在它的左面），右段 Ø4.2
    hub = [tube(.64, x1 + .10, (CY, CZ), R_HUB, R_CAM + .002, 64), tube(x1, P.BRK_R[0] - 2.02, (CY, CZ), R_HUB10, R_CAM + .002, 64)]

    def sector(a0, a1, r0, r1, xa, xb):
        return g.ex("x", g.ccw(g.arc(CY, CZ, r1, a0, a1, 24) + g.arc(CY, CZ, r0, a1, a0, 24)), xa, xb)
    s = [disc, *hub, band(*K.CAMS[10][:2], *BAND10, x1 - .15), band(*K.CAMS[11][:2], *BAND11, x1 - .15)]
    c10 = add("DR_Cam10Delivery", s, 2.3)
    # 兩條滾道都是窄輪緣，由四支輻往外伸的腳撐著，中間鏤空（C52 p.136 左上剖視；EP31 Figs. 3、11）。腳的寬度讓開掣子的窗與緩衝柱塞；
    # 輪緣軸向厚：內帶 1.0（Fig. 3 量得 .5–1.2）、外帶 .75–.9（C）；方位 81–206 的外帶是實心，DR_SafetyPawlCam 貼在它的圓周面上。後方 49–62° 多一支腳，把兩圈連在一起（Fig. 3）
    A.cut(c10, *[band_window(11, 1.0, w, 1.6, 5.5, 7.0) for w in ((20, 49), (62, 84), (110, 171), (207, 258), (297, 354))],
          *[band_window(10, .9, w, 1.95, 7.1, 8.5, .25) for w in ((206, 258), (297, 356))],
          band_window(10, .75, (SOLID10, WIN10), 2.7, 7.1, 8.5, .15, .25))
    # 外帶後下端：左界由主齒輪旁的 1.75 直角退到右緣後面約 1 吋；輻板外圈在圓筒面的方位上也去掉（Fig. 3 的圓筒左緣是 X 1.8）
    A.cut(c10, band_strip((17.0, NOTCH10), .7, lambda t, f: min(4.2, f - 1.0), 7.0, 8.5), sector(NOTCH10 - 1, 84, 7.0, 8.5, .7, x1 - .15), sector(110, 150, 7.0, 8.5, .7, x1 - .15))
    # 連接兩圈的腳與承它的輻（C52 p.136：粗圓弧腳接到輪轂）
    e = [tuple(polar(55.5 + q, r)[0]) for r, q in ((2.4, -17.0), (5.9, -7.0), (7.6, -4.9), (7.6, 4.9), (5.9, 7.0), (2.4, 17.0))]
    A.fuse(c10, g.ex("x", g.ccw(e), x0 + .1, x1), sector(50.6, 60.4, BAND11[1] - .3, BAND10[0] + .2, x0 + .1, 5.0))
    # 推出桿回位凸耳：板臂鎖在輪轂左面，尖端半徑 tip_back()、徑向面方位 lug_back()
    az, tip = K.EJ.lug_back(), K.EJ.tip_back()
    w = 1.05
    arm = [(-w, 1.9), (.55, 1.9), (.55, 6.2), (0, 6.9), (0, tip), (-.12, tip - .004), (-.75, tip - .16), (-w, tip - .45)]
    #      (切向, 徑向)：徑向面為切向 0
    c, s_ = math.cos(az * D2R), math.sin(az * D2R)
    poly = [(CY + r * c - t * s_, CZ + r * s_ + t * c) for t, r in arm]
    lug = add("DR_EjectorLug", g.ex("x", poly, .29, .635), .46)
    for t in (-.70, .20):
        A.screw("DR_Screw", .375, .75, P3(.29, cam_rt(az, 2.36, t)), X, "flat", through=[lug], into=c10, parent=c10, hd=.60, seat=.01)
    return c10


# ── 驅動軸、離合器、驅動輪 ───────────────────────────────────────
CUP_D = {"pulley": (.50, .42)}      # 攻牙孔（直徑、深）；其餘 A-572／A-599／C-204 都是 .405×.42


def cup_port(A, key, reach, item=None):
    """油脂杯的攻牙孔（CUP_SEATS[key]），孔底接 .125 油路；reach＝由座面到軸孔的深度。"""
    name, p, n = CUP_SEATS[key]
    p, n = np.array(p), np.array(n)
    d, h = CUP_D.get(key, (.405, .42))
    it = item or name
    if d > .35:                                             # 油路由攻牙孔的孔底開始
        A.oil(it, tuple(p - n * h), tuple(n), depth=max(reach - h, .12))
    else:
        A.oil(it, tuple(p), tuple(n), depth=reach)
    A.cut(it, g.hole(tuple(p + n * .05), tuple(p - n * h), d / 2, 28))


def cup_boss(A, key, r=.42, depth=.35, into=.6):
    """軸承上放油脂杯的凸台與平座。"""
    name, p, n = CUP_SEATS[key]
    p, n = np.array(p), np.array(n)
    A.fuse(name, g.cyl(tuple(p - n * into), tuple(p - n * .06), r, 32))
    A.pad(name, tuple(p), tuple(n), r, depth)


def drive_shaft(A):
    ax = (DY, DZ)
    # 軸承座：平放在底座台面上，兩支螺栓（A-600；LMP p.278「attached to the machine base」）
    T = P.BASE_TOP
    a, b = BRG_X
    s = [g.cyl(P3(a, ax), P3(b, ax), 1.12, 48), g.box(a, b, DY - 2.60, DY + 2.60, T, T + .55), g.box(a, b, DY - .9, DY + .9, T, DZ)]
    brg = A.add("DR_DriveBearing", s, P3((a + b) / 2, ax), parent="FR_Base", bearing=1, cast=dict(fillet=.15, round_=.06, voxel=.06))
    A.cut(brg, g.hole(P3(a - 1, ax), P3(b + 1, ax), R_DRV + .003, 48), g.box(a - 1, a, DY - 3, DY + 3, T - 1, DZ + 3), g.box(b, b + 1, DY - 3, DY + 3, T - 1, DZ + 3),
          g.box(a - 1, b + 1, DY - 3, DY + 3, T - 1, T))
    cup_boss(A, "drive_r")                                  # 油脂杯朝後方（EP31 Fig. 1 #17、#21；C52 p.130 A-600）
    cup_port(A, "drive_r", .80)
    # 兩支 5/8-11×1 1/4 螺栓、兩支 1/4×3/4 定位銷（C52 p.131）
    # 螺栓孔距 4.0、底板長 5.2：C52 p.130 A-600 的圖以軸孔 1.38 換算（4.1、5.4）；螺栓頭要能直直往上抽，不碰軸承筒與油杯座
    for q in (1, -1):
        A.screw("DR_Screw", .625, 1.25, ((a + b) / 2, DY + q * 2.0, T + .55), (0, 0, -1), "hex", through=[brg], into="FR_Base", parent="FR_Base", hh=.42, hd=.94, spot=.9)
        pd = (a + .17 if q > 0 else b - .17, DY + q * 2.41)
        A.pin("DR_BearingDowel", .25, (*pd, T + .54), (*pd, T - .21), through=[brg, "FR_Base"], parent="FR_Base", fit=.0005)
    # 左端軸承：立在底座後橫樑（m11_base._rear，頂面 Z 16.74）上的托座。Fig. 1 只露出軸承筒與杯座，下面被套筒遮住：座腳的外形 C
    xl = BRG_XL
    zr = P.BASE_TOP - 2.06
    A.fuse("FR_Base", g.cyl(P3(xl[0], ax), P3(xl[1], ax), .92, 40),
           g.ex("x", [(9.35, zr - .34), (12.2, zr - .34), (DY + .85, DZ - .5), (DY - .3, DZ + .85), (DY - .85, DZ - .3)], xl[0] + .15, xl[1] - .15),
           g.box(xl[0] - .25, xl[1] + .25, 9.55, 12.2, zr - .3, zr + .32))
    cup_boss(A, "drive_l")                                  # 潤滑手冊 83：左、右軸承各一個油脂杯
    cup_port(A, "drive_l", .85)
    A.cut("FR_Base", g.hole(P3(xl[0] - .5, ax), P3(xl[1] + .5, ax), .503, 40), g.cyl(P3(xl[0] - .6, ax), P3(xl[0], ax), 1.25), g.cyl(P3(xl[1], ax), P3(xl[1] + .6, ax), 1.25))
    # 空心軸
    xr, xs = 15.70 + DX, 14.13 + DX
    body = g.turned(P3(-5.50, ax), X, [(0, .46), (.04, .50), (3.90, .50), (3.90, R_DRV), (xs + 5.5, R_DRV), (xs + 5.5, R_ARM), (xr + 5.46, R_ARM), (xr + 5.50, R_ARM - .04)], 48)
    cav = (11.20 + DX, 14.70 + DX)
    slot = (FLG_L + .2 - THROW - .17, FLG_L + .2 + .17)
    # 彈簧孔一路開到右端，由旋入的調整襯套 C-1299 擋住彈簧；桿、擋圈、彈簧都由右端裝入
    tool = g.turned(P3(7.2, ax), X, [(0, .265), (cav[0] - 7.2, .265), (cav[0] - 7.2, .44), (xr - 6.2, .44)], 32)
    sh = A.add("DR_DriveShaft", body, P3(0, ax), minus=[tool], bevel=0)
    A.cut(sh, g.box(*slot, DY - 1, DY + 1, DZ - .135, DZ + .135))
    A.drive(sh, "rx", "cam", lambda t: -P.CAM_GEAR_T / P.CAM_PINION_T * t, [0, 360])
    A.turn(sh, X)
    x0, x1 = P.CAM_X[9]
    pin = g.gear_profile(P.CAM_PINION_T, P.DRIVE_DP, shift=.25, backlash=.012, k=5, rot=(GEAR_AT + 180) * D2R)
    A.add("DR_DrivePinion", g.ex("x", [(y + DY, z + DZ) for y, z in pin], x0, x1, holes=[g.hcircle(DY, DZ, .502, 32)]), P3((x0 + x1) / 2, ax), bevel=0)
    A.gear("DR_DrivePinion", "DR_Cam09MoldGear", P.CAM_PINION_T, P.CAM_GEAR_T, R_PIN, R_GEAR, X, X, master="cam")
    A.touch("DR_DrivePinion", "DR_Cam09MoldGear", "齒面嚙合", .05)
    col = A.add("DR_PinionCollar", tube(-5.42, xl[0] - .01, ax, .78, .502, 32), P3(-5.1, ax), parent=sh)
    A.pin("DR_PinionPin", 5 / 16, (-5.12, DY, DZ - .77), (-5.12, DY, DZ + .77), through=[col, sh], parent=sh)
    A.pin("DR_PinionPin", 5 / 16, (-1.25, DY, DZ - R_DRV - .005), (-1.25, DY, DZ + R_DRV + .005), through=[sh], parent=sh)
    # 離合器桿、凸緣、擋圈、彈簧
    rod = A.add("DR_ClutchRod", g.cyl(P3(FLG_L - .15, ax), P3(X_COL + .36, ax), .25, 24, ch=.03), P3(X_COL, ax), parent=sh)
    drive_r(A, rod, "x", lambda r: -THROW * (1 - r))
    flg = A.add("DR_ClutchFlange", g.cut(g.turned(P3(FLG_L - .85, ax), X, [(0, 1.18), (.02, 1.20), (.22, 1.20), (.24, .92), (.85, .92), (.85, 1.25), (1.25, 1.25)], 48),
                                       g.hole(P3(5, ax), P3(12, ax), R_DRV + .004, 48)), P3(FLG_L, ax), parent=rod)
    xs = FLG_L + .2
    # 凸緣螺絲 C-1444 穿過長槽與桿，尾端插開口銷 E-42；凸緣兩側各銑一個平面
    A.cut(flg, g.box(FLG_L - .1, FLG_R + .1, DY + .98, DY + 1.5, DZ - .80, DZ + .80))      # 平面銑穿，開口銷才抽得出來
    cs = A.screw("DR_ClutchFlangeScrew", .25, 2.18, (xs, DY - .98, DZ), (0, 1, 0), "fil", through=[flg, rod], parent=flg, hh=.16, hd=.37, spot=.5)
    A.pin("DR_FlangeScrewCotter", 3 / 32, (xs, DY + 1.09, DZ - .25), (xs, DY + 1.09, DZ + .25), through=[cs], parent=cs)       # E-42 3/32×1/2
    rc = A.add("DR_ClutchRodCollar", tube(cav[0] + .52, cav[0] + .87, ax, .42, .251, 28), P3(cav[0] + .70, ax), parent=rod)
    A.pin("DR_ClutchRodPin", .125, (cav[0] + .695, DY, DZ - .40), (cav[0] + .695, DY, DZ + .40), through=[rc, rod], parent=rod)
    bu = A.add("DR_ClutchSpringBushing", g.cut(tube(cav[1], xr - .18, ax, .4385, .265, 32), g.box(xr - .26, xr, DY - 1, DY + 1, DZ - .05, DZ + .05)), P3(cav[1], ax), parent=sh, bevel=0)
    A.spring("DR_ClutchSpring", bu, P3(cav[1] - .002, ax), rc, P3(cav[0] + .872, ax), .68, .08, 14, {"kbd": KB(), "cam": KC()}, ends="closed")
    clutch(A, sh, rod)
    pulley(A)
    return sh


SHOE_A = (3.5, 20.5)                # 摩擦蹄的弧面：滑桿一側 3.5°、鉤片一側 20.5° B：C52 p.130
HOOK_X = (15.36 + DX, 15.60 + DX)   # 離合器臂鉤片的 X
cos45 = math.sqrt(.5)


def clutch(A, sh, rod):
    ax = (DY, DZ)
    hx = (14.20 + DX, 15.50 + DX)
    xr = 14.88 + DX                                         # 摩擦蹄滑桿軸線的 X
    s = [g.cyl(P3(hx[0], ax), P3(hx[1], ax), 1.22, 48)]
    for q in (1, -1):
        s += [g.ex("x", [(DY + q * r, DZ + z) for r, z in ((.6, .62), (4.6, .36), (4.6, -.36), (.6, -.62))][::q], hx[0], hx[0] + .36),
              g.cyl((xr, DY + q * 1.0, DZ), (xr, DY + q * 1.95, DZ), .42, 28), g.box(hx[0], xr, *sorted((DY + q * 1.0, DY + q * 1.95)), DZ - .42, DZ + .42),
              g.cyl((xr, DY + q * 4.0, DZ), (xr, DY + q * 4.62, DZ), .42, 28), g.box(hx[0], xr, *sorted((DY + q * 4.0, DY + q * 4.62)), DZ - .36, DZ + .36)]
        # 臂端的鉤片：由臂端繞到摩擦蹄圓鈕的外面，擋住蹄子往右跑（C52 p.130；EP31 Fig. 6 #10）。兩端相差半圈，左上、右下
        hook = [(4.18, .30), (4.72, .30), (4.72, .74), (5.34, .74), (5.34, .42), (5.90, .42), (5.90, .95), (5.72, 1.15), (4.18, 1.15)]
        s += [g.ex("x", g.ccw([(DY + q * r, DZ - q * t) for r, t in g.fillet(hook, [0, .05, .1, .1, .2, .2, .2, .2, .3])]), *HOOK_X),
              g.box(xr - .33, HOOK_X[1] - .02, *sorted((DY + q * 4.18, DY + q * 4.62)), *sorted((DZ - q * .24, DZ - q * .80)))]
    # 輪轂在斜上方 45° 剖開，螺絲 G-152 橫過剖縫把它夾緊在軸上
    e, n = np.array((cos45, cos45)), np.array((-cos45, cos45))
    pb = np.array((DY, DZ)) + e * 1.25                      # 螺絲軸線與剖縫的交點
    s.append(g.cyl(P3(xr, pb - n * .60), P3(xr, pb + n * .44), .42, 28))
    arm = A.add("DR_ClutchArm", s, P3(xr, ax), bevel=.02)
    A.cut(arm, g.hole(P3(hx[0] - 1, ax), P3(hx[1] + 1, ax), R_ARM + .002, 48),
          g.ex("x", g.ccw([(DY, DZ) + e * u + n * v for u, v in ((.5, -.03), (2.2, -.03), (2.2, .03), (.5, .03))]), hx[0] - .5, hx[1] + .5))
    kx = (hx[0] + .1, hx[1] - .02)
    zk = DZ + R_ARM                                         # 1/4 吋方鍵，一半埋在軸裡
    A.add("DR_ClutchArmKey", g.box(*kx, DY - .125, DY + .125, zk - .125, zk + .135), (sum(kx) / 2, DY, zk), bevel=.01)
    for it in (arm, sh):
        A.cut(it, g.box(kx[0] - .003, kx[1] + .6, DY - .127, DY + .127, zk - .127, zk + .138))
    washer(A, "DR_ClutchArmWasher", P3(xr, pb + n * .441), P3(0, n), .375, 13 / 64, 1 / 16, arm)
    A.screw("DR_ClutchArmScrew", .375, 1.0, P3(xr, pb + n * .505), P3(0, -n), "hex", into=arm, hh=.24, hd=.56, spot=.4)
    A.cut(arm, g.cyl(P3(xr, pb + n * .44), P3(xr, pb + n * 1.4), .42, 32), g.hole(P3(xr, pb), P3(xr, pb + n * .5), .1995, 24))                            # 剖縫上半是通孔
    # 連桿環：前後各一個耳夾住連桿
    col = [g.cyl(P3(X_COL - .3, ax), P3(X_COL + .3, ax), .42, 32)]
    for q in (1, -1):
        for u in (.15, -.33):
            col.append(g.ex("z", g.hull_circles([(X_COL, DY + q * R_COL, .2), (X_COL, DY + q * .2, .28)]), DZ + u, DZ + u + .18))
    cl = A.add("DR_FrictionLinkCollar", col, P3(X_COL, ax), parent=rod, bevel=.01)
    A.cut(cl, g.hole(P3(X_COL - 1, ax), P3(X_COL + .32, ax), .252, 24))
    for q in (1, -1):
        A.cut(cl, g.box(X_COL - .4, X_COL + .4, *sorted((DY + q * .40, DY + q * 1.0)), DZ - .147, DZ + .147))
    A.screw("DR_Screw", .25, 1.0, (X_COL, DY, DZ + .41), (0, 0, -1), "fil", through=[cl, rod], parent=rod, hh=.155, hd=.38, spot=.3)     # 1/4-24×1（C52 p.131）
    r0 = shoe_rho(0.0)
    for q in (1, -1):
        d = RHO_ENG - r0                                    # 脫開時整件往內退的量
        out = R_RIM - .002

        def arc(rr, n=16, d=d, q=q):                        # 蹄面偏在鉤片那一側（C52 p.130 C-125、C-237）：右邊往下、左邊往上
            t = q * np.linspace(-SHOE_A[1], SHOE_A[0], n)[::q] * D2R
            return [(DY + q * (rr * math.cos(a) - d), DZ + rr * math.sin(a)) for a in t]
        rb = out - LEATHER
        head = g.ex("x", g.ccw(arc(rb) + arc(rb - .30)[::-1]), xr - .68, xr + .44)
        rod_ = g.cyl((xr, DY + q * 1.05, DZ), (xr, DY + q * 6.3, DZ), .25, 24, ch=.02)
        stem = g.ex("x", g.ccw([(DY + q * y, DZ - q * z) for y, z in ((4.78, .30), (5.35, .30), (5.75, 1.10), (6.35, 2.00), (6.45, -.30), (5.6, -.30), (4.78, -.30))]), xr - .26, xr + .26)
        lug = [g.ex("z", g.hull_circles([(X_SHOE, DY + q * r0, .22), (xr + .12, DY + q * r0, .26)]), DZ + u, DZ + u + .16) for u in (.15, -.31)]
        # 圓鈕：頂在臂端鉤片的裡面（C52 p.130 C-125 圖）
        knob = [g.ex("x", g.hull_circles([(DY + q * 6.15, DZ - q * .35, .24), (DY + q * 5.62, DZ - q * .78, .30)]), xr - .22, xr + .22),
                g.cyl((xr + .12, DY + q * 5.62, DZ - q * .78), (HOOK_X[0] - .006, DY + q * 5.62, DZ - q * .78), .30, 28, ch=.02)]
        sho = A.add("DR_FrictionShoe", [head, stem, rod_, *lug, *knob], (xr, DY + q * r0, DZ), parent=arm, bevel=.01)
        A.cut(sho, g.box(xr + .29, xr + 1.12, *sorted((DY + q * (r0 - .45), DY + q * (r0 + .45))), DZ - .147, DZ + .147))
        A.cut(arm, g.hole((xr, DY + q * .80, DZ), (xr, DY + q * 5, DZ), .252, 24))
        drive_r(A, sho, "y", lambda r, q=q: q * (shoe_rho(-THROW * (1 - r)) - r0))
        lea = A.add("DR_FrictionBuffer", g.ex("x", g.ccw(arc(out) + arc(rb)[::-1]), xr - .68, xr + .44), (xr, DY + q * (rb - d), DZ), parent=sho, bevel=0)
        for x in (xr - .43, xr + .19):
            for a in (-q * 2.0, -q * 15.5):
                n = np.array((0, -q * math.cos(a * D2R), -math.sin(a * D2R)))
                p = np.array((x, DY + q * (out * math.cos(a * D2R) - d), DZ + out * math.sin(a * D2R)))
                A.screw("DR_BufferScrew", .164, 5 / 16, p, n, "flat", through=[lea], into=sho, seat=.05)
                A.cut(lea, g.turned(p - n * .5, n, [(0, .19), (.55, .19), (.625, .105), (.9, .105)], 24))       # 皮革上的孔比螺絲頭大，螺絲才抽得出來
        pc = np.array((X_COL, DY + q * R_COL, DZ))
        ps = np.array((X_SHOE, DY + q * r0, DZ))
        u = (ps - pc) / np.linalg.norm(ps - pc)
        B = np.stack([u, np.cross((0, 0, 1), u), (0, 0, 1)], 1)
        L = L_LINK
        shape = g.union(g.ex("z", g.hull_circles([(0, 0, .13), (L, 0, .13)]), -.11, .11), g.cyl((0, 0, -.14), (0, 0, .14), .2, 24), g.cyl((L, 0, -.14), (L, 0, .14), .2, 24))
        lk = A.add("DR_FrictionLink", shape, pc, B, cl, local=True)
        A.aim(lk, sho, ps, {"kbd": KB(), "cam": KC()})
        A.joint(lk, cl, pc, "連桿–連桿環")
        A.pin("DR_FrictionLinkPin", .25, pc - (0, 0, .33), pc + (0, 0, .33), through=[lk, cl], parent=cl)
        A.pin("DR_FrictionLinkPin", .25, ps - (0, 0, .31), ps + (0, 0, .31), through=[lk, sho], parent=sho)
    A.touch("DR_FrictionBuffer", "DR_PulleyGear", "接合時皮襯壓緊驅動輪內緣", .30)


MESH_AT = math.degrees(math.atan2(MZ - DZ, MY - DY))        # 驅動輪 → 馬達小齒輪的方位


def pulley(A):
    ax = (DY, DZ)
    x0, x1 = P.PULLEY_GEAR_X
    ro = P.PULLEY_FACE_D / 2
    prof = g.gear_profile(P.PULLEY_T, P.PULLEY_DP, backlash=.010, k=2, rot=(MESH_AT + 180 / P.PULLEY_T) * D2R)
    ring = g.ex("x", [(y + DY, z + DZ) for y, z in prof], x0, x1, holes=[g.hcircle(DY, DZ, ro - .1, 128)])
    rim = g.ex("x", g.circle(DY, DZ, ro, 160), x0 + .24, 15.45 + DX, holes=[g.hcircle(DY, DZ, R_RIM, 160)])
    web = g.ex("x", g.circle(DY, DZ, R_RIM + .1, 128), x0 + .24, x0 + .62,
               holes=[g.hcircle(DY, DZ, 1.0, 48)] + windows(4, 1.75, lambda t: 6.55, 1.35, 45, ax, .5))
    # 右軸承到齒圈之間由輪轂往左伸填滿：EP31 Fig. 1 的主軸由右軸承一直到離合器沒有軸環；長度的分配 C（S080）
    hub = tube(BRG_X[1] + .01, 14.10 + DX, ax, 1.35, .93, 48)
    w = A.add("DR_PulleyGear", [ring, rim, web, hub], P3(x0 + .4, ax), parent="DR_DriveBearing", bevel=0)
    A.drive(w, "rx", "drive", lambda t: P.RPM["pulley"] * 6 * t, [0, 1], extend=True)
    A.turn(w, X)
    # 護罩 C-1647：圓板蓋住輻條，中央的孔套在輪轂上（EP31 Fig. 6 #9；C52 p.130 圖孔徑／外徑 .207）
    xw = x0 + .62
    A.add("DR_PulleyGuard", g.cyl(P3(xw + .001, ax), P3(xw + .061, ax), R_RIM - .03, 160, bore=1.40), P3(xw, ax), parent=w, mat="SteelPaint", bevel=0)      # 照片是上漆的深色平板
    pb = A.add("DR_PulleyBushing", tube(BRG_X[1] + .02, 14.09 + DX, ax, .928, R_DRV + .003, 48), P3(12.4 + DX, ax), parent=w, bearing=1)
    # 輪轂油孔：油杯在輻與輻之間（C52 p.128 圖）
    xo = CUP_SEATS["pulley"][1][0]
    cup_port(A, "pulley", .50, w)
    A.cut(pb, g.hole((xo, DY, DZ + .6), (xo, DY, DZ + 1.0), .0625, 16))


# ── 中間軸 ───────────────────────────────────────────────────────
R_INT = 0.50                        # 中間軸半徑 C
ASM_OD = 4.0625                     # 組字器驅動輪 D-2627 的外徑（4 1/16 吋） A：C52 p.133


VEE_W = .133                        # V 槽在節圓處的半寬 C（m09、m12 的配合件可以讀）
VEE_A = 20.0                        # V 槽半角（度） C


def vee(p, axis, prof_r, od, grooves, ends, bore):
    """V 槽皮帶輪：p 為軸上參考點、grooves 為槽中心的軸向位置、ends 為兩端面（皆沿 axis 自 p 起算）。"""
    def w(r):
        return VEE_W + (r - prof_r) * math.tan(VEE_A * D2R)
    rb = prof_r - .17
    pr = [(ends[0], od - .02), (ends[0] + .02, od)]
    for q in sorted(grooves):
        pr += [(q - w(od), od), (q - w(rb), rb), (q + w(rb), rb), (q + w(od), od)]
    pr += [(ends[1] - .02, od), (ends[1], od - .02)]
    axis = np.asarray(axis, float)
    p = np.asarray(p, float)
    return g.cut(g.turned(p, axis, pr, 96), g.hole(p + axis * (ends[0] - 1), p + axis * (ends[1] + 1), bore, 40))


def spiral_bevel(T, T2, dp, face, hand, bore, phase, back=.18, m=15, spiral=(12.0, 40.0), backlash=.014):
    """螺旋傘齒輪（軸沿 +Z、節錐頂在原點、齒輪朝原點變小）。hand＝±1 兩輪相反；phase 為大端第 0 齒中心的方位（度）。

    齒線是圓弧（展開的節錐面上 sin ψ＝aR＋b／R），spiral 為小端、大端的螺旋角。回傳 (網格, 背面 z, 前端圈)。"""
    delta = math.degrees(math.atan2(T, T2))
    pts, small, _ = g.bevel_teeth(T, dp, delta, face, backlash=backlash, k=3, add=.8, ded=1.05)
    A0 = T / dp / 2 / math.sin(delta * D2R)
    out = []
    Rt = A0 * small
    a_, b_ = np.linalg.solve([[Rt, 1 / Rt], [A0, 1 / A0]], [math.sin(q * D2R) for q in spiral])
    fine = np.linspace(A0, Rt, 401)
    w = np.tan(np.arcsin(a_ * fine + b_ / fine)) / fine
    turn = np.concatenate([[0.0], np.cumsum((w[1:] + w[:-1]) / 2 * -np.diff(fine))])
    for u in np.linspace(1.0, small, m):
        tw = hand * math.degrees(np.interp(-A0 * u, -fine, turn) / math.sin(delta * D2R))
        out.append((pts * u) @ g.rotm("z", tw + phase).T)
    def ang(ring):
        return np.unwrap(np.arctan2(ring[:, 1], ring[:, 0]))
    gap = np.abs(np.diff(np.append(ang(out[0]), ang(out[0])[0] + 2 * math.pi * np.sign(ang(out[0])[-1] - ang(out[0])[0])))).max()
    rbo = bore / math.cos(gap / 2 + .03)                    # 點距不均，用最大間距換算外切半徑

    def inner(a, z):
        return np.column_stack([rbo * np.cos(a), rbo * np.sin(a), np.full(len(a), z)])
    zb = out[0][:, 2].max() + back
    bk = out[0].copy()
    a = np.arctan2(bk[:, 1], bk[:, 0])
    rr = np.hypot(out[0][:, 0], out[0][:, 1]).min() - .01
    bk = np.column_stack([rr * np.cos(a), rr * np.sin(a), np.full(len(a), zb)])
    zs = out[-1][:, 2].min()
    a0, a1 = ang(out[0]), ang(out[-1])
    a1 = a1 - 2 * math.pi * np.round(np.mean(a1 - a0) / 2 / math.pi)
    bores = [inner(a1 + (a0 - a1) * s, zs + (zb - zs) * s) for s in np.linspace(0, 1, 9)]
    # 齒的小端以內是一圈平的端面（C52 p.132 D-2628），齒根不會直接切到軸孔
    nose = tube(zs - .03, zb, (0, 0), np.hypot(out[-1][:, 0], out[-1][:, 1]).min() - .02, bore, 48, ch=.01).xf(np.array([[0, 1, 0], [0, 0, 1], [1, 0, 0]], float))
    return closed_loft([bk, *out, *bores]), zb, nose


def inter(A):
    ax = (IY, IZ)
    x0, x1 = P.INTER_X
    xm = P.BELT_MAIN_X
    # 左端托架（EP31 Fig. 13 #6、Fig. 6 #22）：直立長板貼立柱右壁，上緣兩支螺栓、右下的臂尾一支；凸台往右伸進驅動輪的凹面內
    xa = P.ASM_SHAFT[0]
    yb = sum(BRG_ASM) / 2                                   # 短軸軸承中心
    xw, xe = C["x1"], xm - .05                            # 立柱右壁、凸台端面
    # 外形由 Fig. 13 量得，以 Fig. 6 兩支上螺栓的孔距 3.39 換算
    dy, dz = IY + 9.07, IZ - 37.16                          # 照片讀值以 (−9.07, 37.16) 為準，軸心若平移整片跟著走
    pl = g.fillet([(y + dy, z + dz) for y, z in ((-11.75, 40.60), (-11.70, 38.20), (-10.45, 36.70), (-9.50, 35.0), (-9.32, 32.70), (-8.60, 31.6), (-8.29, 30.15), (-5.75, 30.0),
                                                 (-5.82, 32.0), (-6.45, 32.75), (-6.70, 38.10), (-5.80, 39.0), (-5.75, 40.60))][::-1],
                  [.35, .3, .5, .3, .2, .06, .06, .8, .3, 1.0, .8, .3, .35])
    brk = A.add("DR_InterBracket", [g.ex("x", pl, xw, xw + .60), g.turned(P3(xw + .1, ax), X, [(0, 1.52), (.9, 1.46), (3.0, 1.18), (4.3, 1.08), (xe - xw - .1, 1.07)], 48),
                                    g.box(xw + .3, xw + .68, -8.75 + dy, -5.75 + dy, 30.02 + dz, 32.62 + dz),     # 臂尾比中段厚
                                    g.cyl((xm - 1.35, IY, IZ), (xm - 1.35, IY, IZ + 1.32), .42, 28)],
                P3(xw + .3, ax), parent="FR_Column", bearing=1, cast=dict(fillet=.25, round_=.08, voxel=.07))
    A.cut(brk, g.hole(P3(x0 - .25, ax), P3(xe + 1, ax), .627, 40), g.box(xw - 1, xw, -13, -4, 28, 42), g.box(xe, xe + 1, IY - 2, IY + 2, IZ - 2, IZ + 2),
          g.box(xw - 1, xw + .10, -13, -4, 32.7 + dz, 35.5 + dz), g.box(xw - 1, xw + .10, -7.62 + dy, -4, 35.4 + dz, 38.1 + dz))                            # 臂的中段不貼牆
    cup_port(A, "inter_l", .95, brk)
    for part, L, p in (("DR_InterBracketScrew", 1.75, (-10.10, 39.80)), ("DR_InterBracketScrew", 1.75, (-6.71, 39.80)), ("DR_InterBracketScrewShort", 1.5, (-6.20, 31.15))):
        A.screw(part, .5, L, P3(xw + .60, (p[0] + dy, p[1] + dz)), X_, "hex", hh=.33, hd=.75, through=[brk], into="FR_Column", parent="FR_Column", spot=.8)
    for p in ((-7.50, 32.10), (-6.70, 32.10)):               # 照片約 −8.3、−6.8；左邊那支往右移，讓開立柱裡的 RE_TransferHook
        q = P3(xw + .58, (p[0] + dy, p[1] + dz))
        A.pin("DR_InterBracketDowel", .375, q, (q[0] - 1.125, *q[1:]), through=[brk, "FR_Column"], parent="FR_Column", fit=.0005)
    b0 = A.add("DR_InterBushing", tube(x0 - .02, xe, ax, .625, R_INT + .003, 40), P3((x0 + xe) / 2, ax), parent=brk, bearing=1, bevel=0)
    A.cut(b0, g.hole((xm - 1.35, IY, IZ + .3), (xm - 1.35, IY, IZ + .7), .0625, 16))
    A.cut("FR_Column", g.box(xw, xw + .3, -12.0, -5.6, 38.0 + dz, 40.8 + dz), g.box(xw, xw + .3, IY - 1.7, IY + 1.7, IZ - 1.8, 38.1 + dz),
          g.box(xw, xw + .3, -9.5 + dy, -5.6 + dy, 29.9 + dz, 32.8 + dz))       # 立柱右壁的加工座面
    # 右側兩個凸台在 FR_DistSupport 上：鏜孔、放襯套
    ds = "FR_DistSupport"
    ya, yc = BRG_ASM
    A.cut(ds, g.hole(P3(BRG12[0] - .5, ax), P3(BRG12[1] + .5, ax), .627, 40), g.hole((xa, ya - .5, IZ), (xa, yc + .5, IZ), .502, 36))
    b1 = A.add("DR_InterBushing", tube(*BRG12, ax, .625, R_INT + .003, 40), P3(sum(BRG12) / 2, ax), parent=ds, bearing=1, bevel=0)
    b2 = A.add("DR_InterBushing", g.ring([(-.08, .378), (yc - ya, .378), (yc - ya, .50), (-.002, .50), (-.002, .68), (-.08, .68)], (xa, ya, IZ), (0, 1, 0), 48),
               (xa, yb, IZ), parent=ds, bearing=1, bevel=0)                 # C-870：前端帶凸緣（C52 p.132）
    # 兩個軸承的油孔（油脂杯 A-572，C52 p.135）：貫穿襯套
    for bb, key, r in ((b1, "inter_r", .625), (b2, "asm", .50)):
        _, p, n = CUP_SEATS[key]
        p, n = np.array(p), np.array(n)
        L = float(math.hypot(p[0] - xa, p[2] - IZ)) if key == "asm" else float(p[2] - IZ)             # 座面離軸心
        cup_boss(A, key, into=L - r - .12)
        cup_port(A, key, L - r + .06, ds)
        A.cut(bb, g.hole(tuple(p - n * (L - r + .30)), tuple(p - n * (L - r - .20)), .0625, 16))
    sh = A.add("DR_InterShaft", g.cyl(P3(x0, ax), P3(x1, ax), R_INT, 40, ch=.03), P3(25, ax), parent=brk, bevel=0)
    A.drive(sh, "rx", "drive", lambda t: P.RPM["inter"] * 6 * t, [0, 1], extend=True)
    A.turn(sh, X)
    rp = P.INTER_PULLEY_D / 2
    bore = R_INT + .002
    # 驅動輪 C-584（C52 p.132）：右側是空的，看得到裡面的輪轂；左側中央凹進去套住托架的凸台
    xl, xr = xm - .68, xm + .68
    ip = A.add("DR_InterPulley", g.ring([(0, 1.14), (xe + .02 - xl, 1.14), (xe + .02 - xl, bore), (xr - .04 - xl, bore), (xr - .04 - xl, .94), (xe + .25 - xl, .94), (xe + .25 - xl, 1.36), (.28, 1.36),
                                         (.28, rp - .20), (xr - xl, rp - .20), (xr - xl, rp - .03), (xr - xl - .03, rp), (.03, rp), (0, rp - .03)], P3(xl, ax), X, 96), P3(xm, ax), bevel=0)
    # 止付螺絲 C-74 3/8-16×1 3/8：由輪緣的孔裝進去，鎖在輪轂上、尖端頂進軸
    zs, xs = IZ + 1.795, xm + .42
    A.screw("DR_Screw", .375, 1.375, P3(xs, (IY, zs)), (0, 0, -1), "fil", into=ip, parent=ip, hh=.20, hd=.44)
    A.cut(ip, g.cyl((xs, IY, IZ + 1.6), (xs, IY, IZ + 2.4), .235, 28))
    A.cut(sh, g.hole((xs, IY, IZ + .40), (xs, IY, IZ + .7), .19, 24))
    # 雙槽輪 C-1402：外槽走分類器的交叉皮帶、內槽空著。左端輪轂兩段（EP31 Fig. 9）：小徑套疊字器的小環輪 D-1282（m12_fittings），大徑擋在環輪右邊
    xi, xh = P.BELT_IDLE_X, P.PI_RING_X[1] + .002
    dp_ = A.add("DR_DistPulley", g.union(vee(P3(xi, ax), X, P.DIST_PULLEY_D[1] / 2, P.DIST_PULLEY_D[0] / 2, (0, P.BELT_GROOVE), (-.35, .81), bore),
                                         tube(xh, xi - .30, ax, P.PI_HUB_D / 2, bore, 48),
                                         tube(P.PI_RING_X[0] - .01, xh + .08, ax, P.PI_RING_D[2] / 2, bore, 48, ch=.01)), P3(xi, ax), bevel=0)
    xf = xi + .81                                           # 外面的淺凹盤（EP31 Figs. 6、11）
    A.cut(dp_, g.ring([(-.07, R_INT), (.5, R_INT), (.5, 1.74), (-.03, 1.74)], P3(xf, ax), X, 96))          # 環線半徑＝.77 倍外半徑（C52 p.132）

    def groove_screw(pul, shaft, c, r, top, L=7 / 16):
        """皮帶輪的止付螺絲 1/4-24×L，由上往下鎖：c 是軸上的位置（槽心或沒有槽的寬邊），頭沉在外圓 top 以下，尖端壓在軸（或輪轂）上。"""
        n = np.array((0, 0, -1.0))
        p = np.array(c, float) - n * (r + L - .06)
        A.screw("DR_Screw", .25, L, p, n, "set", into=pul, parent=pul)
        A.cut(pul, g.hole(p - n * .001, np.array(c, float) - n * (top + .3), .127, 20))
        A.cut(shaft, g.hole(p, p + n * (L + .02), .127, 20))
    groove_screw(dp_, sh, P3(xi, ax), R_INT, P.DIST_PULLEY_D[0] / 2)
    # 組字器傳動：主動輪在 +X 側、從動輪在中間軸前方
    za = IZ                                                 # 傘齒輪兩軸必須相交：短軸與中間軸同高（P.ASM_SHAFT 的 Z 應等於 INTER_AXIS 的 Z）
    Ta, Tb, dp = P.AS_BEVEL
    yp = P.BELT_ASM_Y
    ye = yp - .34                                           # 軸端與輪轂前面齊平（EP31 Fig. 9）
    s2 = A.add("DR_AssemblerShaft", g.cyl((xa, IY - .72, za), (xa, ye, za), .375, 32, ch=.02), (xa, yb, za), parent=ds, bevel=0)
    A.drive(s2, "ry", "drive", lambda t: P.RPM["asm_shaft"] * 6 * t, [0, 1], extend=True)
    A.turn(s2, (0, 1, 0))
    # 組字器驅動輪 D-2627 的前面（EP31 Fig. 9 量得）：平緣、直徑 3.21 的環線、淺凹輻板、直徑 1.88/1.72 的環溝、圓潤的輪轂
    def face(r0, r1, dep):
        return g.ring([(-1, r0), (dep, r0), (dep, r1), (-1, r1)], (xa, yp - .34, za), (0, 1, 0), 96)
    pul = g.cut(vee((xa, yp, za), (0, 1, 0), P.ASM_PULLEY_D[0] / 2, ASM_OD / 2, (0,), (-.34, .34), .377), face(1.59, 1.62, .025), face(.94, 1.50, .05), face(.86, .945, .13),
                g.ring([(-.5, .76), (0, .76), (.03, .82), (.10, .87), (-.5, .87)], (xa, yp - .34, za), (0, 1, 0), 96))
    pul = A.add("DR_AssemblerPulley", pul, (xa, yp, za), bevel=0)
    groove_screw(pul, s2, (xa, yp, za), .375, ASM_OD / 2)
    # 節錐頂在兩軸交點；主動輪局部 +Z → +X，從動輪局部 +Z → −Y
    apex = np.array((xa, IY, za))
    Ra = np.array([[0, 0, 1], [1, 0, 0], [0, 1, 0]], float)     # 局部 x→Y、y→Z、z→X
    Rb = np.array([[1, 0, 0], [0, 0, -1], [0, 1, 0]], float)    # 局部 x→X、y→Z、z→−Y
    # 節點方向：主動輪看從動輪在 −Y（局部 180°）；從動輪看主動輪在 +X（局部 0°）
    # 齒線彎曲、旋向照 C52 p.132 的 D-2628 照片（由小端往大端看，靠觀者一側往下彎）
    ga, zba, na = spiral_bevel(Ta, Tb, dp, .55, -1, bore, 180.0)
    gb, zbb, _ =spiral_bevel(Tb, Ta, dp, .55, 1, .377, 180.0 / Tb)
    # 主動輪 D-2628 右側的長輪轂，鍵盤驅動輪 H-2075（大孔的環）套在上面。環的外徑約 3.3、孔 1.97 由 C52 p.132 同頁印有外徑的帶輪比出（B），
    # 模型外徑 3.24、輪轂 1.92。止付螺絲 A-56（1/4-24×5/8）在沒有槽的寬邊，那裡壁厚 .66。輪轂長度由皮帶位置決定（C）
    kb_w = (-.35, .76)                                      # 鍵盤驅動輪從槽心往左、往右的寬
    r_hub, x_hub = .96, P.BELT_KB_X + kb_w[1]
    ha = tube(zba - .02, x_hub - xa, (0, 0), r_hub, bore, 48).xf(np.array([[0, 1, 0], [0, 0, 1], [1, 0, 0]], float))
    hb = tube(zbb - .02, zbb + .16, (0, 0), .58, .377, 32).xf(np.array([[0, 1, 0], [0, 0, 1], [1, 0, 0]], float))
    bd = A.add("DR_BevelDriver", [ga.xf(Ra, apex), na.xf(Ra, apex), ha.xf(Ra, apex)], P3(xa + 1, ax), bevel=0)
    bn = A.add("DR_BevelDriven", [gb.xf(Rb, apex), hb.xf(Rb, apex)], (xa, IY - 1.6, za), bevel=0)
    for w, s, p, r in ((bd, sh, (xa + zba + .27, IY, za), .81), (bn, s2, (xa, IY - zbb - .02, za), .69)):      # 1/4-24×3/8
        q = np.array(p) + (0, 0, r)
        A.screw("DR_Screw", .25, .375, q, (0, 0, -1), "set", into=w, parent=w)
        A.cut(w, g.hole(q - (0, 0, .001), q + (0, 0, .4), .127, 20))
        A.cut(s, g.hole(q, q - (0, 0, .395), .127, 20))
    # 環寬約 .3 倍外徑、槽偏在一側（C52 p.132）。寬的一側朝右：左邊緊接傘齒輪護罩板的右緣 X 30.35（Fig. 11 量得），朝左會撞到（C）
    rk = P.KB_PULLEY_D[0] / 2
    kp = A.add("DR_KeyboardPulley", vee(P3(P.BELT_KB_X, ax), X, rk, rk + .14, (0,), kb_w, r_hub + .002), P3(P.BELT_KB_X, ax), parent=bd, bevel=0)
    wo = VEE_W + .14 * math.tan(VEE_A * D2R)                # 槽口半寬；螺絲在槽口到右端面的中央
    groove_screw(kp, bd, P3(P.BELT_KB_X + (wo + kb_w[1]) / 2, ax), r_hub, rk + .14, 5 / 8)
    mid = 1 - .275 / math.hypot(Ta / dp / 2, Tb / dp / 2)
    A.gear("DR_BevelDriver", "DR_BevelDriven", Ta, Tb, Ta / dp / 2 * mid, Tb / dp / 2 * mid, X, (0, 1, 0), sense=1)
    A.touch("DR_BevelDriver", "DR_BevelDriven", "螺旋傘齒輪齒面嚙合", .10)
    # 半圓鍵 C-276：驅動輪、主動傘齒輪各一（C52 p.133，沒有印尺寸）；在止付螺絲的對側。
    # 1/8×1/2 照一般半圓鍵的比例：不到半圓，頂面在圓心內側 3/64、高出軸面 1/16，所以圓心在軸面外、鍵可以沿徑向抽出（C）
    for w, x in ((ip, xm + .37), (bd, xa + zba + .27)):
        zt = IZ - R_INT - .0625                             # 鍵的頂面（朝 −Z）
        zk = zt - 3 / 64
        A.add("DR_InterKey", g.common(g.cyl((x, IY - .0625, zk), (x, IY + .0625, zk), .25, 48), g.box(x - 1, x + 1, IY - 1, IY + 1, zt, zk + 1)), (x, IY, zt), parent=sh, bevel=0)
        A.cut(sh, g.cyl((x, IY - .0635, zk), (x, IY + .0635, zk), .252, 48))
        # 輪轂的鍵槽全長開通、都在 −Z：軸帶著兩支鍵往右抽出時一路通得過（EP31 裝配順序的相反）
        A.cut(w, g.box(x - 1.6, x + 2.6, IY - .0635, IY + .0635, zt - .004, zt + .2))
    bevel_guard(A, xa)
    A.unit("主動傘齒輪與鍵盤驅動輪", [bd], [(.20, 0, 0), (0, 0, 1)])      # 軸抽走、護罩板拿掉之後
    belt(A)


def bevel_guard(A, xa):
    """組字器傘齒輪護罩 D-4368 與護罩板 D-2632（EP31 Fig. 11 #5、#6；Fig. 13 #10、#11；C52 p.134–135）。

    護罩是一只 U 形托：開口朝斜前方，兩支軸從開口穿出，底下兜住兩個傘齒輪；後方的立片與兩端的角撐住水平的 L 形板；
    右端的扁帶繞過鍵盤皮帶輪後面，鎖在 #12 軸承凸台的背面。板的外緣與扁帶鎖點由 Fig. 11 量得（B），護罩被遮住的部分照目錄圖推定（C）。
    """
    ds, zt = "FR_DistSupport", IZ + 1.74                    # 板的頂面 Z 38.90
    M = np.array((xa - .07, IY - .43))
    d, e = np.array((.69, -.7238)), np.array((.7238, .69))  # U 形的展開方向、開口的法線（水平面內）
    R = np.array([[d[0], 0, -e[0]], [d[1], 0, -e[1]], [0, 1, 0]])
    R = R if np.linalg.det(R) > 0 else R * np.array((1, 1, -1))
    o = np.array((*M, 0.0))
    tp = zt - .102
    U = [(-2.33, tp), (-2.33, IZ - .55), (-1.75, IZ - 1.74), (1.75, IZ - 1.74), (2.33, IZ - .55), (2.33, tp)]
    cup = g.extrude(g.thick(U, .14, .55, cap="butt"), -.58, .58).xf(R, o)
    ears = [M + d * 2.33, M - d * 2.33]
    # 立片偏左後方：主動傘齒輪連同輪轂上的鍵盤驅動輪要能右移 .20 脫開嚙合、再往上提出來
    ep, dp = 2.36, (-.87, -.03)
    post = g.thick([(.35, IZ - 1.74), (1.80, IZ - 1.74), (ep, IZ - 1.05), (ep, tp)], .14, .5, cap="butt")
    R2 = np.array([[e[0], 0, d[0]], [e[1], 0, d[1]], [0, 1, 0]])
    R2 = R2 if np.linalg.det(R2) > 0 else R2 * np.array((1, 1, -1))
    post = g.extrude(post, *dp).xf(R2, o)
    c = M + e * ep + d * sum(dp) / 2                       # 立片中心
    yt = IY + 1.36                                          # 扁帶貼合面的中線（#12 凸台背面的座面在 yt − .06）
    xk = BRG12[0]                                           # #12 右軸承凸台的左端面
    band_ = g.thick([tuple(c - d * .30), (xk - 1.25, yt + .79), (xk, yt + .79), (xk, yt), (xk + 1.40, yt)], .12, .36, cap="butt")
    s = [cup, post, g.ex("z", band_, IZ - 1.02, IZ + .45), *[g.cyl((*q, tp - .42), (*q, tp), .21, 24) for q in ears]]
    gd = A.add("DR_BevelGuard", s, (*M, IZ), parent=ds, cast=dict(fillet=.08, round_=.03, voxel=.04))
    A.pad(ds, (xk + .72, yt - .06, IZ - .28), (0, 1, 0), (1.62, 1.54), .6, sides=X, clear=.5)
    from .m02_magazine import X_CR
    A.cut(gd, g.box(xk - .10, xk + 5.9, yt - 1, yt - .06, IZ - 1.5, IZ + 1.2),
          g.box(X_CR - .45, X_CR + .41, IY + 1.4, IY + 3, IZ - 1.3, IZ - .50))                 # 扁帶左段下緣讓開曲柄軸
    for x, dz in ((xk + .42, .18), (xk + .90, -.60)):       # Fig. 11 量得
        A.screw("DR_BevelGuardScrew", .25, .75, (x, yt + .06, IZ + dz), (0, -1, 0), "round", through=[gd], into=ds, parent=ds, hh=.15, hd=.45, spot=.4)
    # L 形板：外角在右後方，內緣往下折一道邊
    x1, y1 = xa + 2.35, IY + 2.12
    pl = g.fillet([(x1, y1), (x1, IY - 1.75), (ears[0][0] + .24, ears[0][1] - .06), (ears[0][0] - .22, ears[0][1] - .10), (xa + 1.06, IY - 1.45), (xa + 1.06, IY + .62),
                   (ears[1][0] + .05, IY + .62), (ears[1][0] - .24, ears[1][1] - .10), (ears[1][0] - .10, ears[1][1] + .24), (xa - 1.3, y1)][::-1],
                  [.4, .15, .15, .2, .3, .2, .15, .15, .4, .75])
    lip = g.ex("z", g.thick([(xa + 1.12, IY - 1.30), (xa + 1.12, IY + .67), (xa - 1.2, IY + .67)], .10, .3, cap="butt"), zt - .42, zt - .05)
    pt = A.add("DR_BevelGuardPlate", g.union(g.ex("z", pl, zt - .10, zt), lip), (*M, zt), parent=gd, bevel=.01)
    for q in ears:
        A.screw("DR_BevelGuardPlateScrew", .164, .375, (*q, zt), (0, 0, -1), "round", through=[pt], into=gd, parent=gd, hh=.10, hd=.29)


def tangent(c1, r1, c2, r2, side):
    """兩圓外公切線：回傳 (法向, 圓 1 切點, 圓 2 切點)。"""
    a, b = np.array(c1, float), np.array(c2, float)
    d = b - a
    L = np.hypot(*d)
    u = d / L
    n = np.array((-u[1], u[0])) * side
    s = (r1 - r2) / L
    m = u * s + n * math.sqrt(1 - s * s)
    return m, a + m * r1, b + m * r2


def _cup_seats():
    """油脂杯座：{代號: (物件名, 攻牙孔口的座面中心, 朝外單位向量)}（給模組 13）。方向的依據見 docs/modules/10.md。"""
    r = lambda a: (sin(a * D2R), cos(a * D2R))
    back = (0.0, *r(5.0)[::-1])                             # 朝後、上仰 5°
    (sx, cx), (su, cu) = r(15.0), r(7.5)
    br = (sx, cx * cu, cx * su)                             # 右軸承直管 A-599 往 +X 偏 15°、上仰 7.5°：Fig. 1 的 21 號在右支架右側，讓開馬達後腳與支架自己的油管
    s, c = r(31.5)                                          # 由鉛直往 +X 傾
    xr, xl, up = sum(BRG_X) / 2, sum(BRG_XL) / 2, (0.0, 0.0, 1.0)
    t = {"drive_r": ("DR_DriveBearing", (xr + 1.35 * br[0], DY + 1.35 * br[1], DZ + 1.35 * br[2]), br),
         "drive_l": ("FR_Base", (xl, DY + 1.30 * back[1], DZ + 1.30 * back[2]), back),
         "cam_l": ("FR_CamBracketL", (sum(P.BRK_L) / 2, CY, CZ + 2.35), up),
         "cam_r": ("FR_CamBracketCap", (9.10, CY, CZ + 2.30), up),       # 直立油杯，在拉桿耳的右邊（EP31 Figs. 1、3）
         "inter_l": ("DR_InterBracket", (P.BELT_MAIN_X - 1.35, IY, IZ + 1.32), up),
         "inter_r": ("FR_DistSupport", (BRG12[0] + .80, IY, IZ + 1.20), up),
         "asm": ("FR_DistSupport", (P.ASM_SHAFT[0] + 1.12 * s, BRG_ASM[0] + .80, IZ + 1.12 * c), (s, 0.0, c)),
         "pulley": ("DR_PulleyGear", ((BRG_X[1] + P.PULLEY_GEAR_X[0] + .24) / 2, DY, DZ + 1.35), up)}
    return {k: (n, tuple(float(v) for v in p), tuple(float(v) for v in d)) for k, (n, p, d) in t.items()}


def belt(A):
    """平皮帶 C-1661：包在驅動輪平面與中間軸驅動輪上，穿過後橫梁的窗。沒有惰輪：C-1623 只用在 72-90 兩用機（潤滑手冊第 81 點，S081）。"""
    w, t = P.BELT_MAIN
    xm = P.BELT_MAIN_X
    r1, r2 = P.PULLEY_FACE_D / 2, P.INTER_PULLEY_D / 2
    c1, c2 = (DY, DZ), (IY, IZ)
    lo, _, _ = tangent(c1, r1, c2, r2, 1)                   # 下股（前側）
    up, _, _ = tangent(c1, r1, c2, r2, -1)                  # 上股
    a_lo, a_up = (math.degrees(math.atan2(m[1], m[0])) for m in (lo, up))

    # 驅動輪：由下股切點逆時針（經下、後方）到上股切點；中間軸輪：由上股到下股（經上、前方）
    s1, e1 = a_lo % 360, a_up % 360 + 360
    s2, e2 = a_up % 360, a_lo % 360
    v_lo, v_up = (np.array((math.sin(a * D2R), -math.cos(a * D2R))) for a in (e2, s2))
    v_lo = v_lo if v_lo @ np.subtract(c1, c2) > 0 else -v_lo                  # 兩股都取由中間軸往驅動輪的方向
    v_up = v_up if v_up @ np.subtract(c1, c2) > 0 else -v_up
    # 實機是一條、在皮帶扣處解開；剛體的整圈套在軸上永遠拿不下來，所以分段。驅動輪包了 180 度以上，下股只能帶走前 172 度，
    # 其餘跟著上股；兩股都往後下方沿自己抽出。中間軸輪上的一段只能往前，前面又有面板架，所以自成一段
    m, gap = s1 + 172, .003
    dg = lambda r: gap / r / D2R

    def path(e, k):
        a, b = r1 + e, r2 + e
        if k == 0:
            q = np.array(polar(e2, b, c2)[0]) + v_lo * gap
            return [tuple(q)] + g.arc(*c1, a, s1, m - dg(r1), 60)
        if k == 1:
            q = np.array(polar(s2, b, c2)[0]) + v_up * gap
            return g.arc(*c1, a, m + dg(r1), e1, 14) + [tuple(q)]
        return g.arc(*c2, b, s2 + dg(r2), e2 - dg(r2), 28)
    for k, c in ((0, c1), (1, c1), (2, c2)):
        q = A.add("DR_InterBelt", g.ex("x", g.ccw(path(t, k) + path(.004, k)[::-1]), xm - w / 2, xm + w / 2), P3(xm, c), parent=None, bevel=0)
        if k < 2:
            A.route(q, [(0, *((v_lo, v_up)[k] * 30))])
    A.touch("DR_InterBelt", "DR_PulleyGear", "皮帶包在驅動輪平面上", .30)
    A.touch("DR_InterBelt", "DR_InterPulley", "皮帶包在中間軸輪上", .30)


# ── 停機連桿（LMP Fig. 4-21、7-21；正常位置＝pawl 壓住上停止桿、離合器脫開） ─────────
def rot2(p, c, a):
    """(y,z) 或 (x,y) 平面內繞 c 轉 a 弧度。"""
    s, k = math.sin(a), math.cos(a)
    u, v = p[0] - c[0], p[1] - c[1]
    return np.array((c[0] + u * k - v * s, c[1] + u * s + v * k))


def solve(f, a, b):
    """二分法求 f＝0。兩端必須異號。"""
    fa, fb = f(a), f(b)
    if fa == 0 or fb == 0:
        return a if fa == 0 else b
    if (fa > 0) == (fb > 0):
        raise ValueError(f"二分法兩端同號：f({a:.4f})＝{fa:.4g}、f({b:.4f})＝{fb:.4g}")
    for _ in range(70):
        m = (a + b) / 2
        v = f(m)
        if (v > 0) == (fa > 0):
            a, fa = m, v
        else:
            b = m
    return (a + b) / 2


deg, sin, cos = math.degrees, math.sin, math.cos
CUP_SEATS = _cup_seats()            # 油脂杯座（模組 13 讀這個表掛杯子）
ST = K.ST
YB = C["y1"] + .06                  # 立柱後壁外面

# 掣子（局部座標：x＝世界 X、u＝由鉸銷往前端、w＝切線方向且轉動時走在前面的那側為正；原點在鉸銷中心）
R_GRV = 7.85                        # 凸輪 10 輻板外半徑
R_TIP = 8.23                        # 掣子前端半徑：驅動軸表面離凸輪軸 8.27
Z_TAIL = 28.00                      # 上停止桿尾端頂面（壓下 1/4 吋時）；要低於傳送滾子中心，滾子才壓得到掣子
Y_TAIL = 2.97                       # 尾端後緣：傳送滾子在 Y 3.05 以後
Y_ROLL = 3.05                       # 傳送滾子前端面
AZ_C = 180 + deg(math.asin((CZ - Z_TAIL) / R_TIP))          # 停機掣子壓住尾端的那個角的方位
LEAD = 3.37                         # 掣子中心線與該角的夾角：略傾斜，讓安全掣子的緩衝螺絲靠近掣子
PSI = {"stop": AZ_C - LEAD, "safe": AZ_C - LEAD + ST.HIT - ST.SAFE_AT}
W_P = 1.55 / 2
U_H = 4.60                          # 鉸銷離凸輪軸（沿掣子方向）
W_H = R_TIP * sin(LEAD * D2R) - W_P
U_TIP = R_TIP * cos(LEAD * D2R) - U_H
F_P = {"stop": .55, "safe": .25}    # 外側面離鉸銷（x）：停機掣子的前端塊與夾板 C-51 同面
X_H = {"stop": ST.push_x(K.DL.TRAVEL) - .55, "safe": 3.65 - .25}        # 推到底時停機掣子外側面平行凸輪面
X_BACK = -.25                       # 掣子內側面
X_ROOF = 4.66                      # 內帶下方讓位窗的頂面（凸緣 68、71：調整螺絲 C-47 頂在這裡）


def _az(a):
    return np.array((cos(a * D2R), sin(a * D2R)))


def pawl_yz(k, u, w, t=0.0):
    """掣子座標 (u, w) 在凸輪角 t 的世界 (Y, Z)。"""
    e, n = _az(PSI[k] + t), _az(PSI[k] + t + 90)
    u, w = np.asarray(u, float), np.asarray(w, float)
    return CY + (U_H + u) * e[0] + (W_H + w) * n[0], CZ + (U_H + u) * e[1] + (W_H + w) * n[1]


def face_x(k, a, u):
    """掣子往外轉 a（弧度；0＝平行凸輪面）時，外側面在離鉸銷徑向距離 u 處的 X。"""
    return X_H[k] + F_P[k] / cos(a) + u * math.tan(a)


def max_a(k, u, lim):
    """外側面在各點（徑向距離 u）不超過 X 上限 lim 時，掣子能往外轉的最大角度。"""
    a = 0.0
    for _ in range(6):
        a = float(np.arctan((lim - X_H[k] - F_P[k] / cos(a)) / u).min())
    return a


U_ROLL = float((np.array((Y_ROLL - CY, K.DL.roll_at(K.DL.angle_of(K.DL.TRAVEL))[1] - CZ)) @ _az(PSI["stop"])) - U_H)
A_FREE = {k: solve(lambda a, k=k: face_x(k, a, U_ROLL) - ST.FREE_X, 0.0, .4) for k in PSI}
U_END = U_TIP + F_P["stop"] * sin(A_FREE["stop"]) + .03      # 推平時前端的徑向距離（自由姿態才切到 R_TIP）
A_CLR = solve(lambda a: face_x("safe", a, U_END) - (ST.LEVER_X[0] - 1 / 16), -.2, .2)      # 安全掣子離停止桿 1/16


def _roll_lim(y, z, c):
    """傳送滾子（中心 c＝(X, Z)）左側表面在各點的 X；沒有蓋到為 99。"""
    d = np.abs(z - c[1])
    m = (y > Y_ROLL - .01) & (d < K.DL.ROLL_R)
    lim = np.full(len(y), 99.0)
    lim[m] = c[0] - np.sqrt(K.DL.ROLL_R ** 2 - d[m] ** 2)
    return lim


_GU, _GW = (q.ravel() for q in np.meshgrid(np.linspace(U_TIP - 1.0, U_END, 41), np.linspace(-W_P, W_P, 125)))


def stop_kbd(v):
    """kbd 段停機掣子的角度：傳送滾子由滑座位置推開它。"""
    s = demo.schedule()
    x = demo.DELIV_LEN * K.cyc(min(1.0, max(0.0, (v - s["del0"]) / demo.DELIV_DT)))
    y, z = pawl_yz("stop", _GU, _GW)
    return min(A_FREE["stop"], max_a("stop", _GU, _roll_lim(y, z, K.DL.roll_at(K.DL.angle_of(x)))))


# 緩衝柱塞 C-1270：柱身推螺絲 49（球端），偏心圓頭在內帶凹底讓移轉滾子壓
STEM = (1.266, -.71, .22)           # u, w, 半徑
HEAD = (1.28, -.87, .30)            # C：外緣止於半徑 6.31，移轉滾子（中心在 6.20）跨過凹孔時外側仍有滾道承住
SCR49 = (1.32, -.54)
R38 = .1875
X_STEM = 4.38                       # 柱身左端（平時）
_c49 = (X_STEM - .001 - R38 - X_H["safe"] - SCR49[0] * sin(A_FREE["safe"])) / cos(A_FREE["safe"])


def _s49(a):
    return _c49 * cos(a) + SCR49[0] * sin(a)


S_FULL = _s49(A_FREE["safe"]) - _s49(A_CLR)                 # 柱塞行程


@lru_cache(None)
def _head_min(t):
    """凸輪角 t 時，移轉滾子在圓頭範圍內的最左 X（沒有蓋到為 99）。"""
    r, a = np.meshgrid(np.linspace(0, HEAD[2] - .02, 12), np.linspace(0, 2 * math.pi, 73))
    y, z = pawl_yz("safe", HEAD[0] + r * np.cos(a), HEAD[1] + r * np.sin(a), t)
    xr, zr = K.TR.roll(t)
    d = np.abs(z - zr)
    ok = (d < K.TR.ROLL_R) & (np.abs(y - K.TR.ROLL_Y) < .42)
    return float((xr - np.sqrt(K.TR.ROLL_R ** 2 - d[ok] ** 2)).min()) if ok.any() else 99.0


@lru_cache(None)
def head_top():
    """圓頭端面平時的 X：滾子到第一行程底時剛好壓下 S_FULL。"""
    return min(_head_min(float(t)) for t in np.arange(266, 273.01, .1)) + S_FULL


def buffer_s(t):
    return max(0.0, head_top() - _head_min(round(float(t), 6))) if 250 < t < 285 else 0.0


@lru_cache(None)
def _pawl_table(k):
    """cam 段的掣子角度表：不可超過滾子、停止桿側面（與緩衝）允許的角度；放開後由彈簧在 2° 內推回。"""
    t0, t1 = (0.0, 30.0) if k == "stop" else (250.0, 300.0)
    ts = np.arange(t0, t1 + .01, .05)
    u, w = _GU, _GW
    af = A_FREE[k]
    lift = float(tail_theta(ST.HIT))
    out, prev = [], (0.0 if k == "stop" else af)
    for t in ts:
        y, z = pawl_yz(k, u, w, t)
        lim = _roll_lim(y, z, K.DL.roll(float(t))) if k == "stop" else np.full(len(u), 99.0)
        h = (y - PU[0]) * math.tan(lift)
        lo = np.interp(y, [2.6, 2.85, Y_TAIL], [27.45, 27.6, 27.86]) + h - .03
        m = (y < Y_TAIL + .02) & (z > lo) & (z < Z_TAIL + h - .002)
        lim[m] = np.minimum(lim[m], ST.LEVER_X[0] - (.006 if k == "safe" else 0.0))
        a = min(af, max_a(k, u, lim), prev + af * .05 / 2)
        if k == "safe":
            s = buffer_s(t)
            if s > 1e-9:
                a = min(a, solve(lambda q: _s49(af) - _s49(q) - s, -.2, .4))
        out.append(a)
        prev = a
    return ts, np.array(out)


def pawl_cam(k, t):
    ts, a = _pawl_table(k)
    return float(np.interp(t, ts, a, right=A_FREE[k])) if t >= ts[0] else A_FREE[k]


# 停止桿：上桿 26（BB-197）→ 螺絲 33 → 下桿 27（BB-198）→ 叉桿前臂。平面座標 (Y, Z)，θ 為上桿尾端抬起的角度（壓下＝0）
SHY = 1.10                          # 直立軸 28 的 Y
XS = sum(ST.LEVER_X) / 2
PU = (SHY, Z_TAIL)                  # 上桿樞銷 29
Z_S = 25.70                         # 螺絲 33 的高度
Y_S = 1.42                          # 螺絲尖端
RN1, RN2 = .17, .16                 # 下桿上、下端圓頭
Y_F0 = 3.10                         # 叉桿前臂的受推面（脫開時）
E0 = (Y_F0 - RN2, 22.28)            # 下桿下端圓頭中心（脫開時）
GAP39 = 1 / 32                      # 接合時下桿下端離叉桿前臂 A：LMP p.279


def tail_theta(t):
    """凸輪角 t（358.4–360）時，停機掣子的角把上停止桿壓到的角度。"""
    q = np.array((CY, CZ)) + R_TIP * _az(AZ_C - (360 - t))
    return math.atan2(q[1] - PU[1], q[0] - PU[0])


TH_F = tail_theta(ST.HIT)           # 放開時尾端抬起的角度


def lower_a(th, zl):
    """上桿抬起 th 時下桿的轉角（下桿上端圓頭貼著螺絲端面）。"""
    q, n = rot2((Y_S, Z_S), PU, th), (-cos(th), -sin(th))

    def gap(b):
        h = rot2((Y_S - RN1, Z_S), (SHY, zl), b)
        return (h[0] - q[0]) * n[0] + (h[1] - q[1]) * n[1] - RN1
    return solve(gap, -.5, .1)


def arm_gap(th, r, zl):
    """下桿下端與叉桿前臂的距離；r＝離合器脫開量。"""
    y = rot2(E0, (SHY, zl), lower_a(th, zl))[0] + RN2
    f = ST.fork(r)
    a = K.rot((ST.FORK_PIN[0], Y_F0), f, ST.FORK_PIN)
    return min(a[1] + (x - a[0]) * math.tan(f * D2R) for x in ST.LEVER_X) - y


Z_L = solve(lambda z: arm_gap(TH_F, 0.0, z) - GAP39, 23.0, 24.5)            # 下桿樞銷 30 的高度：放開時剛好留 1/32（再高，下桿就碰不到螺絲 33）


@lru_cache(None)
def _chain():
    th = np.linspace(0, TH_F, 161)
    lo = np.array([lower_a(q, Z_L) for q in th])
    r = np.array([0.0 if arm_gap(q, 0.0, Z_L) >= 0 else solve(lambda c: arm_gap(q, c, Z_L), 0.0, 1.02) for q in th])
    r[0] = 1.0
    return th, lo, r, solve(lambda q: arm_gap(q, 0.0, Z_L), 0.0, TH_F)      # 最後一項：剛碰到前臂的角度


def theta_kbd(v):
    s = demo.schedule()
    th, _, r, t0 = _chain()
    if v <= s["st0"]:
        return 0.0
    if v < s["st1"]:
        k = r > 0
        return float(np.interp(demo.clutch(v), np.append(r[k], 0.0)[::-1], np.append(th[k], t0)[::-1]))
    return t0 + (TH_F - t0) * K.cyc(min(1.0, (v - s["st1"]) / .03))


def theta_cam(t):
    return tail_theta(t) if t > ST.HIT else TH_F


def r_of(th):
    a, _, r, t0 = _chain()
    return 0.0 if th >= t0 else float(np.interp(th, a, r))


def lo_of(th):
    a, lo, _, _ = _chain()
    return float(np.interp(th, a, lo))


@lru_cache(None)
def KC():
    """cam 段取樣點：掣子碰到停止桿、停止桿碰到叉桿的轉折都要在內。"""
    t1 = solve(lambda t: tail_theta(t) - _chain()[3], ST.HIT, 360.0)
    return np.unique(np.concatenate([[0.0, t1], np.linspace(ST.HIT, 360, 41)]))


@lru_cache(None)
def KB():
    s = demo.schedule()
    return np.unique(np.concatenate([[0.0, s["kbd_end"]], np.linspace(s["st0"], s["st1"], 41), np.linspace(s["st1"], s["st1"] + .03, 13)]))


def drive_r(A, it, ch, f):
    """隨離合器脫開量 r 動的通道（正常位置 r＝1）：kbd 段接合、cam 段末脫開。"""
    A.drive(it, ch, "kbd", lambda v: f(demo.clutch(v)) - f(1.0), KB())
    A.drive(it, ch, "cam", lambda t: f(r_of(theta_cam(t))) - f(0.0), KC())


def drive_th(A, it, ch, f):
    A.drive(it, ch, "kbd", lambda v: f(theta_kbd(v)) - f(0.0), KB())
    A.drive(it, ch, "cam", lambda t: f(theta_cam(t)) - f(TH_F), KC())


# 人工起停的手柄組（平面座標 X, Y）
R_STUD = .125                       # 端柱 45 的頸部半徑（給模組 05）：兩支連接桿寬 .42，叉口各留 .08
X_ROD = sum(ST.ROD_X) / 2
B50 = (3.20, -16.10)                # 手柄支點：LINE49 約 (3.6, −15.3)，往左前移以避開間隔楔桿的走道
L_H, L_A, L_K = 4.07, 1.30, 2.14    # 柄長、短臂（.32）、連桿 E-149 孔距 C：C52 p.126 比例
AZ_H = -25.0                        # 柄的方位（中間位置）
AZ_A = AZ_H + 84.0
A47 = (B50[0] + L_A * cos(AZ_A * D2R), B50[1] + L_A * sin(AZ_A * D2R))
R66 = (X_ROD, A47[1] + math.sqrt(L_K ** 2 - (A47[0] - X_ROD) ** 2))         # 連接桿前端銷
AZ_D = 90 + deg(math.asin((B50[0] - X_ROD) / (L_A + L_K)))                  # 死點：短臂與連桿成一直線
S_STOP = B50[1] + (L_A + L_K) * sin(AZ_D * D2R) - R66[1]                    # 連接桿由中間到死點往後的行程
Y52 = SHY + .18 + 1 / 32 + R38      # 偏心柱 52 的 Y（離下臂 1/32）
SLOT_Y = ST.stud(1.0)[1] - R_STUD - S_STOP                                  # E-152 後叉的槽底：推到底時正好把端柱推到脫開


def _ov(over, name, **ch):
    """覆寫某件的總位移；同名的第二主控座標架歸零。"""
    over.setdefault(name, {}).update(ch)
    over.setdefault(f"TRK_{name}_cam", {}).update({c: 0.0 for c in ch})


def clutch_over(r):
    """離合器脫開量 r 時，叉桿、凸緣、離合器桿、摩擦蹄、連桿的覆寫值。"""
    o = {}
    dx = -THROW * (1 - r) + ST.FORK_GAP * max(0.0, r - 1)     # 推過頭時（安全停機最多約 .29）凸緣貼著叉尾走
    _ov(o,"DR_ForkedLever", rz=ST.fork(r))
    _ov(o, "DR_ClutchRod", x=dx)
    r0, r1 = shoe_rho(0.0), shoe_rho(dx)
    for i, q in enumerate((1, -1)):
        _ov(o, f"DR_FrictionShoe_00{i + 1}", y=q * (r1 - r0))
        a = deg(math.atan2(q * (r1 - R_COL), X_SHOE - X_COL - dx) - math.atan2(q * (r0 - R_COL), X_SHOE - X_COL))
        _ov(o, f"DR_FrictionLink_00{i + 1}", rx=0.0, ry=0.0, rz=(a + 180) % 360 - 180)
    return o


def release(dy):
    """安全停機用（模組 05）：端柱 45 由接合位置往後推 dy（吋）→ {物件: {通道: 值}}。dy ≥ .266 時離合器完全脫開。"""
    y0 = ST.stud(0.0)[1]
    return clutch_over(solve(lambda r: ST.stud(r)[1] - y0 - dy, -.05, 1.6))


def hand(pos):
    """人工起停的姿態覆寫值：stop＝手柄往後推到死點；start＝往前拉到底，上臂 53 把掣子推離停止桿 1/16。"""
    o = {}
    if pos == "stop":
        s = S_STOP
        o.update(clutch_over(1.0))
    else:
        a = START_A
        s = -(Y52 - (SHY + (.18 + R38 - (XS - X_ROD) * sin(a)) / cos(a)))      # 偏心柱貼著轉過 a 的下臂
        _ov(o, "DR_VerticalLever", rz=deg(a))
    r = (R66[0], R66[1] + s)
    d = math.dist(B50, r)
    ar = deg(math.atan2(r[1] - B50[1], r[0] - B50[0]))
    b = ar - deg(math.acos(min(1.0, (d * d + L_A ** 2 - L_K ** 2) / (2 * d * L_A)))) - AZ_A
    a1 = K.rot(A47, b, B50)
    k0, k1 = (deg(math.atan2(q[1] - p[1], q[0] - p[0])) for p, q in ((A47, R66), (a1, r)))
    _ov(o, "DR_StartRod", y=s)
    _ov(o, "DR_StartLever", rz=b)
    _ov(o, "DR_StartLink", rz=k1 - k0 - b)
    return o


# 上臂 53：端部圓弧（X, Y, r）平時離掣子 1/64
R53 = .10
X_TIP53 = face_x("stop", A_FREE["stop"], U_TIP)
P53 = (X_TIP53 + 1 / 64 + R53, 2.72)
START_A = solve(lambda a: K.rot(P53, deg(a), (XS, SHY))[0] - R53 - (ST.LEVER_X[0] - 1 / 16), 0.0, .7)      # 直立起動桿的轉角
Z53 = (28.95, 29.45)


# ── 掣子（C-188、C-1268）與凸輪 10 上的座 ────────────────────────
class PawlFrame:
    """掣子自由姿態的局部座標（x, u, w）→ 世界座標。"""

    def __init__(self, k):
        a, e, n = A_FREE[k], np.array((0, *_az(PSI[k]))), np.array((0, *_az(PSI[k] + 90)))
        x = np.array((1.0, 0, 0))
        self.R = np.stack([cos(a) * x - sin(a) * e, cos(a) * e + sin(a) * x, n], 1)
        self.o = np.array((X_H[k], *pawl_yz(k, 0.0, 0.0)))

    def p(self, x, u, w):
        return self.R @ np.array((x, u, w), float) + self.o

    def m(self, mesh):
        return mesh.xf(self.R, self.o)


def yz_poly(k, pts):
    """徑向、切向座標的多邊形 → 世界 (Y, Z) 輪廓。"""
    return g.ccw([tuple(float(c) for c in pawl_yz(k, u, w)) for u, w in pts])


def rect_uw(u0, u1, w0, w1):
    return [(u0, w0), (u1, w0), (u1, w1), (u0, w1)]


C47 = (1.50, .36)                   # 調整螺絲：尖端頂在內帶的凸耳上（內帶中線半徑 6.10）
C52 = (2.02, -.32)                  # 壓簧
G113 = (.80, .32)                   # 安全掣子的止擋螺絲


def pawls(A):
    c10 = "DR_Cam10Delivery"
    for k, part in (("stop", "DR_StopPawl"), ("safe", "DR_SafetyPawl")):
        F, xh, stop = PawlFrame(k), X_H[k], k == "stop"
        t = -X_BACK
        slab = g.ex("x", g.fillet([(.1, -W_P), (U_TIP + .4, -W_P), (U_TIP + .4, W_P), (.1, W_P), (-.42, .42), (-.42, -.42)], [.05, .0, .0, .05, .25, .25]), -t, t)
        slab = g.cut(slab, g.box(-t - .1, t + .1, -1, .34, -.25, .25))                       # 尾端的方口：夾住凸輪的中間耳（C52 p.142 C-188、C-1268）
        s = [slab]
        ub = U_TIP - .5                                     # 夾板止於前端 1/2 吋之前
        if stop:
            s.append(g.ex("x", g.rect(ub, -W_P, U_TIP + .4, W_P), t - .05, F_P[k]))
        lim = g.cyl(P3(0, (CY, CZ)), P3(8, (CY, CZ)), R_TIP, 720)
        if stop:                                            # 推平時前端也不可伸得更低，才不會把停止桿再往下壓
            flat = g.cyl((-1, -U_H, -W_H), (2, -U_H, -W_H), R_TIP + .022, 720)
            s = [g.common(g.union(*s), flat)]
        it = A.add(part, g.common(F.m(s[0]), lim), F.o, F.R, c10, bevel=.006)
        A.out(it, (0, *_az(PSI[k])))                        # 拆鉸銷後沿徑向往外抽，尾端方口離開中間耳
        f0 = A_FREE[k]
        if stop:
            sc =demo.schedule()
            kn = np.unique(np.concatenate([[0.0], np.linspace(sc["del0"], sc["kbd_end"], 121), np.linspace(sc["st0"] - .1, sc["st0"] + .02, 25)]))
            A.drive(it, "rz", "kbd", lambda v: deg(f0 - stop_kbd(v)), kn)
            A.drive(it, "rz", "cam", lambda q: -deg(pawl_cam("stop", q) - pawl_cam("stop", 0.0)), np.unique(np.concatenate([np.arange(0, 30.01, .1), [360.0]])))
        else:
            A.drive(it, "rz", "cam", lambda q: deg(f0 - pawl_cam("safe", q)), np.unique(np.concatenate([[0.0], np.arange(255, 299.01, .1), [360.0]])))
        n = F.R[:, 2]
        A.turn(it, n)
        # 鉸耳三片：由凸輪 10 的輻板伸出，中間那片在掣子尾端的方口裡
        B = np.stack([np.array(X, float), np.array((0, *_az(PSI[k]))), F.R[:, 2]], 1)
        for w0, w1, ro, re in ((W_P + .012, W_P + .32, .45, .38), (-W_P - .32, -W_P - .012, .45, .38), (-.235, .235, .28, .28)):
            ear = g.hull([(X_WEB10[1] - .31 - xh, -ro), (X_WEB10[1] - .31 - xh, ro), *[(re * cos(q), re * sin(q)) for q in np.linspace(-1.5, 1.5, 17)]])
            A.fuse(c10, g.extrude(ear, w0, w1).xf(B, F.o))
        pin = A.pin("DR_PawlPin", .25, F.p(0, 0, -W_P - .50), F.p(0, 0, W_P + .50), through=[it, c10], parent=c10)
        A.pin("DR_PawlCotter", 3 / 32, F.p(-.25, 0, W_P + .41), F.p(.25, 0, W_P + .41), through=[pin], parent=pin)      # E-42 3/32×1/2（C52 p.69）
        # 內、外帶下方的讓位窗
        u7 = 7.05 - U_H                                     # 兩帶之間
        xb = 1.901 if stop else 2.20
        wl = -W_P - (.025 if stop else .15)                 # 安全掣子的 E-194 螺帽與墊圈伸出掣子邊緣，整組要能沿徑向抽出
        A.cut(c10, g.ex("x", yz_poly(k, rect_uw(BAND11[0] - .13 - U_H, u7 + .05, wl, W_P + .025)), xb, X_ROOF),
              g.ex("x", yz_poly(k, rect_uw(u7, 9.2 - U_H, wl, W_P + .025)), 1.901 if stop else xb, 8.0))
        A.touch(part, "DR_StopLeverUpper", "掣子前端壓住上停止桿的尾端，推開時沿它的側面滑過", .10)
        # C-47：鎖在掣子上，尖端頂住凸輪的凸耳 68／71
        d = F.R[:, 0]
        tip = F.p(0, *C47)
        tip = tip + d * ((X_ROOF - .001 - .65 * R38 * sin(f0) - tip[0]) / d[0])       # 尖端面傾斜，外緣剛好碰到凸耳
        A.screw("DR_PawlAdjustScrew", .375, 1.5, tip - d * 1.5, d, "set", through=[it], parent=it)
        nl = nut_local()

        def lock(uw, wash):
            """C-93 螺帽（與 G-3999 墊圈）鎖在掣子外側面。"""
            if wash:
                washer(A, "DR_LockWasher", F.p(t + .002, *uw), d, *LW, it)
            A.add("DR_PawlNut", nl, F.p(t + (.039 if wash else .002), *uw), g.basis(d), it, local=True, bevel=0)
        lock(C47, not stop)
        # 壓簧 C-52：座在輻板上，另一端在掣子內側的淺孔裡（孔底取自由與推開的中間斜度）
        pb = F.p(-t + .10, *C52)
        h = f0 / 2
        nb = np.array((cos(h), 0, 0)) - sin(h) * np.array((0, *_az(PSI[k])))
        A.cut(it, g.cyl(pb - nb * .6, pb, .335, 32))
        base = np.array((xb, pb[1], pb[2]))
        if not stop:                                        # 這裡的輪緣已鏤空，由輻板伸出圓座承彈簧
            A.fuse(c10, g.cyl((X_WEB10[1] - .1, pb[1], pb[2]), base, .40, 32))
        r_s = (19 / 32 - .045) / 2
        end = pb - np.array((r_s * math.tan(h) + .012, 0, 0))
        ks = {"cam": np.unique(np.concatenate([[0.0], np.arange(0, 30.01, .2) if stop else np.arange(255, 299.01, .2), [360.0]]))}
        if stop:
            ks["kbd"] = kn
        A.spring("DR_PawlSpring", c10, base + (.002, 0, 0), it, end, 2 * r_s, .045, 10, ks, ends="closed")
        A.touch("DR_PawlAdjustScrew", c10, "調整螺絲頂住凸輪鑄件的凸耳，限制掣子往外的位置", .10)
        if stop:
            A.touch(part, "DL_CamRoll", "傳送滾子把停機掣子推離停止桿（自動起動）", .10)
            pl = g.ex("x", g.fillet(g.rect(ub - .86, -W_P, ub - .004, W_P), [.06, .0, .0, .06]), t + .001, F_P[k] - .001)
            plate = A.add("DR_PawlPlate", F.m(pl), F.p(.4, ub - .43, 0), F.R, it, bevel=.006)
            for w in (-.48, .48):
                A.screw("DR_PawlPlateScrew", .375, .75, F.p(F_P[k] - .001, ub - .43, w), -d, "fil", through=[plate], into=it, parent=it, hh=.19, hd=.54, seat=.20)
            A.screw("DR_PawlPlateAdjustScrew", .375, .5, F.p(-t, ub - .43, 0), d, "set", into=it, parent=it)
        else:
            # E-194：球端受緩衝柱塞推；G-113：推開時的極限
            q = F.p(_c49, *SCR49)
            L = 1.1875
            be = q - d * (L - R38)                          # 無頭有槽（C52 p.142 圖）
            B = g.basis(d)
            slot = g.box(-.4, .4, -.03, .03, -1, .07).xf(B, be)
            bs = A.add("DR_SafetyBufferScrew", g.cut(g.union(g.cyl(q, be, R38, 24), g.sphere(q, R38 - .0005, 32)), slot), q, B, it, bevel=0)
            bs.props["axis"] = tuple(d)
            A.cut(it, g.hole(q - d * 2, q + d * .5, R38 + .002, 24))
            lock(SCR49, True)
            lg, o = 13 / 16, .20                            # G-113 的長度、外端離掣子外側面
            A.screw("DR_PawlStopScrew", .375, lg, F.p(t + o, *G113), -d, "set", through=[it], parent=it)
            lock(G113, True)
            # 凸輪上的座：推開到 A_CLR 時螺絲尖端剛好碰到（實際推開的極限）
            dz = np.array((G113[0], lg - t - o))
            xt = xh - dz[1] * cos(A_CLR) + dz[0] * sin(A_CLR) - .19 * abs(sin(A_CLR)) - .004
            A.fuse(c10, g.cyl((X_WEB10[1] - .3, *pawl_yz(k, *G113)), (xt, *pawl_yz(k, *G113)), .33, 28))
    buffer(A)


@lru_cache(None)
def nut_local():
    """C-93：3/8-16、對邊 1/2、厚 1/8。"""
    return g.extrude(g.circle(0, 0, .25 / cos(math.pi / 6), 6), 0, .125, [g.hcircle(0, 0, R38 + .002, 24)], ch=.01, chh=.005)


def buffer(A):
    """C-1270：柱身穿過內帶的凸台，偏心圓頭沉在內帶凹面裡，移轉滾子第一行程到底時把它壓下。"""
    c10 = "DR_Cam10Delivery"
    top = head_top()
    a, h = pawl_yz("safe", *STEM[:2]), pawl_yz("safe", *HEAD[:2])
    xf = top - S_FULL - .16                                 # 凹孔底
    it = A.add("DR_SafetyBuffer", g.union(g.cyl(P3(X_STEM, a), P3(top - .06, a), STEM[2], 40, ch=.01), g.cyl(P3(top - .145, h), P3(top, h), HEAD[2], 48, ch=.012)),
               P3(X_STEM, a), parent=c10, bevel=0)
    # 圓頭比內帶寬，凹孔會把內帶整個切斷：內帶在這裡局部加寬，頂面就是滾道面，滾子跨過凹孔時由兩側承住
    wide = g.common(band(*K.CAMS[11][:2], BAND11[0] - .4, BAND11[1] + .4, X_ROOF), g.cyl(P3(X_ROOF, h), P3(8, h), HEAD[2] + .20, 48))
    A.fuse(c10, g.cyl(P3(X_ROOF, a), P3(xf - .02, a), .40, 36), wide)
    A.cut(c10, g.cyl(P3(xf, h), P3(8, h), HEAD[2] + .02, 48), g.hole(P3(X_ROOF - .5, a), P3(xf + .3, a), STEM[2] + .002, 40),
          g.cyl(P3(X_ROOF - 1.2, a), P3(X_ROOF, a), .44, 36))
    n = np.array((0, *_az(PSI["safe"] + 90)))
    p = np.array(P3(X_ROOF - .082, a))
    A.pin("DR_SafetyBufferCotter", 5 / 32, p - n * .375, p + n * .375, through=[it], parent=it)          # C-123 5/32×3/4（C52 p.69）
    A.drive(it, "x", "cam", lambda t: -buffer_s(t), np.unique(np.concatenate([[0.0, 360.0], np.arange(262, 279.01, .1)])))
    A.touch("DR_SafetyBuffer", "RE_TransferCamRoll", "移轉滾子壓下緩衝柱塞", .10)
    A.touch("DR_SafetyBufferScrew", "DR_SafetyBuffer", "緩衝柱塞推安全掣子的調整螺絲", .10)


# ── 停止桿、直立起動桿、叉桿（LMP Figs. 6-21、7-21；C52 p.126） ──
R_VS = .406                         # 直立軸半徑
Z_VS = (P.BASE_TOP - .45, 30.62)
Z55 = (21.52, ST.ROD_Z[0] - LW[2] - E165[1] - .03)     # 下臂 55：在連接桿 E-152 與偏心柱螺帽底下
L54 = 1.35                          # 臂 54


def stop_levers(A):
    s0 = (XS, SHY)
    lw = (ST.LEVER_X[0], ST.LEVER_X[1])
    sl = .010
    # 直立軸 BB-199：下端插在底座，中段開槽裝兩支停止桿；肩部承直立起動桿
    zs = (Z_L - .98, Z_TAIL + .80)
    sh = A.add("DR_VerticalShaft", g.turned((*s0, Z_VS[0]), (0, 0, 1), [(0, R_VS - .03), (.03, R_VS), (1.2, R_VS), (1.2, .50), (Z55[0] - .004 - Z_VS[0], .50), (Z55[0] - .004 - Z_VS[0], R_VS),
                                                                            (Z_VS[1] - Z_VS[0] - .03, R_VS), (Z_VS[1] - Z_VS[0], R_VS - .03)], 48),
               (*s0, Z_VS[0]), parent="FR_Base", bevel=0, minus=[g.box(lw[0] - sl, lw[1] + sl, SHY - 1, SHY + 1, *zs)])
    A.cut("FR_Base", g.hole((*s0, Z_VS[0] - .02), (*s0, P.BASE_TOP + .2), R_VS + .002, 48))
    A.cut("FR_Column", g.cyl((*s0, P.BASE_TOP - .5), (*s0, Z55[0]), .55, 40))
    # 上桿 BB-197
    top = Z_TAIL
    prof = [(SHY - .27, top - .05), (SHY - .22, top - .40), (SHY - .06, top - .70), (SHY + .20, top - .92), (1.52, 26.6), (1.52, 26.0), (1.52, Z_S - .30), (1.90, Z_S - .30), (1.92, 26.6), (2.05, 27.2), (2.55, 27.42), (2.85, 27.6),
            (Y_TAIL, 27.86), (Y_TAIL, top), (2.03, top), (1.90, top + .08), (1.80, top + .30), (1.68, top + .58), (SHY + .46, top + .70), (SHY + .22, top + .68), (SHY, top + .57), (SHY - .19, top + .30)]     # 圓頭：C52 p.126
    up = A.add("DR_StopLeverUpper", g.ex("x", g.ccw(prof), *lw), (XS, *PU), parent=sh, bevel=.008)
    drive_th(A, up, "rx", deg)
    A.turn(up, X)
    A.pin("DR_StopLeverPin", .25, (XS - 11 / 32, *PU), (XS + 11 / 32, *PU), through=[up, sh], parent=sh)
    A.screw("DR_StopLeverScrew", .375, 1.4375, (XS, Y_S + 1.4375, Z_S), (0, -1, 0), "sq", through=[up], parent=up, hh=.20, hd=.44)
    A.cut(up, g.cyl((XS, 1.90, Z_S), (XS, 2.6, Z_S), .40, 32))
    nut(A, "DR_Nut", (XS, 1.902, Z_S), (0, 1, 0), *E165, up)
    # 下桿 BB-198：上端圓頭受螺絲推，下端圓頭推叉桿前臂
    H = (Y_S - RN1, Z_S)
    lo = A.add("DR_StopLeverLower", g.ex("x", g.thick([H, (SHY + .02, Z_L + .9), (SHY, Z_L), (SHY + .45, Z_L - .42), E0], [2 * RN1, .36, .50, .42, 2 * RN2], 0), *lw),
               (XS, SHY, Z_L), parent=sh, bevel=.004)
    A.fuse(lo, g.cyl((lw[0], *H), (lw[1], *H), RN1, 48), g.cyl((lw[0], *E0), (lw[1], *E0), RN2, 48))
    drive_th(A, lo, "rx", lambda q: deg(lo_of(q)))
    A.turn(lo, X)
    A.pin("DR_StopLeverPin", .25, (XS - 11 / 32, SHY, Z_L), (XS + 11 / 32, SHY, Z_L), through=[lo, sh], parent=sh)
    for y, z in (PU, (SHY, Z_L)):                           # 銷孔右側通到軸的表面，銷由右邊裝入
        A.cut(sh, g.hole((XS + .1, y, z), (XS + .6, y, z), .127))
    A.touch("DR_StopLeverLower", "DR_StopLeverScrew", "調整螺絲推下停止桿的上端", .05)
    A.touch("DR_StopLeverLower", "DR_ForkedLever", "下停止桿的下端推叉桿前臂", .05)
    return sh, up


def vertical_lever(A, sh, up):
    """直立起動桿 BB-392：套在直立軸外面，中段朝後開口讓停止桿通過；三支臂 53、54、55。"""
    s0 = (XS, SHY)
    z0, z1 = Z55[0], Z53[1]
    ro = .62
    z54 = (Z53[0], Z53[1])
    x54 = XS + L54
    z53 = (Z53[0] - .33, Z53[1] + .12)                      # 臂 53 的端面高 .95（C52 p.126 BB-392）
    s = [g.cyl((*s0, z0), (*s0, z1), ro, 48),
         g.ex("z", g.thick([(XS + .30, SHY + .10), (P53[0] + .30, 1.95), (P53[0] + .06, 2.45), P53], [.55, .36, .27, 2 * R53], 0), *Z53),
         g.cyl((*P53, z53[0]), (*P53, z53[1]), R53, 40), g.ex("z", g.thick([(P53[0] + .06, 2.45), P53], [.27, 2 * R53], 0), *z53),
         g.ex("z", g.hull_circles([(*s0, .42), (x54, SHY, .20)]), *z54), g.box(x54 - .28, x54 + .28, SHY - .20, SHY + .20, *z54),
         g.ex("z", g.thick([s0, (X_ROD + .02, SHY)], .36, 0), *Z55), g.ex("z", g.hull_circles([(*s0, .46), (XS - .95, SHY, .16)]), *Z55)]
    v = A.add("DR_VerticalLever", s, (*s0, z0), parent=sh, bevel=.015)
    A.cut(v, g.hole((*s0, z0 - 1), (*s0, z1 + 1), R_VS + .003, 48), g.box(XS - 1, XS + 1, SHY, SHY + 1, ST.ROD_Z[0] + .10, Z53[0] - .12),
          *[g.hole((XS, SHY, z), (XS + 1, SHY, z), .15, 20) for z in (Z_TAIL, Z_L)])         # 右側的孔：裝卸兩支樞銷 BB-404
    A.turn(v, (0, 0, 1))
    # 示範流程由傳送滾子自動起動，這支桿靜止；人工起動的姿態見 hand("start")
    # 彈簧 E-2331：眼螺絲在桿的上圈，往上拉上停止桿
    ye = 2.28
    ze = Z53[0] + .16
    xe = ST.LEVER_X[0] - .06                              # 下鉤掛在螺絲 G-119 露出的 .12 頸部；線圈大到從螺絲頭與桿頂的上方才開始
    zy = ze + .12                                           # 螺桿在環的上緣，環轉 90° 讓彈簧鉤穿過
    ey = g.union(g.cyl((xe, SHY + .40, zy), (xe, ye + .02, zy), .08, 20), g.ring([(-.035, .075), (.035, .075), (.035, .145), (-.035, .145)], (xe, ye, ze), (0, 1, 0), 28))
    # 環的左側開口（鉤形）：彈簧才掛得上去
    eye = A.add("DR_StopLeverSpringEye", g.cut(ey, g.box(xe - .5, xe - .025, ye - .2, ye + .2, ze - .125, ze + .08)), (xe, ye, ze), parent=v, bevel=0)
    A.cut(v, g.hole((xe, SHY + .395, zy), (xe, ye, zy), .082, 20))
    zh = Z_TAIL - .11
    gs = A.screw("DR_StopLeverSpringScrew", .138, .25, (ST.LEVER_X[0] - .12, ye, zh), X, "round", into=up, parent=up, hh=3 / 32, hd=.25)     # 6-48×1/4，頭 1/4×3/32（C52 Table 6）
    A.spring("DR_StopLeverSpring", gs, (xe, ye, zh - .069 - .022), eye, (xe, ye, ze - .048), .44, .032, 12, {"kbd": KB(), "cam": KC()}, ends="hook")
    # 托架 BB-389：鎖在立柱後壁，夾住軸的上端；右邊垂下的耳裝 BB-116 與壓簧
    zb = (Z53[1] + .09, Z53[1] + .78)
    yl = (1.94, 2.30)
    zc = sum(z54) / 2
    b = A.add("DR_VerticalBracket", [g.ex("y", g.rrect(XS - .62, zb[0], x54 + .55, zb[1] + .95, .2), YB, YB + .42),
                                     g.ex("z", g.hull_circles([(*s0, .74), (XS, YB + .2, .62)]), *zb),
                                     g.ex("z", g.thick([(x54, YB + .1), (x54, yl[1] - .36)], [.95, .85], cap="round"), *zb),
                                     g.box(x54 - .425, x54 + .425, *yl, zc - .38, zb[1])],
              (XS, YB, zb[0]), parent="FR_Column", cast=dict(fillet=.14, round_=.05, voxel=.05))
    A.cut(b, g.hole((*s0, zb[0] - 1), (*s0, zb[1] + 1), R_VS + .002, 48), g.box(XS - 2, x54 + 2, YB - 1, YB, zb[0] - 2, zb[1] + 2),
          g.box(XS - 2, x54 + 2, YB - 1, yl[0] - .02, zb[0] - 2, zb[0]), g.box(x54 - 1, x54 + 1, yl[1], 4, zc - 1, zb[1] + 1))
    A.pad("FR_Column", (XS + .75, YB, zb[1] + .1), (0, 1, 0), (x54 - XS + 1.3, 1.9), .3, sides=X, clear=.1)
    # 軸的下端插在底座孔裡，整組要先往上提 .60 才拿得開：平座上方的後壁跟著掃平 .004（鑄面只比平座高約 .001）
    A.cut("FR_Column", g.box(XS - .72, x54 + .65, YB - .004, YB + .3, zb[1] + .8, zb[1] + 1.85))
    A.unit("直立桿組", ["DR_VerticalShaft", b], [(0, 0, .60), (0, 1, 0)])
    A.cut(b, g.cyl((XS + .75, YB + .42, zb[1] + .55), (XS + .75, YB + .9, zb[1] + .55), .47, 32))
    washer(A, "DR_VerticalBracketWasher", (XS + .75, YB + .421, zb[1] + .55), (0, 1, 0), .43, .262, .06, b)
    A.screw("DR_VerticalBracketScrew", .5, 2.25, (XS + .75, YB + .483, zb[1] + .55), (0, -1, 0), "hex", through=[b], into="FR_Column", parent=b, hh=.33, spot=.4)
    A.screw("DR_VerticalSetScrew", .3125, .75, (XS, SHY + R_VS + .752, sum(zb) / 2), (0, -1, 0), "set", into=b, parent=b)
    ps = np.array((x54, 0, zc))
    y0, y1 = SHY + .20, yl[1]
    le = y1 + BB247[1] + .04 - y0 - .52                      # 無頭有槽，外端露出螺帽 BB-247
    scr = A.add("DR_VerticalSpringScrew", g.cut(g.turned(ps + (0, y0 + .52, 0), (0, 1, 0), [(0, .13), (.02, .15), (.26, .15), (.26, .29), (.28, .3125), (le - .03, .3125), (le, .28)], 32),
                                                g.box(x54 - .5, x54 + .5, y0 + .52 + le - .10, y0 + .52 + le + .1, zc - .04, zc + .04)),
                ps + (0, y1, 0), parent=b, bevel=0)
    nut(A, "DR_SpringScrewNut", ps + (0, y1 + .002, 0), (0, 1, 0), *BB247, b)
    A.cut(b, g.hole(ps + (0, 1, 0), ps + (0, 3, 0), .3145, 32))
    A.cut(v, g.box(x54 - .5, x54 + .5, y0, y0 + .3, zc - .4, zc + .4))
    A.spring("DR_VerticalSpring", scr, ps + (0, y0 + .52 + .258, 0), v, ps + (0, y0 + .002, 0), .42, .06, 5, {}, ends="closed")
    A.screw("DR_VerticalStopScrew", .375, 1.5, ps + (0, SHY - .20 - .202, 0), (0, -1, 0), "sq", into="FR_Column", parent="FR_Column", hh=.20, hd=.44)
    A.pad("FR_Column", (x54, YB, zc), (0, 1, 0), .42, .3)
    nut(A, "DR_Nut", ps + (0, YB + .002, 0), (0, 1, 0), *E165, "FR_Column")
    A.cut(v, g.box(x54 - .5, x54 + .5, y0 - .8, y0 - .40, zc - .4, zc + .4))
    A.touch("DR_VerticalLever", "DR_StopPawl", "人工起動時上臂推開停機掣子", .10)
    return v


def forked_lever(A):
    """叉桿 BB-13：正常位置＝脫開（ST.fork(1)＝0）。"""
    q = ST.FORK_PIN
    zh = (21.02, ST.ROD_Z[0])
    br = "FR_CamBracketR"
    A.fuse(br, g.cyl((*q, 19.0), (*q, zh[0]), .60, 40))
    A.cut(br, g.cyl((*q, zh[0] - .004), (*q, zh[1] + 1.2), .74, 40))
    pn = A.add("DR_ForkedPin", g.union(g.cyl((*q, 19.35), (*q, zh[1] + .01), .374, 40), g.cyl((*q, zh[1] + .005), (*q, zh[1] + .19), .56, 40, ch=.03)), (*q, zh[0]), parent=br, bevel=0)
    A.cut(br, g.hole((*q, 19.30), (*q, zh[0] + .1), .375, 40))
    ps = np.array((q[0] + .62, q[1], 20.62))                # 止付螺絲 B-290：由凸台右側頂住銷
    A.screw("DR_ForkedPinScrew", .375, .5, ps, X_, "set", into=br, parent=br)
    A.cut(br, g.hole(ps, ps + (1.0, 0, 0), .20, 24))
    A.cut(pn, g.hole(ps, ps - (.52, 0, 0), .1895, 24))
    nx, ny = ST.NOSE_X, DY
    zi = R_DRV + .04                                        # 叉口的半高：跨在驅動軸上下
    zt = [(DZ + zi, DZ + 1.15), (DZ - 1.15, DZ - zi)]
    xm = (6.76, 7.37)                                       # 凸輪 10 右緣與支架腹板之間
    zf = (21.95, zh[1])                                     # 前臂厚
    st = ST.stud(1.0)
    s = [g.cyl((*q, zh[0]), (*q, zh[1]), .65, 44),
         g.ex("z", g.hull_circles([(st[0], st[1], .28), (XS + .3, Y_F0 + .33, .33)]), *zf), g.cyl((*st[:2], zf[0]), (*st[:2], zf[1]), .42, 36),       # 端部圓凸台：C52 p.126 BB-13
         g.ex("z", g.hull_circles([(XS - .1, Y_F0 + .31, .31), (q[0], q[1], .52)]), *zf),
         g.ex("z", g.thick([q, (7.30, 4.0), (7.055, 4.75), (7.065, 7.9)], [.9, .60, .60, .60], 0), 21.60, zh[1] - .02),
         g.ex("x", [(7.55, zh[1] - .02), (7.55, 21.60), (8.55, 21.30), (8.86, zt[1][0]), (9.40, zt[1][0]), (9.40, zt[0][1]), (8.4, zh[1] - .10)], *xm)]
    for z in zt:
        s.append(g.ex("z", g.hull_circles([(nx, ny, ST.NOSE_R), (nx - .03, 9.75, .19), (7.16, 9.18, .205)]), *z))
    f = A.add("DR_ForkedLever", s, (*q, zh[0]), parent=pn, bevel=.02)
    A.cut(f, g.hole((*q, zh[0] - 1), (*q, zh[1] + 1), .376, 40), g.box(ST.LEVER_X[0] - .25, ST.LEVER_X[1] + .25, Y_F0 - 1, Y_F0, 21, 23))
    drive_r(A, f, "rz", ST.fork)
    A.turn(f, (0, 0, 1))
    A.cut(br, g.box(P.BRK_R[0] + .3, BRG_X[0], DY - 1.95, DY + 1.6, DZ - 1.38, DZ + 1.28),
          g.box(6.3, xm[1] + .09, 3.9, DY - 1.0, 21.45, 22.6), g.box(6.9, 9.0, 3.0, 4.35, zh[0] - .004, 22.7), g.box(6.9, 7.75, 4.30, 5.10, 21.45, 22.6))
    A.touch("DR_ForkedLever", "DR_ClutchFlange", "叉尾推離合器凸緣的套筒", .05)
    # 端柱 BB-240：兩支連接桿的後叉套在頸部
    zc = ST.VABAR_Z[1] + .012
    hn, zs = .25, .33                                       # 螺帽 I-186 厚 C、端柱伸出前臂底面的長度
    sd = A.add("DR_ForkedStud", g.turned((*st, zf[0] - zs), (0, 0, 1), [(0, .165), (.02, R38), (zh[1] - zf[0] + zs - .03, R38), (zh[1] - zf[0] + zs, R_STUD), (zc - zf[0] + zs, R_STUD), (zc - zf[0] + zs, .20),
                                                                          (zc - zf[0] + zs + .14, .20), (zc - zf[0] + zs + .16, .18)], 32),
               (*st, zh[1]), parent=f, bevel=0, minus=[g.box(st[0] - .4, st[0] + .4, st[1] - .03, st[1] + .03, zc + .10, zc + 1)])
    A.cut(f, g.hole((*st, zf[0] - 1), (*st, zh[1] + 1), R38 + .002, 32), g.cyl((*st, zf[0] - 1), (*st, zf[0]), .40, 32))
    washer(A, "DR_LockWasher", (*st, zf[0] - .002), (0, 0, -1), *LW, f)
    nut(A, "DR_StudNut", (*st, zf[0] - .039), (0, 0, -1), 5 / 8, hn, R38, sd)
    return sd


def hand_gear(A):
    """人工起停的手柄組（C52 p.126、LMP Fig. 7-21 編號 46–50、52、66）：示範流程中停在中間位置。"""
    zr = ST.ROD_Z
    # 連接桿 E-152
    rx = ST.ROD_X
    y0, y1 = R66[1] - .21, 4.05
    s = R_STUD + .005
    rod = A.add("DR_StartRod", [g.ex("z", g.fillet(g.rect(rx[0], y0, rx[1], y1), [.19, .19, .08, .08]), *zr), g.cyl((*R66, zr[0] - .56), (*R66, zr[0] + .02), .19, 28)],
                (*R66, zr[0]), parent="FR_Column", bevel=.01)
    A.cut(rod, g.ex("z", g.hull_circles([(X_ROD, SLOT_Y + R_STUD, R_STUD), (X_ROD, y1 + 1, R_STUD)]), zr[0] - 1, zr[1] + 1),
          g.box(X_ROD - s, X_ROD + s, SLOT_Y + 2 * R_STUD, y1 + 1, zr[0] - 1, zr[1] + 1))
    # 偏心柱 E-250：由連接桿往下，在下臂 55 的後側
    ec = A.add("DR_StartEccentric", g.union(g.cyl((X_ROD, Y52, Z55[0]), (X_ROD, Y52, zr[0]), R38, 28, ch=.015), g.cyl((X_ROD, Y52 + .02, zr[0] - .02), (X_ROD, Y52 + .02, zr[1] - .005), .14, 24)),
               (X_ROD, Y52, zr[0]), parent=rod, bevel=0)
    A.cut(rod, g.hole((X_ROD, Y52 + .02, zr[0] - .1), (X_ROD, Y52 + .02, zr[1] + .1), .142, 24))
    washer(A, "DR_LockWasher", (X_ROD, Y52, zr[0] - .002), (0, 0, -1), *LW, ec)
    nut(A, "DR_Nut", (X_ROD, Y52, zr[0] - .039), (0, 0, -1), *E165, ec)
    A.touch("DR_StartEccentric", "DR_VerticalLever", "往前拉連接桿時偏心柱推下臂", .10)
    A.touch("DR_ForkedStud", "DR_StartRod", "人工停機時後叉的槽底推端柱", .10)
    # 托架 E-1112：直立板鎖在立柱前壁（EP31 步驟 13「to front of Column」；EP5：2 支 3/8×1 六角螺栓、2 支 3/16×7/8 銷），兩支臂在手柄轂的上、下。
    # 底座拱臂前面那塊兩支開槽螺絲的腳板是選片手柄托架 F-2265（C52 p.54；模組 07），不是這一件。
    # 臂厚 .50、中心距 2.20：支銷 E-150 長 2 13/16（EP5）與 C52 p.126 的比例、博物館右側照三者相符（B）
    yf = C["y0"] - .06
    zu = (zr[0] - .39, zr[0] + .11)
    za = (zu[0] - 2.20, zu[1] - 2.20)
    zh = (za[1] + .012, zu[0] - .012)
    xb = (2.36, 3.62)
    # 直立板（C52 p.126 E-1112）：上端高過上臂、鎖一支螺栓；下端右側有一條窄尾
    zs = (zu[0] + .65, za[1] + .41)                         # 下面那支因立柱底緣的高度限制，放在兩臂之間（目錄圖在下臂下方）
    zb = (19.82, zs[0] + .38)                               # 窄尾到立柱底緣（Z 19.75）為止
    plate = g.union(g.box(*xb, yf - .40, yf, 20.02, zb[1]), g.box(xb[1] - .60, xb[1], yf - .40, yf, zb[0], 20.1))
    # 上臂只有臂端約四成是全厚，往根部低一階（C52 p.126）：上螺栓的頭坐在臂根正上方（博物館右側照），螺栓退出螺孔後才能往上拿走
    arms = [g.ex("z", g.thick([(2.99, yf - .1), (2.99, -14.2), B50], [1.2, .62, .84], 1.0), *z) for z in (za, (zu[0], zu[1] - .21))]
    arms.append(g.ex("z", g.thick([tuple(np.array((2.99, -14.2)) * .63 + np.array(B50) * .37), B50], [.70, .84], .5), zu[0], zu[1]))
    b = A.add("DR_StartBracket", [plate, *arms], (2.99, yf, 21.0), parent="FR_Column", cast=dict(fillet=.12, round_=.05, voxel=.05))
    A.cut(b, g.box(1.5, 5, yf, yf + 1, 19, 24), g.box(B50[0] - .9, B50[0] + .9, B50[1] - .9, B50[1] + .75, *(zh[0] - .012, zh[1] + .012)),
          *[g.cyl((*B50, z), (*B50, z + d), .44, 32) for z, d in ((zu[1], .5), (za[0], -.5))])      # 臂端兩面車平
    A.pad("FR_Column", (sum(xb) / 2, yf, sum(zb) / 2), (0, -1, 0), (xb[1] - xb[0] + .1, zb[1] - zb[0] + .1), .3, sides=X, clear=.1)
    for x, z, t in ((3.08, zs[0], .28), (3.14, zs[1], .40)):                    # 上面那支沉 .12，讓開間隔楔桿 RE_SpacebandLever
        A.cut(b, g.cyl((x, yf - t, z), (x, yf - .80, z), .36, 32))
        washer(A, "DR_LockWasher", (x, yf - t - .002, z), (0, -1, 0), *LW, b)
        A.screw("DR_StartBracketScrew", .375, 1.0, (x, yf - t - .039, z), (0, 1, 0), "hex", through=[b], into="FR_Column", parent=b, hh=.24, hd=.56, spot=.35)
    for z in zs:
        A.pin("DR_StartBracketDowel", .1875, (2.56, yf - .40, z), (2.56, yf + .475, z), through=[b, "FR_Column"], parent=b)
    # 翼形支銷 E-150（3/8×2 13/16）：頂端的翼片平貼在上臂頂面，由 BB-148 鎖住（C52 p.126；博物館右側照）
    ua = np.array((2.99, -14.2)) - B50
    pw = np.array(B50) + ua / np.linalg.norm(ua) * .52      # 翼片外端
    zp = zu[1] + .002
    pn = A.add("DR_StartPin", g.union(g.cyl((*B50, zp - 2.8125), (*B50, zp + .05), .1875, 32, ch=.02), g.ex("z", g.hull_circles([(*B50, .26), (*pw, .19)]), zp, zp + .09)),
               (*B50, zp), parent=b, bevel=0)
    A.out(pn, (0, 0, 1))
    A.cut(b, g.hole((*B50, zp - 3), (*B50, zp + .2), .1895, 32))
    A.screw("DR_StartPinScrew", .164, 5 / 16, (*pw, zp + .092), (0, 0, -1), "round", through=[pn], into=b, parent=b, hh=.10, hd=.29)
    # 手柄 E-147
    h_end = K.rot((B50[0] + L_H, B50[1]), AZ_H, B50)
    zl = (zh[1] - .796, zh[1] - .496)
    zm = zh[1] - .656
    mid = lambda u: K.rot((B50[0] + L_H * u, B50[1]), AZ_H, B50)
    z_end = 19.95
    # 柄（C52 p.126 E-147）：細頸往外漸粗、端部圓的握把
    end, nk = np.array((*h_end, z_end)), np.array((*mid(.26), zm))
    ln = float(np.linalg.norm(end - nk))
    grip = [(0, .20), (.30, .20), (ln * .45, .235), (ln * .75, .31), (ln - .05, .35)] + [(ln - .05 + .45 * sin(q), .35 * cos(q)) for q in np.linspace(.25, 1.45, 7)]
    v = A.add("DR_StartLever", [g.cyl((*B50, zh[0]), (*B50, zh[1]), .43, 40), g.ex("z", g.hull_circles([(*B50, .36), (*A47, .30)]), *zl),
                                g.rod([(*mid(.05), zm), tuple(nk), tuple(nk + (end - nk) * .1)], .20, bend=.3, n=32), g.turned(tuple(nk), tuple((end - nk) / ln), grip, 32)],
              (*B50, zh[0]), parent=pn, handle=1, bevel=.012)
    A.cut(v, g.hole((*B50, 19), (*B50, 24), .1895, 32))
    A.turn(v, (0, 0, 1))
    # 連桿 E-149：短臂上面，後端銷在連接桿的下垂凸台
    zk = (zl[1] + .006, zr[0] - .56 - .006)
    u = np.array((R66[0] - A47[0], R66[1] - A47[1], 0)) / L_K
    B = np.stack([u, np.cross((0, 0, 1), u), (0, 0, 1)], 1)
    lk = A.add("DR_StartLink", g.ex("z", g.hull_circles([(0, 0, .21), (L_K, 0, .21)]), 0, zk[1] - zk[0]), (*A47, zk[0]), B, v, local=True, bevel=.01)
    A.joint(lk, v, (*A47, zk[0]), "連桿–手柄短臂")
    A.joint(lk, rod, (*R66, zk[0]), "連桿–連接桿")
    A.screw("DR_LinkShoulderScrew", .25, zk[1] - zl[0] + .002, (*A47, zk[1] + .002), (0, 0, -1), "fil", through=[lk], into=v, parent=v, hh=.12, hd=.38)
    A.screw("DR_LinkScrew", .25, .95, (*R66, zk[0] - .002), (0, 0, 1), "fil", through=[lk], into=rod, parent=rod, hh=.12, hd=.38)


def start_stop(A):
    pawls(A)
    forked_lever(A)
    sh, up = stop_levers(A)
    vertical_lever(A, sh, up)
    hand_gear(A)




# ── 馬達 ─────────────────────────────────────────────────────────
def motor(A):
    ax = (MY, MZ)
    x0, x1 = P.MOTOR_X
    face = P.BRK_R[1]
    r = P.MOTOR_OD / 2
    # 後蓋 C-1918 兼馬達座：與機身同徑的圓盤，九個通風孔，兩條開槽腳（C52 p.144；EP31 p.14）
    feet = [(MY + q, MZ - 6.25) for q in (3.795, -5.035)]     # 不對稱：C52 p.144 C-1918 轉正後，後腳離盤心 3.90、前腳 4.90（±.15），間距 8.83；後腳取 3.795，正對支架後腿的凸緣 B
    plate = g.ex("x", g.circle(MY, MZ, r - .06, 128), face + .005, x0 - .005,
                 holes=[g.hcircle(CY, CZ, 1.80, 64)] + [g.hcircle(*polar(a, 3.40, ax)[0], .38, 28) for a in (52, 117, 178, 206, 235, 264, 295, 325, 354)])
    legs = [g.ex("x", g.hull_circles([(MY + q * 3.0, MZ - 3.9, .95), (*(np.array(p) + (0, .25)), .70)]), face + .010, x0 - .010) for q, p in zip((1, -1), feet)]     # 比圓盤、腳薄 .005：避免共面
    legs += [g.ex("x", g.circle(*p, .98, 48), face + .005, x0 - .005) for p in feet]
    b = A.add("DR_MotorBracket", [plate, *legs], P3(face + .18, ax), bevel=.02)
    # 左面：輪轂外徑 4.2 與外圈之間凹進 .12，兩條腿各一個三角凹窩（C52 p.144）
    A.cut(b, g.ring([(-.1, 2.1), (.125, 2.1), (.125, 4.3), (-.1, 4.3)], P3(face, ax), X, 96),
          *[g.ex("x", g.hull_circles([(MY + q * 3.62, MZ - 4.75, .38), (MY + q * 3.85, MZ - 5.05, .25)]), face - .1, face + .155) for q in (1, -1)])
    # 上方兩片水平耳（C52 p.144 C-1918）：孔裡旋著螺紋襯套 C-1276，襯套下端頂在上蓋耳的凸台上，用來調高低；
    # 兩支 A-464 由上往下穿過襯套與上蓋的耳，鎖進右支架（EP5 步驟 44）。耳寬、肋的尺寸由照片以盤徑 10.88 為比例（B）
    xe_, dy_, ze_ = P.CAP_EAR["x"], P.CAP_EAR["dy"], P.CAP_EAR["z"]
    zl, zu_ = ze_ + .30, ze_ + .90                          # 耳的底面、頂面
    for q in (-1, 1):
        ye = CY + q * dy_
        A.fuse(b, g.ex("z", g.fillet([(xe_ - .72, ye - 1.05), (x0 - .1, ye - 1.05), (x0 - .1, ye + 1.05), (xe_ - .72, ye + 1.05)], [.65, 0, 0, .65]), zl, zu_),
               g.ex("y", [(9.22, zu_ - .1), (x0 - .1, zu_ - .1), (x0 - .1, zu_ + 1.70), (face - .02, zu_ + 1.70)], ye - .26, ye + .26))
        A.cut(b, g.hole((xe_, ye, zl - .3), (xe_, ye, zu_ + .3), .5645, 40))
        hx_ = g.cut(g.union(g.cyl((xe_, ye, ze_ + .002), (xe_, ye, zu_ + .12), .5625, 40, ch=.03),
                            g.ex("z", [(xe_ + .866 * math.cos(a * D2R), ye + .866 * math.sin(a * D2R)) for a in range(0, 360, 60)], zu_ + .06, zu_ + .42, ch=.03)),
                    g.hole((xe_, ye, ze_ - 1), (xe_, ye, zu_ + 1), .39, 32))
        bu = A.add("DR_MotorBushing", hx_, (xe_, ye, zu_), parent=b, bevel=0)
        bu.props["axis"] = (0.0, 0.0, 1.0)
        A.screw("DR_CapScrew", .75, 3.25, (xe_, ye, zu_ + .42), (0, 0, -1), "hex", through=[bu, "FR_CamBracketCap"], into="FR_CamBracketR", parent=b, hh=.48, hd=1.125)
    for q, p in zip((1, -1), feet):                         # 下方兩腳各一支 1/2×1 1/4 六角螺栓加墊圈（EP5 步驟 44：左腳直接鎖，右腳連同護罩支架一起鎖；支架在 Model 31 的照片上看不到，不做）
        # 後腳座是方塊，背面平、上緣方（EP31 Fig. 1 編號 20 上方），蓋在支架後腿的凸緣（Y 14.85–15.55）上，後緣止於 Y 15.95 讓開油管；前腳座在腹板裡，用圓凸台
        A.fuse("FR_CamBracketR", g.box(face - 1.5, face - .06, 14.50, 15.95, p[1] - 1.05, p[1] + 1.0) if q > 0 else g.cyl(P3(face - 1.5, p), P3(face - .06, p), .90, 32))
        A.pad("FR_CamBracketR", P3(face, p), X, (1.40, 1.90) if q > 0 else .88, .3, sides=(0, 1, 0) if q > 0 else None)
        A.cut(b, g.ex("x", g.hull_circles([(*p, .27), (p[0], p[1] - 1.6, .27)]), face - .5, x0 + .5))        # 槽寬 .54（C52 p.144）
        washer(A, "DR_MotorWasher", P3(x0 - .004, p), X, .50, .266, 3 / 32, b)
        A.screw("DR_Screw", .5, 1.25, P3(x0 + .091, p), X_, "hex", into="FR_CamBracketR", parent=b, hh=.33, hd=.75)
    # 機身（定子框）：圓筒，左端一圈細凸緣；前蓋 C-1917 蓋在右端
    deep = P.DRIVE2                                         # 深圓頂前蓋：Fig. 11 的接合線在銘牌右邊，離前端約 2 吋（B）
    xc, xf = x1 - (2.05 if deep else .62), x1 - .08         # 前蓋的接合面、前蓋外面
    m = A.add("DR_Motor", g.turned(P3(x0, ax), X, [(0, r - .02), (.02, r), (.10, r), (.12, r - .05), (xc - x0, r - .05)], 96),
              P3((x0 + x1) / 2, ax), parent=b, bevel=0)
    A.cut(m, g.hole(P3(x0 + .8, ax), P3(x1 + 1, ax), .3145, 28))
    # 端蓋是圓頂（EP31 Fig. 11：外緣一圈寬的亮帶）：外緣 1/4 橢圓（軸向 ea、徑向 eb），中間再隆起 .05；裡面等厚約 .13
    e_ = np.linspace(0, 90, 19 if deep else 13) * D2R
    h_ = xf - xc
    ea, eb = (1.70, 2.40) if deep else (.45, 1.35)
    dome = [(h_ - .05 - ea + ea * math.sin(q), r - .04 - eb * (1 - math.cos(q))) for q in e_]
    hollow = [((h_ - .18) * math.sin(q), r - .20 - (eb - .03) * (1 - math.cos(q))) for q in e_[:0:-1]]     # 由接合面起，不可伸進機身
    solid = g.turned(P3(xc, ax), X, [(0, r - .04), *dome, (h_ - .025, 3.0), (h_, 1.7)], 96)
    cov = g.ring([(0, r - .04), *dome, (h_ - .025, 3.0), (h_, 1.7), (h_, .80), (x1 - xc, .74), (x1 - xc, .40), (h_ - .30, .40),
                  (h_ - .30, .95), (h_ - .13, 1.0), (h_ - .13, 1.7), *hollow, (0, r - .20)], P3(xc, ax), X, 96)
    fr4 = [polar(a, 4.93, ax)[0] for a in (45, 135, 225, 315)]
    # 齒輪護罩的兩支螺絲：C52 p.144 的 C-1917 上，前後兩支離中心都是 .66 倍外半徑，前面那支約與中心同高、後面那支低 22°。
    # 這兩點正好落在護罩外緣（由驅動輪軸量 ±24°、半徑 8.52），耳片直接長在護罩邊上
    guard = [polar(MESH_AT + q * 24, 8.52, (DY, DZ))[0] for q in (-1, 1)]
    xl_ = xc + .55 if deep else xf + .03                    # 周邊螺絲的座面：深圓頂時沉在接合線旁的凹座裡（Fig. 11）
    lugs = [g.cyl(P3(xc, p), P3(xf + .03, p), .49, 36) for p in fr4]
    cov = g.union(cov, *([g.common(q, solid) for q in lugs] if deep else lugs), *[g.cyl(P3(xc, p), P3(xf + .004, p), .30, 28) for p in guard])
    c = A.add("DR_MotorCover", cov, P3(xc, ax), parent=m, bevel=0)
    if deep:
        A.cut(c, *[g.ex("x", g.hull_circles([(*p, .36), (*polar(a, 6.2, ax)[0], .36)]), xl_, xf + .2) for a, p in zip((45, 135, 225, 315), fr4)])
    A.cut(c, *[g.hole(P3(xf - (.7 if deep else .4), p), P3(xf + .2, p), .28, 28) for p in (polar(a, 3.35, ax)[0] for a in (57, 115, 206, 232, 263, 295, 326))])       # 通風孔 7 個
    for p in fr4:
        A.screw("DR_Screw", .25, .875, P3(xl_, p), X_, "fil", through=[c], into=m, parent=c, hh=.155, hd=.38, spot=.3)
    for a in (40, 135, 218, 311):                           # 後蓋與機身的周邊螺絲
        p = polar(a, 4.90, ax)[0]
        A.screw("DR_Screw", .375, 1.0, P3(face + .005, p), X, "fil", through=[b], into=m, parent=b, hh=.20, hd=.56, seat=.215)
    # 銘牌：貼在圓筒的右上方（EP31 Fig. 11）
    nx = (x0 + .30, xc - .10) if deep else (x0 + .16, xc - .06)      # 緊靠後圈，寬約 2.5（B）
    t = np.linspace(10, 46, 24)
    t2 = np.linspace(11, 45, 24)                            # 四周一圈凸邊，中間字面低 .012（不刻字）
    A.add("DR_MotorNameplate", g.cut(g.ex("x", g.ccw([*polar(t, r - .05 + .031, ax), *polar(t[::-1], r - .05 + .0005, ax)]), *nx),
                                     g.ex("x", g.ccw([*polar(t2, r + .1, ax), *polar(t2[::-1], r - .05 + .019, ax)]), nx[0] + .10, nx[1] - .10)), P3(x0 + 1, polar(28, r, ax)[0]), parent=m, bevel=0)
    rot = A.add("DR_MotorRotor", g.cyl(P3(x0 + .82, ax), P3(P.MOTOR_PIN_X[1] + .0125, ax), .3125, 28, ch=.02), P3(P.MOTOR_PIN_X[0], ax), parent=m, bevel=0)
    A.drive(rot, "rx", "drive", lambda t: P.RPM["motor"] * 6 * t, [0, 1], extend=True)
    A.turn(rot, X)
    prof = g.gear_profile(P.MOTOR_T, P.PULLEY_DP, backlash=.010, k=4, rot=(MESH_AT + 180) * D2R)
    A.add("DR_MotorPinion", g.ex("x", [(y + MY, z + MZ) for y, z in prof], *P.MOTOR_PIN_X,holes=[g.hcircle(MY, MZ, .3145, 28)]), P3(P.MOTOR_PIN_X[0] + .5, ax), parent=rot, bevel=0)
    A.gear("DR_MotorPinion", "DR_PulleyGear", P.MOTOR_T, P.PULLEY_T, P.MOTOR_T / P.PULLEY_DP / 2, P.PULLEY_T / P.PULLEY_DP / 2, X, X)
    A.touch("DR_MotorPinion", "DR_PulleyGear", "齒面嚙合", .05)
    # 護罩：沿驅動輪齒頂與小齒輪外側的薄板圈，貼在馬達端面
    rw, rp, t = P.PULLEY_T / P.PULLEY_DP / 2 + .20, .95, .06
    d = math.dist((DY, DZ), (MY, MZ))
    al = deg(math.acos((d * d + rw * rw - rp * rp) / (2 * d * rw)))
    be = deg(math.acos((d * d + rp * rp - rw * rw) / (2 * d * rp)))
    xb_ = P.BELT_MAIN_X - P.BELT_MAIN[0] / 2                # 平皮帶左緣；護罩右緣離它 .12
    al += .13                                              # 兩段圓弧端頭錯開，避免共點
    # 後段過了螺絲還沿齒圈往下蓋（EP31 Fig. 11 從後方拍，照片露出約 20°），所以後面到 −42°、前面只到螺絲為止（看不到，C）
    paths = (g.arc(DY, DZ, rw, MESH_AT - 42, MESH_AT - al, 24), g.arc(MY, MZ, rp, MESH_AT + 180 + be, MESH_AT + 540 - be, 40),
             g.arc(DY, DZ, rw, MESH_AT + al, MESH_AT + 28, 14))
    xg = (x1 - .075, xb_ - .12)
    # 耳片在護罩外緣、離端蓋 .4，螺絲中段露在外面（Fig. 11 看得到螺絲頭與後面的螺紋）
    xe = xg[0] + .40
    ears = [g.ex("x", g.hull_circles([(*p, .27), *[(*polar(MESH_AT + q * 24 + e, rw, (DY, DZ))[0], .025) for e in (-3, 3)]]), xe, xe + .07) for q, p in zip((-1, 1), guard)]
    gd = A.add("DR_MotorGuard", [*[g.ex("x", g.thick(q, t), *xg) for q in paths], *ears], P3(xg[0], ax), parent=c, mat="SteelPaint", bevel=0)
    for p in guard:
        A.screw("DR_Screw", .19, .875, P3(xe + .072, p), X_, "fil", through=[gd], into=c, parent=c, hh=.12, hd=.33)


HALF_S = 4.0                        # 安全停機情境中移轉滑座停住的右移量（第一行程全長 5.66） C


def safety(name):
    """clutch_stop：移轉第一行程沒有走到底，滾子沒有壓下緩衝柱塞，安全掣子留在自由位置；
    凸輪由 270° 轉到 271.6° 時它的前端把上停止桿壓下 1/4 吋，經下停止桿、叉桿使離合器脫開（LMP p.241、279）。
    """
    if name != "clutch_stop":
        raise KeyError(name)
    over = clutch_over(1.0)
    _ov(over, "DR_StopLeverUpper", rx=0.0)
    _ov(over, "DR_StopLeverLower", rx=0.0)
    over["DR_SafetyPawl"] = {"rz": 0.0}
    over["DR_SafetyBuffer"] = {"x": 0.0}
    from . import m08_recovery as RC                        # 移轉滑座停在半路，滾子沒有碰到緩衝柱塞
    over.update(RC.halfway(HALF_S))
    return {"state": {"cam": 360.0 - (ST.HIT - ST.SAFE_AT)}, "over": over,
            "contacts": [("DR_SafetyPawl", "DR_StopLeverUpper"), ("DR_StopLeverScrew", "DR_StopLeverLower"), ("DR_StopLeverLower", "DR_ForkedLever"),
                         ("DR_ForkedLever", "DR_ClutchFlange")],
            "clear": [("DR_FrictionBuffer", "DR_PulleyGear")],
            "normal": [("DR_SafetyPawl", "DR_StopLeverUpper"), ("DR_StopLeverLower", "DR_ForkedLever")],
            # 彈簧長度是形狀鍵，無法覆寫
            "skip": ["DR_ClutchSpring", "DR_StopLeverSpring", "DR_PawlSpring_002", *RC.HALFWAY_SKIP]}


def build(A):
    cams(A)
    drive_shaft(A)
    inter(A)
    start_stop(A)
    motor(A)
