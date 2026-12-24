"""一個字模從按鍵到歸位的完整路徑（純 numpy；吋、度、秒）。

參考點與座標見 matrix.py：字模底面、+X 面、前後中央。pose ＝ (x, y, z, rx, ry, rz)，旋轉為 Blender XYZ 歐拉角（度）。

三段主控各有一個函數，段與段的端點姿態相同：
    kbd_pose(i, t)    按鍵 → 字模庫滑出 → 入口轉彎 → 皮帶 → 滑槽 → 星輪 → 組字升降架 → 傳送到第一升降夾口
    cam_pose(i, θ)    鑄造高度 → 齊行 → 移轉高度 → 移轉滑座 → 第二升降齒條 → 分類箱
    dist_pose(i, t)   抬升 → 螺桿輸送 → 齒失去支撐 → 落入槽道入口 → 滑回字模庫頂端
i 為示範行 "ETAOIN SHRDLU" 的序號（0–12，6 是間隔楔）。

落下段只有重力、摩擦與導槽：沿導槽中心線的加速度 a = g·sin(坡角) − μ·g·cos(坡角)，分段常數、直接積分，
每次結果相同。被機件推動的段（皮帶、星輪、滑座、螺桿）另外標示，見 phases()。
"""
import math
from functools import lru_cache

import numpy as np

from . import geom as g
from . import kin as K
from . import params as P
from . import sbfall as SF

G = 386.0886               # 重力加速度 in/s²
MU = 0.20                   # 黃銅對黃銅／鋼 C
D = math.pi / 180
EAR_LO, EAR_UP = P.MAT_LEAR / 2, P.MAT_H - P.MAT_UEAR / 2       # 導槽只托兩耳：姿態由下耳、上耳中心兩點決定
G_LO, G_UP = P.MAT_H / 2 - EAR_LO, EAR_UP - P.MAT_H / 2         # 兩個導引點離字模中心的距離 .5625、.492
G_MID = (EAR_LO + EAR_UP) / 2                                   # 兩點中央的高度
GAP_STACK = 0.0005          # 字模庫內相鄰字模端面的間隙


# ── 導槽中心線：折線加圓角 ───────────────────────────────────────
class Lane:
    """平面導槽。s 為弧長；兩端沿切線延伸。"""

    def __init__(self, pts, radii):
        p = [np.array(q, float) for q in pts]
        self.seg = []
        cur = p[0]
        for i in range(1, len(p)):
            d = p[i] - p[i - 1]
            u = d / np.linalg.norm(d)
            r = radii[i] if i < len(p) - 1 else 0
            if r:
                w = p[i + 1] - p[i]
                w = w / np.linalg.norm(w)
                tot = math.acos(float(np.clip(u @ w, -1, 1)))
                cut = r * math.tan(tot / 2)
                a = p[i] - u * cut
                self._line(cur, a)
                turn = math.copysign(1, u[0] * w[1] - u[1] * w[0])
                n = np.array([-u[1], u[0]]) * turn
                self.seg.append(("arc", a, u, n, r, tot, r * tot))
                cur = p[i] + w * cut
            else:
                self._line(cur, p[i])
                cur = p[i]
        self.s = np.concatenate([[0], np.cumsum([q[-1] for q in self.seg])])

    def _line(self, a, b):
        L = float(np.linalg.norm(b - a))
        if L > 1e-12:
            self.seg.append(("line", a, (b - a) / L, None, 0, 0, L))

    def at(self, s):
        """(位置, 單位切線)。"""
        k = int(np.clip(np.searchsorted(self.s, s, "right") - 1, 0, len(self.seg) - 1))
        kind, a, u, n, r, tot, L = self.seg[k]
        d = s - self.s[k]
        if kind == "line":
            return a + u * d, u
        q = min(d, L) / r
        t = u * math.cos(q) + n * math.sin(q)
        return a + u * (r * math.sin(q)) + n * (r * (1 - math.cos(q))) + t * max(0.0, d - L), t     # 最後一段是弧時沿切線延伸

    def breaks(self, s0, s1, step=0.12):
        """[s0, s1] 內加速度視為常數的分段點：直線一段，圓弧每 step 一段。"""
        out = [s0]
        for k, q in enumerate(self.seg):
            a, b = self.s[k], self.s[k] + q[-1]
            if q[0] == "arc":
                m = max(2, int(math.ceil(q[-1] / step)))
                out += [a + (b - a) * j / m for j in range(m + 1)]
            else:
                out += [a, b]
        out = sorted({round(x, 12) for x in out if s0 < x < s1} | {s0, s1})
        return out


class Motion:
    """分段等加速度運動 s(t)：節點 (t, s, v, a)。"""

    def __init__(self, t0, s0, v0):
        self.k = []
        self.t, self.x, self.v = t0, s0, v0

    def run(self, s1, a, vmax=None):
        """以加速度 a 走到 s1；到達 vmax 後改為等速。"""
        while self.x < s1 - 1e-12:
            t, x, v = self.t, self.x, self.v
            aa = 0.0 if vmax is not None and v >= vmax - 1e-9 else a
            v2 = v * v + 2 * aa * (s1 - x)
            if v2 <= 0:
                raise ValueError("字模在導槽中停住：坡度不足")
            ve, xe = math.sqrt(v2), s1
            if aa and vmax is not None and ve > vmax:
                ve = vmax
                xe = x + (ve * ve - v * v) / (2 * aa)
            dt = (ve - v) / aa if abs(aa) > 1e-12 else (xe - x) / v
            self.k.append((t, x, v, aa))
            self.t, self.x, self.v = t + dt, xe, ve
        return self

    def fall(self, lane, s1, mu=MU, side=None, span=(0.0, 0.0), n=25, com=None):
        """沿導槽自由滑落到 s1。

        side(s)：在 span 這一段裡，字模被擋板撥離導槽中心線的側移。側移也佔動能，所以同樣的落差下沿中心線的速度會變慢。
        """
        br = lane.breaks(self.x, s1)
        if side:
            br = sorted(set(br) | set(np.linspace(*span, n).tolist()))
        for a, b in zip(br[:-1], br[1:]):
            _, u = lane.at((a + b) / 2)
            acc = G * -u[1] - mu * G * abs(u[0])
            if side and span[0] - 1e-9 <= a and b <= span[1] + 1e-9:
                h = 1e-5
                if com:                         # com(s)：重心的位置。轉向時重心走得比耳中心快，能量以重心計
                    ja, jb = (float(((com(q + h) - com(q - h)) ** 2).sum()) / (4 * h * h) for q in (a, b))
                    w = G * (com(a)[2] - com(b)[2]) - mu * G * abs(u[0]) * (b - a)
                else:
                    ja, jb = (1 + ((side(q + h) - side(q - h)) / (2 * h)) ** 2 for q in (a, b))
                    w = acc * (b - a)
                e = self.v ** 2 * ja + 2 * (w - mu * G * abs(side(b) - side(a)))
                acc = (e / jb - self.v ** 2) / (2 * (b - a))
            self.run(b, acc)
        return self

    def __call__(self, t):
        ks = self.k
        if not ks or t <= ks[0][0]:
            return ks[0][1] if ks else self.x
        if t >= self.t:
            return self.x
        lo, hi = 0, len(ks) - 1
        while lo < hi:
            m = (lo + hi + 1) // 2
            if ks[m][0] <= t:
                lo = m
            else:
                hi = m - 1
        t0, x, v, a = ks[lo]
        d = t - t0
        return x + v * d + a * d * d / 2


def frame(B, T, off):
    """由上下兩個導引點定出姿態；off 為字模中心在局部座標的 (x, z)。回傳 (參考點, R)。"""
    u = (T - B) / np.linalg.norm(T - B)
    tau, phi = math.asin(u[0]) / D, math.atan2(-u[1], u[2]) / D
    R = g.rotm("x", phi) @ g.rotm("y", tau)
    return (T + B) / 2 - R @ np.array([off[0], 0, off[1]]), R


def guided(pt, s, x):
    """兩耳中心都在導槽中心線 pt(弧長) 上、字模中心在弧長 s 時的 (參考點, R)；x 為耳中心的局部 X。"""
    c = 1.0
    for _ in range(2):                      # 字模有偏擺時，兩耳沿導槽的距離要乘上 cos
        B, T = pt(s + G_LO * c), pt(s - G_UP * c)
        c = math.sqrt(1 - ((T - B)[0] / np.linalg.norm(T - B)) ** 2)
    return frame(B, T, (x, G_MID))


def pose_of(p, R):
    return (*map(float, p), *g.euler(R))


# ── 字模庫 ───────────────────────────────────────────────────────
ES = np.array([math.cos(P.MAG_SLOPE * D), math.sin(P.MAG_SLOPE * D)])       # 沿坡向上（Y, Z）
EN = np.array([-ES[1], ES[0]])                                              # 字模庫上表面的法向
MID = 0.50                                                                  # 字模中心面在上表面下方的深度
C0 = np.array(P.MAG_LO) - MID * EN                                          # 下端的字模中心點
FIRST = 0.20                                                                # 最下面那個字模的底端離字模庫下緣


@lru_cache(None)
def tilt(ch):
    """槽道相對最陡坡線的偏角（度，正＝上端偏右）。"""
    return math.atan2(P.ch_x_up(ch) - P.ch_x_lo(ch), P.MAG_L) / D


# 槽道是斜的（上寬下窄），字模進出字模庫時要沿槽道方向走，直到上耳（或下耳）完全離開槽口才能擺正。
# (a, b)：離槽口 a 以內照槽道方向走，a 到 b 之間逐漸轉正；整段側移＝斜率 ×(a+b)/2
EXIT_LO, EXIT_UP = (0.50, 1.50), (0.10, 0.55)


def _ramp(e, a, b):
    e = min(e, b)
    return e if e <= a else e - (e - a) ** 2 / (2 * (b - a))


def ch_slope(ch):
    """槽道側移的斜率 dX/d(沿坡距離)；ch 可為小數（導片所在位置）。"""
    return (P.ch_x_up(ch) - P.ch_x_lo(ch)) / P.MAG_L


def ch_x(ch, d):
    """離下緣 d（沿坡；槽口外沿導槽中心線量）處字模耳中心的 X。"""
    if d < 0:
        return P.ch_x_lo(ch) - ch_slope(ch) * _ramp(-d, *EXIT_LO)
    if d > P.MAG_L:
        return P.ch_x_up(ch) + ch_slope(ch) * _ramp(d - P.MAG_L, *EXIT_UP)
    return P.ch_x_lo(ch) + ch_slope(ch) * d


def fall_x(ch):
    """組字入口內（轉正後）字模耳中心的 X；導片以此為準。"""
    return ch_x(ch, -9.0)


def top_x(ch):
    """槽道入口內（轉斜前）字模耳中心的 X。"""
    return ch_x(ch, P.MAG_L + 9.0)


def slot_d(ch, k):
    """第 k 個字模（0＝最下面）中心離下緣的沿坡距離。"""
    c = math.cos(tilt(ch) * D)
    return FIRST + (P.MAT_H / 2 + k * (P.MAT_H + GAP_STACK)) * c


def mag_pose(ch, k):
    """字模庫中第 k 個字模的 (參考點, R)。"""
    d = slot_d(ch, k)
    e = P.ear_t(ch)
    R = g.rotm("x", P.MAG_SLOPE - 90) @ g.rotm("y", tilt(ch))
    q = C0 + ES * d
    c = np.array([ch_x(ch, d), q[0], q[1]])
    return c - R @ np.array([-e / 2, 0, P.MAT_H / 2]), R


def mag_step(ch):
    """整疊下滑一格的位移向量。"""
    return mag_pose(ch, 0)[0] - mag_pose(ch, 1)[0]


# ── 組字入口：字模庫 → 斜板 → 轉彎 → 垂直落下（Y–Z 平面） ────────
BEND_R = 5.00               # 導槽中心線的轉彎半徑 C：由字模庫中心線直接轉成垂直，離下緣 .98 才開始彎（上限 7.0）
ENT = Lane([C0 + ES * 2.0, (P.Y_L, P.ENT_BEND_Z), (P.Y_L, 30.0)], [0, BEND_R, 0])
ENT_S0 = 2.0                # 字模庫下緣在 ENT 上的弧長
BELT_DIR = np.array([-math.cos(P.BELT_ANGLE * D), -math.sin(P.BELT_ANGLE * D)])     # 上帶行進方向（X, Z）
BELT_N = np.array([-math.sin(P.BELT_ANGLE * D), math.cos(P.BELT_ANGLE * D)])        # 帶面法向
_R1 = P.BELT_LO[2] + P.BELT_T
BELT_TAN = np.array(P.BELT_LO[:2]) + BELT_N * _R1       # 上帶外表面離開主動輪的切點 (12.92, 37.70)
BELT_V = 2 * math.pi * (P.BELT_LO[2] + P.BELT_T / 2) * P.BELT_RPM / 60      # 皮帶速度
BELT_END = np.array(P.IDLER) + BELT_N * _R1             # 上帶在惰輪側的切點


def belt_z(x):
    """上帶外表面（延長線）在 x 處的高度。"""
    return float(BELT_TAN[1] + (x - BELT_TAN[0]) * math.tan(P.BELT_ANGLE * D))


def belt_top(x):
    """上帶外表面在 x 處的 (高度, 傾角弧度)；惰輪切點以右是繞著惰輪的圓弧，最右邊幾個槽道的字模落在這裡。"""
    if x <= BELT_END[0]:
        return belt_z(x), P.BELT_ANGLE * D
    q = math.asin((P.IDLER[0] - x) / _R1)
    return P.IDLER[1] + _R1 * math.cos(q), q


# ── 導片：上段直，下段往左彎到皮帶上緣 ───────────────────────────
# Fig. 12 描線（y＝−17.0 平面，讀數誤差 ±.1–.2 吋）B：直線段 X →（離帶面高度, 左移）
#   14.1：1.28→.02、.33→.25；15.9：2.27→.12、1.13→.23、.40→.43；19.5：1.80→.25、.99→.45、.40→.77；21.7：1.63→.20、.93→.47、.38→.83
#   23.1 只看得到最後 1.5 吋（.91→.21、.44→.38）；14.1 以左與 23.1 以右照片看不到，左移量是外推 C
GT = 0.018                                  # 導片厚 C
N_GUIDE = 28
GAP_X, GUIDE_GAP = (11.6, 11.86, 12.5, 13.1), (1.32, 1.05, .52, .42)      # 直線段 X → 導片下端離帶面（垂直量）B：Fig. 12 .33–.44；最左三片在滑槽上方，讓開立起來的字模 C
LAT_Z0 = 51.3                               # 由此處開始左彎 C：展直高度，字模庫下緣以下
LAT_K = 0.65                                # 接近帶面時左移每吋的相對變化 B
LAT_X, LAT_A = (11.9,14.1, 15.95, 19.5, 21.7, 23.1), (0.0, .28, .43, .68, .80, .80)      # 直線段 X → 在該 X 的帶面高度處的左移
SLIDE = 0.015                             # 字模右面與導片之間留的間隙 C


BEND_Z = float(ENT.at(ENT.s[-2])[0][1])     # 轉彎的終點；以下完全垂直


def straight_z(y, z):
    """導槽裡一點的「展直高度」：把轉彎拉直後的高度；轉彎終點以下就是 Z。與導槽垂直的一條線上各點相同，前後耳才會有相同的左移。"""
    if z <= BEND_Z:
        return z
    q = math.atan2(z - BEND_Z, P.Y_L + BEND_R - y)
    q1 = (90 - P.MAG_SLOPE) * D
    if q <= q1:
        return BEND_Z + BEND_R * q
    p = ENT.at(ENT.s[1])[0]
    return BEND_Z + BEND_R * q1 + float((np.array([y, z]) - p) @ ES)


def _bent_z(h):
    """導槽中心線上展直高度 h 處的 Z。"""
    return float(ENT.at(ENT.s[-2] + BEND_Z - h)[0][1])


@lru_cache(None)
def _bend(x):
    """(左移量, 帶面到起彎點的高度, 次方, 導片下端高度, 下端左移, 下端斜率)。"""
    z0 = belt_top(x)[0]
    h0, a = LAT_Z0 - z0, float(np.interp(x, LAT_X, LAT_A))
    n = max(2.0, LAT_K * h0)
    ze, gap = z0, float(np.interp(x, GAP_X, GUIDE_GAP))
    for _ in range(60):
        e = a * ((LAT_Z0 - ze) / h0) ** n
        ze += .5 * (belt_top(x - e)[0] + gap - _bent_z(ze))
    e = a * ((LAT_Z0 - ze) / h0) ** n
    return a, h0, n, ze, e, e * n / (LAT_Z0 - ze)


def guide_lat(x, z):
    """直線段在 x 的導片，到展直高度 z 時往左偏多少；下端以下沿切線延伸（字模離開導片後照原方向走）。"""
    a, h0, n, ze, e, k = _bend(x)
    if z < ze:
        return e + k * (ze - z)
    return a * ((LAT_Z0 - z) / h0) ** n if z < LAT_Z0 else 0.0


def ch_span(ch):
    """字模在入口內（轉正之後、左彎之前）佔用的 X 範圍。"""
    r = fall_x(ch) + P.ear_t(ch) / 2
    return r - P.mat_w(ch), r


@lru_cache(None)
def guide_x():
    """28 片導片直線段的中心 X：最左、最右各一片，中間 26 片放在最寬的槽間空隙，間距 < 3/4 吋（LMP p.79）。
    左耳座的固定螺絲（頭徑 .36）正前方不放導片：螺絲要往前退得出來，入口才能整組拿下。"""
    from .m11_frame import EARS
    iv = [ch_span(c) for c in range(P.CH_N)]
    gap = [((iv[i][1] + iv[i + 1][0]) / 2, iv[i + 1][0] - iv[i][1]) for i in range(P.CH_N - 1)]
    a, b = iv[0][0] - .020 - GT / 2, iv[-1][1] + .042 + GT / 2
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
    clear = lambda x: abs(x - EARS[0][0]) > .18 + GT / 2 + .01
    xs = [x if clear(x) else next(q[0] for q in gap if q[0] > x and clear(q[0])) for x in xs]
    assert len(xs) == N_GUIDE and max(np.diff(xs)) < .75
    for x in xs:                            # 每一片都不進入任何槽道的字模範圍
        assert min(max(p - (x + GT / 2), (x - GT / 2) - q) for p, q in iv) >= .005
    return tuple(xs)


def guide_at(x, p):
    """直線段在 x 的導片，板身在 p＝(Y, Z) 處的 X：靠字模庫的一段順著槽道的斜度（EXIT_LO），往下直，再往左彎。"""
    fx = [fall_x(c) for c in range(P.CH_N)]
    i = min(max(int(np.searchsorted(fx, x)) - 1, 0), P.CH_N - 2)
    c = i + (x - fx[i]) / (fx[i + 1] - fx[i])                   # 導片所在的槽道號（小數；槽距不相等）
    return x + ch_x(c, float((np.asarray(p) - C0) @ ES)) - fall_x(c) - guide_lat(x, straight_z(*map(float, p)))


def guide_end(x):
    """導片下端 (X, Z)：板厚中央，離正下方的帶面 GUIDE_GAP。"""
    _, _, _, z, e, _ = _bend(x)
    return x - e, _bent_z(z)


@lru_cache(None)
def _right(ch):
    """槽道右邊那片導片的 (X, 字模右面到導片左面的原有空隙)。"""
    r = ch_span(ch)[1]
    x = next(q for q in guide_x() if q > r)
    return x, x - GT / 2 - r


def fall_lat(ch, z):
    """字模耳中心在展直高度 z 的左移：先直落，碰到右邊那片導片後順著它的左面滑下去。

    同一隔間的幾個槽道下段會合到同一片導片上；各槽道若各自照 guide_lat 平行左彎，軌跡的法向間距會縮到一半以下，字模會切進導片。
    """
    x, d = _right(ch)
    c = min(SLIDE, .6 * d)
    k = (guide_lat(x, z - .01) - guide_lat(x, z + .01)) / .02
    u = guide_lat(x, z) + c + .05 * k - d                     # 第三項：傾斜後的厚度，與兩耳以外的端部超出曲線的量
    w = min(.10, d - c)                                         # 接上導片的過渡範圍，切線連續
    return 0.0 if u <= -w else u if u >= w else (u + w) ** 2 / (4 * w)


def _ent_pose(ch, s, dx=0.0):
    """字模中心在 ENT 弧長 s 時的 (參考點, R)。"""
    def pt(q):
        p, _ = ENT.at(q)
        return np.array([ch_x(ch, ENT_S0 - q) - fall_lat(ch, BEND_Z + ENT.s[-2] - q), p[0], p[1]])
    return guided(pt, s, -P.ear_t(ch) / 2)


def _seat(ch, R, slope):
    """字模以姿態 R 靠在傾角 slope（弧度）的帶面上時，最低的一角貼著帶面，參考點要比帶面高多少。

    剛落下時字模還前後斜著，底面的前緣或後緣先碰到；只讓參考點（底面前後中央）貼著帶面，那一角會陷進皮帶。
    """
    e, k = P.MAT_EARS / 2, math.tan(slope)
    q = np.array([(u, v, h) for v in (-e, e) for u, h in ((0.0, 0.0), (-P.mat_w(ch), 0.0), (0.0, P.MAT_H))]) @ R.T
    return float((k * q[:, 0] - q[:, 2]).max())


@lru_cache(None)
def _fall(ch):
    """釋放 → 碰到皮帶。回傳 (Motion, 落點姿態, 落點速度)。"""
    s0 = ENT_S0 - slot_d(ch, 0)

    def h(s):
        p, R = _ent_pose(ch, s)
        z, q = belt_top(p[0])
        return p[2] - z - _seat(ch, R, q)
    a, b = s0, ENT.s[-1]
    for _ in range(80):
        m = (a + b) / 2
        a, b = (m, b) if h(m) > 0 else (a, m)
    c = np.array([-P.mat_w(ch) / 2, 0, P.MAT_H / 2])

    def com(s):
        p, R = _ent_pose(ch, s)
        return p + R @ c
    mo = Motion(0.0, s0, 0.0).fall(ENT, b, side=lambda s: fall_lat(ch, BEND_Z + ENT.s[-2] - s), span=(s0, b), n=161, com=com)
    return mo, _ent_pose(ch, b), mo.v


# ── 皮帶 → 滑槽 → 星輪（X–Z 平面，參考點＝右下稜） ───────────────
STAND_X = 10.68             # 字模立到升降架下軌時右面的 X（星輪臂在 117° 之前碰不到）
_t = P.BELT_ANGLE * D
_dx, _dz = BELT_TAN[0] - STAND_X, BELT_TAN[1] - P.Z_ASM
CHUTE_R = (_dz - _dx * math.tan(_t)) / (math.sin(math.pi / 2 - _t) - (1 - math.sin(_t)) * math.tan(_t))     # 滑槽末段圓弧半徑
CHUTE_L = (_dx - CHUTE_R * (1 - math.sin(_t))) / math.cos(_t)                                               # 直段長


@lru_cache(None)
def _land(ch):
    """落帶的一瞬：(腳沿帶面的速度, 前後傾角, 左右傾角, 被皮帶帶動後的轉速)；弧度。

    腳的速度突然改成沿帶面（不超過帶速），離腳 2/3 高的撞擊中心保持原來的速度，所以轉速＝腳在垂直桿身方向的速度變化 ÷（2/3 高）。
    """
    mo, (p, R), v = _fall(ch)
    q0 = belt_top(p[0])[1]
    h = BEND_Z + ENT.s[-2] - mo.x
    k = (fall_lat(ch, h) - fall_lat(ch, h + .02)) / .02
    along = min(v * (k * math.cos(q0) + math.sin(q0)), BELT_V)
    u = R[:, 2]
    rx, ry = math.atan2(-u[1], u[2]), math.asin(u[0])
    w = (along * math.cos(q0 + ry) - v * (k * math.cos(ry) - math.sin(ry))) / (P.MAT_H * 2 / 3)
    return along, rx, ry, max(w, 0.0)


@lru_cache(None)
def _tip(ch):
    """落帶後怎麼倒平。回傳 (左右傾角函數 t→弧度, 取樣節點, 平躺的時刻)。

    腳被皮帶帶走，右面或右上角靠著右邊導片的左面滑下來；整個字模滑離導片下端之後，才以腳為支點由重力倒到帶面上。
    """
    lane, m, t0, t1 = _ride(ch)
    _, _, ry, w = _land(ch)
    x, d0 = _right(ch)
    clr = min(SLIDE, .6 * d0)
    ze = _bend(x)[3]
    zs = np.linspace(ze, ze + 1.4, 281)                        # 導片左面
    k = np.array([guide_lat(x, z - .01) - guide_lat(x, z + .01) for z in zs]) / .02
    S = np.stack([x - np.array([guide_lat(x, z) for z in zs]) - GT / 2 * np.sqrt(1 + k * k), [_bent_z(z) for z in zs]], 1)

    end = np.array(guide_end(x))                                # 導片下端的中心

    def foot(t):
        q, u = lane.at(m(min(t, t1)))
        return q, math.pi / 2 - math.atan2(-u[1], -u[0])        # 位置、平躺時的傾角

    def lean(t):
        q, full = foot(t)
        d = S - q
        r = np.hypot(d[:, 0], d[:, 1])
        j = max(int(np.searchsorted(r, P.MAT_H)), 1)            # 右面搆得到的一段：離腳一個字模高以內；滑離（off）以前至少受導片下端限制
        lim = full
        if j:
            a = np.arctan2(d[:, 0], d[:, 1]) - np.arcsin(np.minimum(1.0, clr / r))
            lim = float(a[:j].min())
            if j < len(r):
                lim = min(lim, float(a[j - 1] + (a[j] - a[j - 1]) * (P.MAT_H - r[j - 1]) / (r[j] - r[j - 1])))
        return min(ry + w * (t - t0), max(lim, ry), full)

    def off(t):
        return math.hypot(*(end - foot(t)[0])) - P.MAT_H - GT / 2 - .001      # 頂端要整個低於導片下端（含半個板厚）才開始倒
    a, b = t0, t1
    if off(b) > 0:
        for _ in range(60):
            c = (a + b) / 2
            a, b = (a, c) if off(c) > 0 else (c, b)
    tr, h = a if off(t1) > 0 else t1, 1e-5
    a0 = foot(tr)[1] - lean(tr)                                 # 滑離時離平躺還差的角度與轉速
    w0 = max(0.0, (lean(tr) - lean(tr - h)) / h)
    acc = 1.5 * G / P.MAT_H * math.cos(_t)                      # 均勻桿繞一端倒下
    tf = tr + (math.sqrt(w0 * w0 + 2 * acc * max(a0, 0.0)) - w0) / acc

    def at(t):
        if t <= tr:
            return lean(t)
        d = min(t, tf) - tr
        return foot(t)[1] - max(0.0, a0 - w0 * d - acc * d * d / 2)
    return at, [*np.linspace(t0, tr, 25), *np.linspace(tr, min(tf, t1), 13)], tf


@lru_cache(None)
def _ride(ch):
    """皮帶與滑槽段。回傳 (Lane, Motion, 倒平角函數, 站定時刻)。t 由釋放起算。"""
    mo, (p, R), v = _fall(ch)
    q0 = belt_top(p[0])[1]
    a = np.array([p[0], p[2] - _seat(ch, R, q0)])
    q = BELT_TAN + BELT_DIR * CHUTE_L
    end = np.array([STAND_X, P.Z_ASM])
    n = np.array([BELT_DIR[1] * -1, BELT_DIR[0]])       # 行進方向的左側
    arc = _R1 * (_t - q0)                               # 落在惰輪圓弧段時，先沿圓弧走到切點
    lane = Lane([BELT_END if arc > 0 else a, q], [0, 0])
    if arc > 0:
        lane.seg.insert(0, ("arc", a, np.array([-math.cos(q0), -math.sin(q0)]), np.array([math.sin(q0), -math.cos(q0)]), _R1, _t - q0, arc))
    lane.seg.append(("arc", q, BELT_DIR, n, CHUTE_R, math.pi / 2 - _t, CHUTE_R * (math.pi / 2 - _t)))
    lane.s = np.concatenate([[0], np.cumsum([k[-1] for k in lane.seg])])
    assert np.linalg.norm(lane.at(lane.s[-1])[0] - end) < 1e-9
    sb = arc + max(0.0, float((BELT_TAN - (BELT_END if arc > 0 else a)) @ BELT_DIR))    # 離開皮帶處
    m = Motion(mo.t, 0.0, _land(ch)[0])
    for b in lane.breaks(0.0, sb)[1:] if sb > 0 else []:
        u = lane.at((m.x + b) / 2)[1]
        m.run(b, -G * u[1] + MU * G * abs(u[0]), vmax=BELT_V)
    s1 = lane.s[-2]
    if s1 > m.x:
        m.run(s1, G * (math.sin(_t) - MU * math.cos(_t)))
    m.fall(lane, lane.s[-1], 0.0)
    return lane, m, float(mo.t), float(m.t)


def transit(ch):
    """釋放（按鍵 + KEY_REL）→ 站在升降架下軌上的秒數。

    間隔楔（None）：SB_FREE 是「按鍵 → 放開」，換成以 KEY_REL 為起點，再加上落下的時間（sbfall）。耳坐到軌上的那一刻，
    星輪臂正好抵著套片右面（SB_PUSH 度）；到站時刻以臂在 90 + STAR_ARRIVE 度為準，所以往前扣掉這段轉角。
    """
    if ch is None:
        from . import demo
        return SB_FREE - demo.KEY_REL + SB_FALL - (SB_PUSH - 90.0 - demo.STAR_ARRIVE) / demo.STAR_DEG_S
    return _ride(ch)[3]


def drop_pose(ch, t):
    """釋放後 t 秒的姿態（t ≤ transit）。"""
    mo, (p1, R1), _ = _fall(ch)
    if t <= mo.t:
        p, R = _ent_pose(ch, mo(max(t, 0.0)))
        return pose_of(p, R)
    lane, m, t0, t1 = _ride(ch)
    q, u = lane.at(m(min(t, t1)))
    sl = math.atan2(-u[1], -u[0])
    full = 90 - math.degrees(sl)
    lean, _, tf = _tip(ch)
    if t >= tf:
        return (float(q[0]), P.Y_L, float(q[1]), 0.0, full, 0.0)
    _, rx, ry, _ = _land(ch)
    k = (t - t0) / (tf - t0)                            # 前後的傾斜與偏移在倒平的同時收掉
    R = g.rotm("x", rx / D * (1 - k)) @ g.rotm("y", lean(t) / D)
    return pose_of(np.array([q[0], p1[1] + (P.Y_L - p1[1]) * k, q[1] + _seat(ch, R, sl)]), R)


# ── 間隔楔盒 ─────────────────────────────────────────────────────
# 間隔楔以兩耳掛在往右下傾斜的盒軌上，下端偏左，被扣留板（LMP Fig. 1-6 件 6）鉤住，最前面那支的耳抵著軌端的擋肩。
# pawl 平時在上，尖端被第一支的耳往右推開。按鍵後凸輪抬起立桿，pawl 靠自重落到耳下，片簧把它推進耳底；凸輪回程時
# 立桿被彈簧拉下，pawl 上升，把第一支抬過擋肩：下端先離開扣留板，再往右滑下短斜面，擺正後垂直落下（LMP pp.85–89）。
# 所以放開是在凸輪動作的末段。高度、時刻都查不到數字（C），由尺寸閉合。
EAR_Z = P.BAND_SLEEVE - P.BAND_EAR_H        # 耳底離參考點的高度 1.260
SB_SLOPE = 24.3             # 導軌傾角 B：LMP Fig. 1-6（軸測，已換算）、照片盒頂兩角（notes/14）
SB_TILT = 4.5               # 盒內間隔楔的傾角（下端偏左） B：LMP Fig. 1-6 放大圖量得 3.4–6 度
SB_X0 = 11.08               # 排在最前面那支的耳右面（導軌右端的擋肩） B：照片（notes/14）
SB_PITCH = (P.BAND_T[0] + P.BAND_RIGHT + .0003) / (math.cos(SB_TILT * D) + math.tan(SB_SLOPE * D) * math.sin(SB_TILT * D))       # 盒內相鄰兩支的 X 距離：傾斜時下端厚的部分剛好互相靠住
SB_LANE = SF.LANE           # 放開後垂直落下時的右面 X 11.195 B：落在星輪上（sbfall）
SB_LIFT = 0.14              # pawl 抬起的高度 C：抬到一半時長楔下端已離開扣留板（鉤住 3/64–1/16 吋，LMP p.89）
SB_DIP = P.stroke("spaceband_pawl")[1] - P.stroke("spaceband_pawl")[0] - SB_LIFT        # pawl 落下時尖端低於耳底的量 .035 C：LMP p.88 至少 1/32 吋
SB_SWING = 0.6              # 上升行程過了這裡才開始擺正、移向落道
(SB_T0, SB_LOW), (SB_UP0, SB_FREE) = [m[:2] for m in K.moves("spaceband_pawl")]         # 按鍵 → pawl 開始落下、落到底、開始上升、放開（timing.csv）
SB_BACK = SB_FREE + 0.15    # 按鍵 → 後面的往前遞補 C：落下那支的耳已過 pawl
SB_PAWL = (SB_X0 - .085, SB_LANE - P.BAND_EAR_T - .0035)        # pawl 尖端推到底（在耳下）時的左、右緣 X
SB_SIDE = SB_X0 + .003 - SB_PAWL[0]         # 平時被耳往右推開的距離
SB_X1 = 8.90 + P.BAND_EAR_T                 # 盒軌由平轉斜的地方，以耳的右面計 B：照片盒頂平段到 X 8.9（notes/14）；pawl 停在 9.05，間隔楔先滑下去
SB_Z0 = P.Z_TRF - (SB_X0 - SB_X1) * math.tan(SB_SLOPE * D)      # 第一支擺正時的參考高度
SB_FALL = SF.fall(SB_Z0 + SB_LIFT).t4       # 放開 → 耳坐到升降架軌上的時間（含星輪帶過頂端的一段）
SB_PUSH = SF.PUSH           # 坐定時抵住套片右面的星輪臂角度 157.7
# 傳到 pawl 的桿件（X, Z）：pawl 桿軸 D-180、按鍵桿 H-874 的鉸軸、兩桿的接點、立桿  B：照片與 EP31 Fig. 9
SB_PAWL_SHAFT, SB_KEY_HINGE = (8.04, 42.69), (20.80, 42.95)
SB_TOUCH, SB_ROD_X = (11.70, 42.80), 27.15
SB_TIP_R = .10              # 按鍵桿左端調整螺絲的球端半徑 C


def _sb_pose(x, z, tilt):
    """耳的左下角在 (x − 耳厚, z + EAR_Z)、往右傾 tilt 度的姿態。盒軌由左上往右下斜，所以耳以左下角著軌。"""
    s, c = math.sin(tilt * D), math.cos(tilt * D)
    e = P.BAND_EAR_T
    return (x - e - (-e * c + EAR_Z * s), P.Y_L, z + EAR_Z - (e * s + EAR_Z * c), 0.0, tilt, 0.0)


def sb_slot(k):
    """盒內第 k 支（0＝最前面）耳的位置，換算成擺正時的 (x, z)。"""
    x = SB_X0 - k * SB_PITCH
    return x, SB_Z0 + k * SB_PITCH * math.tan(SB_SLOPE * D)


def _sb_key(t):
    from . import demo
    return t - demo.schedule()["keys"][I_SB]


def _pawl_z(k):
    """按鍵後 k 秒，pawl 比平時（最高處）低多少（≤ 0）。"""
    s = SB_LIFT + SB_DIP
    if k <= SB_LOW:
        return -s * K.cyc(min(max((k - SB_T0) / (SB_LOW - SB_T0), 0.0), 1.0))
    return -s * (1 - K.cyc(min(max((k - SB_UP0) / (SB_FREE - SB_UP0), 0.0), 1.0)))


@lru_cache(None)
def _pawl_in():
    """尖端低到耳底以下 .004、片簧開始把它推進去的時刻（按鍵後的秒數）。"""
    a, b = SB_T0, SB_LOW
    for _ in range(60):
        m = (a + b) / 2
        a, b = (m, b) if SB_LIFT + _pawl_z(m) > -.004 else (a, m)
    return b


SB_SNAP = .015              # 片簧把 pawl 推進耳底的時間 C


def sb_pawl(t):
    """kbd 時刻 t，pawl 尖端相對平時位置的 (高度 ≤ 0, 往左移的距離 0–SB_SIDE)。"""
    k = _sb_key(t)
    u = K.cyc(min(max((k - _pawl_in()) / SB_SNAP, 0.0), 1.0))
    if k > SB_BACK:                                         # 下一支滑下來，耳把尖端往右推回去
        x = sb_slot(1)[0] + SB_PITCH * _sb_adv(k - SB_BACK)
        u = min(1.0, max(0.0, 1 - (x + .003 - SB_PAWL[0]) / SB_SIDE))
    return _pawl_z(k), SB_SIDE * u


def _turn(p, c, a):
    s, k = math.sin(a), math.cos(a)
    x, z = p[0] - c[0], p[1] - c[1]
    return c[0] + x * k - z * s, c[1] + x * s + z * k


@lru_cache(4096)
def _sb_chain(dz):
    """pawl 高度 dz 時 (pawl 桿角, 按鍵桿角, 立桿升起)；角度為度，正面看逆時針為正。

    pawl 桿靠自重壓在按鍵桿左端調整螺絲的球端上；按鍵桿右端掛在立桿上。
    """
    c, q, h = SB_PAWL_SHAFT, SB_TOUCH, SB_KEY_HINGE
    r = (SB_PAWL[0] + SB_PAWL[1]) / 2 - c[0]                # pawl 銷平時與桿軸同高
    a = math.asin(dz / r)
    n = (-math.sin(a), math.cos(a))
    p = _turn(q, c, a)                                      # 桿的下緣平時是水平線，隨桿轉
    lo, hi = -.1, .1
    for _ in range(50):
        m = (lo + hi) / 2
        b = _turn((q[0], q[1] - SB_TIP_R), h, m)
        d = (p[0] - b[0]) * n[0] + (p[1] - b[1]) * n[1]     # 球心到桿下緣的距離
        lo, hi = (lo, m) if d > SB_TIP_R else (m, hi)       # 按鍵桿逆時針轉（角度變大）左端下降、距離變大
    m = (lo + hi) / 2
    return a / D, m / D, (SB_ROD_X - h[0]) * math.sin(m)


def sb_levers(t):
    """kbd 時刻 t 的 (pawl 桿角, 按鍵桿角, 立桿升起)。立桿升起時 pawl 落下。"""
    return _sb_chain(round(_pawl_z(_sb_key(t)), 9))


def sb_marks():
    """間隔楔釋放機構的取樣時刻（kbd 秒）：各段的轉折與段內等距點。"""
    from . import demo
    s = demo.schedule()
    k = s["keys"][I_SB]
    q = [np.linspace(a, b, n) for a, b, n in ((SB_T0, SB_LOW, 25), (SB_UP0, SB_FREE, 41), (_pawl_in(), _pawl_in() + SB_SNAP, 9), (SB_BACK, SB_BACK + .06, 25))]
    return np.unique(np.round(np.concatenate([[0.0, s["kbd_end"]], k + np.concatenate(q)]), 9))


def sb_lift(t):
    """第一支間隔楔被抬起的進度 0–1（kbd 時刻 t）；放開後保持 1，直到下一支遞補時歸零。"""
    k = _sb_key(t)
    return 0.0 if k < SB_UP0 or k > SB_BACK else max(0.0, SB_LIFT + _pawl_z(k)) / SB_LIFT


def _sb_adv(t):
    """遞補一格的進度 0–1（t 由 pawl 回位起算）；沿斜軌重力滑動。"""
    a = G * (math.sin(SB_SLOPE * D) - MU * math.cos(SB_SLOPE * D))
    L = SB_PITCH / math.cos(SB_SLOPE * D)
    return min(1.0, max(0.0, a * max(t, 0.0) ** 2 / 2 / L))


def sb_queue_pose(k, t):
    """盒內第 k 支（k ≥ 1）在 kbd 時刻 t 的姿態。"""
    from . import demo
    key = demo.schedule()["keys"][I_SB]
    u = _sb_adv(t - key - SB_BACK)
    (x0, z0), (x1, z1) = sb_slot(k), sb_slot(k - 1)
    return _sb_pose(x0 + (x1 - x0) * u, z0 + (z1 - z0) * u, SB_TILT)


# ── 星輪打滑 ─────────────────────────────────────────────────────
def sb_fall():
    """示範行那支間隔楔的落下過程（sbfall.Fall；時間由放開起算）。"""
    return SF.fall(SB_Z0 + SB_LIFT)


def star_slip(t):
    """星輪落後傳動齒輪的角度（度，≤ 0）：間隔楔落下時擋住星輪臂，小齒輪與摩擦片之間打滑，總共落後兩格（sbfall）。"""
    return sb_fall().slip(_sb_key(t) - SB_FREE)


def star_knots():
    from . import demo
    s = demo.schedule()
    return np.unique(np.round(np.concatenate([[0.0, s["kbd_end"]], s["keys"][I_SB] + SB_FREE + sb_fall().knots()]), 9))


# ── kbd：整段姿態 ────────────────────────────────────────────────
def width(i):
    ch = P.DEMO_CHANNELS[i]
    return P.BAND_T[0] if ch is None else P.mat_w(ch)


def _star_x(i, t):
    """星輪把第 i 件推到定位的右面 X；站定前為站定位置。"""
    from . import demo
    s = demo.schedule()
    x0 = SF.SEAT if P.DEMO_CHANNELS[i] is None else STAND_X
    a = 90.0 + demo.STAR_ARRIVE + demo.STAR_DEG_S * (t - s["arrive"][i])
    if a >= 180.0:
        return P.X_LINE_ASM
    return min(x0, P.STAR[0] + P.STAR[2] * math.cos(a * D)) if a > 90 else x0


def line_push(i, t):
    """第 i 件擠進行尾時，把前面各件往左推的距離。"""
    from . import demo
    if t < demo.schedule()["arrive"][i]:
        return 0.0
    return max(0.0, width(i) - (_star_x(i, t) - P.X_LINE_ASM))


def elev_z(t):
    """整行字模被組字升降架抬起的高度（字模留在上面，由傳送滑座帶走）。升降架本體用 elev_slide。"""
    from . import demo
    s = demo.schedule()
    u = min(max((t - s["up0"]) / demo.ELEV_DT, 0.0), 1.0)
    return (P.Z_DEL - P.Z_ASM) * K.cyc(u)


ELEV_BACK = 0.45            # 鎖扣推開後升降架落回的時間（自重減去平衡彈簧；最大加速度 .34 g） C
ELEV_CLEAR = 0.15           # 整行右端離開升降架左端多遠，滑座上的長條才推開鎖扣 C
ASM_BACK = (0.42, 0.40)     # 組字滑座：升降架開始上升後多久煞車放開（長楔已高過手指）、發條拉回右端的時間 C


@lru_cache(None)
def elev_free():
    """升降架鎖扣被推開的時刻（kbd 秒）。"""
    from . import demo
    s = demo.schedule()
    a, b = s["del0"], s["del1"]
    for _ in range(60):
        m = (a + b) / 2
        a, b = (m, b) if del_x(m) > P.ELEV_X[0] - ELEV_CLEAR else (a, m)
    return b


def elev_slide(t):
    """升降架本體的高度：手柄抬起 → 鎖扣扣住 → 滑座推開鎖扣 → 落回最低位置。"""
    return elev_z(t) - (P.Z_DEL - P.Z_ASM) * K.cyc(min(max((t - elev_free()) / ELEV_BACK, 0.0), 1.0))


def asm_slide(t):
    """組字滑座手指右面的 X：組字中貼著行的左端，整行抬走後由發條拉回起點。"""
    from . import demo
    s = demo.schedule()
    x = line_left(min(t, s["up0"]))
    return x + (P.X_LINE_ASM - x) * K.cyc(min(max((t - s["up0"] - ASM_BACK[0]) / ASM_BACK[1], 0.0), 1.0))


def kbd_marks():
    """kbd 主控中升降架、組字滑座、傳送滑座動作的取樣時刻（含所有轉折）。"""
    from . import demo
    s = demo.schedule()
    ts = {0.0, s["kbd_end"]}
    for a, b in ((s["up0"], s["up1"]), (s["del0"], s["del1"]), (elev_free(), elev_free() + ELEV_BACK),
                 (s["up0"] + ASM_BACK[0], s["up0"] + sum(ASM_BACK))):
        ts.update(np.linspace(a, b, 49).tolist())
    for j, a in enumerate(s["arrive"]):
        ts.update(np.linspace(a, a + 0.14, 15).tolist())
    return sorted(ts)


def del_x(t):
    """傳送短指左面的 X。"""
    from . import demo
    s = demo.schedule()
    u = min(max((t - s["del0"]) / demo.DELIV_DT, 0.0), 1.0)
    return P.X_DEL_FINGER - P.DELIVERY_TRAVEL * K.cyc(u)


def line_shift(t):
    """傳送滑座推動整行的位移（負＝往左）。"""
    return min(0.0, del_x(t) - P.X_LINE_ASM)


def kbd_pose(i, t):
    """第 i 件在 kbd 時刻 t 的姿態。"""
    from . import demo
    s = demo.schedule()
    ch, key = P.DEMO_CHANNELS[i], s["keys"][i]
    if ch is not None:
        r = t - key - demo.KEY_REL
        if r <= 0:
            return pose_of(*mag_pose(ch, 0))
        if r < transit(ch):
            return drop_pose(ch, r)
        z = P.Z_ASM
    else:
        r = t - key - SB_FREE
        if r <= 0:
            x, z = sb_slot(0)
            u = min(max((t - key - SB_UP0) / (SB_FREE - SB_UP0), 0.0), 1.0)
            w = K.cyc(max(0.0, (u - SB_SWING) / (1 - SB_SWING)))
            h = SB_LIFT * sb_lift(t)
            x += h * math.tan(SB_TILT * D)      # 還傾斜時順著與下一支相貼的面往上滑
            return _sb_pose(x + (SB_LANE - x) * w, z + h, SB_TILT * (1 - w))
        if r < SB_FALL:
            x, z, a = sb_fall().pose(r)
            return (x, P.Y_L, z, 0.0, a, 0.0)
        z = P.Z_ASM
    x = _star_x(i, t) - sum(line_push(j, t) for j in range(i + 1, demo.N_KEYS))
    return (x + line_shift(t), P.Y_L, z + elev_z(t), 0.0, 0.0, 0.0)


def line_left(t):
    """組字中整行左端的 X（組字滑座手指的位置）；沒有字模時為星輪推定位置。"""
    from . import demo
    s = demo.schedule()
    return P.X_LINE_ASM - sum(line_push(j, t) for j in range(demo.N_KEYS) if t >= s["arrive"][j])


# ── cam：鑄造循環 ────────────────────────────────────────────────
DROP_AT = 189.0             # 鑄模退開後，長楔在這個凸輪角自由落回（LMP p.131：行鬆開後間隔楔落下）
CAM_DEG_S = 360.0 / 9.47
I_SB = P.DEMO_CHANNELS.index(None)
END_X = P.X_DEL_FINGER - P.DELIVERY_TRAVEL      # 送到定位後整行右端 −2.206
PUSH_1, _, PUSH_2, PULL = K.TR.STEP     # 移轉滑座的第一行程、部分退回、第二行程、拉回間隔楔的凸輪角起訖
TRANSFER_AT = PUSH_1[0]                 # 移轉滑座開始動作
SE_UP = K.moves("second_elevator")[-1][0]       # 第二升降臂帶著字模開始上升
# 齒條、連桿與字模要用同一組取樣角：取樣之間是線性內插，間隔不同就會相對滑動
SE_KNOTS = np.concatenate([np.arange(m[0], m[1] + 0.01, 0.25) for m in K.moves("second_elevator")])


@lru_cache(None)
def rest_x(i):
    """送到第一升降夾口後第 i 件右面的 X。"""
    return END_X - sum(width(j) for j in range(i + 1, len(P.DEMO_CHANNELS)))


def jbar_z(c, x=None):
    """齊行桿頂面在 x 處的高度：左右推桿不同步時桿會傾斜。"""
    x = (P.X_RJAW - P.MEASURE / 2) if x is None else x
    xl, xr = K.JU.X_ROD
    u = (x - xl) / (xr - xl)
    return P.Z_JBAR + (1 - u) * K.JU.rod("vc", c) + u * K.JU.rod("ju", c)


@lru_cache(None)
def _sb_x():
    return rest_x(I_SB)


def _wedge_foot(h):
    """長楔上升 h 時，底面左、右兩稜的 X。整行往固定邊移、長楔沿斜面往左移都算在內。"""
    x = _sb_x() + (P.X_RJAW - END_X) * h / P.BAND_H - P.BAND_TAPER * h
    return x - P.BAND_T[0], x + P.BAND_RIGHT


def _lifted(c):
    """齊行桿在凸輪角 c 把長楔頂起的高度。桿面傾斜時由底面較高的那一稜接觸；鑄造前整行比鑄造位置低 .010 吋。"""
    base = P.Z_DEL + K.FE.s(c) - P.BAND_DOWN
    h = 0.0
    for _ in range(12):
        h = max(0.0, *(jbar_z(c, x) - base for x in _wedge_foot(h)))
    return h


@lru_cache(65536)
def rise(c):
    """長楔相對套片的上升量：被齊行桿頂起後靠摩擦停在最高處，鑄造後自由落回。"""
    if c >= DROP_AT:
        d = (c - DROP_AT) / CAM_DEG_S
        return max(0.0, P.BAND_H - G * d * d / 2)
    a, b = K.moves("vise_closing"), K.moves("justification")
    if c <= a[0][0]:
        return 0.0
    h = _lifted(min(c, b[0][1]))                        # 第一次齊行
    return max(h, _lifted(min(c, b[2][1]))) if c > a[2][0] else h


def _swell(c):
    """行內膨脹的進度 0–1（間隔楔由最薄到撐緊）；落楔後行保持原位，直到移轉滑座推它。"""
    return rise(c) / P.BAND_H if c < DROP_AT else 1.0


def jaw_open(c):
    """右夾口離開固定邊的距離（夾口閉合桿帶動楔塊前為 .012 吋）。"""
    return 0.012 * (1 - K.JU.vc(c)) if c < K.moves("vise_closing")[-1][1] else 0.012


@lru_cache(65536)
def _line_x(c):
    """各件右面 X（尚未計入分類推桿）。"""
    u = _swell(c)
    grow = P.BAND_JUST - P.BAND_T[0]
    right = P.X_RJAW - END_X
    x = []
    for i in range(len(P.DEMO_CHANNELS)):
        x.append(rest_x(i) + (right if i >= I_SB else right - grow) * u)
    if c > TRANSFER_AT:
        left = P.X_TRF_FINGER + K.TR.s(min(c, PUSH_1[1]))       # 手指右面
        for i in range(len(x)):
            r = max(x[i], left + width(i))
            x[i] = r
            left = r
    return tuple(x)


@lru_cache(None)
def _sb_slope():
    """間隔楔被 pawl 拉到斜軌起點的 (凸輪角, 當時的速度 吋／秒)。"""
    x = lambda c: K.TR.pawl_x(c) + P.BAND_EAR_T
    a, b = PULL
    for _ in range(60):
        m = (a + b) / 2
        a, b = (m, b) if x(m) < SB_X1 else (a, m)
    return b, (x(b) - x(b - .01)) / .01 * CAM_DEG_S


def cam_pose(i, c):
    """主凸輪角 c 時第 i 件的姿態（間隔楔為套片）。"""
    x = _line_x(c)[i]
    y, z = P.Y_L, P.Z_DEL + (K.FE.s(c) if c < TRANSFER_AT else P.Z_TRF - P.Z_DEL)
    if i == I_SB:
        if c > PUSH_2[0]:                               # 字模已被提走：手指把間隔楔往右推，直到兩桿靠攏
            x = max(x, P.X_TRF_FINGER + K.TR.s(min(c, PULL[0])) + width(i))
        if c > PULL[0]:                                 # pawl 的推面在耳的左側，退回時把間隔楔拉回盒內
            x = max(x, K.TR.pawl_x(c) + P.BAND_EAR_T)
            t0, v0 = _sb_slope()
            if c > t0:                                  # 上了斜軌就靠自重滑到盒內隊伍的末端，靠上前一支而跟著傾斜
                d = (c - t0) / CAM_DEG_S
                a = G * (math.sin(SB_SLOPE * D) - MU * math.cos(SB_SLOPE * D))
                xe, ze = sb_slot(P.BAND_N - 1)
                L = (xe - SB_X1) / math.cos(SB_SLOPE * D)
                k = min(1.0, max((v0 * math.cos(SB_SLOPE * D) * d + a * d * d / 2) / L, (x - SB_X1) / (xe - SB_X1)))
                return _sb_pose(SB_X1 + (xe - SB_X1) * k, P.Z_TRF + (ze - P.Z_TRF) * k, SB_TILT * k)
        return (x, y, z, 0.0, 0.0, 0.0)
    if c > SE_UP:
        dy, dz = K.SE.bar(c)
        y, z = P.Y_DIST + dy, P.Z_BOX + dz
        if c > K.SH.PUSH:
            push = K.SH.X_HOME + K.SH.x(c)              # 推片右面
            xl = _line_x(c)
            left, out = push, None
            for j in range(len(xl)):
                if j == I_SB:
                    continue
                r = max(xl[j], left + width(j))
                left = r
                if j == i:
                    out = r
            x = out
    return (x, y, z, 0.0, 0.0, 0.0)


# ── dist：分類 ───────────────────────────────────────────────────
FLANK0 = P.X_SHOULDER - 0.33        # dist＝0 時，螺牙推面（牙槽的左壁）在字模耳側的 X（以導程為週期）
SCREW_V = P.SCREW_LEAD * P.TIMING["distributor_screw"][0][3] / 60.0     # 推進速度 2.0 吋／秒
LIFT_T = (0.005, 0.110)             # 每個週期中抬升的起訖（秒）；此時牙槽正對軌肩
RAMP = (8.25, 8.70)                 # 分類箱上軌斜面的起訖 X（字模右面）
BAR_X0 = 8.74                       # 分類器梁（齒軌）的左端
GUARD_DY = 0.09                     # 落下時被護板 48 往後撥開的距離，讓上耳避開下螺桿 C
GUARD_F = (0.12, 0.50)              # 撥開動作所在的落下距離
IN_R = 2.00                         # 槽道入口導槽中心線的轉彎半徑 C
ORDER = [i for i in range(len(P.DEMO_CHANNELS) - 1, -1, -1) if i != I_SB]       # 抬升順序：右端先走


def box_rail(x):
    """分類箱軌面相對 Z_BOX 的高度（字模右面在 x）：軌肩後為 .22，經斜面升到分類器梁的高度。"""
    if x <= P.X_SHOULDER:
        return 0.0
    u = min(max((x - RAMP[0]) / (RAMP[1] - RAMP[0]), 0.0), 1.0)
    return P.BOX_SHOULDER + (P.BOX_DROP - P.BOX_SHOULDER) * u


_yc = P.Y_DIST + GUARD_DY
_top = C0 + ES * P.MAG_L
IN = Lane([(_yc, P.Z_DIST + P.MAT_H / 2), (_yc, float(_top[1] + (_yc - _top[0]) * ES[1] / ES[0])), tuple(C0 + ES * 12.0)],
          [0, IN_R, 0])


IN_MOUTH = IN.s[-1] - (P.MAG_L - 12.0)      # 字模庫上緣在 IN 上的弧長


@lru_cache(None)
def _dist(i):
    """第 i 件的分類事件：抬升、上螺桿、失去支撐、入庫。

    分類開始後的第一圈沒有抬字模：抬升片原本勾在最高點，這一圈才下降到第一個字模底下（LMP p.251）。
    """
    ch = P.DEMO_CHANNELS[i]
    j = ORDER.index(i)
    from . import demo, matrix
    t0 = (j + 1) * demo.LIFT_DT
    e = P.ear_t(ch)
    pick = t0 + (P.X_SHOULDER - e - FLANK0) / SCREW_V           # 牙面碰到耳的左面
    w = P.mat_w(ch)
    xd = matrix.release(P.teeth_of(ch), w, BAR_X0 + w)          # 留下的齒沿軌肋走，全部失去支撐的位置；落進哪一槽由這裡決定，不看槽號
    to = None if xd is None else matrix.slot_at(xd - w)
    if to is None:
        raise ValueError(f"第 {ch} 槽字模的齒 {P.teeth_of(ch)} 在分類軌上找不到可以落下的槽道")
    td = pick + (xd - P.X_SHOULDER) / SCREW_V
    d1 = slot_d(to, P.MAG_PER_CH - 1)
    s1 = float((IN.s[-1]) - (d1 - 12.0))
    mo = Motion(td, 0.0, 0.0).fall(IN, s1, side=guard, span=GUARD_F)
    return dict(ch=ch, to=to, t0=t0, pick=pick, drop=td, xd=xd, land=mo.t, mo=mo, s1=s1)


def guard(s):
    """落下 s 吋時，被護板 48 往後撥開的量（0 → GUARD_DY）。"""
    return GUARD_DY * K.cyc(min(max((s - GUARD_F[0]) / (GUARD_F[1] - GUARD_F[0]), 0.0), 1.0))


def dist_end():
    return max(_dist(i)["land"] for i in ORDER)


def queue_x(i, t):
    """在分類箱內等候時的右面 X：前面的離開後由推桿往右補。"""
    lim = P.X_SHOULDER
    for q in ORDER[:ORDER.index(i)]:
        e = _dist(q)
        x = lim if t < e["pick"] else P.X_SHOULDER + (t - e["pick"]) * SCREW_V      # 前件的右面
        lim = min(P.X_SHOULDER, x - P.mat_w(e["ch"]))                               # 貼著前件左面，最多到軌肩
    return lim


def pusher(t):
    """分類推片右面的 X：跟著隊伍左端，最後停在離軌肩 1/32 吋。"""
    i = ORDER[-1]
    e = _dist(i)
    x = queue_x(i, t) if t < e["pick"] else P.X_SHOULDER + (t - e["pick"]) * SCREW_V
    return min(x - P.mat_w(e["ch"]), K.SH.X_HOME)


def dist_pose(i, t):
    """第 i 件（字模）在 dist 時刻 t 的姿態。"""
    e = _dist(i)
    ch = e["ch"]
    if t < e["pick"]:
        u = min(max((t - e["t0"] - LIFT_T[0]) / (LIFT_T[1] - LIFT_T[0]), 0.0), 1.0)
        return (queue_x(i, t), P.Y_DIST, P.Z_BOX + P.BOX_LIFT * K.cyc(u), 0.0, 0.0, 0.0)
    x = P.X_SHOULDER + SCREW_V * (t - e["pick"])
    if t < e["drop"]:
        z = box_rail(x)
        off = P.BOX_LIFT - P.BOX_SHOULDER               # 離開抬升片時落到軌面上
        z = max(z, P.BOX_LIFT - off * min(1.0, (x - P.X_SHOULDER) / 0.06))
        return (x, P.Y_DIST, P.Z_BOX + z, 0.0, 0.0, 0.0)
    er = P.ear_t(ch)
    s = e["mo"](min(t, e["land"]))
    to = e["to"]
    xr = min(x - er / 2, top_x(to))                     # 隔片把字模導到對準槽道的位置

    def pt(q):
        p, _ = IN.at(q)
        return np.array([ch_x(to, P.MAG_L + IN_MOUTH - q) if q > IN_MOUTH - EXIT_UP[1] else xr, p[0], p[1]])
    p, R = guided(pt, s, -er / 2)
    return pose_of(p + np.array([0, guard(s) - GUARD_DY, 0]), R)


# ── 取樣節點與動作段 ─────────────────────────────────────────────
def kbd_knots(i, dt=1 / 240):
    from . import demo
    s = demo.schedule()
    ch, key, arr = P.DEMO_CHANNELS[i], s["keys"][i], s["arrive"][i]
    rel = key + (demo.KEY_REL if ch is not None else SB_UP0)
    xs = [0.0, rel, s["up0"], s["up1"], s["del0"], s["del1"], s["kbd_end"]]
    if ch is not None:
        mo, _, _ = _fall(ch)
        _, m, t0, t1 = _ride(ch)
        base = key + demo.KEY_REL
        xs += [base + k[0] for k in mo.k] + [base + k[0] for k in m.k] + [base + k for k in _tip(ch)[1]] + [base + t1]
        end = base + t1
    else:
        end = key + SB_FREE + SB_FALL
        a, b = SB_UP0, SB_FREE                          # pawl 碰到耳底的時刻：間隔楔突然被帶動
        for _ in range(50):
            m = (a + b) / 2
            a, b = (m, b) if SB_LIFT + _pawl_z(m) <= 0 else (a, m)
        xs += [key + b, key + SB_UP0 + SB_SWING * (SB_FREE - SB_UP0)] + list(key + np.linspace(SB_UP0, SB_FREE, 41)) + list(key + SB_FREE + sb_fall().knots())
    xs += list(np.arange(rel, end, dt))
    w = 63.0 / demo.STAR_DEG_S
    for j in range(i, demo.N_KEYS):
        a = s["arrive"][j]
        xs += [a + w * k / 24 for k in range(25)]
    xs += list(np.linspace(s["up0"], s["up1"], 33)) + list(np.linspace(s["del0"], s["del1"], 45))
    a, b = s["del0"], s["del1"]                         # 傳送短指碰到整行右端的時刻：前後各留一個節點
    for _ in range(50):
        m = (a + b) / 2
        a, b = (a, m) if line_shift(m) < -1e-9 else (m, b)
    xs += [b - .001, b, b + .001]
    return np.unique(np.round([x for x in xs if 0 <= x <= s["kbd_end"]], 9))


@lru_cache(None)
def push_kinks(i):
    """第 i 件在主凸輪段被推動時速度突變的凸輪角：移轉手指推到它、（間隔楔）手指與 pawl 再碰到它、
    分類推桿推到它、第一個字模頂到軌肩而全行停住。"""
    def first(a, b, ok):
        if not ok(cam_pose(i, b)[0]):
            return []
        for _ in range(50):
            m = (a + b) / 2
            a, b = (a, m) if ok(cam_pose(i, m)[0]) else (m, b)
        return [b]
    a, b = PUSH_1
    x0 = cam_pose(i, a)[0]
    out = first(a, b, lambda x: x > x0 + 1e-9)
    if i == I_SB:
        x1, x2, x3 = (cam_pose(i, c)[0] for c in (PUSH_2[0], PULL[0], 360.0))
        return tuple(out + first(PUSH_2[0], PULL[0], lambda x: x > x1 + 1e-9) + first(PULL[0], PULL[1], lambda x: abs(x - x2) > 1e-9)
                     + [_sb_slope()[0]] + first(_sb_slope()[0] + .1, 360.0, lambda x: abs(x - x3) < 1e-9))     # 上斜軌、滑到盒內隊伍末端
    x1, x2 = cam_pose(i, K.SH.PUSH)[0], cam_pose(i, 360.0)[0]
    return tuple(out + first(K.SH.PUSH, 360.0, lambda x: x > x1 + 1e-9) + first(K.SH.PUSH, 360.0, lambda x: x > x2 - 1e-9))


def cam_knots(i):
    v = ["first_elevator", "transfer", "second_elevator", "shifter", "justification", "vise_closing"]
    xs = list(K.knots(*v, step=1.0)) + list(np.arange(DROP_AT, DROP_AT + 3, 0.1)) + list(SE_KNOTS)
    xs += list(np.arange(PUSH_1[0], PUSH_1[1] + 1, 0.25)) + list(np.arange(PUSH_2[0], 360.1, 0.25))
    for c in push_kinks(i):                             # 轉折點前後各留一個節點，內插才不會把停止點抹圓
        xs += [c - .02, c, c + .02]
    return np.unique(np.round([x for x in xs if 0 <= x <= 360], 9))


def dist_knots(i, dt=1 / 240):
    from . import demo
    e = _dist(i)
    j = ORDER.index(i)
    xs = [0.0, e["pick"], e["drop"], e["land"], demo.schedule()["dist_end"]]
    for q in ORDER[:j + 1]:
        p = _dist(q)
        w = P.mat_w(p["ch"]) / SCREW_V
        xs += [p["pick"], p["pick"] + w]
    a, b = e["t0"] + LIFT_T[0], e["t0"] + LIFT_T[1]
    xs += list(np.linspace(a, b, 25))
    for x in (0.03, 0.06, *(q - P.X_SHOULDER for q in RAMP)):
        xs.append(e["pick"] + x / SCREW_V)
    xs += [k[0] for k in e["mo"].k] + list(np.arange(e["drop"], e["land"], dt))
    xs.append(e["pick"] + (top_x(e["to"]) + P.ear_t(e["ch"]) / 2 - P.X_SHOULDER) / SCREW_V)
    return np.unique(np.round([x for x in xs if 0 <= x], 9))


def phases():
    """每個自由件的動作段：[(件名序號, 主控, 起, 訖, 種類, 說明)]；種類 gravity 只受重力與導槽。"""
    from . import demo
    s = demo.schedule()
    out = []
    for i, ch in enumerate(P.DEMO_CHANNELS):
        k = s["keys"][i]
        if ch is None:
            r, f = k + SB_FREE, sb_fall()
            out += [(i, "kbd", k + SB_UP0, r, "driven", "pawl 抬過擋肩"),
                    (i, "kbd", r, r + f.t1, "gravity", "在落道裡自由落下"),
                    (i, "kbd", r + f.t1, r + f.t3, "driven", "尾端落在星輪上，被帶到行尾、推正"),
                    (i, "kbd", r + f.t3, r + f.t4, "gravity", "沿行尾落到升降架軌上"),
                    (i, "kbd", r + f.t4, s["arrive"][i] + 63 / demo.STAR_DEG_S, "driven", "星輪推入行尾")]
            continue
        r = k + demo.KEY_REL
        mo = _fall(ch)[0]
        out += [(i, "kbd", r, r + mo.t, "gravity", "滑出字模庫、經入口落到皮帶"),
                (i, "kbd", r + mo.t, s["arrive"][i], "driven", "皮帶與滑槽"),
                (i, "kbd", s["arrive"][i], s["arrive"][i] + 63 / demo.STAR_DEG_S, "driven", "星輪推入行尾")]
        e = _dist(i)
        out += [(i, "dist", e["t0"], e["pick"], "driven", "抬升"),
                (i, "dist", e["pick"], e["drop"], "driven", "螺桿輸送"),
                (i, "dist", e["drop"], e["land"], "gravity", "失去齒的支撐，落入槽道")]
    return out


# ── 導槽外形（給機構模組做導板用） ───────────────────────────────
def _ears(t=0.0):
    """字模側面外形的取樣點（局部 y, z）。"""
    E, B, H = P.MAT_EARS / 2 + t, P.MAT_BODY / 2 + t, P.MAT_H
    r = [(E, 0), (E, .06), (E, P.MAT_LEAR), (B, P.MAT_LEAR + .001)] + [(B, z) for z in np.linspace(.2, .98, 9)] + \
        [(E, H - P.MAT_UEAR), (E, H - .13), (E, H)]
    return np.array(r + [(-y, z) for y, z in r[::-1]])


def lane_walls(lane, poses, s0, s1, n=60):
    """沿導槽中心線量字模掃過的範圍。回傳 (左側點列, 右側點列)（行進方向的左、右），未加間隙。

    poses 為 (參考點, R) 清單；平面為 (Y, Z)。
    """
    pts = []
    loc = _ears()
    for p, R in poses:
        w = np.array([[0, y, z] for y, z in loc]) @ R.T + p
        w = w[:, 1:]
        q = np.vstack([w + (np.roll(w, -1, 0) - w) * k / 6 for k in range(6)])
        pts.append(q)
    pts = np.vstack(pts)
    L, Rr = [], []
    for s in np.linspace(s0, s1, n):
        c, u = lane.at(s)
        nrm = np.array([-u[1], u[0]])
        d = pts - c
        ok = np.abs(d @ u) < (s1 - s0) / n
        if not ok.any():
            continue
        h = d[ok] @ nrm
        h = h[np.abs(h) < 1.2]
        if len(h):
            L.append(c + nrm * h.max())
            Rr.append(c + nrm * h.min())
    return np.array(L), np.array(Rr)


def entrance_walls(ch=None, clear=0.012):
    """組字入口的導板內面（Y, Z）：(下方／後方底板側, 上方／前方蓋板側)，已含間隙。"""
    ch = P.DEMO_CHANNELS[0] if ch is None else ch
    mo = _fall(ch)[0]
    ps = [_ent_pose(ch, s) for s in np.linspace(mo.k[0][1] + 0.3, mo.x, 160)]
    a, b = ENT_S0 + 0.25, mo.x + 0.4
    left, right = lane_walls(ENT, ps, a, b)
    return _outset(left, right, clear)


def channel_walls(ch=None, clear=0.012):
    """槽道入口的導板內面（Y, Z）：(後側, 前側)，由失去支撐到字模庫上端。"""
    i = ORDER[0] if ch is None else P.DEMO_CHANNELS.index(ch)
    e = _dist(i)
    ps = []
    for t in np.linspace(e["drop"], e["land"], 200):
        q = dist_pose(i, t)
        R = g.rotm("z", q[5]) @ g.rotm("y", q[4]) @ g.rotm("x", q[3])
        ps.append((np.array(q[:3]), R))
    s1 = IN.s[-1] - (P.MAG_L - 12.0)
    left, right = lane_walls(IN, ps, 0.6, s1 - 0.05)
    return _outset(left, right, clear)


def _outset(left, right, clear):
    m = min(len(left), len(right))
    left, right = left[:m], right[:m]
    d = left - right
    d /= np.linalg.norm(d, axis=1, keepdims=True)
    return left + d * clear, right - d * clear


# ── 自我檢查 ─────────────────────────────────────────────────────
def jumps(tol=0.002, dt=1 / 240):
    """找位置瞬跳：相鄰取樣間的位移，二分到極短時間後仍大於 tol 吋者。回傳 [(序號, 主控, 時刻, 吋)]。"""
    from . import demo
    s = demo.schedule()
    w = np.array([1, 1, 1, .7 * D, .7 * D, .7 * D])             # 轉角換算成離參考點 .7 吋處的位移
    out = []
    for i in range(len(P.DEMO_CHANNELS)):
        runs = [("kbd", kbd_pose, np.arange(0, s["kbd_end"] + dt, dt)), ("cam", cam_pose, np.arange(0, 360.01, .25))]
        if i in ORDER:
            runs.append(("dist", dist_pose, np.arange(0, dist_end() + dt, dt)))
        for m, fn, ts in runs:
            def at(t):
                return np.array(fn(i, float(t))) * w
            q = [at(t) for t in ts]
            for a, b, pa, pb in zip(ts, ts[1:], q, q[1:]):
                d = np.linalg.norm(pb - pa)
                n = 0
                while d > tol and n < 24:
                    c = (a + b) / 2
                    pc = at(c)
                    d1, d2 = np.linalg.norm(pc - pa), np.linalg.norm(pb - pc)
                    if max(d1, d2) < .75 * d and n > 2:         # 隨時間縮短而縮小：連續
                        break
                    a, b, pa, pb, d = (a, c, pa, pc, d1) if d1 > d2 else (c, b, pc, pb, d2)
                    n += 1
                if d > tol and n >= 20:
                    out.append((i, m, round(float(a), 5), round(float(d), 4)))
    return out


def report():
    from . import demo
    s = demo.schedule()
    out = [demo.report()]
    out.append("皮帶速度 %.1f 吋／秒；切點 (%.3f, %.3f)；滑槽直段 %.3f、弧半徑 %.3f" % (BELT_V, *BELT_TAN, CHUTE_L, CHUTE_R))
    for i, ch in enumerate(P.DEMO_CHANNELS):
        if ch is None:
            continue
        mo, (p, R), v = _fall(ch)
        _, m, t0, t1 = _ride(ch)
        e = _dist(i)
        out.append("%s ch%d 落 %.3fs v=%.0f 傾 %.2f° 落點 (%.2f, %.2f, %.2f)；到站 %.3fs v=%.0f；分類 抬 %.2f 走 %.3f 落 %.3f 到 %.3f" % (
            P.DEMO_TEXT[i], ch, mo.t, v, math.atan2(R[2, 1], R[2, 2]) / D, *p, t1, m.v, e["t0"], e["pick"], e["drop"], e["land"]))
    # 段與段的端點
    worst = 0.0
    for i, ch in enumerate(P.DEMO_CHANNELS):
        a = np.array(kbd_pose(i, s["kbd_end"])) - np.array(cam_pose(i, 0.0))
        worst = max(worst, np.abs(a).max())
        if ch is not None:
            b = np.array(cam_pose(i, 360.0)) - np.array(dist_pose(i, 0.0))
            p, R = mag_pose(ch, P.MAG_PER_CH - 1)
            q = np.array(dist_pose(i, 1e3)) - np.array(pose_of(p, R))
            worst = max(worst, np.abs(b).max(), np.abs(q).max())
        else:
            q = np.array(cam_pose(i, 360.0)) - np.array(_sb_pose(*sb_slot(P.BAND_N - 1), SB_TILT))
            worst = max(worst, np.abs(q).max())
            f = s["keys"][i] + SB_FREE + SB_FALL
            out.append("間隔楔：放開 %.3fs、坐到軌上 %.3fs、推到行尾 %.3fs；星輪打滑 %.2f°；齊行上升 %.4f（第一次）%.4f（鑄造），應為 %.4f" % (
                s["keys"][i] + SB_FREE, f, s["arrive"][i] + 63 / demo.STAR_DEG_S, star_slip(f + .001), rise(66.0), rise(150.0), P.BAND_H))
            out.append(SF.report(SB_Z0 + SB_LIFT))
            out.append("釋放機構到最低點：立桿升起 %.3f 吋、按鍵桿 %.2f°、pawl 桿 %.2f°" % sb_levers(s["keys"][i] + SB_LOW)[::-1])
    out.append("段落端點最大差 %.2e" % worst)
    j = jumps()
    out.append("位置瞬跳 %d 處 %s" % (len(j), [(P.DEMO_TEXT[a], *b) for a, *b in j][:12]))
    late = [P.DEMO_TEXT[i] for i in ORDER if queue_x(i, _dist(i)["t0"] + LIFT_T[0]) < P.X_SHOULDER - 1e-9]
    out.append("抬升開始時尚未到軌肩的字模 %s" % (late or "無"))
    return "\n".join(out)


if __name__ == "__main__":
    print(report())
