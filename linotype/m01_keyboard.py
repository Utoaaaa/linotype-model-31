"""01 鍵盤：90 鍵、立桿、trigger、凸輪架與凸輪、橡膠滾筒、短長鍵桿、間隔楔鍵。

動作鏈（LMP Figs. 2-3…5-3）：鍵 → 鍵桿 → 立桿上升 1/8 → trigger 擺開 → 凸輪架落下、凸輪碰到滾筒
→ 凸輪摩擦滾動一圈，抬起凸輪架 → 短鍵桿 → 長鍵桿 → 操作桿（m02）。

前、後兩排凸輪對鍵桿束中心面 YR 對稱。凸輪計算一律用「前排座標」(a, w)：a＝Y−YR、w＝Z−滾筒軸心；
後排把 a 反號。偶數鍵用後排、奇數鍵用前排。
"""
import functools
import math

import numpy as np

from . import demo, geom as g, kin as K, m02_magazine as M2, m11_frame as _FR, matrix, params as P, path as W

YR = M2.YR
X0, PX = 11.71, .164        # 鍵 0 的 X、相鄰立桿間距（鍵距＝6 個間距＝.984；照片實測左上鍵 11.71、右上鍵 25.49）
ZR = {0: P.KB_ROLL_REAR[1], 1: P.KB_ROLL_FRONT[1]}
SGN = {0: -1, 1: 1}         # 前排 +1、後排 −1
Z1 = ZR[1]                  # 鍵盤各高度的基準：前滾筒軸
SB_X = X0 + PX * 89 + .118  # 間隔楔立桿、凸輪的 X：後排最右端（約定表 33）；前唇和第 89 號鍵的前唇同在 YR 平面，要錯開 .11 以上
SB_ROD_Y = -14.80           # 直立連桿的 Y：緊貼在橫桿右臂（後面 Y −14.885）之後
SB_HOOK = (W.SB_ROD_X + .17, 42.48)    # 橫桿右端鉤的上緣，立桿的橫銷壓在這裡（m03 keylever）

ROLL_A = P.KB_ROLL_FRONT[0] - YR        # −1.575
ROLL_R = P.KB_ROLL_D / 2
PIV = np.array([-2.90, 1.06])           # 凸輪架鉸桿
BLK = (.93, 1.18)                       # 凸輪架前唇底、頂（正常位置，w）
CROWN = .25
LIP_GAP = .020              # 正常位置：前唇頂到短鍵桿底
FALL = .050                 # trigger 放開後前唇落下的距離
SB_GAP, SB_FALL = .010, .025        # 間隔楔：同上兩個量（凸輪落到滾筒後 .015 s 就要開始抬桿，行程要短）
OVER = .008                 # 凸輪轉完前，前唇高過 trigger 的量
TRG = np.array([-.36, .48])             # trigger 鉸鏈
TRG_ARM = .26
BAR_UP = .125               # 立桿行程 A（LMP p.49）
PHI_C = 338.0               # 凸輪缺口的角在這個轉角離開滾筒
TURN = demo.CAM_TURN
V = ROLL_R * abs(P.RPM["kb_roll"]) * math.pi / 30       # 滾筒表面速度


def bank(n):
    return 0 if n == "space" else n % 2


def key_x(n):
    return SB_X if n == "space" else X0 + PX * n


def row_col(n):
    """鍵號 → (列 0–5 由上到下, 行 0–14)。"""
    return n % 6, n // 6


def rot2(v, a):
    c, s = math.cos(a), math.sin(a)
    return np.array([c * v[0] - s * v[1], s * v[0] + c * v[1]])


# ── 前唇高度 ↔ 凸輪架轉角 ───────────────────────────────────────
_E = np.array([0.0, BLK[1] - CROWN]) - PIV          # 唇頂圓弧中心
_LE, _AE = float(np.hypot(*_E)), math.atan2(_E[1], _E[0])


def psi_of(h):
    """前唇頂離正常位置 h 吋時的凸輪架轉角（弧度；前唇上升為正）。"""
    return math.asin((_E[1] + h) / _LE) - _AE


def h_of(psi):
    return _LE * math.sin(_AE + psi) - _E[1]


def _pchip(xs, ys, slopes):
    """分段三次曲線（節點斜率指定）。"""
    xs, ys, m = (np.array(v, float) for v in (xs, ys, slopes))

    def f(t):
        if t <= xs[0]:
            return float(ys[0])
        if t >= xs[-1]:
            return float(ys[-1])
        i = int(np.searchsorted(xs, t, "right") - 1)
        d = xs[i + 1] - xs[i]
        u = (t - xs[i]) / d
        return float((2 * u ** 3 - 3 * u ** 2 + 1) * ys[i] + (u ** 3 - 2 * u ** 2 + u) * d * m[i]
                     + (-2 * u ** 3 + 3 * u ** 2) * ys[i + 1] + (u ** 3 - u ** 2) * d * m[i + 1])
    return f


def _law(kind):
    """前唇高度的設計曲線 h(按鍵後秒數)。"""
    if kind == "key":
        L = M2.lift_for
        a, b = LIP_GAP + L(.010), LIP_GAP + L(-.010)    # 後 pawl 先退到槽底下，前 pawl 隨後才升起
        s = (b - a) / .012
        top = LIP_GAP + M2.LIFT
        return demo.KEY_DROP, _pchip([.030, .097, .194, .215, .227, .249], [-FALL, top, top, a, b, OVER], [0, 0, 0, s * 1.4, s * 1.4, 0])
    # 間隔楔：立桿升起量由 path.sb_levers 反求（SB_T0–SB_LOW 升起讓 pawl 落下，SB_UP0–SB_FREE 回到底把間隔楔放開）
    k0 = demo.schedule()["keys"][W.I_SB]

    def f(t):
        if t < W.SB_T0:
            u = max(0.0, (t - SB_LAND) / (W.SB_T0 - SB_LAND))
            return -SB_FALL + (SB_GAP + SB_FALL) * K.cyc(u)
        if t < W.SB_FREE:
            return SB_GAP + SB_RATIO * max(0.0, W.sb_levers(k0 + t)[2])
        return OVER + (SB_GAP - OVER) * (1 - K.cyc(min((t - W.SB_FREE) / .025, 1)))
    return SB_LAND, f


def _fallen(kind):
    return SB_FALL if kind == "space" else FALL


SB_LAND = demo.KEY_DROP     # 間隔楔凸輪落到滾筒的時刻：和字模鍵相同
SB_RATIO = (SB_HOOK[0] - W.SB_KEY_HINGE[0]) / (W.SB_ROD_X - W.SB_KEY_HINGE[0])       # 橫銷離鉸軸比名義的立桿 X 遠一點
SB_STROKE = SB_RATIO * W.sb_levers(demo.schedule()["keys"][W.I_SB] + (W.SB_LOW + W.SB_UP0) / 2)[2]      # 立桿行程


class CamSolution:
    """由前唇的設計曲線反求凸輪輪廓，再由輪廓與滾筒的接觸正算動作。"""

    def __init__(self, kind):
        self.fall = _fallen(kind)
        self.turn = demo.SB_TURN if kind == "space" else TURN       # 間隔楔凸輪較大，一圈慢
        self.t0, self.law = _law(kind)
        self.R0 = np.array([ROLL_A, 0.0])
        n = 677
        self.ph = np.linspace(0, math.radians(PHI_C), n)
        tm = self.t0 + self.ph / (2 * math.pi) * self.turn
        base = .52
        for it in range(60):
            self._geom(base, tm)
            c = self.con
            arc = np.concatenate([[0], np.cumsum(np.linalg.norm(np.diff(c, axis=0), axis=1))]) / V
            w = (self.ph[-1] - self.ph[-9]) / (arc[-1] - arc[-9])
            total = arc[-1] + (2 * math.pi - self.ph[-1]) / w
            if abs(total - self.turn) < 1e-7:
                break
            base += (self.turn - total) * V / (2 * math.pi) * .8
            if it < 5 or (kind == "space" and it < 14):      # 轉角 → 時間的平滑近似；設計曲線只差不到 1 ms，實際動作由輪廓弧長正算
                q = np.polynomial.Polynomial.fit(self.ph, arc, 5 if kind == "key" else 14)       # 間隔楔要和 path 的曲線對上，用較高次
                tm = self.t0 + q(self.ph)
                tm += self.t0 - tm[0]
        self.base, self.tm, self.err = base, self.t0 + arc, float(np.abs(self.t0 + arc - tm).max())
        self.t_end = self.t0 + self.turn
        self.poly = self._outline()

    def _geom(self, base, tm):
        """base：前唇落到最低時凸輪中心到滾筒表面的距離。"""
        self.C0 = PIV + rot2(np.array([ROLL_A, ROLL_R + base]) - PIV, -psi_of(-self.fall))
        psi = np.array([psi_of(self.law(t)) for t in tm])
        v = np.array([rot2(self.R0 - PIV - rot2(self.C0 - PIV, q), p) for q, p in zip(psi, self.ph)])
        d = np.gradient(v, self.ph, axis=0)
        d /= np.linalg.norm(d, axis=1, keepdims=True)
        nrm = np.stack([-d[:, 1], d[:, 0]], 1)
        nrm *= np.sign(np.sum(nrm * -v, 1, keepdims=True))
        self.psi, self.con = psi, v + nrm * ROLL_R

    def _outline(self):
        """凸輪外形（凸輪座標、正常位置轉角 0）：接觸曲線加上缺口的直邊。"""
        idx = np.unique(np.round(np.linspace(0, len(self.con) - 1, 74)).astype(int))
        return [tuple(q) for q in self.con[idx]]

    def _gap(self, psi, phi):
        """滾筒表面到凸輪外形的最短距離（負＝互穿）。"""
        r = rot2(self.R0 - PIV - rot2(self.C0 - PIV, psi), phi)
        p = np.array(self.poly)
        q = np.roll(p, -1, 0)
        e = q - p
        u = np.clip(np.sum((r - p) * e, 1) / np.sum(e * e, 1), 0, 1)
        return float(np.linalg.norm(p + e * u[:, None] - r, axis=1).min() - ROLL_R)

    @functools.lru_cache(200000)
    def __call__(self, t):
        """按鍵後 t 秒：(凸輪轉角 φ 度, 前唇高度 h)。"""
        if t <= self.t0:
            f = self.t0 - math.sqrt(2 * self.fall / W.G)
            return 0.0, -min(self.fall, W.G * max(0.0, t - f) ** 2 / 2)
        if t >= self.t_end:
            return 360.0, 0.0
        if t <= self.tm[-1]:
            phi = float(np.interp(t, self.tm, self.ph))
            return math.degrees(phi), h_of(float(np.interp(phi, self.ph, self.psi)))
        u = (t - self.tm[-1]) / (self.t_end - self.tm[-1])
        phi = self.ph[-1] + (2 * math.pi - self.ph[-1]) * u
        lo, hi = 0.0, psi_of(OVER) * 1.5
        if self._gap(lo, phi) >= 0:
            return math.degrees(phi), 0.0
        for _ in range(40):
            m = (lo + hi) / 2
            lo, hi = (lo, m) if self._gap(m, phi) >= 0 else (m, hi)
        return math.degrees(phi), h_of(hi)


@functools.lru_cache(None)
def cam(kind="key"):
    return CamSolution(kind)


def bar_up(t, sb=False):
    """立桿上升量：手指按下、停住、放開後靠自重落回。"""
    t1 = (SB_LAND if sb else demo.KEY_DROP) - math.sqrt(2 * (SB_FALL if sb else FALL) / W.G)
    if t <= 0:
        return 0.0
    if t < t1:
        return BAR_UP * K.cyc(t / t1)
    if t < .10:
        return BAR_UP
    return BAR_UP * (1 - K.cyc(min((t - .10) / .04, 1.0)))


# ── 位置 ─────────────────────────────────────────────────────────
ROW = (.988, .50)           # 列距：往前、往下
TAIL_A = -.13               # 鍵桿尾端圓頭中心（a）
BALL_A = TRG[0] + TRG_ARM   # trigger 球端（a）


def key_y(r):
    return YR - 7.30 - ROW[0] * r            # 照片實測：上排 Y −20.8…−21.0、下排 −25.74…−25.94


def key_z(r):
    return Z1 - 1.51 - ROW[1] * r            # 鍵帽頂 27.26 → 24.76


def lev_z(r):
    return key_z(r) - .50


def ful_y(r):
    return (key_y(r) + YR + TAIL_A) / 2


def yz(b, a, w):
    """前排座標 (a, w) → 世界 (Y, Z)。b＝1 前排、0 後排。"""
    return YR + SGN[b] * a, ZR[b] + w


def press(n, u, e_turn=0):
    """鍵 n（0–89 或 "space"）按下後 u 秒，整條動作鏈的通道值：{物件: {通道: 值}}。

    e_turn：鍵 0（e）輪到 0 或 1 號槽（擒縱桿 0 沿支桿橫移一格）。
    """
    sb = n == "space"
    c = cam("space" if sb else "key")
    phi, h = c(round(float(u), 9))
    b = bar_up(u, sb)
    s = SGN[bank(n)]
    psi = math.degrees(psi_of(h))
    trg = math.degrees(math.asin(b / TRG_ARM))
    lift = max(0.0, h - (SB_GAP if sb else LIP_GAP))
    if sb:
        return {"KB_SpacebandKeyRod": {"rx": math.degrees(math.asin(b / SBK_ARM))}, "KB_SpacebandKeyBar": {"z": b},
                "KB_SpacebandTrigger": {"rx": s * trg}, "KB_SpacebandYoke": {"rx": s * psi},
                "KB_SpacebandCam": {"rx": -s * (phi + psi)}, "KB_SpacebandRod": {"z": lift}, "KB_SpacebandRodSpring": {"key:press": lift / SB_STROKE}}
    i = f"_{n + 1:03d}"
    r = row_col(n)[0]
    arm = YR + TAIL_A - ful_y(r)
    out = {"KB_KeyLever" + i: {"rx": math.degrees(math.asin(b / arm))}, "KB_KeyBar" + i: {"z": b}, "KB_Trigger" + i: {"rx": s * trg},
           "KB_CamYoke" + i: {"rx": s * psi}, "KB_Cam" + i: {"rx": -s * (phi + psi)},
           "KB_ShortKeyrod" + i: {"z": lift}, "KB_LongKeyrod" + i: {"z": lift}}
    out.update(M2.values(n, lift, e_turn))
    return out


# ── 網格 ─────────────────────────────────────────────────────────
CAM_T = .10


@functools.lru_cache(None)
def cam_mesh(kind="key"):
    """凸輪：原點在軸心、前排方向、轉角 0。軸與停止銷做成一體。"""
    c = cam(kind)
    m = g.ex("x", c.poly, -CAM_T / 2, CAM_T / 2, [g.circle(-.20, .20, .13, 14)])
    pin = c.C0 * 0 + np.array(PIN)
    return g.union(m, g.cyl((-.1, 0, 0), (.1, 0, 0), .05, 12), g.cyl((.02, *pin), (.066, *pin), .02, 8))


PIN = (0.0, .42)            # 停止銷（凸輪座標、正常位置）


@functools.lru_cache(None)
def yoke_mesh(kind="key"):
    """凸輪架：原點在鉸桿、前排方向。前端實心唇，中間開口裝凸輪。"""
    c = cam(kind)
    p = [(-.105, -.14), (.105, -.14), (.105, 2.83), (.05, 2.85), (.05, 2.96), (-.05, 2.96), (-.05, 2.85), (-.105, 2.83)]
    e = .12 if kind == "space" else 0.0                     # 間隔楔凸輪較大
    win = g.rect(-.068, .74 - e, .068, 2.16 + e)
    m = g.extrude(p, -.10, .10, [win])
    a0, a1 = 2.50, 2.96
    top = [(a, BLK[1] - CROWN - PIV[1] + math.sqrt(CROWN ** 2 - (a - 2.90) ** 2)) for a in np.linspace(2.96, 2.80, 5)]
    lip = g.ex("x", [(a0, BLK[0] - PIV[1]), (a1, BLK[0] - PIV[1])] + top + [(2.72, .10), (a0, .10)], -.05, .05)
    pad = g.box(-.105, .105, a0, 2.82, BLK[0] - PIV[1], .0)
    cc = c.C0 - PIV
    if kind == "space":         # 前唇左側削窄，讓開第 89 號鍵的前唇與短鍵桿
        q = g.union(g.box(-.2, -.045, 2.74, 3.1, -1, 1), g.box(-.21, -.003, 2.90, 3.11, -1.1, 1.1))      # 最前端伸過 YR，要讓開對面凸輪架的全寬
        m, lip, pad = (g.cut(z, q) for z in (m, lip, pad))
    return g.cut(g.union(m, lip, pad), g.hole((-1, 0, 0), (1, 0, 0), .0955, 14), g.hole((-1, *cc), (1, *cc), .0515, 14))


@functools.lru_cache(None)
def trigger_mesh():
    r = BLK[0] - TRG[1] - .0008
    nose = [(r * math.sin(math.radians(d)), r * math.cos(math.radians(d))) for d in (-5, -2.5, 0, 2.5, 5)]
    s = [g.ex("x", g.hull([(x, y) for x, y in g.circle(0, 0, .075, 12)] + nose), -.0275, .0275),
         g.ex("x", g.hull_circles([(0, 0, .075), (TRG_ARM - .04, 0, .026)], 12), -.0275, .0275),
         g.ex("x", g.circle(TRG_ARM, 0, .038, 12), -.0275, .0275)]
    return g.cut(g.union(*s), g.hole((-1, 0, 0), (1, 0, 0), .0325, 12))


BAR_BOT, BAR_GUIDE = Z1 - 5.45, Z1 - 5.00


@functools.lru_cache(None)
def bar_mesh(r, b):
    """立桿：局部原點在 (YR, 0)。前面一個鍵桿缺口、朝自己那排凸輪的一個 trigger 缺口；後面加寬成配重，坐在下導板上。"""
    zl, zt = lev_z(r), ZR[b] + TRG[1]
    top = zt + .20
    f = [(-.16, BAR_BOT), (-.16, zl - .0395), (-.085, zl - .0395), (-.085, zl + .0395), (-.16, zl + .0395)]
    if b == 1:
        f += [(-.16, zt - .0392), (-.055, zt - .0392), (-.055, zt + .0392), (-.16, zt + .0392)]
    f += [(-.16, top)]
    k = [(.16, top)]
    # 缺口下緣開口處倒角：trigger 擺開 29° 時，臂的下緣不碰立桿
    if b == 1:
        f[-5:-4] = [(-.16, zt - .062), (-.138, zt - .0392)]
    else:
        k += [(.16, zt + .0392), (.055, zt + .0392), (.055, zt - .0392), (.138, zt - .0392), (.16, zt - .062)]
    k += [(.16, Z1 - 2.4), (.38, Z1 - 2.5), (.38, BAR_GUIDE + .0005), (.16, BAR_GUIDE + .0005), (.16, BAR_BOT)]
    return g.ex("x", f + k, -.03, .03)


@functools.lru_cache(None)
def lever_mesh(r):
    """鍵桿：原點在支桿中心。尾端圓頭在立桿缺口內，前端往上接鍵帽。"""
    y0, y1 = key_y(r) - ful_y(r), YR + TAIL_A - ful_y(r)
    p = [(y0 - .13, -.02), (y0 - .03, -.13), (y1 - .45, -.13), (y1 - .09, -.026), (y1 - .02, -.026)] + g.arc(y1, 0, .038, -135, 135, 8) + \
        [(y1 - .02, .026), (y1 - .09, .026), (y1 - .45, .13), (y0 + .30, .13), (y0 + .13, .22), (y0 + .13, .36), (y0 - .13, .36)]
    return g.ex("x", p, -.025, .025, [g.hcircle(0, 0, .0765, 14)])


@functools.lru_cache(None)
def button_mesh():
    """鍵帽：原點在鍵桿前端頂面；方形、頂面平，刻字填色。"""
    b, t = g.rrect(-.27, -.27, .27, .27, .06), g.rrect(-.24, -.24, .24, .24, .06)
    return g.loft([[(x, y, z) for x, y in p] for p, z in ((b, 0.0), (b, .06), (t, CAP_Z))])


CAP_Z = .16                 # 鍵帽頂面
# 鍵帽上的寫法（LMP ch.3 鍵盤圖）：空白與引導點用兩行小字，其餘就是該字元
CAP_TEXT = {"emsp": ("EM", "SP"), "figsp": ("EN", "SP"), "thin": ("THIN", "SP"), "enldr": ("EN", "LDR"), "emldr": ("EM", "LDR"),
            "rule": ("|",), "lq": ("‘",), "rq": ("’",), "emdash": ("—",), "oe": ("œ",), "ae": ("æ",)}


def _slim(m, tol):
    """小字的輪廓簡化：取頂面邊界，刪掉離弦不到 tol 的點，再擠出成同厚的實體（每鍵才不超過 300 點）。"""
    z1 = m.v[:, 2].max()
    top = [f for f in m.f if m.v[list(f), 2].min() > z1 - 1e-6]
    e = {(a, b) for f in top for a, b in zip(f, (*f[1:], f[0]))}
    nx = {a: b for a, b in e if (b, a) not in e}
    loops = []
    while nx:
        a, b = nx.popitem()
        lp = [a]
        while b != a:
            lp.append(b)
            b = nx.pop(b)
        p = [m.v[i, :2] for i in lp]
        while len(p) > 4:               # 每次刪掉偏離最小的一點
            d = [abs(float(np.cross(p[i] - p[i - 1], p[(i + 1) % len(p)] - p[i - 1]))) / max(float(np.linalg.norm(p[(i + 1) % len(p)] - p[i - 1])), 1e-9) for i in range(len(p))]
            i = int(np.argmin(d))
            if d[i] > tol:
                break
            p.pop(i)
        loops.append([tuple(q) for q in p])
    s = [g.area2(q) for q in loops]
    sg = np.sign(s[int(np.argmax(np.abs(s)))])          # 外框與孔的繞向相反
    hol = [q for q, a in zip(loops, s) if a * sg < 0]
    inside = lambda c, q: min(x for x, _ in q) < c[0] < max(x for x, _ in q) and min(y for _, y in q) < c[1] < max(y for _, y in q)
    return g.union(*[g.extrude(q, 0, z1, [h for h in hol if inside(h[0], q)]) for q, a in zip(loops, s) if a * sg > 0])


@functools.lru_cache(None)
def cap_mesh(name):
    """有字的鍵帽：字高出鍵面 .0015，與鍵帽聯集成一件；材質 0＝鍵帽、1＝字色。"""
    ls = CAP_TEXT.get(name, (name,))
    f = matrix.font()
    h1 = g.text_mesh("H", 1.0, 1.0, f, 1).v[:, 1].max()
    h = .20 if len(ls) == 1 else .105                       # 大寫字高
    out = []
    for i, s in enumerate(ls):
        m = g.text_mesh(s, h / h1, .0115, f, 1)
        m = m if len(ls) == 1 else _slim(m, .0045)
        w = float(np.ptp(m.v[:, 0]))
        k = min(1.0, .38 / w)                               # 太寬的（ffi、ffl、THIN）整個縮小
        v = m.v * [k, k, 1.0]
        v[:, 0] -= (v[:, 0].min() + v[:, 0].max()) / 2
        v[:, 1] += -h * k / 2 + (0 if len(ls) == 1 else (.085, -.085)[i])
        v[:, 2] += CAP_Z + .0015 - v[:, 2].max()
        q = g.Mesh(v, m.f)
        out.append(q if g.signed_volume(q) > 0 else q.flip())
    m = g.union(button_mesh(), *out)                        # 聯集不保留材質編號，之後依高度指定
    return g.Mesh(m.v, m.f, [int(m.v[list(p), 2].max() > CAP_Z + .0008) for p in m.f])


ROD_J = Z1 + 3.80           # 短、長鍵桿接頭
ROD_HOOK = Z1 + 3.15
ROD_T = .03


@functools.lru_cache(None)
def short_mesh(b):
    z0 = ZR[b] + BLK[1] + LIP_GAP
    return g.ex("x", [(-.075, z0), (.075, z0), (.075, ROD_HOOK), (.20, ROD_HOOK), (.20, ROD_HOOK + .14), (.075, ROD_HOOK + .25),
                      (.075, ROD_J), (-.075, ROD_J)], -ROD_T, ROD_T)


ROD_BEND = (ROD_J + 1.95, float(M2.F62[1]) - 2.0)


@functools.lru_cache(None)
def long_mesh(n):
    """長鍵桿：下段對準短鍵桿、上段對準槽道，中段傾斜；上端的鉤夾住操作桿後端圓頭。原點在下端。"""
    dx = M2.lever_x(P.KEY_CHANNEL[n]) - key_x(n)
    k = M2.F62 + M2.rot2(M2._KM - M2.F62, M2._rest()[0])
    ky, kz = k[0] - YR, k[1] - ROD_J
    r = M2.KNOB_R + .0008
    a = .065
    z1, z2 = ROD_BEND[0] - ROD_J, ROD_BEND[1] - ROD_J
    rings = []
    for z, x in ((.0008, 0), (z1, 0), (z2, dx), (kz - r - .10, dx)):
        rings.append([(x - ROD_T, -a, z), (x + ROD_T, -a, z), (x + ROD_T, a, z), (x - ROD_T, a, z)])
    m = g.loft(rings)
    head = g.ex("x", [(-a, kz - r - .25), (a, kz - r - .25), (ky + .20, kz - r), (ky + .20, kz + r + .10), (ky - .03, kz + r + .10),
                      (ky - .03, kz + r + .004), (ky + .10, kz + r + .004), (ky + .10, kz - r), (-a, kz - r)], dx - ROD_T, dx + ROD_T)
    return g.union(m, head)


GROUP_MAT = (["KeyBlack", "InkWhite"], ["KeyBlue", "InkWhite"], ["KeyWhite", "InkBlack"])        # 鍵帽色、字色


def _keys(A):
    for n in range(90):
        r, c = row_col(n)
        b, x = bank(n), key_x(n)
        flip = (lambda m: m) if b else (lambda m: m.mirror("y"))
        add = lambda part, mesh, at, **kw: A.add(part, mesh, at, local=True, bevel=0, idx=n + 1, **kw)
        lv = add("KB_KeyLever", lever_mesh(r), (x, ful_y(r), lev_z(r)), parent=f"KB_FulcrumRod_{r + 1:03d}")
        name = P.CHANNELS[P.KEY_CHANNEL[n]][0]
        add("KB_KeyButton", cap_mesh(name), (x, key_y(r), lev_z(r) + .36), parent=lv.name, mat=GROUP_MAT[c // 5], legend=name)
        add("KB_KeyBar", bar_mesh(r, b), (x, YR, 0))
        t = yz(b, *TRG)
        add("KB_Trigger", _fl(trigger_mesh, b), (x, *t), parent=f"KB_TriggerRod_{2 - b:03d}")
        yk = add("KB_CamYoke", _fl(yoke_mesh, b, "key"), (x, *yz(b, *PIV)), parent=f"KB_YokeRod_{2 - b:03d}")
        add("KB_Cam", _fl(cam_mesh, b, "key"), (x, *yz(b, *cam().C0)), parent=yk.name)
        sh = add("KB_ShortKeyrod", short_mesh(b), (x, YR, 0))
        add("KB_LongKeyrod", long_mesh(n), (x, YR, ROD_J))
        del flip, sh


@functools.lru_cache(None)
def _fl(fn, b, *a):
    """後排用前排網格的鏡像（同形狀共用一個 Mesh）。"""
    m = fn(*a)
    return m if b else m.mirror("y")


# ── 本體、側板、導板、凸輪架框 ─────────────────────────────────────────
XL, XR = (9.75, 10.25), (X0 + 15.09, X0 + 15.44)        # 側板 X 9.75–10.25、26.80–27.15（約定：不進入 X < 9.7）
EL, ER = (X0 - 1.10, X0 - .75), (X0 + 14.83, X0 + 15.05)        # 凸輪架框端板
XI = (XL[1] + .0015, XR[0] - .0015)                             # 兩側板之間的橫向件
KB_Y = (YR - 13.13, YR + 3.45)          # 鍵盤前緣 −26.65（前方橫桿 Y −26.9…−27.3 之後）、後緣
FLOOR = Z1 - 7.30                       # 本體底
WALL = Z1 - 4.85                        # 本體側壁頂 23.9（側板坐在上面）
KG_LO = ROD_HOOK - .0005                # 短鍵桿下導板頂面：鉤坐在這裡
KG_UP = float(M2.F62[1]) - 1.0          # 長鍵桿上導板頂面
GUP = Z1 - .58                          # 立桿上導板頂面
LOCK_Z = WALL + .12                     # 鎖板底面
SBK_ARM, SBK_Z = 2.5, Z1 - 5.80         # 間隔楔鍵鉸桿到立桿的臂長、鉸桿高
SBK_Y = YR + TAIL_A - SBK_ARM
SBK_L = 16.25                           # 鉸桿長 A（C51-1 H-2609）
SBK_X = X0 - .76                        # 間隔楔鍵的 X
SBK_X0 = SB_X + .10 - SBK_L             # 鉸桿左端：右端伸過立桿的臂 .10
KXM = (XL[0] + XR[1]) / 2               # 鍵盤寬度中心（各橫向件的原點）


def pl_z(y):
    """鍵盤面板中心面高度。"""
    return lev_z(0) + .055 + ROW[1] / ROW[0] * (y - key_y(0))


def _slots_y(xs, y0, y1, w, z0, z1):
    return [g.box(x - w, x + w, y0, y1, z0, z1) for x in xs]


def _body(A):
    y0, y1 = KB_Y
    xs = [key_x(n) for n in range(90)]
    bars = [SB_X] + xs
    zg = BAR_GUIDE
    # 本體：底板、前壁、側壁；內側的承座托住立桿下導板與鎖板
    s = [g.box(XL[0], XR[1], y0, y1, FLOOR, FLOOR + .40), g.box(XL[0], XR[1], y0, y0 + .5, FLOOR, pl_z(y0 + .5) + .06),
         *[g.box(*q, y0, y0 + .5, FLOOR, Z1 - 3.45) for q in ((XL[0], XL[0] + .75), (XR[1] - .75, XR[1]))],      # 兩端：升降架手柄軸的座
         g.box(XL[0], XL[1], y0, y1, FLOOR, WALL), g.box(XR[0], XR[1], y0, y1, FLOOR, WALL), g.box(XL[0], XR[1], y1 - .4, y1, FLOOR, WALL)]
    s += [g.box(SB_X - .55, SB_X - .06, SBK_Y - .32, SBK_Y + .32, FLOOR + .2, SBK_Z + .28), g.box(XL[1] - .05, XL[1] + .42, SBK_Y - .32, SBK_Y + .32, FLOOR + .2, SBK_Z + .28)]     # 間隔楔鍵鉸桿的右、左軸承座
    for a, b in ((XL[1] - .05, XL[1] + .65), (XR[0] - .32, XR[0] + .05)):
        s += [g.box(a, b, YR - .60, YR + .75, zg - .75, zg - .1505), g.box(a, b, YR - 1.25, YR - .65, zg - .75, WALL),
              g.box(max(a, XL[1] + .0015), min(b, XR[0] - .0015), YR - 1.25, YR - .65, WALL - .2, LOCK_Z - .0005)]
    # 後下緣讓開底座右臂（前面 Y −11.0、頂面 ARM_TOP），本體後端跨坐在右臂頂面上
    arm = g.box(XL[0] - 1, XR[1] + 1, _FR.ARM_Y[0] - .02, y1 + 1, FLOOR - 1, P.ARM_TOP + .0015)
    s.append(g.box(XL[0] + .01, XR[1] - .01, _FR.ARM_Y[0] - .42, y1 - .01, FLOOR + .01, P.ARM_TOP + .35))
    body = A.add("KB_Body", g.cut(g.union(*s), arm),((XL[0] + XR[1]) / 2, (y0 + y1) / 2, FLOOR), bevel=0)
    # 側板
    yt = P.FACE_Y[0] + .05
    top = KG_LO - .1205
    ztop = P.Z_TRF - 15.27 - .0015      # 面板架下緣 31.2
    prof = [(y0 + .502, WALL + .001), (y0 + .502, pl_z(y0 + .5) + .30), (key_y(0) + .75, pl_z(key_y(0) + .75) + .30), (yt - .35, top - .8), (yt, ztop), (yt + .60, ztop),
            (P.FACE_Y[1] + .01, ztop), (P.FACE_Y[1] + .02, top), (y1 - .35, top), (y1, top - .4), (y1, WALL + .001)]
    holes = [g.hcircle(ful_y(r), lev_z(r), .0757, 16) for r in range(6)] + [g.hcircle(*q, .5005, 32) for q in (P.KB_ROLL_FRONT, P.KB_ROLL_REAR)]
    for part, (a, b), d in (("KB_SidePlateL", XL, 1), ("KB_SidePlateR", XR, -1)):
        xi = b if d > 0 else a
        q = sorted((xi, xi + d * .35))
        fl = g.box(*sorted((xi - d * .02, q[1] if d > 0 else q[0])), y0 + 1.2, YR - 2.4, WALL + .001, WALL + .20)
        fl2 = g.box(*sorted((xi + d * .0015, xi + d * .35)), y0 + 1.2, YR - 2.4, WALL - .55, WALL + .20)
        up = g.box(*sorted((xi - d * .02, xi + d * (.65 if d > 0 else .33))), YR - .55, YR + .55, GUP - .50, GUP - .1205)
        m = g.cut(g.ex("x", prof, a, b), *[g.ex("x", h, a - 1, b + 1) for h in holes])
        sp = A.add(part, g.union(m, fl, fl2, up), ((a + b) / 2, YR - 5, WALL), parent=body.name, bevel=0)
        for y in np.linspace(y0 + 1.6, YR - 2.8, 4):
            A.screw("KB_Screw", .19, .60, (xi + d * .35, y, WALL - .28), (-d, 0, 0), through=[sp.name], into=body.name, parent=sp.name)
    # 滾筒軸承
    for i, c in enumerate((P.KB_ROLL_FRONT, P.KB_ROLL_REAR)):
        for j, ((a, b), p) in enumerate((((XL[0] + .05, XL[1] + .15), "KB_SidePlateL"), ((XR[0] - .02, XR[1] + .10), "KB_SidePlateR"))):
            br = A.add("KB_RollBearing", g.cyl((a, *c), (b, *c), .50, 32, bore=.3135), ((a + b) / 2, *c), parent=p, bevel=0, idx=2 * i + j + 1)
            A.oil(br, (b - (.075 if j == 0 else .05), c[0], c[1] + .50), (0, 0, 1), d=.07, depth=.25)        # 露在側板外的一圈上緣
    # 立桿下、上導板與鎖板
    lo = g.boolean(g.box(*XI, YR - .60, YR + .75, zg - .15, zg), _slots_y(bars, YR - .1615, YR + .1615, .0312, zg - 1, zg + 1))
    lo = A.add("KB_KeyBarGuideLower", lo, (18.9, YR, zg), bevel=0)
    up = g.boolean(g.box(*XI, YR - .55, YR + .55, GUP - .12, GUP), _slots_y(bars, YR - .1615, YR + .1615, .0312, GUP - 1, GUP + 1))
    up = A.add("KB_KeyBarGuideUpper", up, (18.9, YR, GUP), bevel=0)
    lk = A.add("KB_LockingPlate", g.box(*XI, YR - 1.25, YR - .30, LOCK_Z, LOCK_Z + .05), (KXM, YR - .8, LOCK_Z), bevel=0)
    for x in (XL[1] + .32, XR[0] - .20):
        for y in (-.42, .36, .60):
            A.screw("KB_Screw", .125, .45, (x, YR + y, zg), (0, 0, -1), through=[lo.name], into=body.name, parent=lo.name, hd=.20)
        for y in (-.40, 0, .40):
            A.screw("KB_Screw", .125, .40, (x, YR + y, GUP), (0, 0, -1), through=[up.name], into="KB_SidePlateL" if x < 18 else "KB_SidePlateR", parent=up.name, hd=.20)
        A.screw("KB_Screw", .125, .40, (x, YR - 1.05, LOCK_Z + .05), (0, 0, -1), through=[lk.name], into=body.name, parent=lk.name, hd=.20)
    # 支柱：撐在底板與下導板之間
    for x in (XL[1] + .95, XR[0] - .90):
        A.add("KB_Post", g.cyl((x, YR + .50, FLOOR + .4005), (x, YR + .50, zg - .1505), .29, 24), (x, YR + .50, FLOOR + .4), bevel=0)
    # 面板：每鍵一長槽
    ya, yb = y0 + .502, key_y(0) + .75
    t = .026
    m = g.ex("x", [(ya, pl_z(ya) - t), (yb, pl_z(yb) - t), (yb, pl_z(yb) + t), (ya, pl_z(ya) + t)], *XI)
    cut = [g.box(key_x(n) - .045, key_x(n) + .045, key_y(row_col(n)[0]) - .19, key_y(row_col(n)[0]) + .38, Z1 - 5, Z1 + 3) for n in range(90)]
    cut.append(g.box(SBK_X - .09, SBK_X + .09, SBK_Y - 6.4, SBK_Y - 5.5, Z1 - 5, Z1 + 3))
    A.add("KB_TopPlate", g.boolean(m, cut), (18.9, (ya + yb) / 2, pl_z((ya + yb) / 2)), bevel=0)
    # 前、後凸輪架框：兩端板＋後橫條＋上橫條；停止片鎖在上橫條下面
    for i, b in enumerate((1, 0)):
        f = lambda pts: [yz(b, *q) for q in pts]
        ends = g.hull_circles([(*PIV, .28), (*TRG, .12), (ROLL_A, 0, .45), (ROLL_A - .05, 2.02, .20)], 24)
        hs = [f(g.hcircle(*PIV, .0943, 16)), f(g.hcircle(*TRG, .0318, 12)), f(g.hcircle(ROLL_A, 0, .33, 28))]
        bx = lambda x0, x1, a0, a1, w0, w1: g.box(x0, x1, *sorted((yz(b, a0, 0)[0], yz(b, a1, 0)[0])), ZR[b] + w0, ZR[b] + w1)
        s = [bx(*XI, PIV[0] - .40, PIV[0] - .16, .80, 1.30), bx(EL[0] + .01, ER[1] - .01, ROLL_A - .22, ROLL_A + .10, STRIP[1] + .0005, STRIP[1] + .18)]
        s += [g.ex("x", g.ccw(f(ends)), a, c, [g.ccw(h) for h in hs]) for a, c in (EL, ER)]
        s += [bx(*q, PIV[0] - .30, PIV[0] - .10, .85, 1.25) for q in (EL, ER)]
        fr = A.add("KB_YokeFrame", g.union(*s), (18.9, *yz(b, *PIV)), bevel=0, mat="CastIronPaint", idx=i + 1)
        mid = (key_x(44) + key_x(45)) / 2 + .02
        for j, (a, c) in enumerate(((EL[1] + .0015, mid - .02), (mid + .02, ER[0] - .0015))):
            st = [bx(a, c, ROLL_A - .20, ROLL_A + .08, *STRIP)]
            sbs = not b and a < SB_X < c
            if sbs:     # 間隔楔凸輪較大：停止片在它上面挖淺
                st[0] = g.cut(st[0], bx(SB_X - .085, SB_X + .10, ROLL_A - 1, ROLL_A + 1, STRIP[0] - 1, STRIP[1] - .03),
                              bx(SB_X - .085, SB_X + .055, ROLL_A + .02, ROLL_A + 1, STRIP[0] - 1, STRIP[1] + 1))
            for n in ["space"] * sbs + [n for n in range(90) if n % 2 == b]:
                x = key_x(n)
                if a < x < c:
                    p = cam("space" if n == "space" else "key").C0 + np.array(PIN)
                    st.append(bx(x + .056, x + .105, p[0] + .0205, p[0] + .11, p[1] + .020 - (.008 if n == "space" else .016), STRIP[1] - .005 if n == "space" else STRIP[0] + .05))
            sp = A.add("KB_CamStopStrip", g.union(*st),((a + c) / 2, *yz(b, ROLL_A, STRIP[0])), parent=fr.name, bevel=0, idx=2 * i + j + 1)
            for x in np.linspace(a + .6, c - .6, 3):
                A.screw("KB_Screw", .125, .30, (x, *yz(b, ROLL_A - .06, STRIP[1] + .18)), (0, 0, -1), through=[fr.name], into=sp.name, parent=fr.name, hd=.20)


STRIP = (1.80, 1.95)        # 停止片橫條的 w


SPR_Z = (32.90, 34.00)      # 立桿回復彈簧的下、上端 Z


def _spaceband(A):
    """間隔楔鍵：鍵與鉸桿、立桿、trigger、凸輪架、凸輪、直立連桿。"""
    x, y, z = SB_X, SBK_Y, SBK_Z
    rod = g.union(g.cyl((SBK_X0, y, z), (SBK_X0 + SBK_L, y, z), .125, 20),
                  g.ex("x", g.hull_circles([(y, z, .20), (YR + TAIL_A - .06, z, .024)], 16), x - .025, x + .025), g.cyl((x - .025, YR + TAIL_A, z), (x + .025, YR + TAIL_A, z), .038, 16))
    rk = A.add("KB_SpacebandKeyRod", rod, (18.9, y, z), bevel=0)
    A.cut("KB_Body", g.hole((XL[1] - .02, y, z), (SB_X + 1, y, z), .1265, 20))
    ky, kz = y - 5.95, pl_z(y - 5.95) + .42
    key = g.union(g.ex("x", g.thick([(y, z), (y - 4.6, z + .5), (ky, kz - .3), (ky, kz)], .26), SBK_X - .05, SBK_X + .05), g.cyl((SBK_X - .10, y, z), (SBK_X + .10, y, z), .24, 20),
                  g.ex("x", [(ky - 1.0, pl_z(ky - 1.0) + .38), (ky + .9, pl_z(ky + .9) + .38), (ky + .9, pl_z(ky + .9) + .54), (ky - 1.0, pl_z(ky - 1.0) + .54)], SBK_X - .55, SBK_X + .42))
    A.add("KB_SpacebandKey", g.cut(key, g.hole((SBK_X - 1, y, z), (SBK_X + 1, y, z), .1252, 20)), (SBK_X, y, z), parent=rk.name, bevel=0)
    zt = ZR[0] + TRG[1]
    f = [(-.16, z - .20), (.16, z - .20), (.16, BAR_GUIDE + .0005), (.38, BAR_GUIDE + .0005), (.38, Z1 - 2.5), (.16, Z1 - 2.4), (.16, zt - .062), (.138, zt - .0392),
         (.055, zt - .0392), (.055, zt + .0392), (.16, zt + .0392), (.16, zt + .2), (-.16, zt + .2), (-.16, z + .0395), (-.085, z + .0395), (-.085, z - .0395), (-.16, z - .0395)]
    A.add("KB_SpacebandKeyBar", g.ex("x", f, -.03, .03), (x, YR, 0), local=True, bevel=0)
    A.add("KB_SpacebandTrigger", _fl(trigger_mesh, 0), (x, *yz(0, *TRG)), parent="KB_TriggerRod_002", local=True, bevel=0)
    yk = A.add("KB_SpacebandYoke", _fl(yoke_mesh, 0, "space"), (x, *yz(0, *PIV)), parent="KB_YokeRod_002", local=True, bevel=0)
    A.add("KB_SpacebandCam", _fl(cam_mesh, 0, "space"), (x, *yz(0, *cam("space").C0)), parent=yk.name, local=True, bevel=0)
    # 直立連桿：由前唇直上，穿過短鍵桿下導板後往前、往右折，在橫桿右臂後面直上；頂端的橫銷壓在橫桿的鉤上，拉住它
    # 皮帶輪（X 26–30、Z 35.2–39.2、Y −15.14…−14.46）後面、鍵桿框前面有 .24 的縫，由那裡通過，過了皮帶再往前折到橫桿後面
    z0, zh, u, v, w = ZR[0] + BLK[1] + SB_GAP, KG_LO + .08, W.SB_ROD_X, SB_ROD_Y, -14.34
    zp, zk = SB_HOOK[1] + .047, 40.60
    up = g.union(g.box(x - .03, x + .03, YR - .045, YR + .075, z0, zh + .12), g.box(x - .03, x + .03, w - .055, YR + .07, zh, zh + .12),
                 g.box(x - .03, u + .03, w - .055, w + .055, zh, zh + .12), g.box(u - .03, u + .03, w - .055, w + .055, zh, zk + .14),
                 g.box(u - .03, u + .03, v - .055, w + .055, zk, zk + .14), g.box(u - .03, u + .03, v - .055, v + .055, zk, zp + .09),
                 g.box(u - .03, SB_HOOK[0] + .05, v - .0545, v + .0545, zp - .04, zp + .089), g.cyl((SB_HOOK[0], v - .155, zp), (SB_HOOK[0], v, zp), .0445, 16),
                 g.box(u - .085, u + .085, w - .10, w + .10, SPR_Z[0] - .06, SPR_Z[0]),                                     # 壓縮彈簧的座
                 g.box(x - .03, x + .03, YR - .01, YR + .20, KG_LO + .0005, KG_LO + .14))
    rd = A.add("KB_SpacebandRod", up, (x, YR, KG_LO), parent=None, bevel=0)
    # 回復彈簧：上端頂住鍵桿框的耳片，把立桿往下壓
    coil = lambda dz: g.helix_spring(SPR_Z[1] - SPR_Z[0] - dz, .20, .025, 9).move(0, 0, dz)
    sp = A.add("KB_SpacebandRodSpring", coil(0.0), (u, w, SPR_Z[0]), parent="KB_KeyrodFrame", local=True, bevel=0)
    A.shape(sp, "press", coil(SB_STROKE))


def _keyrods(A):
    """鍵桿框架與上、下導板。"""
    fb = -14.22                         # 框前面：在面板架鎖點的定位銷尾端（−14.24）與圓皮帶（−14.80）之後
    xs = [key_x(n) for n in range(90)]
    zl = KG_LO
    lo = g.boolean(g.box(XL[1] - .10, XR[0] + .10, YR - .5, YR + .5, zl - .12, zl), _slots_y([SB_X] + xs, YR - .0765, YR + .0765, .0312, zl - 1, zl + 1))
    zb = P.Z_TRF - 15.27                # 面板架下緣 31.2
    xa, xb = X0 + .30, 25.52            # 右端讓開面板架右側螺栓（軸 X 25.92、Z 32.70，5/8 吋）
    ux = [M2.lever_x(P.KEY_CHANNEL[n]) for n in range(90)]
    u0, u1 = 11.22, 26.67               # 上橫條、上導板兩端：左端讓開間隔楔桿（X ≤ 11.18）
    # 框在鍵桿束前面：下、中、上三支橫條與左、右直條。鎖點照 EP5 步驟 28：右下角鎖 FR_DistSupport 前臂的左側面（X 27.25），
    # 左下的臂繞過鍵桿束左側鎖在中間軸左軸承座 DR_InterBracket 的右側面（X 10.20），左上、右上各由一件托架接到左、右前導片座托架
    bt, t = "DR_InterBracket", .25
    xd, xi = 27.25, P.COL["x1"] + .60
    zm, z1 = 39.90, zb + 2.35          # 右下橫條抬高：間隔楔立桿從它下面往前折，也讓開面板的螺栓（X 26.07、Z 32.5–32.9）
    s = [g.box(xa, xb, fb, fb + t, zb + .72, zb + 1.13), g.box(xb - .28, xb, fb, fb + t, zb + .72, z1 + .40), g.box(xb - .28, xd - .0015, fb, fb + t, z1, z1 + .40),
         g.box(xi + .30, 26.67, fb, fb + t, zm, zm + .50), g.box(u0, u1, fb, fb + t, KG_UP - .62, KG_UP - .1205), g.box(u0, xa + .40, fb, fb + t, 45.25, KG_UP - .30),
         g.box(xa, xa + .40, fb, fb + t, zb + .72, KG_UP - .1205), g.box(26.27, 26.67, fb, fb + t, z1, KG_UP - .1205)]
    s += [g.box(q - .14, q + .14, fb + .05, YR - .33, zl + .0005, zb + 1.12) for q in (xa + .14, xb - .14)]
    s += [g.box(*q, fb + .05, YR - .20, KG_UP - .60, KG_UP - .1205) for q in ((u0, ux[0] - .11), (max(ux) + .10, u1))]
    s += [g.box(xd - .30, xd - .0015, fb, -11.66, 33.0, 34.20),                                   # 右腳板
          g.cut(g.box(xd - .25, xd - .0016, fb - .24, fb + .02, SPR_Z[1], SPR_Z[1] + .15), g.hole((W.SB_ROD_X, -14.34, 30), (W.SB_ROD_X, -14.34, 40), .078, 20)),      # 立桿彈簧的上座
          g.box(xi + .30, xi + .60, fb, -12.40, 38.95, zm + .50), g.box(xi + .0015, xi + .60, -12.72, -12.36, 38.95, zm + .50),
          g.box(xi + .0015, xi + .30, -12.40, -10.62, 38.95, zm + .50)]                                 # 左臂
    fr = A.add("KB_KeyrodFrame", g.union(*s), ((xa + xb) / 2, fb, zb), bevel=0)
    A.cut("FR_DistSupport", g.box(26.70, xd, -14.32, -11.40, 31.80, 34.35),       # 前臂左側面加工成平面；面板座背面開一道槽讓間隔楔立桿通過
          g.box(26.28, 27.30, -14.475, -14.15, 31.80, 34.45), g.box(26.28, 27.0, -14.475, -13.3, 31.80, 32.50))
    for y in (-13.97, -11.90):
        A.pad("FR_DistSupport", (xd, y, 33.30), (-1, 0, 0), .24, .3)
        A.screw("KB_Screw", .25, .85, (xd - .30, y, 33.30), (1, 0, 0), through=[fr.name], into="FR_DistSupport", parent="FR_DistSupport")
    A.pad(bt, (xi, -11.12, 39.70), (1, 0, 0), (1.0, 1.4), .3, sides=(0, 1, 0))
    for y, z in ((-11.42, 39.38), (-10.90, 40.10)):
        A.screw("KB_Screw", .25, .80, (xi + .30, y, z), (-1, 0, 0), through=[fr.name], into=bt, parent=bt)
    # 左上托架：由左前導片座托架的側面，在鍵桿束與間隔楔桿後面往右，再往前接到框的左上角
    gl, gr, yk = "MG_FrontGuideBracketL", "MG_FrontGuideBracketR", fb + t + .0015
    kl = A.add("KB_KeyrodBracketL", g.union(g.box(9.6015, 9.86, -12.93, -11.80, 45.30, 45.98), g.box(9.80, u0 + .28, -12.93, -12.68, 45.301, 45.979), g.box(u0 + .001, u0 + .279, yk, -12.70, 45.302, 45.978)),
               (10.5, -12.8, 45.6), parent=gl, bevel=.01)
    A.fuse(gl, g.box(8.90, 9.25, -12.68, -12.15, 45.0, 46.05))
    for z in (45.47, 45.81):
        A.screw("KB_Screw", .25, .9375, (9.86, -12.42, z), (-1, 0, 0), through=[kl.name], into=gl, parent=gl, hd=.32)
        A.screw("KB_Screw", .25, .625, (u0 + .14, fb, z), (0, 1, 0), through=[fr.name], into=kl.name, parent=kl.name, hd=.31)
    for z in (45.40, 45.88):
        A.pin("KB_BracketPin", .125, (9.84, -12.02, z), (9.25, -12.02, z), through=[kl.name, gl], parent=gl)
    # 右上托架：貼在框的右直條背面（柱螺栓與定位銷），右端的凸耳頂在右前導片座托架的耳座下面
    o = [(26.46, 39.2), (26.75, 38.92), (27.58, 38.92), (27.58, 42.90), (27.08, 42.90), (27.08, 45.15), (26.46, 45.15)]
    kr = A.add("KB_KeyrodBracketR", g.union(g.ex("y", g.fillet(o, [.3, .2, .08, 0, .05, .08, .08]), yk, yk + .23), g.box(27.12, 27.579, yk + .001, -13.52, 42.55, 42.948)),
               (27, yk, 42), parent=fr.name, bevel=.01)
    A.cut(gr, g.box(27.0, 27.69, -14.24, -13.3, 42.5, 42.95))
    A.screw("KB_Screw", .25, .47, (26.56, fb, 41.5), (0, 1, 0), "hex", through=[fr.name], into=kr.name, parent=kr.name, hd=.375)
    A.pin("KB_BracketPin", .125, (26.56, fb + .01, 43.4), (26.56, yk + .22, 43.4), through=[fr.name, kr.name], parent=kr.name)
    A.screw("KB_Screw", .3125, .75, (27.29, -13.76, 42.55), (0, 0, 1), through=[kr.name], into=gr, parent=gr, hd=.44, spot=.35)
    A.add("KB_KeyrodGuideLower", lo, (18.9, YR, zl), parent=fr.name, bevel=0)
    zu = KG_UP
    up = g.boolean(g.box(u0, u1, YR - .45, YR + .40, zu - .12, zu), _slots_y(ux, YR - .0665, YR + .0665, .0312, zu - 1, zu + 1))
    A.add("KB_KeyrodGuideUpper", up, (20.5, YR, zu), parent=fr.name, bevel=0)


def _spokes(c, r0=.52, r1=1.12, n=4, w=.15):
    """齒輪腹板的四個扇形窗（EP31 Fig. 6 左邊的齒輪）：窗與窗之間留寬 2w 的輻條。"""
    out = []
    for k in range(n):
        a = 2 * math.pi * k / n
        lo, hi = (math.asin(w / r) for r in (r0, r1))
        q = [(r1, t) for t in np.linspace(a + hi, a + 2 * math.pi / n - hi, 10)] + [(r0, t) for t in np.linspace(a + 2 * math.pi / n - lo, a + lo, 6)]
        out.append([(c[0] + r * math.cos(t), c[1] + r * math.sin(t)) for r, t in q])
    return out


def _train(A):
    """滾筒齒輪、護罩、皮帶輪與皮帶。"""
    T = 35
    cf, cr = np.array(P.KB_ROLL_FRONT), np.array(P.KB_ROLL_REAR)
    d = float(np.linalg.norm(cf - cr))
    th = math.degrees(math.atan2(*(cf - cr)[::-1]))
    a, b = P.KB_GEAR_X
    for i, (c, rot) in enumerate(((cf, th + 180 + 180 / T), (cr, th))):
        m = g.ex("x", [(y + c[0], z + c[1]) for y, z in g.gear_profile(T, T / d, backlash=.010, rot=math.radians(rot))], a + .02, b - .02, [g.hcircle(*c, .3127, 32)] + _spokes(c))
        A.add("KB_RollGear", m, ((a + b) / 2, *c), parent=f"KB_RollShaft_{i + 1:03d}", bevel=0, idx=i + 1)
    A.gear("KB_RollGear_001", "KB_RollGear_002", T, T, d / 2, d / 2, (1, 0, 0), (1, 0, 0))
    A.touch("KB_RollGear", "KB_RollGear", "兩滾筒齒輪嚙合", .05)
    o, n = (g.hull_circles([(*c, r) for c in (cf, cr)], 48) for r in (d / 2 + .26, d / 2 + .19))
    # 護罩：貼在右側板外面的背板加一圈邊框，只圍住兩個齒輪的齒頂；外面敞開，齒輪與皮帶輪都看得到（EP31 Fig. 6）
    x0, x1 = XR[1] + .0015, b - .30
    gd = g.cut(g.ex("x", o, x0, x1), g.ex("x", n, x0 + .09, x1 + 1), *[g.hole((x0 - 1, *c), (x1 + 1, *c), .52, 36) for c in (cf, cr)])
    A.add("KB_RollGearGuard", gd, (x0, *(cf + cr) / 2), bevel=0)
    # 皮帶輪與皮帶（V 槽尺寸同 DR_KeyboardPulley）
    X, r2, r1 = P.BELT_KB_X, P.KB_PULLEY_D[1] / 2, P.KB_PULLEY_D[0] / 2
    w = lambda r, rp: .133 + (r - rp) * math.tan(math.radians(20))
    od, rb = r2 + .14, r2 - .17
    pr = [(-.36, od), (-w(od, r2), od), (-w(rb, r2), rb), (w(rb, r2), rb), (w(od, r2), od), (.36, od)]
    A.add("KB_RollPulley", g.cut(g.turned((X, *cr), (1, 0, 0), pr, 96), g.hole((X - 1, *cr), (X + 1, *cr), .3127, 32)), (X, *cr), parent="KB_RollShaft_002", bevel=0)
    c1 = np.array(P.INTER_AXIS)
    e = cr - c1
    D, t0 = float(np.linalg.norm(e)), math.atan2(e[1], e[0])
    f = math.acos((r1 - r2) / D)
    pts = [(c1, r1, t) for t in np.linspace(t0 + f, t0 - f + 2 * math.pi, 40)] + [(cr, r2, t) for t in np.linspace(t0 - f, t0 + f, 40)]
    sec = [(-.10, -w(-.10, 0) + .001), (.10, -w(.10, 0) + .001), (.10, w(.10, 0) - .001), (-.10, w(-.10, 0) - .001)]
    v = [(X + q, *(c + (r + h) * np.array([math.cos(t), math.sin(t)]))) for c, r, t in pts for h, q in sec]
    k = len(pts)
    fc = [(4 * i + j, 4 * i + (j + 1) % 4, 4 * ((i + 1) % k) + (j + 1) % 4, 4 * ((i + 1) % k) + j) for i in range(k) for j in range(4)]
    m = g.Mesh(np.array(v), fc)
    m = m if g.signed_volume(m) > 0 else m.flip()
    A.add("KB_DriveBelt", m, (X, *(c1 + cr) / 2), parent=None, bevel=0)
    A.touch("KB_DriveBelt", "KB_RollPulley", "V 形皮帶楔入輪槽", .30)
    A.touch("KB_DriveBelt", "DR_KeyboardPulley", "V 形皮帶楔入輪槽", .30)


def _copy(A):
    """稿架：斜放在鍵盤後上方，兩支臂由面板架前面伸出。"""
    fy, zb = P.FACE_Y[0], P.Z_TRF - 15.27
    a, b = np.array([fy - 3.9, zb - 2.86]), np.array([fy - 1.75, zb + 1.09])
    u = (b - a) / np.linalg.norm(b - a)
    n = np.array([-u[1], u[0]])
    x0, x1 = 13.43, 22.63               # LINE49 照片讀值
    xa = (15.0, 21.0)
    c = a + (b - a) * .72
    for i, x in enumerate(xa):
        e = c - n * .0315
        zs, yd = 32.925, fy - .42               # 座：面板下緣 32.65 與組字器蓋板 33.21 之間；臂往前再往下折
        arm = g.union(g.rod([(x, fy - .0015, zs), (x, yd, zs), (x, yd, zb + .45), (x, e[0] + .35, zb + .45)], .19, bend=.22, n=20),
                      g.ex("x", g.thick([(e[0] + .40, zb + .45), tuple(e - n * .19)], .36), x - .18, x + .18),
                      g.cyl((x, fy - .0014, zs), (x, fy - .14, zs), .26, 24))
        A.add("KB_CopyTrayArm", g.cut(arm, g.ex("x", [tuple(c - n * .0315 + u * q) for q in (-2, 2)] + [tuple(c + n * 2 + u * q) for q in (2, -2)], x - 1, x + 1)),
              (x, fy, zb + .45), bevel=0, idx=i + 1)
    tr = g.ex("x", [tuple(a - n * .03), tuple(b - n * .03), tuple(b + n * .03), tuple(a + u * .06 + n * .03), tuple(a + u * .06 + n * .55), tuple(a + n * .55)], x0, x1)
    t = A.add("KB_CopyTray", tr, ((x0 + x1) / 2, *(a + b) / 2), parent="KB_CopyTrayArm_001", bevel=0)
    p = c + n * .0315
    A.add("KB_CopyTrayKnob", g.turned((xa[1], *p), (0, *n), [(0, .3), (.12, .3), (.14, .55), (.45, .55), (.5, .5)], 32), (xa[1], *p), parent=t.name, bevel=0)


def _mount(A):
    """鍵盤轉軸：底座右臂前面的托架、立式樞軸螺絲與托住鍵盤的線圈彈簧（EP31 Fig. 6 #14）；鍵盤底下的兩個稿鉤（#15）。

    樞軸的 Y、Z 與彈簧大小由 photo_f6 讀得（Y −15.9…−14.5、Z 19.05–22.1）；側面照看不出 X，X 為 C 級。
    """
    x, y, ya = 26.0, -15.20, _FR.ARM_Y[0]
    zb, z0, z1 = 18.62, 19.05, FLOOR
    A.pad("FR_Base", (x, ya, 19.85), (0, -1, 0), (2.4, 2.7), .3, sides=(1, 0, 0))
    hg = A.add("KB_Hinge", g.cut(g.union(g.box(x - 1.1, x + 1.1, ya - .55, ya - .0015, zb, 21.10), g.extrude(g.hull_circles([(x, y, .78), (x - .75, ya - .3, .30), (x + .75, ya - .3, .30)], 32), zb + .001, z0),
                                         *[g.ex("x", [(ya - .5, z0 - .05), (ya - 2.4, z0 - .05), (ya - .5, 20.7)], x + q - .15, x + q + .15) for q in (-.8, .8)]),
                                 g.hole((x, y, 18), (x, y, 20), .377, 28)), (x, ya, 19.8), parent="FR_Base", mat="CastIronPaint", bevel=.03)
    for q, z in ((0, 19.45), (0, 20.65)):
        A.screw("KB_Screw", .375, 1.25, (x + q, ya - .55, z), (0, 1, 0), "hex", through=[hg.name], into="FR_Base", parent="FR_Base")
    pv = A.add("KB_PivotScrew", g.union(g.cyl((x, y, zb - .30), (x, y, zb - .001), .56, 6), g.cyl((x, y, zb - .01), (x, y, z1 + .33), .375, 32, ch=.03)), (x, y, z0), parent=hg.name, bevel=0)
    A.cut("KB_Body", g.hole((x, y, z1 - .1), (x, y, z1 + .36), .377, 28))
    A.add("KB_PivotSpring", g.helix_spring(z1 - z0 - .003, 1.22, .19, 5), (x, y, z0 + .0015), parent=hg.name, local=True, bevel=0)
    for i, hx in enumerate((13.0, 22.5)):
        ch = A.add("KB_CopyHook", g.rod([(hx, -22.40, z1 + .30), (hx, -22.40, z1 - 1.15), (hx, -23.35, z1 - 1.15), (hx, -23.35, z1 - .55)], .0625, bend=.28, n=12), (hx, -22.4, z1), parent="KB_Body", bevel=0, idx=i + 1)
        A.cut("KB_Body", g.hole((hx, -22.40, z1 - .1), (hx, -22.40, z1 + .31), .0635, 14))
    del pv, ch


def _rods(A):
    """各列支桿、凸輪架鉸桿、trigger 鋼線、滾筒。"""
    xm = (XL[0] + XR[1]) / 2
    for r in range(6):
        A.add("KB_FulcrumRod", g.cyl((XL[0] + .10, ful_y(r), lev_z(r)), (XR[1] - .10, ful_y(r), lev_z(r)), .075, 16), (xm, ful_y(r), lev_z(r)), bevel=0)
    for i, b in enumerate((1, 0)):
        for part, q, rad in (("KB_TriggerRod", TRG, .03125), ("KB_YokeRod", PIV, .09375)):
            c = yz(b, *q)
            A.add(part, g.cyl((EL[0] + .02, *c), (ER[1] - .02, *c), rad, 14), (xm, *c), parent=f"KB_YokeFrame_{i + 1:03d}", bevel=0)
        c = (P.KB_ROLL_FRONT, P.KB_ROLL_REAR)[i]
        s = A.add("KB_RollShaft", g.cyl((XL[0] + .05, *c), ((P.KB_GEAR_X[1] + .10, P.BELT_KB_X + .42)[i], *c), .3125, 28, ch=.03), (xm, *c), bevel=0)
        A.add("KB_RubberRoll", g.cyl((EL[1] + .10, *c), (ER[0] - .05, *c), ROLL_R, 96, bore=.3125), (xm, *c), parent=s.name, bevel=0)
        w = P.RPM["kb_roll"] * (-1 if b else 1) * 6
        A.drive(s, "rx", "drive", lambda t, w=w: w * t, [0, 1], extend=True)
        A.turn(s, (1, 0, 0))


SAMPLES = np.unique(np.round(np.concatenate([np.arange(0, .032, .002), np.arange(.03, .335, .0025), [.0139, .010, .10, .14, .270]]), 6))


def _drive(A):
    """示範行 13 次按鍵：每個鍵的整條鏈都用 press() 產生曲線。"""
    s = demo.schedule()
    num = {ch: n for n, ch in enumerate(P.KEY_CHANNEL)}
    for i, ch in enumerate(P.DEMO_CHANNELS):
        n = "space" if ch is None else num[ch]
        k0 = s["keys"][i]
        memo = {}

        def val(t, name, c, n=n, k0=k0, memo=memo):
            u = round(t - k0, 7)
            if u not in memo:
                memo[u] = press(n, min(max(u, 0.0), .36))
            v = memo[u][name][c]
            return v
        xs = np.concatenate([[0.0, s["kbd_end"]], k0 + SAMPLES])
        for name, chs in press(n, 0.0).items():
            for c in chs:
                if name in A.items:
                    A.drive(name, c, "kbd", lambda t, name=name, c=c: val(t, name, c), xs)


def _declare(A):
    for n in range(90):
        for p in ("KB_KeyLever", "KB_Trigger", "KB_CamYoke", "KB_Cam"):
            A.turn(f"{p}_{n + 1:03d}", (1, 0, 0))
    for p in ("KeyRod", "Trigger", "Yoke", "Cam"):
        A.turn("KB_Spaceband" + p, (1, 0, 0))
    for a, b, why, d in (("KB_SpacebandCam", "KB_RubberRoll", "凸輪壓在橡膠滾筒上滾動", .3), ("KB_SpacebandKeyRod", "KB_SpacebandKeyBar", "鉸桿臂端在立桿缺口內", .03),
                         ("KB_SpacebandKeyBar", "KB_SpacebandTrigger", "trigger 球端在立桿缺口內", .03), ("KB_SpacebandTrigger", "KB_SpacebandYoke", "trigger 托住凸輪架前唇", .05),
                         ("KB_SpacebandYoke", "KB_SpacebandRod", "前唇抬起直立連桿", .05), ("KB_Cam", "KB_CamStopStrip", "停止銷碰停止片的齒", .05),
                         ("KB_SpacebandCam", "KB_CamStopStrip", "停止銷碰停止片的齒", .05)):
        A.touch(a, b, why, d)
    for a, b, why, d in (("KB_Cam", "KB_RubberRoll", "凸輪壓在橡膠滾筒上滾動", .3), ("KB_KeyLever", "KB_KeyBar", "鍵桿尾端圓頭在立桿缺口內", .03),
                         ("KB_KeyBar", "KB_Trigger", "trigger 球端在立桿缺口內", .03), ("KB_Trigger", "KB_CamYoke", "trigger 托住凸輪架前唇", .05),
                         ("KB_CamYoke", "KB_ShortKeyrod", "前唇抬起短鍵桿", .05), ("KB_ShortKeyrod", "KB_LongKeyrod", "短、長鍵桿端面相接", .03),
                         ("KB_LongKeyrod", "MG_OperatingLever", "鍵桿鉤抬起操作桿圓頭", .05)):
        A.touch(a, b, why, d)


def build(A):
    _body(A)
    _mount(A)
    _rods(A)
    _keyrods(A)
    _keys(A)
    _spaceband(A)
    _train(A)
    _copy(A)
    _drive(A)
    _declare(A)
