"""集中運動學（吋、度）。timing.csv 的行程 → 每支桿件的角度 → 凸輪輪廓（＝從動滾子的包絡）。

各機構模組只能從這裡取得軸心、臂長與動作函數；凸輪模組用同一組函數反算輪廓，
因此凸輪與從動件不可能各自為政。所有函數的自變數都是主凸輪角 θ（0–360）。

旋轉方向（research/notes/06_timing.md）：凸輪上緣朝正面 → 繞 +X 軸正轉。
平面座標：桿軸沿 X 的用 (y, z)，R(+a) 使 y 轉向 z；桿軸沿 Y 的用 (x, z)，R(+a) 使 z 轉向 x。
"""
import math
from functools import lru_cache

import numpy as np

from . import params as P

D = math.pi / 180


# ── 運動規律與時序 ───────────────────────────────────────────────
def cyc(u):
    return u - math.sin(2 * math.pi * u) / (2 * math.pi)


LAW = {"cyc": cyc, "linear": lambda u: u, "hold": lambda u: 0.0,
       "contact": lambda u: u}          # contact：實際位置由接觸幾何求解（見 EJ），這裡只供粗看


def holds(var, value):
    """變數停在某數值的角度區間。"""
    return [(a, b) for a, b, v0, v1, law, *_ in sorted(P.TIMING[var]) if law == "hold" and abs(v0 - value) < 1e-9]


def moves(var):
    return [(a, b, v0, v1) for a, b, v0, v1, law, *_ in sorted(P.TIMING[var]) if law != "hold"]


def gap(t, spans, w=3.0):
    """滾子離開凸輪的程度：0＝接觸，1＝完全離開；兩端各用 w 度平滑過渡。"""
    for a, b in spans:
        if a < t < b:
            w = min(w, (b - a) / 3)
            return cyc(min((t - a) / w, (b - t) / w, 1.0))
    return 0.0


def T(var):
    """timing.csv 變數 → θ 的函數。"""
    seg = sorted(P.TIMING[var])

    def f(t):
        if t <= seg[0][0]:
            return seg[0][2]
        for a, b, v0, v1, law, *_ in seg:
            if t <= b:
                return v0 + (v1 - v0) * LAW[law]((t - a) / (b - a))
        return seg[-1][3]
    return f


def breaks(*vs):
    return sorted({x for v in vs for r in P.TIMING[v] for x in r[:2]})


def knots(*vs, step=1.0):
    """取樣節點：等距＋各動作段的端點。"""
    return np.unique(np.concatenate([np.arange(0, 360 + step / 2, step), breaks(*vs)]))


def rot(p, a, c=(0.0, 0.0)):
    """平面點繞 c 轉 a 度（逆時針，第一軸轉向第二軸）。"""
    s, k = math.sin(a * D), math.cos(a * D)
    x, y = p[0] - c[0], p[1] - c[1]
    return c[0] + x * k - y * s, c[1] + x * s + y * k


def roty(p, a, c=(0.0, 0.0)):
    """(x, z) 平面繞 +Y 轉 a 度：z 轉向 x。"""
    return rot(p, -a, c)


def dist(a, b):
    return math.hypot(a[0] - b[0], a[1] - b[1])


def ang(p, c=(0.0, 0.0)):
    return math.degrees(math.atan2(p[1] - c[1], p[0] - c[0]))


def wrap(a):
    return (a + 180) % 360 - 180


def tri(a, b, c):
    """三邊長 a、b、c，回傳 a、b 夾角（度）。"""
    return math.degrees(math.acos(max(-1.0, min(1.0, (a * a + b * b - c * c) / (2 * a * b)))))


def solve(f, lo, hi, n=70):
    a, b = f(lo), f(hi)
    if a * b > 0:
        raise ValueError(f"solve: 無根 f({lo})={a:.4f} f({hi})={b:.4f}")
    for _ in range(n):
        m = (lo + hi) / 2
        c = f(m)
        if a * c <= 0:
            hi, b = m, c
        else:
            lo, a = m, c
    return (lo + hi) / 2


AX = P.CAM_AXIS


# ── 1 第一升降臂 ─────────────────────────────────────────────────
class FE:
    PIVOT = P.FE_SHAFT
    LINK = 8.5                          # 孔心距 A
    SLIDE_PIN0 = (-20.90, 17.80)        # 滑座下端銷（傳送高度） B：LINE49 連桿下端 Z≈9
    PIN0 = (-20.90, 9.30)
    R_PIN = dist(PIN0, PIVOT)
    ROLL0 = (19.20, 29.70)              # 輔助桿滾子中心（傳送高度） B：INT Fig. 170 比例
    ROLL_R = 0.94                       # B：INT Fig. 170 比例
    GAP = 0.03                          # 坐在夾口蓋上時滾子離開凸輪的間隙（LMP p.112）
    FREE = holds("first_elevator", P.stroke("first_elevator")[0])
    s = staticmethod(T("first_elevator"))

    @classmethod
    def angle_of(cls, s):
        """滑座位移 s → 長桿轉角（負＝前端上升）。"""
        q = (cls.SLIDE_PIN0[0], cls.SLIDE_PIN0[1] + s)
        d = dist(q, cls.PIVOT)
        a = ang(q, cls.PIVOT) + tri(cls.R_PIN, d, cls.LINK)
        return wrap(a - ang(cls.PIN0, cls.PIVOT))

    @classmethod
    def lever(cls, t):
        return cls.angle_of(cls.s(t))

    @classmethod
    def pin(cls, t):
        return rot(cls.PIN0, cls.lever(t), cls.PIVOT)

    @classmethod
    def link(cls, t):
        """連桿偏離鉛直的角度（繞 +X，以滑座銷為軸）。"""
        q = (cls.SLIDE_PIN0[0], cls.SLIDE_PIN0[1] + cls.s(t))
        return wrap(ang(cls.pin(t), q) + 90)

    @classmethod
    def free(cls, t):
        return gap(t, cls.FREE)

    @classmethod
    def roll(cls, t, cam=False):
        s = cls.s(t) - (cls.GAP * cls.free(t) if cam else 0.0)
        return rot(cls.ROLL0, cls.angle_of(s), cls.PIVOT)


# ── 4、5 夾口閉合與齊行 ─────────────────────────────────────────
class JU:
    PIVOT = P.JUST_SHAFT
    STROKE = 2.50                       # 推桿行程 C（T17）
    PAD1 = (-18.30, 11.60)              # 前叉托墊圓心（推桿升到頂） B：LINE49 推桿下端
    PAD_R = 0.38
    ROLL0 = (11.30, 20.80)              # 滾子中心（被凸輪壓到底） C
    ROLL_R = 1.0
    X_ROD = (-7.10, -1.90)              # 左、右推桿 B：LMP Fig. 2-11 比例
    X_ARM = (-10.05, -0.85)             # 經過彈簧處的臂位置 B：EP31 底座平面圖
    SPRING_Y = 11.90
    vc = staticmethod(T("vise_closing"))
    ju = staticmethod(T("justification"))

    @classmethod
    def angle_of(cls, frac):
        """frac 0–1 → 相對於『推桿升到頂』的桿轉角（正＝前端下降）。"""
        z = cls.PAD1[1] - cls.STROKE * (1 - frac) - cls.PIVOT[1]
        r = dist(cls.PAD1, cls.PIVOT)
        a = 180 - math.degrees(math.asin(z / r))
        return wrap(a - ang(cls.PAD1, cls.PIVOT))

    @classmethod
    def lever(cls, which, t):
        return cls.angle_of((cls.vc if which == "vc" else cls.ju)(t))

    @classmethod
    def roll(cls, which, t, cam=False):
        a = cls.lever(which, t) - cls.angle_of(0.0)
        return rot(cls.ROLL0, a, cls.PIVOT)

    @classmethod
    def rod(cls, which, t):
        """推桿位移（吋，0＝升到頂，負＝下降）。"""
        return -cls.STROKE * (1 - (cls.vc if which == "vc" else cls.ju)(t))


# ── 6 第二升降臂 ─────────────────────────────────────────────────
class SE:
    """長桿 → 連桿 26 → 齒條（LMP p.242–244、Fig. 11-17；C51-2 p.274）。

    齒條吊在連桿下端的鉸銷 111 上，靠自重保持直立；連桿上段以另一支銷接在長桿端。
    移轉通道的兩側板夾住齒條，所以出通道前只能垂直上下；離開後彈簧 27 把連桿拉到止動銷 B-13，
    連桿與長桿固定成一體；到頂前上導板的斜面推連桿後段 71，把齒條扶正入座。
    """
    PIVOT = P.SE_PIVOT
    PIN_Z = 1.60                        # 鉸銷 111 在字模底上方的高度 C：上板 28 坐在通道頂（1.47）之上
    # 上位時由鉸銷 111 到長桿端銷的向量（後、上） C：LMP Fig. 11-17 上位時連桿框往後倒平（離水平約 20 度）、耳垂在框下面；
    # 實機正面照的耳在齒條下緣以下、框頂在齒條上方約 1.5 吋；孔距由 Fig. 4-17 與 C51-2 p.274 的框寬比例推得
    LINK = (2.36, .415)
    PIN = (P.Y_DIST, P.Z_BOX + PIN_Z)   # 鉸銷 111（上位）
    TOP = (PIN[0] + LINK[0], PIN[1] + LINK[1])      # 長桿端銷（上位）
    L = math.hypot(*LINK)               # 連桿兩銷孔距
    R = dist(TOP, PIVOT)
    H1, H2 = 1.55, 3.00                 # 齒條垂直上升到通道口的高度；連桿碰到止動銷時的高度 C
    SEAT = 6.0                          # 離上位這麼多度以內，上導板把連桿推回入座角 C
    ARM = 7.20                          # 凸輪臂長 B：C51-2 p.272 照片以套管外徑 2.17 為比例量得 6.9（±.3）
    ARM_UP = 53.5                       # 上位時凸輪臂仰角（由正面水平算起） C：凸輪最大半徑 9.74，不碰本軸的套管（軸距 10.87、套管半徑 1.085）
    ROLL_R = 1.0
    GAP = 0.05                          # 坐在移轉通道上時滾子離開凸輪（LMP p.242）
    FREE = [(a, b + 1.0) for a, b in holds("second_elevator", 1.0)]     # 上升的頭 1 度長臂只轉 .004°，滾子在這一度裡才被凸輪接住
    f = staticmethod(T("second_elevator"))

    @classmethod
    def _end(cls, e):
        """齒條在通道內垂直升高 e 時，長桿端銷的位置（兩圓交點的上方解）。"""
        b = (P.Y_L, P.Z_TRF + cls.PIN_Z + e)
        a = ang(b, cls.PIVOT) - tri(cls.R, dist(b, cls.PIVOT), cls.L)
        return cls.PIVOT[0] + cls.R * math.cos(a * D), cls.PIVOT[1] + cls.R * math.sin(a * D)

    @classmethod
    def _rel(cls, b, q):
        """連桿相對長桿的轉角（上位＝0）：b 為鉸銷 111、q 為長桿端銷。"""
        return wrap(ang(b, q) - ang(cls.PIN, cls.TOP) - ang(q, cls.PIVOT) + ang(cls.TOP, cls.PIVOT))

    @classmethod
    @lru_cache(None)
    def _k(cls):
        """(總擺角, 到通道口時的長桿角, 碰到止動銷時的長桿角, 在通道口的相對角, 該處斜率, 止動時的相對角)。"""
        def low(e):
            return wrap(ang(cls._end(e), cls.PIVOT) - ang(cls.TOP, cls.PIVOT))

        def rel(e):
            return cls._rel((P.Y_L, P.Z_TRF + cls.PIN_Z + e), cls._end(e))
        a1, a2, r, h = low(cls.H1), low(cls.H2), rel(cls.H1), 1e-3
        s = (rel(cls.H1 - h) - r) / (low(cls.H1 - h) - a1)
        return low(0.0), a1, a2, r, s, r - s * (a1 - a2) / 2

    @classmethod
    def lever(cls, t):
        """長臂相對上位（分類箱）的轉角。"""
        return cls.SWING * cls.f(t)

    @classmethod
    def hinge(cls, t):
        """長桿端銷（連桿的上軸）。"""
        return rot(cls.TOP, cls.lever(t), cls.PIVOT)

    @classmethod
    @lru_cache(8192)
    def at(cls, a):
        """長臂角 a → (鉸銷 111 的位置, 連桿相對長桿的轉角)。"""
        _, a1, a2, r1, s, rf = cls._k()
        q = rot(cls.TOP, a, cls.PIVOT)
        if a >= a1:                                     # 通道內：齒條只能上下
            b = (P.Y_L, q[1] - math.sqrt(cls.L ** 2 - (q[0] - P.Y_L) ** 2))
            return b, cls._rel(b, q)
        if a >= a2:                                     # 彈簧把連桿拉向止動銷，角速度線性降到 0
            r = r1 - s * ((a1 - a) - (a1 - a) ** 2 / (a1 - a2) / 2)
        else:                                           # 靠在止動銷上；最後 SEAT 度由上導板推回
            r = rf * (1 - cyc(max(0.0, 1 - a / cls.SEAT)))
        v = rot((cls.PIN[0] - cls.TOP[0], cls.PIN[1] - cls.TOP[1]), a + r)
        return (q[0] + v[0], q[1] + v[1]), r

    @classmethod
    def link(cls, t):
        """連桿相對長桿的轉角（以長桿端銷為軸、繞 +X；上位＝0）。"""
        return cls.at(cls.lever(t))[1]

    @classmethod
    def bar(cls, t):
        """齒條相對上位的位移 (dy, dz)；全程保持直立。"""
        b = cls.at(cls.lever(t))[0]
        return b[0] - cls.PIN[0], b[1] - cls.PIN[1]

    @classmethod
    def free(cls, t):
        return gap(t, cls.FREE, 4.0)

    @classmethod
    def roll(cls, t, cam=False):
        p0 = rot((cls.PIVOT[0] - cls.ARM, cls.PIVOT[1]), -cls.ARM_UP, cls.PIVOT)
        extra = cls.GAP / cls.ARM / D * cls.free(t) if cam else 0.0
        return rot(p0, cls.lever(t) + extra, cls.PIVOT)

    @classmethod
    @lru_cache(None)
    def outline(cls, n=2880):
        """凸輪 6 的輪廓：滾子的真正包絡，回傳 n×2 個點（凸輪座標的 y、z，以主凸輪軸為原點），沿弧長等分、逆時針。

        臂長 7.2 時上升面最陡處比徑向線多倒 3.4°，同一方位有兩個半徑，radial_profile() 會切掉約 1 mm；造形與接觸都用這一條。
        """
        m = 18000
        t = np.arange(m) * 360.0 / m
        c = np.array([cls.roll(float(x), cam=True) for x in t]) - np.array(P.CAM_AXIS)
        z = (c[:, 0] + 1j * c[:, 1]) * np.exp(-1j * np.radians(t))
        d = np.roll(z, -1) - np.roll(z, 1)
        u = 1j * d / np.abs(d)
        q = z - cls.ROLL_R * np.where((u * np.conj(z)).real > 0, u, -u)
        q = q[[np.abs(z[::3] - p).min() > cls.ROLL_R - 1e-4 for p in q]]        # 被其他位置的滾子切掉的點不要
        Q = np.append(q, q[0])
        L = np.append(0.0, np.cumsum(np.abs(np.diff(Q))))
        s = np.linspace(0.0, L[-1], n, endpoint=False)
        o = np.column_stack([np.interp(s, L, Q.real), np.interp(s, L, Q.imag)])
        area = np.sum(o[:, 0] * np.roll(o[:, 1], -1) - np.roll(o[:, 0], -1) * o[:, 1])
        return o if area > 0 else o[::-1]


SE.SWING = SE._k()[0]                   # 上→下的總轉角（正）


# ── 7、8 鍋與泵 ─────────────────────────────────────────────────
class POT:
    PIVOT = P.VISE_SHAFT
    MOUTH = (P.Y_FACE + P.MOLD_T, P.Z_CONST + P.SLUG_T / 2)
    SWING = 1.60                        # 噴口後退量 C（T17；S032）
    BACK = -math.degrees(SWING / dist(MOUTH, PIVOT))
    CONTACT = 0.95                      # 噴口貼上鑄模時的行程比例，其餘壓縮鎖緊彈簧（此值讓滾子速度前後連續）
    SQUEEZE = 3 / 16                    # 鎖緊彈簧壓縮量 A（LMP p.154）
    LEV_PIVOT = P.POTLEV_PIVOT          # 鍋桿上軸，裝在鍋身上（EP31 #27）
    LEV_ROLL = P.POTLEV_ROLL
    LEV_END = P.POTLEV_END
    ROLL_R = P.POTLEV_ROLL_R
    LEV_FREE = math.degrees(SQUEEZE / dist(LEV_END, LEV_PIVOT))
    f = staticmethod(T("pot"))
    s = staticmethod(T("mold_slide"))
    SEAT = 0.621                        # 噴口剛碰到鑄模時的模滑座位置（還差 .004 吋才貼緊字模）

    @classmethod
    def seat(cls, s):
        """噴口貼著鑄模背面（模滑座位置 s）時的鍋擺角。"""
        h = cls.MOUTH[1] - cls.PIVOT[1]
        return -math.degrees((P.MOLD_STROKE - s) / h)

    @classmethod
    def angle(cls, t):
        """鍋擺角（0＝鎖緊；負＝後退）。碰到鑄模之後由鑄模位置決定，桿的多餘行程由彈簧吸收。"""
        u = cls.f(t) / cls.CONTACT
        if u >= 1.0:
            return cls.seat(max(cls.SEAT, cls.s(t)))
        return cls.BACK + (cls.seat(cls.SEAT) - cls.BACK) * u

    @classmethod
    def lever(cls, t):
        """鍋桿相對鍋身的轉角（0＝彈簧壓縮 3/16；正＝彈簧放鬆）。"""
        return cls.LEV_FREE * (1 - max(0.0, (cls.f(t) - cls.CONTACT) / (1 - cls.CONTACT)))

    @classmethod
    def carry(cls, p, t):
        """鍋身上的點（以鎖緊位置座標表示）在 θ 時的世界位置。"""
        return rot(p, cls.angle(t), cls.PIVOT)

    @classmethod
    def roll(cls, t, cam=False):
        return cls.carry(rot(cls.LEV_ROLL, cls.lever(t), cls.LEV_PIVOT), t)


class PUMP:
    PIVOT = P.PUMP_PIVOT                # 泵托架下軸（EP31 #45）
    PIN = P.PUMP_PIN                    # 柱塞桿銷（柱塞在上方）
    ROLL = P.PUMP_ROLL
    ROLL_R = 1.0                        # 滾子外徑 2.000 B
    HOLE = 0.72                         # 井側進料孔高度：柱塞先下降這段才封住孔 C
    LEAK = 1.5                          # 排出量／鉛條體積（柱塞間隙 .002 吋的回漏） C
    STROKE = HOLE + LEAK * P.SLUG_T * P.SLUG_H * P.MEASURE / (math.pi * P.PLUNGER_D ** 2 / 4)
    #        柱塞桿銷行程 C（S032）：封孔行程＋填滿鑄模的體積；鑄模滿了熔鉛擋住柱塞，不是凸輪擋住
    GAP = 0.12                          # 鑄造時滾子離開凸輪的間隙 C
    FREE = [(moves("pump")[0][0], moves("pump")[1][0])]
    WELL_Y = P.POT_WELL_Y
    JOINT_Z = 32.00                     # 柱塞銷在井內的高度（柱塞在上方、鍋鎖緊）
    ROD = dist(PIN, (WELL_Y, JOINT_Z))
    f = staticmethod(T("pump"))

    @classmethod
    def angle_of(cls, frac):
        """正＝柱塞端下降。"""
        r = dist(cls.PIN, cls.PIVOT)
        a0 = ang(cls.PIN, cls.PIVOT)
        z = cls.PIN[1] - cls.STROKE * frac - cls.PIVOT[1]
        return wrap(180 - math.degrees(math.asin(z / r)) - a0)

    @classmethod
    def lever(cls, t):
        return cls.angle_of(cls.f(t))

    @classmethod
    def pin(cls, t):
        return rot(cls.PIN, cls.lever(t), cls.PIVOT)

    @classmethod
    def plunger(cls, t):
        """回傳 (柱塞在鍋身座標中的下降量, 柱塞桿相對鍋身井軸的傾角)。"""
        q = rot(cls.pin(t), -POT.angle(t), POT.PIVOT)
        dy = q[0] - cls.WELL_Y
        z = q[1] - math.sqrt(cls.ROD ** 2 - dy ** 2)
        return z - cls.JOINT_Z, -math.degrees(math.asin(dy / cls.ROD))

    @classmethod
    def free(cls, t):
        return gap(t, cls.FREE, 12.0)

    @classmethod
    def roll(cls, t, cam=False):
        g = math.degrees(cls.GAP / dist(cls.ROLL, cls.PIVOT)) * cls.free(t) if cam else 0.0
        return rot(cls.ROLL, cls.lever(t) + g, cls.PIVOT)


# ── 9 鑄模滑座（溝槽凸輪） ───────────────────────────────────────
class MS:
    # 手柄 BB-249 套在泵托架的上軸，凸輪桿掛在手柄下方的鉸銷 BB-250 上（EP31：assemble Mold Cam Lever to Shaft in Mold Cam Lever Handle；C52 p.46）
    SHAFT = (4.76, 40.05)               # 泵托架上軸：LMP Fig. 1-13 直接量；EP31 Fig. 1、實機左側照差 .15 內 B
    PIVOT = (3.20, 39.30)               # 鉸銷（手柄鎖在上方時）：實機左側照端面 (3.13, 39.33)；BB-388 照片心距、Fig. 2 的高差相符（notes/15）。壓下手柄後兩軸同高，與 LMP Fig. 7-12 相符 B
    HANDLE = 31.0                       # 手柄由上軸往後上方的角度：實機左側照 31°；柄根下緣剛好離開定位銷 B
    STOP_PIN = (7.12, 40.85)            # 手柄定位銷 BB-146 的軸線：LMP Fig. 1-13 B
    ROLL0 = (AX[0] - 6.00, AX[1])       # 滾子中心（滑座在後方） C
    ROLL_R = 1.504 / 2                  # A
    # 主桿 BB-612 與副桿 BB-611 的下鉸孔、副桿帶動滑座的短軸：C52 p.46 單件照以「套管到短軸」9.67 吋為比例，
    # 主桿短軸對到 ROLL0；副桿的傾角由上端眼孔（EP31 Fig. 2：離主桿耳約 .6 吋）決定 C
    LOWER = (3.28, 25.80)
    NOSE = (3.05, 29.05)
    s = staticmethod(T("mold_slide"))

    @classmethod
    def lever(cls, t):
        """滑座前進 s → 桿轉角（負＝下端往前）。帶動滑座的是短軸 NOSE，所以 s 量在它的水平位移上。"""
        r = dist(cls.NOSE, cls.PIVOT)
        y = cls.NOSE[0] - cls.s(t) - cls.PIVOT[0]
        a = -math.degrees(math.acos(y / r))
        return wrap(a - ang(cls.NOSE, cls.PIVOT))

    @classmethod
    def roll(cls, t, cam=False):
        return rot(cls.ROLL0, cls.lever(t), cls.PIVOT)


# ── 9／10 推出桿：由大齒輪緣凸塊帶著走，再被凸輪 10 凸耳推回 ────────
class EJ:
    PIVOT = P.FE_SHAFT
    # 掣子的工作面是一片朝後的鋼片 BB-129（LMP Fig. 2-14；C52 p.50 BB-165）：凸塊的尖端推鋼片，鋼片下緣升到尖端半徑以上就滑脫，桿停住
    NOSE0 = (9.40, 37.431)              # 鋼片下緣圓角的中心（後方位置） C：凸輪 9 外壁半徑 7.70 以外、桿行程固定時咬合最深的位置
    NOSE_R = 0.05                       # 鋼片下緣的圓角 C
    SHOE0 = (15.05, 22.75)              # 回位片圓頭中心（後方） C：凸耳尖端 7.83，不碰驅動軸（距凸輪軸 9.02）
    SHOE_R = 0.30
    PIN0 = (16.10, 33.00)               # 推出連桿銷（後方） B：LMP Fig. 2-14 約高於凸輪軸 2.7
    LINK = 15.10                        # 推出連桿孔距 B：LMP Fig. 2-14（以大齒輪外徑校正約 15）；中段隆起跨過主軸
    SLIDE_Z = 30.60                     # 推出滑座銷高度 B：LMP Fig. 2-14 約高於凸輪軸 .8
    STROKE = P.stroke("ejector")[1]
    ON = moves("ejector")[0][0]         # 凸塊碰到鋼片
    BACK = moves("ejector")[1][0]       # 凸輪 10 的凸耳碰到回位片

    @classmethod
    def slide_of(cls, a):
        """桿轉角 → 推出滑座位移（向前為正）。"""
        def y(p):
            return p[0] - math.sqrt(cls.LINK ** 2 - (p[1] - cls.SLIDE_Z) ** 2)
        return y(cls.PIN0) - y(rot(cls.PIN0, a, cls.PIVOT))

    @classmethod
    @lru_cache(None)
    def a_max(cls):
        return solve(lambda a: cls.slide_of(a) - cls.STROKE, 0, 20)

    # 凸塊＝徑向面＋半徑 tip 的尖端。徑向面先貼住鋼片下緣，接著尖端推著鋼片的平面、沿平面往下緣滑，最後滾過下緣的圓角；
    # 圓角正好騎在尖端上時桿速歸零，之後凸塊頂面從鋼片下方通過。
    @classmethod
    @lru_cache(None)
    def face(cls):
        """鋼片平面往外的方向（後方位置的世界方位角）：比剛碰到時的凸塊面多前傾 1 度，由下緣先接觸。"""
        return cls._face(cls.NOSE0, cls.NOSE_R) + 1.0

    @classmethod
    def _plate(cls, a, az):
        """桿轉 a 度時，鋼片平面到凸塊尖端（方位角 az）的間隙；尖端不在平面的範圍內則為無限大。"""
        c, w = rot(cls.NOSE0, a, cls.PIVOT), (cls.face() + a) * D
        y, z = AX[0] + cls.tip() * math.cos(az * D) - c[0], AX[1] + cls.tip() * math.sin(az * D) - c[1]
        return y * math.sin(w) - z * math.cos(w) - cls.NOSE_R if y * math.cos(w) + z * math.sin(w) >= 0 else math.inf

    @classmethod
    @lru_cache(None)
    def tip(cls):
        return dist(rot(cls.NOSE0, cls.a_max(), cls.PIVOT), AX) - cls.NOSE_R

    @classmethod
    @lru_cache(None)
    def tip_back(cls):
        return dist(cls.SHOE0, AX) - cls.SHOE_R

    @staticmethod
    def _face(c, r):
        """圓（中心 c、半徑 r）被徑向面貼住時，徑向面的世界方位角。"""
        return ang(c, AX) - math.degrees(math.asin(r / dist(c, AX)))

    @classmethod
    @lru_cache(None)
    def lug(cls):
        """推出凸塊面在凸輪座標的方位角。"""
        return cls._face(cls.NOSE0, cls.NOSE_R) - cls.ON

    @classmethod
    @lru_cache(None)
    def lug_back(cls):
        return cls._face(rot(cls.SHOE0, cls.a_max(), cls.PIVOT), cls.SHOE_R) - cls.BACK

    @classmethod
    @lru_cache(None)
    def off(cls):
        """鋼片下緣騎上凸塊尖端、桿停住的凸輪角。"""
        return (ang(rot(cls.NOSE0, cls.a_max(), cls.PIVOT), AX) - cls.lug()) % 360

    @classmethod
    @lru_cache(None)
    def home(cls):
        """回到後方位置的凸輪角。"""
        return (ang(cls.SHOE0, AX) - cls.lug_back()) % 360

    @staticmethod
    def _clear(c, r, az, tip):
        """圓與凸塊（徑向面方位角 az、尖端半徑 tip）的間隙。"""
        rho, rel = dist(c, AX), (ang(c, AX) - az) * D
        if rho * math.cos(rel) <= tip:
            return rho * math.sin(rel) - r
        return dist(c, (AX[0] + tip * math.cos(az * D), AX[1] + tip * math.sin(az * D))) - r

    @classmethod
    @lru_cache(8192)
    def lever(cls, t):
        """正＝上端往前。

        鋼片下緣（或回位片圓頭）滾過凸塊尖端時，間隙對桿轉角不是單調的（一個角度區間內為負，兩側為正）：
        推出時桿在負區間的上緣（被推在前面），退回時在負區間的下緣，所以先掃描找出負區間，再解對應的那個根。
        """
        am = cls.a_max()
        if t <= cls.ON or t >= cls.home():
            return 0.0
        if cls.off() <= t <= cls.BACK:
            return am
        fwd = t < cls.off()
        c0, r, az, tip = (cls.NOSE0, cls.NOSE_R, cls.lug(), cls.tip()) if fwd else (cls.SHOE0, cls.SHOE_R, cls.lug_back(), cls.tip_back())

        def f(a):
            c = cls._clear(rot(c0, a, cls.PIVOT), r, az + t, tip)
            return min(c, cls._plate(a, az + t)) if fwd else c
        q = np.linspace(0.0, am, 241)
        neg = [i for i, a in enumerate(q) if f(float(a)) < 0]
        if fwd:
            if not neg:
                return 0.0 if t < cls.ON + 1 else am
            k = neg[-1]
            return am if k == len(q) - 1 else solve(f, float(q[k]), float(q[k + 1]))
        if not neg:
            return am if t < cls.BACK + 1 else 0.0
        k = neg[0]
        return 0.0 if k == 0 else solve(f, float(q[k - 1]), float(q[k]))

    @classmethod
    def pin(cls, t):
        return rot(cls.PIN0, cls.lever(t), cls.PIVOT)

    @classmethod
    def slide(cls, t):
        return cls.slide_of(cls.lever(t))

    @classmethod
    def link(cls, t):
        """連桿仰角（後端相對前端）。"""
        return math.degrees(math.asin((cls.pin(t)[1] - cls.SLIDE_Z) / cls.LINK))


# ── 10 移轉與間隔楔桿（軸沿 Y；(x, z) 平面） ─────────────────────
class TR:
    """移轉長桿（軸在立柱上孔）推滑座；短臂經螺旋扣同時拉間隔楔桿（軸在下孔），兩桿一起靠攏、一起分開。"""
    SHAFT = (8.50, 32.40)               # 移轉軸 C（±.5）：博物館 Model 31 照片，長桿 X 5.48@Z39、7.00@36、8.30@33.4
    TOP0 = (1.60, 46.20)                # 長桿頂銷（正常位置） C：同上
    LEVER = dist(TOP0, SHAFT)           # 移轉長桿 15.43 B：C51-2 p.264 換算 15.4
    SLIDE_PIN = (-7.86, 46.80)          # 滑座銷（正常位置），就在手指後方 C：CM-B 銘牌照片
    SB_SHAFT = (6.10, 19.90)            # 間隔楔桿軸 C：照片中的下軸轂
    PAWL_PIN = (10.52, 47.76)           # pawl 53 的樞軸（正常位置） C：照片
    PAWL_HOME = 9.05                    # pawl 推面 X（正常位置，pawl 放平）
    PAWL_L = PAWL_PIN[0] - PAWL_HOME    # 樞軸到推面
    SB_R = dist(PAWL_PIN, SB_SHAFT)     # 間隔楔桿 28.2 B：C51-2 p.266 換算 27.9
    SB_ATT, TB_OFF = 7.40, -1.60        # 螺旋扣接點：離下軸的距離 B（C51-2 p.266 的螺柱）、在桿中心線左側的偏移 C
    HOOK_PAST = 0.06                    # 兩桿最近時，pawl 推面在手指推面左方多少 B：LMP Fig. 7-17（圖上 1/8 吋標註為比例尺）
    CAM_ARM = 3.20                      # 凸輪滾子臂 40 C：C51-2 p.264 約 3.0–4.2；取短臂，退回段的壓力角才 ≤ 45°
    CAM_ARM_DIR = -28.0                 # 正常位置時滾子臂偏離垂直向下的角度（負＝朝 −X） C
    ROLL_R = 0.625                      # C
    ROLL_Y = 4.80                       # 滾子中心 Y（凸輪 10 內帶，前側）：接觸半徑 6.20，內帶外半徑 6.40（EP31 Fig. 3、C52 p.136）
    s = staticmethod(T("transfer"))
    STEP = [m[:2] for m in moves("transfer")]       # 四段動作的凸輪角：第一行程、部分退回、第二行程、拉回間隔楔

    @classmethod
    @lru_cache(None)
    def _a0(cls):
        return math.degrees(math.asin((cls.TOP0[0] - cls.SHAFT[0]) / cls.LEVER))

    @classmethod
    @lru_cache(None)
    def LINK(cls):
        return dist(cls.TOP0, cls.SLIDE_PIN)

    @classmethod
    def angle_of(cls, s):
        """滑座右移 s → 移轉桿轉角（相對正常位置，正＝上端往右）。"""
        def f(a):
            q = roty((cls.SHAFT[0], cls.SHAFT[1] + cls.LEVER), cls._a0() + a, cls.SHAFT)
            return dist(q, (cls.SLIDE_PIN[0] + s, cls.SLIDE_PIN[1])) - cls.LINK()
        lo, hi = -1.0, 60.0
        # 連桿在桿左側：隨 a 增加距離單調增加
        return solve(f, lo, hi) if abs(s) > 1e-12 else 0.0

    @classmethod
    @lru_cache(4096)
    def lever(cls, t):
        return cls.angle_of(cls.s(t))

    @classmethod
    def top(cls, t):
        return roty((cls.SHAFT[0], cls.SHAFT[1] + cls.LEVER), cls._a0() + cls.lever(t), cls.SHAFT)

    @classmethod
    def link(cls, t):
        """連桿傾角（繞 +Y，以滑座銷為軸；正常位置為 0 參考）。"""
        def a(q, p):
            return -math.degrees(math.atan2(q[1] - p[1], q[0] - p[0]))
        p = (cls.SLIDE_PIN[0] + cls.s(t), cls.SLIDE_PIN[1])
        return a(cls.top(t), p) - a(cls.top(0), cls.SLIDE_PIN)

    # 短臂 44 與螺旋扣（turnbuckle）43
    SHORT_DIR = 0.0                     # 正常位置短臂偏離垂直向下的角度（正＝朝 +X） C：螺旋扣留在立柱寬度內

    @classmethod
    def _arma(cls, a, n):
        p = (cls.SHAFT[0] + n * math.sin(cls.SHORT_DIR * D), cls.SHAFT[1] - n * math.cos(cls.SHORT_DIR * D))
        return roty(p, a, cls.SHAFT)

    @classmethod
    def arm(cls, t):
        """短臂端銷的位置。"""
        return cls._arma(cls.lever(t), cls._tb()[3])

    @classmethod
    @lru_cache(None)
    def _b0(cls):
        """間隔楔桿正常位置的傾角（下軸到 pawl 樞軸；上端偏 +X）。"""
        return math.degrees(math.asin((cls.PAWL_PIN[0] - cls.SB_SHAFT[0]) / cls.SB_R))

    @classmethod
    def pawl_at(cls, b):
        """間隔楔桿轉 b 度時，pawl 樞軸的位置（隨桿的弧線升降，中途最高約高 .35）。"""
        return roty(cls.PAWL_PIN, b, cls.SB_SHAFT)

    @classmethod
    def _hook(cls, b):
        """pawl 放下時推面的 X：下緣沿通道滑動、高度不變，所以樞軸升降時推面會略微移動。"""
        x, z = cls.pawl_at(b)
        return x - math.sqrt(cls.PAWL_L ** 2 - (z - cls.PAWL_PIN[1]) ** 2)

    @classmethod
    @lru_cache(None)
    def _tb(cls):
        """解出短臂長，使兩桿最近時推面剛好越過手指推面 HOOK_PAST。回傳 (螺旋扣長, 接點偏移, 間隔楔桿最大轉角, 短臂長)。"""
        far = max(r[3] for r in P.TIMING["transfer"])
        want = solve(lambda b: cls._hook(b) - (P.X_TRF_FINGER + far - cls.HOOK_PAST), -22.0, 0.0)
        a, p0, p1 = cls.angle_of(far), cls._attp(0.0), cls._attp(want)
        n = solve(lambda n: dist(cls._arma(0.0, n), p0) - dist(cls._arma(a, n), p1), 3.0, 8.0)
        return dist(cls._arma(0.0, n), p0), cls.TB_OFF, want, n

    @classmethod
    def _attp(cls, b, off=None):
        """螺旋扣在間隔楔桿上的接點。"""
        p = (cls.SB_SHAFT[0] + (cls.TB_OFF if off is None else off), cls.SB_SHAFT[1] + cls.SB_ATT)
        return roty(p, cls._b0() + b, cls.SB_SHAFT)

    @classmethod
    @lru_cache(4096)
    def sb(cls, t):
        """間隔楔桿轉角（相對正常位置，負＝上端往左）。"""
        L, off, want, _ = cls._tb()
        a = cls.arm(t)
        if abs(cls.lever(t)) < 1e-12:
            return 0.0
        return solve(lambda b: dist(a, cls._attp(b, off)) - L, want * 1.05, 0.5)

    @classmethod
    def pawl_x(cls, t):
        """pawl 放下時推面的 X（往左走、被導軌 76 抬起時，實際推面依抬起角略往右）。"""
        return cls._hook(cls.sb(t))

    @classmethod
    def roll(cls, t, cam=False):
        p = (cls.SHAFT[0] + cls.CAM_ARM * math.sin(cls.CAM_ARM_DIR * D), cls.SHAFT[1] - cls.CAM_ARM * math.cos(cls.CAM_ARM_DIR * D))
        return roty(p, cls.lever(t), cls.SHAFT)


# ── 10 傳送桿 ────────────────────────────────────────────────────
class DL:
    SHAFT = (5.60, 25.60)               # 傳送桿軸：立柱中孔 C
    LEVER = 15.10                       # 傳送長桿 C
    TRAVEL = P.DELIVERY_TRAVEL
    LINK = 9.88                         # 傳送連桿 C：由滑座左極限反推，滑座頭左緣要停在面板架左端止擋螺絲的端面 X −11.0（實機正面、左側照）
    Z_PIN = 40.67                       # 滑座頭銷高度
    TOP_X = SHAFT[0] + TRAVEL / 2       # 正常位置桿端 X
    CAM_ARM = 2.80
    ROLL_R = 0.75
    ROLL_Y = 3.30                       # 滾子中心 Y（凸輪 10 外帶，前側）
    GAP = 0.04                          # 凸輪退開、滑座由 pawl 扣住時的間隙
    f = staticmethod(T("delivery_return"))

    @classmethod
    @lru_cache(None)
    def _a0(cls):
        return math.degrees(math.asin((cls.TOP_X - cls.SHAFT[0]) / cls.LEVER))

    @classmethod
    @lru_cache(None)
    def head_x(cls):
        """滑座頭銷在正常位置（右端）的 X。"""
        q = roty((cls.SHAFT[0], cls.SHAFT[1] + cls.LEVER), cls._a0(), cls.SHAFT)
        return q[0] - math.sqrt(cls.LINK ** 2 - (q[1] - cls.Z_PIN) ** 2)

    @classmethod
    @lru_cache(8192)
    def angle_of(cls, left):
        """滑座離開右端的距離 left（0–12.8）→ 傳送桿轉角（相對正常位置，負＝上端往左）。"""
        if left < 1e-12:
            return 0.0

        def f(a):
            q = roty((cls.SHAFT[0], cls.SHAFT[1] + cls.LEVER), cls._a0() + a, cls.SHAFT)
            return q[0] - math.sqrt(cls.LINK ** 2 - (q[1] - cls.Z_PIN) ** 2) - (cls.head_x() - left)
        return solve(f, -70.0, 1.0)

    @classmethod
    def link_of(cls, left):
        """連桿傾角（繞 +Y，以滑座頭銷為軸，相對正常位置）。"""
        def g(l):
            q = roty((cls.SHAFT[0], cls.SHAFT[1] + cls.LEVER), cls._a0() + cls.angle_of(l), cls.SHAFT)
            return -math.degrees(math.asin((q[1] - cls.Z_PIN) / cls.LINK))
        return g(left) - g(0.0)

    @classmethod
    def left_cam(cls, t):
        """主凸輪循環中滑座離右端的距離（起點＝已送到左端）。"""
        return cls.TRAVEL * (1 - cls.f(t)) if t < 78 else 0.0

    @classmethod
    def roll_at(cls, a):
        p = (cls.SHAFT[0], cls.SHAFT[1] + cls.CAM_ARM)
        return roty(p, cls._a0() + a, cls.SHAFT)

    @classmethod
    def roll(cls, t, cam=False):
        if not cam:
            return cls.roll_at(cls.angle_of(cls.left_cam(t)))
        # 凸輪面：低段讓滾子可停在最左端而不受壓
        a = cls.angle_of(cls.TRAVEL * (1 - cls.f(t)))
        x, z = cls.roll_at(a)
        on, off = (m[0] for m in moves("delivery_return")[:2])          # 開始推、開始退開的凸輪角
        g = 0.0 if on <= t <= off else cls.GAP * cyc(min(1.0, min(abs(t - on), abs(t - off)) / 6.0))
        return x - g, z


# ── 起停：凸輪 10 上的兩個掣子與上停止桿 ─────────────────────────
class ST:
    """掣子前端壓在上停止桿 26 的尾端（重疊 1/4 吋）時離合器脫開；掣子往 −X 橫向擺開、離開停止桿後離合器接合。

    停機掣子由傳送桿滾輪推開（LMP p.102–104 Fig. 6-9…8-9）：滑座走到最左端前一刻，機器自動起動。
    安全掣子由凸輪凹面裡的緩衝柱塞推開（LMP p.241 編號 47–49）：移轉第一行程沒有走到底，機器就停。
    """
    LEVER_X = (3.6725, 4.0475)          # 上停止桿的厚度範圍 C：左面比滾輪到底時的左緣多 1/64（LMP p.104）
    FREE_X = 4.08                       # 掣子外側面平時的 X C
    HIT = 358.4                         # 停機掣子碰到停止桿的凸輪角；到 360° 壓下 1/4 吋 C
    SAFE_AT = 270.0                     # 安全掣子到停止桿的凸輪角：第一行程到底 C
    ENGAGE = P.TIMING["clutch_engage"][0][1]    # 停止桿放開到離合器咬合的秒數
    # 叉桿 BB-13（LMP Fig. 7-21 編號 35）：直立銷座在右凸輪軸支架前腳上（EP31 步驟 11）。前臂橫著往左，端柱 45 同時套著
    # 起動連接桿 E-152 與安全停機連接桿 E-406 的後叉：任何一支往後推，叉尾就把離合器凸緣往 +X 推開
    # 位置由 C52 p.126 照片的外形反算：前臂：叉臂 ＝ .85（±.03）、夾角 84–89°、前臂平行 X 軸；叉臂主幹偏在兩端連線的前臂側
    # 約 1.3–1.9 吋，正好走凸輪 10 右緣 X 6.37 與支架腹板 X 7.40 之間的空道，再往右彎到凸緣
    FORK_PIN = (8.05, 3.35)             # 直立銷 36（X, Y） C：右凸輪軸支架前腳的正前緣
    STUD = (2.04, 3.48)                 # 端柱 45 在離合器脫開時的中心（X, Y） C：立柱左外側（EP31 Fig. 2 編號 10、32、33）
    THROW = 0.28                        # 離合器凸緣的行程 C：軸承端淨空 15/32 之內（LMP p.278）；安全停機連桿推得動的上限約 .29
    BRG_END = 9.12                      # 驅動軸右軸承左端面的 X；接合時離合器凸緣右面離它 15/32 A：LMP p.278
    FLANGE = 1.25                       # 離合器凸緣（含左側套筒）的軸向長 C
    NOSE_R = 0.18                       # 叉尾圓弧半徑 C
    NOSE_X = BRG_END - 15 / 32 + THROW - FLANGE - NOSE_R    # 叉尾圓弧中心在離合器脫開時的 X 7.501（貼著套筒左端面）
    FORK_GAP = 1 / 32                   # 接合時叉尾與凸緣的間隙 B：LMP p.278
    ROD_X = (1.83, 2.25)                # 兩支連接桿的寬度範圍 C：立柱左壁 2.30 與鍋腳 1.78 之間
    ROD_Z = (22.41, 22.66)              # E-152 的厚度範圍；底面躺在叉桿前臂頂面 C
    VABAR_Z = (22.67, 22.92)            # E-406 疊在 E-152 上面（Fig. 7-21） C
    VA_RATIO = 98 / 60                  # 安全停機搖桿 E-201 的右臂／左臂 B：C52 p.22 照片的孔位

    @classmethod
    def fork(cls, r):
        """離合器脫開量 r（1＝脫開）時叉桿的轉角（度，rz）：叉尾的 X 等於凸緣端面減去間隙。"""
        u, v = cls.NOSE_X - cls.FORK_PIN[0], P.DRIVE_AXIS[0] - cls.FORK_PIN[1]
        n = math.hypot(u, v)
        return math.degrees(math.acos((u - (cls.THROW + cls.FORK_GAP) * (1 - r)) / n) - math.acos(u / n))

    @classmethod
    def stud(cls, r):
        """端柱 45 的中心（X, Y）；接合（r＝0）時在前、脫開（r＝1）時在後。"""
        return rot(cls.STUD, cls.fork(r), cls.FORK_PIN)

    @staticmethod
    def push_x(left):
        """滑座離右端 left 時，傳送滾輪左緣的 X。"""
        return DL.roll_at(DL.angle_of(left))[0] - DL.ROLL_R

    @classmethod
    def face(cls, left):
        """停機掣子外側面（滾輪高度處）的 X。"""
        return min(cls.FREE_X, cls.push_x(left))

    @classmethod
    @lru_cache(None)
    def clear_left(cls):
        """滾輪剛把掣子推離停止桿時，滑座離右端的距離。"""
        return solve(lambda q: cls.push_x(q) - cls.LEVER_X[0], DL.TRAVEL - 1.0, DL.TRAVEL)


# ── 2 分類推桿（軸沿 Y） ─────────────────────────────────────────
class SH:
    HUB = (-15.05, 34.50)               # 推桿轂軸：鑄模齒輪臂頂的立耳（EP31 #53） B：實機左側照×LINE49 (−15.24, 34.78)、左側照×前視照 (−14.62, 34.26)，±.35；原 −16.40 只有 Fig. 1 單張投影
    TOP = (-9.29, 73.33)                # 推桿在右端時長桿上端銷 (X, Z) B：三張實機照交會（C51-2 p.304 的組裝圖同一位置）
    LEVER = math.dist(HUB, TOP)         # 長扁桿兩端孔距 39.25
    STROKE = 10.40                      # 推桿滑座行程 C（S025；T17）：滑座左端走到 X −6.15，導軌左端 −5.87；桿由右傾 8.4° 擺到左傾 6.8°
    NOSE = (-12.94, 35.95)              # rider 圓頭中心（推桿在右側）：擺動時左右移 .47 吋，對稱落在凸輪 2 的面寬內 C
    NOSE_R = 0.45
    NOSE_Y = 11.0
    f = staticmethod(T("shifter"))

    @classmethod
    @lru_cache(None)
    def _a(cls):
        """右、左兩端的桿傾角（往右為正）；兩端不對稱。"""
        h = cls.TOP[0] - cls.HUB[0]
        return tuple(math.degrees(math.asin(q / cls.LEVER)) for q in (h, h - cls.STROKE))

    THIN = 1 / 32                       # 推片右止點離軌肩的距離：剛好推到最薄的字模 A（LMP p.255）
    PUSH = moves("shifter")[1][0]       # 彈簧開始把整行推進分類箱的凸輪角
    X_HOME = P.X_SHOULDER - THIN        # 推片右端面的 X（正常位置）

    @classmethod
    def x(cls, t, cam=False):
        """推片相對正常位置的位移（0＝最右，負＝往左）。

        彈簧推入時，示範行的第一個字模頂到軌肩就停，rider 離開凸輪；其餘行程由分類流程（dist）逐一補上。
        """
        s = cls.STROKE * cls.f(t)
        if t > cls.PUSH and not cam:
            s = max(s, P.LINE_W - cls.THIN)
        return -s

    @classmethod
    def angle_x(cls, x):
        """推片位移 x → 桿轉角（相對正常位置，負＝上端往左）。"""
        r, _ = cls._a()
        return math.degrees(math.asin((cls.TOP[0] - cls.HUB[0] + x) / cls.LEVER)) - r

    @classmethod
    def lever(cls, t, cam=False):
        return cls.angle_x(cls.x(t, cam))

    @classmethod
    def free(cls, t):
        """圓頭離開凸輪 2 的角度：推桿在最右端時由滑座右端的止動螺絲擋住（LMP p.245；凸輪 2 是小板，只在推桿往左的那段有輪廓），或整行頂到軌肩之後。"""
        return float(cls.f(t) <= 0 or cls.x(t) < cls.x(t, True) - 1e-9)

    @classmethod
    def top(cls, t):
        r, _ = cls._a()
        return roty((cls.HUB[0], cls.HUB[1] + cls.LEVER), r + cls.lever(t), cls.HUB)

    @classmethod
    def nose(cls, t, cam=False):
        """圓頭中心 (x, z)。"""
        return roty(cls.NOSE, cls.lever(t, cam), cls.HUB)

    @classmethod
    def roll(cls, t, cam=False):
        """在凸輪平面上的 (y, z)。"""
        return cls.NOSE_Y, cls.nose(t, cam)[1]


# ── 模盤 ─────────────────────────────────────────────────────────
mold_angle = T("mold_disk")         # 由推出位置起算，正面看逆時針為正


# ── 凸輪輪廓：滾子在凸輪座標中的包絡 ─────────────────────────────
def roll_path(roll, n=3600):
    """回傳 (β, ρ)：滾子中心在凸輪座標的方位角與半徑。"""
    th = np.arange(n) * 360.0 / n
    c = np.array([roll(float(t), cam=True) for t in th])
    y, z = c[:, 0] - AX[0], c[:, 1] - AX[1]
    return np.degrees(np.arctan2(z, y)) - th, np.hypot(y, z)


def radial_profile(roll, r, n=720, side="near", clear=0.0):
    """徑向凸輪輪廓半徑 r(β)，β=0…360 等分 n 點。side near＝滾子在外；far＝溝槽外壁。"""
    b, rho = roll_path(roll)
    beta = np.arange(n) * 360.0 / n
    out = np.empty(n)
    rr = r + (clear if side == "far" else -clear)
    for i, q in enumerate(beta):
        d = np.radians((q - b + 180) % 360 - 180)
        s = rho * np.sin(d)
        ok = (np.abs(s) < rr) & (np.cos(d) > 0)
        h = np.sqrt(rr * rr - s[ok] ** 2)
        out[i] = np.min(rho[ok] * np.cos(d[ok]) - h) if side == "near" else np.max(rho[ok] * np.cos(d[ok]) + h)
    return beta, out


def axial_profile(roll, r, rho, n=720):
    """端面凸輪（面朝 +X，滾子在前側、軸沿 Y）：半徑 rho 處的面 X(β)。"""
    th = np.arange(3600) * 0.1
    c = np.array([roll(float(t), cam=True) for t in th])
    beta = np.arange(n) * 360.0 / n
    out = np.empty(n)
    for i, q in enumerate(beta):
        az = np.radians(q + th)
        z = AX[1] + rho * np.sin(az)
        front = np.cos(az) < 0
        dz = z - c[:, 1]
        ok = front & (np.abs(dz) < r)
        out[i] = np.min(c[ok, 0] - np.sqrt(r * r - dz[ok] ** 2))
    return beta, out


CAMS = {   # 編號: (從動滾子函數, 滾子半徑, 型式)
    1: (FE.roll, FE.ROLL_R, "radial"),
    2: (SH.roll, SH.NOSE_R, "radial"),
    4: (lambda t, cam=False: JU.roll("vc", t, cam), JU.ROLL_R, "radial"),
    5: (lambda t, cam=False: JU.roll("ju", t, cam), JU.ROLL_R, "radial"),
    6: (SE.roll, SE.ROLL_R, "radial"),
    7: (PUMP.roll, PUMP.ROLL_R, "radial"),
    8: (POT.roll, POT.ROLL_R, "radial"),
    9: (MS.roll, MS.ROLL_R, "groove"),
    10: (DL.roll, DL.ROLL_R, "axial"),
    11: (TR.roll, TR.ROLL_R, "axial"),     # 凸輪 10 的內帶（面 110）
}


def free(k, t):
    """滾子依設計離開凸輪的角度（只要求不互穿）。其餘角度滾子必須貼著凸輪。"""
    if k == 10:
        a, b = moves("delivery_return")[0][0], moves("delivery_return")[1][0]
        return not a <= t <= b
    return {1: FE.free, 2: SH.free, 6: SE.free, 7: PUMP.free}.get(k, lambda _t: 0.0)(t) > 0


_ARM = {1: FE.lever, 4: lambda t: JU.lever("vc", t), 5: lambda t: JU.lever("ju", t), 6: SE.lever, 7: PUMP.lever,
        8: lambda t: POT.angle(t) + POT.lever(t), 9: MS.lever, 10: lambda t: DL.angle_of(DL.left_cam(t)), 11: TR.lever}


def _roll_rate(k, t, h=0.05):
    """滾子在凸輪角 t 純滾動時的 (世界轉速／凸輪轉速, 滾子中心, 接觸點)。平面為 (y, z)，端面凸輪為 (x, z)。

    溝槽凸輪（9）假設滾子貼著內壁；端面凸輪只看滾子平面內的速度，沿滾子軸向的滑動不計。
    """
    f, r, kind = CAMS[k]
    c = np.array(f(t))
    dc = (np.array(f(min(t + h, 360.0))) - np.array(f(max(t - h, 0.0)))) / ((min(t + h, 360.0) - max(t - h, 0.0)) * D)
    if kind == "axial":
        w = np.array([0.0, (DL if k == 10 else TR).ROLL_Y - AX[0]]) - dc
        tau = w / np.linalg.norm(w)
        n = np.array([-tau[1], tau[0]])
        n = n if n[0] < 0 else -n
        return float(np.linalg.norm(w) / (r * np.array([n[1], -n[0]]) @ tau)), c, c + r * n
    q = c - np.array(AX)
    w = np.array([-q[1], q[0]]) - dc
    tau = w / np.linalg.norm(w)
    n = np.array([-tau[1], tau[0]])
    n = n if n @ q < 0 else -n
    s = float(np.array([-n[1], n[0]]) @ tau)
    return float((np.linalg.norm(w) + r * s) / (r * s)), c, c + r * n


@lru_cache(None)
def _spin(k):
    t = np.linspace(0, 360, 1441)
    u = np.array([0.0 if free(k, float(x)) else _roll_rate(k, float(x))[0] for x in t])
    return t, np.concatenate([[0.0], np.cumsum((u[1:] + u[:-1]) / 2 * np.diff(t))])


def spin(k, t):
    """凸輪 k 的滾子相對於它的桿的自轉角（度）：貼著凸輪時純滾動，離開凸輪時停住。凸輪 2 的從動件是圓頭，不自轉。

    用法：A.drive(滾子, "rx"（凸輪 10、11 為 "ry"）, "cam", lambda t: kin.spin(k, t), np.arange(0, 361, 1.0))
    """
    a, b = _spin(k)
    return float(np.interp(t, a, b)) - (_ARM[k](float(t)) - _ARM[k](0.0))


def slip(k, h=0.02):
    """純滾動檢查：接觸點上凸輪面與滾子面在 h 度內的位移差 ÷ h（吋／度，取最大）。"""
    worst = 0.0
    for t in np.arange(1.0, 359.0, 1.7):
        if free(k, t) or free(k, t + h):
            continue
        u, c, q = _roll_rate(k, float(t))
        c1 = np.array(CAMS[k][0](float(t + h)))
        if CAMS[k][2] == "axial":
            y = (DL if k == 10 else TR).ROLL_Y
            cam = np.array([q[0], rot((y, q[1]), h, AX)[1]])
            wheel = c1 + np.array(roty(tuple(q - c), u * h, (0.0, 0.0)))
        else:
            cam = np.array(rot(tuple(q), h, AX))
            wheel = c1 + np.array(rot(tuple(q - c), u * h, (0.0, 0.0)))
        worst = max(worst, float(np.linalg.norm(cam - wheel)) / h)
    return worst


def _poly_dist(px, py, c):
    """點到折線的最短距離。"""
    ax, ay, bx, by = px[:-1], py[:-1], px[1:], py[1:]
    dx, dy = bx - ax, by - ay
    u = np.clip(((c[0] - ax) * dx + (c[1] - ay) * dy) / np.maximum(dx * dx + dy * dy, 1e-18), 0, 1)
    return float(np.min(np.hypot(ax + u * dx - c[0], ay + u * dy - c[1])))


def contact_error(k, n=1440, step=1.0):
    """回傳 (輪廓最小, 最大, 接觸區間最大誤差 mm, 發生角, 全程最深穿入 mm)。"""
    f, r, kind = CAMS[k]
    worst, at, pen = 0.0, 0.0, 0.0
    if kind == "axial":
        rho = AX[0] - (DL if k == 10 else TR).ROLL_Y
        b, p = axial_profile(f, r, rho, n)
    elif k == 6:                                          # 回升面比徑向線還倒，同一方位有兩個半徑：直接用包絡線的多邊形
        o = SE.outline()
        b, p = np.degrees(np.arctan2(o[:, 1], o[:, 0])), np.hypot(o[:, 0], o[:, 1])
    else:
        b, p = radial_profile(f, r, n)
    for t in np.arange(0, 360, step):
        c = f(float(t))
        az = np.radians(b + t)
        if kind == "axial":
            i = np.argsort((b + t + 180) % 360)            # 前側 az=180 附近連續
            i = i[np.abs((b[i] + t) % 360 - 180) < 40]
            i = i[np.argsort((b[i] + t) % 360)]
            d = _poly_dist(p[i], AX[1] + rho * np.sin(az[i]), c) - r
        else:
            x, y = AX[0] + p * np.cos(az), AX[1] + p * np.sin(az)
            d = _poly_dist(np.append(x, x[0]), np.append(y, y[0]), c) - r
        pen = min(pen, d)
        if not free(k, t) and abs(d) > worst:
            worst, at = abs(d), t
    return p.min(), p.max(), worst * 25.4, at, -pen * 25.4


def report():
    out = []

    def say(k, v):
        out.append(f"{k:34s} {v}")
    say("FE 桿角 下/正常/上", "%.2f %.2f %.2f" % tuple(FE.angle_of(s) for s in (-5.2, 0, 7.8)))
    say("FE pin Z 下/上", "%.2f %.2f" % (FE.pin(40)[1], FE.pin(270)[1]))
    say("JU 桿角 0/1", "%.3f %.3f" % (JU.angle_of(0), JU.angle_of(1)))
    say("SE 擺角、臂長、連桿長", "%.2f %.2f %.3f" % (SE.SWING, SE.R, SE.L))
    say("SE 連桿相對角 下/通道口/止動", "%.2f %.2f %.2f" % (SE.at(SE.SWING)[1], SE._k()[3], SE._k()[5]))
    say("SE 連桿長誤差", "%.1e" % max(abs(dist(SE.at(a)[0], rot(SE.TOP, a, SE.PIVOT)) - SE.L) for a in np.arange(0, SE.SWING, .1)))
    say("POT 擺角", "%.3f；鍋桿 %.3f" % (POT.BACK, POT.LEV_FREE))
    say("PUMP 桿角 1", "%.3f" % PUMP.angle_of(1))
    say("柱塞下降/傾角 @0,140,160", " ".join("%.3f/%.2f" % PUMP.plunger(t) for t in (0, 133, 160)))
    say("MS 桿角", "%.3f %.3f" % (MS.lever(0), MS.lever(150)))
    say("EJ 桿角、滑座行程、停止角、回位角", "%.3f %.3f %.2f %.2f" % (EJ.a_max(), EJ.slide(325), EJ.off(), EJ.home()))
    say("EJ 凸塊尖端半徑 推/回", "%.3f %.3f" % (EJ.tip(), EJ.tip_back()))
    say("EJ 凸塊方位", "%.2f %.2f" % (EJ.lug() % 360, EJ.lug_back() % 360))
    say("EJ nose ρ 起/訖", "%.3f %.3f" % (dist(EJ.NOSE0, AX), dist(rot(EJ.NOSE0, EJ.a_max(), EJ.PIVOT), AX)))
    say("EJ shoe ρ 訖/起", "%.3f %.3f" % (dist(rot(EJ.SHOE0, EJ.a_max(), EJ.PIVOT), AX), dist(EJ.SHOE0, AX)))
    c1, c2 = TR.STEP[0][1], TR.STEP[2][1]               # 第一、第二行程的終點
    say("TR 桿角 max、連桿長", "%.2f %.3f" % (TR.lever(c2), TR.LINK()))
    say("TR 螺旋扣長、偏移、sb 角、短臂長", "%.3f %.3f %.3f %.3f" % TR._tb())
    say("TR 手指/pawl 推面 第一行程、最近", "%.3f/%.3f %.3f/%.3f" % (P.X_TRF_FINGER + TR.s(c1), TR.pawl_x(c1), P.X_TRF_FINGER + TR.s(c2), TR.pawl_x(c2)))
    say("DL 桿角 max、頭 X", "%.2f %.3f" % (DL.angle_of(DL.TRAVEL), DL.head_x()))
    say("ST 滾輪左緣 右端/左端、放開時", "%.3f/%.4f 離左端 %.3f" % (ST.push_x(0.0), ST.push_x(DL.TRAVEL), DL.TRAVEL - ST.clear_left()))
    say("ST 叉桿轉角、端柱 接合→脫開", "%.3f 度 (%.4f, %.4f)→(%.4f, %.4f)" % (ST.fork(0.0), *ST.stud(0.0), *ST.stud(1.0)))
    say("SH 桿角、圓頭 Z", "%.2f %.3f→%.3f" % (SH.lever(325), SH.nose(0)[1], SH.nose(325)[1]))
    for k, (f, r, kind) in CAMS.items():
        lo, hi, worst, at, pen = contact_error(k)
        unit = "端面 X" if kind == "axial" else "半徑"
        say(f"凸輪 {k} {unit} min/max", "%.3f %.3f 接觸誤差 %.4f mm @%.0f；最深穿入 %.4f mm" % (lo, hi, worst, at, pen))
    return "\n".join(out)


if __name__ == "__main__":
    print(report())
