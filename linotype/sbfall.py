"""間隔楔由盒中放開之後，經星輪落到行尾的路徑（X–Z 平面）。

LMP p.87：間隔楔在落道裡垂直落下，直接落在星輪上。落道在星輪軸右上方（照片量測，research/notes/14），所以依序是
1 落道裡自由落下，尾端落進星輪兩臂之間；
2 星輪把尾端帶過頂端往左，尾端抵到行尾字模的右面；
3 後面那支臂抵著長楔右面把它推正，長楔沿行尾繼續落下，耳坐到升降架軌上。
臂被長楔擋住時，小齒輪與摩擦片之間打滑（LMP Fig. 1-5），總共落後整數格，後面各件與星輪的相位不變。

尾端的高度由星輪外形與長楔斷面解出；時間、摩擦與傾角曲線查不到（C）。只用 numpy；
`python -m linotype.sbfall` 印出全程並檢查每一刻都不相交。
"""
import math
from functools import lru_cache

import numpy as np

from . import params as P

D = math.pi / 180
G = 386.0886                    # 吋／秒²
W = P.STAR_RPM * 6.0            # 星輪角速度，度／秒

# 星輪一支臂的外形（半徑、相對臂中心的角度；逆時針為正）：臂往前彎成勺形
ARM = ((.20, -28), (.29, -8), (.36, 0), (.398, 4.6), (P.STAR[2] - .001, 0), (.42, 10), (.33, 20), (.22, 38))

LANE = 11.195                   # 落道中套片右面的 X B：照片（notes/14）
SEAT = P.X_LINE_ASM + P.BAND_T[0]       # 坐到軌上時套片右面的 X：左面貼著行尾
PUSH = math.degrees(math.acos((SEAT - P.STAR[0]) / P.STAR[2]))      # 坐定時抵住套片右面的臂角
SLIP = 180.0                    # 總共打滑的角度 C：落下的加速度要小於重力，取最小的整數格
T_LAND = 0.0                    # 尾端落到谷底時，右邊那支臂（之後推它入行的那支）的角度 C：這時尾端剛好與左邊那支臂錯開
T_CARRY = 38.0                  # 臂走到這裡，尾端被帶到最高；之後失去支撐往下掉
UP = .072                       # 由 T_CARRY 起算，整支推正的時刻（秒） C
GAP = .003                      # 尾端與星輪之間留的間隙

_TB, _EZ, _DN = P.BAND_RIGHT, P.BAND_SLEEVE, P.BAND_DOWN
BAND = np.array([(-P.BAND_T[0], -_DN), (_TB, -_DN), (-P.BAND_SLV_T, 0.0), (0.0, 0.0), (0.0, _EZ), (-P.BAND_T[0], _EZ)])     # 側面外形，參考點＝套片右下角
_X0 = P.X_LINE_ASM + .001       # 尾端左下角靠住行尾字模的位置
TILT_MAX = math.degrees(math.asin((LANE - _X0 - P.BAND_T[0] * .989) / (_EZ + _DN)))     # 耳在落道、尾在行尾時的傾角 8.6
# 臂角 → 傾角（下端偏左，度）：每個臂角下，尾端夾在前後兩臂之間能站的範圍取中
TILT = ((0, 0), (9, 0), (16, .6), (20, 1.15), (24, 1.6), (28, 1.95), (32, 2.25), (38, 2.75), (44, 3.32), (50, 4.15), (56, 5.2), (62, 6.3), (68, 7.3), (74, 8.0),
        (80, TILT_MAX - .12), (86, TILT_MAX))


def _slopes(p):
    """保單調的三次內插斜率（Fritsch–Carlson）。"""
    x, y = np.array(p, float).T
    h, d = np.diff(x), np.diff(y) / np.diff(x)
    m = np.zeros(len(x))
    for i in range(1, len(x) - 1):
        if d[i - 1] * d[i] > 0:
            a, b = 2 * h[i] + h[i - 1], h[i] + 2 * h[i - 1]
            m[i] = (a + b) / (a / d[i - 1] + b / d[i])
    return x, y, m


_TX, _TY, _TM = _slopes(TILT)


def tilt_of(a):
    """臂角 a（T_LAND 起）時的傾角。"""
    a = min(max(a, _TX[0]), _TX[-1])
    i = min(int(np.searchsorted(_TX, a, "right")) - 1, len(_TX) - 2)
    h = _TX[i + 1] - _TX[i]
    u = (a - _TX[i]) / h
    return float((2 * u ** 3 - 3 * u ** 2 + 1) * _TY[i] + (u ** 3 - 2 * u ** 2 + u) * h * _TM[i] + (3 * u ** 2 - 2 * u ** 3) * _TY[i + 1] + (u ** 3 - u ** 2) * h * _TM[i + 1])


def outline(a):
    """第一支臂在 a 度時星輪的外形。"""
    return np.array([(P.STAR[0] + r * math.cos((a + 90 * k + q) * D), P.STAR[1] + r * math.sin((a + 90 * k + q) * D))
                     for k in range(P.STAR_ARMS) for r, q in ARM])


def body(x, z, t):
    """參考點 (x, z)、下端偏左 t 度時的長楔外形。"""
    c, s = math.cos(t * D), math.sin(t * D)
    return np.stack([x + BAND[:, 0] * c + BAND[:, 1] * s, z - BAND[:, 0] * s + BAND[:, 1] * c], 1)


def _edge(poly, u, i, top):
    """多邊形在座標 i ＝ u 處，另一座標的最大（top）或最小值；沒有交點為 ∓inf。"""
    p, q = poly, np.roll(poly, -1, 0)
    a, b = p[:, i][:, None], q[:, i][:, None]
    with np.errstate(divide="ignore", invalid="ignore"):
        k = (u - a) / (b - a)
        v = p[:, 1 - i][:, None] + k * (q[:, 1 - i] - p[:, 1 - i])[:, None]
        ok = (k >= 0) & (k <= 1)
    return np.where(ok, v, -np.inf).max(0) if top else np.where(ok, v, np.inf).min(0)


def _both(a, b, i):
    """兩個多邊形在座標 i 上共同範圍內的取樣點。"""
    lo, hi = max(a[:, i].min(), b[:, i].min()), min(a[:, i].max(), b[:, i].max())
    if hi <= lo:
        return np.empty(0)
    u = np.concatenate([np.linspace(lo, hi, 90), a[:, i], b[:, i]])
    return u[(u >= lo) & (u <= hi)]


def above(b, s):
    """長楔整支在星輪上方時的最小鉛直間隙（負＝相交）；沒有共同範圍為 inf。"""
    u = _both(b, s, 0)
    return float((_edge(b, u, 0, False) - _edge(s, u, 0, True)).min()) if len(u) else math.inf


def beside(b, s):
    """長楔整支在星輪左方時的最小水平間隙。"""
    u = _both(b, s, 1)
    return float((_edge(s, u, 1, False) - _edge(b, u, 1, True)).min()) if len(u) else math.inf


def gap(x, z, t, a):
    """這個姿態與星輪（臂角 a）的間隙，取上方、左方兩種分開方式中較大者。"""
    b, s = body(x, z, t), outline(a)
    return max(above(b, s), beside(b, s))


def lane_x(t):
    """傾角 t、耳的右面還靠在落道右側時，參考點的 X。"""
    return LANE - _EZ * math.sin(t * D)


def wall_x(t):
    """傾角 t、尾端左下角靠在行尾字模右面時，參考點的 X。"""
    return _X0 + P.BAND_T[0] * math.cos(t * D) + _DN * math.sin(t * D)


def rest(a):
    """臂角 a 時尾端貼著谷底的參考高度。"""
    t = tilt_of(a)
    return GAP - above(body(lane_x(t), 0.0, t), outline(a))


class Fall:
    """由高度 z0 放開。r 為放開後的秒數；t1 落到星輪、t2 帶到最高、t3 推正、t4 耳坐到軌上。"""

    def __init__(self, z0):
        self.z0, self.zl, self.zc = z0, rest(T_LAND), rest(T_CARRY)
        self.t1 = math.sqrt(2 * (z0 - self.zl) / G)
        self.t2 = self.t1 + (T_CARRY - T_LAND) / W
        self.t3 = self.t2 + UP
        self.t4 = self.t2 + (PUSH - T_CARRY + SLIP) / W
        self.lean = (_TX[-1] - T_CARRY) / W                 # t2 之後多久尾端抵到行尾
        self.acc = 2 * (self.zc - P.Z_ASM) / (self.t4 - self.t2) ** 2
        if self.acc > G:
            raise ValueError(f"間隔楔落下的加速度 {self.acc / G:.2f} g 超過重力")
        self._star()

    def pose(self, r):
        """放開後 r 秒的 (x, z, 傾角)。"""
        if r <= self.t1:
            return LANE, self.z0 - G * max(r, 0.0) ** 2 / 2, 0.0
        a = T_LAND + W * (r - self.t1)
        if r <= self.t2:
            t = tilt_of(a)
            return lane_x(t), rest(a), t
        s = min(r, self.t4) - self.t2
        z = self.zc - self.acc * s * s / 2
        if s <= self.lean:
            t = tilt_of(a)
            return lane_x(t), z, t
        if s >= UP:
            return SEAT, z, 0.0
        u = (s - self.lean) / (UP - self.lean)
        t = TILT_MAX * (1 - u) ** 2 * (1 + 2 * u)
        return min(wall_x(t), lane_x(t)) if u < 1 else SEAT, z, t

    def _star(self, dt=5e-4):
        """逐步轉星輪：能轉就以全速轉，被長楔擋住就停在接觸的地方。"""
        n = int(math.ceil((self.t4 - self.t2) / dt))
        ts = np.linspace(self.t2, self.t4, n + 1)
        a, out = T_CARRY, [T_CARRY]
        for r in ts[1:]:
            p = self.pose(r)
            lo, hi = a, min(a + W * (ts[1] - ts[0]), PUSH)
            if gap(*p, hi) >= 0:
                a = hi
            else:
                while gap(*p, lo) < 0 and lo > a - 8:       # 套片下緣把臂往回推（打滑）
                    lo -= .1
                for _ in range(24):
                    m = (lo + hi) / 2
                    lo, hi = (m, hi) if gap(*p, m) >= 0 else (lo, m)
                a = lo
            out.append(a)
        self.ts, self.arm = ts, np.array(out)

    def star(self, r):
        """放開後 r 秒，推它入行那支臂的角度；t4 之後由 PUSH 起等速。"""
        if r <= self.t2:
            return T_LAND + W * (r - self.t1)
        if r >= self.t4:
            return PUSH + W * (r - self.t4)
        return float(np.interp(r, self.ts, self.arm))

    def slip(self, r):
        """星輪落後傳動齒輪的角度（≤ 0）。"""
        return 0.0 if r <= self.t2 else -SLIP if r >= self.t4 else min(0.0, self.star(r) - (T_LAND + W * (r - self.t1)))

    def knots(self):
        """取樣時刻（放開後的秒數）：各段的轉折與段內等距點。"""
        return np.concatenate([[0.0, self.t1, self.t2, self.t2 + self.lean, self.t3, self.t4], np.linspace(self.t1, self.t2, 21), np.linspace(self.t2, self.t4, 97)])


@lru_cache(None)
def fall(z0):
    return Fall(z0)


def report(z0, step=.0005):
    f = fall(z0)
    out = ["放開高 %.3f；落到星輪 %.4f、最高 %.4f、推正 %.4f、坐定 %.4f 秒；加速度 %.2f g；坐定時臂 %.1f 度、共打滑 %.0f 度" % (
        f.z0, f.t1, f.t2, f.t3, f.t4, f.acc / G, PUSH, SLIP)]
    worst, back = (math.inf, 0), 0.0
    last = None
    for r in np.arange(f.t1 - .012, f.t4 + step / 2, step):
        x, z, t = f.pose(r)
        a = f.star(r)
        b = body(x, z, t)
        side = b[0, 0] - P.X_LINE_ASM if b[0, 1] < P.Z_ASM + P.MAT_H else math.inf
        worst = min(worst, (min(gap(x, z, t, a), side), r))
        back = max(back, (last or a) - a)
        last = a
    out.append("與星輪、行尾字模的最小間隙 %.4f 吋（%.4f 秒）；臂最多被往回推 %.2f 度" % (*worst, back))
    return "\n".join(out)


if __name__ == "__main__":
    from . import path
    print(report(path.SB_Z0 + path.SB_LIFT))
