"""字模、間隔楔、鉛條，以及所有齒軌共用的 V 口齒形（單位：吋）。

字模的局部座標（所有路徑、機構模組都用同一套）
- 原點：字模底面、+X 面、前後中央。x 朝右（行的方向）、y 朝後（鑄字邊在 y＝+.281）、z 朝上。
- 字模身 x ∈ [−w, 0]；兩耳與 +X 面齊平，x ∈ [−e, 0]（星輪、分類箱軌肩、螺桿都推這一面或耳的對面）。
- 齒：第 1 齒在最上緣，每層 .050。齒下緣為 45 度斜面，掛在軌肋的斜面上；齒頂面為水平。

齒形尺寸由 Wikimedia Commons「Linotype matrix teeth colored」放大圖與 LMP Fig. 6-18 剖面量得（B）；
層距 .050、夾角 64 度、齒數 7、最下層齒尖距 1/32 為原廠資料（A）。
"""
import math
import os

import numpy as np

from . import geom as g
from . import params as P

# ── V 口齒形 ─────────────────────────────────────────────────────
N = P.N_TEETH
TOOTH = 0.022                   # 齒的凸出量 B
TIP = 0.015                     # 齒尖直立面高 B
STEP = P.V_PITCH * math.tan(math.radians(P.V_HALF_ANGLE))       # 每層向內收 .0312
TIP7 = P.V_TIP_GAP / 2          # 最下層齒尖的半寬
SIDE = 0.004                    # 軌肋與齒根、軌腹板與齒尖的側向間隙 C
HANG = 0.0004                   # 掛著時斜面之間的間隙（視為接觸）
V_BOT = P.MAT_H - P.V_DEPTH     # V 口底 z ＝ .89


def tip(k):
    """第 k 層（1＝最上）齒尖的半寬。"""
    return TIP7 + (N - k) * STEP


def root(k):
    return tip(k) + TOOTH


def level(k):
    """第 k 層頂面的 z。"""
    return P.MAT_H - (k - 1) * P.V_PITCH


def notch_side(keep):
    """V 口右側（+y）輪廓，由上往下的 (y, z) 點列；keep[k−1] 為真表示第 k 齒存在。"""
    out = []
    for k in range(1, N + 1):
        z, z1 = level(k), level(k) - P.V_PITCH
        if k == N:
            z1 = V_BOT
        if keep[k - 1]:
            out += [(tip(k), z), (tip(k), z - TIP), (root(k), z - TIP - TOOTH), (root(k), z1)]
        else:
            out += [(root(k), z), (root(k), z1)]
    return out


def outline(keep, ears, ch=0.006):
    """字模外形（y, z），逆時針。ears＝False 時只有字模身（寬 .562）。"""
    B, E, H = P.MAT_BODY / 2, P.MAT_EARS / 2, P.MAT_H
    nr = notch_side(keep)
    top = [(B if not ears else E, H)]
    if ears:
        right = [(0, 0), (E - ch, 0), (E, ch), (E, P.MAT_LEAR - ch), (E - ch, P.MAT_LEAR), (B, P.MAT_LEAR),
                 (B, H - P.MAT_UEAR), (E - ch, H - P.MAT_UEAR), (E, H - P.MAT_UEAR + ch), (E, H - ch), (E - ch, H)]
    else:
        right = [(0, 0), (B - ch, 0), (B, ch), (B, H - ch), (B - ch, H)]
    del top
    half = right + nr
    left = [(-y, z) for y, z in half[::-1]]
    pts = half + [q for q in left if q != (-0.0, 0) and q != (0, 0)]
    out = []
    for q in pts:
        if not out or abs(out[-1][0] - q[0]) + abs(out[-1][1] - q[1]) > 1e-9:
            out.append((float(q[0]), float(q[1])))
    return out


# ── 齒軌（分類器梁、分類箱梁、第二升降齒條共用） ─────────────────
def rail_core(top=None, web=None):
    """齒軌腹板的截面（y, z），座標與掛在上面的字模相同。top：往上延伸到的 z；web：頂部半寬。"""
    top = P.MAT_H + 0.02 if top is None else top
    r = [(0.0, level(N) - P.V_PITCH + 0.004)]
    for k in range(N, 0, -1):
        w = tip(k) - SIDE
        r += [(w, r[-1][1] if k == N else level(k) - P.V_PITCH + 0.004),
              (w, level(k) + (0.004 if k > 1 else 0.0))]
    if web is not None:
        r += [(web, level(1) + 0.004), (web, top)]
    else:
        r += [(r[-1][0], top)]
    r = r[1:]
    pts = r + [(-y, z) for y, z in r[::-1]]
    return g.ccw(_dedupe(pts))


def rail_rib(k, side=1):
    """第 k 層軌肋的截面（y, z）。side＝+1 後側、−1 前側。內端埋入腹板 .01。"""
    z = level(k)
    yi = tip(k) - SIDE - 0.010
    yo = root(k) - SIDE
    p = [(yi, z - P.V_PITCH + 0.004), (yo, z - P.V_PITCH + 0.004), (yo, z - TIP - (yo - tip(k)) - HANG),
         (tip(k), z - TIP - HANG), (yi, z - TIP - HANG)]
    return g.ccw([(side * y, zz) for y, zz in p])


def drop_x(ch):
    """分類器梁上第 ch 槽的起點（前一槽軌肋的切斷處）：字模左面過了這裡就失去支撐。"""
    return P.ch_x_up(ch) - P.CH_PITCH_UP / 2


def rail_spans(x0, x1):
    """分類器梁各層軌肋存在的 X 區間 {k: [(a, b), …]}。

    梁頭 x0 到第 0 槽起點為全齒；第 n 槽範圍內切掉槽道 n 的字模所保留的齒；第 90 槽之後恢復全齒（異體字送到末端的 pi 管）。
    """
    out = {}
    for k in range(1, N + 1):
        seg = [(x0, drop_x(0))]
        for ch in range(P.CH_N):
            code = (ch + 2) >> (k - 1) & 1
            if not code:
                seg.append((drop_x(ch), drop_x(ch) + P.CH_PITCH_UP))
        seg.append((drop_x(P.CH_N), x1))
        m = []
        for a, b in seg:
            if b - a < 1e-9:
                continue
            if m and abs(m[-1][1] - a) < 1e-9:
                m[-1][1] = b
            else:
                m.append([a, b])
        out[k] = [tuple(v) for v in m]
    return out


def _dedupe(pts):
    out = []
    for q in pts:
        if not out or math.hypot(out[-1][0] - q[0], out[-1][1] - q[1]) > 1e-9:
            out.append(q)
    if math.hypot(out[0][0] - out[-1][0], out[0][1] - out[-1][1]) < 1e-9:
        out.pop()
    return out


# ── 字形 ─────────────────────────────────────────────────────────
FONTS = ["/System/Library/Fonts/Supplemental/Georgia.ttf",
         "/System/Library/Fonts/Supplemental/Times New Roman.ttf"]
CAP_PT = 6.8                    # 10 點字的大寫高（點） C
GLYPH = {"lq": "‘", "rq": "’", "rule": "_", "emdash": "—", "oe": "Œ", "ae": "Æ", "emldr": "··", "enldr": "·",
         "emsp": "", "figsp": "", "thin": ""}
_GLY = {}


def font():
    return next((f for f in FONTS if os.path.exists(f)), None)


def glyph(name, width):
    """字元的扁平實體：文字右＝+x、上＝+y、厚 1（z 0–1）；字寬方向置中在 0，基線 y＝0。空白類字元回傳 None。"""
    s = GLYPH.get(name, name)
    if not s:
        return None
    key = (s, round(width, 4))
    if key not in _GLY:
        f = font()
        cap = g.text_mesh("H", 1.0, 1.0, f, 2).v[:, 1].max()
        m = g.text_mesh(s, CAP_PT * P.POINT / cap, 1.0, f, 2)
        if not len(m.v):
            _GLY[key] = None
        else:
            v = m.v.copy()
            w = np.ptp(v[:, 0])
            room = width - 0.006
            if w > room:
                v[:, 0] = v[:, 0].min() + (v[:, 0] - v[:, 0].min()) * room / w
            v[:, 0] -= (v[:, 0].min() + v[:, 0].max()) / 2
            _GLY[key] = g.Mesh(v, m.f, m.m)
    m = _GLY[key]
    return m.copy() if m is not None else None


TOP_GAP = 0.8 * P.POINT         # 固定邊到大寫字母頂端 C
Z_BASE = P.MAT_CONST + TOP_GAP + CAP_PT * P.POINT       # 上位字的基線（字母頂朝下，貼近鑄模固定邊）


def face_glyph(name, width, y0, y1, z=Z_BASE, xc=0.0):
    """鑄字面上的字：文字右＝+x、文字上＝−z，由 y0 擠到 y1。

    固定邊在下方，因此大寫字母的頂端朝下；從後方（鑄字邊）看是正讀，倒置 180 度，鑄出的鉛條就是鏡像字。
    """
    m = glyph(name, width)
    if m is None:
        return None
    v = m.v
    lo, hi = min(y0, y1), max(y0, y1)
    out = np.stack([v[:, 0] + xc, lo + (hi - lo) * v[:, 2], z - v[:, 1]], 1)
    q = g.Mesh(out, m.f, m.m)
    return q if g.signed_volume(q) > 0 else q.flip()


def matrix_mesh(ch, keep=None, text=True):
    """第 ch 槽的字模（局部座標）。材質 0＝黃銅、1＝參考字墨色。"""
    keep = P.teeth_of(ch) if keep is None else keep
    w, e = P.mat_w(ch), P.ear_t(ch)
    tag = f"mat5 {ch} {keep} {w:.5f} {e:.4f} {text}"

    def run():
        B = P.MAT_BODY / 2
        body = g.ex("x", outline(keep, False), -w, 0)
        ears = g.ex("x", outline(keep, True), -e, 0)
        m = g.union(body, ears) if w - e > 1e-6 else ears
        cut = []
        if w > 1 / 32 + 0.004:         # V 口下方的分類箱梁尖溝：右側留 1/32（A）
            cut.append(g.box(-w - 1, -1 / 32, -0.0165, 0.0165, V_BOT - 0.5, V_BOT + 0.05))
        cut.append(g.box(-w - 1, 1, 0.020, 0.057, -1, 0.073))           # 字體槽（font slot）
        if text:
            c = P.CHANNELS[ch][0]
            for z in (Z_BASE, Z_BASE - P.MAT_TWO_LETTER):
                q = face_glyph(c, w, B - P.MAT_CHAR_DEPTH, B + 0.02, z, -w / 2)
                if q is not None:
                    cut.append(q)
        m = g.boolean(m, cut)
        if text:
            c = P.CHANNELS[ch][0]
            q = glyph(c, w)
            if q is not None:           # 參考邊（前側）刻字：正面看為正讀
                v = q.v
                r = g.Mesh(np.stack([v[:, 0] - w / 2, -B - 0.02 + 0.026 * v[:, 2], 0.52 + v[:, 1]], 1), q.f, [1] * len(q.f))
                r = r if g.signed_volume(r) > 0 else r.flip()
                m = g.boolean(m, [r])
        return m
    return g.cached(tag, [], run)


# ── 間隔楔：短套片（局部原點同字模）與長楔 ───────────────────────
BAND_SLV_T = 0.0145             # 套片厚 C
BAND_TAPER = (P.BAND_T[1] - P.BAND_T[0]) / P.BAND_RISE


def wedge_t(d):
    """長楔在套片底端以下 d 處（楔在最低位置時量）的厚度。上升 h 後，行內厚度＝套片＋wedge_t(h)。"""
    return P.BAND_T[0] - BAND_SLV_T + BAND_TAPER * d


def band_t(h):
    """長楔上升 h 時整支間隔楔在行內的厚度。"""
    return P.BAND_T[0] + BAND_TAPER * h


def sleeve_mesh():
    """短套片：平面朝右（x＝0），內面沿楔的斜度；上端兩側有耳，中央 V 缺口讓開第二升降齒條。"""
    H, E, B, N2 = P.BAND_SLEEVE, P.BAND_EARS / 2, P.MAT_BODY / 2, 0.34
    r = [(0, 0), (B - 0.05, 0), (B, 0.05), (B, 0.90), (N2, 0.95), (N2, H - P.BAND_EAR_H), (E, H - P.BAND_EAR_H), (E, H),
         (0.225, H), (0.085, 0.76), (0.0, 0.73)]
    pts = _dedupe(r + [(-y, z) for y, z in r[::-1] if y > 0])
    return g.ex("x", pts, -BAND_SLV_T, 0)


def wedge_mesh():
    """長楔：厚度由上往下漸增；底端圓頭開槽（跨在通道下軌上），前後邊由套片的平面定位。

    局部原點同套片（楔在最低位置）。左面為斜面，右面貼住套片（或在套片範圍外與套片外面齊平）。
    """
    W, zb, zt = P.BAND_W / 2, -P.BAND_DOWN, P.BAND_L - P.BAND_DOWN
    r = 0.20
    pts = [(0.05, zb), (W - r, zb)] + g.arc(W - r, zb + r, r, -90, 0, 6)[1:] + \
          [(W, zt - 0.14), (0.20, zt - 0.10), (0.16, zt), (0.0, zt)]
    slot = [(0.0, zb + 0.36), (0.035, zb + 0.35), (0.05, zb + 0.32)]
    half = slot + pts
    prof = _dedupe(half + [(-y, z) for y, z in half[::-1] if y > 1e-9])
    m = g.ex("x", prof, -1.0, -BAND_SLV_T)
    # 楔面：x_左 = −(套片厚 + wedge_t(d))，d 為最低位置時低於套片中段的距離
    n = 24
    zs = np.linspace(zb - 0.1, zt + 0.1, n)
    face = [(-(BAND_SLV_T + max(0.012, wedge_t(P.BAND_SLEEVE / 2 - z - P.BAND_SLEEVE / 2 + 0.0))), z) for z in zs]
    poly = [(-2.0, zs[0])] + face + [(-2.0, zs[-1])]
    cutter = g.extrude([(x, z) for x, z in poly], -1, 1).xf(np.array([[1, 0, 0], [0, 0, 1], [0, 1, 0]], float))
    if g.signed_volume(cutter) < 0:
        cutter = cutter.flip()
    win = g.box(-2, 1, -0.077, 0.077, -0.30, 1.35)      # 中央長窗（LMP Fig. 7-1）
    return g.boolean(m, [cutter, win])


# ── 鉛條 ─────────────────────────────────────────────────────────
def slug_mesh(width=None, base_extra=0.0, rib_extra=0.0):
    """鉛條（世界座標、鑄造位置）：右端 X_RJAW，字面朝前，固定邊在下。

    base_extra：背刀修整前多出的底部；rib_extra：右側刀修整前肋條多出的厚度。
    """
    W = P.MEASURE if width is None else width
    x1, x0 = P.X_RJAW, P.X_RJAW - W
    y0, y1 = P.Y_FACE, P.Y_FACE + P.MOLD_T + base_extra
    z0, z1 = P.Z_CONST, P.Z_CONST + P.SLUG_T
    m = [g.box(x0, x1, y0, y1, z0, z1 - 0.012)]
    n = max(3, int(W / 0.17))
    for i in range(n):          # 蓋側的直肋：由鑄模蓋的淺槽鑄出，修刀切到定厚
        a = x0 + (i + 0.18) * W / n
        m.append(g.box(a, a + 0.64 * W / n, y0 + 0.055, y1 - 0.03, z1 - 0.02, z1 + rib_extra))
    m.append(g.box(x0, x1, y0, y0 + 0.075, z1 - 0.02, z1))
    q = g.union(*m)
    x = x0
    for c, ch in zip(P.DEMO_TEXT, P.DEMO_CHANNELS):
        w = P.BAND_JUST if ch is None else P.mat_w(ch)
        if ch is not None:
            f = face_glyph(c, w, y0 - P.MAT_CHAR_DEPTH, y0 + 0.01, P.Z_CAST + Z_BASE, x + w / 2)
            q = g.union(q, f)
        x += w
    return q


def report():
    s = []
    for k in range(1, N + 1):
        s.append(f"層 {k}: z {level(k):.3f} 齒尖 {tip(k):.4f} 齒根 {root(k):.4f}")
    s.append("字模寬：" + " ".join(f"{P.CHANNELS[c][0]}{P.mat_w(c):.4f}" for c in range(61, 73)))
    sp = rail_spans(9.0, 33.0)
    s.append("軌肋段數：" + " ".join(f"{k}:{len(v)}" for k, v in sp.items()))
    return "\n".join(s)


if __name__ == "__main__":
    print(report())
