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


def release(keep, w, x0):
    """留有 keep 這些齒、厚 w 的字模沿分類軌往右走，由右面 X＝x0 起，第一個「沒有任何一個齒還壓在軌肋上」的右面 X。

    只看齒和肋的位置，不看槽號；一直有肋托著（走到末端的雜字滑槽）就回傳 None。
    """
    spans = [s for k, v in rail_spans(x0 - w, math.inf).items() if keep[k - 1] for s in v]
    free = lambda x: not any(a < x - 1e-9 and b > x - w + 1e-9 for a, b in spans)
    return next((x for x in sorted({x0} | {b + w for _, b in spans if b + w > x0}) if x < math.inf and free(x)), None)


def slot_at(x):
    """左面在 x 的字模對著第幾槽。"""
    return next((ch for ch in range(P.CH_N) if abs(x - drop_x(ch)) < 1e-6), None)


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
GLYPH = {"lq": "‘", "rq": "’", "rule": "_", "emdash": "—", "oe": "œ", "ae": "æ", "emldr": "··", "enldr": "·",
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
# 套片右面 x＝0；長楔在最低位置時左面 x＝−.0375，兩面都垂直。中間共用的斜面 x＝band_in(z)：套片往下漸薄、長楔往下漸厚。
# 長楔上升 h 時沿斜面滑動，同時往左移 BAND_TAPER·h：左面仍然垂直，整支厚度變成 band_t(h)。
WIN = (0.115, -1.40, 0.595)     # 長楔中央窗：半寬、下緣、上緣 B：LMP Fig. 1-6、7-1
TONGUE = (0.100, 0.012)         # 套片背面鳩尾榫：半寬、凸出量 C（INT p.3「套片以鳩尾滑在長楔的槽內」）
PIN = (0.545, 0.050)            # 停止銷 J-180：高度、半徑 C；窗的上緣掛在銷上，長楔就不會掉出套片


def band_in(z):
    """套片內面（＝長楔在最低位置時的右面）在高度 z 的 x。"""
    return -(P.BAND_SLV_T + P.BAND_TAPER * z)


def band_t(h):
    """長楔上升 h 時整支間隔楔在行內的厚度。"""
    return P.BAND_T[0] + P.BAND_TAPER * h


def _shear(m):
    """(到斜面的距離, y, z) → 局部座標：沿斜面方向剪切。"""
    v = m.v.copy()
    v[:, 0] += [band_in(z) for z in v[:, 2]]
    return g.Mesh(v, m.f, m.m)


def _mirror(half):
    return _dedupe(half + [(-y, z) for y, z in half[::-1] if y > 1e-9])


def sleeve_mesh():
    """短套片：右面平、內面沿斜面漸厚，上端兩臂伸出耳，中央 V 缺口讓開第二升降齒條；背面有鳩尾榫與停止銷。"""
    H, E, B = P.BAND_SLEEVE, P.BAND_EARS / 2, P.BAND_W / 2
    ze = H - P.BAND_EAR_H                                       # 耳底
    zc = (P.BAND_EAR_T - P.BAND_SLV_T) / P.BAND_TAPER           # 往上厚到 BAND_EAR_T 為止
    low = [(B * k / 8, 0.08 * (k / 8) ** 2) for k in range(9)]  # 底緣中央略低
    half = low + [(B, .987), (.364, 1.108), (.364, ze), (E, ze), (E, H), (.233, H), (.233, 1.108), (.036, .839), (0, .839)]
    m = g.ex("x", _mirror(half), -.2, 0)
    m = g.cut(m, g.ex("y", g.ccw([(-1, -.1), (band_in(-.1), -.1), (-P.BAND_EAR_T, zc), (-P.BAND_EAR_T, H + .1), (-1, H + .1)]), -1, 1))
    w, d = TONGUE
    t = _shear(g.ex("z", g.ccw([(.004, -w + d), (-d, -w), (-d, w), (.004, w - d)]), .05, .52))      # 根部較窄的鳩尾
    z, r = PIN
    pin = g.cyl((-P.BAND_T[0] + .0005, 0, z), (-.004, 0, z), r, 24)
    m = g.union(m, t, pin)
    head = g.cut(g.cyl((-.0025, 0, z), (.01, 0, z), r, 24), g.cyl((-.01, 0, z), (.02, 0, z), r - .005, 24))      # 銷頭與套片右面磨平，只留一圈細縫
    return g.cut(m, head)


def wedge_mesh():
    """長楔：往下漸厚；中央窗容納套片的榫與停止銷，窗以下是只開在右面的淺槽，底端的槽跨在通道下軌上。"""
    W, zb, zt = P.BAND_W / 2, -P.BAND_DOWN, P.BAND_L - P.BAND_DOWN
    r = .20
    half = [(0, zb + .36), (.035, zb + .347), (.06, zb + .30), (.06, zb + .02), (.08, zb), (W - r, zb)] + \
        g.arc(W - r, zb + r, r, -90, 0, 6)[1:] + [(W, zt - .06), (W - .06, zt), (.150, zt), (.110, zt - .05), (0, zt - .05)]
    m = g.ex("x", _mirror(half), -P.BAND_T[0], .5)
    m = g.cut(m, g.ex("y", g.ccw([(band_in(zb - .1), zb - .1), (1, zb - .1), (1, zt + .1), (band_in(zt + .1), zt + .1)]), -1, 1))
    w, z0, z1 = WIN
    d = TONGUE[1] + .004
    side = [(.02, -w + d), (-d, -w), (-d, w), (.02, w - d)]     # 與套片的榫同一個鳩尾斷面，四周留隙
    groove = _shear(g.ex("z", g.ccw(side), zb + .33, z1))
    win = g.ex("x", g.fillet([(-w, z0), (w, z0), (w, z1), (-w, z1)], [.05, .05, 0, 0]), -1, 1)
    return g.cut(m, groove, win)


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
