"""02 字模庫、擒縱、庫框與升降（Model 31：四個 90 字全長字模庫）。

座標：字模庫用斜面座標 (x, s, n)——s 由下端沿坡向上、n 為上表面朝外的法向（上表面 n＝0，內部為負）；
FR 為這組座標軸的方向矩陣，at(s, n, k) 換成第 k 庫的世界 (Y, Z)。k＝0 是操作中的最上層。

擒縱鏈（全部由實際幾何逐級傳遞，見 chain()）：
  長鍵桿上升 → 操作桿（支點 F62）→ 擒縱桿（支點 F63）→ 推桿往坡上推 → verge → 前 pawl 下降、後 pawl 上升
"""
import functools
import math

import numpy as np

from . import geom as g, m11_frame as _FR, params as P, path as W
from .asm import screw_mesh

ES, EN = W.ES, W.EN
FR = np.array([[1, 0, 0], [0, ES[0], EN[0]], [0, ES[1], EN[1]]], float)      # 欄向量＝X、坡向、法向
SA = P.MAG_SLOPE


def at(s, n, k=0):
    """第 k 庫斜面座標 (s, n) → 世界 (Y, Z)。"""
    q = np.array(P.MAG_LO) + ES * s + EN * (n - P.MAG_GAP * k)
    return float(q[0]), float(q[1])


def at3(x, s, n, k=0):
    return np.array([x, *at(s, n, k)])


def rot2(v, a):
    c, s = math.cos(a), math.sin(a)
    return np.array([c * v[0] - s * v[1], s * v[0] + c * v[1]])


# ── 字模庫板的高度（n） ──────────────────────────────────────────
N_FLOOR = -(W.MID + P.MAT_EARS / 2 + .0005)     # 下板槽底：字模下側耳躺在上面
N_LOW = N_FLOOR + 1 / 16                        # 下板內面（槽深 1/16 A）
N_BOT = -P.MAG_T                                # 下板底面
N_CEIL = -(W.MID - P.MAT_EARS / 2 - 1 / 64)     # 上板槽頂：參考側耳上方 1/64 間隙 A
N_UP = N_CEIL - 1 / 16                          # 上板內面

# ── 擒縱（s, n） ─────────────────────────────────────────────────
PAWL_W = .085               # pawl 沿坡寬
PAWL_GAP = .004             # 擋面與字模耳的間隙
S_FRONT = W.FIRST - PAWL_GAP - PAWL_W / 2       # 前 pawl 中心：擋第一個字模的下耳
HINGE = (1.262, -1.50)      # verge 鉸桿中心
ARM_Y = .0765               # pawl 由水平位置上、下各走的量
PAWL_L = .613               # pawl 頂到球心；verge 水平時兩個 pawl 都低於槽底 .012
BALL = .045
TOE, TOE_R = .70, .06       # verge 下臂長、圓頭半徑
TH0 = -math.atan(ARM_Y / (HINGE[0] - S_FRONT))  # 正常位置的 verge 傾角（弧度）
PL_S0 = -.35                # 推桿前端面
PL_N = HINGE[1] - TOE       # 推桿中心高
HEAD_R = .08                # 擒縱桿推頭半徑

# 擒縱桿、操作桿（Y, Z）；行程中點時力臂與作用方向垂直，行程平均分在兩側（LMP p.71）
_HALF = TOE * math.sin(-TH0)
U_ARM = 1.5                 # 擒縱桿上臂
K_ARM = .50                 # 操作桿：長鍵桿側
YR = (P.KB_ROLL_REAR[0] + P.KB_ROLL_FRONT[0]) / 2       # 鍵桿束中心面 Y（兩支滾筒的正中間）
_HM = np.array(at(PL_S0 - HEAD_R + _HALF, PL_N))        # 推頭中心（行程中點）
F63 = _HM - U_ARM * EN
_A40 = math.radians(46)    # 擒縱桿下臂與水平的夾角；桿長由字模庫與鍵桿束的距離決定，兩級合起來的力臂比保持 .93
D_ARM = (F63[0] - (YR - K_ARM)) / math.cos(_A40) / (1 + .93 * K_ARM / U_ARM)
S_ARM = .93 * K_ARM * D_ARM / U_ARM
_BM = F63 + D_ARM * np.array([-math.cos(_A40), -math.sin(_A40)])        # 球心（行程中點）
F62 = _BM + S_ARM * np.array([-math.cos(_A40), -math.sin(_A40)])
_KM = F62 + np.array([K_ARM, 0.0])                      # 操作桿後端圓頭（行程中點）
KNOB_R, SOCK_R = .08, .09


def rear_s(ch):
    """後 pawl 中心：擋第二個字模的上耳。"""
    c = math.cos(math.radians(W.tilt(ch)))
    return W.FIRST + (P.MAT_H + W.GAP_STACK + P.MAT_H - P.MAT_UEAR) * c - PAWL_GAP - PAWL_W / 2


def chx(ch, s):
    """槽道中心線（可延伸到庫外）在 s 處的 X。"""
    return P.ch_x_lo(ch) + math.tan(math.radians(W.tilt(ch))) * s


def lever_x(ch):
    """推桿前端、擒縱桿、操作桿、長鍵桿上端共用的 X。"""
    return chx(ch, PL_S0)


def _chain_from_op(b):
    """操作桿由行程中點轉 b（弧度）→ (長鍵桿高, 擒縱桿角, 推桿 s, verge 角, 前 pawl n, 後 pawl n 每單位臂長)。"""
    lift = K_ARM * math.sin(b)
    u = rot2(_BM - F62, b)
    u = u / np.linalg.norm(u)                       # 球窩槽的方向
    w = F62 - F63                                   # 球心＝F62＋r·u，且距 F63 為 D_ARM
    bb = float(u @ w)
    r = -bb + math.sqrt(bb * bb - float(w @ w) + D_ARM ** 2) if bb < 0 else -bb - math.sqrt(bb * bb - float(w @ w) + D_ARM ** 2)
    r = min((-bb + q * math.sqrt(bb * bb - float(w @ w) + D_ARM ** 2) for q in (1, -1)), key=lambda q: abs(q - S_ARM))
    v = F62 + r * u - F63
    v0 = _BM - F63
    gam = math.atan2(v0[0] * v[1] - v0[1] * v[0], float(v0 @ v))
    s = float(rot2(_HM - F63, gam) @ ES - (_HM - F63) @ ES)     # 推桿離行程中點
    return lift, gam, s, math.asin(s / TOE)


@functools.lru_cache(None)
def _table():
    bs = np.linspace(-.16, .16, 1281)
    return np.array([(b, *_chain_from_op(b)) for b in bs])


@functools.lru_cache(None)
def _rest():
    """正常位置：verge 角＝TH0。回傳 (操作桿角, 桿高, 擒縱桿角, 推桿 s, verge 角)。"""
    t = _table()
    b = float(np.interp(TH0, t[:, 4], t[:, 0]))
    return (b, *_chain_from_op(b))


@functools.lru_cache(100000)
def chain(lift):
    """長鍵桿由正常位置上升 lift 吋 → 各件離正常位置的量。"""
    r = _rest()
    if lift <= 0:
        return dict(op=0.0, esc=0.0, plunger=0.0, verge=0.0, y=-ARM_Y)
    b = math.asin((r[1] + lift) / K_ARM)
    q = _chain_from_op(b)
    return dict(op=math.degrees(b - r[0]), esc=math.degrees(q[1] - r[2]), plunger=q[2] - r[3],
                verge=math.degrees(q[3] - r[4]), y=(HINGE[0] - S_FRONT) * math.tan(q[3]))


@functools.lru_cache(None)
def lift_for(y):
    """要讓 verge 前臂低於水平 y 吋（前 pawl 下降、後 pawl 上升）所需的長鍵桿上升量。"""
    t = _table()
    b = float(np.interp(math.atan(y / (HINGE[0] - S_FRONT)), t[:, 4], t[:, 0]))
    return float(K_ARM * math.sin(b) - _rest()[1])


LIFT = lift_for(ARM_Y)


def pawl_dn(ch, th_deg):
    """(前, 後) pawl 沿法向的位移；th_deg 為 verge 離正常位置的轉角。"""
    t = TH0 + math.radians(th_deg)
    a, b = S_FRONT - HINGE[0], rear_s(ch) - HINGE[0]
    return a * (math.tan(t) - math.tan(TH0)), b * (math.tan(t) - math.tan(TH0))


def values(n, lift, e_turn=0):
    """鍵 n 的長鍵桿上升 lift 時，m02 各件的通道值。e_turn：鍵 0 輪到 0 或 1 號槽。"""
    ch = P.KEY_CHANNEL[n] + (e_turn if n == 0 else 0)
    c = chain(lift)
    f, r = pawl_dn(ch, c["verge"])
    t = math.tan(math.radians(W.tilt(ch)))
    esc = {"rx": c["esc"]}
    if n == 0:
        esc["z"] = lever_x(ch) - lever_x(0)         # 位移是父座標：支桿的局部 Z 沿世界 X
    return {f"MG_OperatingLever_{n + 1:03d}": {"rx": c["op"]}, f"MG_EscapementLever_{n + 1:03d}": esc,
            f"MG_Plunger_{ch + 1:03d}": {"x": t * c["plunger"], "y": c["plunger"]},
            f"MG_Verge_{ch + 1:03d}": {"rx": c["verge"]},
            f"MG_PawlFront_{ch + 1:03d}": {"z": f}, f"MG_PawlRear_{ch + 1:03d}": {"z": r},
            f"MG_VergeSpring_{ch + 1:03d}": {"key:bend": c["verge"] / 10.0}}


# ── 重複件的網格 ─────────────────────────────────────────────────
def _ball_pts(r, a0, a1, n):
    return g.arc(0, 0, r, a0, a1, n)


@functools.lru_cache(None)
def pawl_mesh(t):
    """局部座標：原點在球心，z＝法向。"""
    a0 = math.degrees(math.acos(.020 / BALL))
    w = PAWL_W / 2
    pts = [(w, .215), (w, PAWL_L), (-w, PAWL_L), (-w, .215), (-.020, .17)] + _ball_pts(BALL, 180 - a0, 360 + a0, 14) + [(.020, .17)]
    return g.ex("x", pts, -t / 2, t / 2)


@functools.lru_cache(None)
def verge_mesh(ch, t):
    """局部座標：原點在鉸桿中心，正常位置；依槽道偏角剪移，兩端才能對準前後 pawl。"""
    f, r = S_FRONT - HINGE[0], rear_s(ch) - HINGE[0]
    b, lip = BALL + .0015, .0385
    # 水平位置的輪廓：前端窩、上緣、後端窩、下臂
    p = [(f - .075, -b), (f + .055, -b), (f + .055, lip), (f + .026, lip), (f + .046, .105), (-.30, .13), (.30, .13),
         (r - .046, .105), (r - .026, lip), (r - .055, lip), (r - .055, -b), (r + .20, -b), (r + .20, -.105), (.30, -.16)]
    toe = g.arc(0, -TOE, TOE_R, 360, 180, 8)
    p += [(.105, -.22), (.043, -.60)] + toe + [(-.043, -.60), (-.105, -.22), (-.30, -.16), (f - .075, -.105)]
    p = [tuple(rot2(q, TH0)) for q in p]
    m = g.ex("x", p, -t / 2, t / 2, [g.hcircle(0, 0, .0745, 16)])
    m.v[:, 0] += m.v[:, 1] * math.tan(math.radians(W.tilt(ch)))
    return m


PL_LEN = HINGE[0] + TOE * math.sin(TH0) - TOE_R - PL_S0


@functools.lru_cache(None)
def plunger_mesh(ch):
    """局部座標：原點在前端面中心，y＝坡向；依槽道偏角剪移，兩端面仍與坡向垂直。前端向下彎成鉤，擋在導條前。"""
    L = PL_LEN
    # 推頭只碰前端面中央（n ±.011）；鉤的下段退後 .012，讓開正常位置時往前斜的擒縱桿臂
    p = [(.0, -.03), (.012, -.05), (.012, -.13), (.09, -.13), (.13, -.055), (L, -.055), (L, .055), (.03, .055), (0, .025)]
    m = g.ex("x", p, -.035, .035)
    m.v[:, 0] += m.v[:, 1] * math.tan(math.radians(W.tilt(ch)))
    return m


@functools.lru_cache(None)
def op_mesh(wide=0.0):
    """操作桿：原點 F62，正常位置。後端圓頭由長鍵桿抬起，上方開口槽夾住擒縱桿的球頭。

    wide：開口槽往 +X 加寬的量；鍵 0 用，擒縱桿橫移到 1 號槽時球頭仍在開口內。
    """
    a = math.degrees(math.atan2(*(_BM - F62)[::-1]))
    k = K_ARM
    hub = g.ex("x", g.circle(0, 0, .155, 20), -.035, .035)
    arm = g.ex("x", g.fillet([(0, -.10), (k - .06, -.05), (k - .06, .05), (0, .09)], 0), -.035, .035)
    knob = g.ex("x", g.circle(k, 0, KNOB_R, 16), -.035, .035)
    s, w = S_ARM, SOCK_R + .0015
    fork = g.ex("x", [(0, -.08), (s - .20, -.115), (s + .05, -.132), (s + .05, -w), (s - .13, -w), (s - .13, w),
                      (s + .06, w), (s + .06, .155), (s - .16, .165), (0, .10)], -.035, .035).rot("x", a)
    s_ = [hub, arm, knob, fork]
    if wide:
        s_.append(g.ex("x", [(s - .24, -.108), (s - .20, -.115), (s + .05, -.132), (s + .05, -w), (s - .13, -w), (s - .13, w), (s + .06, w),
                             (s + .06, .155), (s - .16, .165), (s - .24, .15)], -.01, wide + .038).rot("x", a))
    m = g.cut(g.union(*s_), g.hole((-1, 0, 0), (1, 0, 0), .0955, 16))
    return m.rot("x", math.degrees(_rest()[0]))


@functools.lru_cache(None)
def esc_mesh():
    """擒縱桿：原點 F63，正常位置。上端圓頭推推桿，下端球頭在操作桿的開口槽內。"""
    h, b = _HM - F63, _BM - F63
    ub = b / np.linalg.norm(b)
    q = b - ub * .30
    c = [([(0, 0, .19), (*(h * .72), .085)], 16), ([(*(h * .69), .083), (*h, HEAD_R)], 16), ([(0, 0, .17), (*q, .075)], 16),
         ([(*(q * .98), .050), (*b, .045)], 16), ([(*b, SOCK_R)], 20)]
    # 各段厚度差 .0002，避免聯集時面完全重合
    s = [g.ex("x", g.hull_circles(k, n), -.035 + i * .0002, .035 - i * .0002) for i, (k, n) in enumerate(c)]
    m = g.cut(g.union(*s), g.hole((-1, 0, 0), (1, 0, 0), .1155, 16))
    return m.rot("x", math.degrees(_rest()[2]))


SPR_ROOT = (3.42, -1.375)


def spring_mesh(ch, th=0.0):
    """verge 彈簧：根部鎖在擒縱座後翼，前端壓在 verge 後臂上緣；th 為 verge 轉角（度）。局部原點在根部。"""
    r = rear_s(ch) - HINGE[0]
    tip = rot2((r + .15, -BALL - .0015), TH0 + math.radians(th)) + np.array(HINGE) + np.array([0, .0125])
    a = np.array(SPR_ROOT)
    d = tip - a
    pts = []
    for u in np.linspace(0, 1, 9):
        x = d[0] * u
        pts.append((0, x, d[1] * (1.5 * u ** 2 - .5 * u ** 3)))
    pts.append((0, d[0] - .035, d[1] + .012))
    m = g.sweep(pts, g.circle(0, 0, .011, 6), ref=(1, 0, 0))
    m.v[:, 0] += m.v[:, 1] * math.tan(math.radians(W.tilt(ch)))
    return m


# ── 字模庫 ───────────────────────────────────────────────────────
FLARE = (.35, .020, .010)   # 上口喇叭：長度、每側放寬、槽底讓開（Sincrich「The top of the main magazine is flared」；數值 C 級）


def _plate(n0, n1, floor):
    """一片板：四角梯形（左右不對稱，P.MAG_EDGE_*）加 91 條沿扇形方向的槽（截面放樣，槽寬固定，上口放寬成喇叭）。"""
    rings = []
    for s, dw, dn in ((0.0, 0.0, 0.0), (P.MAG_L - FLARE[0], 0.0, 0.0), (P.MAG_L, *FLARE[1:])):
        a, b = edge(s, -1), edge(s, 1)
        f = floor + math.copysign(dn, floor - n1)
        pts = []
        for ch in range(P.CH_N):
            c, w = P.ch_x_lo(ch) + (P.ch_x_up(ch) - P.ch_x_lo(ch)) * s / P.MAG_L, P.CHANNELS[ch][1] / 2 + dw
            pts += [(c - w, n1), (c - w, f), (c + w, f), (c + w, n1)]
        poly = [(a, n1)] + pts + [(b, n1), (b, n0), (a, n0)]
        rings.append([(x, s, n) for x, n in poly])
    m = g.loft(rings)
    return m if g.signed_volume(m) > 0 else m.flip()


def _slots(n0, n1, wx, ws):
    """前後 pawl 的通孔（斜面局部座標）。wx、ws 為各邊間隙。"""
    out = []
    for ch in range(P.CH_N):
        t = P.CHANNELS[ch][1] - .005
        for s in (S_FRONT, rear_s(ch)):
            b = g.box(-t / 2 - wx, t / 2 + wx, -PAWL_W / 2 - ws, PAWL_W / 2 + ws, n0, n1)
            out.append(b.rot("z", -W.tilt(ch)).move(chx(ch, s), s, 0))
    return out


@functools.lru_cache(None)
def plate_lower():
    return g.boolean(_plate(N_BOT, N_LOW, N_FLOOR), _slots(N_BOT - .1, N_LOW + .1, .0015, .004)
                     + [g.hole((x, s, -.7), (x, s, -1.1), .097, 14) for x, s in screw_at()])


@functools.lru_cache(None)
def plate_upper():
    # 側緣的夾合螺絲孔（每側 8 個）；鎖條的兩個導銷孔在板邊
    t = [g.hole((x, s, .1), (x, s, -.4), .097, 14) for x, s in screw_at()] + [rivet_hole(i, j) for i in range(4) for j in range(4)]
    return g.boolean(_plate(0.0, N_UP, N_CEIL), t)


RAIL_W = .27                # 側條寬
RAIL_WR = .42               # 右側條前端寬（正面照）；往上收到 RAIL_W


def edge(s, side):
    """字模庫板邊在 s 處的 X；side −1 左、+1 右。"""
    i = 0 if side < 0 else 1
    return P.MAG_EDGE_LO[i] + (P.MAG_EDGE_UP[i] - P.MAG_EDGE_LO[i]) * s / P.MAG_L


def slope(d):
    """板邊每上坡 1 吋的 X 變化（左 −.088、右 +.187）。"""
    return edge(1.0, d) - edge(0.0, d)


def lean(m, d):
    """沿 X 剪移：把 s＝0 處的標稱 X 變成跟著 d 側板邊走。沿 X 的孔與軸剪移後仍是正圓、位置不變。"""
    m.v[:, 0] += slope(d) * m.v[:, 1]
    return m


def span(prof, l, r):
    """(s, n) 輪廓沿 X 擠出，左、右端面平行於板邊，離左、右板邊 l、r。"""
    m = g.ex("x", prof, 0.0, 1.0)
    s = m.v[:, 1]
    a, b = edge(s, -1) + l, edge(s, 1) + r
    m.v[:, 0] = a + (b - a) * m.v[:, 0]
    return m


def edge_n(d):
    """庫框側臂外面的朝內法向（世界座標）。"""
    v = np.array([-d, d * slope(d), 0.0])
    return FR @ (v / np.linalg.norm(v))


def screw_at():
    return [(edge(s, d) - d * RAIL_W / 2, s) for d in (-1, 1) for s in np.linspace(.6, P.MAG_L - .5, 8)]


@functools.lru_cache(None)
def side_rail(d):
    """側條：夾在上下板之間，封住兩側。"""
    n0, n1 = N_LOW, N_UP
    r = []
    for s in (0.0, P.MAG_L):
        x0, x1 = sorted((edge(s, d), edge(s, d) - d * (RAIL_WR if d > 0 and s == 0 else RAIL_W)))
        r.append([(x0, s, n0), (x1, s, n0), (x1, s, n1), (x0, s, n1)])
    m = g.loft(r)
    m = m if g.signed_volume(m) > 0 else m.flip()
    return g.boolean(m, [g.hole((x, s, .1), (x, s, -1.1), .097, 14) for x, s in screw_at() if (x > 20.5) == (d > 0)])


# 隔板（C51-1 印刷 p.82）：夾在上、下板之間，位於槽距加寬的四處；每條線一長三短的排法是 C 級
PART_CH = (18, 36, 54, 72)          # 隔板左邊的槽
PART_S = ((1.20, 5.875), (7.60, 4.90625), (13.0, 4.90625), (18.4, 4.90625))    # 起點 s、長：I-237 一片、I-236 三片
PART_T = .11


@functools.lru_cache(None)
def partition(i, j):
    r = []
    for s in (PART_S[j][0], sum(PART_S[j])):
        x = part_x(i, s)
        r.append([(x - PART_T / 2, s, N_LOW), (x + PART_T / 2, s, N_LOW), (x + PART_T / 2, s, N_UP), (x - PART_T / 2, s, N_UP)])
    m = g.loft(r)
    return g.cut(m if g.signed_volume(m) > 0 else m.flip(), rivet_hole(i, j))


def part_x(i, s):
    """第 i 條隔板線在 s 處的 X：兩槽之間的中央。"""
    c = PART_CH[i]
    return ((chx(c, s) + P.CHANNELS[c][1] / 2) + (chx(c + 1, s) - P.CHANNELS[c + 1][1] / 2)) / 2


def rivet_at(i, j):
    s = PART_S[j][0] + PART_S[j][1] / 2
    return part_x(i, s), s


def rivet_hole(i, j):
    x, s = rivet_at(i, j)
    return g.hole((x, s, .1), (x, s, -.32), .0355, 12)


BARS = (4.35, 10.6, 17.2, 24.4)     # 橫條中心 s
BAR_T = .33                         # 橫條厚 B：EP31 Fig. 8


@functools.lru_cache(None)
def cross_bar(i):
    s, w = BARS[i], .55 if i < 3 else .42
    p = [(edge(s - w, -1) + .03, s - w), (edge(s - w, 1) - .03, s - w), (edge(s + w, 1) - .03, s + w), (edge(s + w, -1) + .03, s + w)]
    n0 = N_BOT - .001 - BAR_T
    m = g.extrude(p, n0, N_BOT - .001, ch=.02)
    # C51-1 印刷 p.82：條上有 91 條跟著槽道走的斜槽，右端留一段平面。槽開在下面、深度 C 級
    t = [g.box(-.035, .035, -.8, .8, n0 - .1, n0 + .06).rot("z", -W.tilt(ch)).move(chx(ch, s), s, 0) for ch in range(P.CH_N)]
    return g.boolean(m, t + ([g.hole((x, s, -2), (x, s, -1.10), .127, 16) for x in FS_X] if i < 3 else []))


FS_X = (13.6, 27.4)                 # 庫框橫樑與橫條的鎖合螺絲 X
FS_E = (.42, .82)                   # 庫框側臂與擒縱端塊的鎖合螺絲 s


LOCK_S = (1.95, 2.45)


@functools.lru_cache(None)
def lock_bar():
    """字模鎖條：橫在上板前段，左右滑動；左端有指鈕。工作中在開放（右）位置。"""
    a, b = edge(LOCK_S[1], -1) + .15, edge(LOCK_S[1], 1) - .15
    m = g.box(a, b, *LOCK_S, .001, .14)
    return g.union(m, g.cyl((a + .4, sum(LOCK_S) / 2, .13), (a + .4, sum(LOCK_S) / 2, .22), .19, 20),
                   g.cyl((b - .4, sum(LOCK_S) / 2, .13), (b - .4, sum(LOCK_S) / 2, .22), .19, 20))


@functools.lru_cache(None)
def guard_strip():
    s = P.MAG_L
    e = .36             # 讓開板角的夾合螺絲頭
    return g.extrude([(edge(s - .6, -1) + e, s - .6), (edge(s - .6, 1) - e, s - .6), (edge(s - .15, 1) - e, s - .15), (edge(s - .15, -1) + e, s - .15)],
                     .001, .10, ch=.01)


# ── 庫框（每庫一個，字模庫與擒縱都裝在框上；X 方向左右各一條側臂，三根橫樑） ──
# FX、ESC_X 是 s＝0 處的 X；側臂、端塊等都用 lean() 跟著板邊斜出去，左右不對稱
FX = tuple(tuple(sorted((edge(0, d) + d * .02, edge(0, d) + d * .68))) for d in (-1, 1))      # 側臂
ESC_D = (.36, -.40)         # 擒縱座兩端離左、右板邊
ESC_X = (edge(0, -1) + ESC_D[0], edge(0, 1) + ESC_D[1])
F_N = (N_BOT - .001 - BAR_T - .0015, -1.90)     # 橫樑頂、底（橫條坐在橫樑上）
F_BEAM = (BARS[0], BARS[1], BARS[2])
LIFT_S = 7.4                # 抬升凸輪軸 s


@functools.lru_cache(None)
def frame_mesh(pins=True):
    s = []
    prof = g.fillet([(-.05, -.95), (3.6, -.95), (4.1, F_N[0]), (17.9, F_N[0]), (17.9, F_N[1]), (4.0, F_N[1]), (-.05, -1.78)], [.1, .3, 0, .15, .3, .5, .2])
    for c in F_BEAM:
        s.append(span([(c - .5, F_N[1] + .05), (c + .5, F_N[1] + .05), (c + .5, F_N[0]), (c - .5, F_N[0])], -.12, .12))
    for i, d in enumerate((-1, 1)):
        a, b = FX[i]
        q = [g.ex("x", prof, a, b)]     # 最下面一框（pins 為假）沒有疊放腳與調整銷
        # 端塊座：把擒縱座的端塊鎖在側臂內側
        x0, x1 = sorted((FX[i][1 - i] + d * .05, ESC_X[i] + d * .303))
        q.append(g.box(x0, x1, .25, 1.0, -1.75, -1.02))
        # 疊放腳：坐在下一庫側臂的上面，四庫一起升降；上面三框側臂外側的調整銷卡在 MG_FrameGuide 的開口槽內
        if pins:
            q += [g.box(a + .02, b - .02, 2.2, 3.2, -P.MAG_GAP - .9485, -1.7), g.box(a + .02, b - .02, 5.7, 6.7, F_N[0] - P.MAG_GAP + .0015, -1.8)]
        s += [lean(m, d) for m in q]
        if pins:
            x = arm_out(GS, d)
            s.append(g.cyl((x - d * .1, GS, F_MID), (x + d * KEY_W, GS, F_MID), PIN_G, 20))
    m = g.union(*s)
    t = [g.hole((arm_out(LIFT_S, -1) - 1, LIFT_S, -1.62), (arm_out(LIFT_S, 1) + 1, LIFT_S, -1.62), .2505, 28)]
    t += [g.hole((x, c, -3), (x, c, -1), .127, 16) for x in FS_X for c in F_BEAM]
    for d in (-1, 1):
        for c in FS_E:
            x = arm_out(c, d)
            t += [g.hole((x + d * .2, c, -1.35), (x - d * 1.2, c, -1.35), .127, 16), g.hole((x + d * .3, c, -1.35), (x - d * .04, c, -1.35), .22, 20)]     # 斜面上的螺絲座
    return g.boolean(m, t)


def arm_out(s, d):
    """側臂外面在 s 處的 X。"""
    return (FX[0][0] if d < 0 else FX[1][1]) + slope(d) * s


GS, KEY_W, PIN_G = 9.0, .38, .17        # 導板槽底中心 s、調整銷伸出量、半徑
F_MID = sum(F_N) / 2                    # 側臂中心 n


def _magazine(A, k):
    tag = dict(R=FR, local=True)
    o = at3(0, 0, 0, k)
    n4 = f"_{k + 1:03d}"
    fr = A.add("MG_Frame", frame_mesh(k < 3), o, **tag, mat="CastIronPaint", bevel=0)
    up = A.add("MG_PlateUpper", plate_upper(), o, parent=fr.name, **tag, bevel=0)
    lo = A.add("MG_PlateLower", plate_lower(), o, parent=fr.name, **tag, bevel=0)
    for i, d in enumerate((-1, 1)):
        A.add("MG_SideRail", side_rail(d), o, parent=lo.name, **tag, bevel=0, idx=2 * k + i + 1)
    for i in range(4):
        A.add("MG_CrossBar" if i < 3 else "MG_EndBar", cross_bar(i), o, parent=lo.name, **tag, bevel=0, idx=3 * k + i + 1 if i < 3 else k + 1)
    for i, (x, s) in enumerate(screw_at()):
        m = g.union(g.cyl((0, 0, 0), (0, 0, -.985), .0925, 14), g.cyl((0, 0, .001), (0, 0, .055), .15, 20))
        A.add("MG_BindingScrew", m, at3(x, s, 0, k), parent=up.name, **tag, bevel=0, idx=16 * k + i + 1, kind="screw")
    A.add("MG_LockingBar", lock_bar(), o, parent=up.name, **tag, bevel=0)
    A.add("MG_GuardStrip", guard_strip(), o, parent=up.name, **tag, bevel=0)
    A.add("MG_LiftBar", span(g.rect(LIFT_S - .45, -1.36, LIFT_S + .45, N_BOT - .001), .3, -.3), o, parent=fr.name, **tag, bevel=.02)
    # 抬升凸輪軸：兩端圓頭、中間兩個偏心凸輪托住抬升條
    xa, xb = arm_out(LIFT_S, -1), arm_out(LIFT_S, 1)
    c = g.union(g.cyl((xa - .45, 0, 0), (xb + .45, 0, 0), .249, 24),
                *[g.cyl((x, 0, .0), (x + .9, 0, .0), .2585, 24) for x in (13.0, 27.1)], g.cyl((xa - .40, 0, 0), (xa - .10, 0, 0), .36, 6))
    A.add("MG_LiftCamShaft", c, at3(0, LIFT_S, -1.62, k), parent=fr.name, **tag, bevel=0)
    for i, j in ((i, j) for i in range(4) for j in range(4)):
        A.add("MG_PartitionLong" if j == 0 else "MG_PartitionShort", partition(i, j), o, parent=lo.name, **tag, bevel=0,
              idx=4 * k + i + 1 if j == 0 else 12 * k + 3 * i + j)
        A.add("MG_PlateRivet", g.turned((0, 0, 0), (0, 0, 1), [(-.30, .034), (.0008, .034), (.0009, .09), (.018, .075), (.032, .035)], 16), at3(*rivet_at(i, j), 0, k), parent=up.name, **tag,
              bevel=0, idx=16 * k + 4 * i + j + 1)
    for i, d in enumerate((-1, 1)):
        # 鎖扣：坐在側臂上面，往內壓住上板邊緣
        e = edge(0, d)
        p = [(e + d * .03, -.9485), (e + d * .60, -.9485), (e + d * .60, .13), (e - d * .22, .13), (e - d * .22, .004), (e + d * .03, .004)]
        m = g.ex("y", p, .95, 1.35)
        A.add("MG_Latch", lean(m if g.signed_volume(m) > 0 else m.flip(), d), o, parent=fr.name, **tag, bevel=0, idx=2 * k + i + 1)
    # 每框 10 支螺絲：橫樑鎖橫條 6、側臂鎖擒縱端塊 4
    sc = screw_mesh(.25, .75, "fil")[0]
    i = 10 * k
    for x in FS_X:
        for c in F_BEAM:
            i += 1
            A.add("MG_Screw", sc, at3(x, c, F_N[1] + .049, k), FR @ g.rotm("x", 180), fr.name, local=True, bevel=0, idx=i, kind="screw")
    for q in (-1, 1):
        for c in FS_E:
            i += 1
            A.add("MG_Screw", screw_mesh(.25, .95, "fil")[0], at3(arm_out(c, q) - q * .039, c, -1.35, k), FR @ g.rotm("y", 90 * q), fr.name, local=True, bevel=0,
                  idx=i, kind="screw")


# ── 換庫：升降滑柱、齒條與齒輪、彈簧鼓、蝸桿蝸輪、萬向接頭、曲柄 ────────────────
# 滑柱與庫面垂直，最下面的庫框固定在它的頂端（EP31 Fig. 8）。這一節用 (s, m)：m＝離最上層庫面的深度＝−n。
XS, SS, HS = 20.5, F_BEAM[1], 1.2       # 滑柱中心 X（＝字模庫上端的中線，下端的扇形是歪的）、s、半寬（約 2.4 吋方）
M_TOP = 3 * P.MAG_GAP - F_N[1] - .05 + .0015        # 滑柱頂（最下面庫框橫樑的底）
PIN_T, PIN_DP = 15, 2 * math.pi         # 升降齒輪：周節 .5，一圈＝7.5 吋＝三個庫距
PIN_R = PIN_T / PIN_DP / 2
M_PIN = 18.0
S_DR = SS + HS + .16 + PIN_R            # 鼓軸 s（齒條節線離滑柱後面 .16）
M_END = M_PIN + 3 * P.MAG_GAP + 1.9     # 滑柱下端
WT, GT, W_D, G_D = 6, 18, 1.3, 2.6      # 蝸桿頭數、蝸輪齒數、節圓徑：曲柄一圈＝蝸輪 1/3 圈＝升降 2.5 吋
X_CR = 29.95                            # EP31 Fig. 6 讀值 29.71；往右 .24 讓開組字器皮帶輪與傘齒輪
CR_TUBE = np.array([[-22.07, 33.85], [-11.0, 34.3]])        # 曲柄軸套管前、後端的軸線 (Y, Z)：EP31 Fig. 6 校正讀值
CR_TILT = math.degrees(math.atan2(*(CR_TUBE[1] - CR_TUBE[0])[::-1]))        # 往後上升 2.3°
W_TILT = 20.0                           # 蝸桿軸的仰角（往後上方）
CR_R = .85                              # 套管半徑
ARCH_X_IN, arch_y = _FR.ARCH_X_IN, _FR.arch_y       # 拱架左、右腿內面 X；腿在高度 z 的前、後緣 Y
ELEV_SEAT = "FR_ElevBracketSupport"     # 升降托架的座：EP31 Fig. 8 #18，兩頰 X 19.2–20.0、21.0–21.85
EAR_X = (20.0, 21.0)                    # 兩頰之間的槽
EAR_BOLT, EAR_PIN = (-1.0, 41.4), (2.2, 38.1)       # 托架舌片的螺栓、定位銷 (Y, Z)


def sm(s, m):
    return at(s, -m)


def _d(deg):
    return np.array([0, math.cos(math.radians(deg)), math.sin(math.radians(deg))])


def drum_axis():
    return np.array(sm(S_DR, M_PIN))


def worm_center():
    a = math.radians(W_TILT)
    return np.array([X_CR, *(drum_axis() + (W_D + G_D) / 2 * np.array([math.sin(a), -math.cos(a)]))])


def shift(k):
    """升起 k 個庫距時（第 k+1 層成為操作中的庫）各件的位移與轉角；示範行不換庫，供檢查與日後動畫使用。"""
    d = EN * P.MAG_GAP * k
    return {"MG_ElevatingShaft": {"y": d[0], "z": d[1]}, "MG_DrumShaft": {"rx": 120.0 * k}, "MG_CrankShaft": {"turn": 360.0 * k}}


def _rack():
    """滑柱側形 (s, m)：後面是齒條。"""
    p, h = math.pi / PIN_DP / 2, 1 / PIN_DP
    line, t = SS + HS + .16, math.tan(math.radians(20))
    a = p / 2 - .006
    pts = []
    n0, n1 = -4, 18                     # 齒條涵蓋整個行程
    for i in range(n0, n1):
        c = M_PIN + (i + .5) * 2 * p    # 正常位置齒輪的齒中心朝齒條，對到齒條的齒間
        pts += [(line - .97 * h - .03, c - a - (.97 * h + .03) * t), (line + .95 * h, c - a + .95 * h * t), (line + .95 * h, c + a - .95 * h * t),
                (line - .97 * h - .03, c + a + (.97 * h + .03) * t)]
    return pts


def _slab(poly, x0, x1, holes=()):
    """(s, m) 平面上的輪廓沿 X 擠出，斜面局部座標。"""
    return g.ex("x", [(s, -m) for s, m in poly], x0, x1, [[(s, -m) for s, m in h] for h in holes])


def _elevating(A):
    o, tag = at3(0, 0, 0), dict(R=FR, local=True, bevel=0)
    ax = drum_axis()
    # 滑柱：本體、頂端凸緣、齒條
    pts = _rack()
    back = pts[0][0]
    body = _slab([(SS - HS, M_TOP), (back, M_TOP)] + pts + [(back, M_END), (SS - HS, M_END)], XS - .8, XS + .8)
    sh = g.union(body, g.box(XS - HS, XS + HS, SS - HS, SS + HS - .10, -M_END, -M_TOP), g.box(XS - 2.4, XS + 2.4, SS - .5, SS + .5, -M_TOP - .5, -M_TOP))
    shaft = A.add("MG_ElevatingShaft", sh, o, parent=ELEV_SEAT, **tag)
    # 定位停止片：四個缺口，間距一個庫距
    m0 = M_PIN - 5.4
    q = [(SS - HS - .001, m0 - .7), (SS - HS - .001, m0 + 7.5 + .7), (SS - HS - .30, m0 + 7.5 + .7)]
    for i in (3, 2, 1, 0):
        c = m0 + 2.5 * i
        q += [(SS - HS - .30, c + .22), (SS - HS - .08, c + .12), (SS - HS - .08, c - .12), (SS - HS - .30, c - .22)]
    q += [(SS - HS - .30, m0 - .7)]
    A.add("MG_StopShoe", _slab(q, XS - .45, XS + .45), o, parent=shaft.name, **tag)
    A.cut("FR_Arch", g.box(XS - .60, XS + .60, -.80, -.10, 48.0, 49.2))        # 換庫時停止片由拱架橫腹板上緣的缺口通過
    # 滑柱座：兩片側板夾住滑柱，前後壓條；前面的橋板在停止片行程之前，中央伸出一片舌片夾在 #18 的兩頰之間
    s0, s1, w = SS - HS, SS + HS - .10, HS + .002
    ma, mb = M_PIN - 4.4, M_PIN + 2.0
    s2, mc = s0 - 1.05, M_PIN - 2.25        # 橋板前面 s、上端 m（再往上是停止 pawl）
    leg = [sm(s2, mb), sm(s2, mc), sm(s0 - .4, mc - .5), sm(s0 - .4, ma), sm(s1 + .4, ma),
           (ax[0] + .1, ax[1] + .78), (ax[0] + .72, ax[1] + .2), (ax[0] + .5, ax[1] - .6), sm(s1 + .4, mb)]
    br = [g.ex("x", leg, XS - w - .35, XS - w), g.ex("x", leg, XS + w, XS + w + .35)]
    br += [g.box(XS - w - .05, XS + w + .05, s2, s2 + .45, -mb, -mc).xf(FR, o),
           g.ex("x", g.hull_circles([(*EAR_BOLT, .68), (*EAR_PIN, .75), (*sm(s2 + .1, mc + .1), .06), (*sm(s2 + .1, mb - .1), .06)], 32), EAR_X[0] + .0015, EAR_X[1] - .0015)]
    flat = lambda *b: g.box(*b).xf(FR, o)
    for a, b in ((XS - w - .05, XS - .55), (XS + .55, XS + w + .05)):
        br.append(flat(a, b, s0 - .4, s0 - .002, -mb, -ma))
    br += [flat(XS - w - .05, XS + w + .05, s1 + .002 + .10 + .32, s1 + .75, -(M_PIN - 1.75), -ma)]
    for q0, q1 in ((XS - w - .05, XS - .85), (XS + .85, XS + w + .05)):
        br.append(flat(q0, q1, s1 + .002, s1 + .5, -(M_PIN - 1.75), -ma))
        br.append(flat(q0, q1, s1 + .002, s1 + .4, -mb, -(M_PIN + 1.6)))
    # 右端支板：鼓軸外側軸承與蝸桿的兩個軸承，以橫臂接到側板
    wc, wd = worm_center(), _d(W_TILT)
    x2 = X_CR - 1.35
    pa = sm(s0 - .4, mb - .8)
    br.append(g.box(XS + w, x2 + .5, pa[0] - .55, pa[0] + .55, pa[1] - .6, pa[1] + .6))
    br.append(g.ex("x", g.thick([pa, tuple(wc[1:] - np.array([.3, 1.1])), (wc[1] - .9, wc[2] + .3), tuple(ax)], [1.1, 1.2, .9, 1.2], .4), x2, x2 + .5))
    br.append(g.ex("x", g.thick([tuple((wc - wd * 1.4)[1:]), tuple((wc + wd * 1.4)[1:])], [1.0, 1.0], .3), x2, x2 + .5))      # 連接蝸桿前、後軸承
    for e in (-1, 1):
        c = wc + wd * 1.32 * e
        br.append(g.box(-1.0, .55, -.26, .26, -.55, .42).xf(g.rotm("x", W_TILT), c))
        br.append(g.box(-1.0, -.72, -.5, .5, -.9, .42).xf(g.rotm("x", W_TILT), c * [1, 1, 1] - wd * .3 * e))
    # 停止 pawl 的耳座
    pv = (SS - HS - 1.25, m0 + 1.55)
    for a, b in ((XS - .95, XS - .62), (XS + .62, XS + .95)):
        br.append(g.ex("x", g.hull_circles([(*sm(*pv), .34), (*sm(s0 - .25, m0 + 1.75), .24), (*sm(s0 - .25, m0 + 2.4), .24)], 20), a, b))
    m = g.union(*br)
    m = g.boolean(m, [g.hole((XS - 9, *ax), (X_CR + 1, *ax), .502, 40), g.hole(wc - wd * 3, wc + wd * 3, .352, 32),
                      g.hole((XS - 2, *sm(*pv)), (XS + 2, *sm(*pv)), .127, 16)])
    brk = A.add("MG_ElevatingBracket", m, (XS, *sm(SS, M_PIN)), parent=ELEV_SEAT, mat="CastIronPaint", bevel=0)
    # 螺栓由右頰穿過舌片，鎖入左頰；定位銷三件對穿
    xr = 21.85
    A.pad(ELEV_SEAT, (xr, *EAR_BOLT), (1, 0, 0), .50, .25)
    A.cut(ELEV_SEAT, g.hole((xr + .1, *EAR_BOLT), (EAR_X[1] - .1, *EAR_BOLT), .262, 24))
    A.screw("MG_BracketScrew", .5, 2.45, (xr, *EAR_BOLT), (-1, 0, 0), "hex", through=[brk.name], into=ELEV_SEAT, parent=ELEV_SEAT, hh=.33)
    A.pin("MG_BracketPin", .375, (19.25, *EAR_PIN), (21.80, *EAR_PIN), through=[brk.name, ELEV_SEAT], parent=ELEV_SEAT)
    y, z = sm(*pv)
    nose = np.array(sm(SS - HS - .10, m0))
    pw = g.union(g.ex("x", g.hull_circles([(y, z, .26), (*(np.array([y, z]) * .5 + nose * .5), .16)], 20), XS - .3, XS + .3),
                 g.ex("x", [sm(SS - HS - q0, m0 + q1) for q0, q1 in ((.10, -.09), (.10, .09), (.48, .20), (.70, .85), (1.0, .60), (.60, -.14))], XS - .299, XS + .299),
                 g.cyl((XS - .95, y, z), (XS + .95, y, z), .125, 16))
    A.add("MG_StopPawl", pw, (XS, y, z), parent=brk.name, bevel=0)
    # 鼓軸一組
    dr = A.add("MG_DrumShaft", g.cyl((X_CR - 13.2, *ax), (X_CR + .62, *ax), .50, 40, ch=.03), (XS, *ax), bevel=0)
    A.turn(dr, (1, 0, 0))
    rot = math.degrees(math.atan2(*(-np.array(ES))[::-1]))        # 齒 0 朝齒條（−s）
    A.add("MG_Sector", g.ex("x", g.gear_profile(PIN_T, PIN_DP, backlash=.012, add=.95, rot=math.radians(rot)), XS - .78, XS + .78,
                            [g.hcircle(0, 0, .5005, 40)]).move(0, *ax), (XS, *ax), bevel=0)
    for i, (a, b) in enumerate(((XS - 3.5, XS - 1.75), (XS + 1.75, XS + 3.5))):
        d = g.revolve([(.5005, 0), (2.0, 0), (2.0, .12), (1.9, .12), (1.9, b - a - .12), (2.0, b - a - .12), (2.0, b - a), (.5005, b - a)], 64)
        A.add("MG_SpringDrum", d.xf(g.basis((1, 0, 0)), (a, *ax)), ((a + b) / 2, *ax), bevel=0, idx=i + 1)
    # 蝸輪、蝸桿（六頭，節圓螺旋角互餘）
    tw = lambda L, lead: 360.0 * L / lead
    lead_w = math.pi * G_D * WT / GT
    lead_g = math.pi * G_D * (W_D / G_D * GT / WT)     # tan ψ2＝(D2/T2)/(D1/T1)
    wg = g.cut(_twist(g.gear_profile(GT, GT / G_D, backlash=.11, add=.60, ded=.9), 1.0, tw(1.0, lead_g)), g.hole((0, 0, -1), (0, 0, 1), .5005, 40))
    A.add("MG_WormGear", wg.xf(_XB @ g.rotm("z", WG_PHASE), (X_CR, *ax)), (X_CR, *ax), bevel=0)
    wb = np.stack([np.array([1.0, 0, 0]), np.cross(wd, [1.0, 0, 0]), wd], 1)
    wm = _twist(g.gear_profile(WT, WT / W_D, backlash=.07, add=.29, ded=.46), 1.9, tw(1.9, lead_w))
    wm = g.union(wm, g.cyl((0, 0, -2.6), (0, 0, 1.75), .35, 32), g.cyl((0, 0, 1.585), (0, 0, 1.75), .5, 24))
    A.add("MG_Worm", wm.xf(wb, wc), wc, bevel=0)
    # 萬向接頭與下接軸
    cd = _d(CR_TILT)
    # 曲柄軸由組字器皮帶輪與中間軸下方穿過，第一個接頭在中間軸正下方附近；下接軸再往後上方到蝸桿
    t0, t1 = (np.array([X_CR, *q]) for q in CR_TUBE)        # 套管前、後端
    hb = t0 - cd * .82                                      # 曲柄轂：在套管前端之前
    j1, j2 = t0 + cd * (P.INTER_AXIS[0] - .5 - t0[1]) / cd[1], wc - wd * 2.95
    ld = (j2 - j1) / np.linalg.norm(j2 - j1)
    lo = A.add("MG_CrankShaftLower", g.cyl(j1 + ld * .46, j2 - ld * .46, .3125, 28, ch=.02), (j1 + j2) / 2, parent=ELEV_SEAT, bevel=0)
    for i, (j, u, v, ru, rv) in enumerate(((j1, -cd, ld, .3125, .3125), (j2, -ld, wd, .3125, .35))):
        A.add("MG_UniversalJoint", _joint(j, u, v, ru, rv), j, parent=lo.name, bevel=0, idx=i + 1)
    for p in ("FR_Arch", "FR_DistSupport"):         # 下接軸只穿過這兩件
        A.cut(p, g.hole(j1 + ld * 1.2, j2 - ld * 1.2, .47, 28))
    # 曲柄
    cb = np.stack([np.array([1.0, 0, 0]), np.cross(cd, [1.0, 0, 0]), cd], 1)
    y0, y1 = P.FACE_Y
    tube = g.cyl(t0, t1, CR_R, 48, ch=.05)
    zc = t0[2] + (y0 - t0[1]) * math.tan(math.radians(CR_TILT))
    # 座板在面板架右緣（27.52）外側，往後貼到 FR_DistSupport 的加工面（Y −15.5）；螺栓、定位銷位置由主控以照片量測提供
    plate = g.union(g.box(27.55, 28.60, y0, y1 - .0015, 31.45, 34.35), g.box(28.35, X_CR - .5, y0 - .55, y1 - .0015, zc - .60, zc + .60))
    bk = A.add("MG_CrankBracket", g.cut(g.union(plate, tube), g.hole(t0 - cd, t1 + cd, .3145, 32)), (t0 + t1) / 2, mat="CastIronPaint", bevel=0, parent="FR_DistSupport")
    A.screw("MG_BracketScrew", .5, 1.35, (28.02, y0, 32.84), (0, 1, 0), "hex", through=[bk.name], into="FR_DistSupport", parent="FR_DistSupport", hh=.33)
    for x, z in ((28.00, 33.90), (28.04, 31.85)):
        A.pin("MG_BracketPin", .25, (x, y0 + .02, z), (x, y0 + 1.27, z), through=[bk.name, "FR_DistSupport"], parent="FR_DistSupport")
    cs = A.add("MG_CrankShaft", g.cyl(hb - cd * .35, j1 - cd * .46, .3125, 28, ch=.02), hb, cb, parent=bk.name, bevel=0)
    A.turn(cs, cd)
    arm = g.union(g.extrude(g.hull_circles([(0, 0, .72), (0, -5.5, .45)], 32), 0, .45), g.cyl((0, 0, -.35), (0, 0, .80), .70, 32),
                  g.cyl((0, -5.5, -2.9), (0, -5.5, .1), .42, 24, ch=.12))
    A.add("MG_Crank", g.cut(arm, g.hole((0, 0, -1), (0, 0, 1), .3130, 32)), hb, cb, local=True, bevel=0)
    _guides(A)
    _front_bracket(A)


def _front_bracket(A):
    """右側的前導片座托架（EP31 Fig. 6 #24、步驟 74）：一件固定鑄件，不隨字模庫升降。

    上段是外凸、下緣內捲的蓋；下段是有 D 形窗的側板。後緣兩支六角螺栓鎖拱架右腿前面，
    右下角貼在 #12 角耳右側面，用兩支圓柱頭螺絲與兩支定位銷定位。側形由 Fig. 6 校正相機在 X 31.2–32.0 平面量得，X 與厚度 C 級。
    """
    x0, x1 = 31.9015, 32.25
    yf = arch_y(47.0)[0] - .10                      # 腿前面的加工座
    sn = lambda *q: [tuple(at(s, n)) for s, n in q]
    out = g.fillet(sn((-1.42, 2.6), (6.85, 2.6), (6.85, -10.5)) + [(yf - .0015, 47.9), (yf - .0015, 45.75), (-.75, 45.75), (-.75, 43.05), (-2.35, 43.05), (-2.75, 44.15), (-4.6, 44.62),
                   (-13.26, 44.62), (-13.30, 46.45)] + sn((-1.75, -1.3)), [.3, .3, .3, 0, 0, .1, .2, .3, .3, .3, .3, .5, .2])
    win = g.fillet([(-11.15, 52.03), (-10.55, 51.75), (-7.42, 47.75), (-7.75, 47.10), (-12.05, 47.10), (-13.16, 48.42), (-13.38, 49.35), (-13.0, 50.3)],
                   [.25, .35, .30, .30, .3, .8, .8, 1.0])
    lobe = g.fillet(sn((-1.38, 3.0), (6.85, 3.0), (6.85, -.75), (-1.80, -.75)), [.55, 1.15, .1, .1])
    arc = [(-.75 + .70 * (1 - math.cos(t)), x1 + .02 + .68 * math.sin(t)) for t in np.linspace(0, math.pi / 2, 9)]      # 下緣內捲的圓弧 (n, x)
    prof = [(-.75, x0), *arc, (2.85, x1 + .70), (3.05, x1 + .50), (3.05, x0)]
    # (n, x) 截面沿 s 擠出，再與蓋的圓角輪廓相交
    bulge = g.extrude(prof, -2.2, 7.2).xf([[0, 1, 0], [0, 0, 1], [1, 0, 0]])
    if g.signed_volume(bulge) < 0:
        bulge = bulge.flip()
    bulge = g.cut(bulge.xf(FR, at3(0, 0, 0)), g.cut(g.box(x0 - .5, x1 + 1.5, -26, 0, 44, 66), g.ex("x", lobe, x0 - 1, x1 + 2)))
    s = [g.ex("x", out, x0, x1), bulge,
         g.box(x0, 33.85, yf - .45, yf - .0015, 45.80, 47.80),                                  # 後緣翻邊
         g.box(x0, x1 + .07, -12.8, -8.25, 44.85, 46.45),                                       # 下方矩形淺凸
         g.cyl((x0, -5.45, 45.32), (x1 + .25, -5.45, 45.32), .74, 36)]                           # 右下圓凸台
    s.append(g.box(x0, x1 + .07, -.45, .45, -.45, .45).xf(FR, (0, *at(-1.35, -2.95))))
    # 往內的臂：由側板前下角往左到 X 27，前面是疊字器托座（約定表 40），再往前是入口右側與 J-5499 共用的座面（約定表 41）
    ys, yg = _FR.STACK_FIX[0][1], GB_Y
    # 橫臂在 X 30.2 以右抬高、退後，讓開疊字器的溜槽（頂 Z 44.75）與軟管；疊字器托座的耳座由橫臂往下垂，鍵桿框架右上托架鎖在旁邊的小耳座下面
    s += [g.box(27.10, 30.15, -14.03, -13.20, 44.65, 46.40), g.box(30.0, x1, -13.83, -12.85, 45.32, 46.40), g.box(27.12, 27.69, -14.10, -13.55, 42.95, 45.0),
          g.box(27.70, 28.80, ys - .05, ys + .51, 41.55, 44.15), g.box(27.72, 28.78, ys + .15, -13.5, 44.0, 44.95),
          g.box(27.08, 29.20, yg - .05, yg + .52, 45.30, 47.65), g.box(27.12, 28.60, yg + .2, -13.75, 45.32, 45.85), g.box(28.20, 28.60, yg + .2, -13.3, 45.31, 46.95)]
    fb = A.add("MG_FrontGuideBracketR", s, minus=[g.ex("x", win, x0 - 1, x1 + 1)], cast=dict(fillet=.16, round_=.06, voxel=.07), parent="FR_Arch")
    A.cut(fb, g.box(26.8, 29.5, yg - .5, yg, 45.0, 48.0), g.box(26.8, 29.5, yg - .1, yg + BAR_T5, 45.885, 46.845),       # 座面；J-5499 的橫槽
          g.box(27.6, 28.9, ys - .5, ys, 41.4, 44.3))
    A.cut(fb, g.box(x0 - .5, x0, -12.9, 0, 42, 62), g.box(x1 + .10, 34.5, yf - .0015, yf + .3, 45.5, 48.2))
    A.pad("FR_Arch", (33.12, yf, 46.8), (0, -1, 0), (1.45, 2.0), .35, sides=(1, 0, 0))
    for x, z in ((33.05, 46.3), (33.30, 47.3)):
        A.screw("MG_BracketScrew", .375, 1.1, (x, yf - .45, z), (0, 1, 0), "hex", through=[fb.name], into="FR_Arch", parent="FR_Arch", hh=.25, spot=.4)
    A.pad("FR_DistSupport", (31.90, -1.52, 44.1), (1, 0, 0), (1.5, 1.8), .3, sides=(0, 1, 0))
    A.cut("FR_DistSupport", g.box(31.90, 32.40, -3.0, -.65, 42.95, 46.0))         # 整個搭接面加工成平面
    for y, z in ((-1.55, 44.75), (-1.95, 43.5)):
        A.screw("MG_BracketScrew", .3125, .95, (x1, y, z), (-1, 0, 0), "fil", through=[fb.name], into="FR_DistSupport", parent="FR_DistSupport", spot=.3)
    for y, z in ((-1.05, 44.9), (-1.05, 43.4)):
        A.pin("MG_BracketPin", .25, (x1 - .02, y, z), (31.40, y, z), through=[fb.name, "FR_DistSupport"], parent="FR_DistSupport")


_XB = np.array([[0, 0, 1], [1, 0, 0], [0, 1, 0]], float)      # 局部 (a, b, c) → x=c, y=a, z=b
WG_PHASE = W_TILT - 90.0         # 齒 0 正對蝸桿，蝸桿的齒間正對蝸輪


def _twist(poly, L, deg, n=14):
    """斜齒輪、蝸桿：齒形沿 Z 邊前進邊旋轉，中心在 z＝0。"""
    rings = []
    for u in np.linspace(-.5, .5, n):
        a = math.radians(deg * u)
        c, s = math.cos(a), math.sin(a)
        rings.append([(c * x - s * y, s * x + c * y, L * u) for x, y in poly])
    return g.loft(rings)


def _joint(j, u, v, ru, rv):
    """萬向接頭（兩個叉與十字軸，做成一件）；u、v 為兩支軸離開接頭的方向。"""
    s = []
    n = np.array([1.0, 0, 0])
    for d, r, side in ((u, ru, n), (v, rv, np.cross(v, n))):
        s.append(g.cut(g.cyl(j + d * .32, j + d * .95, .52, 28), g.hole(j + d * .295, j + d * 1.2, r + .0005, 28)))
        b = np.stack([side, np.cross(d, side), d], 1)
        for q in (-1, 1):
            s.append(g.box(min(q * .30, q * .50), max(q * .30, q * .50), -.22, .22, -.22, .33).xf(b, j))
    w = np.cross(v, n)
    s += [g.cyl(j - n * .52, j + n * .52, .13, 16), g.cyl(j - w * .52, j + w * .52, .1295, 16)]
    return g.union(*s)


def _guides(A):
    """庫框導板（鎖在最下層庫框兩側）、承接臂、分離手柄、字模擋板。"""
    o, tag = at3(0, 0, 0), dict(R=FR, local=True, bevel=0)
    # 導板（C51-1 p.96 I-5892／5893、EP31 步驟 103）：一片平板，下端鎖在最下層庫框，三個開口槽各卡住上面一框的調整銷
    lo3 = F_MID - 3 * P.MAG_GAP
    gp = [(GS - .9, lo3 - .32), (GS + .9, lo3 - .32)]
    for k in (2, 1, 0):
        c = F_MID - k * P.MAG_GAP
        r = PIN_G + .002
        gp += [(GS + .9, c - r)] + [(GS + r * math.sin(t), c - r * math.cos(t)) for t in np.linspace(0, -math.pi, 11)] + [(GS + .9, c + r)]
    gp += [(GS + .9, F_MID + .55), (GS - .55, F_MID + .55), (GS - .9, F_MID + .2)]
    hs = GS - .45                       # 分離手柄軸的 s
    for i, (xl, d) in enumerate(((ARCH_X_IN[0], 1), (ARCH_X_IN[1], -1))):       # d：朝內的 X 方向
        xf = FX[0][0] if d > 0 else FX[1][1]
        a, b = sorted((xf - d * .0015, xf - d * .33))
        gm = lean(g.ex("x", gp, a, b), -d)
        out = lambda s: xf - d * .33 + slope(-d) * s        # 導板外面
        if i == 0:      # 手柄軸座：斜板上加一圈平的凸台
            gm = g.union(gm, g.cyl((out(hs) - .05, hs, F_MID - P.MAG_GAP / 2), (out(hs) + .15, hs, F_MID - P.MAG_GAP / 2), .40, 28))
        fg = A.add("MG_FrameGuide", gm, o, parent="MG_Frame_004", mat="SteelPaint", idx=i + 1, **tag)
        nn = edge_n(-d)
        for s in (GS - .60, GS + .60):
            A.screw("MG_BracketScrew", .3125, .95, at3(out(s), s, lo3), nn, through=[fg.name], into="MG_Frame_004", parent="MG_Frame_004")
        for s in (GS - .18, GS + .18):
            q = at3(out(s), s, lo3)
            A.pin("MG_BracketPin", .25, q + nn * .02, q + nn * .90, through=[fg.name, "MG_Frame_004"], parent="MG_Frame_004")
        # 取庫承接臂：平時收在拱架腿內側
        y = sum(arch_y(57.8)) / 2       # 腿的前後中央
        px = xl + d * .06
        p, q = sorted((px, px + d * .40))
        A.pad("FR_Arch", (px - d * .0015, y, 57.8), (d, 0, 0), .5, 1.0)
        sa = g.union(g.ex("x", g.hull_circles([(y, 57.8, .42), (y, 69.0, .28)], 24), p, q), g.cyl((q if d > 0 else p, y, 68.9), ((q if d > 0 else p) + d * .22, y, 68.9), .2, 20))
        A.add("MG_SupportArm", sa, (px, y, 57.8), bevel=0, idx=i + 1)
        if i == 0:
            # 框架分離手柄：軸在左導板外側，兩個槽之間
            a = out(hs) - .05
            h = np.array(at3(a, hs, F_MID - P.MAG_GAP / 2))
            hd = g.union(g.cyl((a - .0015, *h[1:]), (a - .50, *h[1:]), .36, 28), g.ex("x", g.hull_circles([(*h[1:], .36), (h[1] - 3.2, h[2] + .4, .18)], 24), a - .50, a - .20),
                         g.turned((a - .45, h[1] - 3.2, h[2] + .4), (-1, 0, 0), [(0, .14), (.25, .14), (.30, .20), (.75, .30), (1.35, .26), (1.55, .12)], 24))
            A.add("MG_ElevatingHandle", hd, h, parent=fg.name, bevel=0)


GSH = (-5.45, 45.32)            # 護板軸 13 的軸心 (Y, Z)：EP31 Fig. 6 桿 23 的圓凸台
GSLOT = ((-.3818, -3.15), (-.80, -3.80))        # 導引托架兩臂外側的肩螺絲 (s, n)；第一支沿庫面法向對準擒縱桿支桿
GLIFT = .97                     # 護板行程：由槽底以下升到庫口上緣以上


def _guard(A):
    """自動字模護板（EP31 Fig. 9 #11；步驟 73、140、141）：換庫時升起擋住庫口，平時降在槽底以下。

    護板兩端鎖在左、右支座上；支座有兩道沿庫面法向的槽，由導引托架兩臂外側的肩螺絲導引；連桿 J-4817 把支座接到軸 13 上的兩支桿。
    擋片在兩條側臂之間，支座在側臂下端（s −.05）之前。槽、連桿與桿長 C 級；示範不換庫，所以沒有掛驅動。
    """
    o, tag, sp = at3(0, 0, 0), dict(R=FR, local=True, bevel=0), "MG_LeverSupport"
    c0, c1, t = FX[0][1] + .05, FX[1][0] - .05, .16
    xo = (SUP_X[0][0] - .0015, SUP_X[1][1] + .0015)
    ends = ((xo[0], -1), (xo[1], 1))
    iv = lambda x, d, a, b: sorted((x + d * a, x + d * b))
    gd = [g.box(c0, c1, -.028, -.008, -1.62, -.893), g.box(c0, c1, -.17, -.008, -1.95, -1.55), g.box(xo[0] - t - .16, xo[1] + t + .16, -.17, -.075, -1.949, -1.60)]
    gd += [g.box(*iv(x, d, t + .0015, t + .1595), -.62, -.0751, -2.40, -1.601) for x, d in ends]
    U, V = (-.35, -5.25), np.array([-11.45, 45.75])         # 連桿上端 (s, n)、下端 (Y, Z)
    for i, (x, d) in enumerate(ends):
        m = g.union(g.ex("x", g.fillet([(-1.02, -5.0), (-.075, -5.0), (-.075, -2.0), (-.20, -2.0), (-.20, -1.62), (-.66, -1.62), (-1.02, -2.4)], [.2, .1, .05, 0, .05, .1, .3]), *iv(x, d, 0, t)),
                    g.ex("x", g.hull_circles([(*U, .22), (-.40, -4.7, .30)], 24), *iv(x, d, .0002, t - .0002)))
        m = g.cut(m, *[g.ex("x", g.hull_circles([(s, n, .126), (s, n - GLIFT, .126)], 20), x - 1, x + 1) for s, n in GSLOT])
        if i:           # 右支座往前的白板（Fig. 9：X 到 28.75、Z 47.85–49.63，三支螺絲）
            w = g.union(g.box(x + .0003, x + t - .0003, -15.10, -13.25, 48.15, 49.40), g.box(x + .0003, 28.75, -15.10, -14.96, 47.85, 49.63))
            m = g.union(m, w.move(*(-o)).xf(FR.T))
        ss = A.add("MG_GuardSupport", m, o, parent=sp, mat="CastIronPaint", idx=i + 1, **tag)
        for s, n in GSLOT:
            A.screw("MG_GuardScrew", .245, .50, at3(x + d * (t + .004), s, n), (-d, 0, 0), into=sp, parent=sp, hd=.38, hh=.10)
        # 連桿與下端長柱（J-4817、J-4818）、軸 13 上的桿
        uw = np.array(at(*U))
        a, b = iv(x, d, t + .004, t + .124)
        lk = A.add("MG_LockLink", g.ex("x", g.hull_circles([(*uw, .17), (*V, .17)], 24), a, b), ((a + b) / 2, *uw), parent=ss.name, bevel=0, idx=i + 1)
        A.screw("MG_GuardScrew", .164, .25, (x + d * (t + .124), *uw), (-d, 0, 0), through=[lk.name], into=ss.name, parent=ss.name, hd=.27, hh=.08)
        la, lb = ((9.66, 9.90), (28.95, 29.19))[i]
        out = sorted((x + d * (t + .14), la if d < 0 else lb))
        lv = A.add("MG_GuardLever", g.ex("x", g.hull_circles([(*GSH, .42), (*V, .19)], 36), la, lb), ((la + lb) / 2, *GSH), parent="MG_GuardShaft", mat="SteelPaint", bevel=.01, idx=i + 1)
        A.pin("MG_LockLinkStud", .19, (out[0] if d < 0 else a - .02, *V), (b + .02 if d < 0 else out[1], *V), through=[lk.name, lv.name], parent=lv.name)
        A.pin("MG_GuardTaperPin", .1875, ((la + lb) / 2, GSH[0], GSH[1] - .40), ((la + lb) / 2, GSH[0], GSH[1] + .40), through=[lv.name, "MG_GuardShaft"], parent=lv.name)
    gu = A.add("MG_MatrixGuard", g.union(*gd), o, parent="MG_GuardSupport_001", **tag)
    for i, (x, d) in enumerate(ends):
        for n in (-1.80, -2.20):
            A.screw("MG_GuardScrew", .138, .30, at3(x + d * (t + .1595), -.42, n), (-d, 0, 0), through=[gu.name], into=f"MG_GuardSupport_{i + 1:03d}", parent=gu.name, hd=.22, hh=.07)
    A.pin("MG_GuardShaft", .50, (9.12, *GSH), (32.40, *GSH), through=["MG_FrontGuideBracketL", "MG_FrontGuideBracketR", "MG_GuardLever_001", "MG_GuardLever_002"], parent="MG_FrontGuideBracketL")
    A.turn("MG_GuardShaft", (1, 0, 0))
    A.oil("MG_FrontGuideBracketL", (9.40, GSH[0], GSH[1] + .60), (0, 0, 1), d=.125, depth=.40)
    A.oil("MG_FrontGuideBracketR", (32.07, GSH[0], GSH[1] + .74), (0, 0, 1), d=.125, depth=.52)


def _cover(A, sp):
    """擒縱桿蓋 J-6263、蓋條 J-6216、四個蓋夾 J-6218（EP31 Fig. 9 #9、步驟 142）：貼在導引托架背面，遮住擒縱桿。"""
    x0, x1, y = 13.50, 25.85, SB + .0015
    cv = A.add("MG_LeverCover", g.box(x0, x1, y, y + .05, 46.15, 49.35), ((x0 + x1) / 2, y, 47.7), parent=sp.name, bevel=0)
    br = A.add("MG_LeverCoverBar", g.box(x0, x1, y + .0515, y + .21, 49.08, 49.34), ((x0 + x1) / 2, y + .1, 49.2), parent=cv.name, bevel=.01)
    for x in (15.0, 19.0, 24.0):
        A.screw("MG_CoverScrew", .164, .30, (x, y + .05, 46.45), (0, -1, 0), through=[cv.name], into=sp.name, parent=sp.name)
    for x in (14.58, 17.39, 22.93, 25.60):          # Fig. 9 讀值；最右一個往左收到蓋內
        cl = A.add("MG_LeverCoverClip", [g.box(x - .11, x + .11, y - .040, y - .0015, 48.85, 49.42), g.box(x - .11, x + .11, y - .040, y + .25, 49.352, 49.42), g.box(x - .11, x + .11, y + .2115, y + .25, 49.15, 49.42)],
                   (x, y, 49.2), parent=cv.name, bevel=0)
        A.screw("MG_CoverScrew", .112, .20, (x, y - .040, 49.18), (0, 1, 0), "flat", through=[cl.name, cv.name], into=br.name, parent=br.name)



VERGE_T = (.085, .100, .110, .125, .150)
BAR_N = (-1.006, -1.29)


def verge_t(ch):
    """verge 厚度五級：不小於 pawl 厚加 .035（槽最密的 64、65 號再厚就碰到鄰片）。"""
    t = P.CHANNELS[ch][1] - .005 + .035
    return next((v for v in VERGE_T if v >= t - 1e-9), VERGE_T[-1])


@functools.lru_cache(None)
def esc_bar():
    m = span([(.02, BAR_N[1]), (2.60, BAR_N[1]), (2.66, -1.20), (3.18, -1.20), (3.24, -1.36), (3.60, -1.36), (3.60, BAR_N[0]),
              (.02, BAR_N[0])], *ESC_D)
    return g.boolean(m, _slots(-1.5, -.9, .0015, .0025))


PB_S = (.02, .52)


@functools.lru_cache(None)
def plunger_bar():
    m = span(g.rect(PB_S[0], PL_N - .19, PB_S[1], PL_N + .13), *ESC_D)
    t = []
    for ch in range(P.CH_N):
        t.append(g.box(-.037, .037, -.6, 1.2, PL_N - .057, PL_N + .057).rot("z", -W.tilt(ch)).move(chx(ch, .2), .2, 0))
    return g.boolean(m, t)


def _escapement(A, k):
    """第 k 庫的一整組擒縱。"""
    tag = dict(R=FR, local=True)
    bar = A.add("MG_EscapementBar", esc_bar(), at3(0, 0, 0, k), **tag, bevel=0)
    pb = A.add("MG_PlungerBar", plunger_bar(), at3(0, 0, 0, k), parent=f"MG_EscEndPiece_{2 * k + 1:03d}", **tag, bevel=0, idx=k + 1)
    a, b = ESC_X
    for i, (x0, x1) in enumerate(((a - .30, a), (b, b + .30))):
        # 端塊：鎖在擒縱座端面，承接鉸桿與推桿導條
        m = g.ex("x", [(.02, BAR_N[0]), (.02, PL_N - .19), (.52, PL_N - .19), (1.05, -1.72), (1.50, -1.72), (1.90, BAR_N[0])], x0, x1,
                 [g.hcircle(*HINGE, .072, 20)] + [g.hcircle(c, -1.35, .127, 16) for c in FS_E])
        A.add("MG_EscEndPiece", lean(m, (-1, 1)[i]), at3(0, 0, 0, k), parent=bar.name, **tag, bevel=0, idx=2 * k + i + 1)
    ha, hb = (edge(HINGE[0], d) + q for d, q in ((-1, ESC_D[0] - .32), (1, ESC_D[1] + .32)))
    rod = A.add("MG_HingeRod", g.cyl((ha, 0, 0), (hb, 0, 0), .0715, 16), at3(0, *HINGE, k),
                parent=f"MG_EscEndPiece_{2 * k + 1:03d}", **tag, bevel=0)
    for ch in range(P.CH_N):
        i = 91 * k + ch + 1
        tl = P.CHANNELS[ch][1] - .005
        R = FR @ g.rotm("z", -W.tilt(ch))
        A.add("MG_Verge", verge_mesh(ch, verge_t(ch)), at3(chx(ch, HINGE[0]), *HINGE, k), parent=rod.name, **tag, bevel=0, idx=i)
        for part, s in (("MG_PawlFront", S_FRONT), ("MG_PawlRear", rear_s(ch))):
            n = HINGE[1] + (s - HINGE[0]) * math.tan(TH0)
            A.add(part, pawl_mesh(round(tl, 4)), at3(chx(ch, s), s, n, k), R, bar.name, local=True, bevel=0, idx=i)
        A.add("MG_Plunger", plunger_mesh(ch), at3(chx(ch, PL_S0), PL_S0, PL_N, k), parent=pb.name, **tag, bevel=0, idx=i)
        sp = A.add("MG_VergeSpring", _spring0(ch), at3(chx(ch, SPR_ROOT[0]), *SPR_ROOT, k), parent=bar.name, **tag, bevel=0, idx=i)
        if k == 0:
            A.shape(sp, "bend", _spring1(ch))


@functools.lru_cache(None)
def _spring0(ch):
    return spring_mesh(ch)


@functools.lru_cache(None)
def _spring1(ch):
    return spring_mesh(ch, 10.0)


# ── 操作桿、擒縱桿與支架 ─────────────────────────────────────────
SUP_X = ((10.95, 11.50), (26.42, 26.95))    # 導引托架左、右臂的 X：在第 0、90 號桿的外側
SF, SB = -16.0, -15.50                      # 導引托架正面（Fig. 9 讀值用的平面）、背面 Y
GB_Y = _FR.GUIDE_FIX["L"][0][1]             # 左右前導引托架給入口的座面 Y
GB_TOP = 44.56                              # 立柱頂的加工面
BAR_T5 = .19                                # J-5499 厚：嵌在右前導引托架座面的槽裡，前面與座面齊平，讓入口板貼得上


def _guide_support(A):
    """導引托架 J-4807（EP31 Fig. 9 #10）：一件鑄件，下緣坐在面板頂上，左右兩臂往後承接兩支支桿。外形取自 Fig. 9。"""
    bz, (kx0, kx1), (ky0, ky1) = _FR.KEYBRK["z"], _FR.KEYBRK["x"], _FR.KEYBRK["y"]
    zt, xl, xr = _FR.FP_TOP, kx0 - .26, kx1 + .05
    face = g.fillet([(12.90, zt), (xl, zt), (xl, bz), (xr, bz), (xr, 44.72), (22.44, 45.11), (24.93, 45.29), (26.44, 45.42), (26.44, 48.26), (25.47, 48.26),
                     (25.47, 47.45), (24.98, 46.79), (14.16, 46.81), (13.79, 47.25), (13.79, 48.35), (12.50, 48.35), (12.50, 46.2), (12.90, 45.6)],
                    [0, 0, .10, 0, .15, .25, 0, 0, .12, .12, .45, .5, .5, .4, .12, .12, .2, .2])
    s = [g.ex("y", face, SF, SB), g.box(kx0 - .24, xr - .001, ky0, ky1 + .05, bz, 45.05),                       # 右腳的座
         g.box(SUP_X[0][0] + .02, 13.10, -15.10, -14.45, 46.25, 47.20), g.box(12.55, 13.10, SB - .05, -14.451, 46.26, 47.199),      # 左臂根部
         g.box(25.90, 26.45, SB - .05, -14.451, 45.50, 47.199), g.box(26.40, SUP_X[1][1] - .02, GB_Y + BAR_T5, -14.45, 45.501, 47.20)]     # 右臂根部
    for x0, x1 in SUP_X:
        s += [g.ex("x", g.hull_circles([(-14.75, 46.70, .40), (*F62, .34), (*F63, .28)], 32), x0, x1),
              g.ex("x", g.hull_circles([(*F63, .28), (*at(*GSLOT[0]), .21)], 32), x0 + .001, x1 - .001)]          # 護板支座的肩螺絲座
    win = g.fillet([(13.30, 43.62), (19.65, 43.62), (19.65, 46.08), (13.30, 46.08)], .18)
    sp = A.add("MG_LeverSupport", g.cut(g.union(*s), g.ex("y", win, SF - .1, SB + .1)), (18.9, (SF + SB) / 2, 45.0), bevel=.025)
    yc = (SF + SB) / 2
    for x in (14.20, 19.04):        # J-6316，3/8 × 1，內六角
        A.screw("MG_SupportScrew", .375, 1.0, (x, yc, 43.62), (0, 0, -1), "fil", through=[sp.name], into="FR_FacePlate", parent="FR_FacePlate", hd=.5625, hh=.375)
    for x in (15.10, 18.10):        # 拉拔銷，長 1 1/16
        A.pin("MG_SupportPin", .25, (x, yc, 43.68), (x, yc, 43.68 - 1.0625), through=[sp.name, "FR_FacePlate"], parent="FR_FacePlate")
    return sp


def _front_bracket_l(A, sp):
    """左側的 Stationary Front Guide Holder Bracket（EP31 Fig. 10 #5、步驟 72）與左、右導引托架角板 J-4820、J-5499。

    立在立柱頂，側板在最上層庫框左臂的外側；往前的橫臂從間隔楔桿掃過的空間上方繞到入口左邊的鎖點。Fig. 10 沒有解出相機，外形 C 級。
    """
    x0, x1 = 9.20, 9.60
    yb = GB_Y + .40
    side = g.fillet([(-12.70, GB_TOP + .001), (-12.70, 46.30), (-14.45, 48.98), (-15.22, 48.98), (-15.22, 49.62), (-13.00, 50.90), (-9.80, 51.60), (-8.00, 50.00),
                     (-7.25, 47.50), (-7.25, GB_TOP + .001)], [0, .5, .3, 0, 0, .8, .8, .8, .8, 0])
    win = g.fillet([(-11.95, 46.10), (-13.25, 48.70), (-12.60, 49.95), (-10.20, 50.60), (-9.00, 49.40), (-8.25, 47.30), (-8.25, 46.10)], [.3, .5, .5, .5, .5, .5, .3])
    s = [g.ex("x", side, x0, x1, [win]), g.box(7.95, x1 - .001, -12.45, -7.40, GB_TOP + .0015, 45.16),
         g.box(x0 + .001, 11.639, -15.22, -14.62, 48.981, 49.60), g.box(11.20, 11.64, GB_Y, yb, 48.05, 49.60),
         g.box(x0 + .0005, x1 - .0005, -7.60, GSH[0], GSH[1] - .55, 46.40), g.cyl((x0 - .10, *GSH), (x1 + .02, *GSH), .60, 36)]        # 護板軸 13 的軸座
    br = A.add("MG_FrontGuideBracketL", g.union(*s), (9.4, -10.0, 46.0), bevel=.025, mat="CastIronPaint", parent="FR_Column")
    A.cut("FR_Column", g.box(7.85, 9.75, -12.60, -7.25, GB_TOP, 45.6))
    for y, L in ((-11.95, 1.375), (-10.60, 1.375), (-9.25, 1.375), (-7.90, 1.125)):
        A.screw("MG_BracketScrew", .375, L, (8.35, y, 45.16), (0, 0, -1), "fil", through=[br.name], into="FR_Column", parent="FR_Column")
    for y, L in ((-11.28, .875), (-8.58, 1.75)):
        A.pin("MG_BracketPin", .3125, (8.55, y, 45.14), (8.55, y, 45.14 - L), through=[br.name, "FR_Column"], parent="FR_Column")
    # J-4820：角板，一腳貼導引托架左耳的背面，一腳貼左前導引托架的右側面
    xa = 11.6415
    pl = g.union(g.box(xa, 13.45, SB + .0015, SB + .16, 47.35, 48.25), g.box(xa, xa + .16, SB + .002, -14.72, 47.351, 49.55))
    lb = A.add("MG_LeverBracketL", pl, (xa, SB, 48.0), parent=sp.name, bevel=.01)
    for x in (13.03,):              # Fig. 9 讀值
        A.screw("MG_LeverBracketScrew", .25, .4375, (x, SB + .16, 47.80), (0, -1, 0), through=[lb.name], into=sp.name, parent=sp.name)
    for y, z in ((-14.92, 49.30),):
        A.screw("MG_LeverBracketScrew", .25, .4375, (xa + .16, y, z), (-1, 0, 0), through=[lb.name], into=br.name, parent=br.name)
    # J-5499：平板，左端鎖導引托架右臂根部，右端鎖右前導引托架
    rb = A.add("MG_LeverBracketR", g.ex("y", g.fillet(g.rect(26.46, 45.90, 29.16, 46.83), .08), GB_Y + .003, GB_Y + BAR_T5 - .0015), (27.8, GB_Y, 46.4), parent=sp.name, bevel=.01)
    for (x, z), q in (((26.72, 46.13), sp.name), ((26.72, 46.61), sp.name),((27.46, 46.49), "MG_FrontGuideBracketR"), ((28.80, 46.36), "MG_FrontGuideBracketR")):        # EP31 步驟 96：右 4 支、左 2 支
        A.screw("MG_LeverBracketScrew", .25, .5, (x, GB_Y + .018, z), (0, 1, 0), "flat", through=[rb.name], into=q, parent=q, hd=.42)


def _levers(A):
    sp = _guide_support(A)
    _front_bracket_l(A, sp)
    _cover(A, sp)
    x0, x1 = SUP_X[0][0], SUP_X[1][1]
    for part, f, r in (("MG_OperatingRod", F62, .0935), ("MG_EscapementRod", F63, .1135)):
        A.pin(part, 2 * r, (x0, *f), (x1, *f), through=[sp.name], parent=sp.name, ch=.02)
    xs = [lever_x(c) for c in P.KEY_CHANNEL]
    # 梳板：兩片，各在一支支桿旁，每支桿一槽
    for i, (f, q) in enumerate(((F62, -1), (F63, 1))):
        c = np.array(f)
        r = (.155, .19)[i]
        ys = sorted((c[0] + q * (r - .06), c[0] + q * (r + .17)))
        m = g.box(SUP_X[0][1], SUP_X[1][0], *ys, c[1] - .16, c[1] + .16)
        cy = sorted((c[0], c[0] + q * (r + .035)))
        t = [g.box(x - .038, x + .038, *cy, c[1] - .3, c[1] + .3) for x in xs]
        if i:       # 擒縱桿 0 要能橫移到 1 號槽
            t[0] = g.box(xs[0] - .038, lever_x(1) + .038, *cy, c[1] - .3, c[1] + .3)
        A.add("MG_LeverComb", g.boolean(m, t), (18.9, *c), parent=sp.name, bevel=0, idx=i + 1)
    for n, x in enumerate(xs):
        A.add("MG_OperatingLever", op_mesh(0.0 if n else lever_x(1) - lever_x(0)), (x, *F62), local=True, bevel=0, idx=n + 1)
        A.add("MG_EscapementLever", esc_mesh(), (x, *F63), local=True, bevel=0, idx=n + 1)


def _declare(A):
    for n in range(90):
        for p in ("MG_OperatingLever", "MG_EscapementLever"):
            A.turn(f"{p}_{n + 1:03d}", (1, 0, 0))
    for ch in range(P.CH_N):
        A.turn(f"MG_Verge_{ch + 1:03d}", (1, 0, 0))
    for a, b, why in (("MG_OperatingLever", "MG_EscapementLever", "球頭在開口槽內"), ("MG_EscapementLever", "MG_Plunger", "推頭壓推桿前端"),
                      ("MG_Plunger", "MG_Verge", "推桿壓 verge 下臂圓頭"), ("MG_Verge", "MG_PawlFront", "pawl 球頭在 verge 窩內"),
                      ("MG_Verge", "MG_PawlRear", "pawl 球頭在 verge 窩內"), ("MG_VergeSpring", "MG_Verge", "彈簧壓 verge 後臂"),
                      ("MG_PawlFront", "MG_Matrix", "前 pawl 擋住字模耳"), ("MG_PawlRear", "MG_Matrix", "後 pawl 擋住第二個字模"),
                      ("MG_Matrix", "MG_PlateLower", "字模耳躺在槽底"), ("MG_ElevatingShaft", "MG_Sector", "齒條與升降齒輪嚙合"),
                      ("MG_Worm", "MG_WormGear", "蝸桿與蝸輪嚙合"), ("MG_StopPawl", "MG_StopShoe", "pawl 落在停止片缺口")):
        A.touch(a, b, why, .05)


def build(A):
    for k in range(4):
        _magazine(A, k)
        _escapement(A, k)
    _elevating(A)
    _levers(A)
    _guard(A)
    _declare(A)
