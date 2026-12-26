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
from .asm import nut_mesh, washer_mesh

ES, EN = W.ES, W.EN
FR = np.array([[1, 0, 0], [0, ES[0], EN[0]], [0, ES[1], EN[1]]], float)      # 欄向量＝X、坡向、法向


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
    return g.boolean(m, t)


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
F_BEAM = BARS               # 每支橫條下面都有一道樑
LIFT_S, LIFT_N = 7.4, -1.62 # 抬升凸輪軸 (s, n)
LBAR_S = 8.93               # 抬升條中心 s：在凸輪板的尾端上方
LIFT_UP = .56               # 取庫的抬升量：橫條底（n −1.331）要越過擒縱 pawl 頂（−.811），淨空 .04
LCAM_L, LCAM_X = 1.45, 2.30 # 抬升凸輪板：軸心到尾端承壓點、半寬（C51-1 p.96 的 I-3291：約 7×3 吋的板，用兩個轂套在軸上）
LCAM_A = math.degrees(math.asin((LIFT_UP + (-1.36 - LIFT_N)) / math.hypot(LCAM_L, -1.36 - LIFT_N)) - math.atan2(-1.36 - LIFT_N, LCAM_L))      # 抬滿所需的轉角

F_END = P.MAG_L                 # 庫框側臂的後端：和字模庫一樣長，最後一道樑托著端條（EP31 Fig. 7）
RIB_N, RIB_F = -2.42, -2.10     # 主樑、前橫樑中央的最低點（下一庫的板面在 −2.5，隔板鉚釘頭高 .032；照片讀 −2.4…−3.0）
# 三道主樑 (前面 s, 後面 s, 橫條後緣 s, 淺凹深, 直槽半寬, 直槽底到樑底, 中央最低 n)：Fig. 7 的亮面＝背面＋約 1/4 的底面，樑厚約 1.8 吋（C 級），各托住一支橫條
RIBS = ((10.20, 12.00, BARS[1] + .60, .31, .31, .25, RIB_N), (16.30, 18.10, BARS[2] + .60, .50, .33, .25, RIB_N),
        (23.50, F_END - .0005, BARS[3] + .47, .50, .28, .60, -2.36))           # 最後一道的下面是下一庫的護條，抬高 .06
# 側臂後端讓開分配器入口：入口框的兩腿、鎖扣與調整螺絲貼著字模庫兩側，s 23.45 以後只留到板邊；左入口托架的側板從 s 20.5 起佔到 X 8.6；
# 拱架右腿上段的內面在 X 32.50，庫框沿法向抬走時要從旁邊過
F_KEEP = ((0, 8.87, 23.45), (0, 8.66, 20.2), (32.15, 45, 23.45), (32.44, 45, 22.0))
RIB_B = RIBS[0][:2]             # 最前面那道主樑：滑柱頂座接在它下面
BRACE = ((5.75, 11.8), (7.10, F_END - .40))        # 後斜撐的兩端（離中線, s）：Fig. 7 的兩道深色斜條，連續穿過後兩道樑
WEDGE_N = -2.65                 # 最下面一框：頂座兩旁的樑下緣往中央斜降約 1.1 吋（Fig. 7）


def _ribs(low=False):
    """庫框的橫樑與斜撐（EP31 Fig. 7 的 15 號，升 3 格、沒放字模庫；三道亮樑都屬於最下面這一框）。

    主樑下緣由兩端往中央拱深，上緣中央有一段淺凹（寬約 5.6 吋）與一道圓底直槽；兩條斜撐由最前面的主樑往後外張開。
    low：最下面一框，最前面那道主樑的中段坐在滑柱頂座上。
    """
    s, t = [], []
    top, bot = F_N[0], F_N[1] + .05
    ends = lambda c: (FX[0][1] - .1 + slope(-1) * c, FX[1][0] + .1 + slope(1) * c)
    c = F_BEAM[0]
    a, b = ends(c)
    s.append(g.ex("y", [(a, bot), (XS - 1.2, RIB_F), (XS + 1.2, RIB_F), (b, bot), (b, top - .1), (a, top - .1)], c - .23, c + .23))
    for i, (c0, c1, cb, dp, r, web, nc) in enumerate(RIBS):
        a, b = ends((c0 + c1) / 2)
        w, n = (WING_X + .06, WEDGE_N) if low and i == 0 else (.6, nc)
        s.append(g.ex("y", [(a, bot), (XS - w, n), (XS + w, n), (b, bot), (b, top - .1), (a, top - .1)], c0, c1))
        # 橫條後面的樑身往上長到板底（Fig. 7：一整片寬亮的背面）；取庫時抬升後的橫條由它上面越過
        s.append(g.ex("y", [(a, top - .11), (b, top - .11), (b, N_BOT - .02), (a, N_BOT - .02)], cb, c1))
        q = N_BOT - .02 - dp
        t += [g.ex("y", g.fillet([(XS - 2.8, q), (XS + 2.8, q), (XS + 2.8, q + 2), (XS - 2.8, q + 2)], [.12, .12, 0, 0]), cb - .02, c1 + .3),
              g.ex("y", g.hull_circles([(XS, nc + web + r, r), (XS, top + 1, r)], 24), c0 - .3, c1 + .3)]
    t.append(g.box(XS - 2.8, XS + 2.8, F_BEAM[0] - .7, F_BEAM[0] + .7, top - .16, top + 1))
    for d in (-1, 1):
        s.append(g.extrude(g.thick([(XS + d * 1.3, F_BEAM[0]), (XS + d * 5.50, RIB_B[0] + .3)], .40), -1.98, top - .04))
    t.append(g.box(XS - 9, XS + 9, LBAR_S - .47, LBAR_S + .47, -1.366, top + 1))    # 抬升條
    return s, t


def cam_pocket():
    """抬升凸輪板與轂在庫框、滑柱頂板裡的空間。"""
    return g.box(XS - LCAM_X - .06, XS + LCAM_X + .06, LIFT_S - .42, LIFT_S + LCAM_L + .30, -2.05, -1.0)


@functools.lru_cache(None)
def frame_mesh(pins=True):
    s, key = [], []
    prof = g.fillet([(-.05, -.95), (3.6, -.95), (4.1, F_N[0]), (F_END, F_N[0]), (F_END, F_N[1]), (4.0, F_N[1]), (-.05, -1.78)], [.1, .3, 0, .06, .3, .5, .2])
    for c, w in zip(F_BEAM, (.5, .5, .5, .42)):
        s.append(span([(c - w, F_N[0] - .22), (c + w, F_N[0] - .22), (c + w, F_N[0]), (c - w, F_N[0])], -.12, .12))
    rb, rt = _ribs(not pins)
    ribs = g.union(g.boolean(g.union(*s, *rb), rt), *[g.extrude(g.thick([(XS + d * BRACE[0][0], BRACE[0][1]), (XS + d * BRACE[1][0], BRACE[1][1])], .46), -2.1499, F_N[0] - .0401) for d in (-1, 1)])
    s = [ribs]
    if not pins:                # 最下層：底面加厚成平座，坐在滑柱頂板上（Fig. 7）；頂座後面的兩道樑和上面三框一樣拱深
        low = g.union(g.box(0, 60, -5, RIB_B[0] - .01, -5, F_N[1] + .0499), g.box(XS - WING_X - .05, XS + WING_X + .05, RIB_B[0] - .1, RIB_B[1] + .06, -5, F_N[1] + .0499))
        s = [g.cut(g.union(ribs, g.box(XS - WING_X, XS + WING_X, 3.80, RIB_B[1], F_N[1] + .05, -1.42)), low, cam_pocket())]
    for i, d in enumerate((-1, 1)):
        a, b = FX[i]
        q = [g.ex("x", prof, a, b)]     # 最下面一框（pins 為假）沒有疊放腳與調整銷
        # 端塊座：把擒縱座的端塊鎖在側臂內側
        x0, x1 = sorted((FX[i][1 - i] + d * .05, ESC_X[i] + d * .303))
        q.append(g.box(x0, x1, .25, 1.0, -1.75, -1.02))
        # 上面三框的腳：最前面的坐在下一框的可調停靠柱上；接著兩個裝停靠柱、後腳裝調整螺絲，頭坐在下一框側臂的上面，四庫一起升降（見 _frame_fit）
        eb = lambda e0, e1, *r, i=i, d=d: g.box(*sorted((FX[i][i] + d * e0, FX[i][i] + d * e1)), *r)     # e：離側臂外面，朝外為正
        if pins:
            q += [g.box(a + .02, b - .02, TAB_S[0] - .03, TAB_S[1] + .04, ADJ_N + .27 + .0015 - P.MAG_GAP, -1.7), g.box(a + .02, b - .02, 2.8, 3.4, STUD_N[0] + .331, -1.7), g.box(a + .02, b - .02, 5.8, 6.6, STUD_N[1] + .331, -1.8), g.box(a + .04, b - .04, ADJ_S - .45, ADJ_S + .45, STUD_N[1] + .60, -1.85)]
            # 水平調整螺絲的吊耳：由側臂外側垂到下一框側臂旁邊；根部與舌的 s 錯開，三框的吊耳才不會相碰
            q += [eb(-.1, .32, 5.05, 5.35, -2.10, -1.42), eb(.02, .3199, 4.25, 5.35, -3.80, -1.90), eb(.0201, .3198, 4.25, 5.0, -4.34, -3.79)]
        # 側臂後端收窄的地方，內側用三角撐板接到最後一道樑
        q.append(g.extrude([(x, y) for x, y in ((FX[i][1 - i] + d * .15, 22.0), (FX[i][1 - i] + d * .15, 23.7), (FX[i][1 - i] - d * 1.1, 23.7))][::-d], F_N[1] + .02, F_N[0] - .05))
        s += [lean(m, d) for m in q]
        # 定位銷的座（垂在側臂下面）與定位耳（立在側臂上面，擋住上一框定位銷的頭）；銷沿 s，所以 X 不跟著板邊斜
        if pins:
            s.append(g.box(*((8.6605, 9.42) if d < 0 else (31.42, 32.18)), 20.95, 21.45, -2.40, -1.80))      # 座只夾住前端，銷的後半露在外面（Figs. 6、10）
            # 導板鍵 I-5375 橫穿側臂；鍵長 1.74 比側臂厚很多，內側加一段凸座托住（C）
            s.append(lean(eb(-1.40, -.5, KEY_S - .24, KEY_S + .24, F_MID - .25, -1.40), d))
            key.append(lean(eb(-1.5, .1, KEY_S - .0955, KEY_S + .0955, F_MID - .0955, F_MID + .0955), d))
        else:                   # 最下框：停靠片的座
            key += [lean(eb(-.60, .05, 2.795, 3.405,-.95 - .0815, 0), d), lean(eb(-.70, .05, 5.935, 6.925, F_N[0] - .1015, 0), d)]
        key.append(lean(eb(-.75, .05, TAB_S[0] - .01, TAB_S[1] + .56, TAB_N[0] - .0015, 0), d))     # 擒縱座兩端的耳坐的凹口；後面多留 .5，擒縱座要先往後退才拿得出來
        h = LOC_X[i] + d * .2315
        s.append(g.box(*sorted((h, h + d * .205)), 22.05, 22.27, -1.45, .39))
    m = g.union(*s)
    t = key + [g.box(LP_X - .46, LP_X + .46, 16.2, LP_S, -1.95, 0),       # 字模庫定位片 I-440 的座
               g.hole((arm_out(LIFT_S, -1) - 1, LIFT_S, LIFT_N), (arm_out(LIFT_S, 1) + 1, LIFT_S, LIFT_N), .2505, 28), *[g.box(x0, x1, c, 30, -5, 0) for x0, x1, c in F_KEEP]]
    return g.boolean(m, t)


def arm_out(s, d):
    """側臂外面在 s 處的 X。"""
    return (FX[0][0] if d < 0 else FX[1][1]) + slope(d) * s


GS = 8.6                                # 導板下段的基準 s（夾在抬升凸輪軸與分框桿的轂之間）
G_REAR, SLOT, KEY_S = 9.84, (9.24, .236), 9.495     # 導板有槽那一段的後緣、槽底 s 與槽半寬、鍵的 s；C51-1 p.96 I-5892：槽寬約 .47、深約 .6
F_MID = sum(F_N) / 2                    # 側臂中心 n
# 庫框的定位與抬升附件（C51-1 pp.94–97）；(s, n) 以各框自己的庫面為準
STUD_N = (-P.MAG_GAP - .95 + .0015, F_N[0] - P.MAG_GAP + .0015)     # 停靠柱、調整螺絲頭的底面：下一框側臂前段、後段的頂面
TAB_S, TAB_N = (1.45, 2.10), (-1.2885, -1.12)       # 擒縱座兩端的耳（C）
ADJ_N = TAB_N[1] + .246                 # 可調停靠柱 I-5036 頭的承面：耳上面依序是墊圈 .05、螺帽 .19
ADJ_S = 19.2                            # 調整螺絲 I-2684 的 s（後段支點；C）
LOC_X, LOC_N, LOC_S = (9.10, 31.80), -2.14, 21.0925     # 定位銷 I-5026 的 X、n、前端 s：Fig. 6 讀 s 21.0–22.3、升 1 格換算 n −2.1；X 依側臂位置（C）
LP_X, LP_S = 19.2, BARS[2] - .55        # 字模庫定位片 I-440：第三支橫條的前緣（C）


def _frame_fit(A, k):
    """庫框互相定位與停靠的零件（C51-1 pp.94–95）、抬升凸輪軸的止動環與停靠柱（pp.96–97）。

    擒縱座：最上面的用兩支螺絲鎖在庫框，下面三座各用兩支可調停靠柱 I-5036 穿過擒縱座鎖進庫框，六角頭托住上一框
    （EP31 p.28「Adjusting Banking Studs screwed to Frames through Escapements」；Weights for Export 的 Model 31 Factory Strip 第 1、6、9、12 步）。
    上面三框：停靠柱 I-5027、後腳 I-2684（附螺帽 J-463）的頭坐在下一框；最下框在對應的位置有停靠片與墊鈕。
    定位銷 I-5026 的頭由外側靠著下一框的定位耳；水平調整螺絲 I-3878 頂住下一框側臂的外面。接法由零件外形與照片位置推定，C 級。
    """
    fr, tag, up = f"MG_Frame_{k + 1:03d}", dict(R=FR, local=True, bevel=0), (0, *EN)
    o = at3(0, 0, 0, k)
    # 字模庫定位片：舌擋住第三支橫條的前緣，字模庫不會順坡往下滑；抬升 .56 後舌（高 .31）就脫開
    lp = A.add("MG_LocPiece", g.union(g.box(LP_X - .43, LP_X + .43, LP_S - .1495, LP_S - .0015, -1.93, -1.35), g.ex("y", g.fillet([(LP_X - .12, -1.36), (LP_X + .12, -1.36), (LP_X + .12, -1.02), (LP_X - .12, -1.02)], [0, 0, .06, .06]), LP_S - .1494, LP_S - .0016)),
               o, parent=fr, idx=k + 1, **tag)
    A.screw("MG_LocPieceScrew", .164, .40, at3(LP_X, LP_S - .1495, -1.64, k), (0, *ES), through=[lp.name], into=fr, parent=fr, hd=.27, hh=.10)
    for e in (-1, 1):
        A.pin("MG_LocPieceDowel", .09375, at3(LP_X + e * .30, LP_S - .149, -1.64 + e * .17, k), at3(LP_X + e * .30, LP_S - .149 + .3125, -1.64 + e * .17, k), through=[lp.name, fr], parent=fr, fit=.0005)
    for i, d in enumerate((-1, 1)):
        xm = lambda s, e=-.33: arm_out(s, d) + d * e
        s, esc = sum(TAB_S) / 2, f"MG_EscapementBar_{k + 1:03d}"
        if not k:
            A.screw("MG_Screw", .25, TAB_N[1] - ADJ_N + .62, at3(xm(s), s, TAB_N[1], k), -EN3, "fil", through=[esc], into=fr, parent=fr)
        else:
            sc = A.screw("MG_BankStudAdj", .25, .62, at3(xm(s), s, ADJ_N, k), -EN3, "hex", through=[esc], into=fr, parent=fr, hd=.44, hh=.27)
            w = .0515 if d < 0 and k > 1 else 0         # 墊圈 I-5877 只用在托住中間兩框的左邊（p.95）
            if w:
                A.add("MG_BankStudWasher", washer_mesh(.25, .44, .05), at3(xm(s), s, TAB_N[1] + .0015, k), parent=sc.name, **tag)
            A.add("MG_BankStudNut", nut_mesh(.25, .19, .44), at3(xm(s), s, TAB_N[1] + .0015 + w, k), parent=sc.name, **tag)
        if k < 3:
            for s, nb in ((3.1, STUD_N[0]), (6.2, STUD_N[1])):
                A.screw("MG_BankStud", .25, .20, at3(xm(s), s, nb + .3295, k), up, "hex", into=fr, parent=fr, hd=.45, hh=.3295)
            sc = A.screw("MG_FrameAdjScrew", .25, 1.28, at3(xm(ADJ_S), ADJ_S, nb + .31, k), up, "fil", into=fr, parent=fr, hd=.56, hh=.31)
            A.add("MG_FrameAdjNut", nut_mesh(.25, .20, .44), at3(xm(ADJ_S), ADJ_S, nb + .3985, k), parent=sc.name, **tag)
            # 定位銷與止付螺絲：止付螺絲由外側鎖住銷桿（Fig. 10 看得到螺絲頭朝外）
            x = LOC_X[i]
            pn = g.cut(g.turned((0, 0, 0), (0, 1, 0), [(0, .18), (.02, .20), (.81, .20), (.8101, .23), (1.20, .23), (1.22, .21)], 32), g.box(-.5, .5, 1.16, 1.4, -.03, .03))
            A.add("MG_FrameLocPin", pn, at3(x, LOC_S, LOC_N, k), parent=fr, **tag)
            A.cut(fr, g.hole(at3(x, 20.8, LOC_N, k), at3(x, 21.95, LOC_N, k), .2005, 32))
            A.screw("MG_LocPinScrew", .164, .25, at3(x + d * .4505, 21.22, LOC_N, k), (-d, 0, 0), "set", into=fr, parent=fr)
            # 水平調整螺絲：沿側臂外面的法向，尖端頂住下一框；止付螺絲隔著墊塊由前面鎖住
            nn, n = edge_n(d), -P.MAG_GAP - 1.60
            A.screw("MG_HorizScrew", .25, .80, at3(arm_out(4.8, d), 4.8, n, k) - nn * .8015, nn, "sq", into=fr, parent=fr, hd=.29, hh=.25)
            s = 4.8 - d * slope(d) * .17 - .131 *math.hypot(1, slope(d))
            x = xm(s, .17)
            A.pin("MG_HorizShoe", .16, at3(x, s, n, k), at3(x, s - .20, n, k), through=[fr], parent=fr)
            A.screw("MG_HorizSetScrew", .164, .1875, at3(x, s - .2015 - .1875, n, k), (0, *ES), "set", into=fr, parent=fr)
        else:
            # 最下框：前面的停靠片是角片，立板鎖在側臂外面；後面的是平片，一支螺絲一支銷；調整螺絲坐在墊鈕上
            eb = lambda e0, e1, *r: g.box(*sorted((FX[i][i] + d * e0, FX[i][i] + d * e1)), *r)
            sh = A.add("MG_BankShoeLower", lean(g.union(eb(-.585, .0815, 2.80, 3.4, -1.03, -.95), eb(.0015, .0814, 2.8001, 3.3999, -1.80, -.951)), d), o, parent=fr, idx=i + 1, **tag)
            for n in (-1.25, -1.60):
                A.screw("MG_BankShoeScrew", .19, .375, at3(arm_out(3.1, d), 3.1, n, k) - edge_n(d) * .083, edge_n(d), through=[sh.name], into=fr, parent=fr, hd=.31, hh=.13)
            xe = lambda e: FX[i][i] + d * e
            sh = A.add("MG_BankShoeUpper", lean(g.extrude(g.fillet(g.ccw([(xe(-.64), 5.94), (xe(-.02), 5.94), (xe(-.02), 6.92), (xe(-.36), 6.92), (xe(-.64), 6.80)]), [.03, .03, .15, .15, .1]), F_N[0] - .10, F_N[0]), d), o, parent=fr, idx=i + 1, **tag)
            A.screw("MG_BankShoeScrew", .19, .375, at3(xm(6.63, -.42), 6.63, F_N[0] + .001, k), (0, *-EN), through=[sh.name], into=fr, parent=fr, hd=.31, hh=.13)
            A.pin("MG_BankShoeDowel", .125, at3(xm(6.73, -.15), 6.73, F_N[0], k), at3(xm(6.73, -.15), 6.73, F_N[0] - .375, k), through=[sh.name, fr], parent=fr, fit=.0005)
            p = at3(xm(ADJ_S), ADJ_S, F_N[0], k)
            A.add("MG_AdjBank", g.turned((0, 0, 0), (0, 0, 1), [(-.40, .07), (-.11, .07), (-.1099, .18), (0, .18)], 28), p, parent=fr, **tag)
            A.cut(fr, g.hole(p - EN3 * .42, p + EN3 * .5, .0715, 20), g.hole(p - EN3 * .1115, p + EN3 * .5, .1815, 28))
    _cam_stops(A, k)


EN3 = np.array([0, *EN])
CSTUD = (6.50, -1.60)                   # 抬升凸輪軸停靠柱 I-6069 的 (s, n)：左側臂外面（C）


def _collar_angle(tip, r0, r1):
    """左止動環的桿靠在停靠柱上緣時的方向（弧度，由 −s 往 −n）。桿的外形是兩個圓的外切包絡。"""
    c = np.array([CSTUD[0] - LIFT_S, CSTUD[1] - LIFT_N])
    L, a0 = float(np.hypot(*c)), math.atan2(-c[1], -c[0])          # 柱心離軸心的距離、方向
    b = math.asin((r0 - r1) / tip)                          # 外切線相對中心線的夾角
    # 柱心到外切線的距離＝柱半徑＋.0015：L·sin(θ + b) ＝ r0 + .205 + .0015
    return a0 + math.asin((r0 + .2065) / L) - b


def _cam_stops(A, k):
    """抬升凸輪軸兩端的止動環（C51-1 pp.96–97）：左邊的環有桿，凸輪板放下時桿靠在側臂外面的停靠柱上；凸輪抬起時桿往下離開。"""
    fr, ls, lc, tag = f"MG_Frame_{k + 1:03d}", f"MG_LiftCamShaft_{k + 1:03d}", f"MG_LiftCam_{k + 1:03d}", dict(R=FR, local=True, bevel=0)
    p = at3(0, LIFT_S, LIFT_N, k)
    for d in (-1, 1):
        x0 = arm_out(LIFT_S, d)
        rg = lambda a, b: sorted((x0 + d * a, x0 + d * b))
        q = rg(.04 if d < 0 else .08, .44)       # 環的端面垂直軸線、側臂外面是斜的：右邊斜得多，離遠一點
        s = [g.cyl((q[0], 0, 0), (q[1], 0, 0), .37, 36)]
        t = [g.hole((x0 - 1, 0, 0), (x0 + 1, 0, 0), .2505, 32)]
        if d < 0:
            tip, r0, r1 = (.78, .30, .20) if k else (.80, .34, .12)
            a = _collar_angle(tip, r0, r1)
            u = (-math.cos(a), -math.sin(a))
            s.append(g.ex("x", g.hull_circles([(0, 0, r0), (u[0] * tip, u[1] * tip, r1)], 40), *rg(.32, .4401)))
            t.append(g.ex("x", g.thick([(0, 0), (u[0] * 1.2, u[1] * 1.2)], .09), *rg(.40, .60)))        # 桿面的直溝
        elif not k:
            s.append(g.ex("x", g.hull_circles([(0, 0, .34), (-.50, -.10, .10)], 36), *rg(.32, .4401)))
        nm = ("MG_CamCollarL" if d < 0 else "MG_CamCollarR") + ("" if k else "U")
        cl = A.add(nm, g.cut(g.union(*s), *t), p, parent=ls, idx=max(k, 1), **tag)
        x = x0 + d * .18
        A.pin("MG_CamCollarPin", .1875, p + (x, 0, 0) + EN3 * .4375, p + (x, 0, 0) - EN3 * .4375, through=[cl.name, ls], parent=cl.name)
        if d < 0:
            q = at3(x0 + slope(d) * (CSTUD[0] - LIFT_S), *CSTUD, k)
            st = g.turned((0, 0, 0), (d, 0, 0), [(-.25, .10), (-.24, .11), (.02, .11), (.0201, .205), (.62, .205), (.64, .19)], 32)
            A.add("MG_CamBankStud", st, q, parent=fr, **tag)
            A.cut(fr, g.hole(q + (.27, 0, 0), q - (.5, 0, 0), .1105, 24))
    # 止動螺絲 E-527：總成圖上凸輪板靠近轂的地方有螺絲孔；光桿朝上露出板面
    A.screw("MG_CamStopScrew", .164, .50, at3(XS - .55, LIFT_S + .60, LIFT_N + .37, k), -EN3, "set", into=lc, parent=lc)
    # 凸輪板上的擋條 I-3197：兩支螺絲，擋在抬升條前緣
    m = g.cut(g.box(XS - .75, XS + .75, .80, 1.05, .1015, .30), g.box(XS - .28, XS + .28, .7, 1.2, .20, .5))
    ms = A.add("MG_CamMagStop", m, p, parent=lc, idx=k + 1, **tag)
    for e in (-1, 1):
        A.screw("MG_CamMagStopScrew", .19, .36, at3(XS + e * .5, LIFT_S + .925, LIFT_N + .3015, k), -EN3, through=[ms.name], into=lc, parent=lc, hd=.24, hh=.11)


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
    A.add("MG_LiftBar" if k < 3 else "MG_LiftBarLower", span(g.rect(LBAR_S - .45, -1.36, LBAR_S + .45, N_BOT - .001), .3, -.3), o, parent=fr.name, **tag, bevel=.02)
    # 抬升凸輪軸與凸輪板（I-5896 總成）：板用兩個轂套在軸上、各一支銷；軸轉 LCAM_A 度，板尾把抬升條連同整座庫頂高 LIFT_UP
    xa, xb = arm_out(LIFT_S, -1), arm_out(LIFT_S, 1)
    c = g.cyl((xa - .45, 0, 0), (xb + .45, 0, 0), .249, 24)       # 兩端的止動環見 _cam_stops
    ls = A.add("MG_LiftCamShaft", c, at3(0, LIFT_S, LIFT_N, k), parent=fr.name, **tag, bevel=0)
    A.turn(ls, (1, 0, 0))
    lc = g.ex("z", g.fillet(g.rect(XS - LCAM_X, .20, XS + LCAM_X, LCAM_L + .12), .15), -.12, .10)
    lc = g.union(lc, *[g.cyl((XS + d * .75, 0, 0), (XS + d * 1.95, 0, 0), .33, 32) for d in (-1, 1)], *[g.box(XS + d * 1.35 - .5, XS + d * 1.35 + .5, 0, .35, -.119, .099) for d in (-1, 1)],
                 *[g.ex("x", [(LCAM_L - .75, .05), (LCAM_L + .1199, .05), (LCAM_L + .1199, .15), (LCAM_L, -1.3615 - LIFT_N), (LCAM_L - .12, -1.3615 - LIFT_N)], XS + d * 2.07 - .22, XS + d * 2.07 + .22) for d in (-1, 1)])
    lc = A.add("MG_LiftCam", g.cut(lc, g.hole((XS - 3, 0, 0), (XS + 3, 0, 0), .2505, 32)), at3(0, LIFT_S, LIFT_N, k), parent=ls.name, **tag, bevel=0)
    for j, d in enumerate((-1, 1)):
        A.pin("MG_LiftCamPin", .1875, at3(XS + d * 1.0, LIFT_S, LIFT_N + .32, k), at3(XS + d * 1.0, LIFT_S, LIFT_N - .32, k), through=[lc.name, ls.name], parent=lc.name, idx=2 * k + j + 1)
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


# ── 換庫：升降滑柱、齒條與齒輪、彈簧鼓、蝸桿蝸輪、萬向接頭、曲柄 ────────────────
# 滑柱與庫面垂直，最下面的庫框用四支六角螺栓鎖在它的頂端（EP31 Fig. 8）。這一節用 (s, m)：m＝離最上層庫面的深度＝−n。
# 鼓軸的位置由 EP31 Figs. 6、11 交會，滑柱、齒條、齒輪、鼓筒的相對尺寸由 C51-1 p.119 的剖面圖按比例量（1 吋＝35.2 像素，寬 1300 的縮圖）。
XS = 20.5                               # 滑柱中心 X（＝字模庫上端的中線，下端的扇形是歪的）
AX_D = np.array([7.60, 40.85])          # 鼓軸 (Y, Z)
S_DR = float((AX_D - np.array(P.MAG_LO)) @ ES)
M_PIN = -float((AX_D - np.array(P.MAG_LO)) @ EN)
M_TOP = 3 * P.MAG_GAP - F_N[1] - .05 + .0015        # 滑柱頂（最下面庫框橫樑的底）
PIN_T, PIN_DP = 60, 4 * math.pi         # 升降扇形齒輪：周節 .25，整圈 15 吋；三個庫距轉 180°，所以只要一段扇形
PIN_R = PIN_T / PIN_DP / 2
SH_S = (S_DR - 3.72, S_DR - 1.75)       # 滑柱前、後面 s；齒條埋在後面的槽裡
# 下面三個由 Fig. 7（2026-12-24 重解的相機、升 2 格）量：只取半寬。庫框對稱特徵的中點讀到 X 20.3–20.95，相機的 X 殘差約 ±.35，中線不跟著移
SH_W = .84                              # 滑柱半寬：停止片亮面 X 19.99–21.7
WING_X = 5.95                           # 滑柱頂凸緣半寬：兩端 X 15.0、26.9
BOLT_X = 5.40                           # 下框四支六角螺栓離中線：後面一對 X 15.25、26.07
M_END = M_PIN + 3 * P.MAG_GAP + 1.0     # 滑柱下端
# 軸殼前、後面 s：前面對齊 #18 兩頰後面的平面（過 (Y 1.61, Z 39.57)；Fig. 8，離鼓軸 5.5 吋）；後面由 Fig. 11 左右輪廓線擬合，離鼓軸 .45（Fig. 8 讀 .7）
TB_S = (float((np.array([1.61, 39.57]) - np.array(P.MAG_LO)) @ ES), S_DR - .45)
# 半寬：Fig. 11 擬合 1.47、Fig. 7 上段讀 1.80，左面要在 X 18.80 以右（皮帶口），取 1.65；中心 Fig. 7 讀 X 20.5
TB_W, TB_M = 1.65, (12.60, 28.0)        # 軸殼半寬、鑄件上下端
DRUMS = ((14.85, 18.75), (22.20, 26.20))        # 左、右彈簧筒 X
DRUM_R = 4.30                           # 半徑：Fig. 6 讀 4.0–4.45
WT, GT, W_D, G_D = 8, 48, 1.3, 4.2      # 蝸桿頭數、蝸輪齒數、節圓徑：曲柄一圈＝蝸輪 1/6 圈＝升降 2.5 吋
X_W = 28.2                              # 蝸輪、蝸桿的中心 X：蝸桿管後蓋由 Figs. 6 × 11 交會得 28.31
X_CR = 29.95                            # 曲柄軸。EP31 Fig. 6 讀值 29.71；往右 .24 讓開組字器皮帶輪與傘齒輪
CR_TUBE = np.array([[-22.07, 33.85], [-11.0, 34.3]])        # 曲柄軸線上兩點 (Y, Z)：EP31 Fig. 6 校正讀值
CR_TILT = math.degrees(math.atan2(*(CR_TUBE[1] - CR_TUBE[0])[::-1]))        # 往後上升 2.3°
CR_Y = (-22.30, -12.90)                 # 曲柄座套管前、後端 Y：Fig. 6
CR_L = 5.83                             # 曲柄臂長：Fig. 6
W_TILT = 6.0                            # 蝸桿軸的仰角（往後上方）：Fig. 6 讀 3–9°
ARCH_X_IN, arch_y = _FR.ARCH_X_IN, _FR.arch_y       # 拱架左、右腿內面 X；腿在高度 z 的前、後緣 Y
ELEV_SEAT = "FR_ElevBracketSupport"     # 升降托架的座：EP31 Fig. 8 #18，兩頰 X 19.2–20.0、21.0–21.85
EAR_X = (_FR.CHEEK18[1][1], _FR.CHEEK18[0][0])      # #18 兩片夾板之間的槽（槽底 Z 37.30、前壁 Y −1.94）
EAR_BOLT, EAR_PIN = (-1.11, 41.06), (.50, 38.47)    # 托架舌片的螺栓、定位銷 (Y, Z)：Fig. 8 側視圖


def sm(s, m):
    return at(s, -m)


def _d(deg):
    return np.array([0, math.cos(math.radians(deg)), math.sin(math.radians(deg))])


def worm_center():
    a = math.radians(W_TILT)
    return np.array([X_W, *(AX_D + (W_D + G_D) / 2 * np.array([math.sin(a), -math.cos(a)]))])


def shift(k):
    """升起 k 個庫距時（第 k+1 層成為操作中的庫）各件的位移與轉角；示範行不換庫，供檢查與日後動畫使用。"""
    d = EN * P.MAG_GAP * k
    return {"MG_ElevatingShaft": {"y": d[0], "z": d[1]}, "MG_DrumShaft": {"rx": 60.0 * k}, "MG_CrankShaft": {"turn": 360.0 * k}}


def _rack():
    """齒條側形 (s, m)：節線與扇形齒輪的節圓相切。"""
    p, h = math.pi / PIN_DP / 2, 1 / PIN_DP
    line, t = S_DR - PIN_R, math.tan(math.radians(20))
    a = p / 2 - .004
    pts = []
    n0, n1 = -4, 34                     # 齒條涵蓋整個行程
    for i in range(n0, n1):
        c = M_PIN + (i + .5) * 2 * p    # 正常位置齒輪的齒中心朝齒條，對到齒條的齒間
        pts += [(line - .97 * h - .02, c - a - (.97 * h + .02) * t), (line + .95 * h, c - a + .95 * h * t), (line + .95 * h, c + a - .95 * h * t),
                (line - .97 * h - .02, c + a + (.97 * h + .02) * t)]
    return [(line - .45, pts[0][1])] + pts + [(line - .45, pts[-1][1])]


def _slab(poly, x0, x1, holes=()):
    """(s, m) 平面上的輪廓沿 X 擠出，斜面局部座標。"""
    return g.ex("x", [(s, -m) for s, m in poly], x0, x1, [[(s, -m) for s, m in h] for h in holes])


M_PW = 13.30                            # 停止 pawl 的 m（正常位置落在最上面的缺口）


def _shoe():
    """停止片 (s, m)：貼在滑柱後面，四個缺口、間距一個庫距。"""
    b, f = SH_S[1] + .0005, SH_S[1] + .40
    top = M_PW - 1.18                       # 上緣：Fig. 7（升 3 格）讀 m 12.0；上緣中央開一道 .54 寬的槽，和頂座的直槽相連
    q = [(b, top), (f, top)]
    for i in range(4):
        c = M_PW + P.MAG_GAP * i
        q += [(f, c - .20), (f - .24, c - .145), (f - .24, c + .145), (f, c + .20)]
    q += [(f, M_PW + 7.95), (b, M_PW + 7.95)]
    m = _slab(q, XS - SH_W, XS + SH_W)
    slot = lambda x, c: g.ex("y", g.hull_circles([(x, -c - .10, .137), (x, -c + .10, .137)], 20), b - 1, b + .2001)         # 螺絲的長圓孔
    return g.cut(m, g.ex("y", g.hull_circles([(XS, -M_PW + .72, .27), (XS, -M_PW + 3, .27)], 20), b - 1, f + 1), _slab([(b - 1, M_PIN - 2.35), (f + 1, M_PIN - 2.35), (f + 1, M_PIN), (b - 1, M_PIN)], XS - .52, XS + .52),       # 下端開叉，讓開扇形齒輪
                 *[slot(XS + d * SHOE_X, c) for d in (-1, 1) for c in SHOE_M])


SHOE_X, SHOE_M = .54,(M_PW + .78, M_PW + 5.6)      # 停止片螺絲：離中線（Fig. 7）、m（C51-1 p.130 的比例）


def _elevating(A):
    """升降機構（EP31 Figs. 6–8、11；C51-1 pp.118–133）。

    滑柱在軸殼（I-4910）裡上下；軸殼後面是停止 pawl，左右各掛一個固定不轉的彈簧筒，筒裡的發條纏在鼓軸的輪轂上；
    鼓軸中央鍵著扇形齒輪，咬滑柱後面的齒條；右端是蝸輪箱。蝸輪箱托架下面有一支拉桿接到 FR_ElevSupport。
    """
    o, tag, ax = at3(0, 0, 0), dict(R=FR, local=True, bevel=0), AX_D
    flat = lambda *b: g.box(*b).xf(FR, o)           # 斜面座標的方塊 (x0, x1, s0, s1, n0, n1)
    s0, s1 = SH_S
    # 滑柱：斷面是後面開槽的方柱，槽裡嵌齒條；頂端張開成鎖庫框的平板與兩片肋（Fig. 7）
    line = S_DR - PIN_R
    # V 形鑄件的側形（Fig. 7，升 3 格）：離座面 .95 吋以內兩端直邊，下緣斜到離中線 1.95 吋、深 2.6，再收到滑柱兩側、深 4.1
    half = [(WING_X - .15, 0), (WING_X - .15, .95), (5.50, 1.45), (1.90, 2.58), (1.48, 2.91), (SH_W, 4.10)]
    wing = [(x, -M_TOP - n) for x, n in half] + [(-x, -M_TOP - n) for x, n in half[::-1]]
    sc = (s0 + s1) / 2
    sh = [g.box(XS - SH_W, XS + SH_W, s0, s1, -M_END, -M_TOP),
          g.ex("y", [(XS + x, n) for x, n in wing], s1 - .55, s1 - .0005),
          g.ex("z", g.fillet([(XS - WING_X, 3.80), (XS + WING_X, 3.80), (XS + WING_X, 11.05), (XS - WING_X, 11.05)], .5), -M_TOP - .40, -M_TOP)]
    sh.append(g.box(XS - WING_X, XS + WING_X, 11.04, RIB_B[1] - .05, -M_TOP - .75, -M_TOP - .0005))        # 頂板後緣往下的厚邊（Fig. 7：接縫以下亮面高約 .9 吋）
    # 中央兩片往外張的肋（離中線 1.28 收到 .90，下端在停止片上緣），夾著一道圓底直槽
    sh += [g.boolean(_slab([(s0, M_TOP), (s1 + .9, M_TOP), (s1 + .9, M_TOP + .9), (s1 + .3, M_TOP + 2.75), (s0, M_TOP + 2.75)], XS - 1.6, XS + 1.6),
                     [g.ex("y", [(XS + d * .33, -M_TOP - 3), (XS + d * .90, -M_TOP - 3), (XS + d * .90, -M_TOP - 2.7), (XS + d * 1.28, -M_TOP - 1.1), (XS + d * 1.28, -M_TOP), (XS + d * .33, -M_TOP)], 0, 20)], "INTERSECT") for d in (-1, 1)]
    n4 = -3 * P.MAG_GAP + LIFT_N                    # 最下層抬升凸輪軸與凸輪板：頂板上面留出空間
    sh = g.cut(g.union(*sh), g.box(XS - .50, XS + .50, line - .40, s1 + 1, -(M_END + 1), -(M_PIN - 2.6)), g.hole((XS - 7, LIFT_S, n4), (XS + 7, LIFT_S, n4), .29, 28),
               g.box(XS - LCAM_X - .06, XS + LCAM_X + .06, LIFT_S - .40, LIFT_S + LCAM_L + .28, n4 - .38, n4 + 3),
               g.ex("y", g.hull_circles([(XS, -M_TOP - 3.25, .25), (XS, -M_TOP + 1, .25)], 24), s1 - .20, 11.0))
    sh = g.union(sh, _slab(_rack(), XS - .4995, XS + .4995))
    shaft = A.add("MG_ElevatingShaft", sh, o, parent=ELEV_SEAT, **tag)
    k = 3 * P.MAG_GAP
    for x in (XS - BOLT_X, XS + BOLT_X):            # 下架的四支六角螺栓：由下往上鎖進最下層庫框
        for s in (4.35, 10.72):                     # 後面一對讓開 s 10.20 的分框軸
            A.screw("MG_FrameBolt", .375, .85, at3(x, s, -M_TOP - .40), (0, *EN), "hex", through=[shaft.name], into="MG_Frame_004", parent=shaft.name, hh=.27)
    shoe = A.add("MG_StopShoe", _shoe(), o, parent=shaft.name, **tag)
    for m in SHOE_M:                                # E-9：上下各一對，並排（C51-1 p.130 的 I-7986 有兩對長圓孔；Fig. 7 看得到上面那一對）
        for x in (XS - SHOE_X, XS + SHOE_X):
            A.screw("MG_ShoeScrew", .25, .75, at3(x, SH_S[1] + .40, -m), -np.array([0, *ES]), "fil", through=[shoe.name], into=shaft.name, parent=shaft.name, seat=.20, hd=.36, hh=.15)
    A.cut("FR_Arch", g.box(XS - 2.05, XS + 2.05, -.80, .40, 46.4, 49.6))       # 軸殼與滑柱由拱架橫腹板中段穿過（Fig. 7：被停止 pawl 座遮住的範圍）

    # 軸殼（I-4910）
    r4 = lambda w, a, b, r: g.fillet([(XS - w, a), (XS + w, a), (XS + w, b), (XS - w, b)], r)
    m0, m1 = TB_M
    up = S_DR - .40                                 # 上段後面：停止 pawl 座鎖在這裡
    br = [g.extrude(r4(TB_W, TB_S[0], up, .9), -15.6, -m0).xf(FR, o), g.extrude(r4(TB_W, TB_S[0], TB_S[1], 1.3), -m1, -15.3).xf(FR, o),
          g.cyl((DRUMS[0][1] + .02, *ax), (DRUMS[1][0] - .02, *ax), 1.15, 40), g.cyl((XS - .96, *ax), (XS + .96, *ax), 2.95, 64),
          g.ex("x", g.hull_circles([(*EAR_BOLT, .80), (*EAR_PIN, .66), (*sm(TB_S[0] + .5, 14.2), .06), (*sm(TB_S[0] + .5, 22.2), .06)], 32), EAR_X[0] + .0015, EAR_X[1] - .0015)]
    lk = S_DR - DRUM_R - .75                        # 彈簧筒定位栓的 s
    for d in (-1, 1):                               # 往兩側伸到彈簧筒前面的臂（I-4998 的座）
        a, b = sorted((XS + d * 1.40, XS + d * 3.1))
        br.append(flat(a, b, lk - .45, lk + .38, -M_PIN - .5, -M_PIN + .5))
        a, b = sorted((XS + d * 1.40, XS + d * 1.66))
        br.append(flat(a, b, lk - .45, TB_S[0] + .6, -M_PIN - .5, -M_PIN + .5))
    br.append(flat(XS - .80, XS + .80, TB_S[1] - .30, TB_S[1] + .07, -19.35, -16.05))      # pawl 座到齒輪蓋之間的直板面（Fig. 7：寬約 1.6、長約 3.4）
    minus = [flat(XS - SH_W - .06, XS + SH_W + .06, s0 - .05, s1 + .45, -m1 - 1, -m0 + 1), g.cyl((XS - .56, *ax), (XS + .56, *ax), 2.62, 64)]
    brk = A.add("MG_ElevatingBracket", br, (XS, *sm(sc, M_PIN)), minus=minus, cast=dict(fillet=.20, round_=.08, voxel=.10), parent=ELEV_SEAT)
    # 加工面：滑柱的導槽、齒輪室、軸承孔、pawl 的導孔、下端座
    A.cut(brk, flat(XS - SH_W - .002, XS + SH_W + .002, s0 - .002, s1 + .002, -m1 - 1, -m0 + 1), flat(XS - SH_W - .04, XS + SH_W + .04, s1 - .1, s1 + .47, -m1 - 1, -m0 + 1),
          g.cyl((XS - .56, *ax), (XS + .56, *ax), 2.62, 64), g.hole((XS - 4, *ax), (XS + 4, *ax), .502, 40),
          flat(XS - 3, XS + 3, up, up + 1, -15.25, -m0 + 1), flat(XS - .53, XS + .53, s1, up + 1, -M_PW - .86, -M_PW + .163),          # 爪槽往下長 .70（在爪座底下看不到）：爪座連爪要先往後、再往下，才讓得開拱架橫腹板
          flat(EAR_X[1] - .0015, 23.0, TB_S[0] - 3.5, TB_S[0], -24.0, -13.0), flat(18.0, EAR_X[0] + .0015, TB_S[0] - 3.5, TB_S[0], -24.0, -13.0),
          *[g.cyl((x, *ax), (x + d * 6, *ax), 4.42, 72) for x, d in ((DRUMS[1][0] - .02, 1), (DRUMS[0][1] + .02, -1))])
    # 升降架在最低位置時，頂座的 V 形鑄件伸進軸殼上口：上口兩側照它的側形讓開
    gw = [(x + .06, n) for x, n in half[-3:]] + [(SH_W + .05, half[-1][1] + .06)]
    A.cut(brk, g.ex("y", [(XS + x, -M_TOP - n) for x, n in [(gw[0][0], 0)] + gw] + [(XS - x, -M_TOP - n) for x, n in ([(gw[0][0], 0)] + gw)[::-1]], s1 - .61, s1 + .06).xf(FR, o))
    for d in (-1, 1):                               # pawl 座下方兩側的大頭開槽螺絲（Fig. 7：離中線 1.17–1.24）
        p, u = at3(XS + d * 1.22, TB_S[1] - .40, -15.72), np.array([0, *ES])
        A.cut(brk, g.hole(p, p + u * 1.2, .44, 32))     # 平座直徑約 .9（Fig. 7 的 D 形亮面）
        A.screw("MG_CasingScrew", .375, .60, p, -u, "round", into=brk, parent=brk.name, hd=.60, hh=.11)
    # 齒輪蓋（Fig. 8 的 11 號）：弧形板，蓋住齒輪室後面的開口，兩端各兩支螺絲
    th = math.degrees(math.atan2(ES[1], ES[0]))
    arc = lambda r0, r1, h, x: g.ex("x", [(ax[0] + r * math.cos(math.radians(t)), ax[1] + r * math.sin(math.radians(t)))
                                          for r, t in [(r0, t) for t in np.linspace(th - h, th + h, 40)] + [(r1, t) for t in np.linspace(th + h, th - h, 40)]], XS - x, XS + x)
    # 窗開到齒輪全徑：軸抽掉以後齒輪由這裡往後拿出來，滑柱才能往上抽（WT p.34 第 39 步）
    A.cut(brk, flat(XS - .5595, XS + .5595, S_DR, S_DR + 3.6, -M_PIN - 2.58, -M_PIN + 2.58), arc(2.94, 3.6, 66, 1.00))
    # 蓋面中央是凹進去的長方框（Fig. 7：螺絲下方約 .5 吋開始，寬約 .95）
    cv = A.add("MG_SectorCover", g.cut(g.union(arc(2.9415, 3.05, 64, .95), arc(3.045, 3.22, 41, .93)), arc(3.11, 3.6, 37, .49)), (XS, *(ax + np.array(ES) * 3)), parent=brk.name, mat="SteelPaint", bevel=0)
    for t in (th - 47, th + 47):
        u = np.array([0, math.cos(math.radians(t)), math.sin(math.radians(t))])
        for x in (XS - .76, XS + .76):              # Fig. 7：離中線 .75–.77
            A.screw("MG_SectorCoverScrew", .19, .30, np.array([x, *ax]) + u * 3.05, -u, "round", through=[cv.name], into=brk, parent=brk.name, hd=.30)

    # 停止 pawl（I-5851）在座（I-7990）的橫槽裡進退；右端（Fig. 7 由後面看是左邊）的桿（I-6714）被彈簧（I-7993）往下拉，指頭把 pawl 頂進缺口
    pv = (S_DR + .78, M_PW + .95)
    # Fig. 7：座是寬 1.75、長約 2.4 的平板，兩側隔一道窄縫各有一個寬 .38 的方耳托住 pawl 軸，兩耳在板底相連
    gd = [flat(XS - .875, XS + .875, up + .0015, up + .75, -15.2, -m0), flat(XS - 1.36, XS + 1.36, up + .0015, up + .30, -14.65, -13.40),
          *[flat(XS + a, XS + b, up + .0015, pv[0] + .31, -14.65, -13.40) for a, b in ((-1.36, -.98), (.98, 1.36))]]
    gd = g.cut(g.union(*gd), flat(XS - .53, XS + .53, up - 1, up + 2, -M_PW - .163, -M_PW + .163), flat(XS - .19, XS + .19, S_DR + .26, up + 2, -M_PW - .85, -M_PW + .20), g.hole((XS - 2, *sm(*pv)), (XS + 2, *sm(*pv)), .1885, 24))
    gu = A.add("MG_PawlGuide", gd, (XS, *sm(up, 14)), parent=brk.name, mat="CastIronPaint", bevel=.02)
    for x, m in ((XS - .45, 14.75), (XS + .45, 14.67)):
        A.screw("MG_GuideScrew", .25, .95, at3(x, up + .75, -m), -np.array([0, *ES]), "fil", through=[gu.name], into=brk.name, parent=brk.name, hd=.36)
    tip = SH_S[1] + .19
    pw = _slab([(tip, M_PW - .11), (tip, M_PW + .11), (tip + .24, M_PW + .160), (S_DR + .62, M_PW + .160), (S_DR + .62, M_PW - .160), (tip + .24, M_PW - .160)], XS - .5285, XS + .5285)
    pw = g.cut(pw, _slab([(S_DR + .30, M_PW - 1), (S_DR + .50, M_PW - 1), (S_DR + .50, M_PW + 1), (S_DR + .30, M_PW + 1)], XS - .17, XS + .17))
    A.add("MG_StopPawl", pw.xf(FR, o), at3(XS, S_DR, -M_PW), parent=gu.name, bevel=0)
    p3 = lambda x, s, m: np.array([x, *sm(s, m)])
    ps = A.add("MG_PawlShaft", g.cyl(p3(XS - 1.44, *pv), p3(XS + 2.9, *pv), .1865, 24), p3(XS, *pv), parent=gu.name, bevel=0)
    A.turn(ps, (1, 0, 0))
    # 指桿 I-7992：套在軸上，固定螺絲由下面鎖；軸抽掉後它才能連 pawl 一起往後拿出來
    fg = A.add("MG_PawlFinger", g.cut(g.union(g.ex("x", g.hull_circles([(*sm(*pv), .30), (*sm(S_DR + .40, M_PW + .30), .095)], 20), XS - .15, XS + .15),
                                              g.ex("x", g.hull_circles([(*sm(S_DR + .40, M_PW + .30), .095), (*sm(S_DR + .40, M_PW - .05), .095)], 20), XS - .15, XS + .15)),
                                      g.hole(p3(XS - 1, *pv), p3(XS + 1, *pv), .1870, 24)), p3(XS, *pv), parent=ps.name, bevel=0)
    dn = p3(XS, pv[0], pv[1] + 1) - p3(XS, *pv)
    A.pin("MG_PawlSetScrew", .25, p3(XS, *pv) + dn * .189, p3(XS, *pv) + dn * .50, through=[fg.name], parent=fg.name, idx=3)
    le = (pv[0] + .72, pv[1] - .10)                 # 桿的下端：往後伸，彈簧往下拉
    lv = A.add("MG_PawlLever", g.cut(g.union(g.ex("x", g.hull_circles([(*sm(*pv), .34), (*sm(*le), .15)], 24), XS + 2.35, XS + 2.58), g.cyl(p3(XS + 2.3501, *pv), p3(XS + 2.85, *pv), .32, 24),
                                                     g.cyl(p3(XS + 2.4, *le), p3(XS + 2.96, *le), .05, 16)),
                                             g.hole(p3(XS + 2, *pv), p3(XS + 4, *pv), .1870, 24)), p3(XS + 2.7, *pv), parent=ps.name, bevel=0)
    _pawl_rod(A, ps, np.array(sm(*pv)))
    A.pin("MG_PawlSetScrew", .25, p3(XS + 2.70, *pv) + [0, 0, .189], p3(XS + 2.70, *pv) + [0, 0, .50], through=[lv.name], parent=lv.name, idx=2)
    hk = (S_DR + .20, 17.9)                         # 下端的鉤柱
    A.pin("MG_SpringStud", .10, p3(XS + TB_W - .45, *hk), p3(XS + 2.98, *hk), through=[brk.name], parent=brk.name)
    a, b = p3(XS + 2.78, *le), p3(XS + 2.78, *hk)
    e = (b - a) / np.linalg.norm(b - a)             # 兩端的鉤繞過柱子的外側
    a, b = a - e * .0755, b + e * .0755
    L = float(np.linalg.norm(b - a))
    # 線圈長 2.6 吋，上端是一段直腳接到桿上（Fig. 7；照片上那段連接件看不清楚，做成彈簧自己的長鉤，C 級）
    A.add("MG_PawlSpring", g.helix_spring(L, .30, .045, 34, f"hook+0+{L - .30 - 2.6:.4f}").xf(g.basis(b - a, ref=(1, 0, 0)), a), a, parent=brk.name, bevel=0)
    # 螺栓由右頰穿過舌片，鎖入左頰；定位銷三件對穿
    # 1 吋大螺栓 I-2514 由右頰穿過舌片與左頰，左邊是螺帽 I-2515；座面車成直徑 2 吋的平座（Fig. 8 側視圖的圓）
    xl, xr = _FR.CHEEK18[1][0], _FR.CHEEK18[0][1]       # #18 兩片夾板的外面
    A.pad(ELEV_SEAT, (xr, *EAR_BOLT), (1, 0, 0), .98, .25)
    A.pad(ELEV_SEAT, (xl, *EAR_BOLT), (-1, 0, 0), .98, .25)
    A.cut(ELEV_SEAT, flat(15, 28, TB_S[0] - .0015, TB_S[0] + 6, -m1 - 1, -m0 + 2))      # 兩頰後面讓開軸殼
    sb = A.screw("MG_SeatBolt", 1.0, 3.55, (xr, *EAR_BOLT), (-1, 0, 0), "hex", through=[brk.name, ELEV_SEAT], parent=ELEV_SEAT, hd=1.375, hh=.95)
    A.add("MG_SeatNut", g.cut(nut_mesh(1.0, .95, 1.5625), g.cyl((0, 0, -1), (0, 0, 2), .505, 48)).xf(g.basis((-1, 0, 0)), (xl - .0005, *EAR_BOLT)), (xl, *EAR_BOLT), parent=sb.name, bevel=0)
    A.pin("MG_BracketPin", .375, (19.40, *EAR_PIN), (21.525, *EAR_PIN), through=[brk.name, ELEV_SEAT], parent=ELEV_SEAT)
    A.cut(ELEV_SEAT, g.hole((21.4, *EAR_PIN), (xr + .2, *EAR_PIN), .1895, 28))        # 右夾板鑽穿，銷由右邊打進、打出
    A.route(sb, [(3.95, 0, 0), (0, 1, 1)])          # 螺栓往右抽，拱架右腿離頭 4 吋，再往後上方拿開
    # 鼓軸、扇形齒輪、彈簧筒（筒固定，發條外端勾在筒壁、內端勾在輪轂）
    cx = lambda q, x: q.xf(g.basis((1, 0, 0)), (x, *ax))
    dr = A.add("MG_DrumShaft", g.cyl((DRUMS[0][0] - .01, *ax), (X_W + 1.62, *ax), .50, 40, ch=.03), (XS, *ax), bevel=0)
    A.turn(dr, (1, 0, 0))
    rot = math.atan2(*(-np.array(ES))[::-1])        # 齒 0 朝齒條（−s）；升庫時齒輪往 +X 轉，用到齒 0 到另外半圈
    sec = g.ex("x", g.gear_profile(PIN_T, PIN_DP, backlash=.010, add=.95, rot=rot), XS - .42, XS + .42, [g.hcircle(0, 0, .5005, 40)])
    t = np.linspace(rot + math.radians(22), rot + math.radians(152), 24)
    sec = g.cut(sec, g.ex("x", [(1.25 * math.cos(q), 1.25 * math.sin(q)) for q in t] + [(4 * math.cos(q), 4 * math.sin(q)) for q in t[::-1]], XS - 1, XS + 1))
    A.add("MG_Sector", sec.move(0, *ax), (XS, *ax), bevel=0)
    for i, (a, b) in enumerate(DRUMS):              # 筒蓋都在外側：左筒把 a、b 對調，軸向 −X
        L, out = b - a, (-1, 1)[i]
        a, b = (a, b)[::out]
        cx = lambda q, x: q.xf(g.basis((out, 0, 0)), (x, *ax))
        shell = g.revolve([(.502, 0), (DRUM_R, 0), (DRUM_R, .30), (DRUM_R - .07, .33), (DRUM_R - .07, L - .3501), (3.90, L - .3501), (3.90, .35), (1.05, .35), (1.05, .45), (.502, .45)], 96)
        dm = A.add("MG_SpringDrum", cx(shell, a), ((a + b) / 2, *ax), parent=brk.name, bevel=0, idx=i + 1)
        cv = g.revolve([(.502, L - .45), (1.05, L - .45), (1.05, L - .35), (DRUM_R, L - .35), (DRUM_R, L - .06), (DRUM_R - .06, L), (.9, L), (.502, L)], 96)
        cv = A.add("MG_DrumCover", cx(cv, a), (b, *ax), parent=dm.name, bevel=0, idx=i + 1)
        A.add("MG_SpringHub", cx(g.revolve([(.5005, .47), (1.25, .47), (1.25, L - .47), (.5005, L - .47)], 48), a), ((a + b) / 2, *ax), bevel=0, idx=i + 1)
        for j in range(2):
            w0 = .50 + j * (L - 1.0) / 2 + .02
            th = np.linspace(0, 2 * math.pi * 7, 7 * 28 + 1)
            r = np.where(th < 1.2, 1.284 + .02 * th / 1.2, np.where(th > th[-1] - 1.2, 3.869 - .02 * (th[-1] - th) / 1.2, np.interp(th, [1.2, th[-1] - 1.2], [1.31, 3.845])))
            sp = g.thick([(q * math.cos(u), q * math.sin(u)) for q, u in zip(r, th)], .05)
            A.add("MG_BalanceSpring", cx(g.extrude(sp, w0, w0 + (L - 1.0) / 2 - .04), a), ((a + b) / 2, *ax), parent=dm.name, mat="SteelPaint", bevel=0, idx=2 * i + j + 1)
        for q in range(4):                          # 筒蓋螺絲（H-518）；筒壁上的四個孔塞（I-4953）
            u = math.radians(45 + 90 * q)
            A.screw("MG_DrumScrew", .3125, .75, (b, ax[0] + 4.08 * math.cos(u), ax[1] + 4.08 * math.sin(u)), (-out, 0, 0), "fil", through=[cv.name], into=dm.name, parent=dm.name, hd=.40, hh=.12)
            v = np.array([0, math.cos(u + .3), math.sin(u + .3)])
            A.screw("MG_DrumPlug", .375, .26, np.array([(a + b) / 2 + .55, *ax]) + v * (DRUM_R - .07), -v, "round", into=dm.name, parent=dm.name, hd=.44, hh=.07)
        # 定位栓（I-4998）：由前面頂進筒壁的孔，把筒固定在上好發條的位置
        x = XS + (-2.6, 2.6)[i]
        p = p3(x, S_DR - DRUM_R + .13, M_PIN)
        u = -np.array([0, *ES])
        A.cut(dm, g.hole(p + u * -.002, p + u * 1, .189, 24))
        A.add("MG_DrumLock", g.turned(p, u, [(0, .10), (.09, .187), (1.38, .187), (1.381, .30), (1.70, .30), (1.76, .24)], 28), p, parent=brk.name, bevel=0, idx=i + 1)
        A.cut(brk, g.hole(p, p + u * 1.36, .190, 28), g.hole(p + u * 1.33, p + u * 2.4, .42, 28))
    wa = A.add("MG_DrumWasher", g.cyl((DRUMS[0][0] - .135, *ax), (DRUMS[0][0] - .0105, *ax), 1.10, 40, ch=.02), (DRUMS[0][0], *ax), bevel=0)
    A.screw("MG_WasherScrew", .375, .59, (DRUMS[0][0] - .135, *ax), (1, 0, 0), "fil", through=[wa.name], into=dr.name, parent=dr.name)
    # 蝸輪、蝸桿（節圓螺旋角互餘）
    tw = lambda L, lead: 360.0 * L / lead
    wc, wd = worm_center(), _d(W_TILT)
    lead_w = math.pi * G_D * WT / GT
    lead_g = math.pi * G_D * (W_D / G_D * GT / WT)     # tan ψ2＝(D2/T2)/(D1/T1)
    wg = g.union(_twist(g.gear_profile(GT, GT / G_D, backlash=.05, add=.60, ded=.9, k=3), .90, tw(.90, lead_g)), g.cyl((0, 0, -.70), (0, 0, .70), 1.0, 40))
    wg = g.cut(wg, g.hole((0, 0, -1), (0, 0, 1), .5005, 40))
    A.add("MG_WormGear", wg.xf(_XB @ g.rotm("z", WG_PHASE), (X_W, *ax)), (X_W, *ax), bevel=0)
    wb = np.stack([np.array([1.0, 0, 0]), np.cross(wd, [1.0, 0, 0]), wd], 1)
    wm = _twist(g.gear_profile(WT, WT / W_D, backlash=.04, add=.45, ded=.75, rot=math.radians(90 + 180 / WT)), 1.9, tw(1.9, lead_w), 24)      # 齒間朝蝸輪
    wm = g.union(wm, g.cyl((0, 0, -4.05), (0, 0, 2.95), .35, 32), g.cyl((0, 0, 1.2), (0, 0, 2.0), .50, 28), g.cyl((0, 0, -2.0), (0, 0, -1.2), .50, 28))
    wo = A.add("MG_Worm", wm.xf(wb, wc), wc, bevel=0)
    wo.props["axis"] = tuple(float(c) for c in wd)      # 蝸輪拿走以後，由後端的軸承孔抽出來
    # 蝸輪箱（I-4959）與圓頂蓋（I-5866）、蝸桿管後蓋（I-4963）
    xb, xf = 26.35, X_W + 1.15
    hs = [g.revolve([(0, 0), (2.7, 0), (3.2, .4), (3.2, xf - xb - .22), (3.53, xf - xb - .22), (3.53, xf - xb), (0, xf - xb)], 72).xf(g.basis((1, 0, 0)), (xb, *ax)),
          g.cyl(wc - wd * 3.0, wc + wd * 3.2, 1.30, 48),
          g.box(X_W - 1.05, X_W + 1.05, wc[1] - 1.3, wc[1] + 1.3, wc[2] - 1.52, wc[2] - .8)]
    hm = [cx(g.revolve([(0, .28), (2.55, .28), (2.95, .6), (2.95, 6), (0, 6)], 72), xb), g.cyl(wc - wd * 2.0, wc + wd * 2.1, .95, 40)]
    hs = A.add("MG_WormHousing", hs, (X_W, *ax), minus=hm, cast=dict(fillet=.15, round_=.06, voxel=.09), parent=brk.name)
    A.cut(hs, g.box(xf, xf + 1, 2, 13, 35, 47), g.hole((xb - 1, *ax), (xf, *ax), .502, 40), g.hole(wc - wd * 5, wc + wd * 5, .352, 32), g.hole(wc - wd * 2.02, wc + wd * 3.21, .75, 48),
          g.cyl(wc + wd * 3.2, wc + wd * 4, 2.0, 40), g.box(X_W - 2, X_W + 2, wc[1] - 1.6, wc[1] + 1.6, wc[2] - 2.5, wc[2] - 1.50))
    # 平凸緣（半徑 3.0–3.53）裡面是一整片往外鼓的圓頂，中央一個直徑 1.24 的低凸圓（EP31 Figs. 6、11；頂端只比凸緣高約 .4）
    dz = lambda r: .15 + .36 * (1 - (r / 2.98) ** 2)
    rs = np.linspace(2.98, .62, 14)
    dome = [(0, 0), (3.53, 0), (3.53, .14), (3.02, .14), *[(float(r), float(dz(r))) for r in rs], (.61, .55), (.57, .58), (0, .58)]
    cvr = A.add("MG_WormCover", g.cut(cx(g.revolve(dome, 72), xf + .0005), g.revolve([(0, -.1), (2.86, -.1), *[(float(r) * .96, float(dz(r)) - .13) for r in rs], (0, .36)], 72).xf(g.basis((1, 0, 0)), (xf + .0005, *ax)),
                                      g.hole((xf, *ax), (X_W + 1.66, *ax), .502, 40)), (xf, *ax), parent=hs.name, mat="CastIronPaint", bevel=0)
    for q in range(4):
        u = math.radians(10 + 90 * q)
        A.screw("MG_HousingScrew", .19, .375, (xf + .1405, ax[0] + 3.28 * math.cos(u), ax[1] + 3.28 * math.sin(u)), (-1, 0, 0), "fil", through=[cvr.name], into=hs.name, parent=hs.name)
    # 後端的滾珠軸承（I-4961）：兩面各一道淺槽露出鋼珠圈
    race = [(.3515, 0), (.47, 0), (.50, .05), (.60, .05), (.63, 0), (.7485, 0), (.7485, .59), (.63, .59), (.60, .54), (.50, .54), (.47, .59), (.3515, .59)]
    bg = A.add("MG_WormBearing", g.revolve(race, 48).xf(g.basis(wd), wc + wd * 2.605), wc + wd * 2.9, parent=hs.name, bevel=0)
    bg.props["axis"] = tuple(float(c) for c in wd)
    cp = A.add("MG_WormCap",g.cyl(wc + wd * 3.2005, wc + wd * 3.36, 1.30, 40, ch=.03), wc + wd * 3.2, parent=hs.name, bevel=0)
    for q in range(4):
        u = math.radians(-45 + 90 * q)
        A.screw("MG_WormCapScrew", .25, .50, wc + wd * 3.36 + wb[:, 0] * math.cos(u) * 1.10 + wb[:, 1] * math.sin(u) * 1.10, -wd, "fil", through=[cp.name], into=hs.name, parent=hs.name)
    _tie_rod(A, hs, wc[1], wc[2] - 1.50)
    # 軸殼下端的護罩（I-8068）與端蓋（I-8072）：升降滑柱的下端收在裡面
    # 外形：C51-1 p.126 的圖是往下收窄的圓角矩形殼，上端每側兩個螺絲孔；m 與 s 由 EP31 Fig. 6 讀（上緣 m 28.4、接縫 38.4、下端 39.3；前面 s 由 5.15 收到 6.0，後面 9.85）
    ma, me, mf, wk = 28.4, 38.4, 39.3, TB_W - .0385

    def sec(q, a, b, at=None):
        """護罩斷面往內縮 q，由 m＝a 到 b；前面隨 m 往後斜。at：不斜，整段都用 m＝at 的斷面。"""
        f = 5.15
        m = g.extrude(g.fillet([(XS - wk + q, f + q), (XS + wk - q, f + q), (XS + wk - q, 9.85 - q), (XS - wk + q, 9.85 - q)], [.5 - q, .5 - q, .7 - q, .7 - q]), -b, -a)
        v = m.v.copy()
        c = v[:, 1] < 7.5
        v[c, 1] += ((-v[c, 2] if at is None else at) - ma) * .085
        return type(m)(v, m.f, m.m)
    # 鑄件下端伸進護罩裡的舌（到 m 31.6），護罩套在外面、由兩側鎖螺絲
    A.fuse(brk, g.cut(g.extrude(g.fillet([(XS - wk + .1015, 5.65), (XS + wk - .1015, 5.65), (XS + wk - .1015, 9.74), (XS - wk + .1015, 9.74)], [.45, .45, .62, .62]), -31.6, -m1 + .3),
                      g.box(XS - SH_W - .06, XS + SH_W + .06, s0 - .05, s1 + .5, -33, -m1 + 1), g.box(XS + .55, XS + 1.35, 9.0, 11, -30.85, -30.05)).xf(FR, o), crisp=True)     # 舌在方窗後面開孔
    # 兩個橢圓淺凸台：右側面一個約 .5×1.3（Fig. 6，Fig. 11 看得到一角）、後面中央附近一個約 1.0×2.2（Fig. 11）；用途不明，照外形做
    oval = [g.ex("x", g.hull_circles([(7.6, -30.15, .25), (7.6, -29.35, .25)], 24), XS + TB_W - .10, XS + TB_W + .03),
            g.ex("y", g.hull_circles([(XS - .15, -33.4, .5), (XS - .15, -32.2, .5)], 32), 9.79, 9.92)]
    cov = A.add("MG_BracketCover", g.cut(g.union(sec(0, ma, me), *oval), sec(.10, ma - 1, me + 1), _slab([(4, ma - 1), (7.4, ma - 1), (7.4, ma), (5.0, 30.5), (4, 30.5)], XS - 3, XS + 3),       # 前上角斜切（Fig. 6）
                                          g.box(XS + .60, XS + 1.30, 9.15, 11, -30.8, -30.1), g.box(XS + .75, XS + 1.25, 9.15, 11, -33.05, -32.55)), o, parent=brk.name, mat="SteelPaint", **tag)     # Fig. 11 看得到的兩個方窗
    cov.props["axis"] = (0.0, float(EN[0]), float(EN[1]))       # 沿軸殼往下套出來
    for d in (-1, 1):
        for s, m in ((5.98, 31.13), (8.92, 31.27)):
            A.screw("MG_CoverSideScrew", .25, .375, at3(XS + d * wk, s, -m), (-d, 0, 0), "round", through=[cov.name], into=brk.name, parent=brk.name, hh=.10)
    # 端蓋是有深度的杯（p.126），外面與護罩齊平；內唇是直的，才能從收窄的護罩往下拔出來
    cap = g.union(g.cut(sec(0, me + .0005, mf), sec(.12, me - 1, mf - .12)), g.cut(sec(.1015, me - .45, me + .20, me), sec(.18, me - 1, me + 1, me)))
    A.add("MG_BracketEndCap", cap, o, parent=cov.name, mat="SteelPaint", **tag)
    # 萬向接頭與下接軸
    cd = _d(CR_TILT)
    # 曲柄軸由組字器皮帶輪與中間軸下方穿過，第一個接頭在中間軸正下方附近；下接軸再往後上方到蝸桿
    c0 = np.array([X_CR, *CR_TUBE[0]])
    t0, t1 = (c0 + cd * (y - c0[1]) / cd[1] for y in CR_Y)  # 套管前、後端
    hb = t0 - cd * .02                                      # 曲柄轂的後面：在套管前端之前
    j1, j2 = c0 + cd * (P.INTER_AXIS[0] - .5 - c0[1]) / cd[1], wc - wd * 4.45
    ld = (j2 - j1) / np.linalg.norm(j2 - j1)
    lo = A.add("MG_CrankShaftLower", g.cyl(j1 + ld * .46, j2 - ld * .46, .3125, 28, ch=.02), (j1 + j2) / 2, parent=ELEV_SEAT, bevel=0)
    A.crank_dir = [float(c) for c in ld]            # 下接軸往後的方向，_takedown 用
    for i, (j, u, v, ru, rv) in enumerate(((j1, -cd, ld, .3125, .3125), (j2, -ld, wd, .3125, .35))):
        uj = A.add("MG_UniversalJoint", _joint(j, u, v, ru, rv), j, parent=lo.name, bevel=0, idx=i + 1)
        uj.props["axis"] = tuple(float(c) for c in (ld, wd)[i])      # 前接頭沿下接軸、後接頭沿蝸桿軸套進、退出
    lo.props["axis"] = tuple(float(c) for c in ld)
    A.joint("MG_UniversalJoint_002", "MG_Worm", j2 + wd * .60, "後接頭的孔套在蝸桿軸端")
    for p in ("FR_Arch", "FR_DistSupport"):         # 下接軸只穿過這兩件
        A.cut(p, g.hole(j1 + ld * 1.2, j2 - ld * 1.2, .47, 28))
    # 曲柄
    cb = np.stack([np.array([1.0, 0, 0]), np.cross(cd, [1.0, 0, 0]), cd], 1)
    y0, y1 = P.FACE_Y
    # 錐形套管（C51-1 p.118 的 I-4918）：前段直筒、往後漸粗，下面與左邊各有一片肋接到座板
    Lt = float(np.linalg.norm(t1 - t0))
    tube = g.turned(t0, cd, [(0, .80), (.04, .84), (1.9, .86), (4.6, 1.02), (6.6, 1.02), (Lt - .04, .92), (Lt, .88)], 56)
    zc = t0[2] + (y0 - t0[1]) * math.tan(math.radians(CR_TILT))
    ribs = [g.ex("x", [(t0[1] + 3.2, zc - .7), (y1 - .0015, zc - .5), (y1 - .0015, 31.75), (y0 - .5, 31.75)], X_CR - .28, X_CR + .12),
            g.ex("z", [(X_CR - .5, t0[1] + 2.6), (28.40, y0 - 1.5), (28.40, y1 - .0015), (X_CR - .5, y1 - .0015)], zc - .22, zc + .22),
            g.box(28.35, X_CR + .12, y1 - .60, y1 - .0015, 31.60, zc)]
    # 座板在面板架右緣（27.52）外側，往後貼到 FR_DistSupport 的加工面（Y −15.5）；螺栓、定位銷位置由主控以照片量測提供
    plate = g.union(g.box(27.55, 28.60, y0, y1 - .0015, 31.45, 34.35), g.box(28.35, X_CR - .5, y0 - .55, y1 - .0015, zc - .60, zc + .60))
    bk = A.add("MG_CrankBracket", g.cut(g.union(plate, tube, *ribs), g.hole(t0 - cd, t1 + cd, .3145, 32)), (t0 + t1) / 2, mat="CastIronPaint", bevel=0, parent="FR_DistSupport")
    A.screw("MG_BracketScrew", .5, 1.35, (28.02, y0, 32.84), (0, 1, 0), "hex", through=[bk.name], into="FR_DistSupport", parent="FR_DistSupport", hh=.33)
    for x, z in ((28.00, 33.90), (28.04, 31.85)):
        A.pin("MG_BracketPin", .25, (x, y0 + .02, z), (x, y0 + 1.27, z), through=[bk.name, "FR_DistSupport"], parent="FR_DistSupport")
    cs = A.add("MG_CrankShaft", g.cyl(hb - cd * .56, j1 - cd * .46, .3125, 28, ch=.02), hb, cb, parent=bk.name, bevel=0)
    A.turn(cs, cd)
    # 曲柄（I-5150）朝下（Figs. 9、12）：局部 +y＝下、−z＝前。一條上寬下窄的扁鋼，出軸後約 1.1–1.9 吋往外折一次；握柄（I-5153）朝前。
    # 面板（I-5149）背面的槽夾住臂的上端，前面是淺凹的圓盤螺帽（I-5152）。帽徑、臂寬由 Fig. 9 與實機右側照量（C51-1 p.120 的臂寬比例相同）
    arm = g.ex("x", g.thick([(-.62, -.14), (1.10, -.14), (1.90, -.62), (CR_L + .33, -.62)], .20, .45), -.60, .60)
    arm = g.boolean(arm, [g.extrude(g.fillet([(-.485, -.60), (.485, -.60), (.36, CR_L + .33), (-.36, CR_L + .33)], [.05, .05, .30, .30]), -2, 1)], "INTERSECT")
    arm = g.union(arm, g.cyl((0, CR_L, -.76), (0, CR_L, -.50), .33, 32))
    ck = A.add("MG_Crank", g.cut(arm, g.hole((0, 0, -1), (0, 0, 1), .3130, 32), g.hole((0, CR_L, -2), (0, CR_L, 1), .1265, 20)), hb, cb, local=True, bevel=0)
    W0 = lambda y, z: hb + cb @ np.array([0, y, z])
    fc = g.cut(g.cyl((0, 0, -.50), (0, 0, 0), .88, 56, ch=.03), g.box(-.4865, .4865, -.625, 1.0, -.2415, 1.0), g.hole((0, 0, -1), (0, 0, 1), .3130, 32))
    A.add("MG_CrankFacing", fc, hb, cb, parent=ck.name, local=True, bevel=0)
    A.add("MG_CrankNut", g.cut(g.turned((0, 0, -.5005), (0, 0, -1), [(0, .80), (.17, .80), (.21, .77)], 48), g.turned((0, 0, -.5005), (0, 0, -1), [(.10, .04), (.115, .30), (.15, .55), (.22, .74)], 48),
                                g.hole((0, 0, 0), (0, 0, -.565), .3135, 28)), hb, cb, parent=cs.name, local=True, bevel=0)
    hd = [(0, .23), (.10, .25), (.30, .25), (.55, .19), (.85, .27), (1.35, .47), (1.75, .50), (2.15, .40), (2.35, .20)]
    A.add("MG_CrankHandle", g.cut(g.turned((0, CR_L, -.7605), (0, 0, -1), hd, 32), g.hole((0, CR_L, 0), (0, CR_L, -3.3), .1265, 20)), hb, cb, parent=ck.name, local=True, bevel=0)
    A.pin("MG_CrankStud", .25, W0(CR_L, -3.12), W0(CR_L, -.36), through=[], parent=ck.name)
    _guides(A)
    _separating(A)
    _indicator(A)
    _front_bracket(A)


TIE_X = 20.60                           # 拉桿的中心面：I-7983 照型錄比例伸到 X 20.5；Fig. 11 讀 21.0 ± .5
TIE_P = np.array([4.50, 30.60])         # 上端鉸銷 (Y, Z)：Fig. 11 管子兩端 (−.84, 25.72)、(3.96, 29.47)，±.8
TIE_U = np.array([-.80, -.60])          # 拉桿往前下方，斜率 .75
TIE_L = 6.0                             # I-7988 的 A


def _tie_rod(A, hs, yw, zb):
    """蝸輪箱托架 I-7983、拉桿 I-7988 與下托架 I-4928（C51-1 pp.119、126、132；EP31 Fig. 11）。

    I-7983 鎖在蝸輪箱底，平臂往左再折下來，立板前面的一對叉耳接拉桿上端；拉桿兩端是眼桿，用翼形銷接叉耳，
    下托架鎖在 #15 兩片側板之間的肋上。yw＝蝸輪箱底中心 Y，zb＝箱底 Z。
    """
    sup, tr = "FR_ElevSupport", TIE_X
    pu, pl = TIE_P, TIE_P + TIE_U * (TIE_L + 1.80)
    P3 = lambda q: np.array([tr, *q])
    # 立板 (X, Z)：型錄圖 110 像素＝1 吋，由箱底座的右緣與頂面起算
    yf, yr = 5.15, 5.50
    z1, z2 = zb - .31, zb - 3.02
    # 叉口半寬、耳厚：I-7983 的叉口照 p.132 量是 1.2 吋（鎖緊螺帽要能跟著拉桿往上通過），I-4928 照 p.126 約 .88
    hw, te = (.61, .4385), (.35, .4215)
    ears = lambda i, *c: [g.ex("x", g.hull_circles(c, 28), *sorted((tr + q * (hw[i] + .0015), tr + q * (hw[i] + te[i])))) for q in (-1, 1)]
    hb = [g.box(X_W - 1.05, X_W + 1.05, yw - 1.25, yw + 1.25, zb - .60, zb - .0015),
          g.ex("z", [(X_W - .9, yw - 1.15), (X_W - .9, yw + 1.1), (23.6, 7.20), (23.2, 7.20), (23.2, yf), (23.6, yf)], z1 - .20, z1 + .20),
          g.ex("y", g.thick([(25.6, z1), (23.36, z1), (23.36, z2), (22.5, z2)], .42, .75), yf, 7.20),
          g.box(19.20, 23.2, yf, 5.92, z2 - .21, z2 + .21),
          g.ex("y", g.fillet([(19.15, zb - 6.36), (21.75, zb - 6.36), (23.75, zb - 4.10), (23.75, z2 - .2), (23.3, z2 + .2), (19.15, z2 + .2)], [.25, .7, .7, .15, .1, .1]), yf, yr)]
    hb += ears(0, (*pu, .48), (yf + .10, zb - 6.0, .10), (yf + .10, zb - 4.1, .10))
    hb = A.add("MG_HousingBracket", hb, (tr, yf, zb - 4), cast=dict(fillet=.12, round_=.05, voxel=.07), parent=hs.name)
    A.cut(hb, g.cyl((22, *AX_D), (DRUMS[1][1] + .08, *AX_D), DRUM_R + .10, 72), g.box(25, X_W + 2, yw - 2, yw + 2, zb - .0015, zb + 1),
          g.box(tr - hw[0], tr + hw[0], pu[0] - .7, yf - .0015, pu[1] - .75, zb - 3.9),
          *[g.hole((x, yf - 1, zb - 3.68), (x, yr + 1, zb - 3.68), .195, 24) for x in (19.76, 21.27)])        # 立板上緣的兩個孔（p.132；用途不明）
    for x in (X_W - .72, X_W + .72):
        for y in (yw - .85, yw + .85):
            A.screw("MG_HousingBracketScrew", .375, 1.25, (x, y, zb - .60), (0, 0, 1), "hex", through=[hb.name], into=hs.name, parent=hs.name, spot=.3)
    # #15 裡的肋：由腳條往上、右端接右側板；後面加工成下托架的座
    ys = round(float(pl[0]) - 1.15, 3)
    A.fuse(sup, g.box(19.02, 24.75, ys - 1.10, ys + .06, _FR.ARM + .10, 26.75))
    A.cut(sup, g.box(18.92, 24.60, ys, -1.0, _FR.ARM + .66, 28.6))
    # 下托架 (X, Z)：照 p.126 的圖（由後面看）
    out = g.fillet([(22.04, 23.62), (22.04, 25.95), (21.55, 26.45), (20.0, 26.45), (19.72, 25.75), (19.00, 25.47), (19.00, 24.83), (19.90, 24.35), (20.0, 23.62)], [.15, .4, .3, .3, .2, .25, .25, .2, .15])        # 左邊的凸耳裝調整螺絲
    tb = [g.ex("y", out, ys + .0015, ys + .40), *ears(1, (*pl, .48), (ys + .20, pl[1] - 1.2, .15), (ys + .20, pl[1] + .30, .15))]
    tb = A.add("MG_TieRodBracket", tb, P3(pl), cast=dict(fillet=.12, round_=.05, voxel=.06), parent=sup)
    A.cut(tb, g.box(18.8, 23, ys - .5, ys + .0015, 23, 27), g.box(tr - hw[1], tr + hw[1], ys + .40, pl[0] + .7, pl[1] - .9, pl[1] + .7))
    for x, z in ((21.72, 23.98), (20.28, 23.98), (21.76, 25.62)):
        A.screw("MG_TieBracketScrew", .375, 1.5, (x, ys + .40, z), (0, -1, 0), "hex", through=[tb.name], into=sup, parent=sup, hd=.5625, spot=2.2)     # 叉耳根部讓開螺絲頭與扳手
    for x, z in ((21.72, 24.80), (21.00, 23.86)):
        A.pin("MG_TieBracketPin", .25, (x, ys + .39, z), (x, ys + .39 - 1.1875, z), through=[tb.name, sup], parent=sup)
    q = np.array([19.36, ys + 1.5005, 25.15])                      # 調整螺絲：端面頂住肋的加工面
    aj = A.screw("MG_TieAdjustScrew", .375, 1.5, q, (0, -1, 0), "sq", into=tb.name, parent=tb.name, hd=.39, hh=.28)
    A.cut(tb, g.cyl((q[0], ys + .40, q[2]), (q[0], ys + .90, q[2]), .372, 40))        # 螺帽的平座：刮掉凸耳與叉耳交角的鑄造圓角
    A.add("MG_TieAdjustNut", nut_mesh(.375, .25, .5625).xf(g.basis((0, 1, 0)), (q[0], ys + .4015, q[2])), q, parent=aj.name, bevel=0)
    # 眼桿、鎖緊螺帽、拉桿、翼形銷
    eb = []
    for i, (p, d, par) in enumerate(((pu, TIE_U, hb), (pl, -TIE_U, tb))):
        d3 = np.array([0, *d])
        ey = g.cut(g.union(g.cyl((tr - hw[i] + .0385, *p), (tr + hw[i] - .0385, *p), .47, 36, ch=.03), g.cyl(P3(p + d * .2), P3(p + d * 2.3), .3125, 28)), g.hole((tr - 1, *p), (tr + 1, *p), .252, 28))
        e = A.add("MG_TieRodEnd", ey, P3(p), parent=par.name, bevel=0, idx=i + 1)
        eb.append(e)
        A.add("MG_TieRodNut", g.cut(nut_mesh(.625, .374, 1.0625), g.cyl((0, 0, -1), (0, 0, 1), .3155, 40)).xf(g.basis(d3, (1, 0, 0)), P3(p + d * .5245)), P3(p), parent=e.name, bevel=0, idx=i + 1)
        w = np.array([(.45, .89), (-.35, -.937)][i])               # 翼片的方向：貼在叉耳外面
        xo = hw[i] + te[i]                                         # 叉耳外面
        wing = g.ex("x", g.hull_circles([(*p, .27), (*(p + w * .66), .20)], 24), tr + xo + .0015, tr + xo + .0815)
        pin = A.add("MG_TieRodPin", g.union(g.cyl((tr - xo - .04, *p), (tr + xo + .0020, *p), .25, 28, ch=.03), wing), P3(p), parent=par.name, bevel=0, idx=i + 1)
        pin.props["axis"] = (1.0, 0.0, 0.0)
        A.cut(par, g.hole((tr - 1.2, *p), (tr + 1.2, *p), .252, 28), g.box(tr + xo, tr + xo + .3, p[0] - .6, p[0] + .6, p[1] - .95, p[1] + .95))        # 叉耳外面車平
        A.screw("MG_TiePinScrew", .164, .3125, (tr + xo + .0815, *(p + w * .66)), (-1, 0, 0), "round", through=[pin.name], into=par.name, parent=par.name, hd=.30, hh=.10)
    m = (pu + pl) / 2
    a, b = pu + TIE_U * .90, pl - TIE_U * .90
    u3 = np.array([0, *TIE_U])
    rod = g.cut(g.cyl(P3(a), P3(b), .68, 40, ch=.05), g.hole(P3(a) - u3, P3(a) + u3 * 2.0, .313, 28), g.hole(P3(b) + u3, P3(b) - u3 * 2.0, .313, 28), g.hole((tr - 1, *m), (tr + 1, *m), .16, 20))
    A.add("MG_TieRod", rod, P3(m), parent=eb[0].name, bevel=0)


def _front_bracket(A):
    """右側的前導片座托架（EP31 Fig. 6 #24、步驟 74）：一件固定鑄件，不隨字模庫升降。

    下段是有 D 形窗的側板，外面貼 #12 立鰭的左面；上段往外彎成空心的罩（上面、後面、左面都開），前壁往左包到 HOOD_L，
    中間開一道往上通的槽，夾著取庫承接臂的轂。側板後下角往左折成腳板，鎖在拱架右腳橫板的前面（約定表 42）。
    側形由 Fig. 6 在 X 31.25、32.2 兩個平面量得，罩的 X 由 h6、h11、h9、h12 交會；壁厚 C 級。
    """
    x1, xh, t = _FR.FIN12[0], 32.20, .25             # 側板外面、罩外面、壁厚
    x0, yb = x1 - t, _FR.BRK24["y"]
    # 側板輪廓：後下角繞過橫耳接到腳板；Z 44.47 以上在立鰭後面收短，讓出腳板螺絲的退路
    out = g.fillet([tuple(at(-1.86, -1.05)), tuple(at(6.67, -1.05)), (-2.73, 48.22), (-2.33, 47.57), (-2.27, 45.77), (-2.05, 45.20), (-2.05, 44.47), (yb - .20, 44.47), (yb - .20, 43.40),
                    (-1.12, 43.40), (-1.12, 42.60), (-2.60, 42.60), (-3.10, 44.10), (-6.41, 44.72), (-12.81, 44.49), (-13.33, 44.62), (-13.43, 46.40), (-14.80, 48.04), (-15.45, 49.23), (-15.22, 49.59)],
                   [0, 0, .3, .2, .2, .1, .1, 0, 0, 0, .1, .3, .4, .5, .1, .1, .3, .3, .1, 0])
    win = g.fillet([(-11.70, 51.98), (-11.05, 52.10), (-10.62, 51.68), (-7.38, 47.58), (-7.72, 47.10), (-11.96, 47.04), (-13.30, 48.72), (-13.42, 49.70), (-13.10, 50.52), (-12.62, 51.20)],
                   [.5, .35, .25, .3, .25, .15, .8, .6, .6, .6])
    # 罩：截面 (n, x) 由側板外面以 S 形弧往外 .95，沿 s 擠出後用側面輪廓修邊
    oc = [(float(n), x1 + (xh - x1) * u * u * (3 - 2 * u)) for n, u in zip(np.linspace(-1.15, .95, 13), np.linspace(0, 1, 13))]

    def along(prof, a, b):
        m = g.extrude(prof, a, b).xf([[0, 1, 0], [0, 0, 1], [1, 0, 0]])
        return (m if g.signed_volume(m) > 0 else m.flip()).xf(FR, at3(0, 0, 0))
    lobe = g.fillet(HOOD_F[:5] + [tuple(at(-1.90, -1.30)), tuple(at(6.67, -1.30)), (-9.63, 56.49), (-10.54, 57.56), (-11.40, 58.17), (-11.91, 58.09)], [.5, .5, .6, .6, 0, 0, 0, .2, .5, .3, .2])
    wall = along([(-1.30, x1 - .001), *oc, (3.5, xh), (3.5, xh - t), *[(n, x - t) for n, x in oc[::-1]], (-1.30, x0 + .001)], -2.6, 7.2)
    wall = g.boolean(wall, [g.ex("x", lobe, x0 - 1, xh + 1)], "INTERSECT")
    # 前壁：沿側面輪廓的前緣，往左到 HOOD_L；右邊以罩的外形為界
    front = g.ex("x", g.thick(_inward(HOOD_F, .11), .22, [0, .5, .5, .5, .3, .1, .25, 0]), HOOD_L, xh + .5)
    front = g.boolean(front, [along([(-5.0, HOOD_L - 1), (-5.0, x1 - .001), *oc, (4.5, xh), (4.5, HOOD_L - 1)], -4.5, 3.0)], "INTERSECT")
    front = g.cut(front, g.box(30.64, 31.86, -19, -15.5, 51.84, 56))
    # 下段前壁：頸部落在一道台階上，往下是寬而平的一面，左緣到 X 28.95（實機右側照 × Fig. 12 交會：台階左端 (28.99, −15.33, 49.20)、頸部 X 29.8–31.0）；壁厚 C 級
    lw = [(-15.50, 49.22), (-14.80, 48.04), (-13.43, 46.40), (-13.36, 45.35)]
    low = g.ex("x", lw + [(-13.06, 45.35), (-13.11, 46.52), (-14.53, 48.20), (-15.10, 49.22)], 28.95, x1 - .001)
    cheek = g.ex("x", g.hull_circles([(*ARM_PV[2], .74), (-15.60, 51.00, .30)], 32), 30.28, 30.62)     # 夾住承接臂轂的左頰（實機照片）
    s = [g.ex("x", out, x0, x1), wall, front, low, cheek,
         g.box(x0 + .01, x1 + .06, -12.87, -8.26, 44.65, 46.37),                                # 下方矩形淺凸
         g.cyl((x0 - .20, *GSH), (x1 + .24, *GSH), .80, 36),                                   # 護板軸 13 的圓凸台
         g.box(28.95, x1, yb - .42, yb + .05, 43.19, 45.25),                                    # 腳板
         g.cyl((x0 - .28, *_FR.FIN_SCREW), (x1, *_FR.FIN_SCREW), .36, 24)]                      # 立鰭螺絲的凸台
    s.append(g.box(x0 + .01, x1 + .06, -.68, .68, -.66, .66).xf(FR, (0, *at(-1.88, -3.24))))    # 方形加工座
    s += [g.cyl((x0 + .02, y, z), (x1 + .05, y, z), .28, 24) for y, z in HOOD_HOLES]
    # 往內的臂：由側板前下角往左到 X 27，前面是疊字器托座（約定表 40），再往前是入口右側與 J-5499 共用的座面（約定表 41）
    ys, yg = _FR.STACK_FIX[0][1], GB_Y
    # 橫臂在 X 30.2 以右抬高、退後，讓開疊字器的溜槽（頂 Z 44.75）與軟管；疊字器托座的耳座由橫臂往下垂，鍵桿框架右上托架鎖在旁邊的小耳座下面
    s += [g.box(27.10, 30.15, -14.03, -13.20, 44.65, 46.40), g.box(29.6, x1 - .02, -13.36, -12.75, 45.32, 46.40), g.box(27.12, 27.69, -14.10, -13.55, 42.95, 45.0),
          g.box(27.70, 28.80, ys - .05, ys + .51, 41.55, 44.15), g.box(27.72, 28.78, ys + .15, -13.5, 44.0, 44.95),
          g.box(27.08, 29.20, yg - .05, yg + .52, 45.30, 47.65), g.box(27.12, 28.60, yg + .2, -13.75, 45.32, 45.85), g.box(28.20, 28.60, yg + .2, -13.3, 45.31, 46.95)]
    fb = A.add("MG_FrontGuideBracketR", s, minus=[g.ex("x", win, x0 - 1, x1 + 1)], cast=dict(fillet=.12, round_=.05, voxel=.06), parent="FR_Arch")
    A.cut(fb, g.box(26.8, 29.5, yg - .5, yg, 45.0, 48.0), g.box(26.8, 29.5, yg - .1, yg + BAR_T5, 45.885, 46.845),       # 座面；J-5499 的橫槽
          g.box(27.6, 28.9, ys - .5, ys, 41.4, 44.3))
    # 加工面：側板貼立鰭的範圍、腳板背面；下緣繞過橫耳與它的螺栓頭
    A.cut(fb, g.box(x1 - .0015, x1 + .5, -3.4, 0, 42, 46.5), g.box(28.5, x1 + .5, yb - .0015, yb + .4, 42, 46),
          g.ex("y", [(29.85, 41), (31.76, 41), (31.76, 43.15), (30.95, 43.15), (30.79, 43.34), (30.35, 43.34), (29.97, 43.06), (29.85, 42.62)], -1.11, 0))
    fy = yb - .42
    for x, z in _FR.BRK24["screws"]:                # 3/8 × 3/4 圓柱頭；右上一支先往前退、往左 3 吋（右邊是立鰭、再往左是升降托架），往下到機架後面的空處拿出
        sc = A.screw("MG_BracketScrew", .375, .75, (x, fy, z), (0, 1, 0), "fil", through=[fb.name], into="FR_Arch", parent="FR_Arch", hd=.46, spot=.3)
        A.route(sc, [(0, -.82, 0), (-3, 0, 0), (0, 0, -16), (0, 1, 0)] if x > 30 else [(0, -.82, 0), (-1, 0, 0)])
    for x, z in _FR.BRK24["pins"]:                  # 1/4 銷，打到與橫板背面齊平；EP5 寫長 3/4，橫板就厚 .72，咬不到腳板，所以加長
        A.pin("MG_BracketPin", .25, (x, fy + .10, z), (x, .22, z), through=[fb.name, "FR_Arch"], parent="FR_Arch")
    A.screw("MG_BracketScrew", .3125, 1.10, (_FR.FIN12[1], *_FR.FIN_SCREW), (-1, 0, 0), "fil", through=["FR_DistSupport"], into=fb, parent="FR_DistSupport", spot=.3)
    A.cut(fb, *[g.hole((x0 - 1, y, z), (x1 + 1, y, z), .10, 20) for y, z in HOOD_HOLES])
    # 前壁槽裡的是承接臂的轂：上面那支大頭開槽螺絲是它的支軸，下面那支在轂的下方擋住臂
    _support_arm(A, 2, fb.name)
    A.screw("MG_HoodScrew", .25, .60, (xh, *HOOD_SCREWS[1]), (-1, 0, 0), "round", into=fb, parent=fb.name, hd=.62, hh=.09)


HOOD_L = 29.90                  # 罩前壁的左緣：h9 × h12 交會 (29.88, −16.72, 52.85)、(29.85, −14.63, 49.40)
HOOD_F = [(-17.28, 53.81), (-17.71, 53.10), (-17.19, 52.08), (-16.23, 51.08), (-15.30, 49.91), (-15.22, 49.59), (-15.45, 49.23), (-15.30, 48.85)]        # 罩前緣 (Y, Z)，由上往下：Fig. 6 在 X 32.2 平面
HOOD_SCREWS = ((-16.78, 53.13), (-16.39, 52.08))        # Fig. 6 × Fig. 11 交會
HOOD_HOLES = ((-8.88, 55.02), (-9.86, 53.88))           # 側板上緣的兩個小凸台與孔：Fig. 6


def _inward(path, d):
    """罩前緣的折線往後（罩內）平移 d。"""
    p = np.array(path, float)
    e = np.diff(p, axis=0)
    e /= np.linalg.norm(e, axis=1, keepdims=True)
    n = np.stack([-e[:, 1], e[:, 0]], 1)            # 由上往下走時的左手邊＝+Y
    v = np.concatenate([n[:1], n[:-1] + n[1:], n[-1:]])
    v /= np.linalg.norm(v, axis=1, keepdims=True)
    c = np.concatenate([[1.0], np.sum(v[1:-1] * n[1:], 1), [1.0]])[:, None]
    return [tuple(q) for q in p + v * d / c]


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
    """庫框導板（鎖在最下層庫框兩側）。"""
    o, tag = at3(0, 0, 0), dict(R=FR, local=True, bevel=0)
    # 導板（C51-1 p.96 I-5892／5893、EP31 步驟 103）：一片平板，下端鎖在最下層庫框，三個開口方槽各卡住上面一框的鍵；
    # 每個槽底有一個孔往前通到導板前緣，裡面是調整塊的柄、調整銷、調整螺絲（圖版每個槽底都看得到孔）
    lo3 = F_MID - 3 * P.MAG_GAP
    gp = [(GS - .80, lo3 - .32), (GS + .9, lo3 - .32), (GS + .9, lo3 + .9), (G_REAR, lo3 + .9)]     # 前緣讓開止動環，下段後緣讓開分框桿
    for k in (2, 1, 0):
        c = F_MID - k * P.MAG_GAP
        gp += [(G_REAR, c - SLOT[1]), (SLOT[0], c - SLOT[1]), (SLOT[0], c + SLOT[1]), (G_REAR, c + SLOT[1])]
    gp += [(G_REAR, F_MID + .55), (GS - .45, F_MID + .55), (GS - .80, F_MID + .2)]
    for i, d in enumerate((1, -1)):     # d：朝內的 X 方向
        xf = FX[0][0] if d > 0 else FX[1][1]
        a, b = sorted((xf - d * .0015, xf - d * .33))
        gm = lean(g.ex("x", gp, a, b), -d)
        out = lambda s: xf - d * .33 + slope(-d) * s        # 導板外面
        fg = A.add("MG_FrameGuide", gm, o, parent="MG_Frame_004", mat="SteelPaint", idx=i + 1, **tag)
        nn = edge_n(-d)
        for s in (GS - .52, GS + .60):
            A.screw("MG_FrameGuideScrew", .3125, .75, at3(out(s), s, lo3), nn, through=[fg.name], into="MG_Frame_004", parent="MG_Frame_004")
        for s, L, nm in ((GS - .12, .875, "MG_GuideDowel"), (GS + .20, .70, "MG_GuideDowelShort")):
            q = at3(out(s), s, lo3)
            A.pin(nm, .25, q + nn * .02, q + nn * (.02 + L), through=[fg.name, "MG_Frame_004"], parent="MG_Frame_004")
        for k in range(3):
            c = F_MID - k * P.MAG_GAP
            j = 2 * k + i + 1
            eb = lambda e0, e1, *r: g.box(*sorted((xf - d * e0, xf - d * e1)), *r)      # e：離側臂外面，朝外為正
            # 鍵 I-5375：橫穿側臂，外端伸進槽裡
            A.add("MG_GuideKey", lean(eb(-1.3985, .33, KEY_S - .094, KEY_S + .094, F_MID - .094, F_MID + .094), -d), at3(0, 0, 0, k), parent=f"MG_Frame_{k + 1:03d}", idx=j, **tag)
            # 調整塊 I-5681：鞍口朝後，底托住鍵的前面；短柄插進槽底的孔，後面依序是調整銷與調整螺絲
            xm = lambda s: xf - d * .166 + slope(-d) * s
            f = SLOT[0]
            bl = g.union(lean(eb(.006, .326, f + .0015, KEY_S - .0955, c - .2345, c + .2345), -d), *[lean(eb(.006, .326, f + .0016, KEY_S + .09, *sorted((c + e * .140, c + e * .2344))), -d) for e in (-1, 1)],
                         g.cyl((xm(f - .12), f - .12, c), (xm(KEY_S - .12), KEY_S - .12, c), .0835, 24))
            bk = A.add("MG_GuideAdjBlock", bl, o, parent=fg.name, idx=j, **tag)
            ax = lambda s: at3(xm(s), s, c)         # 孔跟著導板的斜度走，才不會從板面穿出來
            A.route(bk, [ax(1) - ax(0), (0, *ES)])      # 短柄沿斜孔退出來，由槽口往後拿
            A.pin("MG_GuideAdjPin", .17, ax(f - .1215), ax(f - .9715), through=[fg.name], parent=fg.name, idx=j, fit=.0015)
            A.cut(fg.name, g.hole(ax(f - .3), ax(f + .1), .0865))
            A.screw("MG_GuideAdjScrew", .25, .37, ax(f - .9745) - .37 * (ax(1) - ax(0)) / np.linalg.norm(ax(1) - ax(0)), ax(1) - ax(0), "set", into=fg.name, parent=fg.name, idx=j)
            A.cut(fg.name, g.hole(ax(f - 1.3), ax(GS - 1.2), .127, 20))
        # 壓條（I-5844／5845）：封住三個槽口，六支 8-32×3/8 平頭螺絲，每個槽上下各一（C51-1 p.96；EP31 Fig. 13 的 16、17 號）
        g0, g1 = F_MID - 2 * P.MAG_GAP - .70, F_MID + .54
        gb = A.add("MG_GuideGib", lean(g.box(a, b, G_REAR + .0015, G_REAR + .13, g0, g1), -d), o, parent=fg.name, mat="SteelPaint", idx=i + 1, **tag)
        for k in range(3):
            for e in (-.42, .42):
                xm = (a + b) / 2 + slope(-d) * (G_REAR + .13)
                sc = A.screw("MG_GibScrew", .164, .375, at3(xm, G_REAR + .13,F_MID - k * P.MAG_GAP + e), -np.array([0, *ES]), "flat", through=[gb.name], into=fg.name, parent=fg.name, hd=.30)
                A.route(sc, [(0, *(ES * .58)), (-d * 1.2, 0, 0), (0, *EN)])      # 庫框側臂擋住正後方：退出螺孔就往外側移


ROD_X = XS + 1.91               # pawl 拉桿的中心面 X：拱架橫腹板的缺口（XS＋2.05）以內、軸殼（XS＋1.75）以外
ROD_A = (-4.36, 46.17)          # 軸 13 上的叉桿 14 與拉桿的銷 (Y, Z)
STOP_X = (10.02, 10.26)         # 止擋桿 9 的 X：左前托架桿 8 與最下層庫框左側臂之間


def _pawl_rod(A, ps, pv):
    """升降軸停止 pawl 的拉桿（EP31 Fig. 7 的 7、14、16 號；C51-1 pp.110–111、130–131）：軸 13 轉動升起護板時，拉桿同時把 pawl 退出缺口。

    拉桿由軸 13 的叉桿穿過拱架橫腹板的缺口，接到 pawl 軸上的桿；中段是左右牙的調節螺套。示範不換庫，沒有掛驅動。
    """
    x0, x1 = ROD_X - .06, ROD_X + .06
    a, b = np.array(ROD_A), pv + np.array([-.36, 1.08])
    u = (b - a) / np.linalg.norm(b - a)
    L = float(np.linalg.norm(b - a))
    q = lambda t, x=ROD_X: np.array([x, *(a + u * t)])
    lv = g.cut(g.union(g.ex("x", g.hull_circles([(*pv, .32), (*b, .17)], 28), x1 + .05, x1 + .23), g.cyl((x1 + .0501, *pv), (x1 + .36, *pv), .3195, 28)), g.hole((x1 - 1, *pv), (x1 + 1, *pv), .1870, 24))
    lv = A.add("MG_PawlRodArm", lv, (x1 + .2, *pv), parent=ps.name, bevel=0)
    A.pin("MG_PawlSetScrew", .25, (x1 + .205, pv[0], pv[1] - .189), (x1 + .205, pv[0], pv[1] - .50), through=[lv.name], parent=lv.name, idx=1)
    rod = g.union(g.ex("x", g.hull_circles([(*a, .155), (*(a + u * (L - 2.6)), .155)], 24), x0, x1), g.cyl(q(L - 2.65), q(L - 1.62), .0935, 20))
    rod = A.add("MG_PawlRod", g.cut(rod, g.hole((x0 - 1, *a), (x1 + 1, *a), .0955, 20)), q(0), parent="MG_PawlRodLever", bevel=0)
    end = g.union(g.ex("x", g.hull_circles([(*b, .17), (*(b - u * .30), .11)], 24), x0, x1), g.cyl(q(L - .25), q(L - 1.38), .0935, 20))
    end = A.add("MG_PawlRodEnd", g.cut(end, g.hole((x0 - 1, *b), (x1 + 1, *b), .0955, 20)), q(L), parent=lv.name, bevel=0)
    tb = A.add("MG_PawlTurnbuckle", g.cut(g.cyl(q(L - 2.05), q(L - .95), .19, 6), g.hole(q(L - 3), q(L), .0945, 20)), q(L - 1.5), parent=rod.name, bevel=0)
    for i, t in enumerate((L - 2.1775, L - .9475)):
        A.add("MG_PawlRodNut", g.cut(g.cyl(q(t), q(t + .125), .185, 6), g.hole(q(t - .1), q(t + .3), .0945, 20)), q(t), parent=(rod, end)[i].name, bevel=0, idx=i + 1)
    A.pin("MG_PawlRodPin", .1875, (x0 - .10, *b), (x1 + .26, *b), through=[lv.name], parent=lv.name, idx=2)


def _shaft_levers(A):
    """軸 13 上的止擋桿 9（I-8000）與 pawl 拉桿的叉桿 14（I-4926），各用一支錐銷 I-905 鎖在軸上（EP31 步驟 73、Fig. 7）。"""
    c, a = np.array(GSH), np.array(ROD_A)
    u = (a - c) / np.linalg.norm(a - c)
    x0, x1 = ROD_X - .23, ROD_X + .23
    v = np.array([u[1], -u[0]])                     # 第二支臂與第一支成直角，朝後下方
    m = g.union(g.cyl((x0 - .30, *c), (x1 + .55, *c), .42, 40), g.ex("x", g.hull_circles([(*c, .36), (*(a - u * .25), .24)], 28), x0 + .001, x1 - .001), g.ex("x", g.hull_circles([(*(a - u * .25), .24), (*a, .20)], 28), x0, x1),
                g.ex("x", g.hull_circles([(*c, .33), (*(c + v * 1.15), .17)], 28), x0 + .06, x1 - .06))
    slot = [g.ex("x", g.hull_circles([(*(p - d * .12), .21), (*(p + d * .5), .30)], 24), ROD_X - .063, ROD_X + .063) for p, d in ((a, u), (c + v * 1.15, v))]
    m = g.cut(m, *slot, g.hole((x0 - 2, *c), (x1 + 2, *c), .2505, 32), g.hole((x0 - 1, *(c + v * 1.15)), (x1 + 1, *(c + v * 1.15)), .0955, 20))
    fk = A.add("MG_PawlRodLever", m, (ROD_X, *c), parent="MG_GuardShaft", mat="SteelPaint", bevel=0)
    A.pin("MG_PawlRodPin", .1875, (x0 - .06, *a), (x1 + .06, *a), through=[fk.name], parent=fk.name, idx=1)
    # 止擋桿：轂在下，桿身微彎往上，上端扁平，後側有一個鼻（C51-1 p.110 的輪廓，全長約 2.7 吋）
    y, z = c
    m = g.ex("x", g.fillet([(y - .22, z + .05), (y - .02, z + .95), (y + .36, z + 1.55), (y + .62, z + 1.98), (y + .98, z + 1.86), (y + .80, z + 1.45), (y + .42, z + .98), (y + .60, z + .74), (y + .34, z + .66), (y + .24, z + .05)],
                           [0, .3, .3, .05, .05, .3, .1, .05, .1, 0]), STOP_X[0] + .04, STOP_X[1] - .04)
    m = g.union(m, g.cyl((STOP_X[0] - .06, *c), (STOP_X[1] + .24, *c), .40, 40))
    st = A.add("MG_StopLever", g.cut(m, g.hole((9, *c), (12, *c), .2505, 32)), (sum(STOP_X) / 2, *c), parent="MG_GuardShaft", mat="SteelPaint", bevel=0)
    for i, (it, x) in enumerate(((st, STOP_X[1] + .10), (fk, x1 + .32))):
        A.pin("MG_LeverTaperPin", .229, (x, c[0], c[1] - .75), (x, c[0], c[1] + .75), through=[it.name, "MG_GuardShaft"], parent=it.name, idx=i + 1)


ARM_PV = {1: (-15.80, 53.20), 2: (-16.78, 53.13)}       # 承接臂的支軸 (Y, Z)：左 Fig. 10 的大開槽螺絲、右 Fig. 6 罩側面的上面那支
ARM_X = {1: (7.4315, 8.05), 2: (30.665, 31.835)}       # 臂在托架夾縫裡的 X
ARM_END = (-9.00, 59.35)        # 臂端把手 (Y, Z)：右側 Fig. 12 × photo_right 交會 (32.8, −9.7, 59.2)，左側 photo_right 在 Y −9 讀 Z 59.5


def _arm_env(i, c=.06):
    """承接臂占用的空間（托架要讓開）。"""
    a, b = ARM_X[i]
    return g.ex("x", g.hull_circles([(*ARM_PV[i], .72 + c), (*ARM_END, .42 + c)], 40), a - .03, b + .03)


def _support_arm(A, i, br):
    """取庫承接臂（I-5903／5904；C51-1 pp.102–103）：支在前導引托架前端的夾縫裡，平時往後上方靠著；取庫時往前翻平，接住拉出來的字模庫。

    位置由 EP31 Figs. 6、10、12 與實機照片（photo_left、photo_right）得到。
    """
    (a, b), pv, d = ARM_X[i], np.array(ARM_PV[i]), -1 if i == 1 else 1      # d：朝外
    e = np.array(ARM_END)
    q = pv + (e - pv) * .16
    xo, xi = (a, a + .32) if d < 0 else (b - .32, b)        # 臂身只占靠外的一側，尾端與轂是全寬
    m = g.union(g.cyl((a, *pv), (b, *pv), .72, 48), g.ex("x", g.hull_circles([(*pv, .55), (*e, .42)], 32), xo, xi),
                g.ex("x", g.thick([tuple(pv + (e - pv) * .05), tuple(e - (e - pv) * .02)], .26), a + .001, b - .001), g.cyl((a + .001, *e), (b - .001, *e), .4195, 32))
    sa = A.add("MG_SupportArm", m, ((a + b) / 2, *pv), parent=br, mat="CastIronPaint", bevel=0, idx=i)
    A.cut(br, _arm_env(i))
    xh, far = ((7.10, 8.36) if d < 0 else (32.20, 30.30))
    # 支軸 I-5905／I-5910：肩徑 .686、頭徑 27/32、螺紋 1/2（C51-2 p.403 Table 13）；右件肩長 1.765 照目錄，左件目錄 1.609 會穿出內頰，縮成 1.02
    Ls, Lt = (1.02 if d < 0 else 1.765), abs(xh - far)
    A.cut(sa, g.hole((a - 1, *pv), (b + 1, *pv), .3445, 40))
    A.cut(br, g.hole((xh + d * .5, *pv), (xh - d * (Ls + .001), *pv), .3445, 40), g.hole((xh, *pv), (xh - d * (Lt + .01), *pv), .2502, 32))
    sd = g.turned((xh, *pv), (-d, 0, 0), [(-.11, .38), (-.08, .4215), (-.0015, .4215), (-.0015, .343), (Ls, .343), (Ls, .249), (Lt - .02, .249), (Lt, .23)], 40)
    A.add("MG_ArmStud", g.cut(sd, g.box(xh + d * .055 - .056, xh + d * .055 + .056, pv[0] - .035, pv[0] + .035, pv[1] - 1, pv[1] + 1).move(d * .056, 0, 0)), (xh, *pv), parent=br, bevel=0, idx=i)
    x = a if d < 0 else b
    # 把手（右 I-6215、左 I-5153）套在把手軸（右 I-6216、左 I-5154）的肩上：肩徑 .372、肩長 1 21/64、1.885，螺紋 1/4（C51-2 p.403 Table 13）
    Lh = 1.885 if d < 0 else 1.328
    A.cut(sa, g.hole((x + d * .1, *e), (x - d * .30, *e), .127, 20))
    k = (Lh - .01) / 1.55
    kb = A.add("MG_ArmHandle", g.cut(g.turned((x + d * .0015, *e), (d, 0, 0), [(0, .31), (.08 * k, .31), (.40 * k, .25), (.55 * k, .28), (.80 * k, .47), (1.05 * k, .53), (1.35 * k, .46), (1.55 * k, .29)], 36),
                                     g.hole((x - d, *e), (x + d * 3.0, *e), .1875, 28)), (x, *e), parent=sa.name, bevel=0, idx=i)
    A.add("MG_ArmHandleStud", g.turned((x, *e), (d, 0, 0), [(-.28, .115), (-.26, .125), (.0015, .125), (.0015, .186), (Lh, .186), (Lh, .2185), (Lh + .10, .2185), (Lh + .13, .19)], 28), (x, *e), parent=sa.name, bevel=0, idx=i)
    A.turn(sa, (1, 0, 0))


# 分框機構由 Fig. 10（重解的相機，升 2 格、上兩庫掀開）與 Fig. 6（升 1 格、合著）量；下兩庫的側邊在 Fig. 10 讀到的 n 誤差 .1 吋以內
FSH = (10.20, -1.60)            # 分框軸在最下層庫框上的 (s, n)：Fig. 10 讀 (10.19, −1.99)、Fig. 6 讀 (10.52, −1.7)；n 取兩面都不碰滑柱頂座與橫條的位置
FLV, FLV_A = 1.77, -8.0         # 分框桿長、合著時的角度（由 +s 往上）：Fig. 10 掀開時桿長 1.77、110°，長連桿約 8.1 吋，反推合著時約水平朝後
FLK_S = 10.30                   # 長連桿上銷在最上層庫框的 s：Fig. 10 讀 10.06、Fig. 6 讀 10.55


# 安全托架 I-5902 的刀形臂輪廓 (Y, Z)：Fig. 10 重解的相機在 X 7.9 讀得，Y −1.4 以後被拱架腿擋住（推定），接到腳板
SAFE = [(-.1005, 52.7205), (-.1005, 53.999), (-.55, 55.45), (-1.45, 55.90), (-2.38, 56.17), (-2.90, 56.48), (-3.51, 57.07), (-4.13, 58.00), (-5.55, 59.13), (-6.25, 59.70), (-6.42, 59.55),
        (-5.54, 58.46), (-4.78, 57.75), (-4.55, 57.30), (-4.22, 56.75), (-1.50, 54.18), (-.70, 53.42), (-.70, 52.7205)]


def _separating(A):
    """分框機構（EP31 Fig. 10 的 1–4、6 號；C51-1 pp.102–103）：扳手柄時長連桿頂起最上層庫框，中、短連桿依序帶起下面兩框，讓出取庫的空隙。

    分框軸橫穿最下層庫框，左、右各一支桿；左端的手柄在拱架左腿前面往外折（LINE49 p.4）。右側的短連桿安全托架會碰到護罩操作連桿的帶狀範圍，沒有做。
    """
    f1, f2, f3, f4 = (f"MG_Frame_{k:03d}" for k in (1, 2, 3, 4))
    W = lambda x, s, n, k=0: at3(x, s, n, k)
    yz = lambda s, n, k=0: tuple(at(s, n, k))
    hub = yz(*FSH, 3)
    a = math.radians(FLV_A)
    ls, ln = FSH[0] + FLV * math.cos(a), FSH[1] + FLV * math.sin(a)      # 桿端（最下層庫框座標）
    us, un = FLK_S, FSH[1]
    A.cut(f4, g.hole(W(5, *FSH, 3), W(36, *FSH, 3), .252, 28))
    xs = 7.92, arm_out(FSH[0], 1) + .62
    sh = A.pin("MG_FrameShaft", .50, W(xs[0], *FSH, 3), W(xs[1], *FSH, 3), parent=f4)
    A.turn(sh, (1, 0, 0))
    for i, d in enumerate((-1, 1)):
        xb = arm_out(12.0, d)
        so, mo, lo, lv = ((.26, .40), (.50, .66), (.80, 1.03), (.40, .72)) if d < 0 else ((.55, .69), (.75, .91), (1.05, 1.28), (.32, .62))
        rng = lambda q: sorted((xb + d * q[0], xb + d * q[1]))
        xh = arm_out(FSH[0] + (.5 if d > 0 else 0), d) + d * .06
        r0, r1 = rng(lv)
        lever = g.union(g.ex("x", g.hull_circles([(*hub, .50), (*yz(ls, ln, 3), .32)], 32), r0, r1), g.cyl((min(xh, r0), *hub), (max(xh, r1), *hub), .4995, 32))
        lever = A.add("MG_FrameLever", g.cut(lever, g.hole((5, *hub), (36, *hub), .2505, 28)), (xh, *hub), parent=sh.name, bevel=0, idx=i + 1)
        xp = (xh + (r1 if d < 0 else r0)) / 2
        A.pin("MG_FramePin", .25, W(xp, FSH[0], FSH[1] - .56, 3), W(xp, FSH[0], FSH[1] + .56, 3), through=[lever.name, sh.name], parent=lever.name)
        # 連桿：lk(件, 內外 X, 平面形, 樞銷所在的零件與位置)
        r0, r1 = rng(lo)
        A0, B0 = np.array(yz(ls, ln, 3)), np.array(yz(us, un))
        u = (B0 - A0) / np.linalg.norm(B0 - A0)
        v = np.array([u[1], -u[0]])
        m0 = A0 * .45 + B0 * .55
        ll = g.union(g.ex("x", g.hull_circles([(*A0, .34), (*(A0 + u * 1.2), .40)], 24), r0, r1), g.ex("x", g.hull_circles([(*(A0 + u * 1.2), .40), (*B0, .34)], 24), r0 + .0003, r1 - .0003),
                     g.ex("x", g.hull_circles([(*(m0 - v * .45), .18), (*(m0 - u * .5), .30), (*(m0 + u * .5), .30)], 20), r0 + .0006, r1 - .0006))       # 中段一側的小凸肩
        ll = A.add("MG_LongLink", ll, (r0, *A0), parent=lever.name, bevel=0, idx=i + 1)
        r0, r1 = rng(mo)
        ml = g.ex("x", g.thick([yz(12.6, un + .05), yz(13.3, un - .9), yz(12.95, un - 1.9), yz(12.6, un - 3.0)], [.62, .80, .85, .60], .3), r0, r1)
        ml = A.add("MG_MidLink", g.cut(ml, g.ex("x", g.hull_circles([(*yz(12.6, un, 1), .162), (*yz(12.6, un - .42, 1), .162)], 20), r0 - 1, r1 + 1)), (r0, *yz(12.6, un)), parent=f1, bevel=0, idx=i + 1)
        r0, r1 = rng(so)
        sl = g.ex("x", g.thick([yz(13.7, un + .05, 1), yz(13.85, un - 1.3, 1), yz(13.7, un - 3.35, 1)], [.60, .75, .62], .3), r0, r1)
        sl = A.add("MG_ShortLink", g.cut(sl, g.ex("x", g.hull_circles([(*yz(13.7, un, 2), .162), (*yz(13.7, un - .80, 2), .162)], 20), r0 - 1, r1 + 1)), (r0, *yz(13.7, un, 1)), parent=f2, bevel=0, idx=i + 1)
        for part, lk, q, s, n, k in ((lever.name, lo, 0, ls, ln, 3), (f1, lo, 0, us, un, 0), (f1, mo, 0, 12.6, un, 0), (f2, mo, 1, 12.6, un, 1), (f2, so, 0, 13.7, un, 1), (f3, so, 1, 13.7, un, 2)):
            x = xb + d * lk[1]
            L = .26 + .30 if part == lever.name else abs(x - arm_out(s, d)) + .40
            it = {id(lo): ll, id(mo): ml, id(so): sl}[id(lk)]
            st = A.screw("MG_LinkStud", .3125, L, W(x + d * .002, s, n, k), (-d, 0, 0), "round", through=[] if q else [it.name], into=part, parent=part, hd=.54, hh=.07)
            if d > 0 and part == lever.name:        # 右下端：拱架右腿離頭只有 .85 吋，退出螺孔後往上拿
                A.route(st, [(.60, 0, 0), (0, 0, 1)])
    # 手柄（I-5825）：由軸往前到腿的前面，往左折、直立往上、再折回，握柄朝左。
    # 各折點由實機左側照 × LINE49 交會（殘差 .04–.20 吋）：握柄端 X 4.32、Z 65.3；折回處 X 4.9–7.0、Z 62.3–62.8；下折 X 4.69、Z 54.1；桿身 Y −1.6…−.75，為了讓開腿的前面（Y −1.67）放在 −2.0
    e = np.array([-1.0, 0.0])
    p = lambda x, z, y=-2.02: (x, y, z)
    # 桿是壓扁的鍛件：前後 .50、另一邊 .34，彎角中心線半徑 .70（實機左、右側照；C51-1 p.102）
    bar = [p(8.08, hub[1]), p(8.08, 53.95), p(4.80, 53.95), p(4.80, 62.45), p(6.98, 62.45), p(6.98, 65.48)]
    hd = g.union(g.ex("x", g.hull_circles([(*hub, .42), (-2.02, hub[1], .25)], 32), 7.92, 8.24), g.sweep(g.fillet_path(bar, .70), g.fillet(g.rect(-.25, -.17, .25, .17), .11), ref=(0, 1, 0)),
                 g.turned(p(6.82, 65.25), (-1, 0, 0),[(0, .24), (.12, .27), (.30, .24), (.55, .20), (.90, .27), (1.45, .43), (1.85, .45), (2.20, .36), (2.38, .16)], 28))
    hd = A.add("MG_ElevatingHandle", g.cut(hd, g.hole((7, *hub), (9, *hub), .2505, 28)), (8.08, *hub), parent=sh.name, bevel=0)
    t = np.array([0, -e[1], e[0]])
    A.pin("MG_FramePin", .19, np.array([8.08, *hub]) - t * .44, np.array([8.08, *hub]) + t * .44, through=[hd.name, sh.name], parent=hd.name)
    # 短連桿安全托架（左）I-5902：腳板伸進拱架左腿的槽，鎖在外側腹板的內面；橫片伸出腿外，刀形臂再往前上方伸到連桿旁邊
    xi, xw = ARCH_X_IN[0] + .005, 6.50             # 左腿外側腹板的內面 X（在整機檔量得）
    A.cut("FR_Arch", g.box(xw, xi + .2, -.36, 1.45, 52.22, 54.12))         # 腹板內面的加工座：只刮平鑄造面與槽底圓角
    sb = g.union(g.box(xw + .0015, xw + .35, -.25, 1.35, 52.35, 54.0), g.box(xw + .0017, xi + .1255, -.25, -.10, 52.72, 53.9995),       # 下緣 52.72：在手柄轂的上面，手柄才能往左抽離軸
                 g.ex("x", SAFE[:2] + [tuple(map(float, q)) for e in (SAFE[2:10], SAFE[10:17]) for q in g.spline(e, 5)] + SAFE[17:], xi + .0015, xi + .126))
    sb = A.add("MG_LinkSafety", sb, (xw, .55, 53.2), parent="FR_Arch", bevel=.01)
    for z in (52.72, 53.60):         # 上面 Z 54.1 起是分類器入口左托架的法蘭
        sc = A.screw("MG_SafetyScrew", .375, .875, (xw + .35, .62, z), (-1, 0, 0), "fil", through=[sb.name], into="FR_Arch", parent="FR_Arch")
        A.route(sc, [(4, 0, 0), (0, -1, 0)])        # 從拱架裡面退出，再往前拿


DIAL_S, DIAL_N = 24.8, -7.15    # 刻度盤的 s、最低位置時最上面一個的 n：Fig. 10 重解的相機、升兩格，四個盤心讀到 s 24.77–24.80、間距 2.46–2.57


def _indicator(A):
    """字體指示托架（Fig. 10 的 8 號、步驟 149）：鎖在最下層庫框底面，隨庫框升降；四個八角刻度盤各代表一庫，9 號指示桿固定在入口托架上，指著工作中的那一庫。"""
    f4 = "MG_Frame_004"
    o, tag = at3(0, 0, 0), dict(R=FR, local=True, bevel=0)
    n0 = -3 * P.MAG_GAP + F_N[1]
    xb = (6.45, 6.62)
    br = g.union(g.box(xb[0], arm_out(16.4, -1) + .62, 15.8, 17.0, n0 - .22, n0 - .0015), g.box(xb[0], xb[0] + .30, 15.8, DIAL_S, n0 - .95, n0 - .002),
                 g.ex("x", g.fillet([(DIAL_S - .42, DIAL_N + .75), (DIAL_S + .42, DIAL_N + .75), (DIAL_S + .42, DIAL_N - 8.1), (DIAL_S - .42, DIAL_N - 8.1)], .3), *xb))
    br = A.add("MG_IndicatorBracket", br, o, parent=f4, mat="SteelPaint", **tag)
    x = arm_out(16.4, -1) + .33
    for s in (16.05, 16.75):
        A.screw("MG_IndicatorScrew", .25, .60, at3(x, s, n0 - .22), (0, *EN), "fil", through=[br.name], into=f4, parent=f4)
    for k in range(4):
        n = DIAL_N - k * P.MAG_GAP
        oc = [(DIAL_S + .64 * math.cos(math.radians(22.5 + 45 * q)), n + .64 * math.sin(math.radians(22.5 + 45 * q))) for q in range(8)]
        dl = A.add("MG_IndicatorDial", g.ex("x", oc, xb[0] - .0785, xb[0] - .0015), at3(xb[0], DIAL_S, n) * 0 + o, parent=br.name, mat="SteelDark", idx=k + 1, **tag)
        A.screw("MG_IndicatorScrew", .19, .22, at3(xb[0] - .0785, DIAL_S, n), (1, 0, 0), "round", through=[dl.name], into=br.name, parent=br.name)
    # 指示桿與托架（I 型扁鋼）：鎖在分類器入口左托架外側
    xe = 7.36
    from . import m09_distributor as D9
    xs = D9._mx(D9.E_PLATE[1], -1)  # 左托架側板的外面；鉸座板的前面才有平面可以鎖
    arm = g.union(g.ex("x", g.thick([(4.95, 64.62), (6.55, 64.5), (7.25, 64.75), (8.05, 65.9), (8.65, 67.25)], [.95, .8, .8, .55, .42], .3), xe - .20, xe - .0015),
                  # 腳是兩螺絲、兩定位銷的圓角方板：Fig. 10 讀四角，加上鉸眼對齊的修正（09.md 2f）
                  g.ex("x", g.fillet(g.ccw([(4.91, 65.40), (3.34, 64.27), (4.18, 63.27), (5.75, 64.20)]), .20), xe - .215, xs - .0015),
                  g.box(6.02, xe - .0025, 8.45, 8.85, 66.95, 67.38), g.ex("x", g.thick([(8.65, 67.30), (8.80, 63.40), (10.05, 62.55)], [.42, .40, .22], .2), 6.02, 6.16))
    ar = A.add("MG_IndicatorLever", arm, (xe, 7.0, 64.6), parent="DI_EntranceBracket_001", bevel=0, mat="SteelPaint")
    for y, z in ((4.84, 65.06), (4.24, 63.60)):
        A.pin("MG_IndicatorDowel", .125, (xe - .21, y, z), (xe + .84, y, z), through=[ar.name, "DI_EntranceBracket_001"], parent="DI_EntranceBracket_001", fit=.0003)
    for y, z in ((3.99, 64.24), (5.20, 64.35)):
        A.screw("MG_IndicatorScrew", .25, 1.05, (xe - .215, y, z), (1, 0, 0), "fil", through=[ar.name], into="DI_EntranceBracket_001", parent="DI_EntranceBracket_001")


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
    A.pin("MG_GuardShaft", .50, (9.12, *GSH), (32.05, *GSH), through=["MG_FrontGuideBracketL", "MG_FrontGuideBracketR", "MG_GuardLever_001", "MG_GuardLever_002"], parent="MG_FrontGuideBracketL")
    A.turn("MG_GuardShaft", (1, 0, 0))
    _shaft_levers(A)
    A.oil("MG_FrontGuideBracketL", (9.40, GSH[0], GSH[1] + .60), (0, 0, 1), d=.125, depth=.40)
    A.oil("MG_FrontGuideBracketR", (_FR.FIN12[0] + .14, GSH[0], GSH[1] + .80), (0, 0, 1), d=.125, depth=.56)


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
    # 兩端的耳：伸到側臂的凹口裡，由最上框的螺絲或下面三框的可調停靠柱鎖住
    ear = [lean(g.box(*sorted((FX[i][i] - d * 1.2, FX[i][i] - d * .06)), *TAB_S, *TAB_N), d) for i, d in enumerate((-1, 1))]
    return g.boolean(g.union(m, *ear), _slots(-1.5, -.9, .0015, .0025))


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
                 [g.hcircle(*HINGE, .072, 20)])
        # 下緣讓開下一層庫最前面的夾合螺絲頭：螺絲頭要能留在庫上，擒縱座整組才拿得走
        x, s = screw_at()[8 * i]
        m = g.cut(lean(m, (-1, 1)[i]), g.cyl((x, s, -P.MAG_GAP - .3), (x, s, -P.MAG_GAP + .22), .32, 28),
                  g.box(x0 - 1, x1 + 1, TAB_S[0] - .01, 2.5, TAB_N[0] - .0015, 0))       # 擒縱座的耳由端塊上面跨過去
        A.add("MG_EscEndPiece", m, at3(0, 0, 0, k), parent=bar.name, **tag, bevel=0, idx=2 * k + i + 1)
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
        pg = A.add("MG_Plunger", plunger_mesh(ch), at3(chx(ch, PL_S0), PL_S0, PL_N, k), parent=pb.name, **tag, bevel=0, idx=i)
        pg.props["axis"] = tuple(float(c) for c in FR @ g.rotm("z", -W.tilt(ch))[:, 1])     # 沿導條裡的斜槽進退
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
    # 外板（Fig. 10 的 5 號）：斜置的平板，中間有繞著圓鈕的弧形窗；以兩條橫檔接到裡面的側板
    xp = (7.10, 7.40)
    kn = (-11.0, 53.2)
    pl = g.fillet([(-7.68, 53.74), (-10.07, 56.83), (-10.68, 57.57), (-11.29, 57.74), (-11.72, 57.57), (-16.24, 53.91), (-16.63, 53.39), (-16.59, 52.91), (-13.90, 49.74), (-12.94, 50.30), (-12.77, 50.87),
                   (-10.94, 52.39), (-10.03, 51.91)], [.1, .2, .3, .3, .3, .4, .3, .3, .15, .3, .3, .2, .3])
    pw = g.fillet([(-8.85, 54.17), (-9.29, 54.80), (-10.24, 55.52), (-11.20, 55.70), (-12.07, 55.39), (-12.85, 54.87), (-13.00, 54.35), (-12.59, 53.93), (-12.07, 54.04), (-11.37, 54.52), (-10.68, 54.52),
                   (-10.07, 54.00), (-9.42, 53.65)], [.15, .3, .5, .5, .5, .3, .2, .2, .3, .3, .3, .3, .15])
    s += [g.cut(g.union(g.ex("x", pl, *xp), g.cyl((xp[0] - .06, *kn), (xp[1] - .0005, *kn), .98, 40)), g.ex("x", pw, 6, 8)),
          g.ex("x", g.hull_circles([(*ARM_PV[1], .70), (-13.30, 50.475, .27)], 32), 8.11, 8.36),       # 夾住承接臂轂的內頰
          g.box(xp[1] - .1, x0 + .1, -13.60, -13.00, 50.20, 50.75), g.box(xp[1] - .1, x0 + .1, -9.90, -9.30, 52.30, 52.88), g.box(x0 + .0007, x1 - .0007, -9.95, -9.25, 51.0, 52.8795)]
    br = A.add("MG_FrontGuideBracketL", g.union(*s), (9.4, -10.0, 46.0), bevel=.025, mat="CastIronPaint", parent="FR_Column")
    # 圓鈕與它的軸、窗裡的桿（Fig. 10；多半是抬升條凸輪軸的操作桿，C51-1 p.103）
    A.cut(br, g.hole((6.5, *kn), (8.5, *kn), .252, 28))
    kb = A.add("MG_CamLeverKnob", g.union(g.cyl((5.80, *kn), (6.30, *kn), .87, 48, ch=.04), g.cyl((6.2, *kn), (xp[0] - .0615, *kn), .42, 32), g.cyl((6.3, *kn), (7.60, *kn), .25, 28), g.cyl((5.70, *kn), (5.85, *kn), .22, 24, ch=.05)),
               (6.3, *kn), parent=br.name, bevel=0)
    rp = (-9.68, 54.30)
    lv = g.union(g.ex("x", g.hull_circles([(*kn, .50), (*rp, .36)], 28), xp[1] + .0015, xp[1] + .21), g.cyl((xp[0] - .10, *rp), (xp[1] + .1, *rp), .30, 28, ch=.03))
    lv = A.add("MG_CamLever", g.cut(lv, g.hole((6, *kn), (9, *kn), .2505, 28)), (xp[1], *kn), parent=kb.name, bevel=0)
    wx = xp[1] + .2115
    ws = A.add("MG_CamLeverWasher", g.cyl((wx, *kn), (wx + .06, *kn), .42, 28), (wx, *kn), parent=kb.name, bevel=0)
    A.screw("MG_CamLeverScrew", .1875, .50, (wx + .06, *kn), (-1, 0, 0), "hex", through=[ws.name], into=kb.name, parent=kb.name)
    A.cut("FR_Column", g.box(7.85, 9.75, -12.60, -7.25, GB_TOP, 45.6))
    for y, L in ((-11.95, 1.375), (-10.60, 1.375), (-9.25, 1.375), (-7.90, 1.125)):
        sc = A.screw("MG_BracketScrew", .375, L, (8.35, y, 45.16), (0, 0, -1), "fil", through=[br.name], into="FR_Column", parent="FR_Column")
        A.route(sc, [(0, 0, L + .10), (-1, 0, 0)])          # 上面有外板的橫檔：退出螺孔後往左拿
    for y, L in ((-11.28, .875), (-8.58, 1.75)):
        A.pin("MG_BracketPin", .3125, (8.55, y, 45.14), (8.55, y, 45.14 - L), through=[br.name, "FR_Column"], parent="FR_Column")
    _support_arm(A, 1, br.name)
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
                      ("MG_Worm", "MG_WormGear", "蝸桿與蝸輪嚙合"), ("MG_Worm", "MG_WormHousing", "軸頸在蝸輪箱的軸承孔裡轉"), ("MG_StopPawl", "MG_StopShoe", "pawl 落在停止片缺口")):
        A.touch(a, b, why, .05)


def _takedown(A):
    """拆解（WT p.31–41）：整組離開的宣告，先後就是宣告的先後。

    真機抽下面的庫以前，先用分框手柄把上面的框掀開；規劃器沒有「掀開」這種中間姿態，所以改成由上往下，一層的庫、擒縱座、庫框都拿走才換下一層。
    """
    v = lambda x, up, back: (x, *(EN * up + ES * back))       # (X, 庫面法向, 沿坡往後)
    off = v(0, 1, 0)
    # 先拿掉兩側的東西：承接臂、字體指示托架、分離連桿、導板（連壓條往外側退出調整銷）、分離手柄（往左抽離軸，再往前）
    for i, d in ((1, -1), (2, 1)):
        A.unit(f"取庫承接臂 {i}", [f"MG_SupportArm_{i:03d}"], [(0, 0, 1)])
    A.unit("字體指示托架", ["MG_IndicatorBracket"], [(-8, 0, 0), (0, -1, 0)])
    for i in (1, 2):
        A.unit(f"分離長連桿 {i}", [f"MG_LongLink_{i:03d}"], [off])
    for i, d in ((1, -1), (2, 1)):
        A.unit(f"庫框導板 {i}", [f"MG_FrameGuide_{i:03d}"], [(d * .7, 0, 0), off])
    A.unit("分離手柄", ["MG_ElevatingHandle"], [(-.5, 0, 0), (0, -3.5, 0), (-3, 0, 0), (0, 0, 1)])
    # 升降拉桿：翼形銷抽掉以後，兩端眼桿、螺帽和管子整支走（拆機表步驟 38）
    for i in (1, 2):
        A.route(f"MG_TieRodPin_{i:03d}", [(1, 0, 0)])
    # 抬出下叉口、往前退出上叉口，移到右邊再降到蝸輪箱托架下面，往後抽出
    A.unit("升降拉桿", ["MG_TieRodEnd_001", "MG_TieRodEnd_002"], [(0, 0, 1.40), (0, -1.1, 0), (2.6, 0, 0), (0, .9, 0), (0, 0, -2.2), (0, 1, 0)])
    # 擒縱座：推桿前端在字模護板下面，先抬 .19、往後 .5 讓開，再抬 .25 讓兩端的耳越過側臂
    esc = [v(0, .19, 0), v(0, 0, .5), v(0, .25, 0), v(0, 0, .7), off]
    for k in range(4):
        q = f"_{k + 1:03d}"
        A.unit(f"鎖扣 {k + 1}", [f"MG_Latch_{2 * k + i:03d}" for i in (1, 2)], [off])
        A.unit(f"字模庫 {k + 1}", ["MG_PlateUpper" + q, "MG_PlateLower" + q], [v(0, 10 + P.MAG_GAP * k, 0), v(0, 0, -1)])
        if k < 3:
            A.unit(f"擒縱座 {k + 1}", ["MG_EscapementBar" + q], esc)
            A.unit(f"字模庫框 {k + 1}", ["MG_Frame" + q], [off])
        else:                           # 最下層的端塊螺絲被護板桿擋住，擒縱座跟著庫框一起走，離機後再拆
            A.unit("最下層庫框與擒縱座", ["MG_Frame" + q, "MG_EscapementBar" + q], esc)
        # 擒縱座離機、鉸桿抽掉以後：pawl 的球頭勾在 verge 的窩裡，連 verge 一起沿法向拿出來，再往側面滑開
        A.unit(f"擒縱件 {k + 1}", [f"{p}_{91 * k + c + 1:03d}" for c in range(P.CH_N) for p in ("MG_Verge", "MG_PawlFront", "MG_PawlRear")], [v(0, -1, 0)])
        if k == 0:
            A.unit("字模護板", ["MG_MatrixGuard"], [v(0, .4, 0), v(0, 0, 1.5), off])
    # 庫框都離開以後：曲柄座連曲柄先往前走，前萬向接頭由軸端退出，下接軸才能沿自己的軸線往前抽；蝸桿與後接頭留在蝸輪箱
    A.unit("前萬向接頭", ["MG_UniversalJoint_001"], [[-.70 * c for c in A.crank_dir], (0, -1, 0)])
    A.unit("曲柄下接軸", ["MG_CrankShaftLower"], [[-17 * c for c in A.crank_dir]], keep=["MG_UniversalJoint_002", "MG_Worm"])
    A.unit("安全托架", ["MG_LinkSafety"], [(4, 0, 0), (0, -1, 0)])
    # 停止 pawl 座連桿一起走 → 齒輪由後窗拿出 → 滑柱往上抽（WT p.34 第 39 步）→ 軸殼
    A.unit("停止 pawl 座", ["MG_PawlGuide", "MG_PawlRod", "MG_PawlTurnbuckle", "MG_PawlRodEnd"], [v(0, 0, .5), v(0, -.64, 0), v(0, 0, 1.2), v(0, -.45, 1)])
    A.route("MG_WormGear", [(0, 0, .30), (1, 0, 0)])        # 先抬離蝸桿的齒，再往右拿出來
    A.unit("升降扇形齒輪", ["MG_Sector"], [v(0, 0, 1)])
    A.unit("升降滑柱", ["MG_ElevatingShaft"], [off])


def build(A):
    for k in range(4):
        _magazine(A, k)
        _frame_fit(A, k)
        _escapement(A, k)
    _elevating(A)
    _levers(A)
    _guard(A)
    _declare(A)
    _takedown(A)
