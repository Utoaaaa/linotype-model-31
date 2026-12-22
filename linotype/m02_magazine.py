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
        esc["x"] = lever_x(ch) - lever_x(0)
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
    p = [(0, -.13), (.09, -.13), (.13, -.055), (L, -.055), (L, .055), (.03, .055), (0, .025)]
    m = g.ex("x", p, -.035, .035)
    m.v[:, 0] += m.v[:, 1] * math.tan(math.radians(W.tilt(ch)))
    return m


@functools.lru_cache(None)
def op_mesh():
    """操作桿：原點 F62，正常位置。後端圓頭由長鍵桿抬起，上方開口槽夾住擒縱桿的球頭。"""
    a = math.degrees(math.atan2(*(_BM - F62)[::-1]))
    k = K_ARM
    hub = g.ex("x", g.circle(0, 0, .155, 20), -.035, .035)
    arm = g.ex("x", g.fillet([(0, -.10), (k - .06, -.05), (k - .06, .05), (0, .09)], 0), -.035, .035)
    knob = g.ex("x", g.circle(k, 0, KNOB_R, 16), -.035, .035)
    s, w = S_ARM, SOCK_R + .0015
    fork = g.ex("x", [(0, -.08), (s - .20, -.115), (s + .05, -.132), (s + .05, -w), (s - .13, -w), (s - .13, w),
                      (s + .06, w), (s + .06, .155), (s - .16, .165), (0, .10)], -.035, .035).rot("x", a)
    m = g.cut(g.union(hub, arm, knob, fork), g.hole((-1, 0, 0), (1, 0, 0), .0955, 16))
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
EDGE = .42                  # 最外側槽道中心到板邊


def _plate(n0, n1, floor, up):
    """一片板：四角梯形加 91 條沿扇形方向的槽（兩端截面放樣，槽寬固定）。"""
    rings = []
    for s, xf in ((0.0, P.ch_x_lo), (P.MAG_L, P.ch_x_up)):
        pts = []
        for ch in range(P.CH_N):
            c, w = xf(ch), P.CHANNELS[ch][1] / 2
            pts += [(c - w, n1), (c - w, floor), (c + w, floor), (c + w, n1)]
        a, b = xf(0) - EDGE, xf(P.CH_N - 1) + EDGE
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
    return g.boolean(_plate(N_BOT, N_LOW, N_FLOOR, False), _slots(N_BOT - .1, N_LOW + .1, .0015, .004)
                     + [g.hole((x, s, -.7), (x, s, -1.1), .097, 14) for x, s in screw_at()])


@functools.lru_cache(None)
def plate_upper():
    # 側緣的夾合螺絲孔（每側 8 個）；鎖條的兩個導銷孔在板邊
    t = [g.hole((x, s, .1), (x, s, -.4), .097, 14) for x, s in screw_at()]
    return g.boolean(_plate(0.0, N_UP, N_CEIL, True), t)


RAIL_W = .27                # 側條寬


def edge(s, side):
    """字模庫板邊在 s 處的 X；side −1 左、+1 右。"""
    return chx(0, s) - EDGE if side < 0 else chx(P.CH_N - 1, s) + EDGE


def screw_at():
    return [(edge(s, d) - d * RAIL_W / 2, s) for d in (-1, 1) for s in np.linspace(.6, P.MAG_L - .5, 8)]


@functools.lru_cache(None)
def side_rail(d):
    """側條：夾在上下板之間，封住兩側。"""
    n0, n1 = N_LOW, N_UP
    r = []
    for s in (0.0, P.MAG_L):
        x0, x1 = sorted((edge(s, d), edge(s, d) - d * RAIL_W))
        r.append([(x0, s, n0), (x1, s, n0), (x1, s, n1), (x0, s, n1)])
    m = g.loft(r)
    m = m if g.signed_volume(m) > 0 else m.flip()
    return g.boolean(m, [g.hole((x, s, .1), (x, s, -1.1), .097, 14) for x, s in screw_at() if (x > 20.5) == (d > 0)])


BARS = (4.35, 10.6, 17.2, 24.4)     # 橫條中心 s
BAR_T = .33                         # 橫條厚 B：EP31 Fig. 8


@functools.lru_cache(None)
def cross_bar(i):
    s, w = BARS[i], .55 if i < 3 else .42
    p = [(edge(s - w, -1) + .03, s - w), (edge(s - w, 1) - .03, s - w), (edge(s + w, 1) - .03, s + w), (edge(s + w, -1) + .03, s + w)]
    m = g.extrude(p, N_BOT - .001 - BAR_T, N_BOT - .001, ch=.02)
    return g.boolean(m, [g.hole((x, s, -2), (x, s, -1.10), .127, 16) for x in FS_X]) if i < 3 else m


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


# ── 庫框（每庫一個，字模庫與擒縱都裝在框上；X 方向左右各一條側臂，兩根橫樑） ──
FX = ((10.52, 11.18), (29.82, 30.48))       # 側臂的 X 範圍
F_N = (N_BOT - .001 - BAR_T - .0015, -1.90)     # 橫樑頂、底（橫條坐在橫樑上）
F_BEAM = (BARS[0], BARS[1], BARS[2])
LIFT_S = 7.4                # 抬升凸輪軸 s


@functools.lru_cache(None)
def frame_mesh():
    s = []
    prof = g.fillet([(-.05, -.95), (3.6, -.95), (4.1, F_N[0]), (17.9, F_N[0]), (17.9, F_N[1]), (4.0, F_N[1]), (-.05, -1.78)], [.1, .3, 0, .15, .3, .5, .2])
    for a, b in FX:
        s.append(g.ex("x", prof, a, b))
    for c in F_BEAM:
        s.append(g.box(FX[0][1] - .1, FX[1][0] + .1, c - .5, c + .5, F_N[1] + .05, F_N[0]))
    # 端塊座：把擒縱座的端塊鎖在側臂內側
    s += [g.box(FX[0][1] - .05, ESC_X[0] - .303, .25, 1.0, -1.75, -1.02), g.box(ESC_X[1] + .303, FX[1][0] + .05, .25, 1.0, -1.75, -1.02)]
    # 疊放腳：坐在下一庫側臂的上面，四庫一起升降；側臂外側的導鍵走在 MG_FrameGuide 的槽內
    for a, b in FX:
        s += [g.box(a + .02, b - .02, 2.2, 3.2, -P.MAG_GAP - .9485, -1.7), g.box(a + .02, b - .02, 5.7, 6.7, F_N[0] - P.MAG_GAP + .0015, -1.8)]
    s += [g.box(FX[0][0] - KEY_W, FX[0][0] + .1, GS - .30, GS + .30, F_N[1] + .02, F_N[0] - .02),
          g.box(FX[1][1] - .1, FX[1][1] + KEY_W, GS - .30, GS + .30, F_N[1] + .02, F_N[0] - .02)]
    m = g.union(*s)
    t = [g.hole((FX[0][0] - 1, LIFT_S, -1.62), (FX[1][1] + 1, LIFT_S, -1.62), .2505, 28)]
    t += [g.hole((x, c, -3), (x, c, -1), .127, 16) for x in FS_X for c in F_BEAM]
    t += [g.hole((x, c, -1.35), (x + 1.4, c, -1.35), .127, 16) for x in (FX[0][0] - .2, FX[1][0] - .4) for c in FS_E]
    return g.boolean(m, t)


GS, KEY_W = 9.0, .35              # 導軌中心 s、導鍵伸出量


def _magazine(A, k):
    tag = dict(R=FR, local=True)
    o = at3(0, 0, 0, k)
    n4 = f"_{k + 1:03d}"
    fr = A.add("MG_Frame", frame_mesh(), o, **tag, mat="CastIronPaint", bevel=0)
    up = A.add("MG_PlateUpper", plate_upper(), o, parent=fr.name, **tag, bevel=0)
    lo = A.add("MG_PlateLower", plate_lower(), o, parent=fr.name, **tag, bevel=0)
    for i, d in enumerate((-1, 1)):
        A.add("MG_SideRail", side_rail(d), o, parent=lo.name, **tag, bevel=0, idx=2 * k + i + 1)
    for i in range(4):
        A.add("MG_CrossBar", cross_bar(i), o, parent=lo.name, **tag, bevel=0, idx=4 * k + i + 1)
    for i, (x, s) in enumerate(screw_at()):
        m = g.union(g.cyl((0, 0, 0), (0, 0, -.985), .0925, 14), g.cyl((0, 0, .001), (0, 0, .055), .15, 20))
        A.add("MG_BindingScrew", m, at3(x, s, 0, k), parent=up.name, **tag, bevel=0, idx=16 * k + i + 1, kind="screw")
    A.add("MG_LockingBar", lock_bar(), o, parent=up.name, **tag, bevel=0)
    A.add("MG_GuardStrip", guard_strip(), o, parent=up.name, **tag, bevel=0)
    A.add("MG_LiftBar", g.box(edge(LIFT_S, -1) + .3, edge(LIFT_S, 1) - .3, LIFT_S - .45, LIFT_S + .45, -1.36, N_BOT - .001), o, parent=fr.name, **tag, bevel=.02)
    # 抬升凸輪軸：兩端圓頭、中間兩個偏心凸輪托住抬升條
    c = g.union(g.cyl((FX[0][0] - .45, 0, 0), (FX[1][1] + .45, 0, 0), .249, 24),
                *[g.cyl((x, 0, .0), (x + .9, 0, .0), .2585, 24) for x in (13.0, 27.1)], g.cyl((FX[0][0] - .40, 0, 0), (FX[0][0] - .10, 0, 0), .36, 6))
    A.add("MG_LiftCamShaft", c, at3(0, LIFT_S, -1.62, k), parent=fr.name, **tag, bevel=0)
    for i, d in enumerate((-1, 1)):
        a = FX[0][1] if d < 0 else FX[1][0]
        e = edge(1.15, d)
        p = [(a, -.94), (e + d * .10, -.94), (e + d * .10, .004), (e - d * .22, .004), (e - d * .22, .13), (a, .13)]
        m = g.extrude([(x, n) for x, n in p], .95, 1.35).xf([[1, 0, 0], [0, 0, 1], [0, 1, 0]])
        A.add("MG_Latch", m, o, parent=fr.name, **tag, bevel=0, idx=2 * k + i + 1)
    # 每框 10 支螺絲：橫樑鎖橫條 6、側臂鎖擒縱端塊 4
    sc = screw_mesh(.25, .75, "fil")[0]
    i = 10 * k
    for x in FS_X:
        for c in F_BEAM:
            i += 1
            A.add("MG_Screw", sc, at3(x, c, F_N[1] + .049, k), FR @ g.rotm("x", 180), fr.name, local=True, bevel=0, idx=i, kind="screw")
    for q, x in ((-1, FX[0][0]), (1, FX[1][1])):
        for c in FS_E:
            i += 1
            A.add("MG_Screw", screw_mesh(.25, .95, "fil")[0], at3(x + q * .001, c, -1.35, k), FR @ g.rotm("y", 90 * q), fr.name, local=True, bevel=0,
                  idx=i, kind="screw")


# ── 換庫：升降滑柱、齒條與齒輪、彈簧鼓、蝸桿蝸輪、萬向接頭、曲柄 ────────────────
# 滑柱與庫面垂直，最下面的庫框固定在它的頂端（EP31 Fig. 8）。這一節用 (s, m)：m＝離最上層庫面的深度＝−n。
XS, SS, HS = P.ch_x_lo((P.CH_N - 1) / 2), F_BEAM[1], 1.2         # 滑柱中心 X、s、半寬（約 2.4 吋方）
M_TOP = 3 * P.MAG_GAP - F_N[1] - .05 + .0015        # 滑柱頂（最下面庫框橫樑的底）
PIN_T, PIN_DP = 15, 2 * math.pi         # 升降齒輪：周節 .5，一圈＝7.5 吋＝三個庫距
PIN_R = PIN_T / PIN_DP / 2
M_PIN = 18.0
S_DR = SS + HS + .16 + PIN_R            # 鼓軸 s（齒條節線離滑柱後面 .16）
M_END = M_PIN + 3 * P.MAG_GAP + 1.9     # 滑柱下端
WT, GT, W_D, G_D = 6, 18, 1.3, 2.6      # 蝸桿頭數、蝸輪齒數、節圓徑：曲柄一圈＝蝸輪 1/3 圈＝升降 2.5 吋
X_CR = 29.95                            # EP31 Fig. 6 讀值 29.71；往右 .24 讓開組字器皮帶輪與傘齒輪
CR_HUB = np.array([X_CR, P.FACE_Y[0] - 4.11, 33.89])        # 曲柄轂（EP31 Fig. 6 校正讀值）
CR_TILT, W_TILT = 7.0, 20.0             # 曲柄軸、蝸桿軸的仰角（往後上方）
ARCH_X_IN = getattr(_FR, "ARCH_X_IN", (8.0, 33.9))      # 拱架左、右腿內面 X；m11 還沒匯出時用舊值


def arch_y(z):
    """拱架腿在高度 z 的前、後緣 Y：取自 m11；還沒匯出時用照片量測值內插。"""
    if hasattr(_FR, "arch_y"):
        return _FR.arch_y(z)
    return (float(np.interp(z, (49.2, 57.4, 62.9, 69.1, 73.7), (-1.75, -1.59, -1.44, -1.09, -.95))),
            float(np.interp(z, (48.9, 53, 57.7, 61.6, 65.1, 68.1, 74), (3.03, 3.59, 3.30, 2.70, 2.87, 2.59, 2.43))))


def _sup(A):
    """升降托架的座：EP31 Fig. 8 #15 的支座；機架更新前暫用立柱。"""
    return "FR_ElevSupport" if "FR_ElevSupport" in A.items else "FR_Column"


GUIDE_AT = (14.0, 8.0)                  # 庫框導軌鎖在拱架腿上的位置 (s, m)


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
    col = P.COL["y1"] + .58             # 立柱後橫梁背面的座面
    # 滑柱：本體、頂端凸緣、齒條
    pts = _rack()
    back = pts[0][0]
    body = _slab([(SS - HS, M_TOP), (back, M_TOP)] + pts + [(back, M_END), (SS - HS, M_END)], XS - .8, XS + .8)
    sh = g.union(body, g.box(XS - HS, XS + HS, SS - HS, SS + HS - .10, -M_END, -M_TOP), g.box(XS - 2.4, XS + 2.4, SS - .5, SS + .5, -M_TOP - .5, -M_TOP))
    shaft = A.add("MG_ElevatingShaft", sh, o, parent=_sup(A), **tag)
    # 定位停止片：四個缺口，間距一個庫距
    m0 = M_PIN - 5.4
    q = [(SS - HS - .001, m0 - .7), (SS - HS - .001, m0 + 7.5 + .7), (SS - HS - .30, m0 + 7.5 + .7)]
    for i in (3, 2, 1, 0):
        c = m0 + 2.5 * i
        q += [(SS - HS - .30, c + .22), (SS - HS - .08, c + .12), (SS - HS - .08, c - .12), (SS - HS - .30, c - .22)]
    q += [(SS - HS - .30, m0 - .7)]
    A.add("MG_StopShoe", _slab(q, XS - .45, XS + .45), o, parent=shaft.name, **tag)
    # 滑柱座：兩片側板夾住滑柱，前後壓條，往前下方伸到立柱後橫梁
    s0, s1, w = SS - HS, SS + HS - .10, HS + .002
    ma, mb = M_PIN - 4.4, M_PIN + 2.0
    qf, qb = sm(s0 - .4, mb - 1.9), sm(s1 + .4, mb)
    leg = [(col, 39.4), (col, 41.9), (col + .75, 42.35), (qf[0] - .3, 42.35), qf, sm(s0 - .4, ma), sm(s1 + .4, ma),
           (ax[0] + .1, ax[1] + .78), (ax[0] + .72, ax[1] + .2), (ax[0] + .5, ax[1] - .6), qb, (qb[0] - 3.3, 40.0), (qb[0] - 4.9, 39.4)]
    br = [g.ex("x", leg, XS - w - .35, XS - w), g.ex("x", leg, XS + w, XS + w + .35)]
    flat = lambda *b: g.box(*b).xf(FR, o)
    for a, b in ((XS - w - .05, XS - .55), (XS + .55, XS + w + .05)):
        br.append(flat(a, b, s0 - .4, s0 - .002, -mb, -ma))
    br += [flat(XS - w - .05, XS + w + .05, s1 + .002 + .10 + .32, s1 + .75, -(M_PIN - 1.75), -ma)]
    for q0, q1 in ((XS - w - .05, XS - .85), (XS + .85, XS + w + .05)):
        br.append(flat(q0, q1, s1 + .002, s1 + .5, -(M_PIN - 1.75), -ma))
        br.append(flat(q0, q1, s1 + .002, s1 + .4, -mb, -(M_PIN + 1.6)))
    br += [g.box(XS - 3.0, XS + 3.0, col, col + .62, 39.4, 41.9), g.box(XS + w, X_CR - .85, qb[0] - 4.6, qb[0] - 3.5, 40.1, 41.3)]
    # 右端支板：鼓軸外側軸承與蝸桿的兩個軸承
    wc, wd = worm_center(), _d(W_TILT)
    x2 = X_CR - 1.35
    br.append(g.ex("x", g.thick([(qb[0] - 4.05, 40.7),tuple(wc[1:] - np.array([.3, 1.1])), (wc[1] - .9, wc[2] + .3), tuple(ax)], [1.1, 1.2, .9, 1.2], .4), x2, x2 + .5))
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
    brk = A.add("MG_ElevatingBracket", m, (XS, *sm(SS, M_PIN)), parent=_sup(A), mat="CastIronPaint", bevel=0)
    A.pad(_sup(A), (XS, col - .0015, 41.55), (0, 1, 0), (5.6, .7), .5, sides=(1, 0, 0))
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
    j1, j2 = CR_HUB + cd * (P.INTER_AXIS[0] - .5 - CR_HUB[1]) / cd[1], wc - wd * 2.95
    ld = (j2 - j1) / np.linalg.norm(j2 - j1)
    lo = A.add("MG_CrankShaftLower", g.cyl(j1 + ld * .46, j2 - ld * .46, .3125, 28, ch=.02), (j1 + j2) / 2, parent=_sup(A), bevel=0)
    for i, (j, u, v, ru, rv) in enumerate(((j1, -cd, ld, .3125, .3125), (j2, -ld, wd, .3125, .35))):
        A.add("MG_UniversalJoint", _joint(j, u, v, ru, rv), j, parent=lo.name, bevel=0, idx=i + 1)
    for p in [q for q in ("FR_Column", "FR_Arch", "FR_ElevSupport", "FR_DistSupport") if q in A.items]:
        A.cut(p, g.hole(j1 + ld * 1.2, j2 - ld * 1.2, .47, 28))
    # 曲柄
    cb = np.stack([np.array([1.0, 0, 0]), np.cross(cd, [1.0, 0, 0]), cd], 1)
    y0, y1 = P.FACE_Y
    hub = g.cyl(CR_HUB + cd * 2.4, CR_HUB + cd * 4.75, .60, 36, ch=.03)
    zc = CR_HUB[2] + (y0 - CR_HUB[1]) * math.tan(math.radians(CR_TILT))
    # 座板在面板架右緣（27.52）外側，往後貼到 FR_DistSupport 的加工面（Y −15.5）：
    # 螺栓 (28.02, 32.84)，定位銷 Z 33.90、31.85（主控以照片量測提供）
    ym = y0 - .0015
    plate = g.union(g.box(27.55, 28.60, ym - .50, y1 - .0015, 31.45, zc + .45), g.box(28.4, X_CR - .30, ym - .80, ym, zc - .45, zc + .45))
    bk = A.add("MG_CrankBracket", g.cut(g.union(plate, hub), g.hole(CR_HUB, CR_HUB + cd * 6, .3145, 32)), CR_HUB + cd * 3, mat="CastIronPaint", bevel=0,
               parent="FR_DistSupport" if "FR_DistSupport" in A.items else "FR_FacePlate")
    cs = A.add("MG_CrankShaft", g.cyl(CR_HUB - cd * .35, j1 - cd * .46, .3125, 28, ch=.02), CR_HUB, cb, parent=bk.name, bevel=0)
    A.turn(cs, cd)
    arm = g.union(g.extrude(g.hull_circles([(0, 0, .72), (0, -5.5, .45)], 32), 0, .45), g.cyl((0, 0, -.35), (0, 0, .80), .70, 32),
                  g.cyl((0, -5.5, -2.9), (0, -5.5, .1), .42, 24, ch=.12))
    A.add("MG_Crank", g.cut(arm, g.hole((0, 0, -1), (0, 0, 1), .3130, 32)), CR_HUB, cb, local=True, bevel=0)
    _guides(A)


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
    """庫框導軌（拱架腿內側）、承接臂、分離手柄、字模擋板。"""
    o, tag = at3(0, 0, 0), dict(R=FR, local=True, bevel=0)
    w = KEY_W + .02
    legs = ((ARCH_X_IN[0], FX[0][0], 1), (ARCH_X_IN[1], FX[1][1], -1))
    for i, (xl, xf, d) in enumerate(legs):
        a, b = sorted((xl + d * .06, xf - d * w))
        r0, r1 = sorted((xf - d * (w + .05), xf - d * .04))
        fa, fb = sorted((xl + d * .06, xl + d * 1.5))
        m = g.union(g.box(a, b, GS - .85, GS + .85, -10.2, -.6), g.box(fa, fb, GS, GUIDE_AT[0] + .8, -10.1, -GUIDE_AT[1] + 2.5), *[g.box(r0, r1, *q, -10.2, -.6) for q in ((GS - .85, GS - .304), (GS + .304, GS + .85))])
        fg = A.add("MG_FrameGuide", m, o, mat="CastIronPaint", idx=i + 1, **tag)
        c = at3(xl + d * .0585, GUIDE_AT[0], -GUIDE_AT[1])
        A.pad("FR_Arch", c, (d, 0, 0), .75, 1.0)
        # 取庫承接臂：平時收在拱架腿內側
        y = sum(arch_y(57.8)) / 2       # 腿的前後中央
        px = xl + d * .06
        p, q = sorted((px, px + d * .40))
        A.pad("FR_Arch", (px - d * .0015, y, 57.8), (d, 0, 0), .5, 1.0)
        sa = g.union(g.ex("x", g.hull_circles([(y, 57.8, .42), (y, 69.0, .28)], 24), p, q), g.cyl((q if d > 0 else p, y, 68.9), ((q if d > 0 else p) + d * .22, y, 68.9), .2, 20))
        A.add("MG_SupportArm", sa, (px, y, 57.8), bevel=0, idx=i + 1)
        if i == 0:
            # 框架分離手柄：軸在左導軌前端
            h = np.array(at3((a + b) / 2, GS - 1.35, -1.6))
            hd = g.union(g.ex("x", g.hull_circles([(*h[1:], .42), (h[1] - 3.2, h[2] + .4, .20)], 24), a + .3, a + .75),
                         g.cyl((a - .3 + .6, h[1] - 3.2, h[2] + .4), (a - 1.2, h[1] - 3.2, h[2] + .4), .3, 20, ch=.08))
            hd = g.union(hd, g.box(a + .3, a + .75, GS - 1.5, GS - .8515, -1.85, -1.35).xf(FR, o))
            A.add("MG_ElevatingHandle", hd, h, parent=fg.name, bevel=0)
    # 字模擋板：換庫時升起擋住庫口；平時降在槽底以下。兩端耳片貼在擒縱桿支架外側滑動
    x0, x1 = SUP_X[0][0] - .0015, SUP_X[1][1] + .0015
    u = np.array(at(0, 0))
    f = (np.array(F63) - u) @ np.stack([ES, EN], 1)
    gd = [g.box(x0 - .35, x1 + .35, -.028, -.008, -1.62, -.893), g.box(x0 - .35, x1 + .35, -.17, -.008, -1.95, -1.55)]
    for a, b in ((x0 - .35, x0), (x1, x1 + .35)):
        gd.append(g.box(a, b, min(-.17, f[0] - .25), max(-.008, f[0] + .25), f[1] - .5, -1.60))
    A.add("MG_MatrixGuard", g.union(*gd), o, **tag)


VERGE_T = (.085, .100, .110, .125, .150)
ESC_X = (11.62, 29.38)      # 擒縱座兩端
BAR_N = (-1.006, -1.29)


def verge_t(ch):
    """verge 厚度五級：不小於 pawl 厚加 .04。"""
    t = P.CHANNELS[ch][1] - .005 + .04
    return next((v for v in VERGE_T if v >= t - 1e-9), VERGE_T[-1])


@functools.lru_cache(None)
def esc_bar():
    a, b = ESC_X
    m = g.ex("x", [(.02, BAR_N[1]), (2.60, BAR_N[1]), (2.66, -1.20), (3.18, -1.20), (3.24, -1.36), (3.60, -1.36), (3.60, BAR_N[0]),
                   (.02, BAR_N[0])], a, b)
    return g.boolean(m, _slots(-1.5, -.9, .0015, .0025))


PB_S = (.02, .52)


@functools.lru_cache(None)
def plunger_bar():
    m = g.box(*ESC_X, *PB_S, PL_N - .19, PL_N + .13)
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
        A.add("MG_EscEndPiece", m, at3(0, 0, 0, k), parent=bar.name, **tag, bevel=0, idx=2 * k + i + 1)
    rod = A.add("MG_HingeRod", g.cyl((a - .32, 0, 0), (b + .32, 0, 0), .0715, 16), at3(0, *HINGE, k),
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
FACE_TOP = P.Z_TRF + 1.43       # 面板架右段上緣（m11_frame.face_plate 的 47.9）
SUP_X = ((11.62, 12.32), (28.62, 29.22))


def _levers(A):
    for i, (x0, x1) in enumerate(SUP_X):
        # 支架：鎖在面板架背面，往後伸到兩支支桿
        y0 = P.FACE_Y[1]
        z0 = FACE_TOP - 1.7
        s = [g.ex("x", g.fillet([(y0, z0), (y0, z0 + 1.75), (F62[0] - .3, F62[1] + .45), (F63[0] - .25, F63[1] + .34),
                                 (F63[0] + .30, F63[1] + .16), (F63[0] + .16, F63[1] - .36), (F62[0] + .55, F62[1] - .62), (F62[0], F62[1] - .75),
                                 (y0 + .5, z0)], .12), x0, x1)]
        s[0] = g.cut(s[0], g.box(x0 - .1, x1 + .1, y0 - .1, y0 + .504, FACE_TOP - .60, FACE_TOP - .03))      # 讓過面板架背面的橫肋（Z 47.35–47.85）
        if i:           # 面板架右緣在 X 27.52：右支架以腳板往左搭到面板架背面
            s[0] = g.union(s[0], g.box(_FR.FP_X[1] - .95, x0 + .02, y0, y0 + .34, F62[1] - 1.10, FACE_TOP - .62))      # 在鍵桿架上橫條之上
        A.add("MG_LeverSupport", s[0], ((x0 + x1) / 2, y0, z0 + .8), bevel=.03, idx=i + 1)
    x0, x1 = SUP_X[0][0], SUP_X[1][1]
    for part, f, r in (("MG_OperatingRod", F62, .0935), ("MG_EscapementRod", F63, .1135)):
        A.pin(part, 2 * r, (x0, *f), (x1, *f), through=["MG_LeverSupport_001", "MG_LeverSupport_002"], parent="MG_LeverSupport_001", ch=.02)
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
        A.add("MG_LeverComb", g.boolean(m, t), (20.5, *c), parent="MG_LeverSupport_001", bevel=0, idx=i + 1)
    for n, x in enumerate(xs):
        A.add("MG_OperatingLever", op_mesh(), (x, *F62), local=True, bevel=0, idx=n + 1)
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
    _declare(A)
