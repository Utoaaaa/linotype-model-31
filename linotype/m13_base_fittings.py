"""11 機架與護蓋（三）：後方操作踏板、金屬盤、油脂杯與油管、拱架左腿的插座盒。

踏板：平面尺寸依 EP31 p.3 平面圖（A），踏面高度、花紋與兩支彎曲的鑄鐵支臂依 EP31 Fig. 6 右下角（B）；支臂前腳鎖在底座上的螺栓照片看不到（C）。
油脂杯 A-572、C-555，油杯 C-556，油管 A-599、C-204：外形依 C52 pp.128–142 單件圖。
位置與方向一律讀 m10_drive.CUP_SEATS（各軸承上攻牙孔的座面），這裡不另抄數字。依據見 docs/modules/12.md。
"""
import math

import numpy as np

from . import geom as g
from . import m10_drive
from . import params as P
from .m11_base import STEP_BLOCK
from .m11_frame import C, LEG_XO

# ── 踏板 ─────────────────────────────────────────────────────────
STEP_X, STEP_Y = (-18.22, 25.55), (24.40, 29.50)    # EP31 p.3 平面圖 A
# 踏面高、前緣下折高：EP31 Fig. 6 前、後緣與下緣在支臂所在的 X 8.55 處讀得 17.8–18.2、15.9（以同一張照片的第一升降臂軸端就地校正）B（±.6）
STEP_Z, RIM = 18.00, 2.10
ARM_X = (-14.65, 8.55)              # 兩支支臂在踏板前緣處的中心：平面圖 A
ARM_W = 1.25                        # 支臂寬：平面圖寬 1.13（線內）–1.40（含線）B
ARM_TOP = 17.20                     # 支臂在踏板底下的頂面 C
# 支臂側面的外形 (Y, Z)：右支臂在 Fig. 6 下緣、上緣的讀值（±.4）B；踏板底下的一段照片看不到 C
ARM_LOW = [(20.6, 10.9), (21.17, 11.35), (22.30, 12.07), (23.24, 12.60), (24.18, 13.32), (24.92, 14.18), (25.70, 15.15), (26.90, 16.00), (28.70, 16.40)]
ARM_UP = [(18.75, 11.55), (20.10, 12.62), (21.45, 13.57), (22.25, 14.30), (23.15, 15.10), (24.00, 15.98), (24.70, 16.75), (25.60, 17.15), (28.70, ARM_TOP)]
FOOT_X = (-16.58, 8.55)             # 支臂前腳的中心：右腳與支臂同一直線；左腳讓開第一升降臂長桿的套管，坐到軸承座後面 C
BLOCK = STEP_BLOCK                  # 底座軸承座後面的凸塊 Y0, Y1, Z0, Z1
JACK_Z = 8.87                       # 頂緊螺栓的高度：Fig. 6 B
KNURL = .216                        # 踏面菱形花紋半距：平面圖畫交叉紋（A），節距由 Fig. 6 量得 .42–.45（B）
SKIRT = (.25, .09)                  # 側裙顆粒紋的半距（橫、直）：Fig. 6 一排排直向的顆粒，橫向節距約 .5、直向約 .17 B（±.1）
EDGE = .75                          # 踏面外圈平滑邊條的寬：Fig. 6 讀得 .8–1.0，按踏板全寬 5.1 的比例縮 B（±.2）


def _knurl(o, eu, ev, lu, lv, pu, pv, h=.06):
    """菱形花紋片：由 o 起沿 eu、ev 鋪滿 lu × lv，半距 pu、pv 的交錯四角錐，朝 eu×ev 凸出 h；是一個封閉實體，供聯集。"""
    o, eu, ev = (np.array(q, float) for q in (o, eu, ev))
    en, nx, ny = np.cross(eu, ev), 2 * round(lu / pu / 2), 2 * round(lv / pv / 2)
    P3 = lambda i, j, z: tuple(o + eu * lu * i / nx + ev * lv * j / ny + en * z)
    edge = lambda i, j: i in (0, nx) or j in (0, ny)
    v = [P3(i, j, h if (i + j) % 2 and not edge(i, j) else .008) for j in range(ny + 1) for i in range(nx + 1)]
    f = []
    for j in range(ny):
        for i in range(nx):
            a, b, c, d = (q * (nx + 1) + p for p, q in ((i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1)))
            f += [(a, b, c), (a, c, d)] if (i + j) % 2 == 0 else [(a, b, d), (b, c, d)]
    rim = [(i, 0) for i in range(nx)] + [(nx, j) for j in range(ny)] + [(i, ny) for i in range(nx, 0, -1)] + [(0, j) for j in range(ny, 0, -1)]
    n0, k = len(v), len(rim)
    v += [P3(i, j, -.05) for i, j in rim]
    top = [j * (nx + 1) + i for i, j in rim]
    f += [(n0 + q, n0 + (q + 1) % k, top[(q + 1) % k], top[q]) for q in range(k)] + [tuple(range(n0 + k - 1, n0 - 1, -1))]
    return g.Mesh(v, f)


def _tread():
    (x0, x1), (y0, y1) = STEP_X, STEP_Y
    zp, zb, e = STEP_Z - .06, STEP_Z - RIM, EDGE
    plate = g.ex("z", g.rrect(x0, y0, x1, y1, .62), zb, STEP_Z)
    pocket = g.ex("z", g.rrect(x0 + .30, y0 + .30, x1 - .30, y1 - .30, .34), zb - 1, zp - .27)
    panel = g.ex("z", g.rrect(x0 + e, y0 + e, x1 - e, y1 - e, .30), zp, STEP_Z + .5)                    # 踏面中間凹下 .06，外圈留一條平滑的邊條
    pads = [g.box(x - .80, x + .80, y0 + .25, y1 - .25, ARM_TOP + .002, zp - .20) for x in ARM_X]       # 坐在支臂上的條座
    m, zs, hs = .66, zb + .16, RIM - .42
    knurl = [_knurl((x0 + e + .05, y0 + e + .05, zp), (1, 0, 0), (0, 1, 0), x1 - x0 - 2 * e - .1, y1 - y0 - 2 * e - .1, KNURL, KNURL, .055),
             _knurl((x0 + m, y0, zs), (1, 0, 0), (0, 0, 1), x1 - x0 - 2 * m, hs, *SKIRT, .045),          # 前緣與兩端的側裙
             _knurl((x1, y0 + m, zs), (0, 1, 0), (0, 0, 1), y1 - y0 - 2 * m, hs, *SKIRT, .045),
             _knurl((x0, y1 - m, zs), (0, -1, 0), (0, 0, 1), y1 - y0 - 2 * m, hs, *SKIRT, .045)]
    s = g.union(g.cut(plate, pocket, panel), *pads, *knurl)
    w = ARM_W / 2 + .06
    return g.cut(s, *[g.box(x - w, x + w, y0 - .5, y0 + .5, zb - .5, ARM_TOP + .06) for x in ARM_X])           # 前緣開口讓支臂通過


def _arm(xf, xa):
    """支臂（鑄鐵）：前腳搭在底座的凸塊上，後板直立在凸塊後面，臂身往後上彎到踏板底下。xf、xa 是前腳與踏板處的中心 X。"""
    (_, yk, zk, zt), h = BLOCK, ARM_W / 2
    k = 22
    lo, up = (np.array(g.spline(c, 6)) for c in (ARM_LOW, ARM_UP))
    pick = lambda c: np.array([np.interp(np.linspace(0, 1, k), np.r_[0, np.cumsum(np.hypot(*np.diff(c, axis=0).T))] / np.hypot(*np.diff(c, axis=0).T).sum(), c[:, i]) for i in (0, 1)]).T
    rings = []
    for (ya, za), (yb, zb) in zip(pick(lo), pick(up)):
        t = np.clip(((ya + yb) / 2 - 19.8) / 3.6, 0, 1)
        x = xf + (xa - xf) * t * t * (3 - 2 * t)                # 左支臂由前腳往內偏到平面圖的位置
        rings.append([(x - h, ya, za), (x + h, ya, za), (x + h, yb, zb), (x - h, yb, zb)])
    s = [g.loft(rings), g.box(xf - h + .004, xf + h - .004, BLOCK[0] + .06, 20.2, zt - .04, 11.52),
         g.ex("x", [(19.62, 7.72), (21.0, 7.72), (21.14, 11.0), (20.9, 12.1), (19.60, 11.6)], xf - h + .008, xf + h - .008)]
    m = g.casting(*s, fillet=.34, round_=.10, voxel=.07)
    return g.cut(m, g.box(xf - 1, xf + 1, BLOCK[0] - .5, yk + .55, zk, zt + .002), g.box(xa - 1, xa + 1, STEP_Y[0] + .2, 29.5, ARM_TOP, ARM_TOP + 1))    # 前腳底面、踏板座面


def step(A):
    y0, y1 = STEP_Y
    st = A.add("FR_Step", _tread(), ((STEP_X[0] + STEP_X[1]) / 2, (y0 + y1) / 2, STEP_Z), bevel=0)
    by0, by1, bz0, bz1 = BLOCK
    h = ARM_W / 2
    for xa, xf in zip(ARM_X, FOOT_X):
        arm = A.add("FR_StepArm", _arm(xf, xa), (xa, y0, ARM_TOP), parent=st, bevel=0)
        # 底座的凸塊：接在第一升降臂軸的軸承座後面；右邊的由軸承座內側往左伸出來
        A.fuse("FR_Base", g.box(xf - h - .02, xf + h + .02, by0, by1, bz0, bz1), *([g.box(xf, 10.6, by0 - .2, by1 - .03, bz0 + .03, bz1 - .03)] if xf > 0 else []))
        A.screw("FR_StepBolt", .375, 1.25, (xf, 17.96, 11.40), (0, 0, -1), "hex", through=[arm], into="FR_Base", parent=arm, hh=.25, hd=.56, spot=.6)
        # 頂緊螺栓：旋在後板上，尖端頂住凸塊的後面，把踏板的重量頂回底座；外側一個鎖緊螺帽
        jack = A.screw("FR_StepJack", .625, 3.44, (xf, by1 + .002 + 3.44, JACK_Z), (0, -1, 0), "hex", into=arm, parent=arm, hh=.42, hd=.9375)
        A.add("FR_StepJackNut", g.nut_ring((xf, 21.06, JACK_Z), (0, 1, 0), .3135, .36, .46875), (xf, 21.06, JACK_Z), parent=jack, bevel=0,
              minus=[g.hole((xf, 20.9, JACK_Z), (xf, 21.6, JACK_Z), .3135, 24)])
        A.cut(arm, g.cyl((xf, 21.055, JACK_Z), (xf, 21.6, JACK_Z), .62, 40))
        for y in (y0 + 1.9, y1 - 1.1):
            A.screw("FR_StepBolt", .375, 1.25, (xa, y, ARM_TOP - .72), (0, 0, 1), "hex", through=[arm], into=st, parent=st, hh=.25, hd=.56, spot=1.2)
    A.unit("操作踏板", [st.name], [(0, 0, .15), (0, 1, 0)])      # 前腳的螺栓旋出後，連支臂略抬起往後拿開（EP5 步驟 40）


# ── 金屬盤 ───────────────────────────────────────────────────────
# EP31 步驟「Apply Metal Pan to left-hand side of Base」：貼在底座左大梁外側的開口長方盤。
# 左、前、後、上、下緣由 Fig. 5 與 LINE49 兩張照片交會（兩張差 .3 吋以內，B）；板厚、圓角與鎖法照片看不到（C，S059）。
PAN_X, PAN_Y, PAN_Z = (-20.24, -15.412), (-10.66, -.80), (13.65, 16.35)
PAN_T, PAN_R = .075, .30


def pan(A):
    (x0, x1), (y0, y1), (z0, z1), t = PAN_X, PAN_Y, PAN_Z, PAN_T

    def shell(e, zb, zt):
        """四角與底邊都有圓角的盤形：e 是往內縮的量。"""
        r = PAN_R - e
        rows = [(e + r * (1 - math.sin(a)), zb + r * (1 - math.cos(a))) for a in np.linspace(0, math.pi / 2, 7)] + [(e, zt)]
        corner = [(x1, y1, 1, 1), (x0, y1, -1, 1), (x0, y0, -1, -1), (x1, y0, 1, -1)]
        ring = lambda d, z: [(x - sx * (PAN_R + .02) + (PAN_R + .02 - d) * math.cos(b), y - sy * (PAN_R + .02) + (PAN_R + .02 - d) * math.sin(b), z)
                             for i, (x, y, sx, sy) in enumerate(corner) for b in np.linspace(i * math.pi / 2, (i + 1) * math.pi / 2, 8)]
        return g.loft([ring(d, z) for d, z in rows])

    p = A.add("FR_MetalPan", g.cut(shell(0, z0, z1), shell(t, z0 + t, z1 + .5)), ((x0 + x1) / 2, (y0 + y1) / 2, z0), parent="FR_Base", bevel=0)
    for y in (-8.6, -3.2):                                      # 兩支圓頭螺絲由盤內穿過右壁，鎖進大梁左面
        A.screw("FR_MetalPanScrew", .25, .625, (x1 - t, y, 16.02), (1, 0, 0), "round", through=[p], into="FR_Base", parent=p)
    A.unit("金屬盤", [p.name], [(-1, 0, 0)])                     # 鬆開兩支螺絲，連螺絲往左拿開


# ── 油脂杯、油管 ─────────────────────────────────────────────────
R_TH = .2025                       # 1/8 管牙外徑 .405：C52 p.131 印「1/8" pipe」 A
H_CUP = 1.31                        # 杯座面到蓋頂：C52 p.128 圖，以螺紋外徑換算 B


def cup_mesh(rt=R_TH, lt=.40):
    """油脂杯：原點在六角頸的座面，+Z 朝杯蓋。杯蓋旋緊時把油脂壓進軸承；外形含滾花蓋、圓筒、錐底、六角頸、管牙。"""
    ax = (0, 0, 1)
    body = g.turned((0, 0, -lt), ax, [(0, rt - .035), (.035, rt), (lt + .02, rt)], 24)
    neck = g.ex("z", g.circle(0, 0, .5 / math.sqrt(3) + max(0, rt - R_TH), 6), 0, .30, ch=.02)
    drum = g.turned((0, 0, 0), ax, [(.27, .20), (.29, .24), (.34, .33), (.43, .47), (.52, .55), (1.15, .55)], 56)
    n = 80
    lid = [((.612 if i % 2 else .598) * math.cos(math.tau * i / n / 2), (.612 if i % 2 else .598) * math.sin(math.tau * i / n / 2)) for i in range(2 * n)]
    return g.union(body, neck, drum, g.ex("z", lid, 1.13, H_CUP, ch=.02))


def oiler_mesh():
    """惰輪軸樁的小油杯 C-556：管牙、圓身、滾花旋蓋；側面的油孔由旋蓋轉開。"""
    ax = (0, 0, 1)
    body = g.turned((0, 0, -.25), ax, [(0, .115), (.02, .135), (.27, .135)], 24)
    barrel = g.turned((0, 0, 0), ax, [(0, .17), (.02, .18), (.32, .18)], 32)
    n = 36
    cap = [((.21 if i % 2 else .20) * math.cos(math.pi * i / n), (.21 if i % 2 else .20) * math.sin(math.pi * i / n)) for i in range(2 * n)]
    return g.cut(g.union(body, barrel, g.ex("z", cap, .30, .56, ch=.02)), g.hole((0, 0, .15), (.4, 0, .15), .045, 12), g.hole((0, 0, -.4), (0, 0, .20), .045, 12))


R_TUBE, L_TUBE = .24, 3.80          # A-599：外徑約 .47、露出長度：C52 p.130 圖 B
BENT = dict(up=4.0, r=2.3, a=33.0, end=.5)          # C-204：直段、彎弧、彎角、上端直段：C52 p.142 圖 B


def _thread_tube(path, end, d1):
    """油管：下端管牙、上端內牙，中間貫通。path 為中心線（局部，由座面起），end 為上端點，d1 為上端方向。

    管牙靠錐度鎖緊，管身端面不貼座面，留 .03 的縫。
    """
    body = g.sweep([np.array((0, 0, .03)), *path[1:]], g.circle(0, 0, R_TUBE, 28))
    low = g.turned((0, 0, -.42), (0, 0, 1), [(0, R_TH - .035), (.035, R_TH), (.52, R_TH)], 24)
    bore = g.sweep([np.array((0, 0, -.5)), *path[1:]], g.circle(0, 0, .075, 14))
    end, d1 = np.asarray(end, float), np.asarray(d1, float)
    return g.cut(g.union(body, low), bore, g.hole(end - d1 * .44, end + d1 * .1, R_TH + .002, 24))


def cups(A):
    """C52 p.131、135、143 與潤滑手冊列出的位置：驅動軸兩軸承經直管、主凸輪軸右軸承經彎管，其餘直接鎖在軸承上。"""
    seats = getattr(m10_drive, "CUP_SEATS", None)
    if seats is None:
        print("[m13] m10_drive 還沒有 CUP_SEATS，油脂杯先不建立")
        return
    cup = cup_mesh()
    for key, (part, p, n) in seats.items():
        p, n = np.asarray(p, float), np.asarray(n, float) / np.linalg.norm(n)
        host = A.find(part)
        if key == "idler":
            it = A.add("FR_OilCup", oiler_mesh(), p, g.basis(n), parent=host, local=True, bevel=0)
        elif key == "pulley":
            it = A.add("FR_GreaseCupPulley", cup_mesh(.25), p, g.basis(n), parent=host, local=True, bevel=0)
        else:
            if key.startswith("drive_"):
                end = np.array((0, 0, L_TUBE))
                tb = A.add("FR_OilTube", _thread_tube([np.zeros(3), end], end, (0, 0, 1)), p, g.basis(n), parent=host, local=True, bevel=0)
                A.out(tb, n, 1)
                p, host = p + n * L_TUBE, tb
            elif key == "cam_r":
                a, r = math.radians(BENT["a"]), BENT["r"]                  # 座面朝正上方，局部軸＝世界軸；彎向後方（+Y），由踏板搆得到 C
                d1 = np.array((0, math.sin(a), math.cos(a)))
                arc = [np.array((0, r - r * math.cos(t), BENT["up"] + r * math.sin(t))) for t in np.linspace(0, a, 10)]
                end = arc[-1] + d1 * BENT["end"]
                tb = A.add("FR_OilTubeBent", _thread_tube([np.zeros(3), *arc, end], end, d1), p, parent=host, local=True, bevel=0)
                A.out(tb, n, 1)
                p, n, host = p + end, d1, tb
            it = A.add("FR_GreaseCup", cup, p, g.basis(n), parent=host, local=True, bevel=0)
        A.out(it, n, 0)


# ── 左腿的插座盒與蛇皮管 ─────────────────────────────────────────
# EP31 Fig. 10：圓盒鎖在拱架左腿外側，蛇皮管由盒的前側出來、貼著腿往下彎。插座面中心距 1.5、蓋板螺絲距 3.5、盒徑 4 吋
# 都是美規標準件，和同圖的像素比例互相吻合（B）；位置以立柱頂的肋為高度基準，±.3 吋（B）。
# 盒深由側壁露出的寬度推得 .5–.6；蛇皮管往下走到哪裡照片看不到，接到立柱頂板（C，S054）
OUT_C = (1.75, 50.22)               # 盒中心（Y, Z）：蓋板四個邊緣的讀值平均
OUT_R, OUT_H, OUT_W = 2.0, .58, .06                 # 盒外半徑、深、壁厚
OUT_FACE = dict(y=.75, r=.67, w=.5625)              # 兩個插座面：離中心、圓半徑、削平後的半寬
OUT_PIPE = dict(r=.27, x=.33, y=-2.72, bend=1.45)   # 蛇皮管外半徑、中心離腿面、直段的 Y、彎弧半徑


def _face(y, z, e=0.0):
    """插座面的外形：圓，前後兩側削平。"""
    r, w = OUT_FACE["r"] + e, OUT_FACE["w"] + e
    a = math.acos(w / r)
    return [(y + r * math.cos(t), z + r * math.sin(t)) for t in (*np.linspace(a, math.pi - a, 15), *np.linspace(math.pi + a, 2 * math.pi - a, 15))]


def _bx_pipe(path, r, pitch=.17, k=6, n=24):
    """蛇皮管：外面是一圈圈的淺溝，內面光滑，兩端封成環。path 為中心線折點（已含彎弧）。"""
    P = np.asarray(path, float)
    s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]
    m = int(round(s[-1] / pitch)) * k
    T = np.gradient(P, s, axis=0)
    ref, v = np.array((1.0, 0, 0)), []                      # 管子在 X 為定值的平面裡彎，第一軸固定朝 +X
    ang = 2 * math.pi * np.arange(n) / n

    def rim(u, rr):
        p, t = (np.array([np.interp(u, s, a[:, i]) for i in range(3)]) for a in (P, T))
        t /= np.linalg.norm(t)
        b = np.cross(t, ref)
        return p + (ref * np.cos(ang)[:, None] + b * np.sin(ang)[:, None]) * rr
    for i in range(m + 1):
        v.append(rim(s[-1] * i / m, r - .035 * (.5 - .5 * math.cos(2 * math.pi * i / k))))
    ki = max(2, int(s[-1] / .3))
    for i in range(ki + 1):
        v.append(rim(s[-1] * i / ki, r - .075))
    q, o, f = (lambda i, j: i * n + j % n), m + 1, []
    for j in range(n):
        f += [(q(i, j), q(i, j + 1), q(i + 1, j + 1), q(i + 1, j)) for i in range(m)]
        f += [(q(o + i, j), q(o + i + 1, j), q(o + i + 1, j + 1), q(o + i, j + 1)) for i in range(ki)]
        f += [(q(0, j + 1), q(0, j), q(o, j), q(o, j + 1)), (q(m, j), q(m, j + 1), q(o + ki, j + 1), q(o + ki, j))]
    a = g.Mesh(np.vstack(v), f)
    return a if g.signed_volume(a) > 0 else a.flip()


def outlet(A):
    xo = LEG_XO[0]
    (cy, cz), R, H, w = OUT_C, OUT_R, OUT_H, OUT_W
    at = lambda x, y=0.0, z=0.0: (xo - x, cy + y, cz + z)                # x 由腿面往外量
    X, X_, Y_, U = (1, 0, 0), (-1, 0, 0), (0, -1, 0), (0, 0, 1)
    A.cut("FR_Arch", g.box(xo - .4, xo, cy - R - .1, cy + R, cz - R, cz + R))             # 盒背後的腿面保持平整
    shell = g.cut(g.cyl(at(.006), at(H), R, 80, ch=.03), g.cyl(at(w), at(H + 1), R - w, 80))
    ears = [(1.16, 1.31), (-1.16, -1.31)]                                # 蓋板螺絲的柱（Fig. 10 的兩支）
    box = A.add("FR_OutletBox", g.union(shell, *[g.cyl(at(w - .02, *q), at(H - .004, *q), .22, 20) for q in ears]), at(0), parent="FR_Arch", bevel=0)
    for z in (-1.25, 1.25):                                              # 盒底鎖在腿上：盒內，照片看不到 C
        A.screw("FR_OutletScrew", .19, .5, at(w, 0, z), X, "round", through=[box], into="FR_Arch", parent=box)
    disc = g.union(g.cyl(at(H + .004), at(H + .064), 1.995, 88, ch=.015), *[g.cyl(at(H + .05, *q), at(H + .095, *q), .32, 28, ch=.012) for q in ears])
    f = OUT_FACE
    cov = A.add("FR_OutletCover", disc, at(H + .03), parent=box, bevel=0)
    A.cut(cov, *[g.ex("x", _face(cy + s * f["y"], cz, .015), xo - H - .2, xo - H + .1) for s in (-1, 1)])
    for q in ears:
        A.screw("FR_OutletScrew", .138, .5, at(H + .095, *q), X, "round", through=[cov], into=box, parent=cov)
    # 雙孔插座：電木座，兩個插座面由蓋板的孔露出來；整個插座轉了 90°，每面兩個 T 形插片槽
    body = [g.box(xo - H + .01, xo - .13, cy - 1.36, cy + 1.36, cz - .60, cz + .60, ch=.02)]
    body += [g.ex("x", _face(cy + s * f["y"], cz), xo - H - .095, xo - H + .05) for s in (-1, 1)]
    a, b = xo - H - .2, xo - H + .30
    slot = []
    for s in (-1, 1):
        for u in (-1, 1):
            y, z = cy + s * f["y"], cz + u * .25
            slot += [g.box(a, b, y - .15, y + .15, z - .037, z + .037), g.box(a, b, y - .037, y + .037, *sorted((z, z + u * .26)))]
    rc = A.add("FR_OutletReceptacle", g.cut(g.union(*body), *slot), at(H * .5), parent=cov, bevel=0)
    A.screw("FR_OutletScrew", .138, .36, at(H + .064), X, "round", through=[cov], into=rc, parent=cov)
    # 接頭：管牙旋進盒壁或立柱頂板；外側是開縫的夾環，耳上一支螺絲把蛇皮管夾緊
    p = OUT_PIPE
    r, xm = p["r"], p["x"]

    def fitting(p0, n, up, host):
        """p0：座面中心，n：往蛇皮管的方向，up：夾環螺絲耳的方向。"""
        n, up, P0 = np.asarray(n, float), np.asarray(up, float), np.asarray(p0, float)
        e = np.cross(up, n)
        B = np.stack([e, up, n], 1)
        q = lambda a, b=0.0, c=0.0: tuple(P0 + n * a + up * b + e * c)
        ear = g.ex("x", g.rrect(.22, .24, .78, .56, .12), -.13, .13).xf(B, P0)
        it = A.add("FR_OutletConnector", g.union(g.turned(q(-.24), tuple(n), [(0, .19), (.03, .22), (.25, .22)], 32), g.cyl(q(0), q(.20), .29, 32, ch=.02),
                                                 g.cyl(q(.19), q(.78), .315, 32, ch=.02), ear), tuple(P0), parent=host, bevel=0)
        A.cut(it, g.hole(q(.05), q(1), r + .004, 32), g.hole(q(-1), q(.1), .15, 24), g.box(-.025, .025, .1, 1, .235, 1).xf(B, P0))
        A.screw("FR_OutletClampScrew", .164, .24, q(.40, .56, .13), tuple(-e), "round", into=it, parent=it)
        A.cut(host, g.hole(q(-1.2), q(.05), .224, 32))
    pa, pb = (xo - xm, cy - R - .002, cz - .15), (xo - xm, p["y"], C["z1"] + .002)
    fitting(pa, Y_, U, box)
    A.pad("FR_Column", pb, U, .42, .4)
    fitting(pb, U, Y_, "FR_Column")
    k, zp = p["bend"], pa[2]
    arc = [(pa[0], p["y"] + k - k * math.sin(t), zp - k + k * math.cos(t)) for t in np.linspace(0, math.pi / 2, 14)]
    A.add("FR_OutletConduit", _bx_pipe([(pa[0], pa[1] - .08, zp), (pa[0], (pa[1] + arc[0][1]) / 2, zp), *arc, (pa[0], p["y"], zp - k - 1.4), (pa[0], p["y"], zp - k - 2.8), (pa[0], p["y"], pb[2] + .08)], r),
          (pa[0], p["y"], zp - k), parent=box, bevel=0)
    A.out(cov, X_)
    A.unit("插座盒與蛇皮管", [box.name], [(0, 0, 1.0), (-1, 0, 0)])        # 鬆開盒底兩支螺絲與下接頭的夾環，整組先往上提出下接頭、再往左拿開


def build(A):
    step(A)
    pan(A)
    cups(A)
    outlet(A)
