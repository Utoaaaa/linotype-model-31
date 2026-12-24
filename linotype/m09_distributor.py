"""09 分類機構：分類器梁與七層齒軌、三支分類螺桿、齒輪與離合器、分類箱與抬升、推桿、槽道入口。

字模的動作（path.dist_pose）先定案，這裡的每個推面、軌面、齒肋都照同一組參數放：
- 齒肋由 matrix.rail_spans() 產生：齒被軌肋托住時字模才掛得住，肋切斷處字模才落得下去。
- 三支螺桿的牙推面在耳的接觸區與字模耳左面相距 CLR；螺桿由 drive 驅動，相位見 _screw_mesh()。
決定與尺寸依據見 docs/modules/09.md。

座標：分類器整組是剛性的一群，本檔的數字都寫在「設計座標」——基準點為分類箱軌肩、字模中心面、掛在梁上的字模底，
設計值 (8.10, 12.60, 71.70)。_Local 把它們平移到 params.py 目前的 (X_SHOULDER, Y_DIST, Z_DIST)，因此中央座標整群移動時
這裡不必改。params／path／kin 給的世界座標要先減掉 S（函式 dx、dyz）；跨到別群的零件（掛臂、長桿、皮帶）用 A.raw 與對方的常數。
"""
import math
from functools import lru_cache

import numpy as np

from . import demo, geom as g, kin as K, m06_casting as CA, m10_drive as DR, m11_frame as FR, matrix as M, params as P, path as W
from .m02_magazine import GSH

XS, Y0, ZH = 8.10, 12.60, 71.70                 # 設計座標的基準點：軌肩、字模中心面、掛在梁上的字模底
S = np.array([P.X_SHOULDER - XS, P.Y_DIST - Y0, P.Z_DIST - ZH])


def dx(x):
    """世界 X → 設計座標。"""
    return x - S[0]


def dyz(p):
    """世界 (Y, Z) → 設計座標。"""
    return (p[0] - S[1], p[1] - S[2])


class _Local:
    """Asm 的薄殼：座標參數一律由設計座標平移到世界座標，其餘方法照舊。raw 為原本的 Asm（世界座標）。"""

    def __init__(self, A):
        self.raw = A

    def __getattr__(self, k):
        return getattr(self.raw, k)

    @staticmethod
    def _m(q):
        return [_Local._m(i) for i in q] if isinstance(q, (list, tuple)) else q.move(S)

    def add(self, part, mesh, at=(0, 0, 0), R=None, parent="", local=False, minus=(), **kw):
        return self.raw.add(part, mesh if local else self._m(mesh), np.asarray(at, float) + S, R, parent, local=local,
                            minus=self._m(list(minus)), **kw)

    def cut(self, item, *q):
        self.raw.cut(item, *self._m(q))

    def fuse(self, item, *q):
        self.raw.fuse(item, *self._m(q))

    def screw(self, part, d, L, p, n, *a, **kw):
        return self.raw.screw(part, d, L, np.asarray(p, float) + S, n, *a, **kw)

    def pin(self, part, d, p0, p1, *a, **kw):
        return self.raw.pin(part, d, np.asarray(p0, float) + S, np.asarray(p1, float) + S, *a, **kw)

    def spring(self, part, a, pa, b, pb, *q, **kw):
        return self.raw.spring(part, a, np.asarray(pa, float) + S, b, np.asarray(pb, float) + S, *q, **kw)

    def oil(self, item, p, n, **kw):
        self.raw.oil(item, np.asarray(p, float) + S, n, **kw)

    def joint(self, a, b, p, name=""):
        self.raw.joint(a, b, np.asarray(p, float) + S, name)


ZB = ZH - (P.Z_DIST - P.Z_BOX)                  # 分類箱內的字模底
YF, YR = Y0 - P.SCREW_DY, Y0 + P.SCREW_DY       # 前、後螺桿軸 Y
UP, LO, BK = (YF, P.SCREW_UP_Z - S[2]), (YF, P.SCREW_LO_Z - S[2]), (YR, P.SCREW_UP_Z - S[2])
CK = dyz(P.DIST_KNOB[1:])                       # 離合器軸 (Y, Z)
W_SCREW = 6.0 * P.RPM["dist_clutch"]            # 1440 度／秒

# ── X 向配置 ─────────────────────────────────────────────────────
X_BRL = (6.90, 7.45)            # 左軸承座
X_THR = (7.55, 32.30)           # 螺紋
X_BRR = (32.38, 32.88)          # 右軸承座
X_BIG = (32.94, 33.30)          # 大齒輪 G-50（前上、後）
X_GUP = (33.36, 33.64)          # 前上小齒輪 G-48
X_GLO = (33.70, 33.98)          # 前下齒輪 G-1524
X_GCL = (33.36, 33.98)          # 離合器軸齒輪 G-36（長，同時咬上下兩個）
X_ASP = 34.10                   # 小拉簧 31 所在平面
X_RING = (34.25, 34.43)         # 螺旋自動停止環；螺桿端再出頭 .02，與皮帶輪左面（XB + X_PUL[0]）留 .10
X_CBL = (34.04, 34.36)          # 離合器軸的左軸承
X_CBR = (37.35, 38.41)          # 離合器軸座
X_KNOB = (39.11, 39.86)         # 滾花輪
X_BEAM_R = 38.46                # 梁右端
X_BAR = (dx(W.BAR_X0), 32.20)   # 分類器梁齒軌
Z_BEAM = 74.70                  # 梁底面（齒軌嵌在梁底的槽內）
Z_SLOT = 75.55                  # 槽頂
BEAM_Y = (11.75, 13.45)         # 梁下翼
RJ, RJR = 0.25, 0.22            # 軸頸半徑：軸承處、齒輪處
CLR = 0.003                     # 牙推面與字模耳的間隙
T_BIG, T_SMALL = 26, 20         # 齒數 C（C51 p.308–311 照片約 24–28；中心距 1.58、1.0685 定徑節）


# 梁腹板的四個長圓孔 X 與上下緣 Z（設計座標，跟著分類器走）。博物館三張照片交會：腹板在世界 Y ≈ 6.4–6.8，孔下緣世界 Z 75.50、高約 .8；
# 同一組相機解出的上螺桿軸與常數差 Y ≤ .5、Z ≤ .1。B
SLOTS, SLOT_Z = ((10.25, 14.26), (15.52, 19.80), (20.98, 25.30), (26.42, 30.40)), (ZH + 4.80, ZH + 5.60)


def _yz(poly, x0, x1, **kw):
    return g.ex("x", poly, x0, x1, **kw)


def _bearing_x(A, x0, x1, p, parent, yo):
    """沿 X 的銅套：內徑＝軸頸 + .002。油孔由托架在 Y＝yo 的外面鑽到軸頸（潤滑手冊 132、137：每支螺桿兩端各一個）。"""
    it = A.add("DI_ScrewBearing", g.cyl((x0, *p), (x1, *p), .345, 40, ch=.015, bore=RJ + .002), ((x0 + x1) / 2, *p), parent=parent,
               bevel=0, bearing=1)
    A.cut(parent, g.hole((x0 - .5, *p), (x1 + .5, *p), .346, 40))
    xm = (x0 + x1) / 2
    A.oil(parent, (xm, yo, p[1]), (0, math.copysign(1, yo - p[0]), 0), depth=.30)
    A.cut(it, g.hole((xm, yo, p[1]), (xm, p[0], p[1]), .0625, 16))
    return it


# ── 梁、軸承座、齒軌 ─────────────────────────────────────────────
def _beam(A):
    """有肋的鑄鐵梁：下塊（嵌齒軌）、長孔下方的大圓緣、上圓緣、開四個長圓孔的腹板；兩個凸台往前頂到拱架上梁背面。

    正面沒有螺絲頭（實機三張照片、C51-2 p.304）。由上往下：長孔、平的腹板、往前凸的圓緣（設計 Z 75.05–76.05）、退後一點的下塊；
    圓緣與下塊的高度由正面、左側、右側照的稜線解出（±.1）B。背面在齒軌螺絲處往下、往後長出兩個凸耳（C51-2 p.305）。"""
    xr = X_BEAM_R
    ya = P.ARCH_BACK - S[1]
    z0, z1 = SLOT_Z
    web = [(3.95, 75.3), (xr, 75.3), (xr, 76.35), (37.2, 76.75), (34.8, 77.75), (33.6, 78.10), (7.7, 78.10), (4.7, 77.65), (3.95, 77.0)]
    s = [g.box(3.95, 34.55, *BEAM_Y, Z_BEAM - .05, 75.74), g.box(34.4, xr, *BEAM_Y, 75.02, 75.75),
         g.ex("y", web, 12.36, 12.90),
         _yz(g.rrect(11.55, 75.05, 13.55, 76.05, .48), 8.3, 31.5), _yz(g.rrect(11.72, z1 + .02, 13.48, 78.15, .40), 7.9, 33.4)]
    bx, bz = (dx(x) for x in FR.BEAM_BOLT_X), FR.BEAM_BOLT_Z - S[2]
    s += [g.cyl((x, ya, bz), (x, 12.6, bz), .64, 40) for x in bx]
    s.append(g.box(X_CBR[0] - .10, xr, BEAM_Y[0] - .05, 13.30, 75.02, 76.30))      # 離合器軸座 G-2260 的安裝凸台
    # 齒軌螺絲的凸耳：兩翼貼著齒軌背面，中間的圓柱往後伸到螺絲頭的座面
    yb, zb = Y0 + .182, BAR_BOLT_Z
    for x in BAR_BOLT_X:
        s += [g.ex("y", [(x - 1.35, 74.95), (x - 1.25, 74.62), (x - .50, zb - .36), (x + .50, zb - .36), (x + 1.25, 74.62), (x + 1.35, 74.95)], yb - .04, 13.40),
              g.ex("y", g.hull_circles([(x, zb, .44), (x, zb + .75, .40)]), yb - .04, BAR_BOLT_Y + .05)]
    # 後螺桿翻轉軸的鉸座（G-7、G-201）貼在腹板背面，螺栓 A-13 由前面鎖入
    for a, b in X_HINGE:
        xm = (a + b) / 2
        s += [g.box(a - .06, b + .06, 12.6, HINGE_Y + .06, 75.95, 77.42), g.cyl((xm, HINGE_YF - .05, HINGE_BOLT_Z), (xm, 12.6, HINGE_BOLT_Z), .56, 36)]
    holes = [g.ex("y", g.hull_circles([(a + (z1 - z0) / 2, (z0 + z1) / 2, (z1 - z0) / 2), (b - (z1 - z0) / 2, (z0 + z1) / 2, (z1 - z0) / 2)]), 12.30, 12.96)
             for a, b in SLOTS]
    it = A.add("DI_Beam", s, at=(20.0, Y0, Z_BEAM), minus=holes, cast=dict(fillet=.16, round_=.06, voxel=.10, fine=True))
    lug = [(x - 1.40, x + 1.40) for x in BAR_BOLT_X]    # 凸耳的 X 範圍：梁底面不可銑到它
    gaps = [(3, lug[0][0]), (lug[0][1], lug[1][0]), (lug[1][1], 34.50)]
    A.cut(it, *[g.box(a, b, 10, 15, 74.2, Z_BEAM) for a, b in gaps], *[g.box(a - .01, b + .01, 10, yb - .001, 73.2, Z_BEAM) for a, b in lug],
          g.box(34.45, 41, 10, 15, 74.2, 75.00), g.box(3, 8.28, 10.7, BEAM_Y[0], 74.4, 75.72), g.box(8.2, 34.6, 10.7, BEAM_Y[0], 74.4, 75.03),
          g.box(31.52, X_CBR[0] - .3, 10.7, BEAM_Y[0], 74.4, 75.72), g.box(X_CBR[0] - .3, 40, 10.7, BEAM_Y[0], 74.4, 77),
          g.box(3, 40.5, Y0 - .182, yb, 74.2, Z_SLOT), g.box(3, 3.95, 10, 15, 74, 78), g.box(3, 40, ya - .5, ya, 75, 79))
    A.cut(it, *[g.cyl((x, BAR_BOLT_Y, zb), (x, BAR_BOLT_Y + .6, zb), .60, 40) for x in BAR_BOLT_X])
    for a, b in X_HINGE:
        A.cut(it, g.box(a - .3, b + .3, HINGE_Y, HINGE_Y + .8, 75.80, 77.6), g.cyl(((a + b) / 2, HINGE_YF - .8, HINGE_BOLT_Z), ((a + b) / 2, HINGE_YF, HINGE_BOLT_Z), .60, 40))
    for x in FR.BEAM_BOLT_X:                            # EP5 步驟 40：兩支 5/8 × 2 1/16 六角螺栓；由拱架前面的凸台鎖進梁
        A.raw.screw("DI_Screw", .625, 2.0625, (x, FR.BEAM_BOSS_Y, FR.BEAM_BOLT_Z), (0, 1, 0), "hex", through=["FR_Arch"], into=it, parent=it)
    return it


# 齒軌 G-204 的兩支螺絲 G-1584（3/8-16 × 2 1/4，墊圈 D-107）由後面鎖入，前端露出來鎖護罩托架 G-890 與螺帽 C-93（C51-2 p.304–309、314–315）。
# X、Z：Fig. 11 的螺絲頭讀得 X 30.0–30.5／10.0–10.7、Z 73.3–74.1（世界），右側照的螺帽 X 11.6、Z 72.8，p.305 依後螺桿外徑換算 Z 72.9 → 取世界 Z 73.10 B
BAR_BOLT_X, BAR_BOLT_Z = (10.90, 30.10), 74.10
BAR_BOLT_Y = Y0 + .182 + 1.323                  # 墊圈座面（由前端的螺帽往回推：托架 .25、螺帽 .125、露出 .065）
BAR_LAP = .60                                   # 三段齒軌接頭的搭接長度


def _bars(A):
    """七層分類軌，三段。截面、齒肋位置都由 matrix.py 產生。

    目錄的 G-204 是一整條，只用兩支螺絲鎖在梁上；這裡的三段以搭接頭相連，螺絲 F-496、定位銷 F-463（p.309 都列為齒軌接段用）。"""
    spans = {k: [(dx(a), dx(b)) for a, b in v] for k, v in M.rail_spans(*(x + S[0] for x in X_BAR)).items()}
    cuts = [X_BAR[0], dx(M.drop_x(29)) + .06, dx(M.drop_x(60)) + .06, X_BAR[1]]
    core = [(y + Y0, z + ZH) for y, z in M.rail_core(top=Z_SLOT - .003 - ZH, web=.180)]
    for i in range(3):
        a, b = cuts[i] + (.001 if i else 0), cuts[i + 1] - (.001 if i < 2 else 0)
        m = _yz(core, a, b)
        ribs = []
        for k, ss in spans.items():
            for q, r in ss:
                q, r = max(q, a), min(r, b)
                if r - q > 1e-4:
                    for sd in (1, -1):
                        ribs.append(_yz([(y + Y0, z + ZH) for y, z in M.rail_rib(k, sd)], q, r))
        m = g.union(m, *ribs)
        zt, zl = Z_SLOT - .003, 73.60                   # 搭接頭只在齒上方的平板部分：這一段的後半伸到下一段的背後
        if i:
            m = g.cut(m, g.box(a - .1, a + BAR_LAP + .001, Y0 - .001, Y0 + .3, zl - .002, zt + .1))
        if i < 2:
            m = g.union(m, g.box(b - .2, b + BAR_LAP, Y0 + .001, Y0 + .1795, zl, zt - .001))
        it = A.add("DI_Bar", m, ((a + b) / 2, Y0, ZH + P.MAT_H), bevel=0)
        if i:
            x, pv = a + BAR_LAP / 2, f"DI_Bar_{i:03d}"
            A.screw("DI_BarSpliceScrew", .25, .3125, (x, Y0 + .1795, 74.25), (0, -1, 0), "fil", through=[pv], into=it, parent=pv, hd=.38, hh=.12)
            _bar_dowel(A, x, 74.92, (pv, it), .30)
    for x, bar in zip(BAR_BOLT_X, ("DI_Bar_001", "DI_Bar_003")):
        DR.washer(A, "DI_BarWasher", (x, BAR_BOLT_Y + .0005, BAR_BOLT_Z), (0, 1, 0), 3 / 8, 13 / 64, .1245, "DI_Beam")
        A.screw("DI_BarScrew", .375, 2.25, (x, BAR_BOLT_Y + .1255, BAR_BOLT_Z), (0, -1, 0), "hex", through=["DI_Beam", bar], parent="DI_Beam")
        _bar_dowel(A, x + .75, 74.62, (bar,))


def _bar_dowel(A, x, z, bars, out=.42):
    """齒軌定位銷 F-463（3/16 × 5/8）：由梁背面打進齒軌，外端（離齒軌背面 out）沉在梁裡，孔開通到背面。"""
    y = Y0 + .18 + out
    A.pin("DI_BarDowel", .1875, (x, y, z), (x, y - .625, z), through=("DI_Beam", *bars), parent="DI_Beam", fit=.001)
    A.cut("DI_Beam", g.hole((x, y - .02, z), (x, 14.6, z), .0975, 24))


# ── 後螺桿的翻轉架（C51-2 p.304–309；Fig. 11 梁後面的長圓管就是軸 G-14） ─────
BACK_SH = (14.05, 76.35)                        # 翻轉軸 (Y, Z)：Fig. 11 讀得世界 Z 75.3–75.4；到後螺桿 3.42（p.308 圖版約 3.45）B
X_HINGE = ((4.95, 5.90), (33.85, 34.80))        # 鉸座 G-7（左）、G-201（右）的 X：左邊的 A-13 由右側、正面照交會在 X 5.4、Z 75.8 B；右邊被腿擋住，依 p.304 比例 C
HINGE_Y, HINGE_YF, HINGE_BOLT_Z = 12.82, 12.24, 76.97       # 梁上鉸座面、前面螺栓座面的 Y，螺栓高
BACK_HUB = ((6.35, 7.55), (31.75, 32.90))       # 兩臂的筒
BACK_STRUT = ((6.60, 7.445), (32.385, 32.87))     # 兩臂往下伸的部分：右臂夾在螺紋右端與大齒輪之間


def _back(A):
    """後螺桿架在兩臂 G-13（左）、G-15（右）的下端，臂以銷 G-16 固定在軸 G-14 上，軸在兩個鉸座裡轉：清理時整組往後上方翻開。
    臂上的調整螺絲 G-113（螺帽 C-93）頂住梁的背面，左臂的方窗由彈簧片 G-18 勾住。上鉤 G-129／130／131 沒有做。"""
    y, z = BACK_SH
    x0, x1, x2, x3 = X_HINGE[0][0] + .02, BACK_HUB[0][0] - .05, BACK_HUB[1][1] + .05, X_HINGE[1][1] - .02
    sh = A.add("DI_BackShaft", g.turned((0, y, z), (1, 0, 0), [(x0, .23), (x0 + .02, .25), (x1, .25), (x1, .50), (x2, .50), (x2, .25), (x3 - .02, .25), (x3, .23)], 48), at=(20, y, z), parent="DI_BackHingeLeft", bevel=0)
    A.turn(sh, (1, 0, 0))
    for (a, b), name in zip(X_HINGE, ("DI_BackHingeLeft", "DI_BackHingeRight")):
        xm = (a + b) / 2
        m = g.union(g.box(a, b, HINGE_Y + .001, 13.98, 76.03, 77.40), g.cyl((a, y, z), (b, y, z), .46, 40), g.box(a, b, 13.6, 14.05, 75.90, 77.0))
        h = A.add(name, g.cut(m, g.hole((a - .1, y, z), (b + .1, y, z), .252, 40)), at=(xm, y, z), parent="DI_Beam", mat="CastIronPaint", bevel=.03)
        A.route(A.screw("DI_BackHingeScrew", .5, 1.75, (xm, HINGE_YF, HINGE_BOLT_Z), (0, 1, 0), "hex", through=["DI_Beam"], into=h, parent="DI_Beam"), [(0, -1.80, 0), (0, 0, 1)])
        xd = xm + (.33 if xm < 20 else -.33)            # G-7、G-201 是左右件（C51-2 p.309 分列兩個料號，p.308 同一張圖）：銷都在內側
        A.pin("DI_BackHingeDowel", 5 / 32, (xd, 12.385, 76.20), (xd, 12.385 + 11 / 16, 76.20), through=("DI_Beam", h), parent="DI_Beam", fit=.001)
    for i, name in enumerate(("DI_BackArmLeft", "DI_BackArmRight")):
        (a, b), (c, d), (p, q) = BACK_HUB[i], BACK_STRUT[i], (X_BRL, X_BRR)[i]
        s = [g.cyl((a, y, z), (b, y, z), .80, 48), g.ex("x", g.thick([(y, z - .4), (13.94, 75.4), (13.94, 74.25), BK], .36, .20, cap="flat"), c, d),
             g.cyl((p, *BK), (q - .001, *BK), .53, 44)]
        am = A.add(name, g.cut(g.union(*s), g.hole((a - .1, y, z), (b + .1, y, z), .501, 48)), at=((a + b) / 2, y, z), parent=sh, mat="CastIronPaint", bevel=0)
        _bearing_x(A, p, q, BK, am, BK[0] + .52)
        xm = (a + b) / 2
        A.pin("DI_BackArmPin", .3125, (xm, y, z + .875), (xm, y, z - .875), through=(am, sh), parent=am, fit=.001)
        xg, yf = (c + d) / 2, 13.94 + .18
        A.screw("DI_BackAdjustScrew", .375, .8125, (xg, 13.4525 + .8125, 74.97), (0, -1, 0), "set", into=am, parent=am)
        DR.nut(A, "DI_BackAdjustNut", np.array((xg, yf + .001, 74.97)), (0, 1, 0), 1 / 2, .125, 3 / 16, am)
    # 彈簧片 G-18：鎖在左軸承座頂板的下面，穿過左臂的方窗，後端的鉤擋在臂的背面；往下壓就放開
    xc = 7.06
    A.cut("DI_BackArmLeft", g.box(xc - .17, xc + .17, 13.3, 14.6, 73.98, 74.32))
    t0, t1 = 74.122, 74.177
    A.cut("DI_BracketL", g.box(xc - .18, xc + .18, 12.72, 14.0, 73.7, t1 + .001))
    ct = A.add("DI_BackCatch", g.union(g.box(xc - .13, xc + .13, 12.82, 14.27, t0, t1), g.box(xc - .13, xc + .13, 14.205, 14.27, t0, 74.29)), at=(xc, 13.0, t0), parent="DI_BracketL", bevel=0)
    A.route(A.screw("DI_BackCatchScrew", .164, .375, (xc, 13.02, t0), (0, 0, 1), "round", through=[ct], into="DI_BracketL", parent="DI_BracketL", hd=.24, hh=.08), [(0, 0, -.40), (1.3, 0, 0), (0, 1, 0)])
    # 裝拆：兩支 A-13 退出後，鉸座、軸、兩臂與後螺桿整組往後拿開，再在外面分解
    A.unit("後螺桿翻轉架", ["DI_BackHingeLeft", "DI_BackHingeRight", "DI_ScrewBack"], [(0, 1, 0)])


BRK_SX, BRK_SZ = (7.84, 33.60), 75.30           # 前螺桿座的螺栓 A-13：由前面水平鎖進梁的下塊（C51-2 p.310–311；正面照右邊看得到六角頭）


def _bracket_screws(A, it, x, xs, z):
    """前螺桿座：前面的直板一支 1/2-12 × 1 3/4（A-13），後緣下面兩支 5/16。正上方是螺桿，由下往上鎖的螺絲在前面裝不進去。"""
    A.route(A.screw("DI_BracketScrew", .5, 1.75, (x, 11.40, BRK_SZ), (0, 1, 0), "hex", through=[it], into="DI_Beam", parent="DI_Beam"), [(0, -1.80, 0), (0, 0, 1)])
    for q in xs:
        A.screw("DI_Screw", .3125, .80, (q, 13.22, z), (0, 0, 1), "hex", through=[it], into="DI_Beam")


def _bracket_l(A):
    a, b = X_BRL
    leg = g.fillet([(11.30, 71.36), (12.24, 71.36), (12.24, 74.70), (11.30, 74.70)], [.3, .02, .02, .1])
    # 後螺桿由翻轉架的左臂 G-13 托著（_back），這一件只托兩支前螺桿
    s = [_yz(leg, a, b), g.box(a, 8.62, 11.32, 13.45, 74.18, 74.74), g.box(3.92, a + .2, 13.05, 13.45, 74.10, 74.74), g.box(3.92, 6.20, 13.05, 13.90, 74.10, 74.74),
         g.box(3.92, 4.36, 13.42, 14.20, 73.35, 74.74),     # 左端耳：給 RE_SEUpperGuide 的安裝面（介面表 27）
         g.box(BRK_SX[0] - .44, BRK_SX[0] + .40, 11.40, 11.95, 74.19, 75.72)]
    it = A.add("DI_BracketL", s, at=((a + b) / 2, *UP), cast=dict(fillet=.12, round_=.05, voxel=.06, adaptivity=.02))
    A.cut(it, g.box(3, 9, BEAM_Y[0] - .002, 15, Z_BEAM, 76), g.box(3, 3.95, 10, 15, 73, 75), g.box(4.33, a - .0, 13.0, 14.6, 73, 74.12),
          g.box(a - 1, b + .001, 12.20, 13.00, 71, 73.72), g.box(b, 9, 11, 14.2, 71, 74.20), g.box(a - 1, a, 10.9, 13.3, 71, 76), g.box(8.24, 9, 10.9, BEAM_Y[0], Z_BEAM, 76),
          g.box(5, BRK_SX[0] - .44, 10.9, BEAM_Y[0] + .1, Z_BEAM - .01, 76))      # 推桿滑座的底（設計 Z 74.72）從這上面經過
    _bracket_screws(A, it, BRK_SX[0], (7.75, 8.35), 74.20)
    for p in (UP, LO):
        _bearing_x(A, *X_BRL, p, it, 11.30)


def _bracket_r(A):
    a, b = X_BRR
    o = g.fillet([(11.28, 71.34), (12.45, 71.34), (12.62, 73.78), (13.40, 73.86), (13.40, 74.74), (11.28, 74.74)], [.35, .35, .12, .1, .1, .1])
    s = [_yz(o, a, b), g.box(32.36, 34.38, 11.80, 13.40, 74.20, 74.74), g.box(BRK_SX[1] - .46, BRK_SX[1] + .40, 11.40, 11.95, 74.21, 75.72)]
    it = A.add("DI_BracketR", s, at=((a + b) / 2, *UP), cast=dict(fillet=.12, round_=.05, voxel=.07, adaptivity=.02))
    l0, l1 = X_CBL                                      # 離合器左軸承座由 _clutch 加在這一件上：切削面要讓開它
    A.cut(it, g.box(32, 36, BEAM_Y[0] - .002, 15, Z_BEAM, 76), g.box(31, a, 10, 15, 71, 75), g.box(b, l0, 9, 15, 70, 74.22),
          g.box(l0 - .1, 36, 11.50, 15, 70, 74.22), g.box(l1, 36, 9, 11.79, 70, 75))
    _bracket_screws(A, it, BRK_SX[1], (33.20, 34.02), 74.22)
    for p in (UP, LO):
        _bearing_x(A, *X_BRR, p, it, 11.28)


# ── 螺桿與齒輪 ───────────────────────────────────────────────────
def _screw_mesh(axis, hand, relief, a_top, ends):
    """單頭方牙螺桿（drive＝0）。

    hand ＋1 右旋、−1 左旋；relief 為牙頂半徑少掉的量；a_top 為耳與牙接觸區中最靠前的角度（繞 +X，+Y 為 0），
    推面在那裡位於 FLANK0 − CLR + n·導程。ends：[(x0, x1, 半徑)…] 軸頸。
    """
    L, n = P.SCREW_LEAD, 24
    ro, ri = P.SCREW_OD / 2 - relief, P.SCREW_CORE / 2
    turns = (X_THR[1] - X_THR[0] - P.SCREW_LAND) / L
    # 推面 X(θ) = F + hand·L·(θ − a_top)/360 + k·L；由左端第一個完整牙開始
    F = dx(W.FLANK0) - CLR
    k0 = math.ceil((X_THR[0] + P.SCREW_LAND - F) / L - 1e-9)
    m = int(turns * n)
    rings = []
    for i in range(m + 1):
        x = F + k0 * L + L * i / n
        th = math.radians(a_top + hand * 360.0 * i / n)
        c, s = math.cos(th), math.sin(th)
        sec = [(x - P.SCREW_LAND, ri - .04), (x, ri - .04), (x, ro), (x - P.SCREW_LAND, ro)]
        rings.append([(xx, axis[0] + r * c, axis[1] + r * s) for xx, r in sec])
    ridge = g.loft(rings)
    if g.signed_volume(ridge) < 0:
        ridge = ridge.flip()
    # 心部外形一次車成，軸頸與牙底同一件
    pr = []
    for a, b, r in sorted(ends + [(X_THR[0] - .08, X_THR[1] + .08, ri)]):
        pr += [(a, r), (b, r)]
    core = g.turned((0, *axis), (1, 0, 0), pr, 48)
    return g.union(core, ridge)


def _gear(T, C, axis, x0, x1, rot, bore, backlash=.017):
    """齒數 T、中心距 C（等大兩輪）的正齒輪；rot 為第 0 齒的角度（度，繞 +X）。"""
    pr = g.gear_profile(T, T / C, backlash=backlash, rot=math.radians(rot))
    return _yz([(axis[0] + y, axis[1] + z) for y, z in pr], x0, x1, holes=[g.hcircle(*axis, bore)])


def _mate(a, th, T):
    """A 輪第 0 齒在角 a；B 輪在 A 的 th 方向嚙合時，B 第 0 齒的角度（等齒數）。"""
    p = 360.0 / T
    return (th + 180 + (th - a) + p / 2) % p


def _screws(A):
    e = math.degrees(math.asin(.04 / .5))               # 上耳頂低於上螺桿軸 .04 吋
    e2 = math.degrees(math.asin(.045 / .5))             # 下耳頂低於下螺桿軸 .045 吋
    l0, l1 = X_BRL[0] - .06, X_THR[0]
    r0, r1 = X_THR[1], X_BRR[1] + .03
    dat = [("DI_ScrewFrontUpper", UP, 1, -e, l0, X_RING[1] + .02, -1), ("DI_ScrewFrontLower", LO, 1, -e2, l0, X_RING[1] + .02, -1),
           ("DI_ScrewBack", BK, -1, 180 + e, 4.44, X_BIG[1] + .06, 1)]
    for name, ax, hand, top, xa, xb, sense in dat:
        ends = [(xa, l1 - .08, RJ), (r0 + .08, r1, RJ), (r1, xb, RJR)]
        relief = .0065 if ax is LO else 0.0         # 下螺桿牙頂略小：落下字模的上耳要從旁邊通過
        it = A.add(name, _screw_mesh(ax, hand, relief, top, ends), at=((X_BRL[0] + X_BRL[1]) / 2, *ax), bevel=0)
        A.drive(it, "rx", "drive", lambda t, s=sense: s * W_SCREW * t, [0, 1], extend=True)
        A.turn(it, (1, 0, 0))
    X = (1, 0, 0)
    C1, C2 = math.hypot(CK[0] - UP[0], CK[1] - UP[1]), BK[0] - UP[0]
    big = [A.add("DI_GearLarge", _gear(T_BIG, C2, ax, *X_BIG, rot, RJR + .001), at=(X_BIG[0], *ax), parent=par, bevel=0)
           for par, ax, rot in (("DI_ScrewFrontUpper", UP, 0.0), ("DI_ScrewBack", BK, _mate(0.0, 0.0, T_BIG)))]
    A.gear(big[0], big[1], T_BIG, T_BIG, C2 / 2, C2 / 2, X, X)
    ang = [math.degrees(math.atan2(q[1] - CK[1], q[0] - CK[0])) for q in (UP, LO)]
    gc = A.add("DI_ClutchGear", _gear(T_SMALL, C1, CK, *X_GCL, 0.0, RJ + .001), at=(X_GCL[0], *CK), parent="DI_ClutchShaft", bevel=0)
    gu = A.add("DI_GearUpper", _gear(T_SMALL, C1, UP, *X_GUP, _mate(0.0, ang[0], T_SMALL), RJR + .001), at=(X_GUP[0], *UP), bevel=0)
    gl = A.add("DI_GearLower", _gear(T_SMALL, C1, LO, *X_GLO, _mate(0.0, ang[1], T_SMALL), RJR + .002), at=(X_GLO[0], *LO), bevel=0)
    for q in (gu, gl):
        A.gear(gc, q, T_SMALL, T_SMALL, C1 / 2, C1 / 2, X, X)
    A.touch("DI_ClutchGear", "DI_GearUpper", "齒面嚙合", .05)
    A.touch("DI_ClutchGear", "DI_GearLower", "齒面嚙合", .05)
    A.touch("DI_GearLarge", "DI_GearLarge", "齒面嚙合", .05)
    for s in ("DI_ScrewBack", "DI_ScrewFrontUpper", "DI_ScrewFrontLower"):
        A.touch(s, "MG_Matrix", "牙推面推字模耳", .02)
    A.touch("DI_Bar", "MG_Matrix", "字模齒掛在軌肋斜面上", .02)
    _rings(A)


# ── 螺旋自動停止環（LMP ch.19 29、30） ───────────────────────────
SPIRAL = (0.43, 0.58)           # 螺旋半徑：同步時兩環距離最近處仍有間隙，錯開時互相頂住


def _spiral(axis):
    a = [(SPIRAL[0] + (SPIRAL[1] - SPIRAL[0]) * i / 60, 2 * math.pi * i / 60) for i in range(60)] + [(SPIRAL[1], 2 * math.pi * .9999)]
    return [(axis[0] + r * math.cos(t), axis[1] + r * math.sin(t)) for r, t in a]


def _rings(A):
    A.add("DI_AutomaticUpper", _yz(_spiral(UP), *X_RING, holes=[g.hcircle(*UP, RJR + .001)]), at=(X_RING[0], *UP), bevel=0)
    s = [_yz(_spiral(LO), *X_RING, holes=[g.hcircle(*LO, RJR + .001)]),
         _yz(g.circle(*LO, .53), X_ASP + .09, X_RING[0] + .01, holes=[g.hcircle(*LO, RJR + .001)])]
    lo = A.add("DI_AutomaticLower", g.union(*s), at=(X_RING[0], *LO), bevel=0)
    # 小拉簧 31：齒輪上的柱 → 環上的柱，讓鬆套的下齒輪帶著環同步轉
    x, r = X_ASP, .40
    for a0 in (-38.5, 141.5):           # 弦接近垂直，鉤的平面才會垂直於柱
        q = [np.array((x, LO[0] + r * math.cos(math.radians(a)), LO[1] + r * math.sin(math.radians(a)))) for a in (a0, a0 + 77)]
        A.fuse("DI_GearLower", g.cyl(q[0] - (.16, 0, 0), q[0] + (.04, 0, 0), .034, 12))
        A.fuse(lo, g.cyl(q[1] - (.04, 0, 0), q[1] + (.13, 0, 0), .034, 12))
        _hooked(A, "DI_AutomaticSpring", "DI_GearLower", q[0], .034, lo, q[1], .034, .148, .024, 13, {})


def _hooked(A, part, a, qa, ra, b, qb, rb, D, d, n, xs):
    """兩端鉤在圓柱上的拉簧：qa、qb 為柱心，ra、rb 為柱半徑。柱軸要垂直於鉤的平面（spring() 的局部 y 軸）。

    圈數慣例（本檔全部）：目錄列的是總圈數。拉簧 n ＝ 目錄圈數；壓簧兩端各併一圈，spring(ends="closed") 會自己加 2 圈，所以 n ＝ 目錄圈數 − 2。"""
    u = (qb - qa) / np.linalg.norm(qb - qa)
    return A.spring(part, a, qa - u * (ra + d / 2 + .001), b, qb + u * (rb + d / 2 + .001), D, d, n, xs)


# ── 導板（字模落下時前後定位） ───────────────────────────────────
def _guides(A):
    """螺桿護罩；分類軌背面的黃銅對位條（LMP p.259：bar 背面有一條 aligning plate）。

    以前把對位條畫在入口上方、用吊腳掛在梁上；Fig. 11 該處看到的是隔片板 I-3274 的上半段，那一片現在併進 DI_EntrancePlate。"""
    _screw_guard(A.raw)
    y = Y0 + .180 + .002                                # 軌腹板的背面（_bars 的 web）
    it = A.add("DI_AligningPlate", g.box(9.10, 32.10, y, y + .040, 73.02, 73.50), at=(20.6, y, 73.3), parent="DI_Bar_002", bevel=0)      # 上緣在齒軌螺絲的凸耳下方
    for i, xs in enumerate(((10.0, 15.0), (18.0, 23.0), (26.0, 31.0))):
        for x in xs:
            A.screw("DI_Screw", .112, .19, (x, y + .040, 73.34), (0, -1, 0), "round", through=[it], into=f"DI_Bar_{i + 1:03d}", parent=it)


# ── 分類箱 ───────────────────────────────────────────────────────
BOX_X = (4.40, 6.80)            # 前後板
PF, PB = (12.115, 12.215), (12.985, 13.085)     # 前板、後板的 Y
RF, RB = (12.222, 12.306), (12.894, 12.978)     # 前軌、後軌的 Y
X_END = 8.98                    # 軌右端


def _rail_h(x):
    return W.box_rail(max(x, XS + 1e-6) + S[0])


def _rail(kind):
    """分類箱軌：kind ＝ uf、ub、lf、lb（上前、上後、下前、下後）。頂面高度照 path.box_rail。"""
    up, front = kind[0] == "u", kind[1] == "f"
    y0, y1 = RF if front else RB
    base = ZB + (P.MAT_H - P.MAT_UEAR if up else 0.0)
    zb = (72.17 if front else 72.02) if up else 71.03
    rings = []
    for x, q in ((4.0, 0), (XS + .0002, 0), (XS + .0008, 1), (dx(W.RAMP[0]), 1), (dx(W.RAMP[1]), 1), (X_END, 1)):
        zt = base - (.0006 if up else .003) + (_rail_h(x) if q else 0.0)
        if kind == "lf":            # 讓開前下螺桿：外側上角削掉
            lim = 71.56
            if zt <= lim:
                yt, zo = y0 + .004, zt - .003
            else:
                yt, zo = YF + math.sqrt(.511 ** 2 - (LO[1] - zt) ** 2), lim
            p = [(y0, zb), (y1, zb), (y1, zt), (yt, zt), (y0, zo)]
        else:
            p = [(y0, zb), (y1, zb), (y1, zt), (y0, zt)]
        rings.append([(x, y, z) for y, z in p])
    m = [g.loft(rings)]
    z0, z1 = (72.02, ZB + .984 - .02) if up else (71.03, ZB - .02)
    m.append(g.box(4.05, BOX_X[1], *((PF[1] + .0004, y1 - .01) if front else (y0 + .01, PB[0] - .0004)), z0, z1))      # 與板貼合的座
    if kind == "uf":                # 兩支前螺桿之間的筋
        m.append(_yz([(11.98, 72.395), (12.10, 72.39), (12.20, 72.20), (12.24, 72.20), (12.24, 72.27), (12.214, 72.275), (12.214, 72.47),
                      (11.98, 72.47)], 7.56, X_END))        # 耳的前緣在 Y 12.225，筋不可越過
    return g.union(*m)


def _box(A):
    a, b = BOX_X
    body = g.union(g.box(a, b, PF[1] + .001, PB[0] - .001, 72.62, 73.52), g.box(4.62, 6.58, Y0 - .18, Y0 + .18, 73.4, 75.50))
    br = A.add("DI_BoxBracket", body, at=(5.6, Y0, 73.0), bevel=.01)
    A.cut(br, g.box(a - 1, b + 1, Y0 - .152, Y0 + .152, 72, 73.315), g.box(5.40, 5.80, 12, 13.2, 75.16, 76), g.cyl((5.6, 12, 75.16), (5.6, 13.2, 75.16), .2))
    A.screw("DI_Screw", .375, 1.55, (5.6, BEAM_Y[1], 75.16), (0, -1, 0), "hex", through=["DI_Beam"], parent="DI_Beam", spot=.3)
    fr =A.add("DI_BoxFront", g.box(a, b, *PF, 71.03, 73.50), at=(5.6, PF[1], 72.3), bevel=.01)
    leg = g.fillet([(a, 71.03), (4.42, 71.03), (4.42, 70.0), (4.98, 70.0), (4.98, 71.03), (b, 71.03), (b, 73.5), (a, 73.5)],
                   [0, .0, .15, .15, .1, 0, 0, 0])
    bk = A.add("DI_BoxBack", g.ex("y", leg, *PB), at=(5.6, PB[0], 72.3), bevel=.01)
    for it, y, n, kinds in ((fr, PF[0], 1, ("uf", "lf")), (bk, PB[1], -1, ("ub", "lb"))):
        for x in ((4.75, 6.45) if n > 0 else (5.85, 6.55)):
            A.screw("DI_Screw", .19, .30, (x, y, 73.40), (0, n, 0), "flat", through=[it], into=br)
        for kind in kinds:
            r = A.add("DI_BoxRail", _rail(kind), at=(XS, RF[1] if n > 0 else RB[0], ZB), parent=it, bevel=0)
            z = 72.14 if kind[0] == "u" else 71.17
            for x in (4.9, 6.3):
                A.screw("DI_Screw", .125, .175, (x, y, z), (0, n, 0), "flat", through=[it], into=r)
    z0 = ZB - .003                  # 軌肋略低：字模坐在四條軌上，不掛在箱齒條上
    core = _yz([(y + Y0, z + z0) for y, z in M.rail_core(top=73.31 - z0, web=.150)], 3.96, 7.93)
    ribs = [_yz([(y + Y0, z + z0) for y, z in M.rail_rib(k, s)], 3.96, 7.93) for k in range(1, 8) for s in (1, -1)]
    bar = A.add("DI_BoxBar", g.union(core, *ribs), at=(5.6, Y0, ZB + P.MAT_H), parent=br, bevel=0)
    for x in (5.2, 6.0):
        A.screw("DI_Screw", .125, .55, (x, PF[0], 73.0), (0, 1, 0), "flat", through=[fr, br], into=bar)
    zb = z0 + .904
    pt = [(7.50, zb), (XS - .040, zb), (XS - .040, zb + .09), (7.86, zb + .36), (7.50, zb + .36)]
    A.add("DI_BoxBarPoint", g.ex("y", pt, Y0 - .012, Y0 + .012), at=(7.93, Y0, zb), parent=bar, bevel=0)
    A.cut(bar, g.box(7.499, 8.2, Y0 - .0125, Y0 + .0125, zb - .1, zb + .361))
    A.cut(bk, g.cyl((4.0, *BK), (5.56, *BK), R_CAM + .03, 48))          # 讓開抬升凸輪
    A.cut(br, g.cyl((4.0, *BK), (5.56, *BK), R_CAM + .03, 48))
    A.touch("DI_BoxRail", "MG_Matrix", "字模耳坐在軌面、貼住軌肩", .02)


# ── 抬升：凸輪 27 → 滾子 4 → 凸輪桿 6 → 螺絲 8 → 抬升桿 7 → 抬升片 11 ──────
PIN = (4.70, ZB - 1.15 + P.BOX_LIFT / 2)        # 銷 5 (X, Z)
PV0 = (8.14, ZB - 1.15)                         # 抬升片支軸，最低位置 (X, Z)
RL = math.hypot(PV0[0] - PIN[0], PV0[1] - PIN[1])
SHELF_X = XS - .0295                            # 擱架前緣：深約 1/32，只勾到一個字模
SHELF_DZ = .004                                 # 擱架面低於字模底：抬升片傾斜讓開時前緣會翹起約 .004
LIP = .012                                    # 擱架上方的唇高
H_LIFT = 1.148                                  # 支軸到擱架面
R_CAM = .585                                    # 凸輪外徑：前緣不可碰到箱內字模的耳
ROLL_Z, ROLL_R, ROLL_DX = 72.51, .20, -.08     # 滾子高、鼓形半徑、水平位置時相對銷 5 的 X
N_LIFT = len(W.ORDER)


# 每圈的上升、下降時段（秒）。上升與字模的抬升相同。
# 主凸輪段只由推桿把整行推到底，字模側面把抬升片推離止動片；抬升片要等分類開始、螺桿轉到下降的相位才落下，
# 所以分類的第 0 圈只有下降，第 1 圈起每圈抬一個字模（path._dist）。
T_BACK = .012
T_UP, T_FALL = W.LIFT_T, .105                   # 上升時段；下降歷時
CAM_END = K.moves("shifter")[-1][1]             # 主凸輪段推桿動作結束的角度


def _t_down():
    """下降開始的時刻：字模被螺桿推走後，每前進 .06 吋落 off（path.dist_pose），擱架在任何時刻都不可高過它。

    擱架前半段等加速下降 2·LIFT·((t−T0)/T_FALL)²，字模等速下降 off·V/.06·(t−pick)；兩者相切時 T0 ＝ pick − k/4，
    其中 k ＝ T_FALL²·off·V／(2·LIFT·.06)。取最早被推走的那個字模。SHELF_DZ 另外抵掉傾斜讓開時前緣翹起的量。
    """
    pick = min(W._dist(i)["pick"] - (j + 1) * demo.LIFT_DT for j, i in enumerate(W.ORDER))
    v = (P.BOX_LIFT - P.BOX_SHOULDER) * W.SCREW_V / .06
    t0 = pick - T_FALL ** 2 * v / (2 * P.BOX_LIFT) / 4
    assert t0 > T_UP[1] and t0 + T_FALL + T_BACK < demo.LIFT_DT, "抬升片一圈內來不及升降"
    return t0, t0 + T_FALL


T_DOWN = _t_down()


def lift_prof(s):
    """一圈內抬升量的比例（s 由每圈起點算起的秒數）。下降由彈簧拉著滾子貼凸輪，等加速、等減速。"""
    if s < T_UP[1]:
        return K.cyc(min(max((s - T_UP[0]) / (T_UP[1] - T_UP[0]), 0.0), 1.0))
    u = min(max((s - T_DOWN[0]) / (T_DOWN[1] - T_DOWN[0]), 0.0), 1.0)
    return 1 - (2 * u * u if u < .5 else 1 - 2 * (1 - u) ** 2)


def lift_dist(t):
    """dist 時刻 t 的抬升比例。字模送完後，止動片在最高點勾住抬升片，滾子只碰到凸輪的最高點（LMP p.251）。

    最後一個字模離開時同樣把抬升片推離止動片，所以那一圈（第 N_LIFT 圈）照常落下；下一圈空著升上來才被勾住。"""
    j = int(math.floor(t / demo.LIFT_DT + 1e-9))
    s = t - j * demo.LIFT_DT
    if j > N_LIFT + 1 or (j == N_LIFT + 1 and s > T_UP[1]):
        return 1.0
    return lift_prof(s if j else max(s, T_UP[1]))


def _alpha(L):
    """抬升比例 → 抬升桿相對水平的仰角（度）。"""
    return math.degrees(math.asin((PV0[1] + L * P.BOX_LIFT - PIN[1]) / RL))


def _pivot_x(L):
    return PIN[0] + RL * math.cos(math.radians(_alpha(L)))


@lru_cache(None)
def _off_table(j):
    """第 j 圈擱架往 +X 讓開的量：先被抬走的字模推開，下降時再讓過下一個字模，到底後彈回。第 0 圈只下降。"""
    ts = np.arange(0, demo.LIFT_DT + 1e-9, .0005)
    i, e = (W.ORDER[j - 1], W._dist(W.ORDER[j - 1])) if j else (None, None)
    out, cur = [], 0.0 if j else off_cam(360.0)
    for s in ts:
        t = j * demo.LIFT_DT + s
        top = lift_prof(s) * P.BOX_LIFT - SHELF_DZ
        if s < T_DOWN[1]:
            if j:
                x, _, z = W.dist_pose(i, t)[:3]
                if t >= e["pick"] and top + LIP > z - P.Z_BOX - .002:
                    cur = max(cur, x - P.X_SHOULDER + .001)
                if j < N_LIFT and s > T_UP[1] and top > -.001:
                    cur = max(cur, dx(W.queue_x(W.ORDER[j], t)) - SHELF_X + .003)
            out.append(cur)
        else:
            out.append(cur * (1 - K.cyc(min(1.0, (s - T_DOWN[1]) / T_BACK))))
    return ts, np.array(out)


def off_dist(t):
    j = int(math.floor(t / demo.LIFT_DT + 1e-9))
    return float(np.interp(t - j * demo.LIFT_DT, *_off_table(j))) if j <= N_LIFT else 0.0


def off_cam(c):
    """推桿把整行往右推到底時，第一個字模的側面頂開擱架前緣的量。"""
    return max(0.0, dx(W.cam_pose(W.ORDER[0], min(c, CAM_END))[0]) - SHELF_X + .003) if c >= K.SH.PUSH else 0.0


def _lever_ry(L):
    return -(_alpha(L) - _alpha(1.0))


def _lift_ry(L, off):
    """抬升片相對抬升桿的轉角：抵銷桿的轉動，再加上讓開 off 的傾斜。"""
    return -_lever_ry(L) + math.degrees(math.asin((off + _pivot_x(1.0) - _pivot_x(L)) / H_LIFT))


def _roll_at(L):
    """滾子中心 (X, Z)。"""
    a = math.radians(_alpha(L))
    h = ROLL_Z - PIN[1]
    return PIN[0] + ROLL_DX * math.cos(a) - h * math.sin(a), PIN[1] + h * math.cos(a) + ROLL_DX * math.sin(a)


def _lift_cam_mesh():
    """面凸輪：釘在後螺桿左伸出端，面朝 −X；滾子在正下方。面的 X 由滾子一圈的位置包絡得出。"""
    rho, n = BK[1] - ROLL_Z, 180
    ps = np.arange(0, demo.LIFT_DT, demo.LIFT_DT / 720)
    xr = np.array([_roll_at(lift_prof(p))[0] for p in ps])
    aa = np.arange(n) * 360.0 / n
    mat = -90.0 - W_SCREW * ps
    face = []
    for a in aa:
        d = rho * np.radians((a - mat + 180) % 360 - 180)
        ok = np.abs(d) < ROLL_R * .98
        face.append(np.max(xr[ok] + np.sqrt(ROLL_R ** 2 - d[ok] ** 2)) + .0004)
    rb = g.outer(RJ + .0008, n)
    v = []
    for a, f in zip(np.radians(aa), face):
        pr = [(rb, 5.50), (.42, 5.50), (.42, 5.03), (R_CAM, 5.03), (R_CAM, f), (rb, f)]
        v += [(x, BK[0] + r * math.cos(a), BK[1] + r * math.sin(a)) for r, x in pr]
    q = [(i * 6 + k, i * 6 + (k + 1) % 6, ((i + 1) % n) * 6 + (k + 1) % 6, ((i + 1) % n) * 6 + k) for i in range(n) for k in range(6)]
    m = g.Mesh(v, q)
    return m if g.signed_volume(m) > 0 else m.flip()


def lift_knots():
    dt = demo.LIFT_DT
    one = np.concatenate([np.linspace(0, dt, 51), np.arange(T_UP[1], dt, .002), [T_UP[0], T_DOWN[0], T_DOWN[1]]])
    ds = np.unique(np.round(np.concatenate([[0, demo.schedule()["dist_end"]]] + [j * dt + one for j in range(N_LIFT + 2)]), 9))
    turn = []                       # 讓開量 off 的轉折點：字模起步、下一個字模碰到擱架前緣
    for i in W.ORDER:
        e = W._dist(i)
        turn += [e["pick"], e["pick"] + (P.mat_w(e["ch"]) - (XS - SHELF_X) - .003) / W.SCREW_V]
        turn += [e["pick"] + P.mat_w(e["ch"]) / W.SCREW_V]
    ds = np.unique(np.round(np.concatenate([ds, [t for t in turn if t > 0]]), 9))
    a, b = K.SH.PUSH, CAM_END       # 主凸輪段只有字模頂到擱架前緣之後才動：由起點開始加密
    for _ in range(40):
        m = (a + b) / 2
        a, b = (a, m) if off_cam(m) > 0 else (m, b)
    cs = np.unique(np.round(np.concatenate([[0, b - .02, 360], b + np.arange(0, .31, .01), np.arange(b + .35, 360, .5)]), 6))
    return ds, cs


def _lift(A):
    ds, cs = lift_knots()
    a1 = _alpha(1.0)
    c5 = np.array((PIN[0], Y0, PIN[1]))

    def up(m):                      # 桿件先在水平位置畫，再轉到正常位置（抬升片停在最高點）
        return m.rot("y", -a1, c5)

    def pt(x, y, z):
        return g.rotm("y", -a1) @ (np.array((x, y, z)) - c5) + c5
    A.pin("DI_LiftHinge", .25, (PIN[0], 12.16, PIN[1]), (PIN[0], 13.56, PIN[1]), through=("DI_BoxBack", "DI_LiftLever", "DI_LiftCamLever"),
          parent="DI_BoxBack")
    # 抬升桿 7：兩側板夾著抬升片，右端橫板頂住彈簧 12
    x1 = PIN[0] + RL
    z = PIN[1]
    side = g.fillet([(PIN[0] - .02, z - .14), (x1 - .5, z - .11), (8.72, z - .13), (8.72, z + .13), (x1 - .4, z + .13), (PIN[0], z + .14)], .03)
    s = [g.ex("y", side, 12.20, 12.335), g.ex("y", side, 12.865, 12.975), g.cyl((PIN[0], 12.20, z), (PIN[0], 12.975, z), .21),
         g.box(8.52, 8.70, 12.21, 12.97, z - .12, z + .12), g.box(8.52, 8.66, 12.45, 12.75, z, z + .68),
         g.box(5.36, 5.70, 12.88, 13.46, z - .08, z + .10)]
    lev = A.add("DI_LiftLever", up(g.union(*s)), at=c5, bevel=0)
    # 凸輪桿 6：往上到滾子，往右的短指在抬升桿凸耳下方，螺絲 8 頂住
    top = ROLL_Z - .15
    arm = g.hull_circles([(PIN[0], z, .20), (PIN[0] + ROLL_DX * .8, top - .14, .12)])
    fing = g.fillet([(PIN[0] - .1, z - .55), (5.72, z - .55), (5.72, z - .30), (PIN[0] + .15, z - .22)], .03)
    s = [g.ex("y", arm, 13.12, 13.50), g.ex("y", fing, 13.14, 13.46), g.cyl((PIN[0], 13.12, z), (PIN[0], 13.52, z), .22),
         g.cyl((PIN[0] + ROLL_DX, YR, top - .3), (PIN[0] + ROLL_DX, YR, ROLL_Z - .115), .10, 20),
         g.cyl((PIN[0] + ROLL_DX, YR, top - .3), (PIN[0] + ROLL_DX, YR, ROLL_Z + .16), .06, 20),
         g.box(PIN[0], 5.05, 13.20, 13.42, 71.55, 71.68), g.cyl((4.97, 13.31, 71.6), (4.97, 13.31, 71.95), .045, 14)]
    clev = A.add("DI_LiftCamLever", up(g.union(*s)), at=c5, bevel=0)
    p = pt(5.53, 13.30, z - .55)
    A.screw("DI_Screw", .19, .469, p, pt(5.53, 13.30, z) - p, through=[clev], parent=clev)
    for it in (lev, clev):
        A.drive(it, "ry", "dist", lambda t: _lever_ry(lift_dist(t)), ds)
        A.turn(it, (0, 1, 0))
    for it, y, r in ((lev, 12.60, .21), (clev, 13.31, .22)):        # 兩支抬升桿的轂各一個油孔（潤滑手冊 134）
        A.oil(it, (PIN[0] - r, y, PIN[1]), (-1, 0, 0), d=.09, depth=.12)
    # 滾子 4
    rc = pt(PIN[0] + ROLL_DX, YR, ROLL_Z)
    h = .11
    pr = [(ROLL_R * math.cos(q), ROLL_R * math.sin(q)) for q in np.linspace(-math.asin(h / ROLL_R), math.asin(h / ROLL_R), 11)]
    rb = g.outer(.0615, 40)
    R = g.rotm("y", -a1)
    roll = A.add("DI_LiftRoll", g.revolve([(rb, -h)] + pr + [(rb, h)], 40), rc, R, clev, local=True, bevel=0)
    A.drive(roll, "rz", "drive", lambda t: -W_SCREW * (BK[1] - ROLL_Z) / ROLL_R * t, [0, 1], extend=True)
    A.turn(roll, R[:, 2])
    A.add("DI_LiftCam", _lift_cam_mesh(), at=(5.0, *BK), bevel=0)
    A.touch("DI_LiftCam", "DI_LiftRoll", "滾子貼著抬升凸輪", .05)
    # 抬升片 11
    zs = ZB + P.BOX_LIFT - SHELF_DZ
    pv = np.array((_pivot_x(1.0), Y0, PV0[1] + P.BOX_LIFT))
    xf = XS + .0008
    prof = [(SHELF_X, zs - .05), (xf, zs - .10), (xf, pv[2] + .16), (pv[0] - .12, pv[2] + .05), (pv[0] - .12, pv[2] - .12), (pv[0] + .12, pv[2] - .12),
            (pv[0] + .12, pv[2] + .05), (8.168, pv[2] + .2), (8.168, zs + LIP), (xf, zs + LIP), (xf, zs), (SHELF_X, zs)]
    lf = A.add("DI_Lift", g.ex("y", prof, 12.36, 12.84), at=pv, bevel=0)
    r1 = _lift_ry(1.0, off_cam(360.0))
    A.drive(lf, "ry", "cam", lambda c: _lift_ry(1.0, off_cam(c)), cs)
    A.drive(lf, "ry", "dist", lambda t: _lift_ry(lift_dist(t), off_dist(t)) - r1, ds)
    A.turn(lf, (0, 1, 0))
    A.pin("DI_LiftPivot", .14, (pv[0], 12.19, pv[2]), (pv[0], 12.985, pv[2]), through=(lev, lf), parent=lev, ch=.01)
    A.joint(lf, lev, pv, "抬升片支軸")
    A.touch("DI_Lift", "MG_Matrix", "擱架托住字模、唇貼著字模側面", .10)
    A.spring("DI_LiftSpring", lev, pt(8.52, Y0, z + .5), lf, (8.171, Y0, pv[2] + .5), .2028, .016, 11, {"cam": cs, "dist": ds}, ends="closed")
    # 回位彈簧 10：把滾子拉向凸輪面
    q0, q1 = pt(4.97, 13.31, 71.82), np.array((6.55, 13.31, 71.82))
    A.fuse("DI_BoxBack", g.box(6.42, 6.68, PB[1] - .03, 13.42, 71.55, 71.68), g.cyl((6.55, 13.31, 71.6), (6.55, 13.31, 71.95), .045, 14))
    _hooked(A, "DI_LiftReturnSpring", clev, q0, .045, "DI_BoxBack", q1, .048, .25, .03, 36, {"dist": ds})


# ── 推桿組：凸輪 2 → 從動件 81 → 安全壓簧 83 → 長桿 85 → 連桿 87、86 → 滑座 ─────
YB = 11.325                     # 滑座、連桿的中心面 Y
NECK = .1535                    # 滑桿右端細頸的半徑：套得進墊圈 D-2463 的 .3125 孔
Q0 = (-3.38, 72.75)           # 連桿銷在滑座左端吊耳上的位置 (X, Z)：照片中連桿只在導軌左端，不經過第二升降長桿的平面 B


def _pin(h):
    """長桿上端離鉛垂線 h 時，上端銷的 (X, Z)，設計座標。"""
    return dx(K.SH.HUB[0] + h), K.SH.HUB[1] + math.sqrt(K.SH.LEVER ** 2 - h * h) - S[2]


@lru_cache(None)
def _swing(x):
    """推片位移 x 時長桿上端離鉛垂線的 h：連桿兩銷的孔距固定（保險彈簧平常不動作），和 kin.SH.angle_x 只差 .01 度左右。"""
    c = K.SH.STROKE / 2
    D0, h = math.dist(_pin(c), Q0), c + x
    for _ in range(12):
        p = _pin(h)
        h += math.dist(p, (Q0[0] + x, Q0[1])) - D0      # 連桿接近水平：孔距差多少，h 就移多少
    return h


def _top(x):
    """推片位移 x 時長桿上端銷的 (X, Z)，設計座標。"""
    return _pin(_swing(x))


def _angle(x):
    """推片位移 x → 長桿轉角（相對正常位置）。"""
    return math.degrees(math.asin(_swing(x) / K.SH.LEVER) - math.asin(_swing(0.0) / K.SH.LEVER))


def _phi(x):
    """連桿（長桿上端 → 滑座銷）的方向，換成 ry（度）。"""
    tx, tz = _top(x)
    return -math.degrees(math.atan2(Q0[1] - tz, Q0[0] + x - tx))


def shift_knots():
    """推桿組在主凸輪段的取樣角；整行頂到軌肩而停住的那一刻要單獨取樣。"""
    stop = W.push_kinks(W.ORDER[0])[-1]
    return np.unique(np.concatenate([[0, 360, K.SH.PUSH, stop - .02, stop, stop + .02], np.arange(K.moves("shifter")[0][0] - 2, CAM_END + 2.1, .5)]))


def _shift_drive(A, it, ch, f, ds):
    """推片位移 x → 通道值：cam 段照 kin.SH.x，dist 段照 path.pusher 接下去。"""
    cs = shift_knots()
    x1 = K.SH.x(360)
    A.drive(it, ch, "cam", lambda c: f(K.SH.x(c)), cs)
    A.drive(it, ch, "dist", lambda t: f(W.pusher(t) - K.SH.X_HOME) - f(x1), ds)


# 移位桿轉軸的後軸承座（世界座標）：座面 z、軸承 y、底腳 (x0, x1, y0, y1)、螺絲 (x, y)。圖上被機架擋住，外形為推定 C（S025）
BEAR = dict(z=32.62, y=(12.32, 13.10), foot=(-15.42, -14.00, 12.32, 13.74), screws=((-15.14, 13.44), (-14.24, 13.44)))
SHIFT_SPR = (-14.24, 14.30)                     # 長彈簧所在的 X、Y
SHIFT_PLATE = 0.0                               # 從動件受壓板的左面離圓頭中心的 X：板與螺栓都要留在凸輪 3 的扇形齒（X −12.65）左邊


def _shifter(A):
    ds, _ = lift_knots()
    W3 = A.raw                      # 長桿一端屬於主凸輪軸那一群：用世界座標
    # 導軌：鎖在梁前面，底面開 T 槽，右端封住當止動
    rail = g.cut(g.box(-6.8, 7.20, 10.95, 11.747, 74.75, 75.70), g.box(-7, 7.05, YB - .225, YB + .225, 74.95, 75.30),
                 g.box(-7, 7.05, YB - .12, YB + .12, 74.6, 75.0))
    gd = A.add("DI_ShifterGuide", rail, at=(0, YB, 75.1), bevel=0)
    for x in (4.35, 5.05, 6.05, 6.90):
        A.screw("DI_Screw", .25, 1.25, (x, 10.95, 75.50), (0, 1, 0), through=[gd], into="DI_Beam")
    # 滑座：T 形塊、往下的吊臂，鉤過分類箱底再往上成為推片
    # 吊臂直下，走在第二升降板 28 前緣（世界 Y 6.20）與上導座（5.83）的前面
    hook = g.thick([(YB, 75.0), (YB, 70.80), (12.78, 70.80)], .22, cap="flat")
    xp = dx(K.SH.X_HOME)
    x0 = Q0[0] - .30
    s = [g.box(x0, 7.045, YB - .22, YB + .22, 74.96, 75.29), g.box(x0, 7.045, YB - .115, YB + .115, 74.72, 75.0),
         g.ex("y", g.hull_circles([(*Q0, .24), (Q0[0], 74.6, .24)]), YB - .115, YB + .115), _yz(hook, 6.15, 6.65), g.box(6.15, 6.65, 12.42, 12.78, 70.70, 71.60),
         g.box(6.15, xp, 12.42, 12.78, 71.33, 72.15)]
    sl = A.add("DI_ShifterSlide", g.union(*s), at=(xp, Y0, ZB), bevel=0)
    _shift_drive(A, sl, "x", lambda x: x, ds)
    A.touch("DI_ShifterSlide", "MG_Matrix", "推片推著隊伍左端的字模", .02)
    # 長桿
    hx, hz = K.SH.HUB
    r0 = math.degrees(math.asin(K.SH.STROKE / 2 / K.SH.LEVER))
    yl = K.SH.NOSE_Y + .85
    tx, tz = _top(0.0)

    def on(d, w=0.0):               # 長桿中心線上離轂心 d 處
        a = math.radians(r0)
        return hx + d * math.sin(a) + w * math.cos(a), hz + d * math.cos(a) - w * math.sin(a)
    L = K.SH.LEVER
    # 下段往右彎開：長桿擺到左端時要讓過凸輪 1 的右面
    yt = YB + .525 + S[1]           # 長桿 85 的平面跟著分類器；臂 84 與從動件在凸輪那一群，兩者由同一根轉軸相連
    s = [g.ex("y", g.hull_circles([(*on(d0, w0), q0), (*on(d1, w1), q1)]), yt - .20, yt + .20)
         for d0, w0, q0, d1, w1, q1 in ((0, 0, .50, 3.05, .35, .32), (3.05, .35, .32, 7.2, .52, .36), (7.2, .52, .36, L, 0, .30))]
    lev = W3.add("DI_ShifterLever", g.union(*s, g.cyl((hx, yt - .40, hz), (hx, yt + .55, hz), .62, 40)), at=(hx, yt, hz), parent="DI_ShifterShaft", bevel=0)
    bx, bz = on(3.05)
    xc = bx - .60                       # 從動件壓簧的杯座：往左鼓出，彈簧大半在杯裡（右邊有凸輪 3 的輪緣，受壓板不能再往右）
    s = [g.ex("y", g.hull_circles([(hx, hz, .50), (*on(3.05, .35), .32)]), yl - .20, yl + .20),
         g.cyl((hx, yl - .40, hz), (hx, yl + .40, hz), .62, 40), g.cyl((xc, yl, bz), (bx + .32, yl, bz), .54, 40),
         g.cyl((hx + .45, yl, hz + .80), (hx + .45, SHIFT_SPR[1] + .16, hz + .80), .16, 20), g.box(hx + .28, hx + .42, SHIFT_SPR[1] - .20, SHIFT_SPR[1] + .16, hz - .02, hz + .90),
         g.cyl((hx + .30, SHIFT_SPR[1], hz + .10), (SHIFT_SPR[0] + .11, SHIFT_SPR[1], hz + .10), .11, 24)]        # 拉簧掛柱朝右：彈簧鉤可由柱端脫下
    arm = W3.add("DI_ShifterArm", g.cut(g.union(*s), g.cyl((xc + .14, yl, bz), (bx + 1.2, yl, bz), .43, 40)), at=(hx, yl, hz), bevel=0)
    # 軸的前端架在模具齒輪臂的立耳（CA.SHIFT_EAR，孔由 06 開），後端架在左支架頂上的軸承座；軸承座可拆，整組才能往後退出立耳
    sb = BEAR["z"]
    pd = W3.add("DI_ShifterBearing", g.union(g.ex("y", g.hull_circles([(hx, hz, .54), (hx - .10, sb + .30, .27), (-14.40, sb + .30, .27)]), *BEAR["y"]),
                                             g.box(*BEAR["foot"][:4], sb + .001, sb + .36)), at=(hx, sum(BEAR["y"]) / 2, hz), parent="FR_CamBracketL", mat="CastIronPaint", bevel=0)
    x0, x1, y0, y1 = BEAR["foot"][:4]
    W3.cut(pd, g.box(-17, -12, 10, 15, sb - 1, sb + .001))
    W3.pad("FR_CamBracketL", ((x0 + x1) / 2, (y0 + y1) / 2, sb), (0, 0, 1), (x1 - x0 + .06, y1 - y0 + .06), .60, sides=(1, 0, 0))
    for x, y in BEAR["screws"]:
        W3.screw("DI_ShifterBearingScrew", .3125, 1.0, (x, y, sb + .36), (0, 0, -1), "fil", through=[pd], into="FR_CamBracketL", parent=pd, hd=.42, hh=.19)
    sft = W3.pin("DI_ShifterShaft", .75, (hx, CA.SHIFT_EAR["y"][0] - .05, hz), (hx, BEAR["y"][1] + .05, hz), through=("CA_MoldGearArm", pd, lev, arm, "DI_ShifterRider"), parent=pd)
    _shift_drive(A, sft, "rz", _angle, ds)
    A.turn(sft, (0, 1, 0))
    for y in (yt + .37, yl - .30):                      # 錐銷：長桿、臂與軸一起轉
        W3.pin("DI_ShifterPin", .1875, (hx - .66, y, hz), (hx + .66, y, hz), through=(sft, lev if y < yl - .5 else arm), parent=sft, fit=.004)
    W3.oil("CA_MoldGearArm", (hx, sum(CA.SHIFT_EAR["y"]) / 2, hz + CA.SHIFT_EAR["r"]), (0, 0, 1), depth=.60)        # 軸的兩端各一（潤滑手冊 28）
    W3.oil(pd, (hx, sum(BEAR["y"]) / 2, hz + .54), (0, 0, 1), depth=.30)
    # 從動件 81：同一根軸，圓頭騎在凸輪 2 上；上端的角頂著安全壓簧
    nx, nz = K.SH.NOSE
    ya, yb = K.SH.NOSE_Y - .40, K.SH.NOSE_Y + .40
    # 本體由轂直上再往右，走在凸輪 2 的上方（右緣 X −14.6 以左、底 Z 36.1 以上），只有圓頭往下碰到凸輪
    xr = nx + SHIFT_PLATE
    s = [g.cyl((hx, ya, hz), (hx, yb, hz), .58, 40), g.ex("y", g.hull_circles([(hx, hz + .1, .42), (hx + .15, nz + .47, .30)]), ya + .1, yb - .1),
         g.ex("y", g.hull_circles([(hx + .15, nz + .47, .30), (nx, nz + .47, .27)]), ya + .102, yb - .102),
         g.sphere((nx, K.SH.NOSE_Y, nz), K.SH.NOSE_R, 56), g.box(nx - .1, xr + .21, ya + .104, yb - .104, nz + .50, nz + .92),
         g.box(xr, xr + .22, ya + .1, yl + .45, nz + .49, bz + .45)]
    rd = W3.add("DI_ShifterRider", g.union(*s), at=(nx, K.SH.NOSE_Y, nz), parent=arm, bevel=0)
    W3.cam(2, "DR_Cam02Shifter", rd, K.SH.NOSE_R)
    W3.screw("DI_Screw", .375, xr + .235 - xc, (xc - .001, yl, bz), (1, 0, 0), "hex", through=[arm, rd], parent=arm)
    # 壓簧 B-75：自由長 3 27/32、15 圈、線徑 .135（實長 2.03）；裝好 2.15，不可再短
    W3.spring("DI_ShifterRiderSpring", arm, (xc + .14, yl, bz), rd, (xr, yl, bz), .6775, .135, 13, {}, ends="closed")
    # 拉簧 B-79：把長桿往右拉，推片因此把字模推進分類箱
    xs = {"cam": shift_knots(), "dist": ds}
    # 彈簧在左支架的內側（EP5 3c、21b）：3/8 × 1 1/4 六角螺絲由外側鎖穿腹板，露在內側的一段車細了掛鉤；彈簧與腹板內面之間清出一條槽
    xq, yq = SHIFT_SPR
    zq, xw = 24.50, -15.40
    W3.cut("FR_CamBracketL", g.box(-14.76, -13.6, yq - .42, yq + .42, zq - .50, 36))
    sq = W3.screw("DI_ShifterSpringScrew", .375, 1.25, (xw - .02, yq, zq), (1, 0, 0), "hex", through=(), into="FR_CamBracketL", parent="FR_CamBracketL", spot=.3)
    W3.cut(sq, g.cut(g.cyl((-14.60, yq, zq), (-13.9, yq, zq), .30, 32), g.cyl((-14.7, yq, zq), (-13.8, yq, zq), .11, 32)))
    sp = _hooked(W3, "DI_ShifterSpring", arm, np.array((xq, yq, hz + .10)), .113, sq, np.array((xq, yq, zq)), .113, .60, .09, 60, xs)
    W3.after(sp, sq)
    W3.route(sp, [(.24, 0, 0), (0, 0, 1)])
    W3.unit("移位桿轉軸", [pd], [(0, 1.35, 0), (0, 0, 1)])
    # 連桿 87（桿）與 86（帶兩個軸承、緩衝彈簧）：先畫成水平，再轉到位
    ph = _phi(0.0)
    c = np.array((Q0[0], YB, Q0[1]))
    D0 = math.hypot(Q0[0] - tx, Q0[1] - tz)
    e1 = D0 - 1.10                  # 右段（帶兩個軸承）左端軸承的位置

    def seg(a, b, r, bore=0.0, n=28):
        return g.cyl((Q0[0] - b, YB, Q0[1]), (Q0[0] - a, YB, Q0[1]), r, n, bore=bore)

    def box(a, b, y0, y1, z0, z1):
        return g.box(Q0[0] - b, Q0[0] - a, YB + y0, YB + y1, Q0[1] + z0, Q0[1] + z1)
    s = [g.cut(g.union(g.cyl((Q0[0], YB - .27, Q0[1]), (Q0[0], YB + .27, Q0[1]), .20, 28), box(0, 1.2, -.27, .27, -.18, .18)), box(-.3, .52, -.122, .122, -.3, .3)),
         seg(1.1, 1.75, .27), seg(e1, e1 + .5, .27), box(1.45, e1 + .45, -.14, .14, -.38, -.245)]
    lk = g.cut(g.union(*s), seg(1.40, D0, NECK + .003, n=32), seg(1.80, D0, .1905, n=32))      # 右軸承配滑桿的細頸
    lk = A.add("DI_ShifterLink", lk.rot("y", ph, c), at=c, bevel=0)
    _shift_drive(A, lk, "ry", lambda x: _phi(x) - ph, ds)
    A.turn(lk, (0, 1, 0))
    # 滑桿 B-634 是一根直桿，右端車成細頸；彈簧頂著墊圈 D-2463（孔 .3125、外徑 31/64、厚 3/32，C51-2 p.279、409），
    # 墊圈由開口銷 E-42 擋住。拔掉開口銷，滑桿就由左端抽出
    s = [seg(1.45, 2.02, NECK), seg(2.0, e1 + .05, .180), seg(e1 + .03, D0 - .15, .1875), g.cyl((Q0[0] - D0, YB - .19, Q0[1]), (Q0[0] - D0, YB + .19, Q0[1]), .27, 28)]
    c2 = np.array((tx, YB, tz))
    rod = A.add("DI_ShifterRod", g.union(*s).rot("y", ph, c), at=c2, bevel=0)
    _shift_drive(A, rod, "ry", lambda x: _phi(x) - ph - _angle(x), ds)
    A.turn(rod, (0, 1, 0))
    e = (c2 - c) / D0
    A.route(rod, [tuple(e * 9)])                        # 連桿是斜的：沿自己的軸線抽出
    A.add("DI_ShifterWasher", seg(1.90, 1.90 + 3 / 32, 31 / 128, bore=.3125 / 2).rot("y", ph, c), at=c + e * 1.947, parent=rod, bevel=0)
    q = c + e * 1.852                                   # E-42：3/32
    A.pin("DI_ShifterCotter", 3 / 32, q - (0, .232, 0), q + (0, .232, 0), through=(rod,), parent=rod, ch=.01)
    A.spring("DI_ShifterLinkSpring", rod, c + e * 1.996, lk, c + e * e1, .425, .044, 44, {}, ends="closed")
    A.pin("DI_ShifterPin", .25, c - (0, .28, 0), c + (0, .28, 0), through=(sl, lk), parent=sl)
    A.pin("DI_ShifterPin", .25, c2 - (0, .20, 0), c2 + (0, .76, 0), through=(lev, rod), parent=lev)
    A.joint(lk, sl, c, "推桿連桿右端")
    A.joint(rod, lev, c2, "推桿連桿左端")
    A.joint(lk, rod, c2, "保險連桿平常不伸縮")


# ── 槽道入口（C51 p.334–339） ────────────────────────────────────
Z_PLATE = 72.42                 # 隔片板與鎖條的頂：後螺桿下緣（72.49）之下
Z_PART = ZH - .043             # 隔片頂：比掛著的字模底低 .043（GM4）
X_SIDE = ((8.975, 9.085),(32.135, 32.245))     # 左、右側板
BEND_GAP, BEND_L = .018, (3.40, 3.60)          # 隔片與字模掃過範圍希望留的側隙；扳彎段離下端的距離（由全量到零；隔片頂在 3.375，所以全長都是全量）
GAP_MIN = .010                                 # 窄槽放不下兩邊各 BEND_GAP 時，容許的最小側隙
RAIL = (.56, .75)                              # 入口框的橫軌、側板與肋的背面離後壁的距離
RIB_X = (12.92, 16.77, 20.61, 24.46, 28.30)    # 弧形肋：Fig. 11 左端的間距約 3.8 吋
HINGE = (6.20, 65.30)                          # 入口框鉸銷（世界 Y, Z）：Fig. 6 × Fig. 11 交會 (33.95, 6.20, 65.30) B
LEG_L, LEG_R = (8.60, 8.79), (32.22, 32.62)    # 框左、右腿的 X：都在字模庫（X 8.80–32.17）外側
STOP, LATCH, STOP_Z = (6.30, 66.45), (5.35, 65.75), 66.0        # 鎖扣止動柱、鎖扣樞軸 (Y, Z)、調整螺絲高 C（S039）
SPR_X, SPR = 6.72, ((7.20, 68.35), (3.17, 67.30))               # 入口彈簧所在平面、框上的柱與拱架鉤 (Y, Z)：Fig. 11 左側；長 4 1/8（EP5 41b） C


def _disjoint(ms):
    """互不相連的實體併成一個網格（不做布林）。"""
    v, f, n = [], [], 0
    for m in ms:
        v.append(m.v)
        f += [tuple(i + n for i in p) for p in m.f]
        n += len(m.v)
    return g.Mesh(np.vstack(v), f)


def _part_x(c):
    """第 c 片隔片的 X：由分類器軌的切斷處挪到入口上段兩個鄰槽的正中間。

    往右最多挪到字模落到隔片頂（低 .043）時被螺桿帶過的距離，再留 .003；往左不受限制。隔片本身在 −.021 到 −.001，所以加 .011。
    """
    x = M.drop_x(c)
    if not c:                               # 第一片緊鄰左側板，不挪
        return dx(x)
    a = W.top_x(c - 1)
    b = W.top_x(c) if c < P.CH_N else 2 * a - W.top_x(c - 2)        # 最後一片：右邊沒有槽，照最後一格的槽距外推
    want = (a + b) / 2 + .011 - x
    lim = W.SCREW_V * math.sqrt(2 * .043 / 386.1) - .003
    return dx(x) + min(want, lim)
ENV_D = np.arange(0, 3.71, .05)             # 離隔片下端的距離（沿壁）


@lru_cache(None)
def _swept(ch):
    """槽道 ch 的字模轉斜進庫時，在離隔片下端 ENV_D 各處掃過的最左、最右 X（設計座標）。姿態的算式與 path.dist_pose 相同。"""
    lw, _, u = _walls()
    er, w = P.ear_t(ch), P.mat_w(ch)
    top, x0 = W.top_x(ch), M.drop_x(ch) + w - er / 2         # 對準槽道後、剛失去支撐時的 X
    xr = top

    def pt(q):
        p, _ = W.IN.at(q)
        return np.array([W.ch_x(ch, P.MAG_L + W.IN_MOUTH - q) if q > W.IN_MOUTH - W.EXIT_UP[1] else xr, p[0], p[1]])
    # 字模的右面 x＝0、左面 x＝−w；側視範圍取字模的輪廓
    v = matrix_side(ch)
    lo, hi = np.full(len(ENV_D), 99.0), np.full(len(ENV_D), -99.0)
    t = np.array((-u[-1][1], u[-1][0]))
    fall = np.linspace(0, .1, 21)
    for s in sorted({*np.linspace(max(0.0, W.IN_MOUTH - 4.4), W.IN_MOUTH + 1.2, 141), *fall}):
        # 剛落下時還被螺桿往右帶：用自由落體的時間（最短）算，得到最靠左的位置
        xr = min(top, x0 + W.SCREW_V * math.sqrt(2 * s / 386.1))
        p, R = W.guided(pt, s, -er / 2)
        for x, out, f in ((0.0, hi, np.maximum), (-w, lo, np.minimum)):
            q = np.column_stack([np.full(len(v), x), v]) @ R.T + p - S
            D = (q[:, 1:] - lw[-1]) @ t
            for i, d in enumerate(ENV_D):
                ok = (np.abs(D - d) < .08) & (D > -.03) & (q[:, 2] < Z_PART + .005)       # 隔片頂以上的不算
                if ok.any():
                    out[i] = f(out[i], f.reduce(q[ok, 0]))
    return lo, hi


@lru_cache(None)
def matrix_side(ch):
    """字模側面輪廓內的取樣點 (Y, Z)：由網格頂點加上邊的分點。"""
    m = M.matrix_mesh(ch, text=False)
    v = m.v[:, 1:]
    e = {(a, b) for p in m.f for a, b in zip(p, (*p[1:], p[0])) if a < b}
    e = np.array(sorted(e))
    return np.unique(np.round(np.concatenate([v[e[:, 0]] * (1 - k) + v[e[:, 1]] * k for k in np.linspace(0, 1, 6)]), 2), axis=0)
KIND = {**{k: "DI_PartitionCrimped" for k in (*range(1, 15), *range(19, 30), *range(34, 61))}, **{k: "DI_PartitionLugAsm" for k in range(15, 19)}}


def _walls():
    """導槽後壁、前壁（設計座標 Y、Z）與由前指向後的單位向量；由 path.channel_walls 決定。"""
    lw, rw = (np.asarray(q, float) - S[1:] for q in W.channel_walls())
    u = lw - rw
    return lw, rw, u / np.linalg.norm(u, axis=1, keepdims=True)


def _slices(m, o, t, ds):
    """用垂直於 t 的平面（離 o 的距離 ds，YZ 平面內）把網格的面切成橫條：之後沿 t 扳彎時，面才會跟著彎。"""
    import bmesh
    import bpy
    me = g.to_bmesh_data(m)
    b = bmesh.new()
    b.from_mesh(me)
    for d in ds:
        q = o + t * d
        bmesh.ops.bisect_plane(b, geom=[*b.verts, *b.edges, *b.faces], dist=1e-5, plane_co=(0, *q), plane_no=(0, *t))
    b.to_mesh(me)
    b.free()
    out = g.from_bmesh_data(me)
    bpy.data.meshes.remove(me)
    return out


# ── 槽道入口托架（EP31 Fig. 6 的 5 號）：世界座標 ─────────────────
# 外形由 Fig. 6 在 X 33.7 平面量得，螺絲、鉸圓頭、托盤托架的位置由 Fig. 6 × Fig. 11 交會（殘差 ≤ .16 吋）。拱架右腿畫回 Fig. 6 相差 .13 吋 B
X_MID = (X_SIDE[0][0] + X_SIDE[1][1]) / 2       # 左右對稱面
E_PLATE = (32.95, 33.30)                        # 右側板的 X；左側對稱
E_SEAT = .55                                    # 拱架腿外板厚：法蘭貼它的內面
E_OUT = [(1.65, 58.25), (3.00, 58.25), (3.52, 57.73), (4.54, 56.81), (5.36, 57.29), (5.79, 57.14), (6.67, 56.07), (7.11, 55.68), (11.00, 58.92),
         (10.05, 60.32), (10.29, 60.70), (10.23, 61.25), (9.42, 62.19), (9.32, 62.52), (8.10, 63.49), (8.28, 64.02), (7.45, 64.55), (5.72, 64.55),
         (5.72, 66.50), (4.60, 66.55), (4.10, 67.30), (3.50, 67.30), (3.10, 66.45), (1.65, 66.45)]
E_WIN1 = [(4.35, 62.30), (4.55, 63.10), (5.41, 63.75), (6.05, 63.50), (6.95, 62.40), (6.30, 61.65), (5.20, 61.30), (4.40, 61.30)]
E_WIN2 = [(7.49, 60.84), (7.97, 61.14), (8.61, 60.34), (8.58, 59.99), (7.41, 59.03), (6.85, 59.69)]
E_POCKET = [(8.25, 61.30), (9.30, 62.00), (9.75, 61.05), (9.05, 60.50)]
E_HINGE = [(6.30, 64.20), (7.28, 64.85), (8.25, 64.10), (7.30, 62.95), (6.25, 63.88)]                   # 鉸座板 I-5824
E_BLOCKS = (([(7.15, 62.20), (8.05, 63.38), (9.30, 62.45), (8.30, 61.45), (7.55, 61.70)], ((7.58, 62.19), (8.80, 62.46))),
            ([(4.14, 59.91), (5.55, 60.75), (5.95, 60.33), (4.95, 58.91)], ((5.25, 60.35), (4.96, 59.45))))   # 定位塊 I-3294 與螺絲
E_FIX = dict(R=(((2.08, 65.35), (.27, 57.97)), ((.10, 66.36), (2.27, 59.00))),                            # 右：螺絲（3/4、1 1/8）、定位銷，Fig. 6
             L=((FR.LEG_HOLES[1][0], FR.LEG_HOLES[3][0]), (FR.LEG_PLUGS[0][0], FR.LEG_PLUGS[1][0])))      # 左：拱架左腿外板上同一組孔（Fig. 10）
OPL = (6.02, 60.96)                             # 操作桿 4 的樞軸 (Y, Z)
EYE_X = {1: 33.28, -1: 33.445}                  # 鉸眼外端面（右側座標）：左框腿緊貼字模庫，63/64 吋的銷要由更外面插入，才不會碰到庫
TB_X = 33.86                                   # 托盤托架的座面 X；左側對稱


def _mx(x, sd):
    """右側的 X → 指定側（sd ＝ 1 右、−1 左）。"""
    return x if sd > 0 else 2 * X_MID - x


def _bracket_e(W3, sd):
    """槽道入口托架：法蘭在拱架腿外板的內面（每側 3/8 圓柱頭 1 1/8、3/4 各一，5/16 × 1 1/4 銷兩支，EP5 26a），側板往後伸到托盤。

    傳回（托架, 鉸座）。左腿外板離字模庫較遠，法蘭與側板之間由一片往內的腹板相連；左側板是整片厚板，沒有窗（實機左側照，第 2 輪比對 #15）。
    """
    def ex(poly, a, b, **kw):
        return g.ex("x", poly, *sorted((_mx(a, sd), _mx(b, sd))), **kw)

    def cy(p, r, a, b, **kw):
        return g.cyl((_mx(a, sd), *p), (_mx(b, sd), *p), r, **kw)
    out = _mx(FR.LEG_XO[1], sd) if sd > 0 else FR.LEG_XO[0]
    seat = out - sd * E_SEAT                            # 腿外板的內面
    sc, dw = E_FIX["R" if sd > 0 else "L"]
    zl, zh = min(q[1] for q in sc) - .30, max(q[1] for q in dw) + .42
    xf = seat - sd * .60                                # 法蘭的內面（螺絲頭這一側）
    fl = g.fillet([(-.34, zl), (2.55, zl), (2.55, zh), (-.34, zh)], .30)
    win = g.fillet([(.55, zl + 1.0), (1.60, zl + 1.0), (1.60, zh - 1.9), (.55, zh - 1.9)], .25)
    s = [g.ex("x", fl, *sorted((xf, seat - sd * .0015)), holes=[]),
         ex(g.fillet(E_OUT, .16), *E_PLATE),
         ex([(3.48, 62.6), (3.98, 62.9), (3.98, 66.9), (3.48, 66.9)], E_PLATE[1] - .01, 33.68),            # 腿後面那道直肋
         ex(g.fillet([_at_tray(-1.95, 1.90), _at_tray(-1.95, 2.62), _at_tray(.02, 2.62), _at_tray(.02, 1.90)], .08), E_PLATE[1] - .01, TB_X)]      # 托盤托架的座
    if sd < 0:                                          # 往內的腹板；螺絲頭處開缺口
        s.append(g.box(seat, _mx(E_PLATE[0], sd), 1.65, 2.13, 58.30, 65.55))
    else:
        s += [cy(OPL, .36, E_PLATE[1] - .01, 34.16)]                                                     # 操作桿 4 的座
        s += [g.box(LEG_R[0] + .02, E_PLATE[0] + .01, 4.95, 5.35, STOP_Z - .25, STOP_Z + .25)]             # 調整螺絲的耳
    body = g.cut(g.union(*s), g.ex("x", win, *sorted((xf - sd, seat + sd * .1))))
    if sd > 0:
        body = g.cut(body, *[ex(g.fillet(w, .12), 32, 35) for w in (E_WIN1, E_WIN2)], ex(g.fillet(E_POCKET, .12), E_PLATE[1] - .20, 35))
    if sd < 0:
        body = g.cut(body, *[g.cyl((xf, *q), (_mx(E_PLATE[0], sd) + .1, *q), .34, 28) for q in sc if q[1] > 60])
    br = W3.add("DI_EntranceBracket", body, (_mx(33.1, sd), 5.0, 61.0), parent="FR_Arch", mat="CastIronPaint", bevel=0)
    # 拱架上的加工面：外板內面，把鑄造圓角銑掉（剩壁厚 .55）
    W3.cut("FR_Arch", g.box(*sorted((seat, seat - sd * 1.05)), -.62, 2.60, zl - .05, zh + .08))
    for q, L, st in ((sc[1], 1.125, 0.0), (sc[0], .75, .25)):
        b = W3.screw("DI_EntranceBracketScrew", .375, L, (xf, *q), (sd, 0, 0), "fil", through=[br], into="FR_Arch", parent="FR_Arch", seat=st, hd=.54, hh=.22)
        W3.route(b, [(-sd * 6, 0, 0), (0, 1, 0)])       # 往內退出後，由兩腿之間往後拿走
    for q in dw:
        W3.pin("DI_EntranceDowel", .3125, (out, *q), (out - sd * 1.25, *q), through=("FR_Arch", br), parent="FR_Arch", fit=.001)
    # 鉸座：板鎖在側板外面（兩支 1/4-24 × 15/32，附墊圈），頸部往內折成鉸眼
    a, b = E_PLATE[1] + .0015, E_PLATE[1] + .19
    m = g.union(ex(g.fillet(E_HINGE, .10), a, b), ex(g.hull_circles([(6.62, 64.72, .14), (6.95, 64.70, .14)]), 33.05, b), ex(g.hull_circles([(*HINGE, .30), (6.70, 64.80, .16)]), 33.05, 33.28),
                cy(HINGE, .40, 32.72, EYE_X[sd], n=36), g.cyl((_mx(33.0, sd), HINGE[0], HINGE[1]), (_mx(33.0, sd), HINGE[0] + .48, HINGE[1]), .16, 24))
    hb = W3.add("DI_EntranceHingeBracket", m, (_mx(33.4, sd), 7.2, 64.0), parent=br, mat="CastIronPaint", bevel=0)
    for q in ((6.80, 64.05), (7.83, 63.80)):
        W3.add("DI_EntranceWasher", g.cyl((0, 0, .001), (0, 0, .0635), 13 / 64, 28, bore=.1285), (_mx(b, sd), *q), g.basis((sd, 0, 0)), hb, local=True, bevel=0)      # I-5877
        W3.screw("DI_EntranceHingeScrew", .25, 15 / 32, (_mx(b + .0645, sd), *q), (-sd, 0, 0), "fil", through=[hb], into=br, parent=hb, hd=.38, hh=.13)
    for poly, qs in E_BLOCKS:
        bk = W3.add("DI_EntranceBlock", ex(g.fillet(poly, .05), E_PLATE[1] + .0015, E_PLATE[1] + .32), (_mx(33.45, sd), *np.mean(poly, 0)), parent=br, bevel=.01)
        for q in qs:
            W3.screw("DI_EntranceBlockScrew", .164, .5, (_mx(E_PLATE[1] + .32, sd), *q), (-sd, 0, 0), "fil", through=[bk], into=br, parent=bk, seat=.10, hd=.27)
        if poly is E_BLOCKS[0][0]:                      # 鉸座的調整螺絲 B-471、螺帽 D-802：旋在上定位塊裡，頭頂住鉸座板的下緣（Fig. 6 兩塊板之間看得到螺絲頭）
            p, q = np.array(poly[1]), np.array(poly[0])
            t = (q - p) / np.linalg.norm(q - p)
            d = np.array((-t[1], t[0]))
            d = d if d @ (np.array(E_HINGE[2]) - p) > 0 else -d
            gap = float(d @ (np.array(E_HINGE[2]) - p))
            e = p + t * .24
            at = lambda s: np.array((_mx(33.487, sd), *(e + d * s)))
            W3.screw("DI_HingeAdjustScrew", .164, .875, at(gap - .103), (0, *-d), "fil", into=bk, parent=bk, hd=.26, hh=.10)
            DR.nut(W3, "DI_HingeAdjustNut", at(.001), (0, *d), 5 / 16, .125, .082, bk)
    return br, hb


def _hinge_pin(W3, hb, fr, sd):
    """鉸銷 I-5870（右，長 1 3/64）、I-5869（左，長 63/64）：直徑 3/8、有大圓頭；鉸座上的止付螺絲 H-144 頂住（EP5 41a）。"""
    L = 1 + 3 / 64 if sd > 0 else 63 / 64
    p = np.array((_mx(EYE_X[sd] + .0015, sd), *HINGE))
    n = np.array((-sd, 0, 0))
    c = EYE_X[sd] + .0015 - 33.0                        # 頭下的環槽：止付螺絲頂在槽底（圖版 I-5869、I-5870）
    it = W3.add("DI_EntrancePin", g.turned(p, n, [(-.11, .39), (-.09, .45), (0, .45), (0, .1875), (c - .09, .1875), (c - .09, .150), (c + .09, .150), (c + .09, .1875), (L - .02, .1875), (L, .1675)], 32), p, parent=hb, bevel=0)
    W3.cut(hb, g.hole(p - n * .1, p + n * .8, .1895, 32))
    W3.cut(fr, g.hole(p + n * .5, p + n * 1.3, .1905, 32))
    W3.screw("DI_Screw", .164, .3125, (_mx(33.0, sd), HINGE[0] + .151 + .3125, HINGE[1]), (0, -1, 0), "set", into=hb, parent=hb)
    return it


# ── 螺桿護罩的操作桿組（Fig. 6 的 3、4、6、23；C51-2 p.316–317） ───
def _guard_levers(W3, br):
    """護板軸 13 → 桿 23 → 連桿 6 → 桿 4 → 桿 3 → 護罩右臂。示範不換庫，整組停在工作位置，沒有掛驅動。"""
    # 桿 3：平桿，以一支肩螺絲鎖在右托架外面（EP31 步驟 117）；上端的螺絲 E-2592 對著護罩臂的銷，下端的調整螺絲對著桿 4 的靴
    xa, xb = E_PLATE[1] + .015, E_PLATE[1] + .14
    ya = GUARD_PIN[0] - .09375 - .010 - 31 / 32         # 平常間隙約 .010（WT p.61）
    m = g.union(g.ex("x", g.thick([(4.02, GUARD_PIN[1]), (4.13, 70.30), (4.28, 68.0), (4.38, 66.20), (4.27, 64.0), (4.27, 62.55)], .46, .6), xa, xb),
                g.box(xa - .07, xb + .07, 3.86, 4.18, GUARD_PIN[1] - .17, GUARD_PIN[1] + .17), g.box(xa, 33.90, 4.10, 4.44, 62.32, 62.78))
    lv = W3.add("DI_GuardLever", m, (xb, 4.38, 66.20), parent=br, bevel=0)
    W3.screw("DI_Screw", .3125, .44, (xb + .002, 4.38, 66.20), (-1, 0, 0), "fil", through=[lv], into=br, parent=br, hd=.44, hh=.09)
    W3.screw("DI_GuardAdjustScrew", .19, 31 / 32, ((xa + xb) / 2, ya, GUARD_PIN[1]), (0, 1, 0), "hex", into=lv, parent=lv, hd=.31, hh=.12)
    W3.screw("DI_Screw", .25, .875, (33.70, SHOE_Y - .002 - .875, 62.55), (0, 1, 0), "set", into=lv, parent=lv)
    # 桿 4 G-4634（含靴 G-4625）與柱 G-4622
    x0, x1 = 34.18, 34.34
    m = g.union(g.ex("x", g.hull_circles([(*OPL, .42), (*LINK[0], .34)]), x0, x1), g.ex("x", g.hull_circles([(*OPL, .39), (5.30, 62.30, .24)]), x0 + .004, x1 - .004),
                g.cyl((x0 - .005, *OPL), (x1 + .02, *OPL), .45, 32), g.box(33.52, x1, SHOE_Y, 5.45, 62.20, 62.84))
    l4 = W3.add("DI_GuardLeverUpper", m, (x0, *OPL), parent=br, bevel=0)
    st = g.turned((x0 - .012, *OPL), (1, 0, 0), [(-1.00, .1675), (-.98, .1875), (0, .1875), (0, .22), (.20, .22), (.20, .40), (.27, .40), (.29, .38)], 32)
    W3.add("DI_GuardLeverStud", st, (x0, *OPL), parent=br, bevel=0)
    W3.cut(br, g.hole((x0 - 1.03, *OPL), (x0 + .1, *OPL), .1885, 28))
    W3.cut(l4, g.hole((x0 - .1, *OPL), (x1 + .1, *OPL), .223, 28))
    # 連桿 6 G-4632：1/8 × 1/2 扁條；在托架下緣的下方往內折，由右腿外板的內側穿到腿前，下端再往內折一次
    lk = W3.add("DI_GuardLink", _strip(LINK_P, .50, .12), LINK_P[0], parent=l4, bevel=0)
    W3.screw("DI_Screw", .19, .32, (LINK_P[0][0] + .064, *LINK[0]), (-1, 0, 0), "fil", through=[lk], into=l4, parent=l4, hd=.70, hh=.10)
    # 桿 23 G-4623：套在護板軸右端，錐銷鎖住
    xh = (31.53, 32.03)
    m = g.union(g.cyl((xh[0], *GSH), (xh[1], *GSH), .60, 40), g.ex("x", g.hull_circles([(*GSH, .46), (*LINK[1], .30)]), 31.66, 31.88))
    l23 = W3.add("DI_GuardLeverLower", m, (31.8, *GSH), parent="MG_GuardShaft", bevel=0)
    W3.cut(l23, g.hole((31, *GSH), (33, *GSH), .252, 32))
    W3.screw("DI_Screw", .19, .30, (LINK_P[-1][0] + .064, *LINK[1]), (-1, 0, 0), "fil", through=[lk], into=l23, parent=l23, hd=.40, hh=.09)
    W3.joint(lk, l4, LINK_P[0], "護罩連桿 6 上端")
    W3.joint(lk, l23, LINK_P[-1], "護罩連桿 6 下端")
    W3.pin("DI_GuardLeverPin", .1875, (31.95, GSH[0] - .57, GSH[1]), (31.95, GSH[0] + .57, GSH[1]), through=(l23, "MG_GuardShaft"), parent=l23)


SHOE_Y = 4.95                                   # 桿 4 的靴，前面的 Y
LINK = ((6.51, 60.02), (-3.51, 42.53))          # 連桿 6 上、下銷 (Y, Z)：Fig. 6 × Fig. 11 交會、Fig. 6 B
LINK_P = [(34.405, *LINK[0]), (34.405, 3.95, 57.22), (32.42, 3.66, 56.86), (32.42, -.95, 50.30), (32.42, -2.85, 47.45), (32.42, -3.24, 46.50), (31.95, -3.30, 45.95), (31.95, *LINK[1])]


def _strip(path, w, t):
    """扁條沿折線：在 YZ 面內走的段厚度朝 X；往 X 折的段沿用前一段的寬度方向。兩端是圓頭。"""
    q = np.array(path, float)
    T = np.diff(q, axis=0)
    T /= np.linalg.norm(T, axis=1, keepdims=True)
    WD, ND = [], []
    for v in T:
        if abs(v[0]) < .5:
            c = np.cross((1.0, 0, 0), v)
            c /= np.linalg.norm(c)
        else:
            c = WD[-1] - v * (WD[-1] @ v)
            c /= np.linalg.norm(c)
        WD.append(c)
        ND.append(np.cross(v, c))
    rings = []
    for i in range(len(q)):
        a, b = max(i - 1, 0), min(i, len(T) - 1)
        wv, nv = ((M_[a] + M_[b]) / max(.3, 1 + M_[a] @ M_[b]) for M_ in (WD, ND))
        rings.append([tuple(q[i] + wv * j * w / 2 + nv * k * t / 2) for j, k in ((-1, -1), (1, -1), (1, 1), (-1, 1))])
    m = g.loft(rings)
    m = m if g.signed_volume(m) > 0 else m.flip()
    h = t / 2 + .003                                    # 圓頭比扁條略厚：端面共面時布林會破
    return g.union(m, *[g.cyl(p - (h, 0, 0), p + (h, 0, 0), w / 2 + .004, 32) for p in (q[0], q[-1])])


# ── 螺桿護罩 G-886（C51-2 p.314–315）：後緣插在兩支前螺桿之間，換庫時由桿 3 帶動退開 ──
GUARD_SH = (5.90, BAR_BOLT_Z + S[2])            # 護罩軸 G-889 (Y, Z)：三張實機照片裡梁下方那支橫管（交會在 Y 5.9–6.1、Z 73.1，外徑約 .45）B；與齒軌螺絲同高
GUARD_SR = 7 / 32                               # 軸半徑
GUARD_PIN = (4.375, 71.90)                      # 右臂上讓桿 3 推的銷 (Y, Z)
GUARD_X = ((8.70, 9.02), (31.98, 32.30))        # 左臂 G-888、右臂 G-2085：在兩個軸承座的內側


def _screw_guard(W3):
    """平板、軸、兩臂與兩個托架。軸在托架裡轉；兩臂以銷 H-387 固定在軸上，臂腳各用兩支 10-32 × 5/16 鎖住板。"""
    x0, x1 = 9.02, 32.20
    zb = 72.405 + S[2]
    pl = [(4.62, zb), (11.90 + S[1], zb), (12.245 + S[1], zb - .005), (12.245 + S[1], zb + .02), (11.90 + S[1], zb + .05), (4.62, zb + .05)]
    it = W3.add("DI_Guard", g.ex("x", pl, x0, x1), (20.6, 5.4, zb), parent="DI_ScrewGuardArm_002", bevel=0)
    sh = W3.add("DI_ScrewGuardShaft", g.cyl((GUARD_X[0][0] - .02, *GUARD_SH), (GUARD_X[1][1] + .02, *GUARD_SH), GUARD_SR, 28, ch=.02), (20.6, *GUARD_SH), parent="DI_ScrewGuardBracket_001", bevel=0)
    W3.turn(sh, (1, 0, 0))
    zf = zb + .0515
    for (a, b), d in zip(GUARD_X, (1, -1)):
        f0, f1 = (a, 9.95) if d > 0 else (31.35, b)
        m = g.union(g.ex("x", g.thick([GUARD_SH, (4.80, 72.80), (4.45, 72.20), (4.41, zf + .12)], .36, .20, cap="flat"), a, b),
                    g.cyl((a, *GUARD_SH), (b, *GUARD_SH), .36, 32), g.box(f0, f1, 4.23, 5.08, zf, zf + .25))
        arm = W3.add("DI_ScrewGuardArm", m, ((a + b) / 2, *GUARD_SH), parent=sh, bevel=0)
        W3.cut(arm, g.hole((a - .1, *GUARD_SH), (b + .1, *GUARD_SH), GUARD_SR + .002, 28))
        c, u = np.array(((a + b) / 2, *GUARD_SH)), np.array((0, -.6, .8)) * .4375           # 銷斜著打：往前上方抽出時從梁的前面經過
        W3.pin("DI_ScrewGuardPin", .1875, c - u, c + u, through=(sh, arm), parent=arm)
        xq, xp = (9.68, 9.32) if d > 0 else (31.54, 31.90)      # 每臂一支螺絲 J-223、一支銷 D-401：G-886 圖版兩端各一大一小兩孔
        W3.screw("DI_ScrewGuardScrew", .19, .3125, (xq, 4.86, zb), (0, 0, 1), "round", through=[it], into=arm, parent=it)
        W3.pin("DI_ScrewGuardDowel", .125, (xp, 4.86, zb + .002), (xp, 4.86, zb + .4395), through=(it, arm), parent=arm, fit=.001)
    W3.pin("DI_ScrewGuardPin", .1875, (GUARD_X[1][1] - .20, *GUARD_PIN), (33.52, *GUARD_PIN), through=(arm,), parent=arm, fit=.001)
    yb = BEAM_Y[0] + S[1]                               # 梁下翼的前面
    # G-890：平板貼著齒軌的前面，由齒軌螺絲 G-1584 的前端與螺帽 C-93 夾住，兩支銷 BB-134 定位；軸孔在外側（C51-2 p.314–315）
    # 兩件相同（左邊那件轉 180 度）：孔先在局部座標切好，兩件共用一份網格。原點＝螺絲軸與平板背面的交點
    zc, yp = GUARD_SH[1], Y0 - .1815 + S[1]
    q = (GUARD_SH[0] - yp, 0.0)
    dw = [(-.44, k * .24) for k in (-1, 1)]
    m = g.cut(g.union(g.box(-.62, 1.05, -.25, 0, -.38, .38), g.ex("x", g.hull_circles([(*q, .32), (-.29, 0, .28)]), .62, 1.08)),
              g.hole((0, *q), (2, *q), GUARD_SR + .002, 28), g.hole((0, -.5, 0), (0, .1, 0), .1895, 24), *[g.hole((a, -.5, b), (a, .1, b), .0635) for a, b in dw])
    for x, sd, bar in zip(BAR_BOLT_X, (-1, 1), ("DI_Bar_001", "DI_Bar_003")):
        bk = W3.add("DI_ScrewGuardBracket", m, (x, yp, zc), g.rotm("y", 90 - 90 * sd), parent="DI_Beam", local=True, bevel=0)
        DR.nut(W3, "DI_ScrewGuardNut", np.array((x, yp - .251, zc)), (0, -1, 0), 1 / 2, .125, 3 / 16, bk)
        for a, b in dw:
            W3.pin("DI_ScrewGuardBracketDowel", .125, (x + sd * a, yp - .2515, zc + b), (x + sd * a, yp + .1235, zc + b), through=(bar,), parent=bk, fit=.001)
    # 止擋 G-4637（C51-2 p.314）：以銷固定在軸上；螺絲 F-5468（10-32 × 1 3/8）靠著梁下塊的前面，定出護罩的工作位置
    xs, zs, y0 = 13.45, 73.86, 5.32
    sp = W3.add("DI_ScrewGuardStop", g.union(g.box(xs - .32, xs + .25, y0, 5.70, zc - .24, zs + .20), g.cyl((xs - .32, *GUARD_SH), (xs + .25, *GUARD_SH), .34, 32), g.box(xs - .32, xs + .25, 5.60, 5.90, zc - .30, zc + .30)),
                (xs, *GUARD_SH), parent=sh, bevel=0)
    W3.cut(sp, g.hole((xs - 1, *GUARD_SH), (xs + 1, *GUARD_SH), GUARD_SR + .002, 28))
    W3.pin("DI_ScrewGuardPin", .1875, (xs - .18, y0 + .002, zc), (xs - .18, y0 + .877, zc), through=(sh, sp), parent=sp)
    W3.screw("DI_ScrewGuardBankScrew", .19, 1.375, (xs + .06, yb - .002 - 1.375, zs), (0, 1, 0), "set", into=sp, parent=sp)
    DR.nut(W3, "DI_ScrewGuardBankNut", np.array((xs + .06, y0 - .001, zs)), (0, -1, 0), 3 / 8, .125, .095, sp)


def _entrance(A):
    lw, rw, u = _walls()
    n = len(lw)

    def band(i, half, d0, d1):
        """後壁外側的矩形：以第 i 點為中心、沿壁 ±half、離壁 d0…d1。"""
        t = np.array((-u[i][1], u[i][0]))
        return [tuple(lw[i] + t * a + u[i] * d) for a, d in ((-half, d0), (half, d0), (half, d1), (-half, d1))]

    def near(z):
        return int(np.argmin(np.abs(lw[:, 1] - z)))
    er, e1, e2, it = near(70.75), near(71.36), near(69.05), near(69.75)     # 上橫軌、上勾耳（橫軌上方，Fig. 11 的第二排梳齒）、下勾耳、框的中段
    # 隔片：外形就是兩壁之間；上前角讓開前下螺桿
    k0 = next(i for i in range(n) if min(lw[i][1], rw[i][1]) < Z_PART - .02)
    rear = [(float(lw[0][0]), Z_PART)] + [tuple(q) for q in lw[k0:n - 11:2]] + [tuple(q) for q in lw[n - 10:]]       # 下端會扳彎：點要密
    zz = np.linspace(Z_PART, LO[1] - .53, 9)
    fy = np.interp(-zz, -rw[:, 1], rw[:, 0])
    front = [(max(float(y), LO[0] + math.sqrt(max(0.0, .525 ** 2 - (LO[1] - z) ** 2))), float(z)) for y, z in zip(fy, zz)]
    front += [tuple(q) for i, q in enumerate(rw) if q[1] < zz[-1] - .05 and (i >= n - 10 or (i < n - 11 and not i % 2))]
    il = int(np.argmin(np.abs(rw[:, 1] - 70.25)))
    lug = rw[il] - u[il] * .20                              # 鎖桿 I-628 穿過的耳
    body = _yz(front[::-1] + rear, -.021, -.001)
    ears = [_yz(band(e, .10, -.05, d), -.021, -.001) for e, d in ((e1, .215), (e2, .085))]      # 上勾耳穿出鎖條，由後面看得到
    ear0 = _yz(g.hull_circles([(*lug, .12), (*(rw[il] + u[il] * .08), .16)], 16), -.021, -.001)
    hole = g.hole((-1, *lug), (1, *lug), .0645, 12)
    base = g.union(body, *ears, ear0)
    tab = {"DI_PartitionLug": [], "DI_PartitionLugAsm": [_yz(g.circle(*(rw[il] + u[il] * .30), .09, 12), -.030, -.020)], "DI_PartitionCrimped": []}
    tb = np.array((-u[-1][1], u[-1][0]))
    mesh = {k: _slices(g.cut(g.union(base, *v) if v else base, hole), lw[-1], tb, np.arange(.1, BEND_L[1] + .1, .15)) for k, v in tab.items()}
    z1, z0 = float(rw[-1][1]) + .15, float(lw[-1][1])

    def bend(c, kind, xc):
        """隔片下端扳到與兩側字模都留 BEND_GAP 以上（91 槽同一個算法）；不必讓的維持原樣。壓折片原本就往左折 .012，對準槽壁。"""
        m = mesh[kind].copy()
        m.v[:, 0] += bent(c, kind, xc, m.v)
        return m

    def bent(c, kind, xc, v):
        D = (v[:, 1:] - lw[-1]) @ tb                        # 沿壁離下端的距離
        x0 = -.012 * np.clip((z1 - v[:, 2]) / (z1 - z0), 0, 1) if kind == "DI_PartitionCrimped" else np.zeros(len(v))
        lo = np.interp(D, ENV_D, _swept(c - 1)[1]) + BEND_GAP - (xc - .021) if c else np.full(len(v), -1.0)
        hi = np.interp(D, ENV_D, _swept(c)[0]) - BEND_GAP - (xc - .001) if c < len(xd) - 1 else np.full(len(v), 1.0)
        # 兩側容不下 BEND_GAP 的窄處取中間，兩邊各少 (lo − hi)／2；剩下的間隙不可小於 GAP_MIN
        short = float(((lo - hi) / 2)[D < BEND_L[1]].max(initial=0.0))
        assert BEND_GAP - short >= GAP_MIN, f"第 {c} 片隔片與字模的側隙只剩 {BEND_GAP - short:.4f}"
        q = np.where(lo > hi, (lo + hi) / 2, np.clip(x0, lo, hi))
        w =np.clip((BEND_L[1] - D) / (BEND_L[1] - BEND_L[0]), 0, 1)
        return x0 + w * (q - x0)
    brs = [_bracket_e(A.raw, sd) for sd in (-1, 1)]
    # 框 I-3275（C51-2 p.334）：左右側板、上下兩道橫軌與弧形肋；側板下端各伸出一條腿，掛在入口下方的鉸銷上
    W3, zt = A.raw, near(70.95)
    side = [tuple(q) for q in (rw - u * .10)[zt:]] + [tuple(q) for q in (lw + u * RAIL[1])[zt:][::-1]]
    s = [_yz(side, a, b) for a, b in X_SIDE]
    s += [g.box(*X_SIDE[0], 13.0, 13.58, 70.20, 70.90), g.box(*X_SIDE[1], 13.0, 14.42, 70.20, 70.90)]
    xl, xr = X_SIDE[0][0], X_SIDE[1][1]
    s += [_yz(band(er, .20, .195, RAIL[0]), xl, xr), _yz(band(e2, .28, .265, RAIL[0]), xl, xr)]
    i0, i1 = sorted((near(70.80), near(68.95)))
    # 肋是月牙形：上端寬、往下收窄，下端有一個小圓頭（Fig. 11，第 2 輪比對 #13）
    w = np.linspace(RAIL[1], .50, i1 - i0 + 1)[:, None]
    rib = [tuple(q) for q in (lw + u * .30)[i0:i1 + 1]] + [tuple(q) for q in (lw[i0:i1 + 1] + u[i0:i1 + 1] * w)[::-1]]
    s += [_yz(rib, x - .08, x + .08) for x in RIB_X]
    s += [g.cyl((x - .13, *(lw[i1] + u[i1] * .46)), (x + .13, *(lw[i1] + u[i1] * .46)), .12, 24) for x in RIB_X]
    # 鎖條螺絲的凸座，在弧肋旁（C51-2 p.334 圖版、Fig. 11）；螺絲在下面隔片鎖條處才裝
    locks = [(e, x + .17, th) for e, xs, th in ((er, RIB_X[:2] + RIB_X[3:], .092), (e2, RIB_X, .16)) for x in xs]
    s += [g.cyl((x, *(lw[e] + u[e] * .40)), (x, *(lw[e] + u[e] * (.1035 + th + .79))), .16, 24) for e, x, th in locks]
    leg = [g.hull_circles([(6.15, 67.60, .28), (6.35, 66.60, .24)]), g.hull_circles([(6.35, 66.60, .24), (*HINGE, .31)])]
    s += [g.ex("x", p, a, b).move(-S) for p in leg for a, b in (LEG_L, LEG_R)]
    s.append(g.ex("x", g.hull_circles([(6.45, 67.75, .20), (6.85, 68.15, .20)]), LEG_L[1] - .1, xl + .02).move(-S))       # 左腿較薄（字模庫左緣在 X 8.80），由這塊接到側板
    s.append(g.ex("x", g.hull_circles([(6.45, 67.75, .20), (6.15, 67.60, .20)]), LEG_L[0], LEG_L[1]).move(-S))
    s += [g.cyl((LEG_L[1] - .02, *STOP), (LEG_L[1] - .49, *STOP), .10, 20).move(-S),                        # 鎖扣的止動柱 I-1015
          g.cyl((SPR_X - .10, *SPR[0]), (xl + .05, *SPR[0]), .07, 16).move(-S)]                              # 彈簧柱
    fr = A.add("DI_EntranceFrame", g.union(*s), at=(20.6, HINGE[0] - S[1], HINGE[1] - S[2]), parent=brs[1][1], bevel=0)
    for (br, hb), sd, lg in zip(brs, (-1, 1), (LEG_L, LEG_R)):
        _hinge_pin(W3, hb, fr, sd)
    # 右邊的調整螺絲 I-1322（1/4-24 × 1 1/8）與螺帽 J-463：頂住框腿的前緣，定出框的位置
    yl = min(p[0] + (q[0] - p[0]) * (z - p[1]) / (q[1] - p[1]) for z in (STOP_Z - .11, STOP_Z, STOP_Z + .11)          # 腿面是斜的：取螺絲端面範圍內最前面的點
             for p, q in zip(leg[1], leg[1][1:] + leg[1][:1]) if (p[1] - z) * (q[1] - z) < 0) - .002
    xm = sum(LEG_R) / 2
    W3.screw("DI_EntranceAdjustScrew", .25, 1.125, (xm, yl - 1.125, STOP_Z), (0, 1, 0), "set", into=brs[1][0], parent=brs[1][0])
    DR.nut(W3, "DI_EntranceAdjustNut", np.array((xm, 5.352, STOP_Z)), (0, 1, 0), 3 / 8, 3 / 16, .125, brs[1][0])       # C52 p.163 Table 27
    # 彈簧 I-1173 一支：左側板的長柱 → 旋在拱架左腿外板後緣的彈簧鉤 F-235（8-32，全長 25/32、螺紋長 1/4；EP5 41b），把框往前拉
    yh, zh = SPR[1]
    xh, rh = SPR_X - .36, .062
    y0 = yh + rh - 25 / 32
    hk = g.rod([(xh, y0, zh), (xh, yh, zh), (SPR_X + .16, yh, zh)], rh, .10, 16)       # 直角鉤：彈簧由末端滑下
    hk = W3.add("DI_EntranceHook", hk, (xh, yh - .5, zh), parent="FR_Arch", bevel=0)
    W3.cut("FR_Arch", g.hole((xh, y0 - .05, zh), (xh, yh, zh), rh + .001, 16))
    sp = _hooked(W3, "DI_EntranceSpring", fr, np.array((SPR_X, *SPR[0])), .07, hk, np.array((SPR_X, yh, zh)), rh, .374, .063, 36, {})
    sp.R = sp.R @ np.array([(0, -1, 0), (1, 0, 0), (0, 0, 1.0)])       # 近水平的彈簧，g.basis 給的鉤平面與柱軸平行；繞自己的軸轉 90 度
    # 鎖扣 I-1013（左）：裝在托架內面，鉤住框腿上的止動柱
    xi = _mx(E_PLATE[0], -1)
    lt = g.union(g.ex("x", g.thick([LATCH, (5.75, 66.62), (6.42, 66.66), (6.62, 66.44)], .16, .12), xi + .010, xi + .17), g.cyl((xi + .002, *LATCH), (xi + .19, *LATCH), .20, 24),
                 g.ex("x", g.thick([LATCH, (5.10, 65.30)], .14), xi + .018, xi + .162))      # 三塊的端面錯開：共面時布林會破
    lt = W3.add("DI_EntranceLatch", lt, (xi + .09, *LATCH), parent=brs[0][0], bevel=0)
    W3.screw("DI_Screw", .19, .45, (xi + .19, *LATCH), (-1, 0, 0), "fil", through=[lt], into=brs[0][0], parent=brs[0][0], hd=.30, hh=.08)
    # 把手 I-1636：鎖在上橫軌背面的中段，彎指往上翹、末端是圓球（Fig. 11 第三支肋旁；圖版 p.334）
    yr, zr = float(lw[er][0]) + RAIL[0] + .001, float(lw[er][1])
    h = A.add("DI_EntranceHandle", g.union(g.box(19.55, 20.45, yr, yr + .075, zr - .17, zr + .17), g.sphere((19.72, yr + .52, zr + .98), .15),
                                          _yz(g.thick([(yr + .040, zr), (yr + .42, zr + .10), (yr + .62, zr + .50), (yr + .52, zr + .95)], .075, .18), 19.56, 19.88)), at=(20.0, yr, zr), parent=fr, bevel=0)
    for x in (20.05, 20.32):
        A.screw("DI_Screw", .164, .3125, (x, yr + .075, zr), (0, -1, 0), "round", through=[h], into=fr, parent=h, hd=.25)      # BB-148：8-32 × 5/16
    # 隔片板：貼著後壁，每片兩個槽；背面鎖條壓住下面的勾耳
    # 板的上半段直立伸到後螺桿下方（Fig. 11：上橫軌以上約 1.7 吋、兩排梳齒），同時擋住落下的字模
    p0 = near(71.36)

    def up(d0, d1, i1):
        """沿後壁 d0…d1 厚的板：由頂端（後螺桿下方）到第 i1 點。"""
        return [(13.098 + d0, Z_PLATE)] + [tuple(q) for q in (lw + u * d0)[p0:i1:2]] + [tuple(q) for q in (lw + u * d1)[p0:i1:2][::-1]] + [(13.098 + d1, Z_PLATE)]
    pl = up(.002, .102, n)
    xa, xb = X_SIDE[0][1] + .001, X_SIDE[1][0] - .001
    plate = A.add("DI_EntrancePlate", _yz(pl, xa, xb), at=(20.6, *lw[it]), parent=fr, mat="SteelDark", bevel=0)      # Fig. 11：肋後面的板是暗的
    xd = [_part_x(c) for c in range(P.CH_N + 1)]
    # 隔片的固定：兩個勾耳插進板上的槽，鎖桿 I-628 穿過全部的耳把它們串住；背面的鎖條蓋住槽。抽掉鎖桿，隔片就往前（−Y）直接拔出，
    # 所以斜的那一排槽要沿壁往下多開一段，讓勾耳平移得出來。
    def slot(i, more):
        t = np.array((-u[i][1], u[i][0]))
        return [tuple(lw[i] + t * a + u[i] * d) for a, d in ((-.103 - more, -.02), (.103, -.02), (.103, .12), (-.103 - more, .12))]
    # 鎖條 I-3270：兩排槽的梳條，貼在板的上半段，下緣夾在上橫軌前面。鎖條 I-680：平條，蓋住下排槽。
    # 螺絲 D-2172（無頭，8-32 × 13/16）由後面旋過橫軌，頂住鎖條的背面，不進槽道
    strip = A.add("DI_PartitionStrip", _yz(up(.103, .193, er + 4), 9.20, 32.05), at=(20.6, *lw[er]), parent=fr, bevel=0)
    A.add("DI_PartitionBar", _yz(band(e2, .25, .103, .263), 9.20, 32.05), at=(20.6, *lw[e2]), parent=fr, bevel=0)
    hp_, hs_ = [], []                                   # 各槽互不相連，合成一個網格只切一次（逐槽切要三分鐘）
    for c, x in enumerate(xd):
        for e in (e1, e2):                              # 槽跟著隔片扳過的位置走
            s = bent(c, KIND.get(c + 1, "DI_PartitionLug"), x, np.array([(0, *q) for q in band(e, .10, -.05, .085)]))
            a, b = x - .024 + s.min(), x + .002 + s.max()
            hp_.append(_yz(slot(e, abs(u[e][1]) * .16), a, b))
            if e == e1 and a > 9.22:
                hs_.append(g.box(a, b, 13.0, 13.40, float(lw[e][1]) - .103, float(lw[e][1]) + .103))
        if x > 9.25:                                    # 最上排：板與鎖條的圖版都有，隔片上找不到對應的勾耳，槽空著
            top = g.box(x - .024, x + .002, 13.0, 13.40, Z_PLATE - .32, Z_PLATE - .12)
            hp_.append(top)
            hs_.append(top)
    A.cut(plate, _disjoint(hp_))
    A.cut(strip, _disjoint(hs_))
    for e, x, th in locks:
        A.screw("DI_PartitionScrew", .164, 13 / 16, (x, *(lw[e] + u[e] * (.1035 + th + 13 / 16))), (0, *(-u[e])), "set", into=fr, parent=fr)
    for c, x in enumerate(xd):
        k = KIND.get(c + 1, "DI_PartitionLug")
        A.add(k, bend(c, k, x), (x, 0, 0), parent=plate, local=True, bevel=0)
    A.cut(fr, g.hole((8.9, *lug), (9.2, *lug), .064, 16))
    A.add("DI_PartitionRod", g.cyl((9.04, *lug), (9.04 + 22 + 31 / 32, *lug), .0625, 16, ch=.01), at=(9.04, *lug), parent=fr, bevel=0)
    _tray(A, [b[0] for b in brs])
    _guard_levers(A.raw, brs[1][0])


# ── 字模托盤 3 與托架 2（左）、4（右）：EP31 Fig. 11 ─────────────
# 斜板上、下緣（設計座標 Y, Z）：下緣取托架外下角，Fig. 6 × Fig. 11 交會世界 (34.04, 12.73, 59.94)，殘差 .29；斜度取托架後緣兩角，約 56 度 B
TRAY_1 = (12.73 - S[1], 59.94 - S[2])
TRAY_0 = (TRAY_1[0] - 4.35, TRAY_1[1] + 6.53)
TRAY_X = (9.16, 32.06)


def _at_tray(s, h):
    """離斜板下緣 s（往下為正）、板下 h 的點，世界 (Y, Z)。"""
    _, L, at = _tray_axes()
    p = at(L + s, h)
    return p[0] + S[1], p[1] + S[2]


def _tray(A, brs):
    """槽道入口掀開時接住滑落的字模。托架鎖在入口托架下端背面（EP5 45a：各兩支 1/4 吋），托盤鎖在托架的翼片上（45b：各兩支 8-32）。"""
    n, L, at = _tray_axes()
    sup = _tray_support(A, brs, n, L, at)
    # 三片板 I-5430（左，左上角有缺口）、I-5428（中）、I-5429（右）：各有一條長縫，下緣鉚在支板上（C51-2 p.358 總成圖）
    x0, x1 = TRAY_X
    w = (x1 - x0) / 3
    parts = []
    for i, name in enumerate(("DI_MatrixTrayLeft", "DI_MatrixTray", "DI_MatrixTrayRight")):
        a, b = x0 + w * i + (.012 if i else 0), x0 + w * (i + 1) - (.012 if i < 2 else 0)
        xm = (a + b) / 2
        m = _yz([at(0, -T_TRAY), at(L - .22, -T_TRAY), at(L - .22, -.0005), at(0, -.0005)], a, b)
        cut = [_yz([at(.35, -.2), at(L - 2.5, -.2), at(L - 2.5, .2), at(.35, .2)], xm - .055, xm + .055)]
        if not i:
            cut.append(_yz([at(-.1, -.2), at(.75, -.2), at(.75, .2), at(-.1, .2)], a - .1, a + .42))
        parts.append(A.add(name, g.cut(m, *cut), at=(xm, *at(L / 2)), parent=sup, bevel=0))
    # 鉚釘 I-2677：上下兩排，在兩端與每條長縫的下方；頭在板面上
    cols = [(x0 + .35, 0), *((x0 + w * (i + .5), i) for i in range(3)), (x1 - .35, 2)]
    for x, i in cols:
        for s in (L - 2.05, L - .55):
            _tray_rivet(A, "DI_TrayRivet", x, s, parts[i], sup, at, n, T_TRAY + T_SUP)
    # 板與板之間的彈簧片 I-2675：橫跨接縫，中央的鉚釘 I-2676 在接縫旁
    for i in (1, 2):
        xj = x0 + w * i
        s = 1.6
        pl = [(-.95, -.035), (-.45, -.10), (.45, -.10), (.95, -.035), (.95, .035), (.45, .10), (-.45, .10), (-.95, .035)]
        R = np.array([(1, 0, 0), (0, *(np.array(at(1)) - at(0))), (0, *n)]).T
        if np.linalg.det(R) < 0:
            pl = [(u, -v) for u, v in pl]
        xr = xj - .20                                   # 鉚在左邊那片
        leaf = g.extrude([(u + .20, v) for u, v in pl] if np.linalg.det(R) > 0 else [(u + .20, v) for u, v in pl][::-1], 0, .025)
        leaf = g.Mesh(leaf.v @ R.T + np.array((xr, *at(s, .001))), leaf.f)
        lf = A.add("DI_TraySpring", leaf if g.signed_volume(leaf) > 0 else leaf.flip(), at=(xr, *at(s, .01)), parent=parts[i - 1], bevel=0)
        _tray_rivet(A, "DI_TraySpringRivet", xr, s, parts[i - 1], lf, at, n, T_TRAY + .027)
    _pi_chute(A)


T_TRAY, T_SUP = .045, .0625                     # 板厚、支板厚（推定）
S_TB, H_TB = (.25, 1.55), 2.30                  # 托架兩支螺絲離托盤下緣的距離、在板面下的深度：Fig. 6 × Fig. 11 交會
W_TB = 2.62                                     # 托架板的寬（板面下）


def _tray_axes():
    """斜板的座標：at(s, h)＝沿斜面離上緣 s、往板的下面 h；n 為朝下的法向。"""
    p, q = np.array(TRAY_0), np.array(TRAY_1)
    L = float(np.linalg.norm(q - p))
    d = (q - p) / L
    n = np.array((d[1], -d[0]))
    if n[1] > 0:
        n = -n
    return n, L, lambda s, h=0.0: tuple(p + d * s + n * h)


def _tray_support(A, brs, n, L, at):
    """支板 I-5427（下端往前折成接字模的底，兩端伸出耳片）與左右托架 I-5898、I-5425。"""
    x0, x1 = TRAY_X
    q = np.array(TRAY_1)
    h = T_SUP / 2 + .0005
    r = .40                                         # 下緣捲成圓唇，下面連著直的擋板（Fig. 11，第 2 輪比對 #12）
    lip = [at(L - 2.35, h), *[at(L - r + r * math.sin(t), h + r - r * math.cos(t)) for t in np.linspace(0, math.pi / 2, 9)], at(L, 1.35)]       # 擋板深 1.35：Fig. 11 中央的下緣正下方就看得到背景，深度約為原先 4.1 的三分之一
    s = [_yz(g.thick(lip, T_SUP, cap="flat"), x0, x1)]
    ear = [at(L - 2.30, .0005), at(L - .42, .0005), at(L - .42, T_SUP + .0005), at(L - 2.30, T_SUP + .0005)]
    s += [_yz(ear, x0 - .80, x0 + .1), _yz(ear, x1 - .1, x1 + .62)]
    sup = A.add("DI_MatrixTraySupport", g.union(*s), at=(20.6, *q), parent="DI_MatrixTrayBracket_001", bevel=0)
    f0 = T_SUP + .002                                   # 翼片貼支板耳片的面
    for br, sd in zip(brs, (-1, 1)):
        xo = _mx(TB_X, sd)
        p0, p1 = xo + .002 * sd, xo + .142 * sd
        lo, hi = sorted((p0, p1))
        pl = g.fillet([at(L - 2.05, f0), at(L - .10, f0), at(L - .10, W_TB), at(L - 2.05, W_TB)], [0, 0, .12, .12])
        fl = [at(L - 2.05, f0), at(L - .10, f0), at(L - .10, f0 + .14), at(L - 2.05, f0 + .14)]
        xf = x1 + .12 if sd > 0 else x0 - .30             # 翼片伸向托盤
        s = [_yz(pl, lo, hi), _yz(fl, *sorted((xf, p1)))]
        if sd < 0:                                      # I-5898 是ㄇ形：另一邊再折出一片
            s.append(_yz([at(L - 2.05, W_TB - .09), at(L - .10, W_TB - .09), at(L - .10, W_TB), at(L - 2.05, W_TB)], lo - .32, hi))
        bk = A.add("DI_MatrixTrayBracket", g.cut(g.union(*s), g.hole((lo - .1, *at(L - .60, 1.12)), (hi + .1, *at(L - .60, 1.12)), .33, 36)),
                   at=((lo + hi) / 2, *at(L - 1, 1)), parent=br, bevel=0)
        for u in S_TB:
            A.screw("DI_TrayBracketScrew", .25, .625, (p1, *at(L - u, H_TB)), (-sd, 0, 0), "fil", through=[bk], into=br, parent=bk)
        for u in (.62, 1.20):
            A.pin("DI_TrayDowel", .125, (p1 - .01 * sd, *at(L - u, H_TB - .16)), (p1 - .51 * sd, *at(L - u, H_TB - .16)), through=(bk, br), parent=br, fit=.001)
        for u in (.70, 1.40):
            A.screw("DI_TrayScrew", .164, .25, ((x1 + .38) if sd > 0 else (x0 - .55), *at(L - u, .0005)), (0, *n), "round", through=[sup], into=bk, parent=bk)
    return sup


def _tray_rivet(A, part, x, s, a, b, at, n, grip):
    """鉚釘：頭在板面，桿的下端與下面齊平（沉孔鉚平，拆解時由頭那一側取出）。"""
    p = np.array((x, *at(s, -T_TRAY)))
    r = .055
    hd = g.turned(p, (0, *n), [(-.045, .03), (-.02, .10), (-.0005, .11), (-.0005, r), (grip - .003, r)], 20)
    it = A.add(part, hd, at=p, parent=a, bevel=0)
    d = np.array((0, *n))
    for q in (a, b):
        A.cut(q, g.hole(p - d * .1, p + d * (grip + .1), r + .001, 20))
    return it


PI_TOP, PI_MID, PI_END = (32.56, 12.60, 70.80), (32.62, 12.52, 70.05), (34.00, 11.10, 67.70)      # 滑槽中心線（設計座標）：上端、彎折處、下端 B


def _pi_chute(A):
    """雜字滑槽 J-1869（上）：接住走到分類器梁右端的雜字字模，往右下送進疊字器的管。位置由 Fig. 11（編號 12）反算。
    側翼兩支 8-32 圓頭 1/4（EP5 步驟 45）鎖在入口框右側板的外面。"""
    hx, hy, t = .26, .50, .040

    def ring(c, a, b):
        return [(c[0] - a, c[1] - b, c[2]), (c[0] + a, c[1] - b, c[2]), (c[0] + a, c[1] + b, c[2]), (c[0] - a, c[1] + b, c[2])]
    cs = (PI_TOP, PI_MID, PI_END)
    out = g.loft([ring(c, hx + t, hy + t) for c in cs])
    ext = [tuple(np.array(c) + np.array(v)) for c, v in ((PI_TOP, (-.008, .011, .1)), (PI_MID, (0, 0, 0)), (PI_END, (.0587, -.0604, -.1)))]
    inn = g.loft([ring(c, hx, hy) for c in ext])
    X = X_SIDE[1][1]
    wing = g.box(X + .002, X + .054, 12.95, 13.565, 70.20, 70.90)
    tong = g.box(PI_TOP[0] + hx, PI_TOP[0] + hx + t, 12.25, 12.95, 70.6, 71.20)     # 右壁上端高起的舌：擋住往右衝的字模
    it = A.add("DI_PiChute", g.union(g.cut(out, inn), wing, tong), at=PI_MID, parent="DI_EntranceFrame", bevel=0)
    A.route(it, [(.005, 0, .16), (0, 1, 0)])            # 下端插在軟管入口裡 .15：先往上提，再往後拿走
    for z in (70.38, 70.72):
        A.screw("DI_PiChuteScrew", .164, .25, (X + .054, 13.40, z), (-1, 0, 0), "round", through=[it], into="DI_EntranceFrame", parent=it)


# ── 離合器（LMP ch.19：1 皮帶輪、2 皮墊、3 彈簧、5 凸緣、7 與 8 止動塊、13 滾花輪、16 拉簧、20 配重桿、24 凸面環） ──
XB = P.BELT_RUN_X               # 皮帶中心面的世界 X：走雙槽輪的外槽（中間軸端的皮帶輪同一平面），內槽空著
X_PUL = (-.79, .45)            # 皮帶輪左右端面，相對皮帶中心面
OUT, DOG_TURN = .1015, 14.15    # 過載時凸緣退開的距離、皮帶輪帶著凸緣多轉的角度（斜面剛好頂住）
DOG_GAP = .018                  # 平常兩個止動塊斜面的軸向間隙；加大 .006 時 DOG_TURN 要加 .65 度
R_BELT = .156                   # 圓皮帶半徑（5/16 吋）


def _vee(p, x0, x1, grooves, bore):
    """離合器皮帶輪：槽形與中間軸端的 DR_DistPulley 用同一個函式（m10.vee），右端面多一圈讓開止動塊的凹槽。"""
    return g.cut(DR.vee((0, *p), (1, 0, 0), P.DIST_PULLEY_D[1] / 2, P.DIST_PULLEY_D[0] / 2, grooves, (x0, x1), bore),
                 g.ring([(x1 - .40, .62), (x1 + 1, .62), (x1 + 1, .72), (x1 - .40, .72)], (0, *p), (1, 0, 0), 48))


@lru_cache(None)
def _groove():
    """V 槽在節圓處的半寬、半角的正切：由 m10.vee 做出的輪讀回來（那兩個數字寫在該函式裡，沒有名稱可以 import）。"""
    od, rp = P.DIST_PULLEY_D[0] / 2, P.DIST_PULLEY_D[1] / 2
    v = DR.vee((0, 0, 0), (1, 0, 0), rp, od, (0,), (-1, 1), .3).v
    r, x = np.hypot(v[:, 1], v[:, 2]), np.abs(v[:, 0])
    rb = r[(x < .5) & (r > .5)].min()                   # 槽底
    wo, wb = x[r > od - 1e-4].min(), x[(np.abs(r - rb) < 1e-4) & (x < .5)].max()
    t = (wo - wb) / (od - rb)
    return wb + (rp - rb) * t, t


def _dogs(back, knots, r0, r1):
    """止動塊：背面在 X＝back 的環，端面高度由 knots [(角度, X)…]（180 度一週期，線性）決定。"""
    base = sorted((a % 180.0, x) for a, x in knots)
    a0 = np.array([a for a, _ in base])
    xs = np.array([x for _, x in base])
    ang = np.unique(np.round(np.concatenate([a0, a0 + 180, np.arange(0, 360, 1.5)]), 6))
    f = np.interp(ang, np.concatenate([a0 - 180, a0, a0 + 180, a0 + 360]), np.tile(xs, 4))
    n = len(ang)
    v = []
    for a, x in zip(np.radians(ang), f):
        for r, q in ((r0, back), (r1, back), (r1, x), (r0, x)):
            v.append((q, CK[0] + r * math.cos(a), CK[1] + r * math.sin(a)))
    q = [(i * 4 + k, i * 4 + (k + 1) % 4, ((i + 1) % n) * 4 + (k + 1) % 4, ((i + 1) % n) * 4 + k) for i in range(n) for k in range(4)]
    m = g.Mesh(v, q)
    return m if g.signed_volume(m) > 0 else m.flip()


def _clutch(A):
    X = (1, 0, 0)
    b = dx(XB)
    xp1 = b + X_PUL[1]                                  # 皮帶輪右端面
    xf = xp1 + .002 + .125 + .001                       # 凸緣貼皮墊的面
    br = "DI_BracketR"
    # 左軸承：由右軸承座往前伸出的臂
    l0, l1 = X_CBL
    A.fuse(br, g.box(l0, l1, 10.45, 11.95, 74.22, 74.68), g.box(l0, l1, 10.50, 11.10, 72.5, 74.3), g.cyl((l0, *CK), (l1, *CK), .43, 36))
    # 右軸承座：鎖在梁右端底面
    x0, x1 = X_CBR
    s = [g.cyl((x0, *CK), (x1, *CK), .96, 48), _yz(g.thick([CK, (11.45, 74.95)], .62, cap="flat"), x0 + .15, x1 - .15),
         g.box(x0, x1, 11.35, 11.80, 74.55, 76.28), _yz(g.hull_circles([(*CK, .60), (*dyz(CL_PIVOT), .32)]), x0, x0 + .40),
         g.cyl((x0, *dyz(CL_PIVOT)), (x0 + .62, *dyz(CL_PIVOT)), .40, 32)]
    cb = A.add("DI_ClutchBracket", s, at=((x0 + x1) / 2, *CK), cast=dict(fillet=.15, round_=.06, voxel=.07, adaptivity=.02))
    A.cut(cb, g.box(36, 41, BEAM_Y[0], 15, 74.5, 77), g.box(36, 41, 10, 11.35, 75.0, 77), g.box(36, x0, 9, 15, 70, 76), g.box(x1, 41, 9, 15, 70, 76))
    # 一支 1/2-12 × 1 3/4（A-13）加兩支 3/16 × 3/4 銷（G-240）：C51-2 p.330–331。圖版 G-2260 的安裝板是直立的，中間一個大孔、上角兩個小孔；由前面水平鎖進梁右端的凸台
    xm, zm = (x0 + x1) / 2, 75.60
    A.screw("DI_ClutchBracketScrew", .5, 1.75, (xm, 11.35, zm), (0, 1, 0), "hex", through=[cb], into="DI_Beam", parent="DI_Beam", spot=.5)
    for sg in (-1, 1):
        A.pin("DI_ClutchBracketDowel", .1875, (xm + .37 * sg, 11.36, zm + .46), (xm + .37 * sg, 12.11, zm + .46), through=(cb, "DI_Beam"), parent=cb, fit=.001)
    for q0, q1, r, ro, par in ((l0, l1, RJ, .33, br), (x0, x1, .60, .74, cb)):
        bs = A.add("DI_ClutchBearing", g.cyl((q0, *CK), (q1, *CK), ro, 48, ch=.01, bore=r + .002), at=((q0 + q1) / 2, *CK), parent=par, bevel=0, bearing=1)
        A.cut(par, g.hole((q0 - .4, *CK), (q1 + .4, *CK), ro + .001, 48))
        xm, yo = (q0 + q1) / 2, CK[0] - (.43 if par == br else .96)     # 油孔（潤滑手冊 136）
        A.oil(par, (xm, yo, CK[1]), (0, -1, 0), depth=.30)
        A.cut(bs, g.hole((xm, yo, CK[1]), (xm, *CK), .0625, 16))
    # 軸：皮帶輪左側的凸肩同一件
    pr = [(X_GCL[0] - .02, RJ), (l1 + .06, RJ), (l1 + .06, .42), (b + X_PUL[0] - .006, .42), (b + X_PUL[0] - .006, RJ), (X_KNOB[1] - .05, RJ)]
    sh = A.add("DI_ClutchShaft", g.turned((0, *CK), X, pr, 40), at=(X_GCL[0], *CK), bevel=0)
    A.drive(sh, "rx", "drive", lambda t: W_SCREW * t, [0, 1], extend=True)
    A.turn(sh, X)
    pu = A.add("DI_ClutchPulley", _vee(CK, b + X_PUL[0], xp1, (b - P.BELT_GROOVE, b), RJ + .003), at=(b, *CK), parent="DI_Beam", bevel=0)
    A.drive(pu, "rx", "drive", lambda t: P.RPM["dist_clutch"] * 6 * t, [0, 1], extend=True)
    A.turn(pu, X)
    zo = CK[1] + P.DIST_PULLEY_D[1] / 2 - .17           # 皮帶輪油孔在內側那條空溝的溝底，平常用螺絲塞住（潤滑手冊 138）
    A.oil(pu, (b - P.BELT_GROOVE, CK[0], zo), (0, 0, 1), d=.09, depth=zo - CK[1] - RJ + .01)
    A.screw("DI_Screw", .125, .20, (b - P.BELT_GROOVE, CK[0], zo), (0, 0, -1), "set", into=pu, parent=pu)
    # 凸緣 5：圓盤、四凸面環 24、穿過軸承的長筒
    lobe = [(CK[0] + r * math.cos(a), CK[1] + r * math.sin(a)) for a in np.linspace(0, 2 * math.pi, 72, endpoint=False) for r in (.80 + .06 * math.cos(4 * a),)]
    xe, xs = X_KNOB[0] - .45, X_KNOB[0] - 1.63          # 筒右端、彈簧 3 的座
    xl = x0 - .50                                       # 凸面環 24 左面
    fl = g.cut(g.union(g.cyl((xf, *CK), (xf + .25, *CK), 1.60, 96, ch=.02), g.cyl((xf + .2, *CK), (xf + .50, *CK), .90, 48), _yz(lobe, xl, xl + .25),
                       g.cyl((xf + .4, *CK), (xe, *CK), .60, 56)),
               g.hole((35, *CK), (41, *CK), RJ + .002, 40), g.hole((35, *CK), (xf + .372, *CK), .700, 56), g.hole((xs, *CK), (41, *CK), .325, 40))
    fg = A.add("DI_ClutchFlange", fl, at=(xf, *CK), bevel=0)
    A.oil(fg, (xf + .43, CK[0], CK[1] + .90), (0, 0, 1), d=.07, depth=.66)       # 潤滑手冊 139
    A.add("DI_ClutchWasher", g.cyl((xp1 + .002, *CK), (xp1 + .127, *CK), 1.5625, 96, bore=.75), at=(xp1, *CK), bevel=0)
    # 止動塊 7（軸上）、8（凸緣內）：斜面互推；軸被卡住時把凸緣推離皮帶輪
    a, c, h = xp1 + .20, xp1 + .34, .12                  # 軸塊底面、凸緣塊底面、齒高
    k = 13.0 / h                                        # 斜面：度／吋
    sb = [(-13, a), (0, a + h), (60, a + h), (73, a)]
    top = (c - (a + h) - DOG_GAP) * k
    fb = [(top, c), (top - h * k, c - h), (-70, c - h), (-83, c)]
    A.add("DI_StopBlockShaft", _dogs(xp1 + .03, sb, g.outer(RJ + .001, 40), .66), at=(a, *CK), bevel=0)
    A.add("DI_StopBlockFlange", _dogs(xf + .371, fb, .27, .698), at=(c, *CK), parent=fg, bevel=0)
    # 滾花輪 13 固定在軸端；彈簧 3 頂著它，把凸緣壓向皮帶輪
    kx = X_KNOB
    n = 48
    kn = [(CK[0] + r * math.cos(t), CK[1] + r * math.sin(t)) for i in range(n) for t, r in ((2 * math.pi * i / n, 1.0), (2 * math.pi * (i + .5) / n, .955))]
    kb = A.add("DI_Knob", g.cut(g.union(_yz(kn, kx[0] + .12, kx[1] - .12), g.cyl((kx[0], *CK), (kx[1], *CK), .955, 64, ch=.04)),
                                g.hole((38, *CK), (42, *CK), RJ + .001, 40)), at=(dx(P.DIST_KNOB[0]), *CK), bevel=0, handle=1)
    A.spring("DI_ClutchFlangeSpring", fg, (xs, *CK), kb, (kx[0], *CK), .576, .049, 8, {}, ends="closed")
    cl = A.add("DI_ClutchCollar", g.cyl((xe - .18, *CK), (xe, *CK), 1.02, 56, ch=.02, bore=.601), at=(xe - .1, *CK), parent=fg, bevel=0)
    A.screw("DI_Screw", .125, .42, (xe - .09, CK[0], CK[1] + 1.02), (0, 0, -1), "set", through=[cl], into=fg)
    for a0 in (-30.0, 150.0):                           # 拉簧 16：讓兩個止動塊的斜面保持貼合
        q = [np.array((kx[0] - .22, CK[0] + .84 * math.cos(math.radians(t)), CK[1] + .84 * math.sin(math.radians(t)))) for t in (a0, a0 + 60)]
        A.fuse(cl, g.cyl(q[0] - (.26, 0, 0), q[0] + (.05, 0, 0), .045, 14))
        A.fuse(kb, g.cyl(q[1] - (.05, 0, 0), q[1] + (.25, 0, 0), .045, 14))
        _hooked(A, "DI_ClutchSpring", cl, q[0], .045, kb, q[1], .045, .218, .032, 14, {})
    _clutch_lever(A.raw, cb, x0, xl + .125)
    _belt(A.raw)


CL_PIVOT = (7.08, 69.69)        # 離合器桿支點（世界 Y, Z）：Fig. 6 × Fig. 11 交會 B
CL_WT = (8.52, 68.85)           # 配重橫桿的中心 (Y, Z)：Fig. 11 的皮帶輪後下方 B
CL_Z = 69.60                    # 左端扁掌的底面（擱在調整螺絲 B-236 上）


def _clutch_lever(W3, cb, x0, xm):
    """離合器桿 G-1538（C51-2 p.330–331）：U 形，由皮帶輪兩側的眼套在長銷上，配重橫桿繞過皮帶輪的後下方。

    槽道入口關著時，左端扁掌擱在入口框托架的調整螺絲上；入口一打開，掌失去支撐，配重落下，前臂的尖頭螺絲往上頂住凸面環 24。
    世界座標；x0＝軸座左面，xm＝凸面環的中面。
    """
    fr = "DI_EntranceFrame"
    ex = lambda c, a, b: g.ex("x", g.hull_circles(c), a, b)
    e0, e1 = (34.72, 35.02), (xm - .125, x0 - .03)       # 左、右眼的 X
    zl = CK[1] + S[2] - .86                             # 凸面環轉到最低的點
    yc = CK[0] + S[1]
    s = [ex([(*CL_PIVOT, .27), (*CL_WT, .24)], *e) for e in (e0, e1)]
    s += [ex([(CL_WT[0] - .08, CL_WT[1] + .20, .30), (CL_WT[0] + .06, CL_WT[1] - .16, .30)], e0[0] - .012, e1[1] + .012),
          ex([(*CL_PIVOT, .27), (yc, zl - .56, .17)], xm - .125, xm + .125), g.cyl((xm, yc, zl - .82), (xm, yc, zl - .43), .29, 32),
          ex([(*CL_PIVOT, .20), (8.20, CL_Z + .10, .10)], *e0), g.box(33.05, e0[1], 7.92, 8.42, CL_Z, CL_Z + .16),
          g.box(e1[0] + .01, e1[1] - .01, 7.40, 7.80, 69.40, 69.83)]                                       # 彈簧座
    lv = W3.add("DI_ClutchLever", g.union(*s), (xm, *CL_PIVOT), parent=cb, bevel=0)
    W3.pin("DI_ClutchPin", .25, (e0[0] - .05, *CL_PIVOT), (x0 + .62, *CL_PIVOT), through=(lv, cb), parent=cb)
    W3.screw("DI_Screw", .375, .4375, (x0 + .31, CL_PIVOT[0] + .1265 + .4375, CL_PIVOT[1]), (0, -1, 0), "set", into=cb, parent=cb)      # G-111：3/8-16 × 7/16（C51-2 p.331）
    zt = zl - 1 / 32                                    # 尖端離凸面環 1/32。G-429：3/8-16，螺紋長 1/2，尖端直徑 7/32、長 3/8（C51-2 p.331）
    pt = W3.screw("DI_ClutchLeverPoint", .375, .875, (xm, yc, zt - .875), (0, 0, 1), "set", into=lv, parent=lv)
    W3.cut(pt, g.cut(g.cyl((xm, yc, zt - .375), (xm, yc, zt + .1), .30, 32), g.cyl((xm, yc, zt - .5), (xm, yc, zt + .2), 7 / 64, 28)))
    # 彈簧 G-58 在軸座右臂的內側：上端頂住臂上一片角鐵座，下端壓在桿的配重側
    xs = (e1[0] + e1[1]) / 2
    ld = W3.add("DI_ClutchSpringSeat", g.union(g.box(xs - .19, x0 - .002, 6.60, 7.80, 70.48, 70.54), g.box(x0 - .06, x0 - .002, 6.55, 7.02, 70.12, 70.55)), (xs, 7.6, 70.5), parent=cb, bevel=0)
    W3.screw("DI_Screw", .138, .30, (x0 - .06, 6.78, 70.30), (1, 0, 0), "round", through=[ld], into=cb, parent=cb, hd=.20, hh=.07)
    W3.spring("DI_ClutchLeverSpring", ld, (xs, 7.60, 70.48), lv, (xs, 7.60, 69.83), 11 / 32 - .024, .024, 6, {}, ends="closed")
    # 入口框右側的托架 G-1541，上面的調整螺絲 B-236 與螺帽 B-237 決定桿的平常位置
    a = X_SIDE[1][1]
    y0, y1 = 7.88, 8.46
    bk = W3.add("DI_ClutchLeverBracket", g.union(g.box(a + .002, a + .13, y0, y1, 68.62, 69.86), g.box(a + .002, 33.72, y0, y1, 68.62, 68.80)), (a, 8.17, 69.2), parent=fr, bevel=0)
    xs, ys = 33.42, 8.17
    W3.screw("DI_ClutchLeverScrew", .25, 1.25, (xs, ys, CL_Z - .002 - 1.25), (0, 0, 1), "set", into=bk, parent=bk)
    DR.nut(W3, "DI_ClutchLeverNut", np.array((xs, ys, 68.802)), (0, 0, 1), 1 / 2, 1 / 4, .125, bk)      # C52 p.163 Table 27
    for y in (8.02, 8.32):
        W3.screw("DI_Screw", .138, .3125, (a + .13, y, 69.72), (-1, 0, 0), "round", through=[bk], into=fr, parent=bk, hd=.22)
    W3.pin("DI_ClutchPin", .066, (a + .13, 8.17, 69.45), (a - .12, 8.17, 69.45), through=(bk, fr), parent=fr, fit=.001)      # D-396：.066 × 1/4


def _belt(A):
    """交叉圓皮帶（世界座標）：一端在分類器群，另一端在中間軸。兩股在交叉處沿 X 錯開。"""
    c1, c2 = np.array(P.DIST_KNOB[1:], float), np.array(P.INTER_AXIS, float)
    half, t = _groove()
    r = P.DIST_PULLEY_D[1] / 2 + (R_BELT * math.hypot(1, t) - half) / t + .002
    d = c2 - c1
    D = float(np.hypot(*d))
    u = d / D
    n = np.array((-u[1], u[0]))
    s = 2 * r / D
    mp, mm = u * s + n * math.sqrt(1 - s * s), u * s - n * math.sqrt(1 - s * s)

    def arc(c, m0, mid, m1):
        a0, am, a1 = (math.atan2(q[1], q[0]) for q in (m0, mid, m1))
        d1 = (am - a0 + math.pi) % (2 * math.pi) - math.pi
        d2 = (a1 - am + math.pi) % (2 * math.pi) - math.pi
        return [(XB, c[0] + r * math.cos(a0 + d1 * t), c[1] + r * math.sin(a0 + d1 * t)) for t in np.linspace(0, 1, 28)] + \
               [(XB, c[0] + r * math.cos(am + d2 * t), c[1] + r * math.sin(am + d2 * t)) for t in np.linspace(0, 1, 28)[1:]]

    def run(p, q, off):
        return [(XB + off * math.sin(math.pi * t) ** 2, *(p + (q - p) * t)) for t in np.linspace(0, 1, 26)[1:-1]]
    pts = arc(c1, mp, -u, mm) + run(c1 + mm * r, c2 - mm * r, .175) + arc(c2, -mm, u, -mp) + run(c2 - mp * r, c1 + mp * r, -.175)
    # 皮帶軟、在接頭處解開就拿得下來；拆解時分成兩段，各包住一個輪子再加一股直線。
    # 上輪的正上方是梁，整個上弧往上拿不出來，所以接縫放在兩輪連線的兩端：每段是上輪的一側、一股直線、下輪的另一側。
    # 第一段（上輪前側）先鬆開離開兩輪，往右拿走；第二段（上輪後側）旁邊有離合器桿的銷，先只鬆開下輪那一端，等桿拿走再往後、往右
    na, nr = 55, 24                                     # 弧、直線段的點數
    i, j = na // 2, na + nr + na // 2                   # 上、下弧的中點
    fr, bk = pts[i:j + 1], pts[j:] + pts[:i + 1]

    def loose(a, b, own):
        """沿 n 鬆開：上輪處 a、下輪處 b，中間漸變；第一段同時讓到自己那一側。"""
        def fn(v):
            f = np.clip((v[:, 1:] - c1) @ u / D, 0, 1)
            out = v.copy()
            out[:, 1:] += np.outer(a + (b - a) * f, n)
            if own:
                out[:, 0] += .19 - .175 * np.sin(math.pi * f) ** 2
            return out
        return fn
    for q, c, (a, b), legs in ((fr, c1, (-1.35, 1.35), [(1, 0, 0)]), (bk, c2, (.10, -2.90), [(0, *(n * 1.4)), (1, 0, 0)])):
        q = [np.array(p) for p in q]
        for k, j in ((0, 1), (-1, -2)):                 # 兩段各退 .006：弧上相鄰兩節差 3.6 度，端面斜著相對，退太少外緣會重疊
            q[k] = q[k] + (q[j] - q[k]) * .006 / np.linalg.norm(q[j] - q[k])
        q = [tuple(p) for p in q]
        be = A.add("DI_Belt", g.sweep(q, g.circle(0, 0, R_BELT, 14), ref=(1, 0, 0)), at=(XB, *c), bevel=0)
        A.snap(be, loose(a, b, a < 0))
        A.route(be, legs)
    A.touch("DI_Belt", "DI_ClutchPulley", "圓皮帶壓在 V 槽裡", .30)
    A.touch("DI_Belt", "DR_DistPulley", "圓皮帶壓在 V 槽裡", .30)


def safety(name):
    """distributor_stop：前下螺桿被字模卡住（LMP p.267）。

    下齒輪與兩支上螺桿繼續轉，小拉簧 31 被拉開；下環落後 88 度時，兩個螺旋環的外緣互相頂住，離合器軸停轉。
    皮帶輪仍帶著凸緣轉過約 14 度，止動塊斜面把凸緣推開 OUT，皮墊離開皮帶輪。
    """
    if name != "distributor_stop":
        raise KeyError(name)
    t = 356.0 / W_SCREW                                 # 上環的外緣正好轉到兩軸之間
    lag = 88.0
    return {"state": {"drive": t},
            "over": {"DI_ScrewFrontLower": {"rx": -W_SCREW * t + lag}, "DI_GearLower": {"rx": -lag}, "DI_ClutchFlange": {"x": OUT, "rx": DOG_TURN}},
            "contacts": [("DI_AutomaticUpper", "DI_AutomaticLower"), ("DI_StopBlockShaft", "DI_StopBlockFlange")],
            "clear": [("DI_ClutchWasher", "DI_ClutchPulley")],
            "normal": [("DI_AutomaticUpper", "DI_AutomaticLower"), ("DI_StopBlockShaft", "DI_StopBlockFlange")],
            "skip": ["DI_AutomaticSpring_001", "DI_AutomaticSpring_002", "DI_ClutchSpring_001", "DI_ClutchSpring_002", "DI_ClutchFlangeSpring"]}


def build(A):
    A = _Local(A)
    assert np.allclose(np.array(PI_END) + S, (34.00, 5.30, 66.70)), "雜字滑槽下端是軟管的接口（m12_fittings），不可移動"
    _beam(A)
    _bars(A)
    _bracket_l(A)
    _bracket_r(A)
    _back(A)
    _screws(A)
    _guides(A)
    _box(A)
    _lift(A)
    _shifter(A)
    _entrance(A)
    _clutch(A)
    for s in A.raw.springs:         # 兩端不動的彈簧不需要長度形狀鍵（留著時 Blender 會以預設值 1 顯示，長度多 1 吋）
        if not s["moving"] and s["item"].startswith("DI_"):
            A.raw.items[s["item"]].keys.clear()
