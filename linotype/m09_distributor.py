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
X_BRR = (32.38, 33.48)          # 右軸承座：右緣實機正面照 33.42；齒輪組依同一張照片與軸總成 G-3081 的比例定位（docs/modules/09.md 2e）
X_BIG = (33.54, 33.90)          # 大齒輪 G-50（前上、後）
X_GUP = (33.96, 34.24)          # 前上小齒輪 G-48
X_GLO = (34.30, 34.58)          # 前下齒輪 G-1524
X_GCL = (33.96, 34.58)          # 離合器軸齒輪 G-36（長，同時咬上下兩個）
X_ASP = 34.70                   # 小拉簧 31 所在平面
X_RING = (34.85, 35.03)         # 螺旋自動停止環，收在皮帶輪左面的凹盤裡（LMP Fig. 2-19）；螺桿端再出頭 .02
X_CBR = (37.46, 38.95)          # 離合器軸座的圓筒
KNOB_GAP = .0345                # 平常滾花輪內面與軸承端面的間隙：止動塊脫開後凸緣往左走這麼多
X_KNOB = (X_CBR[1] + KNOB_GAP, 39.68)        # 滾花輪
X_BEAM_R = 38.28                # 梁右端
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


# ── 分類器左端的共用位置（設計座標；世界座標三張實機照與 C51-2 p.304–305 交會，見 docs/modules/09.md 2d） ──
GX = (-5.87, 9.41)              # 推桿導軌 G-241 的左右端
Y_GB = 6.39 - S[1]              # 導軌背面
X_GB, Z_GB = 4.12, 73.73 - S[2]           # 導軌螺絲 A-13（由梁的後面鎖進導軌背後的凸台）
Y_GBOSS = 6.75 - S[1]                     # 導軌凸台與梁的接合面
Y_GBS = 6.305 - S[1] + 1.75               # 螺絲頭座面：A-13 長 1 3/4，尖端留在槽底後面
X_LATCH = (-1.22, 74.79 - S[2])           # 止扣螺絲 G-197 (X, Z) B
Y_ARM = 7.55 - S[1]                       # 梁左臂背面（上導座 G-1354 的安裝面）
UG_SX, UG_SZ, UG_DX = (.90, 2.55), 75.52, (.20, 2.05)      # 上導座兩支 G-152 的 X、世界 Z；定位銷 G-2015 的 X（p.304 臂下緣的兩個小孔，世界 Z 75.3）
BRK_LX, BRK_LZ = 7.99, 75.20              # 左軸承座的 A-13：由後面鎖入，前面被導軌擋住
Y_BLS = 12.30 + 1.75
X_BOLT, BOLT_Z = 5.30, 75.16              # 分類箱螺栓 G-106
Y_HND = 14.15                             # 手柄 G-108 的座面
BOX_PIN = (.485, 75.30)                   # 定位銷 G-246 離螺栓的 X、高 C


def _beam_arm():
    """梁左端往左伸的臂（C51-2 p.304、305）：腹板加外框肋，左端圓角彎下，接到止扣螺絲的凸耳；下緣兩個凸台由後面鎖導軌與上導座。"""
    out = [(4.4, 75.90), (4.4, 77.15), (.35, 77.15), (-.35, 77.02), (-.95, 76.62), (-1.40, 76.10), (-1.52, 75.70), (-.95, 75.62), (-.55, 75.90)]
    rim = g.ex("y", out, 12.42, Y_ARM + .05)
    dish = g.ex("y", [(4.0, 76.12), (4.0, 76.95), (.38, 76.95), (-.27, 76.82), (-.75, 76.42), (-.42, 76.12)], 12.0, 12.70)
    s = [g.cut(rim, dish), g.cyl((X_LATCH[0], Y_GB - .05, X_LATCH[1]), (X_LATCH[0], Y_ARM, X_LATCH[1]), .34, 36),
         g.cyl((X_GB, Y_GBOSS - .05, Z_GB), (X_GB, Y_GBS + .05, Z_GB), .42, 36), g.box(3.72, 4.52, Y_GBOSS, 13.45, Z_GB, 76.0),
         g.cyl((BRK_LX, 13.0, BRK_LZ), (BRK_LX, Y_BLS + .04, BRK_LZ), .38, 36), g.cyl((X_BOLT, 13.0, BOLT_Z), (X_BOLT, Y_HND + .04, BOLT_Z), .42, 36)]
    return s + [g.cyl((x, 12.50, UG_SZ - S[2]), (x, Y_ARM, UG_SZ - S[2]), .36, 32) for x in UG_SX]


# 離合器軸座 G-2260 的安裝板（設計座標）：實機正面、右側照交會，±.1 B。板在梁的前面，螺栓 A-13 由後面鎖入，末端與板面齊平
CB_X, CB_Z, CB_TOP = 37.49, 74.26, 75.07
CB_PLATE = (36.73, 38.25)
CB_FACE = 13.00                           # 板背面與梁的接合面 Y
CB_SEAT = CB_FACE - .45 + 1.75            # 螺栓頭座面：板厚 .45、A-13 長 1 3/4


# ── 梁、軸承座、齒軌 ─────────────────────────────────────────────
def _beam(A):
    """有肋的鑄鐵梁：下塊（嵌齒軌）、長孔下方的大圓緣、上圓緣、開四個長圓孔的腹板；兩端各有一塊帶螺紋孔的平座，貼在拱架凸耳的後面。

    左、右平座之間的正面沒有螺絲頭（實機三張照片、C51-2 p.304）。由上往下：長孔、平的腹板、往前凸的圓緣（設計 Z 75.05–76.05）、退後一點的下塊；
    圓緣與下塊的高度由正面、左側、右側照的稜線解出（±.1）B。背面在齒軌螺絲處往下、往後長出兩個凸耳（C51-2 p.305）。
    右平座以右：上緣依右側照（取前面的平面）緩降到右上圓角，下面是退後一點、低到世界 Z 73.2 的薄板（正面、右側照的下緣 73.1–73.5）B。"""
    xr = X_BEAM_R
    z0, z1 = SLOT_Z
    top = [(xr, 75.05), (38.21, 75.26), (38.07, 75.55), (37.80, 75.73), (37.40, 75.79), (36.66, 75.92), (36.26, 76.06), (35.84, 76.28), (35.42, 76.50), (35.01, 76.66), (34.55, 76.70),
           (34.10, 76.74), (33.88, 77.00), (33.68, 77.75), (33.40, 78.10)]
    web = [(3.95, 75.3), (33.6, 75.3), (33.6, 75.15), (xr, 75.15)] + top[1:] + [(7.7, 78.10), (4.7, 77.65), (3.95, 77.0)]
    s = [g.box(3.95, 33.85, *BEAM_Y, Z_BEAM - .05, 75.74), g.box(33.3, 36.7, 12.55, 12.90, 74.15, 75.6),
         g.ex("y", web, 12.36, 12.90),
         _yz(g.rrect(11.55, 75.05, 13.55, 76.05, .48), 9.05, 31.6), _yz(g.rrect(11.72, z1 + .02, 13.48, 78.15, .40), 7.9, 33.4)]
    # 和拱架凸耳貼合的平座（p.304 兩端帶螺紋孔的方塊）：孔要有 .81 吋的螺紋；後面在翻轉架轂的位置挖一道圓弧讓開
    s += [g.box(a + .02, b - .05, 12.40, 13.38, 75.5, 77.9) for a, b in FR.EAR_X]
    # 右螺桿座的座：下緣低於梁底，A-13 由後面穿過（和離合器軸座同一種做法；正面照的灰色方板上只看得到螺栓末端）
    s.append(g.box(BRK_RB[0] - .06, BRK_RB[1] + .06, 11.70, BRK_RSEAT + .05, BRK_RZ0 - .06, 75.2))
    # 離合器軸座 G-2260 的安裝座：前面銑平，後面是螺栓凸台，下半圓低於梁底（LMP Fig. 1-19 編號 28）
    s += [g.ex("y", [(36.45, 74.77), (xr, 74.77)] + top[:6] + [(36.45, 75.95)], 12.36, 13.50), g.ex("y", g.hull_circles([(CB_X, CB_Z, .53), (CB_X, CB_Z + .9, .53)]), 12.8, 13.50), g.cyl((CB_X, 13.2, CB_Z), (CB_X, CB_SEAT + .04, CB_Z), .50, 36)]
    # 齒軌螺絲的凸耳：兩翼貼著齒軌背面，中間的圓柱往後伸到螺絲頭的座面
    yb, zb = Y0 + .182, BAR_BOLT_Z
    for x in BAR_BOLT_X:
        s += [g.ex("y", [(x - 1.35, 74.95), (x - 1.25, 74.62), (x - .50, zb - .36), (x + .50, zb - .36), (x + 1.25, 74.62), (x + 1.35, 74.95)], yb - .04, 13.40),
              g.ex("y", g.hull_circles([(x, zb, .44), (x, zb + .75, .40)]), yb - .04, BAR_BOLT_Y + .05)]
    # 後螺桿翻轉軸的鉸座（G-7、G-201）貼在腹板背面，螺栓 A-13 由前面鎖入
    for (a, b), (yf, zb_, r, zl, zh) in zip(X_HINGE, HINGE_BOLT):
        xm = (a + b) / 2
        s += [g.box(a - .06, b + .06, 12.6, HINGE_Y + .06, zl - .08, zh), g.cyl((xm, yf - .05, zb_), (xm, 12.6, zb_), r, 36)]
    s += _beam_arm()
    holes = [g.ex("y", g.hull_circles([(a + (z1 - z0) / 2, (z0 + z1) / 2, (z1 - z0) / 2), (b - (z1 - z0) / 2, (z0 + z1) / 2, (z1 - z0) / 2)]), 12.30, 12.96)
             for a, b in SLOTS]
    it = A.add("DI_Beam", s, at=(20.0, Y0, Z_BEAM), minus=holes, cast=dict(fillet=.16, round_=.06, voxel=.10, fine=True))
    lug = [(x - 1.40, x + 1.40) for x in BAR_BOLT_X]    # 凸耳的 X 範圍：梁底面不可銑到它
    gaps = [(4.58, lug[0][0]), (lug[0][1], lug[1][0]), (lug[1][1], BRK_RB[0])]
    A.cut(it, *[g.box(a, b, 10, 15, 73.4, Z_BEAM) for a, b in gaps], *[g.box(a - .01, b + .01, 10, yb - .001, 73.2, Z_BEAM) for a, b in lug],
          g.box(3, 8.28, 10.7, BEAM_Y[0], 74.4, 75.72), g.box(8.2, 34.6, 10.7, BEAM_Y[0], 73.4, 75.03),
          g.box(4.52, BRK_RB[0] - .13, Y0 - .182, yb, 74.2, Z_SLOT),
          # 右螺桿座的座：底面、右面、後面的螺栓頭座面；右面同時是大齒輪左邊的空間
          g.box(32, 33.6, 10, 15, 73.2, BRK_RZ0), g.box(BRK_RB[1], 36.6, 10, 15, 73.2, 74.20), g.cyl((BRK_RX, BRK_RSEAT, BRK_RZ), (BRK_RX, BRK_RSEAT + .6, BRK_RZ), .50, 40),
          # 平座：前面和凸耳貼合，四周留 .06–.12；後面讓開翻轉架的轂
          *[g.box(a - .12, b + (.02 if i else .12), 10, FR.EAR_Y[1] - S[1], low[-1][1] - S[2] - .06, 78.4) for i, ((a, b), low) in enumerate(zip(FR.EAR_X, FR.EAR_LOW))],
          *[g.cyl((a - .06, *BACK_SH), (b + .06, *BACK_SH), .86, 48) for a, b in BACK_HUB],
          g.box(36.6, 41, 10, CB_FACE, 73, CB_TOP + .06), g.box(xr, 41, 10, 15.5, 73, 77), g.cyl((CB_X, CB_SEAT, CB_Z), (CB_X, CB_SEAT + .6, CB_Z), .56, 40))
    # 左端：前面是推桿導軌的位置，連同分類箱舌片前面的薄片一起銑掉；左臂的前後加工面
    A.cut(it, g.box(4.52, GX[1] + .10, 10.5, Y0 - .181, 73.4, 75.66), g.cyl((X_BOLT, 12.0, BOLT_Z), (X_BOLT, 12.54, BOLT_Z), .51, 40), g.box(-2.5, 4.53, 10.5, Y_GB + .002, 73.4, 75.95),
          g.cyl((X_GB, 11, Z_GB), (X_GB, Y_GBOSS + .001, Z_GB), .60, 40), g.cyl((X_LATCH[0], 11, X_LATCH[1]), (X_LATCH[0], Y_GB + .002, X_LATCH[1]), .60, 40),
          g.cyl((X_GB, Y_GBS, Z_GB), (X_GB, Y_GBS + .6, Z_GB), .56, 40), g.box(-.5, 3.4, Y_ARM + .001, 14.6, 75.2, 77.6),
          g.cyl((BRK_LX, Y_BLS, BRK_LZ), (BRK_LX, Y_BLS + .6, BRK_LZ), .46, 36), g.cyl((X_BOLT, Y_HND, BOLT_Z), (X_BOLT, Y_HND + .4, BOLT_Z), .60, 40))
    # 分類箱定位銷 G-246 的直槽：開口朝下，箱子才能直直放下
    for d in (-1, 1):
        x = X_BOLT + d * BOX_PIN[0]
        A.cut(it, g.ex("y", g.ccw([(x - .096, 74.4), (x + .096, 74.4), (x + .096, BOX_PIN[1] + .045), (x + .045, BOX_PIN[1] + .097), (x - .045, BOX_PIN[1] + .097), (x - .096, BOX_PIN[1] + .045)]), 12.7, 13.03))
    A.cut(it, *[g.cyl((x, BAR_BOLT_Y, zb), (x, BAR_BOLT_Y + .6, zb), .60, 40) for x in BAR_BOLT_X])
    for (a, b), (yf, zb_, r, zl, zh) in zip(X_HINGE, HINGE_BOLT):
        A.cut(it, g.box(a - .3, b + .3, HINGE_Y, HINGE_Y + .8, zl - .20, 77.6 if a < 20 else 78.4), g.cyl(((a + b) / 2, yf - .8, zb_), ((a + b) / 2, yf, zb_), .60, 40))
    # 梁的固定：C51-2 p.309 的 G-4029（左）、G-3819（右），5/8-11 × 1 5/16，由前面穿過拱架的凸耳鎖進平座
    # 左邊頭下多一片墊圈 F-592（1/16）：目錄列三種厚度（1/16、1/32、1/64），用來調左端
    W3, ye = A.raw, FR.EAR_Y[0]
    for part, (x, z), w in zip(("DI_BeamBoltLeft", "DI_BeamBoltRight"), FR.BEAM_BOLT, (1 / 16, 0.0)):
        W3.route(W3.screw(part, .625, 1.3125, (x, ye - w, z), (0, 1, 0), "hex", through=["FR_Arch"], into=it, parent=it, hd=.9375, hh=.42, spot=.55), [(0, -1.40, 0), (0, 0, 1)])
        if w:
            W3.cut("FR_Arch", g.cyl((x, ye - .2, z), (x, ye, z), .571, 40))
            DR.washer(W3, "DI_BeamBoltWasher", (x, ye - .0005, z), (0, -1, 0), .55, .325, w - .001, it)
    _level_screws(A, it)
    _side_adjust(A, it)
    return it


LEVEL_X, LEVEL_Y, LEVEL_Z = (9.80, 30.80), 12.47, 75.98      # 垂直調整螺絲的 X（p.304 讀得世界 X 約 10.4、30.5，讓開長孔）、Y、螺帽座面


def _level_screws(A, beam):
    """垂直調整螺絲 E-194 與螺帽 C-93 各兩個（C51-2 p.304、308–309）：直立在梁前面的圓緣上，槽口朝上，兩支都在齒軌螺絲旁邊。
    尖端頂住齒軌上緣、用來調齒軌的高低（LMP Fig. 7-18 說齒軌與隔片間隙 .043 可以調）是推定 C。上方的腹板挖凹，螺絲與螺帽先往上、再往前拿。"""
    z0 = Z_SLOT - .0015                                 # 齒軌上緣在 Z_SLOT − .003
    for x in LEVEL_X:
        A.cut(beam, g.cyl((x, LEVEL_Y, LEVEL_Z), (x, LEVEL_Y, 77.26), .31, 36), g.box(x - .31, x + .31, 11, LEVEL_Y, LEVEL_Z, 77.26))
        s = A.screw("DI_LevelScrew", .375, 1.1875, (x, LEVEL_Y, z0 + 1.1875), (0, 0, -1), "set", into=beam, parent=beam)
        A.route(s, [(0, 0, .46), (0, -1, 0)])
        A.route(DR.nut(A, "DI_LevelNut", (x, LEVEL_Y, LEVEL_Z + .0005), (0, 0, 1), .5, .125, .1875, s), [(0, 0, .80), (0, -1, 0)])


SIDE_LUG = (35.20, 6.19, 74.38)                 # 側向調整螺絲座 G-2043 的中心 X、螺絲軸的世界 Y、Z：右側照的方塊 X 34.8–35.4、螺絲 Z 74.3–74.5 B


def _side_adjust(A, beam):
    """側向調整（C51-2 p.304、308–309，31 型）：方塊 G-2043 以帶螺紋的柄穿過梁右端的腹板、背面一個螺帽 I-186；
    一字槽螺絲 G-2023 水平旋過方塊，左端頂著拱架右凸耳的右面，用另一個 I-186 鎖住：鬆開梁的兩支螺栓後，由它推定分類器的左右位置（用途由位置推定 C）。
    實機右側照的螺絲比這裡右 .7 吋、螺帽退到右端，是沒有頂到凸耳的狀態；這裡照 p.304 的螺帽靠住方塊。"""
    W3 = A.raw
    x, y, z = SIDE_LUG
    yw, yb = 12.36 + S[1], 12.90 + S[1]                 # 腹板的前、後面
    A.cut(beam, g.box(33.5, 36.6, 10.5, 12.36, 73.4, 75.58), g.box(x - .36, x + .36, 10.5, 12.36, z - S[2] - .56, z - S[2] + .56), g.cyl((x, 12.90, z - S[2]), (x, 13.5, z - S[2]), .42, 36))
    lg = W3.add("DI_SideAdjustLug", g.union(g.box(x - .30, x + .30, y - .29, yw - .0015, z - .52, z + .52), g.cyl((x, yw - .05, z), (x, yb + .31, z), .1875, 32, ch=.02)), (x, y, z), parent=beam, bevel=0)
    W3.cut(beam, g.hole((x, yw - .1, z), (x, yb + .2, z), .1895, 28))
    DR.nut(W3, "DI_SideAdjustNut", np.array((x, yb + .001, z)), (0, 1, 0), 5 / 8, .25, 3 / 16, lg)
    x0 = FR.EAR_X[1][1] + .0015
    s = W3.screw("DI_SideAdjustScrew", .375, 2.25, (x0 + 2.25, y, z), (-1, 0, 0), "set", into=lg, parent=lg)
    W3.cut(lg, g.hole((x - .4, y, z), (x + .4, y, z), .1895, 28))
    DR.nut(W3, "DI_SideAdjustNut", np.array((x + .301, y, z)), (1, 0, 0), 5 / 8, .25, 3 / 16, s)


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
HINGE_Y = 12.82                                 # 梁上鉸座面的 Y
# 左、右鉸座的螺栓 A-13：前面座面 Y、螺栓高、凸台半徑、鉸座下緣、梁背座塊的上緣。右邊那支由正面照（腿與凸耳之間的縫）、右側照交會在世界 (34.27, 頭 Y 6.6, 75.1)，
# 比左邊低約 .9。翻轉軸不動，螺栓高和軸重疊，尖端只能到軸承孔前面，所以座面比照片往前約 .8 吋 B
HINGE_BOLT = ((12.24, 76.97, .56, 76.03, 77.42), (11.96, 76.08, .48, 75.62, 76.62))
BACK_HUB = ((6.35, 7.55), (32.35, 33.50))       # 兩臂的筒：右臂緊鄰鉸座（LMP Fig. 1-19）
HOOK = (14.32, 77.38)                           # 上鉤橫筒的軸 (Y, Z) C：在鉸座頂上（p.305），離翻轉軸 1.06，柱塞在臂轂的外面經過
BACK_STRUT = ((6.60, 7.445), (32.97, 33.47))    # 兩臂往下伸的部分：右臂夾在螺紋右端與大齒輪之間


def _back(A):
    """後螺桿架在兩臂 G-13（左）、G-15（右）的下端，臂以銷 G-16 固定在軸 G-14 上，軸在兩個鉸座裡轉：清理時整組往後上方翻開。
    臂上的調整螺絲 G-113（螺帽 C-93）頂住梁的背面，左臂的方窗由彈簧片 G-18 勾住。鉸座頂上的橫筒裝上鉤（柱塞 G-129、彈簧 G-130、螺絲 G-131），
    翻轉架翻過頂之後，柱塞擋住臂的背面，不讓它掉回來（C51-2 p.305 兩端的剖面）。"""
    y, z = BACK_SH
    x0, x1, x2, x3 = X_HINGE[0][0] + .02, BACK_HUB[0][0] - .05, BACK_HUB[1][1] + .05, X_HINGE[1][1] - .02
    sh = A.add("DI_BackShaft", g.turned((0, y, z), (1, 0, 0), [(x0, .23), (x0 + .02, .25), (x1, .25), (x1, .50), (x2, .50), (x2, .25), (x3 - .02, .25), (x3, .23)], 48), at=(20, y, z), parent="DI_BackHingeLeft", bevel=0)
    A.turn(sh, (1, 0, 0))
    for (a, b), (yf, zb, _, zl, _), zd, name in zip(X_HINGE, HINGE_BOLT, (76.20, 76.45), ("DI_BackHingeLeft", "DI_BackHingeRight")):
        xm = (a + b) / 2
        hk = (lambda x: x) if xm < 20 else (lambda x: 39.47 - x)
        m = g.union(g.box(a, b, HINGE_Y + .001, 13.98, zl, 77.40), g.cyl((a, y, z), (b, y, z), .46, 40), g.box(a, b, 13.6, 14.05, 75.90, 77.0),
                    g.cyl((hk(5.05), *HOOK), (hk(6.25), *HOOK), .20, 32), g.box(*sorted((hk(5.05), hk(5.88))), 13.60, HOOK[0], 77.10, 77.50))
        if xm > 20:                                     # 右側照的梁右端上緣沒有方塊凸出來：頂面往前斜下，前緣世界 Z 75.92（左鉸座的螺栓高，切不得）；斜面是推定 C
            m = g.cut(m, g.ex("x", [(12.5, 76.80), (13.90, 77.36), (14.16, 77.56), (14.16, 78.2), (12.5, 78.2)], a - .5, b + .5))
        h = A.add(name, g.cut(m, g.hole((a - .1, y, z), (b + .1, y, z), .252, 40)), at=(xm, y, z), parent="DI_Beam", mat="CastIronPaint", bevel=.03)
        A.route(A.screw("DI_BackHingeScrew", .5, 1.75, (xm, yf, zb), (0, 1, 0), "hex", through=["DI_Beam"], into=h, parent="DI_Beam"), [(0, -1.80, 0), (0, 0, 1)])
        xd = xm + (.33 if xm < 20 else -.33)            # G-7、G-201 是左右件（C51-2 p.309 分列兩個料號，p.308 同一張圖）：銷都在內側
        A.pin("DI_BackHingeDowel", 5 / 32, (xd, 12.385, zd), (xd, 12.385 + 11 / 16, zd), through=("DI_Beam", h), parent="DI_Beam", fit=.001)
        # 上鉤：彈簧 G-130（外徑 .200、線徑 .048、6 圈、自由長 1/2，C51-2 p.410）由外端的螺絲 G-131 壓著，把柱塞往臂那一側推出
        A.cut(h, g.hole((hk(4.9), *HOOK), (hk(6.06), *HOOK), .108, 24), g.hole((hk(5.95), *HOOK), (hk(6.4), *HOOK), .072, 20))
        d = np.array((1.0 if xm < 20 else -1.0, 0, 0))
        q = np.array((hk(5.718), *HOOK))
        pl = A.add("DI_BackHook", g.turned((0, 0, 0), (0, 0, 1), [(0, .105), (.341, .105), (.341, .069), (.97, .069), (1.03, .040)], 24), q, g.basis(d), h, local=True, bevel=0)
        s = A.screw("DI_BackHookScrew", .25, .25, (hk(5.05), *HOOK), d, "fil", into=h, parent=h, hd=.32, hh=.10)
        A.spring("DI_BackHookSpring", s, (hk(5.301), *HOOK), pl, (hk(5.717), *HOOK), .152, .048, 4, {}, ends="closed")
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


# 右邊前螺桿座的螺栓 A-13：由梁的後面鎖入，末端和方板的前面齊平。正面照的灰色方板（取世界 Y 5.6）：頂 Z 73.8、螺栓末端 (32.46, 73.05)、左上角一支小銷；
# 板上沒有六角頭（C51-2 p.310 的 G-3568 也是一個通孔）。X 比照片右 .28，讓開護罩右臂的圓筒；左邊那支見 BRK_LX B
BRK_RX, BRK_RZ, BRK_RSEAT = 32.74, 74.10, 11.40 + 1.75
BRK_RB, BRK_RZ0, BRK_RTOP = (32.345, 33.42), 73.705, 74.90   # 梁上這塊座的左右、底面；方板的頂
LV_EYE = (32.98, 33.94)                         # 右螺桿座下端托長銷的眼（LMP Fig. 1-19 編號 19）的 X
LV_SPR = (33.23, 70.35, 6.50)                   # 離合器桿彈簧 G-58 的 X、Z、前端座面 Y（世界座標）C：盲孔開在這條腿的背面


def _bracket_l(A):
    a, b = X_BRL
    zg = 72.93 - S[2]                                   # 推桿導軌的下緣：托前螺桿的腿在它下面，往後繞過它的背面再往上貼梁
    leg = g.fillet([(11.30, 71.36), (12.24, 71.36), (12.24, zg - .03), (11.30, zg - .03)], [.3, .02, .02, .1])
    # 後螺桿由翻轉架的左臂 G-13 托著（_back），這一件只托兩支前螺桿
    y0, yb, x1 = Y_GB + .03, Y0 + .182, 8.46            # 直板嵌在梁底槽的左端（這一段沒有齒軌），背面貼槽的後壁
    s = [_yz(leg, a, b), g.box(a, b, 11.40, 12.80, 73.36, zg - .03), g.box(a, x1, y0 - .02, 12.80, 73.36, 74.74), g.box(a, x1, 12.60, 13.45, 74.18, 74.74), g.box(7.52, x1, y0 - .05, yb + .05, 74.19, 75.53)]
    it = A.add("DI_BracketL", s, at=((a + b) / 2, *UP), cast=dict(fillet=.12, round_=.05, voxel=.06, adaptivity=.02))
    A.cut(it, g.box(3, 9, yb - .001, 15, Z_BEAM, 76), g.box(3, 7.52, 10.5, 15, Z_BEAM - .001, 76), g.box(3, 9.5, 10.5, y0, zg - .02, 76), g.box(3, 9, 10.5, 15, Z_SLOT - .01, 76),
          g.box(a - 1, b + .001, 12.20, 13.00, 71, 73.36), g.box(b, 9, 11, 14.2, 71, 74.20), g.box(a - 1, a, 10.9, 14, 71, 76), g.box(x1, 9, 10.9, 14, 73, 76))
    A.route(A.screw("DI_BracketScrew", .5, 1.75, (BRK_LX, Y_BLS, BRK_LZ), (0, -1, 0), "hex", through=["DI_Beam"], into=it, parent="DI_Beam"), [(0, 1.80, 0), (0, 0, -1)])
    _bracket_key(A, it, 7.99, yb, 74.85)
    for q in (7.75, 8.25):
        A.screw("DI_Screw", .3125, .70, (q, 13.22, 74.20), (0, 0, 1), "hex", through=[it], into="DI_Beam")
    for p in (UP, LO):
        _bearing_x(A, *X_BRL, p, it, 11.30)


def _bracket_key(A, it, x, y, z, w=.15, L=.88):
    """導鍵 G-3566：方條橫放，一半嵌在梁的座面、一半嵌在螺桿座背面的橫槽（C51-2 p.310 G-3567、G-3568 背面都有一道橫槽）；高度 C。"""
    h = w / 2
    A.add("DI_BracketKey", g.box(x - L / 2, x + L / 2, y - h, y + h, z - h, z + h, ch=.01), at=(x, y, z), parent="DI_Beam", bevel=0)
    A.cut("DI_Beam", g.box(x - L / 2 - .002, x + L / 2 + .002, y - .3 * w, y + h + .001, z - h - .001, z + h + .001))
    A.cut(it, g.box(x - 2, x + 2, y - h - .002, y + .02, z - h - .001, z + h + .001))


def _bracket_r(A):
    """右螺桿座 G-3568（C51-2 p.310：圖版上下顛倒放）：上面方板鎖在梁的前面，中間三個軸承（前上、前下螺桿與離合器軸），下面一條腿往後伸，眼裡是離合器桿的長銷。"""
    a, b = X_BRR
    e0, e1 = LV_EYE
    pv = dyz(CL_PIVOT)
    zm = BRK_RZ0 - .01
    o = g.fillet([(11.28, 71.34), (12.45, 71.34), (12.62, zm + .05), (11.28, zm + .05)], [.35, .35, .05, .1])
    s = [_yz(o, a, b), g.box(a, b, 11.38, 11.95, 73.4, BRK_RTOP + .04),
         _yz(g.hull_circles([(*CK, .45), (11.70, CK[1], .45)]), a, b), _yz(g.hull_circles([(12.05, 71.75, .40), (*pv, .30)]), e0, b),
         g.cyl((e0, *pv), (e1, *pv), .30, 36), g.cyl((e1 - .30, pv[0], pv[1]), (e1 - .30, pv[0] + .50, pv[1]), .30, 32)]
    it = A.add("DI_BracketR", s, at=((a + b) / 2, *UP), cast=dict(fillet=.12, round_=.05, voxel=.07, adaptivity=.02))
    A.cut(it, g.box(32, 36, BEAM_Y[0] - .002, 15, zm, 76), g.box(31, a, 10, 15, 71, 76), g.box(b, 36, 9, 15, 71.0, 76), g.box(e1, 36, 9, 15, 69, 71.1), g.box(31, 36, 9, 15, BRK_RTOP, 76),
          g.box(32, 36, 9, 11.40, zm, 76), g.hole((LV_SPR[0], LV_SPR[2] - S[1], LV_SPR[1] - S[2]), (LV_SPR[0], 14.0, LV_SPR[1] - S[2]), .19, 32))
    A.route(A.screw("DI_BracketScrew", .5, 1.75, (BRK_RX, BRK_RSEAT, BRK_RZ), (0, -1, 0), "hex", through=["DI_Beam"], into=it, parent="DI_Beam"), [(0, 1.80, 0), (0, 0, -1)])
    A.pin("DI_BracketDowel", .1875, (32.55, 11.402, 74.68), (32.55, 11.402 + .875, 74.68), through=(it, "DI_Beam"), parent="DI_Beam", fit=.001)        # I-667 3/16 × 7/8
    _bracket_key(A, it, 32.93, BEAM_Y[0], 74.47)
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
    # 齒輪的銷：G-51 穿過後大齒輪與螺桿（垂直），H-56 穿過前上小齒輪；孔都鑽穿到齒頂。定時銷 G-179 較短、錯開 90 度（方位 C）
    for part, d, L, x, ax, gr, sc in (("DI_GearPin", 5 / 32, 1.3125, X_BIG[0] + .11, BK, big[1], "DI_ScrewBack"), ("DI_GearUpperPin", 5 / 32, .9375, sum(X_GUP) / 2, UP, gu, "DI_ScrewFrontUpper")):
        A.pin(part, d, (x, ax[0], ax[1] + L / 2), (x, ax[0], ax[1] - L / 2), through=(gr, sc), parent=gr, fit=.001)
        A.cut(gr, g.hole((x, ax[0], ax[1] + .3), (x, ax[0], ax[1] + 1.0), d / 2 + .002, 24))
    x = X_BIG[1] - .09
    A.pin("DI_GearTimePin", .120, (x, BK[0] + .66, BK[1]), (x, BK[0] + .66 - .5625, BK[1]), through=(big[1], "DI_ScrewBack"), parent=big[1], fit=.001)
    A.cut(big[1], g.hole((x, BK[0] + .5, BK[1]), (x, BK[0] + 1.0, BK[1]), .062, 24))
    for s in ("DI_ScrewBack", "DI_ScrewFrontUpper", "DI_ScrewFrontLower"):
        A.touch(s, "MG_Matrix", "牙推面推字模耳", .02)
    A.touch("DI_Bar", "MG_Matrix", "字模齒掛在軌肋斜面上", .02)
    _rings(A)
    _gear_guards(A)


def _gear_guards(A):
    """大齒輪的兩件護罩（C51-2 p.304–305、308–311）。後面 G-1566 是 C 形環，罩住後螺桿右端的齒輪外圈與右面（EP31 Fig. 11 看到的圓環），
    一支 BB-148 鎖在右臂 G-15；前面 G-1567 罩住前上螺桿齒輪的上前方，BB-148 與定位銷 D-657 裝在右軸承座。開口讓開離合器軸齒輪。"""
    def shell(c, a0, a1, ri):
        def sec(r0, r1):
            q = [math.radians(a) for a in np.linspace(a0, a1, int((a1 - a0) / 5) + 1)]
            return [(c[0] + r1 * math.cos(t), c[1] + r1 * math.sin(t)) for t in q] + [(c[0] + r0 * math.cos(t), c[1] + r0 * math.sin(t)) for t in q[::-1]]
        return [_yz(sec(ri, .95), xo - .05, xo), _yz(sec(.90, .951), b + .02, xo - .001)]
    b, xo = X_BRR[1], X_BIG[1] + .085                   # 兩件都鎖在右螺桿座、右臂的右面（X b），外面的圓環在齒輪右面外 .035
    y, z = BK
    u = np.array((math.cos(math.radians(66)), math.sin(math.radians(66))))
    at = lambda r, w: tuple(np.array(BK) + u * r + np.array((-u[1], u[0])) * w)
    p, xb = at(1.18, 0), BACK_STRUT[1][1] + .003
    bk =A.add("DI_GearGuardBack", g.union(*shell(BK, -130, 106, .60), _yz([at(.92, -.24), at(1.36, -.24), at(1.36, .24), at(.92, .24)], xb, xb + .05)), at=(b, *BK), parent="DI_BackArmRight", bevel=0)
    A.screw("DI_GearGuardScrew", .164, .3125, (xb + .05, *p), (-1, 0, 0), "round", through=[bk], into="DI_BackArmRight", parent=bk)
    A.route(bk, [(.55, 0, 0), (0, 1, 0)])
    fr = A.add("DI_GearGuardFront", g.union(*shell(UP, 40, 170, .66), _yz([(11.42, 73.82), (11.73, 73.90), (11.73, 74.78), (11.42, 74.78)], b + .003, b + .053)), at=(b, *UP), parent="DI_BracketR", bevel=0)
    # 耳片貼在方板的右側面，螺絲在下、定位銷在上（p.310 的 G-1567 圖版兩孔上下排）
    A.screw("DI_GearGuardScrew", .164, .3125, (b + .053, 11.575, 74.14), (-1, 0, 0), "round", through=[fr], into="DI_BracketR", parent=fr)
    A.pin("DI_GearGuardDowel", 3 / 32, (b + .055, 11.575, 74.56), (b - .195, 11.575, 74.56), through=(fr, "DI_BracketR"), parent="DI_BracketR", fit=.001)
    A.route(fr, [(.55, 0, 0), (0, -1, 0)])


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
    # 止銷 D-1012：打在下齒輪上，伸進環左面的弧槽。環落後約 95 度時頂到槽端，小拉簧不會被拉過頭；自動停止在落後 88 度時就先發生（safety）
    rp, sl = .31, .050
    A.pin("DI_GearLowerStopPin", 3 / 32, (34.32, LO[0], LO[1] + rp), (34.32 + 9 / 16, LO[0], LO[1] + rp), through=("DI_GearLower",), parent="DI_GearLower", fit=.0005, ch=.01)
    q = [math.radians(v) for v in np.linspace(90, -5, 25)]
    p = [(LO[0] + (rp + sl) * math.cos(v), LO[1] + (rp + sl) * math.sin(v)) for v in q] + [(LO[0] + (rp - sl) * math.cos(v), LO[1] + (rp - sl) * math.sin(v)) for v in q[::-1]]
    e = [(LO[0] + rp * math.cos(v), LO[1] + rp * math.sin(v)) for v in (q[0], q[-1])]
    A.cut(lo, _yz(g.ccw(p), X_ASP + .05, 34.895), *[g.hole((X_ASP + .05, *c), (34.895, *c), sl, 24) for c in e])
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


def _quarter(A, it):
    """彈簧繞自己的軸轉 90 度：掛柱沿 Y、彈簧在 XZ 面內時，_hooked 給的鉤平面剛好和柱平行。長度形狀鍵一起轉。"""
    Q = np.array([(0, -1, 0), (1, 0, 0), (0, 0, 1.0)])
    it.mesh = it.mesh.xf(Q)
    for k in it.keys:
        it.keys[k] = np.asarray(it.keys[k]) @ Q.T
    return it


def _big_loops(A, it, rb):
    """把拉簧兩端的半圓鉤換成半徑 rb（線中心）的大圈，圈心在彈簧軸上：簧身細、掛柱粗時，簧身才不會碰到柱。長度形狀鍵一起重做。"""
    s = A.springs[-1]
    assert s["item"] == it.name and s["ends"] == "hook"
    L, R, d, n, k = s["L"], s["D"] / 2, s["d"], s["n"], g.WSEG
    lo = [(rb * math.cos(math.radians(a)), 0.0, rb + rb * math.sin(math.radians(a))) for a in np.linspace(-240, 50, 25)]
    z0 = 2 * rb + d

    def path(L):
        m = int(round(n * 14))
        mid = [(R * math.cos(g.TAU * n * i / m), R * math.sin(g.TAU * n * i / m), z0 + (L - 2 * z0) * i / m) for i in range(m + 1)]
        return lo + mid + [(x, y, L - z) for x, y, z in lo[::-1]]
    c0, c1 = np.array(path(L)), np.array(path(L + 1.0))
    it.mesh = g.sweep([tuple(p) for p in c0], g.circle(0, 0, d / 2, k), ref=(0, 0, 1))
    A.shape(it, "len", g.Mesh(np.asarray(it.mesh.v) + np.repeat(c1 - c0, k, 0), it.mesh.f, it.mesh.m))
    return it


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


X_LOW = (8.15, 8.42)            # 下軌在軌肩後面斜下收掉的範圍（C51-2 p.284 的 G-1460、G-645 右端是斜的）；再往右字模由螺桿帶著、耳走在上軌
Z_CUT = 72.28                   # 後板下段（往右伸到 X_BK，鎖抬升片止擋 G-3190）的頂
X_BK = 7.70
Z_ROW = (73.395, 73.20, 72.14, 71.165)          # 四排扣件的高：板、齒條、上軌、下軌
RAILS = {"uf": "DI_BoxRailFrontUpper", "ub": "DI_BoxRailBackUpper", "lf": "DI_BoxRailFrontLower", "lb": "DI_BoxRailBackLower"}
LEAF = (6.50, 8.32, 72.165, 72.25)              # 前上軌內面的彈簧槽 (X, X, Z, Z)
D6 = .138                                       # 6-48 螺絲的直徑
X_CAM = (4.975, 5.24, 5.50)                     # 抬升凸輪：凸輪面最低處、圓盤右面、轂右端
MY = Y0 - P.MAT_BODY / 2                        # 字模身的前緣


def _rail(kind):
    """分類箱軌：kind ＝ uf、ub、lf、lb（上前、上後、下前、下後）。頂面高度照 path.box_rail。"""
    up, front = kind[0] == "u", kind[1] == "f"
    y0, y1 = RF if front else RB
    base = ZB + (P.MAT_H - P.MAT_UEAR if up else 0.0)
    zb = 72.02 if up else 71.03
    b0, b1 = (72.17, 72.07) if kind == "uf" else (zb, zb)           # 前上軌的下緣是斜的，讓開前下螺桿
    rings = []
    for x, q in ((4.0, 0), (XS + .0002, 0), (XS + .0008, 1), *(((dx(W.RAMP[0]), 1), (dx(W.RAMP[1]), 1), (X_END, 1)) if up else ((X_LOW[0], 1), (X_LOW[1], 2)))):
        zt = zb + .07 if q == 2 else base - (.0006 if up else .003) + (_rail_h(x) if q else 0.0)
        rings.append([(x, y, z) for y, z in ((y0, b0), (y1, b1), (y1, zt), (y0, zt))])
    m = [g.loft(rings)]
    z0, z1 = (72.02, ZB + .984 - .02) if up else (71.03, ZB - .02)
    m.append(g.box(4.05, BOX_X[1] if front or up else X_BK, *((PF[1] + .0004, y1 - .01) if front else (y0 + .01, PB[0] - .0004)), z0, z1))      # 與板貼合的座
    if kind == "uf":                # 兩支前螺桿之間的筋
        m.append(_yz([(11.98, 72.395), (12.10, 72.39), (12.20, 72.20), (12.24, 72.20), (12.24, 72.27), (12.214, 72.275), (12.214, 72.47),
                      (11.98, 72.47)], 7.56, X_END))        # 耳的前緣在 Y 12.225，筋不可越過
    return g.union(*m)


def _box(A):
    a, b = BOX_X
    # 托架 G-3311：直立的舌片貼在梁底槽的後壁，上緣開 U 形槽（C51-2 p.284）；螺栓 G-106 由前面穿過，梁後面的手柄 G-108 一轉就鬆，箱子直直往下拿
    yt, yb = 12.525, Y0 + .1805                         # 舌片前、後面；前面留給墊圈與螺栓頭（再前面是推桿導軌的背面 12.19）
    body = g.union(g.box(a, b, PF[1] + .001, PB[0] - .001, 72.62, 73.52), g.box(X_BOLT - .77, X_BOLT + .77, yt, yb, 73.4, 75.44))
    br = A.add("DI_BoxBracket", body, at=(5.6, Y0, 73.0), bevel=.01)
    A.cut(br, g.box(a - 1, b + 1, Y0 - .152, Y0 + .152, 72, 73.315), g.box(X_BOLT - .26, X_BOLT + .26, 12, 13.2, BOLT_Z, 76), g.cyl((X_BOLT, 12, BOLT_Z), (X_BOLT, 13.2, BOLT_Z), .26, 32))
    bo = A.screw("DI_BoxBolt", .5, 3.75, (X_BOLT, yt - .1265, BOLT_Z), (0, 1, 0), "hex", into="DI_Beam", parent="DI_Beam", hd=.75, hh=.18)
    DR.washer(A, "DI_BoxBoltWasher", (X_BOLT, yt - .0005, BOLT_Z), (0, -1, 0), 15 / 32, .255, .125, "DI_Beam")       # G-107：孔 .510、外徑 15/16、厚 1/8（C52 p.163）
    for d in (-1, 1):                                   # G-246 3/16 × 15/32：打進舌片，露在背面的一段進到梁上開口朝下的直槽
        x = X_BOLT + d * BOX_PIN[0]
        A.pin("DI_BoxLocatingPin", .1875, (x, yt + .006, BOX_PIN[1]), (x, yt + .006 + 15 / 32, BOX_PIN[1]), through=(br,), parent=br, fit=.0005)
    q = np.array((X_BOLT, Y_HND, BOLT_Z))
    arm = [(5.30, 15.00, 75.16), (4.75, 15.00, 75.62), (4.20, 15.00, 75.95), (3.45, 15.00, 76.02), (2.75, 15.00, 76.30), (2.30, 15.00, 76.80), (2.00, 15.00, 77.15)]
    hn = A.add("DI_BoxHandle", g.union(g.cyl(q + (0, .001, 0), q + (0, 1.93, 0), .46, 40, ch=.03), g.rod(arm, .18, .35), g.sphere(arm[-1], .42, 40)), at=q, parent=bo, bevel=0)
    A.cut(hn, g.hole(q - (0, .1, 0), q + (0, 3, 0), .252, 32))
    A.pin("DI_BoxHandlePin", 5 / 32, q + (0, 1.45, 15 / 32), q + (0, 1.45, -15 / 32), through=(hn, bo), parent=hn, fit=.001)
    fr = A.add("DI_BoxFront", g.box(a, b, *PF, 71.03, 73.50), at=(5.6, PF[1], 72.3), bevel=.01)
    lx = (PIN[0] - .34, PIN[0] + .34)                   # 下面掛抬升桿的腿（p.283）
    leg = g.fillet([(a, 71.03), (lx[0], 71.03), (lx[0], 70.0), (lx[1], 70.0), (lx[1], 71.03), (X_BK, 71.03), (X_BK, Z_CUT), (b, Z_CUT), (b, 73.5), (a, 73.5)],
                   [0, 0, .15, .15, .06, 0, 0, 0, 0, 0])
    bk = A.add("DI_BoxBack", g.ex("y", leg, *PB), at=(5.6, PB[0], 72.3), bevel=.01)
    r = {k: A.add(n, _rail(k), at=(XS, RF[1] if k[1] == "f" else RB[0], ZB), parent=fr if k[1] == "f" else bk, bevel=0) for k, n in RAILS.items()}
    zp, zq, zu, zl = Z_ROW
    # 撐條 G-220：貼在前板左端。由上往下：G-125 與長銷、齒條止銷 G-95、穿到上軌的 G-1998 與 G-229；最下面的孔是空的（p.282）
    yv = PF[0] - .155                                   # 撐條前面：G-1998 長 11/32，尖端不可穿出上軌內面
    bc = A.add("DI_BoxBrace", g.cut(g.box(a, 4.93, yv, PF[0] - .001, 71.03, 73.50), g.hole((4.70, 11, zl), (4.70, PF[0], zl), .081, 24)), at=(4.66, PF[0], 72.3), parent=fr, bevel=.01)
    A.screw("DI_BoxBraceScrew", D6, .5, (4.70, yv, zp), (0, 1, 0), "round", through=[bc, fr], into=br, parent=bc, hd=.25, hh=.07)
    A.screw("DI_BoxRailScrewThrough", D6, 11 / 32, (4.70, yv, zu), (0, 1, 0), "round", through=[bc, fr], into=r["uf"], parent=bc, hd=.25, hh=.07)

    def dowel(part, x, y, z, L, n, *th, d=3 / 32):
        """定位銷：由板的外面 y 往 n 方向打入，外端縮進 .002。"""
        A.pin(part, d, (x, y + n * .002, z), (x, y + n * L, z), through=th, parent=th[0], fit=.0005, ch=.008)

    def flat(part, x, z, L, n, it, into):
        A.screw(part, D6, L, (x, (PF[0] if n > 0 else PB[1]) + n * .0125, z), (0, n, 0), "flat", through=[it], into=into, parent=into, hd=.23)
    dowel("DI_BoxDowelLong", 4.50, yv, zp, .375, 1, bc, fr, br)
    dowel("DI_BoxDowelMedium", 4.50, yv, zu, 11 / 32, 1, bc, fr, r["uf"])
    # 前板
    for x in (5.55, 6.62):
        flat("DI_BoxPlateScrew", x, zp, .25, 1, fr, br)
    dowel("DI_BoxDowelShort", 6.30, PF[0], zp, .25, 1, fr, br)
    flat("DI_BoxRailScrewFlat", 6.36, zu, 5 / 32, 1, fr, r["uf"])
    A.screw("DI_BoxRailScrewShort", D6, 5 / 32, (5.60, PF[0], zu), (0, 1, 0), "round", through=[fr], into=r["uf"], parent=r["uf"], hd=.25, hh=.07)
    dowel("DI_BoxRailDowelUpper", 6.16, PF[0], zu, .162, 1, fr, r["uf"])
    for x in (5.60, 6.55):
        A.screw("DI_BoxRailScrewLower", D6, .1875, (x, PF[0], zl), (0, 1, 0), "round", through=[fr], into=r["lf"], parent=r["lf"], hd=.25, hh=.07)
        dowel("DI_BoxRailDowelLower", x - .20, PF[0], zl, .190, 1, fr, r["lf"])
    # 後板：左端一條留在凸輪左邊（p.283 右側那一條），長螺絲 G-117、長銷 G-164
    for x in (5.76, 6.62):
        flat("DI_BoxPlateScrew", x, zp, .25, -1, bk, br)
    dowel("DI_BoxDowelShort", 6.30, PB[1], zp, .25, -1, bk, br)
    flat("DI_BoxPlateScrewLong", 4.70, zp, .375, -1, bk, br)
    dowel("DI_BoxDowelLong", 4.50, PB[1], zp, .375, -1, bk, br)
    for x in (4.65, 5.75):
        flat("DI_BoxRailScrewBackUpper", x, zu, 5 / 32, -1, bk, r["ub"])
    for x in (5.50, 6.35):                              # 後端露在板外 .06：再往前就碰到字模身
        dowel("DI_BoxDowelShort", x, PB[1] + .062, zu, .25, -1, bk, r["ub"])
    flat("DI_BoxRailScrewBackLower", 5.95, zl, .25, -1, bk, r["lb"])
    dowel("DI_BoxRailDowelBack", 5.70, PB[1], zl, 9 / 32, -1, bk, r["lb"])
    # 齒條 G-2415（小星，尖端 G-2413）：右邊的鉸銷 G-158 定位，左邊的止銷 G-95 穿過較大的孔，左端可以微微上下
    z0 = ZB - .003                  # 軌肋略低：字模坐在四條軌上，不掛在箱齒條上
    core = _yz([(y + Y0, z + z0) for y, z in M.rail_core(top=73.31 - z0, web=.150)], 3.96, 7.93)
    ribs = [_yz([(y + Y0, z + z0) for y, z in M.rail_rib(k, s)], 3.96, 7.93) for k in range(1, 8) for s in (1, -1)]
    bar = A.add("DI_BoxBar", g.union(core, *ribs), at=(5.6, Y0, ZB + P.MAT_H), parent=br, bevel=0)
    dowel("DI_BoxBarPin", 6.30, PF[0] + .045, zq, .875, 1, br, fr, bk, bar)
    A.cut(fr, g.hole((6.30, 11.9, zq), (6.30, PF[1], zq), 3 / 64 + .0005, 24))
    dowel("DI_BoxBarStopPin", 4.66, yv - .004, zq, 1 + 5 / 32, 1, bc, fr, br, bk)
    A.cut(bar, g.hole((4.66, 12, zq), (4.66, 13.2, zq), .070, 28))
    zb = z0 + .904
    pt = [(7.50, zb), (XS - .040, zb), (XS - .040, zb + .09), (7.86, zb + .36), (7.80, zb + .46), (7.50, zb + .46)]
    po = A.add("DI_BoxBarPoint", g.ex("y", pt, Y0 - .012, Y0 + .012), at=(7.93, Y0, zb), parent=bar, bevel=0)
    A.cut(bar, g.box(7.499, 8.2, Y0 - .0125, Y0 + .0125, zb - .1, zb + .461))
    for x in (7.58, 7.72):                              # G-167 1/16 × .439：高於字模頂（箱內 ZB + 1.25），兩端露出 .07
        A.pin("DI_BoxBarRivet", 1 / 16, (x, Y0 - .2195, ZB + P.MAT_H + .057), (x, Y0 + .2195, ZB + P.MAT_H + .057), through=(bar, po), parent=bar, fit=.0005, ch=.02)
    # 前上軌的彈簧片 G-439 與輔助片 G-3318：鉚在軌內面的槽裡，弧頂剛好在字模身前緣外面，字模偏前時才推得到它
    xa, xb, z2, z3 = LEAF
    y1 = RF[1]
    A.cut(r["uf"], g.box(xa, xb, y1 - .062, y1 + .1, z2, z3))
    t = .015
    u = np.linspace(0, 1, 25)
    bow = [(6.52 + .29 * k, y1 - .050) for k in (0, .5, 1)] + [(6.81 + 1.47 * k, y1 - .050 + (MY - .0005 - t / 2 - y1 + .050) * math.sin(math.pi * k) ** 1.5) for k in u[1:]]
    leaf = A.add("DI_BoxRailSpring", g.ex("z", g.thick(bow, t, cap="flat"), z2 + .005, z3 - .005), at=(6.68, y1, (z2 + z3) / 2), parent=r["uf"], bevel=0)
    aux = A.add("DI_BoxRailSpringAux", g.box(6.52, 7.05, y1 - .0688, y1 - .0588, z2 + .005, z3 - .005), at=(6.68, y1, (z2 + z3) / 2), parent=r["uf"], bevel=0)
    A.cut(r["uf"], g.box(6.50, 7.07, y1 - .070, y1, z2, z3))
    for x in (6.62, 6.74):
        A.pin("DI_BoxRailSpringRivet", 1 / 16, (x, y1 - .034 - .125, sum((z2, z3)) / 2), (x, y1 - .034, sum((z2, z3)) / 2), through=(r["uf"], aux, leaf), parent=r["uf"], fit=.0005, ch=.01)
        A.cut(fr, g.hole((x, 12, sum((z2, z3)) / 2), (x, 12.3, sum((z2, z3)) / 2), .036, 20))
    A.touch("DI_BoxRailSpring", "MG_Matrix", "彈簧片輕觸偏前的字模", .02)
    for q in (bk, br):                                  # 讓開抬升凸輪；左邊的一條留著
        A.cut(q, g.cyl((X_CAM[0] - .03, *BK), (X_CAM[2] + .06, *BK), R_CAM + .03, 48))
    for n in RAILS.values():
        A.touch(n, "MG_Matrix", "字模耳坐在軌面、貼住軌肩", .02)
    _font(A, r)
    return br


# ── 字體辨別器（C51-2 p.286–287；LMP 第 18 章） ─────────────────
FD_X, FD_Z = 7.86, Z_ROW[3]     # 柱的軸
FD_R = .065                     # 柱半徑：下軌只有 .27 高 C
FD_BLADE = (7.76, 7.96)         # 辨別刀片的 X
FD_TOP = ZB + .060              # 刀片頂：伸進字模底的字體缺口（深 .073）
FD_GAP = .0035                  # 刀片與缺口每邊的間隙
LEAN = .06                      # 沒有字模時，抬升片靠在止擋上，擱架比托字模的位置往左 .06
FD_BLOCK = (70.86, 71.27)       # 辨別器座的 Z


@lru_cache(None)
def font_slot(ch):
    """字模底的字體缺口在局部座標的 (y0, y1)：由 matrix.matrix_mesh 的網格切出來，matrix.py 改了缺口位置，刀片會跟著走。"""
    s = solid_y(M.matrix_mesh(ch, text=False), -P.mat_w(ch) / 2, .036)
    gaps = [(b, c) for (_, b), (c, _) in zip(s, s[1:]) if b > -P.MAT_BODY / 2 and c < P.MAT_BODY / 2]
    assert len(gaps) == 1, f"第 {ch} 槽字模的底面應該只有一個字體缺口：{gaps}"
    return gaps[0]


def solid_y(m, x, z):
    """網格在 (x, z) 的一條 Y 向直線上的實心區段 [(y0, y1), …]。"""
    v = np.asarray(m.v)
    ys = []
    for f in m.f:
        for i in range(1, len(f) - 1):
            p, q, r = v[f[0]], v[f[i]], v[f[i + 1]]
            d = (q[0] - p[0]) * (r[2] - p[2]) - (r[0] - p[0]) * (q[2] - p[2])
            if abs(d) < 1e-12:
                continue
            a = ((x - p[0]) * (r[2] - p[2]) - (r[0] - p[0]) * (z - p[2])) / d
            b = ((q[0] - p[0]) * (z - p[2]) - (x - p[0]) * (q[2] - p[2])) / d
            if a >= 0 and b >= 0 and a + b <= 1:
                ys.append(p[1] + a * (q[1] - p[1]) + b * (r[1] - p[1]))
    out = []
    for y in sorted(ys):
        if not out or y - out[-1] > 1e-6:
            out.append(float(y))
    assert not len(out) % 2, (x, z, out)
    return list(zip(out[0::2], out[1::2]))


def font_blade():
    """辨別刀片在設計座標的方框 (x0, x1, y0, y1, 頂 z)：前後位置對準示範字模的缺口。"""
    y0, y1 = font_slot(P.DEMO_CHANNELS[W.ORDER[0]])
    return (*FD_BLADE, Y0 + y0 + FD_GAP, Y0 + y1 - FD_GAP, FD_TOP)


def _font(A, r):
    """字體辨別器：刀片站在字模的路上，缺口對得上的字模才過得去；裝在後面的圓鈕（鎖片轉進後下軌的鑰匙孔）讓整支柱可以前後移，對準別的字號。

    示範不換字號，柱停在 10 點的位置。02 的指示桿（MG_IndicatorLever）上端目前接不到柱，見 docs/modules/09.md。"""
    X, Z, R = FD_X, FD_Z, FD_R
    x0, x1, y0, y1, zt = font_blade()
    xr = XS + .0008 - LEAN * (FD_BLOCK[1] - (PV0[1] + P.BOX_LIFT)) / H_LIFT - .0008      # 座的右面：抬升片空著時的停靠面
    ya, yb = RF[1] + .003, RB[0] - .003                                 # 夾在兩條下軌之間
    ex = lambda q, a, b: g.box(q[0], q[1], a, b, q[2], q[3])
    ck = (7.70, 8.34, 71.04, FD_BLOCK[1] - .001)                         # 兩側的薄頰伸到抬升片前後，各一支螺絲
    s = [g.box(7.66, xr, ya, yb, *FD_BLOCK), ex(ck, ya, ya + .044), ex(ck, yb - .044, yb)]
    bl = g.cut(g.union(*s), g.box(x0 - .01, x1 + .01, 12.40, 12.80, 70.5, 71.5), g.hole((X, 12, Z), (X, 13.2, Z), R + .002, 28))
    bl = A.add("DI_FontBlock", bl, at=(X, Y0, Z), parent=r["lb"], bevel=0)
    A.screw("DI_BoxRailScrewShort", D6, 5 / 32, (8.22, RF[0], Z), (0, 1, 0), "round", through=[r["lf"]], into=bl, parent=bl, hd=.25, hh=.07)
    pl = PB[0] - .0065                                                  # 彈簧座片 G-1806 貼著後下軌
    pt = pl + .052
    key = g.box(X, X + .135, RB[0] - .1, RB[1] + .1, Z - .037, Z + .037)
    A.cut(r["lf"], g.hole((X, 12, Z), (X, 12.35, Z), R + .003, 28))
    A.cut(r["lb"], g.hole((X, 12.8, Z), (X, 13.2, Z), R + .003, 28), key)
    sp = g.union(g.ex("y", g.hull_circles([(X, Z, .122), (8.22, Z, .122)]), pl, pt))
    sp = A.add("DI_FontSpringPlate", g.cut(sp, g.hole((X, 12.8, Z), (X, 13.2, Z), R + .004, 28), g.box(X - R - .004, X + R + .004, 12.8, 13.2, Z - .3, Z)), at=(8.0, pl, Z), parent=bl, bevel=0)      # 左端是鉤形，由上往下套在柱上
    A.screw("DI_BoxRailScrewLower", D6, .1875, (8.22, pt, Z), (0, -1, 0), "round", through=[sp, r["lb"]], into=bl, parent=bl, hd=.25, hh=.07)
    ym = 12.72
    sh = A.add("DI_FontRodShort", g.cut(g.turned((X, 12.09, Z), (0, 1, 0), [(0, .085), (.035, .085), (.035, R), (ym - 12.09, R)], 28), g.hole((X, ym - .22, Z), (X, ym + .1, Z), .034, 20),
                                        g.box(X - .2, X + .2, 12.0, 12.105, Z - .012, Z + .012)), at=(X, 12.09, Z), parent=bl, bevel=0)
    ln = g.union(g.turned((X, 0, Z), (0, 1, 0), [(ym - .21, .025), (ym - .20, .0325), (ym + .001, .0325), (ym + .001, R), (13.86, R), (13.86, .25), (13.90, .29), (14.10, .29), (14.14, .25)], 40),
                 g.box(X, X + .115, RB[0] + .008, RB[1] - .008, Z - .030, Z + .030))                # 鎖片：在鑰匙孔裡，外面由 G-1806 擋住
    lg = A.add("DI_FontRodLong", ln, at=(X, 13.86, Z), parent=sh, bevel=0)
    b = g.cut(g.union(g.cyl((X, y0, Z), (X, y1, Z), .105, 32), g.box(x0, x1, y0 + .0002, y1 - .0002, Z, zt)), g.hole((X, 12, Z), (X, 13, Z), R + .001, 28))
    A.add("DI_FontBlade", b, at=(X, (y0 + y1) / 2, Z), parent=sh, bevel=0)
    q = A.spring("DI_FontSpring", sp, (X, pt + .001, Z), lg, (X, 13.859, Z), .220, .020, 9, {}, ends="closed")
    A.route(q, [(.026, 0, 0), (0, -1, 0)])              # 往鎖片那一側靠，就能套過鎖片


# ── 抬升：凸輪 27 → 滾子 4 → 凸輪桿 6 → 螺絲 8 → 抬升桿 7 → 抬升片 11 ──────
PIN = (4.70, ZB - 1.15 + P.BOX_LIFT / 2)        # 銷 5 (X, Z)
PV0 = (8.14, ZB - 1.15)                         # 抬升片支軸，最低位置 (X, Z)
RL = math.hypot(PV0[0] - PIN[0], PV0[1] - PIN[1])
SHELF_X = XS - .0295                            # 擱架前緣：深約 1/32，只勾到一個字模
SHELF_DZ = .004                                 # 擱架面低於字模底：抬升片傾斜讓開時前緣會翹起約 .004
LIP = .012                                    # 擱架上方的唇高
H_LIFT = 1.148                                  # 支軸到擱架面
R_CAM = .585                                    # 凸輪外徑：前緣不可碰到箱內字模的耳
ROLL_Z, ROLL_R, ROLL_DX = 72.51, .20, .16      # 滾子高、鼓形半徑、水平位置時相對銷 5 的 X（凸輪左邊要留後板的一條，C51-2 p.283）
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
    s = t - j * demo.LIFT_DT
    if j <= N_LIFT:
        return float(np.interp(s, *_off_table(j)))
    # 最後空著升上來：沒有字模隔著，彈簧把抬升片推到靠在辨別器座的右面，止銷就掛在止擋的舌片上
    return -LEAN * K.cyc(min(max((s - T_UP[1]) / T_BACK, 0.0), 1.0)) if j == N_LIFT + 1 else -LEAN


def off_cam(c):
    """推桿把整行往右推到底時，第一個字模的側面頂開擱架前緣的量；字模還沒到之前抬升片靠在止擋上（−LEAN）。"""
    return max(-LEAN, dx(W.cam_pose(W.ORDER[0], min(c, CAM_END))[0]) - SHELF_X + .003) if c >= K.SH.PUSH else -LEAN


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
        assert X_CAM[0] - .001 < f < X_CAM[1] - .05, f"抬升凸輪的面 {f:.3f} 不在圓盤裡"
        pr = [(rb, X_CAM[2]), (.42, X_CAM[2]), (.42, X_CAM[1]), (R_CAM, X_CAM[1]), (R_CAM, f), (rb, f)]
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
        a, b = (a, m) if off_cam(m) > -LEAN else (m, b)
    cs = np.unique(np.round(np.concatenate([[0, b - .02, 360], b + np.arange(0, 1.01, .01), np.arange(b + 1.05, 360, .5)]), 6))
    return ds, cs


def _lift(A):
    ds, cs = lift_knots()
    a1 = _alpha(1.0)
    c5 = np.array((PIN[0], Y0, PIN[1]))

    def up(m):                      # 桿件先在水平位置畫，再轉到正常位置（抬升片停在最高點）
        return m.rot("y", -a1, c5)

    def pt(x, y, z):
        return g.rotm("y", -a1) @ (np.array((x, y, z)) - c5) + c5
    bk, ub, lb = "DI_BoxBack", RAILS["ub"], RAILS["lb"]
    x0, z = PIN
    zu, zl = Z_ROW[2:]
    X = (1, 0, 0)
    # 銷 5（G-100）不轉：錐形轂 G-90 從後板的腿往前伸，止付螺絲 G-156 頂在銷的環槽裡
    hb = A.add("DI_LiftHub", g.turned((x0, 0, z), (0, 1, 0), [(12.40, .19), (12.72, .345), (PB[0] - .001, .36)], 40), at=(x0, 12.7, z), parent=bk, bevel=0)
    hg = A.pin("DI_LiftHinge", .25, (x0, 11.97, z), (x0, 13.56, z), through=(bk, hb, "DI_LiftLever", "DI_LiftCamLever"), parent=bk)
    A.cut(hg, g.cut(g.cyl((x0, 12.53, z), (x0, 12.71, z), .2, 32), g.cyl((x0, 12.5, z), (x0, 12.8, z), .10, 32)))
    A.screw("DI_LiftHubSetScrew", .164, .3125, (x0 - .1005 - .3125, 12.62, z), X, "set", into=hb, parent=hb)
    for s in (-1, 1):
        A.screw("DI_LiftHubScrew", D6, .3125, (x0 + s * .216, PB[1] - .008, z), (0, -1, 0), "flat", through=[bk], into=hb, parent=hb, hd=.175)       # 銷孔左右各一，頭比標準小（p.284 G-3315 圖版：中心距 .41、頭 .17）
    # 抬升桿 7（G-96）：長方框，右端夾著抬升片、橫板裝彈簧柱；後面的板繞過後板的腿到外面的轂，再往上一個耳伸進凸輪桿的眼
    x1 = x0 + RL
    ze = z + .86                                        # 眼的高度
    side = lambda a, h: g.fillet([(a, z - .14), (x1 - .5, z - .11), (8.72, z - .13), (8.72, z + .13), (x1 - .4, z + .13), (a, z + h)], .03)
    s = [g.ex("y", side(x0 - .02, .14), 12.28, 12.365), g.cyl((x0, 12.28, z), (x0, 12.365, z), .21), g.ex("y", side(5.10, .10), 12.865, 12.975),
         g.box(8.52, 8.70, 12.29, 12.97, z - .12, z + .12), g.box(8.52, 8.66, 12.45, 12.75, z, z + .68),
         g.box(x0 + 1.05, x0 + 1.37, 12.35, 12.88, z - .11, z + .08),         # 兩片側板之間的橫板（p.286 圖版）
         g.box(5.105, 5.40, 12.88, 13.185, z - .125, z + .085), g.ex("y", g.hull_circles([(x0, z, .21), (5.28, z - .02, .11)]), 13.09, 13.19),
         g.ex("y", g.hull_circles([(x0, z, .17), (x0, ze, .13)]), 13.10, 13.17), g.box(4.602, 4.80, 13.16, 13.42, ze - .10, ze + .10)]
    lev = A.add("DI_LiftLever", up(g.union(*s)), at=c5, bevel=0)
    # 凸輪桿 6（G-435）：上端裝滾子，中段橢圓眼的左邊是調整螺絲 G-127、右邊的圓筒裝彈簧 G-432，兩者夾住抬升桿的耳；下方的 U 形叉由箱底繞到前面
    top, xr = ROLL_Z - .15, x0 + ROLL_DX
    ye = 13.41                                          # 前轂離抬升桿 .215：拿掉銷 5 之後，兩支桿前後錯開，鼻塊退出眼、讓過圓筒，就分得開
    s = [g.ex("y", g.hull_circles([(x0, z, .22), (4.72, z + .55, .16)]), 13.27, 13.48), g.ex("y", g.hull_circles([(4.72, ze - .13, .29), (4.72, ze + .13, .29)]), 13.26, 13.52),
         g.ex("y", g.hull_circles([(4.74, z + 1.20, .16), (xr, 72.10, .12)]), 13.24, 13.46), g.cyl((xr, YR, 72.04), (xr, YR, top), .175, 32), g.cyl((xr, YR, top - .1), (xr, YR, ROLL_Z - .115), .10, 24),
         g.cyl((4.90, ye, ze), (5.66, ye, ze), .19, 32), g.sphere((5.62, ye, ze), .189, 28), g.cyl((4.20, ye, ze), (4.50, ye, ze), .24, 36),
         g.ex("y", g.hull_circles([(x0, z, .219), (x0, z - .50, .14)]), 13.275, 13.47), g.ex("y", g.hull_circles([(x0, z, .20), (x0, z - .50, .14)]), 11.975, 12.065), g.box(x0 - .13, x0 + .13, 11.98, 13.46, z - .58, z - .43),
         g.box(4.76, 5.15, 13.205, 13.265, 71.49, 71.63), g.cyl((5.10, 13.21, 71.56), (5.10, 13.37, 71.56), .045, 16)]
    m = g.cut(g.union(*s), g.ex("y", g.hull_circles([(4.72, ze - .11, .19), (4.72, ze + .11, .19)]), 13.0, 13.7), g.hole((4.75, ye, ze), (5.6005, ye, ze), .148, 32), g.hole((xr, YR, 72.10), (xr, YR, 73), .0605, 20))
    clev = A.add("DI_LiftCamLever", up(m), at=c5, bevel=0)
    d = pt(1, 0, z) - pt(0, 0, z)
    A.screw("DI_LiftAdjustScrew", .375, .625, pt(4.6015 - .625, ye, ze), d, "set", into=clev, parent=clev)
    DR.nut(A, "DI_LiftAdjustNut", pt(4.199, ye, ze), -d, .5, .125, .1875, clev)
    A.out(A.spring("DI_LiftLeverSpring", clev, pt(5.600, ye, ze), lev, pt(4.801, ye, ze), .2222, .059, 10, {}, ends="closed"), -d)       # 拿掉 G-127 之後由它的螺紋孔抽出
    A.route(lev, [(0, -.207, 0), (1, 0, 0)])
    for it in (lev, clev):
        A.drive(it, "ry", "dist", lambda t: _lever_ry(lift_dist(t)), ds)
        A.turn(it, (0, 1, 0))
    for it, y, r in ((lev, 12.3225, .21), (clev, ye, .22)):         # 兩支抬升桿的轂各一個油孔（潤滑手冊 134）
        A.oil(it, (x0 - r, y, z), (-1, 0, 0), d=.09, depth=.12)
    # 止動螺絲 G-155：粗頭在凸輪桿右邊；箱子離開凸輪時，彈簧只能把桿拉到這裡
    st = g.cut(g.turned((5.135, 0, 71.86), (0, 1, 0), [(12.99, .085), (12.997, .092), (13.086, .092), (13.086, .115), (13.41, .115), (13.42, .105)], 28), g.box(5, 5.3, 13.375, 13.5, 71.845, 71.875))
    A.add("DI_LiftCamStop", st, at=(5.135, 13.086, 71.86), parent=bk, bevel=0)
    A.cut(bk, g.hole((5.135, 12.9, 71.86), (5.135, 13.2, 71.86), .094, 24))
    # 滾子 4 與柱 G-102、柱銷 G-103、鉚釘 G-157
    sd = A.add("DI_LiftRollStud", up(g.cyl((xr, YR, 72.10), (xr, YR, ROLL_Z + .165), .06, 24, ch=.01)), at=pt(xr, YR, ROLL_Z), parent=clev, bevel=0)
    A.out(sd, pt(0, 0, 1) - pt(0, 0, 0))
    A.pin("DI_LiftRollPin", .041, pt(xr, YR - .11, ROLL_Z + .135), pt(xr, YR + .11, ROLL_Z + .135), through=[sd], parent=sd, fit=.0005)
    A.pin("DI_LiftRollRivet", .040, pt(xr - .175, YR, 72.22), pt(xr + .175, YR, 72.22), through=(clev, sd), parent=clev, fit=.0005)
    rc = pt(xr, YR, ROLL_Z)
    h = .11
    pr = [(ROLL_R * math.cos(q), ROLL_R * math.sin(q)) for q in np.linspace(-math.asin(h / ROLL_R), math.asin(h / ROLL_R), 11)]
    rb = g.outer(.0615, 40)
    R = g.rotm("y", -a1)
    roll = A.add("DI_LiftRoll", g.revolve([(rb, -h)] + pr + [(rb, h)], 40), rc, R, clev, local=True, bevel=0)
    A.drive(roll, "rz", "drive", lambda t: -W_SCREW * (BK[1] - ROLL_Z) / ROLL_R * t, [0, 1], extend=True)
    A.turn(roll, R[:, 2])
    A.add("DI_LiftCam", _lift_cam_mesh(), at=(5.0, *BK), bevel=0)
    A.touch("DI_LiftCam", "DI_LiftRoll", "滾子貼著抬升凸輪", .05)
    xp = (X_CAM[1] + X_CAM[2]) / 2                      # 凸輪銷 D-181 1/8 × 5/8：穿過凸輪轂與後螺桿；孔鑽到轂的外面才打得進去
    A.pin("DI_LiftCamPin", .125, (xp, BK[0], BK[1] + .3125), (xp, BK[0], BK[1] - .3125), through=("DI_LiftCam", "DI_ScrewBack"), parent="DI_LiftCam", fit=.0005)
    A.cut("DI_LiftCam", g.hole((xp, BK[0], BK[1] + .30), (xp, BK[0], BK[1] + .5), .063, 24))
    # 抬升片 11
    zs = ZB + P.BOX_LIFT - SHELF_DZ
    pv = np.array((_pivot_x(1.0), Y0, PV0[1] + P.BOX_LIFT))
    xf = XS + .0008
    prof = [(SHELF_X, zs - .05), (xf, zs - .10), (xf, pv[2] + .16), (pv[0] - .12, pv[2] + .05), (pv[0] - .12, pv[2] - .12), (pv[0] + .12, pv[2] - .12),
            (pv[0] + .12, pv[2] + .320), (8.168, pv[2] + .355), (8.168, zs + LIP), (xf, zs + LIP), (xf, zs), (SHELF_X, zs)]
    lf = A.add("DI_Lift", g.ex("y", prof, 12.385, 12.835), at=pv, bevel=0)
    r1 = _lift_ry(1.0, off_cam(360.0))
    A.drive(lf, "ry", "cam", lambda c: _lift_ry(1.0, off_cam(c)), cs)
    A.drive(lf, "ry", "dist", lambda t: _lift_ry(lift_dist(t), off_dist(t)) - r1, ds)
    A.turn(lf, (0, 1, 0))
    pi = A.pin("DI_LiftPivot", .14, (pv[0], 12.19, pv[2]), (pv[0], 12.976, pv[2]), through=(lev, lf), parent=lev, ch=.01)
    A.fuse(pi, g.turned((pv[0], 0, pv[2]), (0, 1, 0), [(12.9755, .105), (13.035, .105), (13.05, .09)], 28))
    A.joint(lf, lev, pv, "抬升片支軸")
    A.touch("DI_Lift", "MG_Matrix", "擱架托住字模、唇貼著字模側面", .10)
    pw = pt(8.52, Y0, z + .5)
    A.add("DI_LiftSpringStud", up(g.turned((0, Y0, z + .5), X, [(8.37, .078), (8.38, .088), (8.519, .088), (8.519, .06), (8.66, .06)], 28)), at=pw, parent=lev, bevel=0)
    A.cut(lev, up(g.hole((8.4, Y0, z + .5), (8.8, Y0, z + .5), .0605, 24)))
    A.spring("DI_LiftSpring", lev, pw, lf, (8.171, Y0, pv[2] + .5), .2028, .016, 11, {"cam": cs, "dist": ds}, ends="closed")
    # 止擋 G-3190：鎖在後板的背面，腿往下、舌片往前伸到抬升片旁邊。抬升片空著升到頂、往左靠時，止銷 G-160 掛在舌片的右緣上，
    # 滾子只碰到凸輪的最高點；字模把抬升片往右推開，止銷離開舌片，抬升片才落得下去（LMP p.251）
    xt, t0, t1, r = 8.1003, 70.58, 70.625, 3 / 64
    s = [g.box(6.98, 7.69, 13.086, 13.131, 71.04, 71.55), g.box(7.45, 7.69, 13.086, 13.131, t0, 71.06), g.box(7.45, xt, 12.72, 13.131, t0, t1)]
    sp = A.add("DI_LiftStop", g.cut(g.union(*s), g.box(6.9, 7.24, 13.0, 13.2, zl - .049, zl + .049), g.hole((7.24, 13.0, zl), (7.24, 13.2, zl), .049, 24)), at=(7.44, 13.086, zl), parent=bk, bevel=0)
    DR.washer(A, "DI_BoxRailWasher", (7.44, 13.1315, zl), (0, 1, 0), .115, .072, .030, sp)
    A.screw("DI_BoxRailScrewBackLong", D6, .3125, (7.44, 13.162, zl), (0, -1, 0), "round", through=[sp, bk], into=lb, parent=sp, hd=.25, hh=.07)
    A.pin("DI_BoxDowelMedium", 3 / 32, (7.24, 13.24, zl), (7.24, 13.24 - 11 / 32, zl), through=(bk, lb), parent=bk, fit=.0005, ch=.008)
    a, cx = math.asin(LEAN / H_LIFT), xf + .0475 - pv[0]
    h = .26
    for _ in range(20):                                 # 銷心的高：靠著止擋時離舌片右上角剛好 .001
        ex_ = pv[0] + cx * math.cos(a) - h * math.sin(a) - xt
        h = (t1 + math.sqrt((r + .001) ** 2 - ex_ ** 2) - pv[2] - cx * math.sin(a)) / math.cos(a)
    A.cut(lf, g.box(7.9, xf + .0475, 12.70, 13.0, pv[2] + .14, pv[2] + h + .06))
    A.pin("DI_LiftStopPin", 3 / 32, (xf + .0475, 12.835 - 7 / 32, pv[2] + h), (xf + .0475, 12.835, pv[2] + h), through=[lf], parent=lf, fit=.0005, ch=.005)
    # 回位彈簧 10（G-243）：由凸輪桿的短柱斜拉到後上軌的特製螺絲 G-244，把滾子拉向凸輪面
    ys = 13.30
    q0, q1 = pt(5.10, ys, 71.56), np.array((6.55, ys, zu))
    po = A.screw("DI_LiftSpringPost", D6, .155, (6.55, PB[1], zu), (0, -1, 0), "fil", through=[bk], into=ub, parent=ub, hd=.17, hh=.30)
    A.cut(po, g.cut(g.cyl((6.55, 13.17, zu), (6.55, 13.33, zu), .2, 28), g.cyl((6.55, 13.1, zu), (6.55, 13.4, zu), .050, 24)))
    v = (q1 - q0) / np.linalg.norm(q1 - q0)
    rb = .078                                           # 兩端的圈：簧圈離柱與凸耳遠一點
    sp = _quarter(A, _big_loops(A, _hooked(A, "DI_LiftReturnSpring", clev, q0, .045, po, q1, .050, .20, .03, 28, {"dist": ds}), rb))
    wa, wb = q0 + S - v * .061, q1 + S + v * .066
    B, Ls = g.basis(wb - wa), float(np.linalg.norm(wb - wa))
    k, px, c, s_ = 25 * g.WSEG, rb * math.cos(math.radians(50)), .5, math.sin(math.radians(60))
    pz = rb * (1 + math.sin(math.radians(50)))

    def unhook(w):
        """拆裝時兩端的圈往外撥開 60 度，簧身縮回一點（世界座標）。"""
        q = (np.asarray(w, float) - wa) @ B             # 掛著的彈簧已繞軸轉 90 度：圈在局部 yz 面
        for m, z0, n in ((slice(None, k), pz, s_), (slice(-k, None), Ls - pz, -s_)):
            y, z = q[m, 1] - px, q[m, 2] - z0
            q[m, 1], q[m, 2] = px + y * c - z * n, z0 + y * n + z * c
        q[:, 2] = Ls / 2 + (q[:, 2] - Ls / 2) * .92
        return q @ B.T + wa
    A.snap(sp, unhook)
    A.route(sp, [B[:, 1] * .24, (0, 1, 0)])


# ── 推桿組：凸輪 2 → 從動件 81 → 安全壓簧 83 → 長桿 85 → 連桿 87、86 → 滑座 ─────
# 導軌、滑座、連桿的尺寸用世界座標（三張實機照與 C51-2 p.304–305 交會，見 docs/modules/09.md 2d）
Y_ROD = 5.69                    # 滑桿 B-634 的軸 Y：扁桿的前面 B
RODR = .1545                    # 滑桿半徑：套得進墊圈 D-2463 的 .3125 孔
Q0 = (6.98, 73.89 - S[2])       # 連桿右端螺絲 G-2370 在滑座上的位置 (X, Z)，設計座標 B
LK_BLOCK = (10.26, 14.35)       # 連桿 B-633 的兩個軸承塊離右端銷的距離（世界 X −3.28、−7.37） B
ROD_R = 8.90                    # 滑桿右端離右端銷的距離（世界 X −1.92） B
RIDER_H = (-14.12, 35.30)      # 從動件 B-76 的鉸鏈（世界 X、Z） C：在凸輪 2 左面外側
RIDER_Z = 36.00                 # 壓簧套筒的軸 Z B：實機左側照的球端，在從動件平面（Y 11）上讀得 (−15.86, 35.53)，±.4
RIDER_S = (-13.67, 36.35)      # 止擋螺絲（第二支 B-77）：橫在短腳的右邊 C


def _pin(h):
    """長桿上端離鉛垂線 h 時，上端銷的 (X, Z)，設計座標。"""
    return dx(K.SH.HUB[0] + h), K.SH.HUB[1] + math.sqrt(K.SH.LEVER ** 2 - h * h) - S[2]


@lru_cache(None)
def _swing(x):
    """推片位移 x 時長桿上端離鉛垂線的 h：連桿兩銷的孔距固定（保險彈簧平常不動作），和 kin.SH.angle_x 只差 .01 度左右。"""
    c = K.SH.TOP[0] - K.SH.HUB[0]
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


def _shift_guide(W3):
    """導軌 G-241：前面開口的 C 形槽，左段下緣多一層厚緣；兩隻腳往下、往後彎，腳掌是第二升降板 28 上位時的後擋（C51-2 p.280、304–305）。"""
    x0, x1 = GX
    yb = Y_GB + S[1]
    ear = (X_LATCH[0], X_LATCH[1] + S[2])
    p = [(6.10, 72.93), (yb, 72.93), (yb, 74.53), (6.10, 74.53), (6.10, 74.20), (6.17, 74.20), (6.17, 74.34), (6.30, 74.34), (6.30, 73.13), (6.17, 73.13), (6.17, 73.27), (6.10, 73.27)]
    s = [_yz(p, x0, x1), g.box(x0, -1.53, 6.172, yb - .001, 72.48, 73.0), g.cyl((ear[0], 6.101, ear[1]), (ear[0], yb - .002, ear[1]), .30, 40),
         g.cyl((X_GB, yb - .06, Z_GB + S[2]), (X_GB, Y_GBOSS + S[1], Z_GB + S[2]), .36, 40)]
    for a, b, c, d in ((-1.53, -.51, -1.35, -.51), (2.84, 3.70, 2.84, 3.50)):         # 腳：前片、橫段、腳掌
        s += [_yz(g.fillet([(6.171, 72.24), (yb + .003, 72.24), (yb + .003, 73.0), (6.171, 73.0)], [.06, 0, 0, 0]), a, b), g.box(c, d, 6.25, 7.50, 72.243, 72.46), g.box(c, d, 7.325, 7.501, 71.82, 72.458)]
    gd = W3.add("DI_ShifterGuide", g.union(*s), at=(0, 6.3, 73.7), parent="DI_Beam", bevel=0)
    W3.cut(gd, g.box(8.94, 9.6, 6.0, 6.173, 72.8, 74.6))                               # 右端兩緣銑掉，露出止動托架的腳
    # A-13 由後面穿過梁左臂，鎖進導軌背後的凸台（p.305 手柄旁那支）
    W3.route(W3.screw("DI_ShifterGuideScrew", .5, 1.75, (X_GB, Y_GBS + S[1], Z_GB + S[2]), (0, -1, 0), "hex", through=["DI_Beam"], into=gd, parent="DI_Beam"), [(0, 1.8, 0), (0, 0, 1)])
    # 止扣 G-198、螺絲 G-197：平時轉到右上方讓開；清理時轉下來扣住滑座
    lt = W3.add("DI_ShifterLatch", g.union(g.ex("y", g.hull_circles([(*ear, .25), (-.62, 75.52, .13)]), 5.96, 6.08), g.ex("y", g.hull_circles([(-.62, 75.52, .13), (-.40, 75.81, .10)]), 5.962, 6.078),
                                               g.ex("y", g.circle(-.40, 75.81, .099), 5.961, 6.30)), at=(ear[0], 6.0, ear[1]), parent=gd, bevel=0)
    W3.screw("DI_ShifterLatchScrew", .3125, 1.25, (ear[0], 5.959, ear[1]), (0, 1, 0), "fil", through=[lt, gd], into="DI_Beam", parent=gd, hd=.50, hh=.14)
    # 左端安全止動螺絲 G-277：擋住滑座背面槽裡的銷 G-404
    W3.screw("DI_ShifterSafetyScrew", .25, .50, (-5.60, 6.2995, 73.75), (0, 1, 0), "fil", into=gd, parent=gd, hd=.34, hh=.085)
    # 右端止動托架 G-4063、螺絲 F-5705 兩支、止動螺絲 F-14 與螺帽 G-3398
    br = W3.add("DI_ShifterStop", g.union(g.box(8.965, 9.085, 5.88, 6.294, 73.30, 74.16), g.box(9.05, 9.405, 6.172, 6.295, 73.145, 73.50), g.box(9.05, 9.405, 6.172, 6.295, 73.96, 74.325)), at=(9.1, 6.2, 73.73), parent=gd, bevel=0)
    for z in (73.33, 74.14):
        W3.screw("DI_ShifterStopScrew", .25, .4375, (9.270, 6.172, z), (0, 1, 0), "fil", through=[br], into=gd, parent=br, hd=.35, hh=.11)
    W3.screw("DI_ShifterStopAdjust", .25, .50, (9.405, 6.02, 73.73), (-1, 0, 0), "set", into=br, parent=br)
    DR.nut(W3, "DI_ShifterStopNut", (9.086, 6.02, 73.73), (1, 0, 0), 3 / 8, .125, .125, br)
    return gd


ARM_Y, ARM_X = 5.08, 7.88                       # 滑座臂的 Y（護擋托架的螺絲頭在它後面，C）與右面 X（正常位置時推著護擋的爪）


def _shift_slide(W3):
    """滑座 G-1589：平板走在導軌的槽裡，臂由平板前面往下，走在分類箱前面，在箱底下往後鉤，末端的管狀座裝緩衝柱 G-2845。"""
    # 推片右面；緩衝柱的軸（分類箱四條軌之間）。推片貼近箱齒條的下面走（HL58 p.237），下緣在抬升片的唇與辨別刀片之上
    xp, y, z = K.SH.X_HOME, P.Y_DIST, 70.72
    pz = Q0[1] + S[2]
    s = [g.box(4.25, 8.90, 6.06, 6.185, 73.295, 74.175), g.box(4.25, 8.90, 6.182, 6.29, 73.145, 74.325),
         _yz(g.thick([(6.12, 73.78), (ARM_Y, 73.78), (ARM_Y, 69.80), (5.98, 69.80)], .16, .28, cap="flat"), 7.30, ARM_X),
         g.ex("z", g.ccw([(7.30, 5.80), (7.88, 5.80), (7.88, 6.05), (7.20, 7.02), (6.56, 7.02), (6.56, 6.70)]), 69.721, 69.879),
         g.box(6.62, 7.20, 6.63, 6.97, 69.73, z - .10), g.cyl((6.30, y, z), (7.40, y, z), .25, 40)]
    sl = W3.add("DI_ShifterSlide", g.union(*s), at=(xp, P.Y_DIST, P.Z_BOX), bevel=0)
    W3.cut(sl, g.box(4.0, 8.66, 6.195, 6.5, 73.55, 73.95), g.cyl((Q0[0], 6.165, pz), (Q0[0], 6.5, pz), .22, 32),        # 背面的槽（讓 G-277 的頭）與螺帽的沉孔
           g.hole((6.85, y, z), (7.6, y, z), .178, 28), g.hole((6.0, y, z), (7.6, y, z), .127, 24))
    W3.pin("DI_ShifterSafetyPin", .1875, (8.47, 6.075, 73.75), (8.47, 6.285, 73.75), through=[sl], parent=sl, fit=.0005)        # G-404
    # 緩衝柱 G-2845：推片與柱一體；柱往左穿過管座，由墊圈 E-525、開口銷 E-42 擋住；彈簧平時撐開，推不動時推片可以退
    s = [g.cyl((6.02, y, z), (8.0, y, z), .125, 28), g.cyl((7.80, y, z), (7.95, y, z), .165, 28), g.box(7.90, xp, y - .18, y + .18, 70.575, 71.15)]
    bf = W3.add("DI_ShifterBuffer", g.cut(g.union(*s), g.box(7.8, 8.2, y - .055, y + .055, 70.78, 71.3)), at=(xp, y, z), parent=sl, bevel=0)
    W3.add("DI_ShifterBufferWasher", g.cyl((6.2355, y, z), (6.298, y, z), 7 / 32, 28, bore=.1275), at=(6.27, y, z), parent=bf, bevel=0)
    W3.pin("DI_ShifterCotter", 3 / 32, (6.186, y, z - .232), (6.186, y, z + .232), through=(bf,), parent=bf, ch=.01)
    W3.spring("DI_ShifterBufferSpring", sl, (6.851, y, z), bf, (7.799, y, z), .3198, .024, 6, {}, ends="closed")
    W3.touch("DI_ShifterBuffer", "MG_Matrix", "推片推著隊伍左端的字模", .02)
    return sl


GP = dict(pivot=(8.13, 71.70), eye=(7.17, 71.30), rivet=(-.19, -.10), tip=(.93, -.175), y=(5.298, 5.383), drop=7.0)      # 護擋爪（世界 X、Z；爪上的點相對支軸）


def _pawl_angle(x):
    """推桿離開正常位置 x（≤ 0）時護擋爪往下轉的角度：鉚釘頭貼著滑座臂的右面，轉到止銷為止。"""
    (a, b), lim = GP["rivet"], GP["drop"]

    def left(t):
        c, s = math.cos(math.radians(t)), math.sin(math.radians(t))
        return a * c + b * s - a                        # 鉚釘中心往左移的量（負）
    if left(lim) >= x:
        return lim
    lo, hi = 0.0, lim
    for _ in range(40):
        m = (lo + hi) / 2
        lo, hi = (m, hi) if left(m) >= x else (lo, m)
    return lo


def _box_guard(A, ds):
    """字模護擋 G-4041（C51-2 p.286–287）：推桿離開正常位置時，爪尖落進螺桿護罩左端的槽，護罩就不能打開；推桿回到正常位置，滑座的臂把爪推起來，
    爪尖離護罩 .010–.030（Finishing Procedure p.50 第 5 項）。爪平時不接觸字模。安裝位置沒有圖：眼孔鎖在左螺桿座前面，爪朝右，和圖版的方向一致 C。世界座標。"""
    W3 = A.raw
    (px, pz), (ex, ez), (y0, y1) = GP["pivot"], GP["eye"], GP["y"]
    yp, yb = y1 + .002, 11.30 + S[1]                    # 托架前面；左螺桿座的前面
    W3.cut("DI_BracketL", g.cyl((ex, 5.0, ez), (ex, yb, ez), .25, 32))
    s = [g.ex("y", g.circle(ex, ez, .19, 36), yb - .095, yb - .0015), g.ex("y", g.hull_circles([(ex, ez, .189), (7.52, 71.66, .16)]), yb - .0945, yb - .036),
         g.ex("y", [(7.40, 71.50), (8.62, 71.50), (8.62, 71.87), (7.55, 71.87), (7.40, 71.76)], yp, yb - .035)]
    br = W3.add("DI_BoxGuardBracket", g.union(*s), (ex, yb, ez), parent="DI_BracketL", bevel=0)
    DR.washer(W3, "DI_BoxGuardWasher", (ex, yb - .0955, ez), (0, -1, 0), .22, .10, .060, "DI_BracketL")
    W3.screw("DI_BoxGuardScrew", .19, .4375, (ex, yb - .156, ez), (0, 1, 0), "hex", through=[br], into="DI_BracketL", parent="DI_BracketL", hd=.30, hh=.12)
    q = lambda u, w, r: (px + u, pz + w, r)
    tx, tz = GP["tip"]
    rx, rz = GP["rivet"]
    m = g.union(g.ex("y", g.hull_circles([q(0, 0, .13), q(.32, 0, .07)]), y0, y1), g.ex("y", g.hull_circles([q(.32, 0, .07), q(tx, tz, .045)]), y0, y1), g.ex("y", g.hull_circles([q(0, 0, .13), q(rx, rz, .08)]), y0, y1))
    pw = W3.add("DI_BoxGuardPawl", m, (px, (y0 + y1) / 2, pz), parent=br, bevel=0)
    W3.turn(pw, (0, 1, 0))
    W3.screw("DI_BoxGuardPawlStud", .125, .165, (px, y0 - .002, pz), (0, 1, 0), "fil", through=[pw], into=br, parent=br, hd=.24, hh=.055)
    rv = g.turned((px + rx, 0, pz + rz), (0, 1, 0), [(5.05, .030), (5.065, .0590), (5.115, .0595), (5.115, .045), (y1 - .004, .045)], 24)
    W3.add("DI_BoxGuardPawlRivet", rv, (px + rx, y0, pz + rz), parent=pw, bevel=0)
    W3.cut(pw, g.hole((px + rx, 5.2, pz + rz), (px + rx, 5.5, pz + rz), .0455, 20))
    # 止銷 H-192：爪轉到底時桿的下緣靠在銷上
    t = math.radians(GP["drop"])
    u = .27
    zs = pz - u * math.tan(t) - (.13 - .06 / .32 * u) * 1.018 / math.cos(t) - 1 / 32 - .002
    W3.pin("DI_BoxGuardPawlPin", 1 / 16, (px + u, y0 + .01, zs), (px + u, yp + .072, zs), through=[br], parent=br, fit=.0005, ch=.008)
    # 扭簧 G-4037 套在柱 G-4038 上：短腳靠著托架上緣，長腳由下面把鉚釘往上推
    sx, sz = 7.56, 71.74
    W3.screw("DI_BoxGuardPawlSpringStud", .125, .255, (sx, yp - .175, sz), (0, 1, 0), "fil", into=br, parent=br, hd=.19, hh=.035)
    D, d = .165, .020
    k = 3 * 16                                          # 三圈；長腳由線圈的下切點伸到鉚釘桿的下面
    coil = [(sx + D / 2 * math.sin(2 * math.pi * i / 16), yp - .015 - (.10 * i / k), sz - D / 2 * math.cos(2 * math.pi * i / 16)) for i in range(k + 1)]
    yl = coil[-1][1]
    a, b = px + rx - sx, sz - D / 2 - pz - rz           # 線圈下切點相對鉚釘中心：往左 a、往上 b；長腳的中心線離鉚釘中心 r
    r = .045 + d / 2 + .003
    m = -math.tan(math.asin(r / math.hypot(a, b)) + math.atan2(b, a))
    leg = [(sx + (a + .05) * f, yl, sz - D / 2 + m * (a + .05) * f) for f in np.linspace(0, 1, 9)[1:]]
    sg = g.sweep(coil + leg, g.circle(0, 0, d / 2, g.WSEG), ref=(0, 1, 0))
    it = W3.add("DI_BoxGuardPawlSpring", sg, (sx, yp, sz), parent=br, bevel=0)
    it.props["kind"] = "spring"
    lift = np.zeros((len(sg.v), 3))                     # 爪轉到底時長腳跟著鉚釘往上彎（懸臂的形狀）
    a = math.radians(GP["drop"])
    up = rz * math.cos(a) - rx * math.sin(a) - rz
    n0 = len(coil) * g.WSEG
    f = np.repeat(np.linspace(0, 1, 9)[1:], g.WSEG)
    lift[n0:, 2] = up * f ** 2 * (3 - f) / 2
    for key in ("bend", "bend_dist"):
        W3.shape(it, key, g.Mesh(np.asarray(it.mesh.v) + lift, it.mesh.f, it.mesh.m))
    _guard_drive(W3, pw, it, ds)
    # 護罩左端的槽
    W3.cut("DI_Guard", g.box(8.9, px + tx + .045 + .035, y0 - .028, y1 + .028, 71.2, 71.7))


def _guard_drive(W3, pw, sg, ds):
    """爪與扭簧跟著推桿走。爪在推桿離開正常位置的頭 .02 吋就轉到底，轉折處要另外取樣。"""
    def knots(xs, x):
        xs = np.unique(xs)
        out = [xs]
        for a, b in zip(xs, xs[1:]):
            fa, fb = x(a), x(b)
            for lv in (-1e-5, -.03):
                if (fa - lv) * (fb - lv) < 0:
                    p, q = a, b
                    for _ in range(40):
                        m = (p + q) / 2
                        p, q = (m, q) if (x(m) - lv) * (fa - lv) > 0 else (p, m)
                    out.append([p, q])
        k = np.unique(np.concatenate(out))
        add = [np.linspace(a, b, 9) for a, b in zip(k, k[1:]) if -.031 <= min(x(a), x(b)) and abs(x(a) - x(b)) > 1e-6]
        return np.unique(np.round(np.concatenate([k, *add]), 9))
    xc, xd = lambda c: K.SH.x(c), lambda t: W.pusher(t) - K.SH.X_HOME
    cs, dd = knots(shift_knots(), xc), knots(np.asarray(ds), xd)
    a1 = _pawl_angle(xc(360))
    for it, ch, ch2, k in ((pw, "ry", "ry", 1.0), (sg, "key:bend", "key:bend_dist", 1 / GP["drop"])):
        W3.drive(it, ch, "cam", lambda c, k=k: _pawl_angle(xc(c)) * k, cs)
        W3.drive(it, ch2, "dist", lambda t, k=k: (_pawl_angle(xd(t)) - a1) * k, dd)


def _shift_link(W3, sl, lev, ds):
    """連桿 B-635：扁桿帶兩個軸承塊（B-633），滑桿 B-634 穿過兩塊；彈簧 G-1408 套在兩塊之間，把滑桿頂向左，滑座卡住時就壓縮。先畫成水平，再轉到位。"""
    ph = _phi(0.0)
    tx, tz = _top(0.0)
    c = np.array((Q0[0], Y_ROD, Q0[1] + S[2]))
    c2 = np.array((tx, Y_ROD, tz + S[2]))
    D0 = math.hypot(c2[0] - c[0], c2[2] - c[2])
    e = (c2 - c) / D0
    y0, y1 = Y_ROD + .245, Y_ROD + .360              # 扁桿前、後面：走在導軌與滑座的前面

    def seg(a, b, r, bore=0.0, n=28):
        return g.cyl((c[0] - b, Y_ROD, c[2]), (c[0] - a, Y_ROD, c[2]), r, n, bore=bore)

    def box(a, b, u0, u1, h):
        return g.box(c[0] - b, c[0] - a, u0, u1, c[2] - h, c[2] + h)
    s = [g.ex("y", g.hull_circles([(c[0], c[2], .22), (c[0] - 1.0, c[2], .22)]), y0, y1), box(1.0, LK_BLOCK[1] + .20, y0, y1, .2195)]
    s += [box(q - .20, q + .20, Y_ROD - .23, y1 - .004, .235) for q in LK_BLOCK]
    lk = g.cut(g.union(*s), seg(9.0, D0, RODR + .003, n=32))
    lk = W3.add("DI_ShifterLink", lk.rot("y", ph, c), at=c, bevel=0)
    _shift_drive(W3, lk, "ry", lambda x: _phi(x) - ph, ds)
    W3.turn(lk, (0, 1, 0))
    # 滑桿 B-634 左端壓扁成眼。墊圈 D-2463（孔 .3125、外徑 31/64、厚 3/32，C51-2 p.279、409）由開口銷 E-42 擋在左軸承塊旁
    eye = (Y_ROD + .055, Y_ROD + .155)
    s = [seg(ROD_R, D0 - .52, RODR), box(D0 - .56, D0, *eye, .15), g.ex("y", g.circle(c[0] - D0, c[2], .22), eye[0] + .001, eye[1] - .001)]
    rod = W3.add("DI_ShifterRod", g.union(*s).rot("y", ph, c), at=c2, bevel=0)
    _shift_drive(W3, rod, "ry", lambda x: _phi(x) - ph - _angle(x), ds)
    W3.turn(rod, (0, 1, 0))
    W3.route(rod, [tuple(e * 9)])                       # 拔掉開口銷，沿自己的軸線往左抽出
    a = LK_BLOCK[1] - .20                              # 左軸承塊的右面；往右依序是開口銷、墊圈、彈簧
    q = c + e * (a - .058)
    W3.pin("DI_ShifterCotter", 3 / 32, q - (0, .232, 0), q + (0, .232, 0), through=(rod,), parent=rod, ch=.01)
    w = a - .108
    W3.add("DI_ShifterWasher", seg(w - 3 / 32, w, 31 / 128, bore=.3125 / 2).rot("y", ph, c), at=c + e * (w - .047), parent=rod, bevel=0)
    W3.spring("DI_ShifterLinkSpring", rod, c + e * (w - 3 / 32 - .001), lk, c + e * (LK_BLOCK[0] + .20), .425, .044, 44, {}, ends="closed")
    # 右端螺絲 G-2370、左端螺絲 B-636，各一個螺帽 D-802（8-32）
    W3.screw("DI_ShifterLinkScrewRight", .164, .35, (c[0], y0, c[2]), (0, 1, 0), "fil", through=[lk, sl], parent=sl, hd=.36, hh=.15)
    DR.nut(W3, "DI_ShifterLinkNut", (c[0], 6.1655, c[2]), (0, 1, 0), 5 / 16, .115, .082, sl)
    W3.screw("DI_ShifterLinkScrewLeft", .164, .4375, (c2[0], eye[0], c2[2]), (0, 1, 0), "fil", through=[rod, lev], parent=lev, hd=.36, hh=.10)
    DR.nut(W3, "DI_ShifterLinkNut", (c2[0], Y_ROD + .172 + 3 / 16 + .001, c2[2]), (0, 1, 0), 5 / 16, .115, .082, lev)
    W3.joint(lk, sl, c, "推桿連桿右端")
    W3.joint(rod, lev, c2, "推桿連桿左端")
    W3.joint(lk, rod, c + e * LK_BLOCK[1], "保險連桿平常不伸縮")       # 滑桿穿在左軸承塊的孔裡：兩件真正相接的地方


def _shifter(A):
    ds, _ = lift_knots()
    W3 = A.raw                      # 長桿一端屬於主凸輪軸那一群：用世界座標
    gd = _shift_guide(W3)
    sl = _shift_slide(W3)
    _shift_drive(A, sl, "x", lambda x: x, ds)
    # 長桿 B-313：直的扁鋼，下寬上窄；下端貼在轂的直槽裡（世界 Y 約 4.6，實機左側照），上端到連桿滑桿的後面（Y 5.86），全長只往後斜 2 度
    hx, hz = K.SH.HUB
    r0 = K.SH._a()[0]
    L, yh = K.SH.LEVER, 4.62

    def on(d, w=0.0):               # 長桿中心線上離轂心 d 處
        a = math.radians(r0)
        return hx + d * math.sin(a) + w * math.cos(a), hz + d * math.cos(a) - w * math.sin(a)
    rings = []
    for d in (.95, 1.02, 4.80, 12.0, 24.0, 37.0, L, L + .16, L + .24):
        w = {.95: .40, L: .25, L + .16: .19, L + .24: .08}.get(d, np.interp(d, [1.0, 5.0, 37.0], [.46, .44, .26]))
        y = np.interp(d, [4.80, 37.0], [yh, Y_ROD + .172])
        rings.append([(*on(d, -w)[:1], y, on(d, -w)[1]), (*on(d, w)[:1], y, on(d, w)[1]), (*on(d, w)[:1], y + 3 / 16, on(d, w)[1]), (*on(d, -w)[:1], y + 3 / 16, on(d, -w)[1])])
    m = g.loft(rings)
    lev = W3.add("DI_ShifterLever", m if g.signed_volume(m) > 0 else m.flip(), at=(hx, yh, hz), parent="DI_ShifterArm", bevel=0)
    # 轂 B-297：長圓管、前端夾長桿的座、管上的短柱；後端橫著一個壓簧套筒，左端半球（實機左側照與 EP31 Fig. 1 圖例 1），右半開槽夾著從動件
    ny, hg = K.SH.NOSE_Y, RIDER_H
    xr = hg[0] + .02                                      # 從動件短腳的受壓面
    st = np.array((xr - 2.15, ny, RIDER_Z))               # 套筒底：彈簧裝好 2.15
    s = [g.cyl((hx, 4.46, hz), (hx, 12.26, hz), .60, 40),
         g.ex("y", g.hull_circles([(*on(.30, u), .12) for u in (-.52, .52)] + [(*on(4.45, u), .12) for u in (-.50, .50)]), yh + .04, 5.36),
         *[g.ex("y", g.hull_circles(q), a, b) for a, b in ((ny - .85, ny - .29), (ny + .29, ny + .80))
           for q in ([(hx, hz, .58), (*hg, .26), (-14.62, RIDER_Z, .50)], [(-14.62, RIDER_Z, .499), (*RIDER_S, .27)])],
         g.cyl((st[0] + .25, ny, RIDER_Z), (-14.45, ny, RIDER_Z), .66, 48), g.sphere((st[0] + .25, ny, RIDER_Z), .66, 48),
         g.ex("y", g.hull_circles([(hx, hz, .5), (-15.90, RIDER_Z, .45), (-15.0, RIDER_Z, .45)]), ny - .60, ny + .60),
         g.cyl((hx, 6.40, hz), (hx, 6.40, hz + .92), .34, 32),
         g.cyl((hx + .45, 11.60, hz + .80), (hx + .45, SHIFT_SPR[1] + .16, hz + .80), .20, 24), g.ex("y", g.hull_circles([(hx, hz, .5), (hx + .45, hz + .80, .20)]), 11.60, 12.26),
         g.box(hx + .01, hx + .19, SHIFT_SPR[1] - .24, SHIFT_SPR[1] + .20, hz - .10, hz + .95), g.box(hx + .10, hx + .45, SHIFT_SPR[1] - .24, SHIFT_SPR[1] + .20, hz + .72, hz + .95),
         g.turned((0, SHIFT_SPR[1], hz + .10), (1, 0, 0), [(hx + .12, .17), (hx + .30, .17), (SHIFT_SPR[0] - .06, .11), (SHIFT_SPR[0] + .06, .11), (SHIFT_SPR[0] + .12, .085), (SHIFT_SPR[0] + .15, .04)], 24)]        # 拉簧掛柱：錐形、圓頭、朝右（單件照），彈簧鉤可由柱端脫下
    arm = W3.add("DI_ShifterArm", g.union(*s), at=(hx, ny, hz), parent="DI_ShifterShaft", bevel=0)
    c0, c1 = [np.array(on(d)) for d in (.0, 4.9)]
    u = (c1 - c0) / np.linalg.norm(c1 - c0)
    v = np.array((-u[1], u[0]))
    W3.cut(arm, g.ex("y", g.ccw([tuple(c0 + v * .47), tuple(c1 + v * .47), tuple(c1 - v * .47), tuple(c0 - v * .47)]), yh - .3, yh + 3 / 16 + .001), g.cyl(st, st + (3.3, 0, 0), .45, 36))      # 套筒的孔往右打通，彈簧才退得出來
    for d in (1.42, 3.90):                              # B-74 3/8-16 × 5/8，一字槽大圓頭
        W3.screw("DI_ShifterLeverScrew", .375, .625, (on(d)[0], yh, on(d)[1]), (0, 1, 0), "fil", through=[lev], into=arm, parent=lev, hd=.58, hh=.17)
    W3.screw("DI_ShifterHubSetScrew", .375, .75, (hx, 6.40, hz + .378 + .75), (0, 0, -1), "hex", into=arm, parent=arm)       # B-85
    # 軸的前端架在模具齒輪臂的立耳（CA.SHIFT_EAR，孔由 06 開），後端架在左支架頂上的軸承座；軸承座可拆，整組才能往後退出立耳
    sb = BEAR["z"]
    pd = W3.add("DI_ShifterBearing", g.union(g.ex("y", g.hull_circles([(hx, hz, .54), (hx - .10, sb + .30, .27), (-14.40, sb + .30, .27)]), *BEAR["y"]),
                                             g.box(*BEAR["foot"][:4], sb + .001, sb + .36)), at=(hx, sum(BEAR["y"]) / 2, hz), parent="FR_CamBracketL", mat="CastIronPaint", bevel=0)
    x0, x1, y0, y1 = BEAR["foot"][:4]
    W3.cut(pd, g.box(-17, -12, 10, 15, sb - 1, sb + .001))
    W3.pad("FR_CamBracketL", ((x0 + x1) / 2, (y0 + y1) / 2, sb), (0, 0, 1), (x1 - x0 + .06, y1 - y0 + .06), .60, sides=(1, 0, 0))
    for x, y in BEAR["screws"]:
        W3.screw("DI_ShifterBearingScrew", .3125, 1.0, (x, y, sb + .36), (0, 0, -1), "fil", through=[pd], into="FR_CamBracketL", parent=pd, hd=.42, hh=.19)
    sft = W3.pin("DI_ShifterShaft", .75, (hx, CA.SHIFT_EAR["y"][0] - .05, hz), (hx, BEAR["y"][1] + .05, hz), through=("CA_MoldGearArm", pd, arm), parent=pd)
    _shift_drive(A, sft, "rz", _angle, ds)
    A.turn(sft, (0, 1, 0))
    W3.oil("CA_MoldGearArm", (hx, sum(CA.SHIFT_EAR["y"]) / 2, hz + CA.SHIFT_EAR["r"]), (0, 0, 1), depth=.60)        # 軸的兩端各一（潤滑手冊 28）
    W3.oil(pd, (hx, sum(BEAR["y"]) / 2, hz + .54), (0, 0, 1), depth=.30)
    # 從動件 B-76：L 形，轉角掛在轂的叉耳上（鉸鏈螺絲 B-77），長的一腳往右、圓頭騎在凸輪 2 上；短的一腳往上，由壓簧 B-75 往右頂，
    # 另一支 B-77 也橫穿兩片側板，擋在短腳的右邊（C51-2 p.278–279 同一料號兩種用途；B-297 的側板上看得到兩個孔）
    nx, nz = K.SH.NOSE
    s = [g.ex("y", g.hull_circles([(*hg, .28), (nx, nz + .47, .25)]), ny - .28, ny + .28), g.sphere((nx, ny, nz), K.SH.NOSE_R, 56),
         g.ex("y", g.hull_circles([(*hg, .28), (xr + .13, st[2] - .2, .13), (xr + .13, st[2] + .40, .13)]), ny - .278, ny + .278)]
    rd = W3.add("DI_ShifterRider", g.union(*s), at=(nx, ny, nz), parent=arm, bevel=0)
    W3.cut(rd, g.box(-17, xr, ny - 1, ny + 1, st[2] - .44, st[2] + .7), g.box(-13.80, -13.15, ny - 1, ny + 1, 34.8, 35.74))      # 後者讓開凸輪 2 的左緣（桿擺到最左時）
    W3.cam(2, "DR_Cam02Shifter", rd, K.SH.NOSE_R)
    W3.screw("DI_ShifterRiderScrew", .3125, 1.62, (hg[0], ny + .80, hg[1]), (0, -1, 0), "fil", through=[rd], into=arm, parent=arm, hd=.46, hh=.12)
    W3.screw("DI_ShifterRiderScrew", .3125, 1.62, (RIDER_S[0], ny + .80, RIDER_S[1]), (0, -1, 0), "fil", into=arm, parent=arm, hd=.46, hh=.12)
    # 壓簧 B-75：自由長 3 27/32、15 圈、線徑 .135（實長 2.03）；裝好 2.15，不可再短
    W3.spring("DI_ShifterRiderSpring", arm, st, rd, (xr, ny, st[2]), .6775, .135, 13, {}, ends="closed")
    # 拉簧 B-79：把長桿往右拉，推片因此把字模推進分類箱
    xs = {"cam": shift_knots(), "dist": ds}
    # 彈簧在左支架的內側（EP5 3c、21b）：3/8 × 1 1/4 六角螺絲由外側鎖穿腹板，露在內側的一段車細了掛鉤；彈簧與腹板內面之間清出一條槽
    # 單件照的掛柱在轂的中段；模型那裡夾在齒輪臂座與凸輪 2 之間只有 .15 吋，柱與彈簧移到後端（docs/modules/09.md 2d 主控裁定）
    xq, yq = SHIFT_SPR
    zq, xw = 24.50, -15.40
    W3.cut("FR_CamBracketL", g.box(-14.76, -13.6, yq - .42, yq + .42, zq - .50, 36))
    sq = W3.screw("DI_ShifterSpringScrew", .375, 1.25, (xw - .02, yq, zq), (1, 0, 0), "hex", through=(), into="FR_CamBracketL", parent="FR_CamBracketL", spot=.3)
    W3.cut(sq, g.cut(g.cyl((-14.60, yq, zq), (-13.9, yq, zq), .30, 32), g.cyl((-14.7, yq, zq), (-13.8, yq, zq), .11, 32)))
    sp = _big_loops(W3, _hooked(W3, "DI_ShifterSpring", arm, np.array((xq, yq, hz + .10)), .113, sq, np.array((xq, yq, zq)), .113, .52, .10, 72, xs), .32)     # 外徑 .62：Fig. 1 的簧徑比；EP5 步驟 21 記約 1 吋、長 8 吋
    W3.after(sp, sq)
    W3.route(sp, [(.24, 0, 0), (0, 0, 1)])
    W3.unit("移位桿轉軸", [pd], [(0, 1.35, 0), (0, 0, 1)])
    _shift_link(W3, sl, lev, ds)
    _box_guard(A, ds)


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
# 入口彈簧所在平面、框上的柱與拱架鉤 (Y, Z)。Fig. 10 的彈簧往後下方約 42 度，扣掉 h10 的偏差後通過 (5.12, 66.95)、(2.83, 64.90)，
# 後端進到拱架左腿後緣；長 4 1/8（EP5 41b）。前端被刻度盤擋住，柱的位置由長度反推 C
SPR_X, SPR = 6.72, ((6.42, 67.95), (3.31, 65.25))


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
# 定位塊 I-3294 與螺絲。下面那塊是長方形（Figs. 6、10）；一角壓在操作桿 4 下面，照桿座的圓讓開（C）
E_BLOCKS = (([(7.15, 62.20), (8.05, 63.38), (9.30, 62.45), (8.30, 61.45), (7.55, 61.70)], ((7.58, 62.19), (8.80, 62.46))),
            ([(4.04, 59.95), (4.88, 58.84), (6.53, 60.00)] + [(6.02 + .42 * math.cos(math.radians(a)), 60.96 + .42 * math.sin(math.radians(a))) for a in range(282, 160, -13)],
             ((5.25, 60.35), (4.96, 59.45))))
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

    傳回（托架, 鉸座）。左腿外板離字模庫較遠，法蘭與側板之間由一片往內的腹板相連。
    左側板和右側一樣有兩個窗、一道斜筋：h10 相機在這一帶偏 (Y +.82, Z −1.20)（由鉸軸 HINGE 定出），扣掉以後，Fig. 10 的窗、定位塊、鉸座板螺絲
    和 Fig. 6 鏡射的位置差 .0–.4 吋。窗裡看到的亮片是字模庫的側條（模型由同一角度也看得到），圓筒在側板後面，不屬於這裡。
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
    s.append(ex(g.thick([(5.98, 63.78), (7.05, 62.55)], .18), E_PLATE[1] - .06, E_PLATE[1] + .13, ch=.045))         # 上窗前緣的斜筋（Figs. 6、10 都有一道亮稜）
    if sd < 0:                                          # 往內的腹板；螺絲頭處開缺口
        s.append(g.box(seat, _mx(E_PLATE[0], sd), 1.65, 2.13, 58.30, 65.55))
        q = [(math.radians(a), .64 + .16 * min(1.0, max(0.0, (205 - a) / 20))) for a in range(110, 286, 7)]           # 鉸眼後方的弧形凸緣（Fig. 10）；下半較窄，讓開 02 的指示桿托架
        s.append(ex([(HINGE[0] + r * math.cos(t), HINGE[1] + r * math.sin(t)) for t, r in q] + [(HINGE[0] + .50 * math.cos(t), HINGE[1] + .50 * math.sin(t)) for t, r in q[::-1]], E_PLATE[0] + .01, E_PLATE[1] + .22))
    else:
        s += [cy(OPL, .36, E_PLATE[1] - .01, 34.16)]                                                     # 操作桿 4 的座
        s += [g.box(LEG_R[0] + .02, E_PLATE[0] + .01, 4.95, 5.35, STOP_Z - .25, STOP_Z + .25)]             # 調整螺絲的耳
    body = g.cut(g.union(*s), g.ex("x", win, *sorted((xf - sd, seat + sd * .1))))
    body = g.cut(body, *[ex(g.fillet(w, .12), 32.6, 34) for w in (E_WIN1, E_WIN2)])
    if sd > 0:                                          # 左邊同一處被指示托架擋住，看不到有沒有凹槽
        body = g.cut(body, ex(g.fillet(E_POCKET, .12), E_PLATE[1] - .20, 35))
    if sd < 0:
        # 02 指示桿托架的腳（兩螺絲兩銷的方板）貼在側板外面：直肋在這一段銑平（Fig. 10 看到的是方板，肋被蓋住）
        body = g.cut(body, ex(g.hull_circles([(4.91, 65.40, .05), (3.34, 64.27, .05), (4.18, 63.27, .05), (5.75, 64.20, .05)]), E_PLATE[1], 34.5))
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
    W3.screw("DI_EntrancePinSetScrew", .164, .3125, (_mx(33.0, sd), HINGE[0] + .151 + .3125, HINGE[1]), (0, -1, 0), "set", into=hb, parent=hb)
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
    W3.route(lk, [(-.55, 0, 0), (0, 1.5, 5), (0, 9, 9), (1, 0, 0)])       # 先往左讓開右腿外板，往上抽離撐架，再往後上方越過腿的後緣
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
GUARD_X = ((9.47, 9.78), (31.98, 32.30))        # 左臂 G-888、右臂 G-2085：左臂緊接推桿導軌的右端（C51-2 p.304 讀得 X 9.36–9.76）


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
        f0, f1 = (a, 10.56) if d > 0 else (31.35, b)
        m = g.union(g.ex("x", g.thick([GUARD_SH, (4.80, 72.80), (4.45, 72.20), (4.41, zf + .12)], .36, .20, cap="flat"), a, b),
                    g.cyl((a, *GUARD_SH), (b, *GUARD_SH), .36, 32), g.box(f0, f1, 4.23, 5.08, zf, zf + .25))
        arm = W3.add("DI_ScrewGuardArm", m, ((a + b) / 2, *GUARD_SH), parent=sh, bevel=0)
        W3.cut(arm, g.hole((a - .1, *GUARD_SH), (b + .1, *GUARD_SH), GUARD_SR + .002, 28))
        c, u = np.array(((a + b) / 2, *GUARD_SH)), np.array((0, -.6, .8)) * .4375           # 銷斜著打：往前上方抽出時從梁的前面經過
        W3.pin("DI_ScrewGuardPin", .1875, c - u, c + u, through=(sh, arm), parent=arm)
        xq, xp = (10.33, 9.97) if d > 0 else (31.54, 31.90)     # 每臂一支螺絲 J-223、一支銷 D-401：G-886 圖版兩端各一大一小兩孔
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
    # 隔片板螺絲 I-3335 的凸座：左右下角、下橫軌的下面（C51-2 p.334 I-3274 圖版下緣兩角各一孔）
    ic, xc = near(68.76), (xl + .21, xr - .21)
    s += [g.cyl((x, *(lw[ic] + u[ic] * .125)), (x, *(lw[ic] + u[ic] * RAIL[0])), .095, 20) for x in xc]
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
    sp = _hooked(W3, "DI_EntranceSpring", fr, np.array((SPR_X, *SPR[0])), .073, hk, np.array((SPR_X, yh, zh)), rh, .374, .063, 36, {})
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
    for x in xc:
        A.screw("DI_PartitionPlateScrew", .099, RAIL[0] - .014, (x, *(lw[ic] + u[ic] * (RAIL[0] + .0005))), (0, *(-u[ic])), "fil", through=[fr], into=plate, parent=fr, hd=.16, hh=.07, spot=.12)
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


# ── 離合器（LMP pp.264–268、Figs. 1-19、2-19：1 皮帶輪、2 皮墊、3 彈簧、5 凸緣、7 與 8 止動塊、9 墊圈凸緣、11 鍵、13 滾花輪、
#    16 拉簧、17 彈簧環、20 桿、24 凸面環、25 平衡彈簧、33 止動螺絲） ──
XB = P.BELT_RUN_X               # 皮帶中心面的世界 X：走雙槽輪的外槽（中間軸端的皮帶輪同一平面），內槽空著
X_PUL = (-.79, .26)             # 皮帶輪左右端面，相對皮帶中心面
DOG_TURN, WF_OUT = 13.5, .02    # 過載時墊圈凸緣比軸多轉的角度（擋螺絲頂到止動塊 8）、被平衡彈簧往右推開的距離
RAMP_K = .20                    # 止動塊斜面的斜率
COLLAR24 = (36.93, 37.09, 37.27, 1.135)      # 凸面環：峰、谷、背面的 X、外半徑
R_BELT = .156                   # 圓皮帶半徑（5/16 吋）


def _vee(p, x0, x1, grooves, bore):
    """離合器皮帶輪 G-2380：槽形與中間軸端的 DR_DistPulley 用同一個函式（m10.vee）。左面凹盤收兩個螺旋環（LMP Fig. 2-19），右面中央沉孔收軸環。"""
    return g.cut(DR.vee((0, *p), (1, 0, 0), P.DIST_PULLEY_D[1] / 2, P.DIST_PULLEY_D[0] / 2, grooves, (x0, x1), bore),
                 g.ring([(x0 - 1, .44), (x0 + .58, .44), (x0 + .58, 1.70), (x0 - 1, 1.70)], (0, *p), (1, 0, 0), 72),
                 g.cyl((x0 - 1, *p), (x0 + .05, *p), .60, 40), g.cyl((x1 - .105, *p), (x1 + 1, *p), .62, 40))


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


def _wavy(back, knots, r0, r1, per=90.0):
    """端面有凸面的環：背面在 X＝back，端面高度由 knots [(角度, X)…]（per 度一週期，線性）決定。"""
    base = sorted((a % per, x) for a, x in knots)
    a0 = np.array([a for a, _ in base])
    xs = np.array([x for _, x in base])
    k = round(360 / per)
    ang = np.unique(np.round(np.concatenate([a0 + per * i for i in range(k)] + [np.arange(0, 360, 1.5)]), 6))
    f = np.interp(ang, np.concatenate([a0 + per * i for i in range(-1, k + 1)]), np.tile(xs, k + 2))
    n = len(ang)
    v = []
    for a, x in zip(np.radians(ang), f):
        for r, q in ((r0, back), (r1, back), (r1, x), (r0, x)):
            v.append((q, CK[0] + r * math.cos(a), CK[1] + r * math.sin(a)))
    q = [(i * 4 + k, i * 4 + (k + 1) % 4, ((i + 1) % n) * 4 + (k + 1) % 4, ((i + 1) % n) * 4 + k) for i in range(n) for k in range(4)]
    m = g.Mesh(v, q)
    return m if g.signed_volume(m) > 0 else m.flip()


def _ck(x, r, a):
    """離合器軸上：X＝x、半徑 r、方位 a 度（由 +Y 往 +Z）的點。"""
    return np.array((x, CK[0] + r * math.cos(math.radians(a)), CK[1] + r * math.sin(math.radians(a))))


def _ramp(t):
    """止動塊 7 斜面的 X；t 是沿轉向（方位增加）的弦向位置。"""
    return 36.165 - RAMP_K * t


def _block(poly, a, r0, r1):
    """止動塊：截面 poly 為 (t, X)，沿方位 a 的半徑方向由 r0 到 r1。"""
    c, s = math.cos(math.radians(a)), math.sin(math.radians(a))
    return g.extrude(g.ccw(poly), r0, r1).xf(np.array([(0, -s, c), (1, 0, 0), (0, c, s)]).T, np.array((0, *CK)))


def _pinch(A, part, it, x, r, a, L, hd):
    """開口環的夾緊螺絲：開口在方位 a，螺絲沿切線穿過開口兩側。"""
    u = np.array((0, -math.sin(math.radians(a)), math.cos(math.radians(a))))
    c = _ck(x, r, a)
    A.cut(it, g.box(-1, 1, -.03, .03, -.9, .2).xf(np.array([(1, 0, 0), u, np.cross((1, 0, 0), u)]).T, _ck(x, .9, a)))
    p = c - u * .15
    A.cut(it, g.hole(p, p - u * .9, hd / 2 + .012, 24), g.hole(p - u * .02, c + u * .03, .094, 20))
    return A.screw(part, .164, L, p, u, "fil", into=it, parent=it, hd=hd, hh=.10)


def _clutch(A):
    """離合器組。動力：皮帶輪 1（空套在軸上）→ 皮墊 2 → 墊圈凸緣 9（空套）→ 止動塊 7 的斜面推 8 → 凸緣 5 → 鍵 11 → 軸。
    彈簧 3 頂在軸端墊圈上，把凸緣 5 往左壓。螺桿被卡住時，7 沿斜面滑過 8；凸緣 5 掉回去，滾花輪靠到軸承端面，
    皮墊上沒有壓力，平衡彈簧 25 把 9 推離皮帶輪（LMP pp.264–268）。"""
    X = (1, 0, 0)
    b = dx(XB)
    xp1 = b + X_PUL[1]                                  # 皮帶輪右端面
    br = "DI_BracketR"
    cy = lambda x0, x1, r, n=48, **k: g.cyl((x0, *CK), (x1, *CK), r, n, **k)
    ho = lambda x0, x1, r, n=48: g.hole((x0, *CK), (x1, *CK), r, n)
    # 軸座 G-2260：安裝板貼在梁右端的前面，螺栓 A-13 由後面鎖入、兩支銷 G-240 由前面打入（C51-2 p.330–331；LMP Fig. 1-19 編號 28）
    x0, x1 = X_CBR
    pv = dyz(CL_PIVOT)
    yf = CB_FACE - .45
    s = [cy(x0, x1, .90), g.box(*CB_PLATE, yf, CB_FACE + .05, 73.42, CB_TOP), _yz(g.hull_circles([(*CK, .55), (12.70, 73.95, .42)]), 37.50, CB_PLATE[1]),
         _yz(g.hull_circles([(*CK, .55), (*pv, .30)]), 37.70, CB_PLATE[1])]
    cb = A.add("DI_ClutchBracket", s, at=((x0 + x1) / 2, *CK), cast=dict(fillet=.15, round_=.06, voxel=.07, adaptivity=.02))
    A.cut(cb, g.box(36, 40, CB_FACE - .001, 15, 71.5, 77), g.box(36, 40, yf - .5, yf, 74.25, 77), g.box(36, x0, 9, 12.3, 70, 76), g.box(x1, 41, 9, 15, 70, 76), g.box(36, 37.695, 11.9, 15, 68, 71.5), g.box(CB_PLATE[1] + .015, 40, 11.9, 15, 68, 71.5))
    A.route(A.screw("DI_ClutchBracketScrew", .5, 1.75, (CB_X, CB_SEAT, CB_Z), (0, -1, 0), "hex", through=["DI_Beam"], into=cb, parent="DI_Beam"), [(0, 1.80, 0), (0, 0, -1)])
    for x in (36.97, 37.98):
        A.route(A.pin("DI_ClutchBracketDowel", .1875, (x, yf + .01, 74.80), (x, yf + .76, 74.80), through=(cb, "DI_Beam"), parent=cb, fit=.001), [(0, -1, 0)])
    # 軸承：左端在右螺桿座的眼裡，右端托著凸緣 5 的長柄
    rl = .20                                            # 左軸頸半徑
    A.cut(br, ho(32.0, 33.0, rl + .012), ho(32.0, 32.50, .27))         # 左端沉孔收墊圈 G-3078：外面緊鄰護罩右臂
    for q0, q1, r, ro, par, yo in ((32.80, X_BRR[1] - .01, rl, .28, br, CK[0] - .45), (x0, x1, .60, .74, cb, CK[0] - .90)):
        bs = A.add("DI_ClutchBearing", cy(q0, q1, ro, ch=.01, bore=r + .002), at=((q0 + q1) / 2, *CK), parent=par, bevel=0, bearing=1)
        A.cut(par, ho(q0, q1 + .4, ro + .001))
        xm = (q0 + q1) / 2                              # 油孔（潤滑手冊 136）
        A.oil(par, (xm, yo, CK[1]), (0, -1, 0), depth=.30)
        A.cut(bs, g.hole((xm, yo, CK[1]), (xm, *CK), .0625, 16))
    # 軸總成 G-3081：軸、齒輪與環都用銷固定（C51-2 p.332–333）
    xs, xe = 38.10, 39.42                               # 彈簧 3 的座、軸的右端
    sh = A.add("DI_ClutchShaft", g.cut(g.turned((0, *CK), X, [(32.502, rl - .015), (32.517, rl), (32.55, rl), (32.55, .13), (32.67, .13), (32.67, rl), (33.93, rl), (33.93, RJ), (xe - .02, RJ), (xe, RJ - .02)], 40),
                                       g.box(37.20, 40, CK[0] - .0635, CK[0] + .0635, CK[1] + .155, CK[1] + 1)), at=(X_GCL[0], *CK), bevel=0)
    A.drive(sh, "rx", "drive", lambda t: W_SCREW * t, [0, 1], extend=True)
    A.turn(sh, X)
    wl = A.add("DI_ClutchShaftWasher", cy(32.438, 32.498, .25, 36, bore=.100), at=(32.47, *CK), parent=sh, bevel=0)        # G-3078、G-282 10-28 × 3/8（C51-2 p.304 的小圖）
    A.screw("DI_ClutchShaftWasherScrew", .19, .375, (32.438, *CK), X, "fil", through=[wl], into=sh, parent=sh, hd=.30, hh=.09)
    q = A.screw("DI_ClutchShaftScrew", .3125, .50, (32.61, CK[0] - .64, CK[1]), (0, 1, 0), "set", into=br, parent=br)
    A.cut(q, g.cut(g.cyl((32.61, CK[0] - .26, CK[1]), (32.61, CK[0] - .10, CK[1]), .20, 24), g.cyl((32.61, CK[0] - .30, CK[1]), (32.61, CK[0], CK[1]), .055, 20)))
    A.pin("DI_ClutchGearPin", 5 / 32, _ck(34.27, .468, 90), _ck(34.27, .468, 270), through=("DI_ClutchGear", sh), parent="DI_ClutchGear", fit=.001)
    A.cut("DI_ClutchGear", g.hole(_ck(34.27, .30, 90), _ck(34.27, .75, 90), 5 / 64 + .002, 24))        # 銷孔鑽穿到齒頂，銷才打得出來
    co = A.add("DI_ClutchShaftCollar", cy(35.50, 35.715, .33, 40, ch=.01, bore=RJ + .001), at=(35.6, *CK), parent=sh, bevel=0)
    A.pin("DI_ClutchShaftCollarPin", 3 / 32, _ck(35.607, .281, 90), _ck(35.607, .281, 270), through=(co, sh), parent=co, fit=.001)
    A.screw("DI_ClutchStopScrew", .19, .4375, _ck(36.87, RJ, 180), (0, 1, 0), "fil", into=sh, parent=sh, hd=.25, hh=.12)
    A.cut(sh, g.hole(_ck(36.87, .1, 0), _ck(36.87, .4, 0), .097, 20))
    # 皮帶輪與軸同向同速：角速度同一個來源
    pu = A.add("DI_ClutchPulley", _vee(CK, b + X_PUL[0], xp1, (b - P.BELT_GROOVE, b), RJ + .003), at=(b, *CK), parent="DI_Beam", bevel=0)
    A.drive(pu, "rx", "drive", lambda t: W_SCREW * t, [0, 1], extend=True)
    A.turn(pu, X)
    zo = CK[1] + P.DIST_PULLEY_D[1] / 2 - .17           # 油孔在溝底，平常用螺絲塞住（潤滑手冊 138；LMP p.268 編號 27）；內溝的底下是凹盤，所以開在外溝
    A.oil(pu, (b, CK[0], zo), (0, 0, 1), d=.09, depth=zo - CK[1] - RJ + .01)
    A.screw("DI_ClutchPulleyScrew", .164, .25, (b, CK[0], zo - .01), (0, 0, -1), "set", into=pu, parent=pu)
    # 墊圈凸緣 9 與皮墊 2
    w0 = xp1 + .127                                     # 盤的左面
    wf = A.add("DI_ClutchWasherFlange", g.cut(g.turned((0, *CK), X, [(w0, 1.56), (w0 + .25, 1.56), (w0 + .25, .43), (36.72, .43)], 96), ho(35, 38, RJ + .002, 40), ho(35, 36.20, .335, 40)), at=(w0, *CK), parent=sh, bevel=0)
    wa = A.add("DI_ClutchWasher", cy(xp1 + .002, xp1 + .1265, 1.5625, 96, bore=.75), at=(xp1, *CK), parent=wf, bevel=0)
    R7 = -55                                            # 第一個止動塊的方位；兩支拉簧的弦因此接近垂直，鉤的平面才垂直於柱（spring() 的座標）
    for a in (70, 250):
        A.screw("DI_ClutchWasherScrew", .164, .3125, _ck(xp1 + .032, 1.15, a), X, "flat", through=[wa], into=wf, parent=wf)
    A.spring("DI_ClutchBalanceSpring", co, (35.716, *CK), wf, (36.199, *CK), .577, .063, 1.5, {}, ends="closed")
    A.screw("DI_ClutchBankScrew", .19, .22, _ck(w0 + .25, .95, R7 - 34.2), (-1, 0, 0), "fil", into=wf, parent=wf, hd=.26, hh=.243)
    # 凸緣 5：大徑裝兩個環，長柄穿過軸座，右端沉孔收彈簧 3
    fl = g.cut(g.turned((0, *CK), X, [(36.16, .795), (37.30, .795), (37.30, .60), (39.64, .60), (39.66, .58)], 64), ho(35, 41, RJ + .002, 40), ho(35, 37.06, .47), ho(xs, 41, .335, 40),
               g.box(37.34, 38.02, CK[0] - .064, CK[0] + .064, CK[1], CK[1] + .466))
    fg = A.add("DI_ClutchFlange", fl, at=(37.0, *CK), parent=sh, bevel=0)
    A.oil(fg, (36.72, CK[0], CK[1] + .795), (0, 0, 1), d=.07, depth=.40)         # 潤滑手冊 139
    ky = A.add("DI_ClutchKey", g.box(37.36, 38.00, CK[0] - .0625, CK[0] + .0625, CK[1] + .158, CK[1] + .46), at=(37.68, *CK), parent=fg, bevel=0)
    for x in (37.52, 37.84):
        A.cut(fg, g.hole((x, CK[0] + .30, CK[1] + .40), (x, CK[0] + .65, CK[1] + .40), .048, 20))
        A.route(A.pin("DI_ClutchKeyPin", 3 / 32, (x, CK[0] + .395, CK[1] + .40), (x, CK[0] + .395 - .6875, CK[1] + .40), through=(fg, ky), parent=fg, fit=.001), [(0, 1, 0)])
    sw = A.add("DI_ClutchSpringWasher", cy(xe + .002, xe + .127, .3125, 40, bore=.0865), at=(xe, *CK), parent=sh, bevel=0)
    A.screw("DI_ClutchSpringWasherScrew", .164, .50, (xe + .127, *CK), (-1, 0, 0), "fil", into=sh, parent=sh)
    A.spring("DI_ClutchFlangeSpring", fg, (xs, *CK), sw, (xe + .002, *CK), .576, .049, 8, {}, ends="closed")
    # 止動塊：7 嵌在墊圈凸緣上，8 嵌在凸緣左端的缺口裡；平常 8 的趾面貼著 7 的斜面
    S7, S8, back = (-.125, .125), (-.205, .035), 36.288
    p8 = [(t, _ramp(t) + .001) for t in S8] + [(t, back) for t in S8[::-1]]
    for a in (R7, R7 + 180):
        A.cut(wf, _block([(S7[0] - .001, w0 + .189), (S7[1] + .001, w0 + .189), (S7[1] + .001, 37), (S7[0] - .001, 37)], a, .819, 1.501))
        k7 = A.add("DI_StopBlockWasher", _block([(t, w0 + .19) for t in S7] + [(t, _ramp(t)) for t in S7[::-1]], a, .82, 1.50), at=_ck(w0 + .25, 1.1, a), parent=wf, bevel=0)
        p = _ck(36.106, 1.30, a)
        A.cut(k7, g.hole(p, p + (.3, 0, 0), .105, 24))
        A.screw("DI_StopBlockWasherScrew", .112, .375, p, (-1, 0, 0), "fil", through=[k7], into=wf, parent=wf, hd=.18, hh=.045)
        A.cut(fg, _block([(S8[0] - .001, 36.0), (S8[1] + .001, 36.0), (S8[1] + .001, back + .001), (S8[0] - .001, back + .001)], a, .40, 1.2))
        k8 = A.add("DI_StopBlockFlange", _block(p8, a, .50, 1.10), at=_ck(back, .8, a), parent=fg, bevel=0)
        u = _ck(0, 1, a + 90) - _ck(0, 0, 0)
        p = _ck(36.235, .645, a) - u * .085
        A.cut(k8, g.hole(p, p - (.3, 0, 0), .105, 24))
        A.screw("DI_StopBlockFlangeScrew", .138, .3125, p, X, "fil", through=[k8], into=fg, parent=fg, hd=.18, hh=.045)
    # 彈簧環 17 與兩支拉簧 16：讓斜面保持貼合；轉動環可以調力
    sc = A.add("DI_ClutchSpringCollar", cy(36.30, 36.52, 1.17, 72, ch=.015, bore=.797), at=(36.4, *CK), parent=fg, bevel=0)
    _pinch(A, "DI_ClutchSpringCollarScrew", sc, 36.41, .985, 125, .375, .19)
    for a in (R7 + 36, R7 + 216):
        q0, q1 = _ck(36.165, 1.0, a), _ck(36.165, 1.24, a + 59)
        js = A.screw("DI_ClutchSpringScrew", .164, .345, q0 + (-.03, 0, 0), X, "fil", into=sc, parent=sc, hd=.20, hh=.055)
        A.cut(js, g.cut(g.cyl(q0 - (.029, 0, 0), q0 + (.125, 0, 0), .2, 24), g.cyl(q0 - (.1, 0, 0), q0 + (.2, 0, 0), .045, 20)))       # 掛簧的頸
        hk = A.pin("DI_ClutchSpringHook", .09, q1 + (.095, 0, 0), q1 - (.335, 0, 0), through=[wf], parent=wf, fit=.001)
        A.after(_hooked(A, "DI_ClutchSpring", js, q0, .045, hk, q1, .045, .218, .032, 14, {}), js)
    # 凸面環 24
    pk, vy, bk, ro = COLLAR24
    cl = A.add("DI_ClutchCollar", _wavy(bk, [(21, pk), (49, pk), (63, vy), (97, vy)], g.outer(.797, 60), ro), at=(37.1, *CK), parent=fg, bevel=0)
    _pinch(A, "DI_ClutchCollarScrew", cl, 37.11, .965, 125, .375, .19)
    A.screw("DI_ClutchSetScrew", .25, .4375, _ck(37.11, ro - .002, 35), _ck(0, 0, 0) - _ck(0, 1, 35), "set", through=[cl], into=fg, parent=fg)
    # 滾花輪 13 用兩支止付螺絲鎖在凸緣 5 的柄端
    kx = X_KNOB
    n = 48
    kn = [(CK[0] + r * math.cos(t), CK[1] + r * math.sin(t)) for i in range(n) for t, r in ((2 * math.pi * i / n, 1.0), (2 * math.pi * (i + .5) / n, .955))]
    kb = A.add("DI_Knob", g.cut(g.union(_yz(kn, kx[0] + .12, kx[1] - .12), cy(*kx, .955, 64, ch=.04)), ho(38, 42, .601)), at=(dx(P.DIST_KNOB[0]), *CK), parent=fg, bevel=0, handle=1)
    for a in (0, 180):
        A.screw("DI_ClutchSetScrew", .25, .4375, _ck(39.33, .94, a), _ck(0, 0, 0) - _ck(0, 1, a), "set", through=[kb], into=fg, parent=fg)
    _clutch_lever(A.raw, cb)
    _belt(A.raw)


# 離合器桿（世界座標 Y, Z）：右側照、Fig. 6、Fig. 11 交會，±.15 B
CL_PIVOT = (7.32, 69.20)        # 長銷 G-1540
CL_TIP = 36.83                  # 尖頭螺絲 G-429 的 X：在彈簧環 17 與凸面環 24 之間
CL_HEAD = (33.0, 70.45)         # 直立臂圓頭的 (X, Z)：調整螺絲 B-236 頂在這裡


def _clutch_lever(W3, cb):
    """離合器桿 G-1538（C51-2 p.330–331）：U 形，由皮帶輪兩側的眼套在長銷上，配重橫桿繞過皮帶輪的後下方。

    槽道入口關著時，左邊直立臂的圓頭靠在入口框托架的調整螺絲 B-236 上；入口一打開，臂失去支撐，彈簧 G-58 與後下方的重量讓桿翻轉，
    前臂的尖頭螺絲往上插進凸面環 24 的左邊，轉過來的凸面被它推開，凸緣就離開皮帶輪（LMP p.266）。世界座標。
    """
    fr, br = "DI_EntranceFrame", "DI_BracketR"
    ex = lambda c, a, b: g.ex("x", g.hull_circles(c), a, b)
    xz = lambda c, a, b: g.ex("y", g.hull_circles(c), a, b)
    xm, yc, (hx, hz) = CL_TIP, CK[0] + S[1], CL_HEAD
    zt = CK[1] + S[2] - COLLAR24[3] - 1 / 32            # 尖端離凸面環外緣 1/32。G-429：3/8-16，螺紋長 1/2，尖端直徑 7/32、長 3/8（C51-2 p.331）
    zs = zt - .875                                      # 螺絲頭的座面
    (py, pz), xe, bar = CL_PIVOT, (34.235, 37.40), (8.45, 68.92, .18)           # 橫桿下緣 Z 68.74：右側照量得比先前高 .19
    bar2 = (7.925, *bar[1:])
    s = [ex([(py, pz, .27), bar], 34.05, 34.42), ex([(py, pz, .27), bar], 37.15, 37.66),
         ex([bar2, bar], 34.05, 37.60),
         ex([(py, pz, .27), (yc, zs + .21, .20)], xm - .15, xm + .17), ex([(py, pz, .27), bar2], xm - .15, xm + .17), g.cyl((xm, yc, zs), (xm, yc, zs + .42), .33, 32),
         xz([(xe[0], pz + .05, .18), (xe[0], 69.80, .18)], 7.25, 7.39), xz([(xe[0], 69.80, .18), (hx, hz, .24)], 7.25, 7.39)]
    lv = W3.add("DI_ClutchLever", g.union(*s), (xm, *CL_PIVOT), parent="DI_ClutchPin", bevel=0)
    W3.pin("DI_ClutchPin", .25, (33.02, *CL_PIVOT), (38.24, *CL_PIVOT), through=(lv, cb, br), parent=br)
    W3.screw("DI_ClutchPinScrew", .375, .4375, (LV_EYE[1] - .30, py + .1265 + .4375, pz), (0, -1, 0), "set", into=br, parent=br)      # G-111：3/8-16 × 7/16（C51-2 p.331）
    pt = W3.screw("DI_ClutchLeverPoint", .375, .875, (xm, yc, zs), (0, 0, 1), "fil", into=lv, parent=lv, hd=9 / 16, hh=3 / 16)
    W3.cut(lv, g.hole((xm, yc, zs - .5), (xm, yc, zs), .32, 32))
    W3.cut(pt, g.cut(g.cyl((xm, yc, zt - .375), (xm, yc, zt + .1), .30, 32), g.cyl((xm, yc, zt - .5), (xm, yc, zt + .2), 7 / 64, 28)))
    # 彈簧 G-58：一端在右螺桿座的盲孔裡，另一端頂著直立臂，把臂往後推
    x, z, y = LV_SPR
    W3.spring("DI_ClutchLeverSpring", br, (x, y + .001, z), lv, (x, 7.249, z), 11 / 32 - .024, .024, 6, {}, ends="closed")
    # 入口框右側的托架 G-1541，上面的調整螺絲 B-236 與螺帽 B-237 決定桿的平常位置
    a = X_SIDE[1][1]
    bk = W3.add("DI_ClutchLeverBracket", g.union(g.box(a + .002, a + .13, 7.88, 8.46, 69.28, 70.02), xz([(a + .092, 70.05, .09), (hx, hz, .25)], 7.88, 8.26)), (a, 8.17, 69.7), parent=fr, bevel=0)
    W3.screw("DI_ClutchLeverScrew", .25, 1.25, (hx, 7.392 + 1.25, hz), (0, -1, 0), "set", into=bk, parent=bk)
    DR.nut(W3, "DI_ClutchLeverNut", np.array((hx, 8.262, hz)), (0, 1, 0), 1 / 2, 1 / 4, .125, bk)      # C52 p.163 Table 27
    for y in (8.02, 8.32):
        W3.screw("DI_Screw", .138, .3125, (a + .13, y, 69.72), (-1, 0, 0), "round", through=[bk], into=fr, parent=bk, hd=.22)
    W3.pin("DI_ClutchLeverBracketDowel", .066, (a + .13, 8.17, 69.45), (a - .12, 8.17, 69.45), through=(bk, fr), parent=fr, fit=.001)      # D-396：.066 × 1/4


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
    皮帶輪仍帶著墊圈凸緣多轉 DOG_TURN，止動塊 7 滑過 8，擋螺絲頂到 8；凸緣掉回左邊、滾花輪靠到軸承端面，皮墊離開皮帶輪。
    """
    if name != "distributor_stop":
        raise KeyError(name)
    t = 356.0 / W_SCREW                                 # 上環的外緣正好轉到兩軸之間
    lag = 88.0
    hit = [("DI_AutomaticUpper", "DI_AutomaticLower"), ("DI_ClutchBankScrew", "DI_StopBlockFlange_001"), ("DI_Knob", "DI_ClutchBracket")]
    return {"state": {"drive": t},
            "over": {"DI_ScrewFrontLower": {"rx": -W_SCREW * t + lag}, "DI_GearLower": {"rx": -lag},
                     "DI_ClutchWasherFlange": {"x": WF_OUT, "rx": DOG_TURN}, "DI_ClutchFlange": {"x": .0005 - KNOB_GAP}},
            "contacts": hit,
            "clear": [("DI_ClutchWasher", "DI_ClutchPulley"), ("DI_StopBlockWasher_001", "DI_StopBlockFlange_001"), ("DI_StopBlockWasher_002", "DI_StopBlockFlange_002")],
            "normal": hit,
            "skip": ["DI_AutomaticSpring_001", "DI_AutomaticSpring_002", "DI_ClutchSpring_001", "DI_ClutchSpring_002", "DI_ClutchFlangeSpring", "DI_ClutchBalanceSpring"]}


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
