"""整機拆解：依真實可拆順序把全機拆到每件分開，再照原路裝回。結果存成 linotype/explode.json。

順序（spec 第五節）：外殼與固定件 → 字模庫 → 分類機構 → 組字機構 → 升降與傳送 → 鑄造機構 → 主凸輪軸 → 機架。
作法全部由零件的真實形狀算出來，沒有逐件指定方向：

1. 緊固件先看它咬住誰（側移 .12 吋以內碰到的零件），組別改成其中最先要拆的那一組：鎖兩組零件的螺絲先鬆。
2. 每一組反覆找「沿哪個方向能整塊拿下來的最多」，整塊再依相連關係切成組件，前面的先走；擋路的螺絲先抽。
   拿不下來的依序試：單件、兩段路徑、必須一起移動的最小集合；都不行就併入下一組並記在 late（要改設計或說明理由）。
3. 組件抽到定位後，再用 explode.Planner.peel 就地拆到每件分開。
4. 停放距離由最後一步往前推：先拆的停在後拆的行程之外。時刻由掃掠盒決定：行程有交集的依序做，沒有交集的同時做。
   裝回就是時間倒著走，走的是同一條路。

不互穿由 checks/bl_disassembly.py 對成品檔逐步掃描判定，不採信這裡的結果。
"""
import json
import math
import os
import re
import time
from collections import Counter

import numpy as np

from . import explode as X

FILE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "explode.json")
TITLES = ("外殼與固定件", "字模庫", "分類機構", "組字機構", "升降與傳送", "鑄造機構", "主凸輪軸", "機架")
RANK = {"11": 1, "02": 2, "09": 3, "01": 4, "03": 4, "04": 5, "08": 5, "05": 6, "06": 6, "07": 6, "10": 7}
FRAME = frozenset("""FR_Base FR_Column FR_ElevSupport FR_ElevBracketSupport FR_DistSupport FR_Arch
FR_ElevAdjustScrew FR_ElevSideScrew FR_ElevAdjustNut FR_ElevPin FR_ElevPinNut
FR_BoltLarge FR_BoltWasher FR_Dowel""".split())
SLEEVE = "FR_ShaftBearing"              # 軸承襯套：跟著它所在的支架
# 零件檔依「裝在哪個機構」分，拆機手冊有幾處不同，照手冊改組別（LMP＝Linotype Machine Principles pp.386–390 的步驟；WT＝Weights for Export 的 Model 31 拆機表）
MOVED = [(re.compile(f"(?:{p})$"), r) for p, r in (
    # 疊字器軟管的上節：型錄（C51-2 pp.360–375）整節列在「分類機構」；它一端套在雜字滑槽上、又穿在分類器皮帶裡側，要皮帶褪下才拿得出來
    (r"FR_PiTube(Upper|Entrance|Clip(Upper|Plate|Mid))", 3),
    # 第二升降臂的上導座：鎖在分類器梁左臂的背面（C51-2 pp.304–305 的梁組圖），梁往後拿走時一起離開
    (r"RE_SEUpperGuide(Screw|Washer|Dowel)?", 3),
    # 傳送滑座釋放線的襯套與調整螺絲：裝在組字升降架底部，拆升降架時一起帶走（Harding & Loomis 1958，拆升降架與調整釋放線兩節）
    (r"DL_ReleasingWire(Bushing|Screw)", 4),
    # 擒縱桿座（連操作桿、擒縱桿、梳板、蓋）與左右前導引托架：WT 的 31 型原廠拆機表第二部分 25–26、36–42 步，擒縱座與庫都走了以後、和鍵盤（30 步）同一批；LMP 12–18 步也是排在組字器入口之後
    (r"MG_(LeverSupport|SupportScrew|SupportPin|OperatingLever|OperatingRod|EscapementLever|EscapementRod|LeverBracket\w*|LeverCover\w*|CoverScrew|LeverComb|FrontGuideBracket[LR])", 4),
    # 鍵盤皮帶包住中間軸帶輪的那一段：EP31（OCR 505–512 行）穿中間軸時才把帶輪和皮帶一起套上，所以跟著中間軸拆
    (r"KB_DriveBelt_001", 7),
    # 刀擦片與刀擦桿在夾口架背面，夾口打開才拿得到（WT 原廠拆機表第三部分 12、13 步），跟著夾口架
    (r"TR_Wiper(Bar|Flag\w*)", 6),
    # 面板：左下角在夾口蓋與修刀座後面。WT 原廠拆機表第三部分是先打開夾口（12 步）再拿面板（31 步）；這裡夾口架整組拿走，面板接著往前拿。
    # 傳送連桿、移轉連桿的螺絲頭在面板背後，要等面板離開才退得出來
    (r"FR_FacePlate|DL_Link[A-Za-z]*|RE_TransferLink(Pin)?", 6),
    # 模盤護罩：WT 原廠拆機表第三部分先拿第一升降滑座（9 步），25 步才鬆三支螺絲拿護罩，31 步拿面板；吊住右端的那支螺絲鎖在傳送通道後板上，跟著通道先鬆
    (r"FR_(MoldDiskShield|ShieldScrew)", 6),
    (r"FR_ShieldSupportScrew", 5),
    # 收鉛條盤、推鉛條桿、刀擦滑桿：LMP 40–41 步，拆完才輪得到 42 步的第一升降滑座
    (r"TR_(Galley\w*|Wiper\w*|Adjuster\w*|Slug|SlugFin|Slug(Lever|Arm|Crank|Cam|Link|Spring|Screw|OneWay)\w*)", 5),
    # 行安全桿橫在傳送通道前面的螺絲前方，先拿（WT 同表 20 步）
    (r"JU_AuxRod\w*", 5),
    # 主凸輪的兩支軸承架、右軸承蓋、拉桿：C52 pp.142–143 列在「驅動機構／Cams」；LMP 55（拉桿）、59（蓋）、61（凸輪整組）、65（右架）、70（左架），都在 72（立柱）之前
    (r"FR_(CamBracket(L|R|Cap)|CapTieRod|TieRodScrew)", 7),
    # 主凸輪的從動臂（spec 第二節第 10 項與凸輪同一組）：齊行桿、夾口閉合桿與彈簧，LMP 61 吊起凸輪、64 才拆這兩支
    (r"JU_((ViseClosing|Justification)(Lever|Roll|RollPin|Spring)|LeverShaft|Spring(Rod|RodNut|WasherUpper|WasherLower))", 7),
    # 凸輪 10、11 的從動臂：傳送、移轉、間隔楔三支長桿連同各自的軸與軸承油蓋（WT 整機拆解表 77、85、86 步，在鍋與刀座之後）；傳送氣缸在凸輪與右架之後（WT 三人拆機表 65 步）
    (r"DL_(CamRoll\w*|Lever(Shaft|Plate)?|OilCover|Air\w*)|RE_(Transfer(Shaft|Lever|OilCover|Cam\w*)|OilCover|Spaceband(Lever(Shaft)?|ShaftCollar|Pawl\w*)|Buffer)", 7),
    # 凸輪 1 的從動臂與同軸的推出桿：WT 原廠拆機表第三部分 51 步抽第二升降軸、52 步抽這根軸並取下兩支桿、53 步才拆凸輪軸拉桿；輔助桿在 35 步，緊接著 36 步拆凸輪 1
    (r"DL_FE(Lever(Shaft)?|Aux\w*|CamRoll\w*)|TR_Ejector(Lever(Spacer)?|Pawl\w*|Shoe(Screw)?)", 7),
    # 立柱裡面的三組回位彈簧、鉤與臂：WT 整機拆解表 82、85、86 步，是立柱吊離前最後才拿的；鍋平衡彈簧的座留在底座上（同表 69 步只拿彈簧和蓋）。
    # 泵彈簧與調整鉤桿也留在立柱裡，但彈簧桿 B-905 裝在泵托架的下軸上，跟著鑄造機構先拿（WT 原廠拆機表第三部分 48、53 步，在 60 步吊起凸輪之前）
    (r"DL_Spring(Arm\w*|Hook\w*)?|RE_(Transfer(Hook|Spring\w*)|ShortArm\w*|Turnbuckle\w*)|CA_PumpSpring(Hook)?|CA_PotSpringBase", 8),
)]
# 旋在機件上的油杯、油管，與夾在分類器驅動輪上的疊字器驅動輪：屬於它所在的機件，最晚可以跟那一組一起拆，不算延後
FITTED = re.compile(r"FR_(GreaseCup(Pulley)?|OilCup|OilTube(Bent)?|PiDrivePulley)$")
BASE = "FR_Base"
PULL = re.compile(r"pull\d{3}$")        # 軟管沿中線抽出的形狀鍵（asm.draw）
MATRIX = "MG_Matrix"
THREAD = ("screw", "bolt")              # 有螺紋的：一定要先鬆開
LAT = .12                             # 緊固件側移多少以內碰到的算咬住
SLOPE = math.radians(38.5)              # 字模庫斜面（params.MAG_SLOPE）
DIRS = [("前", (0, -1, 0)), ("上", (0, 0, 1)), ("右", (1, 0, 0)), ("左", (-1, 0, 0)), ("後", (0, 1, 0)),
        ("斜面往前", (0, -math.cos(SLOPE), -math.sin(SLOPE))), ("斜面法向", (0, -math.sin(SLOPE), math.cos(SLOPE))),
        ("斜面往後", (0, math.cos(SLOPE), math.sin(SLOPE))), ("下", (0, 0, -1))]
DIRS = [(k, X.unit(d)) for k, d in DIRS]
# 各組優先的抽出方向（research/notes/01_overall_erection.md D4：手冊與拆機程序寫明或由圖看出的）
PREF = {1: ("前", "右", "左"), 2: ("斜面往前", "上"), 3: ("後", "上"), 4: ("前", "右"), 5: ("上", "左", "右"), 6: ("前", "右"), 7: ("上", "右"), 8: ("上",)}
# 有記載拆法的大件：依序試，連同掛在它上面的零件一起走（同一份 D1、D4；機架的先後照 WT p.34–41）
SEEDS = {3: [("DI_Beam", "後")], 4: [("KB_Body", "前")], 5: [("DL_FESlide", "上")], 6: [("CA_MoldSlide", "前"), ("FR_FacePlate", "前")],
         7: [("FR_CapTieRod", "後"), ("FR_CamBracketCap", "上"), ("FR_CamBracketL", "左"), ("DR_CamShaft", "上"), ("DR_InterShaft", "右"),
             ("DR_DriveShaft", "右"), ("FR_CamBracketR", "上")],
         8: [("FR_Arch", "上"), ("FR_DistSupport", "上"), ("FR_ElevSupport", "上"), ("FR_Column", "上")]}
FLOOR = -1.3 - .6                      # 停放位置不可低於地面（params.FLOOR_Z，腳底約高 .6 吋）


CENTER = np.array((9.0, 0.0, 40.0))     # 全機中心：停放位置愈靠近愈好
_0 = np.zeros(3)


def pack(l, h, cell=5.0):
    """把很多小盒子依位置併成較大的盒子（只會變大，不會漏掉），最上層排位置時用。"""
    if len(l) < 40:
        return l, h
    k = np.floor((l + h) / 2 / cell).astype(int)
    _, i = np.unique(k, axis=0, return_inverse=True)
    i = i.ravel()
    lo, hi = np.full((i.max() + 1, 3), np.inf), np.full((i.max() + 1, 3), -np.inf)
    np.minimum.at(lo, i, l)
    np.maximum.at(hi, i, h)
    return lo, hi


def group_rank(it):
    """零件所屬的拆解組別 1–8。"""
    part = re.sub(r"_\d{3}$", "", it.parent) if it.part == SLEEVE and it.parent else it.part
    return 8 if part in FRAME else next((r for p, r in MOVED if p.match(part) or p.match(it.name)), RANK[it.group[:2]])        # 分成兩段的皮帶以物件名指定


class Step(X.Op):
    """最上層的一步：多記組別。"""
    __slots__ = ("rank", "ride", "pull")

    def __init__(self, names, path, rank, why=""):
        super().__init__(names, path, rank, why)
        self.rank, self.ride = rank, []         # ride：先鬆開、跟著這一塊走的緊固件 [(名稱, 到定位後的路徑)]
        self.pull = None                        # 軟管（asm.draw）：先沿自己的中線抽出來，再照 path 移開


class Hose:
    """沿自己的中線抽出的軟管（asm.draw）：抽的過程會碰到誰、抽出來以後的形狀，以及排位置用的小盒子。"""
    CUT = 40                    # 沿長度切成幾段算包圍盒

    def __init__(self, g, n):
        from . import collide
        it, st = g.M.items[n], {}
        R, t = g.M.fk(st, [n])[n]
        W = collide.World(g.M, {n})
        keys = [it.keys[k] for k in sorted(it.keys) if PULL.match(k)]
        self.v = [W.small(n, st) @ R.T + t] + [W.solid(n).shrink(np.asarray(k, float), collide.EPS) @ R.T + t for k in keys]
        self.f = W.solid(n).f
        a, b = self.cut(self.v[0]), self.cut(self.v[-1])
        self.home, self.tail = a, b
        self.track = np.concatenate([a[0], b[0]]), np.concatenate([a[1], b[1]])         # 每個形狀都在同一條中線上，頭尾兩個合起來就是全部經過的地方
        self.name = n + "（抽出後）"
        g.v[self.name] = g.w[self.name] = self.v[-1]
        g.f[self.name], g.R[self.name], g.like[self.name] = self.f, g.R[n], n
        g.no[self.name] = len(g.names)
        g.names.append(self.name)
        g.lo, g.hi = np.vstack([g.lo, self.v[-1].min(0)]), np.vstack([g.hi, self.v[-1].max(0)])
        self._bar = None

    def cut(self, v):
        q = np.array_split(v, self.CUT)
        return np.array([p.min(0) for p in q]), np.array([p.max(0) for p in q])

    def bar(self, g, names):
        """抽的過程中碰得到的零件：逐個形狀、每兩個之間再加一個中點，和別人的表面求交。"""
        if self._bar is None:
            from .collide import _tree
            lo, hi = self.track
            near = [m for m in names if m != self.name and ((lo - .1 < g.hi[g.no[m]]) & (hi + .1 > g.lo[g.no[m]])).all(1).any()]
            self._bar = set()
            for a, b in zip(self.v, self.v[1:]):
                for v in (a, (a + b) / 2, b):
                    tr = _tree(v, self.f)
                    self._bar |= {m for m in near if m not in self._bar and g.tree(m, True).overlap(tr)}
        return self._bar


class Whole:
    def __init__(self, M, log=print, skip=(), last=8):
        """skip：試算用，這幾組當作已經拿走（不規劃它們的步驟，字模也不排）；last：只試到這一組。正式計畫不可使用。"""
        self.M, self.log, self.t0, self.skip, self.last = M, log, time.time(), set(skip), last
        self.names = [n for n, it in M.items.items() if not it.empty and it.part and it.part != MATRIX and not M.hidden(n, {}) and not it.props.get("schematic")]
        self.mats = [n for n, it in M.items.items() if it.part == MATRIX and not M.hidden(n, {})] if not skip else []
        self.part = {n: M.items[n].part for n in self.names}
        self.g = X.Geo(M, self.names, strict=True)
        self.P = X.Planner(self.g, lambda s: self.say("   " + s))
        self.hose = {n: Hose(self.g, n) for n in self.names if any(PULL.match(k) for k in M.items[n].keys)}
        self.fast = {n for n in self.names if X.FAST.search(self.part[n]) or M.items[n].props.get("kind") in THREAD}
        self.vol = {n: self.g.size(n) for n in self.names}
        self.known, self.free_of, self.pair = {}, set(), {}
        self.late, self.top, self.shift = [], [], {}
        self.stop, self.told, self.done = [], set(), set()
        self.say(f"{len(self.names)} 件、字模 {len(self.mats)} 個")

    def say(self, s):
        self.log(f"[whole {time.time() - self.t0:5.0f} s] {s}")

    # ── 緊固件與組別 ───────────────────────────────────────
    def engage(self):
        g, M = self.g, self.M
        self.eng = {}
        for i, n in enumerate(sorted(self.fast)):
            if i % 500 == 0:
                self.say(f"咬合關係 {i}／{len(self.fast)}")
            it = M.items[n]
            ax = it.props.get("axis")
            ax = g.R[n] @ it.R.T @ np.array(list(ax), float) if ax is not None else X.unit(g.hi[g.no[n]] - g.lo[g.no[n]])
            B = X.frame(ax)
            self.eng[n] = set().union(*[g.blockers({n}, d, self.names, limit=LAT, first=False) for d in (B[:, 0], -B[:, 0], B[:, 1], -B[:, 1])])
        self.say(f"緊固件 {len(self.fast)} 件；沒有咬到任何件的 {sum(not v for v in self.eng.values())}")

    def mother(self, n):
        """緊固件所在的母件（略過空物件）；沒有就是自己。"""
        p = self.M.items[n].parent
        while p and p not in self.vol:
            p = self.M.items[p].parent
        return p or n

    def ranks(self):
        r = {n: group_rank(self.M.items[n]) for n in self.names}
        home = dict(r)
        up = {}                                 # 掛在自己身上的零件（例如旋在惰輪螺柱端面的油杯）先走就好，不影響自己的組別
        for n in self.names:
            p = self.M.items[n].parent
            while p:
                up.setdefault(n, set()).add(p)
                p = self.M.items[p].parent
        # 螺柱固定在母件上，別的零件是套在它上面再鎖螺帽：拿掉螺帽，零件就抽得走，不必因為先拆的零件碰到它而提早；
        # 照自己機構的組別拆，母件更早離開就跟著母件
        stud = {n for n in self.fast if re.search(r"Stud(_\d+)?$", self.part[n]) and self.M.items[n].parent}
        for _ in range(8):
            new = {n: min(home[n], r[self.mother(n)]) if n in stud else min((r[m] for m in self.eng[n] if n not in up.get(m, ())), default=r[n]) for n in self.fast}
            if all(r[n] == v for n, v in new.items()):
                break
            r.update(new)
        self.rank, self.home = r, home
        mv =Counter((self.part[n], home[n], r[n]) for n in self.fast if r[n] != home[n])
        self.say("換組的緊固件：" + "、".join(f"{p} {a}→{b}×{c}" for (p, a, b), c in sorted(mv.items())))

    # ── 整塊能不能走 ───────────────────────────────────────
    def outside(self, n, d, O):
        k = n, X.key(d)
        if self.known.get(k) in O:
            return True
        if k in self.free_of:
            return False
        h = self.g.blockers({n}, d, O)
        if h:
            self.known[k] = next(iter(h))
            return True
        self.free_of.add(k)
        return False

    def mate(self, n, B, d):
        """n 沿 d 會不會被 B 裡的零件擋住。"""
        g, k = self.g, X.key(d)
        if self.known.get((n, k)) in B:
            return True
        lo, hi = g.box(d)
        i, I = g.no[n], np.array([g.no[m] for m in B], int)
        q = I[(lo[I, 0] < hi[i, 0]) & (hi[I, 0] > lo[i, 0]) & (lo[I, 1] < hi[i, 1]) & (hi[I, 1] > lo[i, 1]) & (hi[I, 2] > lo[i, 2])]
        for j in q.tolist():
            m = g.names[j]
            r = self.pair.get((n, m, k))
            if r is None:
                r = self.pair[n, m, k] = bool(g.blockers({n}, d, [m]))
            if r:
                self.known[n, k] = m
                return True
        return False

    def most(self, S, O, d):
        """S 裡面沿 d 能一起走、不碰到留下來的零件的最大子集合。"""
        bad = {n for n in S if self.outside(n, d, O)}
        good, new = S - bad, bad
        while new and good:
            new = {n for n in good if self.mate(n, new, d)}
            good = good - new
        return good

    def links(self):
        L = {}
        pairs = [(n, self.mother(n)) for n in self.names] + [(n, m) for n, v in self.eng.items() for m in v]
        pairs += [(c[0], c[1]) for c in self.M.contacts] + [(j["a"], j["b"]) for j in self.M.joints]
        pairs += [(n, BASE) for n in self.hose]          # 軟管穿在底座裡，兩頭的機件拿走以後就靠在底座上，不是懸空
        for a, b in pairs:
            if a in self.part and b in self.part:
                L.setdefault(a, set()).add(b)
                L.setdefault(b, set()).add(a)
        self.link = L

    def comps(self, U):
        left, out = set(U), []
        while left:
            todo, C = [left.pop()], set()
            while todo:
                n = todo.pop()
                C.add(n)
                new = self.link.get(n, set()) & left
                left -= new
                todo += new
            out.append(C)
        return sorted(out, key=lambda q: -sum(self.vol[n] for n in q))

    def brief(self, S, k=6):
        c = Counter(self.part[n] for n in S)
        big = sorted(c, key=lambda p: -max(self.vol[n] for n in S if self.part[n] == p))
        return "、".join(p + (f"×{c[p]}" if c[p] > 1 else "") for p in big[:k]) + (f" 等 {len(c)} 種" if len(c) > k else "")

    # ── 逐組剝除 ───────────────────────────────────────────
    def strip(self):
        carry = set()
        for r in range(1, 9):
            S = {n for n in self.names if self.rank[n] == r} | carry
            O = {n for n in self.names if self.rank[n] > r} - S
            if r == 8:
                S -= {BASE}
                O = {BASE}
            carry = set()
            if r in self.skip:
                self.say(f"第 {r} 組 {TITLES[r - 1]}：{len(S)} 件，試算時略過")
                continue
            self.free_of, n0 = set(), len(self.top)
            self.say(f"第 {r} 組 {TITLES[r - 1]}：{len(S)} 件，之後還有 {len(O)} 件")
            while S:
                S, H = S - set(self.hose), S & set(self.hose)               # 軟管只能用抽的，別的拆法把它當成擋路的
                got = self.drawn(H, S | O, r) or S and (self.units(S, O | H, r) or self.seed(S, O | H, r) or self.chunk(S, O | H, r) or self.single(S, O | H, r) or self.rescue(S, O | H, r))
                S |= H
                if not got:
                    late = {n for n in S if not (FITTED.match(self.part[n]) and self.host(n) > r)}
                    self.late += [(n, r) for n in sorted(late)]
                    if late:
                        self.say(f"  併入下一組 {len(late)} 件：{self.brief(late, 40)}")
                        self.core(S, O)
                    if S - late:
                        self.say(f"  隨所在的機件拆 {len(S - late)} 件：{self.brief(S - late, 20)}")
                    carry = S
                    break
                S -= got
            self.say(f"  {len(self.top) - n0} 步")
            if r == self.last < 8:
                return
        if carry:
            raise RuntimeError(f"最後一組還有 {len(carry)} 件拆不下來：{self.brief(carry, 40)}")

    def drawn(self, H, rest, r):
        """軟管：抽的過程不碰到還在的零件，抽出來以後又有方向可以離開，才拿。"""
        for n in sorted(H):
            h, left = self.hose[n], rest | H - {n}
            wall = h.bar(self.g, self.names) & left
            if wall or self.early([n], left):
                if (n, r) not in self.told:
                    self.told.add((n, r))
                    self.say(f"        {n} 還不能抽：會碰到 {self.brief(wall, 12) or '宣告要先拆的零件'}")
                continue
            for k, d in sorted(DIRS[:-1], key=lambda q: PREF[r].index(q[0]) if q[0] in PREF[r] else 99):
                if not self.g.blockers({h.name}, d, left):
                    self.top.append(Step([n], [(d, None)], r, "沿中線抽出"))
                    self.top[-1].pull = h
                    self.say(f"  {len(self.top):4d}. 沿中線抽出 {n}，再往{k}移開")
                    return {n}
        return set()

    def host(self, n):
        """n 所在機件的組別：往上找到第一個實體、而且不是附件的零件（油杯鎖在油管上，油管再鎖在機件上）。"""
        p = self.M.items[n].parent
        while p and (self.M.items[p].empty or (FITTED.match(self.part[p]) and self.M.items[p].parent)):
            p = self.M.items[p].parent
        return group_rank(self.M.items[p]) if p else 8

    def core(self, S, O):
        """診斷：拿不下來的 S 裡，先剝掉單獨走得了的，剩下互相卡住的核心逐件列出「擋最少的方向」與擋住它的零件（＊＝後面組別）。"""
        S, wall = set(S), {}
        while S:
            gone = set()
            for n in sorted(S):
                q = self.M.items[n].props.get("route")
                ds = ([X.unit(np.array(list(q), float)[:3])] if q is not None else []) + list(self.P.dirs([n]))[:6]
                ds = ds[:1] if self.M.items[n].props.get("kind") in THREAD else ds + [np.array(d, float) for _, d in DIRS]
                best = None
                for d in ds:
                    b = self.g.blockers({n}, d, (S | O) - {n}, first=False)
                    if best is None or len(b) < len(best[1]):
                        best = d, b
                    if not b:
                        gone.add(n)
                        break
                wall[n] = best
            S -= gone
            if not gone:
                break
        seen = Counter()
        self.say(f"  互相卡住的核心 {len(S)} 件（＊＝後面組別的零件）：")
        for n in sorted(S, key=lambda n: (len(wall[n][1]), n)):
            seen[self.part[n]] += 1
            if seen[self.part[n]] <= 3:
                d, b = wall[n]
                self.say("    {} 沿 ({:+.2f},{:+.2f},{:+.2f}) ← ".format(n, *d) + "、".join(m + ("" if m in S else "＊") for m in sorted(b)[:8]) + ("…" if len(b) > 8 else ""))

    def chunk(self, S, O, r):
        """整塊拿下：依手冊記載的抽出方向優先，切成相連的組件，前面的先走。回傳拿走的零件。"""
        ties = {n for n in S if n in self.fast and self.eng[n] & O}
        free = S - ties
        tab = [(sum(self.vol[n] for n in U), k, d, U) for k, d in DIRS if k != "下" for U in [self.most(free, O, d)] if U] if free else []
        most = max((q[0] for q in tab), default=0)
        # 手冊寫明的方向只要能帶走六成以上的體積就用它；否則取帶走最多的方向
        tab.sort(key=lambda q: (PREF[r].index(q[1]) if q[1] in PREF[r] and q[0] >= .6 * most else 99, -q[0]))
        for _, k, d, U in tab:
            got = self.take(S, O, r, ties, free, k, d, U)
            if got:
                return got
        return set()

    def seed(self, S, O, r):
        """有記載拆法的大件，現在拿得下來就先拿。"""
        plan = SEEDS.get(r, ())
        ties = {n for n in S if n in self.fast and self.eng[n] & O}
        big = {n for n in S if self.part[n] in {p for p, _ in plan}}
        kids = {}
        for n in S - big:
            kids.setdefault(self.mother(n), []).append(n)
        for part, k in plan:
            for s in sorted(n for n in big if self.part[n] == part):
                C, todo = {s}, [s]
                while todo:
                    new = [n for n in kids.get(todo.pop(), ()) if n not in C]
                    C.update(new)
                    todo += new
                C |= {n for n in S & self.fast if self.eng[n] and self.eng[n] <= C}
                C -= {n for n in C & self.fast if self.eng[n] - C}
                lock = {n for n in S & self.fast if self.eng[n] & C} - C
                d = dict(DIRS)[k]
                bad = {n for n in C if self.g.blockers({n}, d, (S | O) - C - lock)}
                good = C - bad
                while bad and good:
                    bad = {n for n in good if self.mate(n, bad, d)}
                    good -= bad
                got = self.take(S, O, r, ties, S - ties, k, d, good) if s in good else None
                if got:
                    return got
        return set()

    def reach(self, rest):
        """rest 之中由底座經連接關係（父子、咬合、接觸、鉸接）走得到的零件；走不到的就是懸空的。"""
        todo, seen = [BASE], {BASE}
        while todo:
            for m in self.link.get(todo.pop(), ()):
                if m in rest and m not in seen:
                    seen.add(m)
                    todo.append(m)
        return seen

    def loose_ends(self, rest, gone):
        """拿走 gone 以後會懸空的零件（原本就沒有連到底座的不算），依相連關係分塊。"""
        return self.comps(self.reach(rest) - gone - self.reach(rest - gone))

    def clear(self, C, rest):
        """整塊 C 能直接離開的方向；沒有就回傳 None。"""
        for k, d in DIRS[:-1]:
            if not self.g.blockers(C, d, rest):
                return d
        return None

    def early(self, F, rest):
        """現在拿 F 會不會違反宣告的先後（asm.after）。跟著母件一起離開的不算：它還鎖在母件上，沒有單獨拆。"""
        F = set(F)
        return any(self.mother(n) not in F - {n} and self.P.wait([n], rest - F) for n in F)

    def take(self, S, O, r, ties, free, k, d, U):
        out, left = set(), self.comps(U)
        while left:
            pick = None
            for q in left:
                oth = set().union(*[z for z in left if z is not q])
                if not oth or not any(self.mate(n, oth, d) for n in q):
                    pick = q
                    break
            if pick is None:
                pick = set().union(*left)
                left = [pick]
            T = {t for t in (ties | free) - U - out if t in self.fast and self.eng[t] & pick} | {t for t in ties - out if self.eng[t] & pick}
            got = self.go(pick, T, [d], (S | O) - out, O, r, k)
            if not got:
                break                   # 這塊的螺絲抽不出來，或拿走它會讓別的零件懸空：後面的塊會被它擋到，重新找
            out |= got
            left.remove(pick)
        return out

    def go(self, pick, T, legs, rest, O, r, k):
        """記下「先拿下懸空的小件 → 鬆開 T → pick 沿 legs 移開」；任何一項做不到就什麼都不記，回傳空集合。"""
        legs = [np.asarray(q, float) for q in legs]
        # 定位銷留在原處，這一塊順著銷滑開；螺絲有螺紋，一定要先鬆開
        T = {t for t in T if self.M.items[t].props.get("kind") in THREAD or not self.P.legs(pick, legs, {t}) or self.eng[t] <= pick}
        if self.early(pick, rest) or any(self.early([t], rest) for t in T):
            return set()
        path = self.P.legs(pick, legs, rest - T)
        way = None
        if path:
            todo = self.P.families([n for n in self.names if n in T])
            for q in (todo, todo[::-1]):        # 先鬆開的會停在半路上：換個先後再試一次
                way = self.unlock(q, T, pick, legs, rest)
                if way is not None:
                    break
        if way is None:
            if path and (k, self.stop[0]) not in self.told:
                self.told.add((k, self.stop[0]))
                self.say(f"        {k} {len(pick)} 件（{self.brief(pick, 3)}）走不了：{'、'.join(self.stop[:6])} 鬆不開")
            return set()
        first = []                      # 只靠這一塊支撐的小件：先拿下來，不能留在半空中
        for C in self.loose_ends(rest, pick | T):
            e = None if C & O else self.clear(C, rest - set().union(*[q for q, _ in first]) if first else rest)
            if e is None:
                if (k, "懸空", min(C)) not in self.told:
                    self.told.add((k, "懸空", min(C)))
                    self.say(f"        {k} {len(pick)} 件（{self.brief(pick, 3)}）先不拿：會讓 {self.brief(C, 4)} 懸空")
                return set()
            first.append((C, e))
        out = pick | T
        for C, e in first:
            self.top.append(Step(sorted(C), [(e, None)], r, "先拿下"))
            out = out | C
        for f, p, o, e in way:
            self.top.append(Step(f, p, r, "鬆開"))
            if o is not None:
                self.shift.update({n: o for n in f})
        ride = [(f, e) for f, _, o, e in self.apart([q for q in way if q[2] is not None], pick)]
        self.top.append(Step(sorted(pick) + [n for f, _ in ride for n in f], path, r, k))
        self.top[-1].ride = ride
        self.say(f"  {len(self.top):4d}. {k}：{len(pick)} 件＋螺絲 {len(T)}（隨行 {sum(len(f) for f, _ in ride)}）"
                 f"{'，先拿下 ' + self.brief(set().union(*[C for C, _ in first])) if first else ''}：{self.brief(pick)}")
        return out

    def units(self, S, O, r):
        """各模組宣告的組合件（asm.unit）：依宣告的先後，現在整組拿得下來就拿。"""
        rest = S | O
        for name, U, legs in self.P.units:
            C = U & S
            if name in self.done or not C - self.fast or any(self.rank[n] > r for n in (U & rest) - self.fast):
                continue
            C = C | {n for n in S & self.fast if self.eng[n] and self.eng[n] <= C}
            C = C - {n for n in C & self.fast if self.eng[n] & (rest - C)}
            got = self.go(C, {n for n in S & self.fast if self.eng[n] & C} - C, legs, rest, O, r, name)
            if got:
                self.done.add(name)
                return got
        return set()

    def parked(self, F, path, off, ride):
        """F 由位移 off 出發沿 path 走，會不會碰到停在半路上的隨行件 ride。"""
        for d, L in path:
            if any(self.g.blockers(set(F), d, set(g), off=off - o, limit=math.inf if L is None else L) for g, _, o, _ in ride):
                return True
            off = off + X.unit(d) * (0 if L is None else L)
        return False

    def apart(self, ride, pick):
        """隨行件到定位以後的拉遠次序：每一支離開時，不可以碰到還停在旁邊的其他隨行件；原來的方向不行就換方向。全都不行回傳 None。"""
        out, left = [], list(ride)
        while left:
            for q in left:
                f, p, o, e = q
                oth = [z for z in left if z is not q]
                w = X.unit(p[-1][0])
                ways = [e] + [[(np.array(a, float), None)] for a in X.AXES if abs(w @ a) < .5 and a[2] > -.5]
                e = next((z for z in ways if not self.parked(f, z, o, oth) and (z is e or not self.g.blockers(set(f), z[0][0], pick, off=o))), None)
                if e is not None:
                    out.append((f, p, o, e))
                    left = oth
                    break
            else:
                self.stop = [n for f, *_ in left for n in f]
                return None
        return out

    def unlock(self, todo, T, pick, legs, rest):
        """鎖住這一塊的緊固件 T（分成 todo 幾族）怎麼鬆開：[(名稱, 路徑, 隨行時的位移或 None, 隨行後拉遠的路徑)]，依先後排列；有任何一支出不來就回傳 None。"""
        way, ride = [], []
        while todo:
            hold = []
            for f in todo:
                q = self.release(f, pick, T, legs, rest)
                if q and not self.parked(f, q[1], np.zeros(3), ride):
                    way.append(q)
                    if q[2] is not None:
                        ride.append(q)
                    rest = rest - set(f)            # 鬆開的已經不在原位：墊圈等螺栓先走
                else:
                    hold += [[n] for n in f] if len(f) > 1 else [f]
            if hold == todo:
                self.stop = [n for f in hold for n in f]
                return None
            todo = hold
        return None if self.apart(ride, pick) is None else way

    def along(self, F, legs, stay, off):
        """F 由位移 off 出發跟著 legs 走，會不會碰到 stay。"""
        for i, q in enumerate(legs):
            if self.g.blockers(F, q, stay, off=off, limit=float(np.linalg.norm(q)) if i + 1 < len(legs) else math.inf):
                return True
            off = off + q
        return False

    def release(self, f, pick, T, legs, rest):
        """先退出自己的全長（淨空不夠時退到脫開留下來的零件為止），再跟著這一塊走，到定位後才拉遠；
        跟著走會撞到的就單獨移開（一直抽出，或退出後橫移）。"""
        g, F, stay = self.g, set(f), rest - pick - T
        hint = self.P.route(f, rest)                # 零件自己宣告了多段路徑（例如立柱裡面的螺栓）
        if hint:
            return f, hint, None, None
        I, alone = [g.no[n] for n in f], None
        for w in self.P.dirs(f):
            lo, hi = g.box(w, I)
            full = round(float((hi[I, 2] - lo[I, 2]).max()) + .20, 3)
            side = [np.array(a, float) for a in X.AXES if abs(w @ a) < .5 and a[2] > -.5]
            for how in (lambda: full, lambda: self.grip(f, w, stay, full), lambda: self.far(f, w, stay, rest, full)):
                L = how()
                if L is None or g.blockers(F, w, rest, limit=L):
                    continue
                o = w * L
                if not self.along(F, legs, stay, o):
                    e = next((e for e in [w] + side if not g.blockers(F, e, pick, off=o)), None)
                    if e is not None:
                        return f, [(w, L)], o, [(e, None)]
                    for m in np.arange(.5, full + .5, .5):              # 還卡在這一塊的孔裡：到定位後再抽一段，然後橫移
                        if g.blockers(F, w, pick, off=o, limit=m):
                            break
                        e = next((e for e in side if not g.blockers(F, e, pick, off=o + w * m)), None)
                        if e is not None:
                            return f, [(w, L)], o, [(w, float(m)), (e, None)]
                for e in [w] + side if alone is None else ():
                    if not g.blockers(F, e, rest, off=o):
                        alone = f, [(w, None)] if e is w else [(w, L), (e, None)], None, None
                        break
        return alone

    def grip(self, f, w, stay, full):
        """沿 w 退多少才不再咬住留下來的零件；咬得比自己的全長還深就回傳 None。"""
        B, hold = X.frame(w), set().union(*[self.eng[n] for n in f]) & stay
        for L in np.arange(.125, full, .125):
            if not any(self.g.blockers(set(f), s * B[:, k], hold, limit=LAT, off=w * L) for k in (0, 1) for s in (1, -1)):
                return round(float(L) + .06, 3)
        return None

    def far(self, f, w, stay, rest, full):
        """退不出全長時，沿 w 最多能退多少（例如拉桿後面有軸座：退到底，前端才離開旁邊的柱腳）；比剛好脫開還短就回傳 None。"""
        need = self.grip(f, w, stay, full)
        if need is None:
            return None
        ok = [L for L in np.arange(need + .25, full, .25) if not self.g.blockers(set(f), w, rest, limit=float(L))]
        return round(float(max(ok)), 3) if ok else None

    def single(self, S, O, r):
        ok, rest = [], S | O
        for f in self.P.families([n for n in self.names if n in S]):
            w = None if self.early(f, rest) else self.P.free(f, rest)
            if w is not None:
                ok.append((f, w))
        ok = [q for q in ok if not self.loose_ends(rest, set(q[0]))] or ok      # 先挑拿走以後不會讓別的零件懸空的
        out = set()
        for f, w in [q for q in ok if q[0][0] in self.fast] or ok:
            self.top.append(Step(f, [(w, None)], r, "單件"))
            out |= set(f)
        return out

    def rescue(self, S, O, r):
        rest, one = S | O, [[n] for n in self.names if n in S and not self.early([n], S | O)]
        got = self.P.two(self.P.families([q[0] for q in one]), rest, one=True) or self.P.two(one, rest, one=True)
        if not got:
            q = self.P.group(one, rest, O)
            got = [(q[0], [(q[1], None)])] if q else []
        out = set()
        for f, path in got[:1]:         # 一次一步：下一步的路徑要用剩下的零件重算
            self.top.append(Step(f, path, r, "兩段" if len(path) > 1 else "一起移動"))
            self.say(f"  {len(self.top):4d}. {'兩段路徑' if len(path) > 1 else '必須一起移動'}：{self.brief(f)}")
            out |= set(f)
        return out

    # ── 組件內部 ───────────────────────────────────────────
    def split(self):
        for op in self.top:
            ride = {n for f, _ in op.ride for n in f}
            own = [n for n in op.names if n not in ride]
            if len(own) > 1 and op.why != "鬆開":
                op.sub, _ = self.P.peel(own)
            op.sub = [X.Op(f, path, 0, "拉遠") for f, path in op.ride] + op.sub
        for S, _, base in self.P.stuck:
            self.late += [(n, 0) for n in S]
            self.say(f"組件內拆不開（底座 {'、'.join(sorted(base))}）：{self.brief(S, 30)}")
        self.say(f"組件內部拆完：{sum(1 for op in self.top for _ in X.flat(op.sub))} 步")

    def matrices(self, plate="MG_PlateUpper"):
        """字模跟著字模庫走；上板拿開以後，沿板面法向整批提起，再一排一排沿斜面拉開（相鄰的槽錯開）。

        同一排的字模當成一個盒子，名稱以 @ 開頭，只用來排位置；寫檔時換回每個字模的名稱。"""
        g, M = self.g, self.M
        if not self.mats:
            return
        pose = M.fk({}, self.mats)
        V = {n: M.items[n].final.v @ pose[n][0].T + pose[n][1] for n in self.mats}
        s = X.unit(dict(DIRS)["斜面往後"])
        by = {}
        for n in self.mats:
            by.setdefault(int(M.items[n].props["channel"]), []).append(n)
        rows = {}
        for c, q in sorted(by.items()):
            for k, n in enumerate(sorted(q, key=lambda n: float(V[n].mean(0) @ s))):
                rows.setdefault((k, c % 2), []).append(n)
        self.rows = {f"@{k:02d}{'ab'[o]}": q for (k, o), q in sorted(rows.items())}
        for a, q in self.rows.items():
            v = np.concatenate([V[n] for n in q])
            g.no[a] = len(g.names)
            g.names.append(a)
            g.lo, g.hi = np.vstack([g.lo, v.min(0)]), np.vstack([g.hi, v.max(0)])
        last = max(k for k, _ in rows)
        up, sub = X.unit(dict(DIRS)["斜面法向"]), []
        for k in range(last, 0, -1):
            sub.append(X.Op([a for a in self.rows if int(a[1:3]) == k], [(s, None)], 0, "字模排"))
        sub += [X.Op([a], [(up, None)], 1, "相鄰槽錯開") for a in self.rows if a.endswith("b")]
        rise = X.Op(list(self.rows), [(up, None)], 0, "字模提起")
        rise.sub = sub

        def put(ops):
            for i, o in enumerate(ops):
                if any(M.items[n].part == plate for n in o.names if n[0] != "@") and not o.sub:
                    ops.insert(i + 1, rise)
                    return True
                if o.sub and put(o.sub):
                    o.names += [a for a in self.rows if a not in o.names]
                    return True
            return False
        if not put(self.top):
            raise RuntimeError(f"找不到單獨拿起 {plate} 的那一步，字模沒有地方放")
        self.say(f"字模 {len(self.mats)} 個分成 {len(self.rows)} 排")

    # ── 停放與時刻 ─────────────────────────────────────────
    def boxes(self, op):
        """op 起步時各件的包圍盒。先鬆開、隨行的緊固件從鬆開後的位置算起。"""
        g = self.g
        if getattr(op, "pull", None):
            return op.pull.home
        I = [g.no[n] for n in op.names]
        lo, hi = g.lo[I], g.hi[I]
        if op.why != "鬆開":
            s = np.array([self.shift.get(n, _0) for n in op.names])
            lo, hi = lo + s, hi + s
        return lo, hi

    def settle(self, ops, base, gap=X.GAP, top=False):
        """由最後一步往前決定每一步的距離。回傳 (低, 高)：這一組全部行程掃過的盒子（相對於這一組的起點）。"""
        q = X.Op(base, [], 0)
        a, b = self.boxes(q)
        LO, HI, home = [a], [b], [(a, b)]
        for op in reversed(ops):
            a, b = self.boxes(op)
            if op.sub:
                inner = {n for o in op.sub for n in o.names}
                l, h = self.settle(op.sub, [n for n in op.names if n not in inner], gap)
            else:
                l, h = op.pull.tail if getattr(op, "pull", None) else (a, b)
            if top:
                l, h = pack(l, h)
            if op.path[-1][1] is None:
                L, H = np.concatenate(LO), np.concatenate(HI)
                pre = sum((X.unit(d) * L for d, L in op.path[:-1]), np.zeros(3))
                op.L = self.P._first(self.P._ban(l + pre - gap, h + pre + gap, X.unit(op.path[-1][0]), L, H), gap)
                if top and len(op.path) == 1:
                    self.turn(op, l, h, L, H, *(np.concatenate(q) for q in zip(*home)), gap)
            for u, v in self.sweep(op, _0):
                if top:
                    u, v = pack(u, v)
                LO.append(u)
                HI.append(v)
            o = op.offset()
            LO.append(l + o)
            HI.append(h + o)
            home.append((a, b))
        return np.concatenate(LO), np.concatenate(HI)

    def turn(self, op, l, h, L, H, hl, hh, gap):
        """抽出以後可以轉彎：沿真實方向離開還沒拆的部分，再橫移或上移到最近的空位，不必一直往外排。"""
        d, c = X.unit(op.path[0][0]), (l.min(0) + h.max(0)) / 2
        cost = lambda p, s: float(np.linalg.norm(c + p - CENTER)) + .12 * s + 40 * max(0.0, FLOOR - float(l[:, 2].min() + p[2]))
        best = cost(d * op.L, op.L), op.path, op.L
        # 離開還沒拆的部分所需的距離：全部盒子沿 d 不再與任何一個原位的盒子重疊
        out = max((float(q[:, 1].max()) for q in self.P._ban(l - gap, h + gap, d, hl, hh)), default=0.0)
        for more in (0, 6, 15, 30, 50, 80, 120, 170):
            p = d * (out + more)
            for e in np.array([(1, 0, 0), (-1, 0, 0), (0, 0, 1), (0, 1, 0), (0, -1, 0)], float):
                if abs(e @ d) > .9:
                    continue
                s = self.P._first(self.P._ban(l + p - gap, h + p + gap, e, L, H), 0.0)
                wall = min((float(q[:, 0].min()) for q in self.P._ban(l + p - gap, h + p + gap, e, hl, hh)), default=math.inf)
                if s and s < wall:
                    v = cost(p + e * s, out + more + s)
                    if v < best[0]:
                        best = v, [(d, round(out + more, 3)), (e, None)], s
        _, op.path, op.L = best

    def sweep(self, op, off):
        """op 由位移 off 出發，各段掃過的盒子。"""
        (a, b), p = self.boxes(op), off
        if getattr(op, "pull", None):
            yield op.pull.track[0] + p, op.pull.track[1] + p
            a, b = op.pull.tail
        for d, L in op.path:
            q = p + X.unit(d) * (op.L if L is None else L)
            yield np.minimum(a + p, a + q), np.maximum(b + p, b + q)
            p = q

    def schedule(self):
        """每一步的起訖（秒）。行程與先前某一步的行程有交集，就等那一步做完；組別之間，最上層的步驟依序。"""
        flat = []

        def walk(op, off, rank, lead):
            flat.append((op, off, rank, lead))
            for o in op.sub:
                walk(o, off + op.offset(), rank, False)
        for op in self.top:
            walk(op, np.zeros(3), op.rank, True)
        LO, HI, END = np.empty((0, 3)), np.empty((0, 3)), np.empty(0)
        gate, done = {}, 0.0
        self.moves = []
        for op, off, rank, lead in flat:
            boxes = list(self.sweep(op, off))
            start = 0.0
            for lo, hi in boxes:
                m = lo.min(0), hi.max(0)
                near = np.all((LO < m[1]) & (HI > m[0]), axis=1) if len(LO) else np.zeros(0, bool)
                if near.any():
                    l, h, e = LO[near], HI[near], END[near]
                    for a, b in zip(lo, hi):
                        q = np.all((l < b) & (h > a), axis=1)
                        if q.any():
                            start = max(start, float(e[q].max()))
            if lead:
                start = max(start, max((t for r, t in gate.items() if r < rank), default=0.0))
            dist = sum(op.L if L is None else L for _, L in op.path)
            end = start + (.45 + .09 * math.sqrt(dist) if lead else .30 + .05 * math.sqrt(dist))
            pull = bool(getattr(op, "pull", None))
            if pull:
                end = start + (end - start) / (1 - PULL_PART)
            if lead:
                gate[rank] = max(gate.get(rank, 0.0), end)
            for lo, hi in boxes:
                LO, HI, END = np.vstack([LO, lo]), np.vstack([HI, hi]), np.concatenate([END, np.full(len(lo), end)])
            self.moves.append(dict(names=op.names, t=(start, end), rank=rank, lead=lead, why=op.why, pull=pull,
                                   legs=[(X.unit(d) * (op.L if L is None else L)).round(4).tolist() for d, L in op.path]))
            done = max(done, end)
        self.T = done
        self.say(f"{len(self.moves)} 步，依序與同時安排後共 {done:.1f} 秒；各組最上層結束：" + "、".join(f"{TITLES[r - 1]} {t:.0f}" for r, t in sorted(gate.items())))

    def run(self):
        self.engage()
        self.ranks()
        self.links()
        self.strip()
        if self.last < 8:
            return None
        self.split()
        self.matrices()
        self.settle(self.top, [BASE], top=True)
        self.schedule()
        self.snaps()
        return self.plan()

    def snaps(self):
        """彈性夾什麼時候要撐開：和它夾住的零件第一次分開的那一步（不論是誰走），彈回的形狀會被擋住才算。記在那一步的 open。"""
        clips = [n for n in self.names if "open" in self.M.items[n].keys]
        for m in self.moves:
            m["open"] = []
        for n in clips:
            mates = ({q for q in self.names if not self.g.fine(n, q)} | self.link.get(n, set()) | self.g.hug(n)) - {n}
            C =X.Geo(self.M, [n, *sorted(mates)], strict=True, closed=True)
            for q in mates:
                m = next((m for m in self.moves if (n in m["names"]) != (q in m["names"])), None)
                if m is None:
                    continue
                s, off = 1 if n in m["names"] else -1, np.zeros(3)
                for d in m["legs"]:
                    d = np.array(d, float) * s
                    if C.blockers({n}, d, {q}, off=off, limit=float(np.linalg.norm(d))):
                        m["open"] = sorted({*m["open"], n})
                        break
                    off = off + d
        self.say("彈性夾撐開的步驟：" + ("、".join(f"{c}←{self.brief(set(m['names']), 2)}" for m in self.moves for c in m["open"]) or "無"))

    def plan(self):
        full = lambda q: [m for n in q for m in (self.rows[n] if n[0] == "@" else (n,))]
        left = {n for m in self.moves for n in full(m["names"])}
        miss = sorted(set(self.names + self.mats) - left - {BASE})
        size = max((abs(c) for m in self.moves for q in m["legs"] for c in q), default=0)
        self.say(f"會移動的 {len(left)} 件，沒有移動的 {len(miss)} 件：{'、'.join(miss[:20])}；最長一段 {size:.0f} 吋；併到別組 {len(self.late)} 件")
        return {"_note": "由 tools/plan_whole.py 產生，不要手改。t 為秒，legs 為世界座標位移（吋）", "seconds": round(self.T, 3), "late": self.late, "still": miss,
                "moves": [{"names": full(m["names"]), "t": [round(c, 4) for c in m["t"]], "rank": m["rank"], "lead": m["lead"], "why": m["why"], "legs": m["legs"], "open": m["open"], **({"pull": True} if m["pull"] else {})}
                          for m in self.moves]}


# ── 套用到場景 ───────────────────────────────────────────────────
TICK = 5                                # disasm 取到小數第幾位：節點間距要大於 Blender 合併關鍵點的門檻（scene.XK）
SNAP_PART = .25                         # 彈性夾：自己那一步的前面這一段時間用來撐開，撐開後才移動
PULL_PART = .72                         # 軟管：自己那一步的前面這一段時間沿中線抽出，抽出來以後才移開


def tracks(plan):
    """{物件: [(起, 訖, 位移向量), …]}，時間換成 disasm 的 0–1。多段的一步依長度分配時間。

    有彈性夾要撐開的那一步晚一點起步，前段留給撐開。"""
    out, T = {}, plan["seconds"]
    for m in plan["moves"]:
        L = [float(np.linalg.norm(q)) for q in m["legs"]]
        t0, t1 = m["t"][0] / T, m["t"][1] / T
        a = round(t0 + (t1 - t0) * (PULL_PART if m.get("pull") else SNAP_PART if m["open"] else 0), TICK)
        for k, (q, s) in enumerate(zip(m["legs"], L)):
            b = round(t1, TICK) if k == len(L) - 1 else round(a + (t1 - a) * s / sum(L[k:]), TICK)
            for n in m["names"]:
                out.setdefault(n, []).append((a, b, np.array(q, float)))
            a = b
    return out


def opening(plan, clips):
    """{彈性夾: Curve}：形狀鍵 open 隨 disasm 的變化——夾住的零件要分開以前撐開、停好以後彈回。"""
    from .asm import Curve
    T, out = plan["seconds"], {}
    for n in clips:
        span = []                               # [開始撐開, 撐到底, 開始彈回, 彈回]；前後兩次相接就一直撐著
        for t0, t1 in sorted((m["t"][0] / T, m["t"][1] / T) for m in plan["moves"] if n in m["open"]):
            a, b, c = round(t0, TICK), round(t0 + (t1 - t0) * SNAP_PART, TICK), round(t1, TICK)
            d = min(1.0, round(c + (b - a), TICK))
            if span and a <= span[-1][3]:
                span[-1][2:] = max(c, span[-1][2]), max(d, span[-1][3])
            else:
                span.append([a, b, c, d])
        if not span:
            continue
        x, y = [0.0], [0]
        for a, b, c, d in span:
            if a <= x[-1]:
                x, y = x[:-1], y[:-1]
            x, y = x + [a, b, c], y + [0, 1, 1]
            if d > c:                           # 最後一步沒有時間彈回，就維持撐開
                x, y = x + [d], y + [0]
        if x[-1] < 1:
            x, y = x + [1.0], y + [0]
        z = np.zeros(len(x))
        out[n] = Curve(x, y, z, z)
    return out


def drawing(plan, count):
    """{軟管: {形狀鍵: Curve}}：抽出過程的形狀依序接手，相鄰兩個的權重相加是 1（線性內插）；頭尾緩起緩停。count：{軟管: 形狀數}。"""
    from .asm import Curve
    T, out = plan["seconds"], {}
    for m in plan["moves"]:
        for n in m["names"] if m.get("pull") else ():
            N, t0, t1 = count[n], m["t"][0] / T, m["t"][1] / T
            y = np.arange(N + 1) / N
            x = np.round(t0 + (t1 - t0) * PULL_PART * (.5 - np.sin(np.arcsin(1 - 2 * y) / 3)), 7)       # 緩動曲線 3u²−2u³ 的反函數
            s = np.append(1 / np.diff(x), 0.0)
            out[n] = {}
            for k in range(1, N + 1):
                up, dn = s[k - 1], s[k]
                last = k == N
                q = [(0.0, 0, 0, 0)] if x[k - 1] > 0 else []
                q += [(x[k - 1], 0, 0, up), (x[k], 1, up, 0 if last else -dn)]
                q += [(1.0, 1, 0, 0)] if last else [(x[k + 1], 0, -dn, 0), (1.0, 0, 0, 0)]
                out[n][f"pull{k:03d}"] = Curve(*zip(*q))
    return out


def apply(A, plan):
    """把計畫寫進組立：A.dis＝拆解位移曲線，彈性夾的 open 與軟管的 pull 形狀鍵由 disasm 驅動。回傳計畫與模型對不上的名稱。"""
    from .asm import Curve
    A.link()
    have = {n for n, it in A.items.items() if not it.empty}
    want = {n for m in plan["moves"] for n in m["names"]}
    plan = dict(plan, moves=[dict(m, names=q) for m in plan["moves"] if (q := [n for n in m["names"] if n in have])])
    clips = {n for n in want & have if "open" in A.items[n].keys}
    for n, c in opening(plan, clips).items():
        A.items[n].drv["key:open"] = ("disasm", c)
    for n, q in drawing(plan, {n: sum(bool(PULL.match(k)) for k in A.items[n].keys) for n in want & have}).items():
        A.items[n].drv.update({"key:" + k: ("disasm", c) for k, c in q.items()})
    for n in have:                      # 示意的熔鉛不是零件：真機拆鍋前先舀乾，所以一開始拆就隱藏，裝回後再出現
        if A.items[n].props.get("schematic") and "hide" not in A.items[n].drv:
            A.items[n].drv["hide"] = ("disasm", Curve([0, .0005, 1], [0, 1, 1], [0, 0, 0], [0, 0, 0]))
    A.dis = curves(A, plan)
    return sorted(want - have), sorted(n for n in have - want if n != BASE and A.items[n].part)


def offset(track, s):
    """disasm＝s 時的世界位移：每一步內以 3u²−2u³ 緩起緩停。"""
    p = np.zeros(3)
    for a, b, q in track:
        u = min(1.0, max(0.0, (s - a) / (b - a)))
        p = p + q * u * u * (3 - 2 * u)
    return p


def speed(track, s):
    """offset 對 s 的微分；每一步的兩端都是零，所以左右斜率相同。"""
    p = np.zeros(3)
    for a, b, q in track:
        if a < s < b:
            u = (s - a) / (b - a)
            p = p + q * 6 * u * (1 - u) / (b - a)
    return p


def curves(A, plan):
    """{物件: [dx, dy, dz 的 Curve 或 None]}（父座標，吋）。子件會跟著父零件走，所以每件只寫「比父零件多走的部分」。"""
    from .asm import Curve
    tr = tracks(plan)
    pose = A.fk({"cam": 0.0, "kbd": 0.0, "dist": 0.0, "drive": 0.0})
    none = []

    def own(n):
        """n 的世界位移；座標架與沒有列入計畫的（隱藏的）跟著父零件。"""
        while n and n not in tr:
            n = A.items[n].parent
        return tr.get(n, none) if n else none
    out = {}
    for n, it in A.items.items():
        if n not in tr:
            continue
        up = own(it.parent)
        mine = tr[n]
        same = [q for q in mine if any(q[0] == u[0] and q[1] == u[1] and np.array_equal(q[2], u[2]) for u in up)]
        if len(same) == len(mine) == len(up):
            continue
        R = pose[it.parent][0].T if it.parent else np.eye(3)
        xs = sorted({c for a, b, _ in mine + up for c in (a, b)} | {0.0, 1.0})
        Y = np.array([R @ (offset(mine, x) - offset(up, x)) for x in xs])
        # 父子的節點取齊以後，每一段內都是三次式之差，仍是三次式：給對兩端的斜率就完全相等
        S = np.array([R @ (speed(mine, x) - speed(up, x)) for x in xs])
        out[n] = [None if np.abs(Y[:, k]).max() < 1e-9 else Curve(xs, Y[:, k], S[:, k], S[:, k]) for k in range(3)]
    return out


def load(path=FILE):
    with open(path, encoding="utf-8") as f:
        return json.load(f)


def title(rank):
    return re.sub("機構$", "", TITLES[rank - 1])
