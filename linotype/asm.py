"""組裝登錄：零件物件、父子關係、孔加工、主控變數驅動、輸出到 Blender。

原則
- 物件名稱與數量一律來自 parts.csv；清單外的零件會直接報錯。
- 幾何在正常位置以世界座標（吋）建立，寫入 Blender 時換成以真實軸心為原點的局部座標（mm）。
- 動作只用「主控變數 → 局部位移／轉角」的查表曲線（三次 Hermite），物件本身沒有時間關鍵影格。
- fk() 用同一組曲線在 numpy 重算姿態，設計階段的干涉檢查與 Blender 結果一致。
"""
import csv
import hashlib
import math
import os
from collections import OrderedDict

import numpy as np

from . import geom as g
from . import params as P

MM = P.MM
GROUPS = ["01_Keyboard", "02_Magazine", "03_Assembling", "04_Delivery", "05_Justification",
          "06_Casting", "07_EjectionTrim", "08_Recovery", "09_Distributor", "10_Drive",
          "11_FrameCovers"]
MAT = {"鋼": "Steel", "鑄鐵": "CastIronPaint", "黃銅": "Brass", "皮革": "Leather", "鉛合金": "TypeMetal",
       "橡膠": "Rubber", "纖維": "Fibre", "塑料": "Plastic", "毛氈": "Felt"}
MASTERS = ("cam", "kbd", "dist", "drive")
MOVE = ("x", "y", "z", "rx", "ry", "rz")


def read_bom():
    """零件清單直接由 bom/*.csv 合併（和 parts.csv 相同內容），某一列寫壞時只略過那一列。"""
    from tools import bom
    rows, errors = bom.load()
    for e in errors:
        print("[bom]", e)
    return OrderedDict((r["物件名稱"], r) for r in rows)


class Curve:
    """單變數查表：節點 x、左右斜率，節點間三次 Hermite；兩端以端點斜率外插或保持。

    extend="cycle"：節點範圍是一個週期，往兩邊重複，每一週期加上頭尾的差（萬向接頭一類轉一圈才重複的動作）。
    """

    def __init__(self, x, y, sl, sr, extend=False):
        self.x, self.y, self.sl, self.sr = (np.asarray(a, float) for a in (x, y, sl, sr))
        self.extend = extend

    @staticmethod
    def sample(fn, xs, eps=1e-4, extend=False, gap=2e-6):
        """gap：節點的最小間距。Blender 會把太近的關鍵點併掉（見 scene.XK），所以在這裡先去掉後面那一個；頭尾保留。"""
        xs = np.unique(np.round(np.asarray(xs, float), 9))
        keep = [xs[0]]
        for x in xs[1:-1]:
            if x - keep[-1] >= gap and xs[-1] - x >= gap:
                keep.append(x)
        xs = np.array(keep + [xs[-1]]) if len(xs) > 1 else xs
        y = np.array([fn(x) for x in xs])
        sl = np.zeros_like(y)
        sr = np.zeros_like(y)
        for i, x in enumerate(xs):
            if i:
                sl[i] = (y[i] - fn(x - eps)) / eps
            if i < len(xs) - 1:
                sr[i] = (fn(x + eps) - y[i]) / eps
        sl[0], sr[-1] = sr[0], sl[-1]
        return Curve(xs, y, sl, sr, extend).simplify()

    def simplify(self, tol=1e-9):
        """去掉平段與等斜率段中多餘的節點。"""
        n = len(self.x)
        if n < 3:
            return self
        keep = [0]
        for i in range(1, n - 1):
            a, b = keep[-1], i + 1
            h = self.x[b] - self.x[a]
            s = (self.y[b] - self.y[a]) / h
            flat = (abs(self.sr[a] - s) < tol and abs(self.sl[b] - s) < tol and abs(self.sl[i] - s) < tol
                    and abs(self.sr[i] - s) < tol
                    and abs(self.y[a] + s * (self.x[i] - self.x[a]) - self.y[i]) < tol)
            if not flat:
                keep.append(i)
        keep.append(n - 1)
        k = np.array(keep)
        self.x, self.y, self.sl, self.sr = self.x[k], self.y[k], self.sl[k], self.sr[k]
        return self

    def __call__(self, t):
        x, y = self.x, self.y
        if self.extend == "cycle" and not x[0] <= t <= x[-1]:
            k = np.floor((t - x[0]) / (x[-1] - x[0]))
            return self(t - k * (x[-1] - x[0])) + float(k * (y[-1] - y[0]))
        if t <= x[0]:
            return float(y[0] + (self.sr[0] * (t - x[0]) if self.extend else 0))
        if t >= x[-1]:
            return float(y[-1] + (self.sl[-1] * (t - x[-1]) if self.extend else 0))
        i = int(np.searchsorted(x, t, "right") - 1)
        h = x[i + 1] - x[i]
        u = (t - x[i]) / h
        a, b = y[i], y[i + 1]
        m0, m1 = self.sr[i] * h, self.sl[i + 1] * h
        return float((2 * u ** 3 - 3 * u ** 2 + 1) * a + (u ** 3 - 2 * u ** 2 + u) * m0
                     + (-2 * u ** 3 + 3 * u ** 2) * b + (u ** 3 - u ** 2) * m1)

    @property
    def const(self):
        return bool(np.ptp(self.y) < 1e-12 and not self.extend)


class Item:
    __slots__ = ("name", "part", "mesh", "R", "t", "want", "parent", "mats", "group", "cuts", "bevel",
                 "props", "drv", "keys", "final", "empty", "smooth", "cast", "fuses", "minus", "pivots", "flex", "crisp")

    def __init__(self, name, part, mesh, R, t, want, mats, group, bevel):
        self.name, self.part, self.mesh, self.want, self.parent = name, part, mesh, want, None
        self.R, self.t = np.asarray(R, float), np.asarray(t, float)
        self.mats, self.group, self.bevel = mats, group, bevel
        self.cuts, self.props, self.drv, self.keys = [], {}, {}, {}
        self.final, self.empty, self.smooth = None, mesh is None, 35.0
        self.cast, self.fuses, self.minus, self.pivots, self.crisp = None, [], [], {}, []
        self.flex = None        # 拆裝時的彈性張開形狀：世界座標頂點 → 世界座標頂點


class Asm:
    def __init__(self):
        self.bom = read_bom()
        self.items = OrderedDict()
        self.count = {}
        self.by_part = {}       # 零件名稱 → 物件名稱清單
        self.contacts = []      # (part_a, part_b, reason, depth_mm)
        self.joints = []        # 銷接點：兩件在任何姿態都要重合
        self.turns = []         # 轉動件的真實軸線
        self.frees = []         # 自由件：沒有固定轉軸（字模、間隔楔、鉛條）
        self.gears = []         # 嚙合的齒輪對
        self.cams = []          # 主凸輪與滾子
        self.springs = []       # 彈簧兩端的接點
        self.oils = []          # 油孔
        self.aims = []          # 對準另一個零件上的點的連桿與彈簧
        self.units = []         # 拆解時整組拿下來的組合件
        self.later = OrderedDict()      # 目標還沒建立的加工（模組順序無關）
        self.orphans = []       # 找不到父零件的物件（該模組還沒做）
        self.cases = {}         # 驗收用的情境（cases.collect()）：安全停機、逐鍵動作
        self.dirty = True

    # ── 建立物件 ──────────────────────────────────────────
    def add(self, part, mesh, at=(0, 0, 0), R=None, parent="", mat=None, bevel=None, local=False,
            idx=None, cast=None, minus=(), **props):
        """登錄一個零件。mesh 為世界座標（local=True 時已是局部座標）。

        cast＝鑄件：mesh 可為多個彼此重疊的實體（清單），finalize() 先聯集、扣掉 minus，再長出鑄造圓角，
        最後才切 cut() 登錄的加工面。cast 可為 True 或 dict(fillet=凹角半徑, round_=凸角半徑, voxel=解析度)。
        """
        if isinstance(mesh, (list, tuple)):
            mesh, more = mesh[0], list(mesh[1:])
        else:
            more = []
        row = self.bom.get(part)
        if row is None:
            raise KeyError(f"parts.csv 沒有 {part}")
        n = int(row["數量"])
        k = self.count.get(part, 0) + 1
        self.count[part] = k
        name = part if n == 1 else f"{part}_{(idx if idx is not None else k):03d}"
        if name in self.items:
            raise KeyError("重複物件 " + name)
        if parent == "":
            parent = row["父零件"] or None
        elif isinstance(parent, Item):
            parent = parent.name
        if parent is not None:
            self._known(parent)
        self.dirty = True
        R = np.eye(3) if R is None else np.asarray(R, float)
        at = np.asarray(at, float)
        if not local:
            mesh = g.Mesh((mesh.v - at) @ R, mesh.f, mesh.m)
        mats = mat if isinstance(mat, (list, tuple)) else [mat or MAT[row["材質"]]]
        if bevel is None:
            bevel = 0.03 if mats[0] == "CastIronPaint" else 0.012
        it = Item(name, part, mesh, R, at, parent, list(mats),
                  GROUPS[int(row["編號"][:2]) - 1], bevel)
        it.props.update(props)
        if cast:
            it.cast = dict(fillet=0.35, round_=0.10, voxel=0.10, adaptivity=0.03)
            it.cast.update(cast if isinstance(cast, dict) else {})
            it.smooth = 55.0            # 鑄造圓角的相鄰小面可差到 40° 以上，不可當成銳邊；加工面切出來的邊接近直角，仍是銳邊
        if (more or minus) and local:
            raise ValueError(f"{name}: local=True 時不能同時給多個實體或 minus")
        it.fuses, it.minus = more, list(minus)
        self.items[name] = it
        self.by_part.setdefault(part, []).append(name)
        return it

    def _known(self, name):
        """名稱必須是已建立的物件，或 parts.csv 內的零件（含 _001 編號）。打錯字會在這裡報錯。"""
        if name in self.items or name in self.bom or name.rsplit("_", 1)[0] in self.bom:
            return
        raise KeyError(f"parts.csv 與已建立的物件中都沒有 {name}")

    def find(self, ref, child=""):
        """物件名稱、零件名稱或 Item → Item；還沒建立時回傳 None。

        同名零件有多件時，若 child 帶有編號 _NNN，取相同編號的那一件（鍵 1 配鍵桿 1）。
        """
        if isinstance(ref, Item):
            return ref
        if ref in self.items:
            return self.items[ref]
        self._known(ref)
        cand = self.by_part.get(ref)
        if not cand:
            return None
        if len(cand) == 1:
            return self.items[cand[0]]
        tail = child.rsplit("_", 1)[-1]
        if tail.isdigit() and f"{ref}_{tail}" in self.items:
            return self.items[f"{ref}_{tail}"]
        raise KeyError(f"{child or '?'} 指定的 {ref} 有 {len(cand)} 件，請寫明編號")

    def link(self):
        """解析父子關係、補做延後的加工、依父先子後重排，並算出對準型連桿與彈簧的曲線。

        找不到的父零件（該模組還沒做）視為固定在世界座標，記在 self.orphans。可重複呼叫。
        """
        while self.dirty:
            self._resolve()
            for ref in list(self.later):
                it = self.items.get(ref) or (self.find(ref) if ref in self.by_part else None)
                if it is not None:
                    for kind, solids in self.later.pop(ref):
                        dict(cut=it.cuts, fuse=it.fuses, crisp=it.crisp)[kind].extend(solids)
            pend = {a["item"]: a for a in self.aims if not a.get("done") and self.find(a["b"], a["item"]) is not None}
            for n, a in pend.items():
                chain = self._up(n)[1:] + self._up(self.find(a["b"], n).name)
                if not any(q in pend and q != n for q in chain):
                    self._solve_aim(a)
                    self.dirty = True
                    break
            else:
                if pend:
                    raise ValueError("對準關係互相依賴：" + "、".join(pend))

    def _up(self, name):
        out = []
        while name:
            out.append(name)
            name = self.items[name].parent
        return out

    def _resolve(self):
        self.dirty = False
        parts = self.by_part
        self.orphans = []
        for it in self.items.values():
            if it.want is None:
                it.parent = None
                continue
            if it.want in self.items:
                it.parent = it.want
            elif it.want in parts:
                it.parent = self.find(it.want, it.name).name
            else:
                it.parent = None
                self.orphans.append((it.name, it.want))
        order, mark = [], {}

        def visit(n):
            if mark.get(n) == 2:
                return
            if mark.get(n) == 1:
                raise ValueError("父子關係成環：" + n)
            mark[n] = 1
            p = self.items[n].parent
            if p:
                visit(p)
            mark[n] = 2
            order.append(n)
        for n in list(self.items):
            visit(n)
        self.items = OrderedDict((n, self.items[n]) for n in order)

    def _work(self, item, kind, solids):
        """加工先登記，link() 時才套用：目標是否已建立都可以，模組失敗時也能整批退回。"""
        name = item.name if isinstance(item, Item) else item
        self._known(name)
        self.later.setdefault(name, []).append((kind, list(solids)))
        self.dirty = True

    LISTS = ("contacts", "joints", "turns", "frees", "gears", "cams", "springs", "oils", "aims", "units")

    KEEP = ("cuts", "fuses", "minus", "crisp", "props", "drv", "keys", "pivots", "want", "flex")

    def snapshot(self):
        """目前內容的副本，包含既有零件上已套用的加工與驅動（失敗的模組可能已經改過別人的零件）。"""
        def copy(v):
            return v.copy() if isinstance(v, (list, dict)) else v
        return (OrderedDict(self.items), dict(self.count), {k: list(v) for k, v in self.by_part.items()},
                OrderedDict((k, list(v)) for k, v in self.later.items()),
                {n: [dict(q) if isinstance(q, dict) else q for q in getattr(self, n)] for n in self.LISTS},
                {n: [copy(getattr(i, k)) for k in self.KEEP] for n, i in self.items.items()})

    def restore(self, s):
        """退回 snapshot() 時的狀態（某個模組建立失敗時用）。"""
        self.items, self.count, self.by_part, self.later = s[0], s[1], s[2], s[3]
        for n, v in s[4].items():
            setattr(self, n, v)
        for n, vs in s[5].items():
            for k, v in zip(self.KEEP, vs):
                setattr(self.items[n], k, v)
        self.dirty = True

    def meta(self):
        """驗收程式要用的機構宣告（寫進 .blend 的文字區塊 asm_meta.json）。"""
        def plain(v):
            if isinstance(v, np.ndarray):
                return v.tolist()
            if isinstance(v, dict):
                return {k: plain(x) for k, x in v.items() if k != "done"}
            if isinstance(v, (list, tuple)):
                return [plain(x) for x in v]
            return v.item() if isinstance(v, np.generic) else v
        out = {n: plain(getattr(self, n)) for n in self.LISTS if n != "aims"}
        out["parents"] = {n: it.parent for n, it in self.items.items()}
        out["aimed"] = sorted({a["item"] for a in self.aims})
        # 宣告裡的座標都是「正常位置」；主控全為 0 時不在正常位置的物件，把正常位置的姿態（R 九個數、t 三個數）一併寫出
        z = self.fk({})
        out["home"] = {n: [*it.R.ravel().tolist(), *it.t.tolist()] for n, it in self.items.items()
                       if max(np.abs(z[n][0] - it.R).max(), np.abs(z[n][1] - it.t).max()) > 1e-9}
        out.update(plain(self.cases))
        return out

    def fuse(self, item, *solids, crisp=False):
        """在鑄件上加長凸台、肋或耳座（世界座標、正常位置）；與本體一起長出鑄造圓角。目標可以是別的模組的零件。

        crisp：圓角長完才接上，邊保持清楚。高出鑄面不到 .1 吋的號牌座、銘牌座與加工過的方座用；一般凸台不要用。
        """
        self._work(item, "crisp" if crisp else "fuse", solids)

    def pad(self, item, p, n, r, depth, over=0.06, clear=0.0, sides=None):
        """在鑄件上做一個加工過的平座：p 為完成面中心、n 為朝外法向。

        r 為半徑，或 (寬, 高) 矩形；sides 為矩形寬方向的世界參考向量。depth 為凸台往鑄件內伸的長度。
        clear 為完成面外側額外清空的高度（0＝只切掉預留量）。
        """
        n = np.asarray(n, float) / np.linalg.norm(n)
        p = np.asarray(p, float)
        B = g.basis(n) if sides is None else None
        if B is None:
            x = np.asarray(sides, float) - n * float(np.dot(sides, n))
            x /= np.linalg.norm(x)
            B = np.stack([x, np.cross(n, x), n], 1)
        if np.ndim(r):
            w, h = r
            o = g.rrect(-w / 2, -h / 2, w / 2, h / 2, min(w, h) * .12)
            c = g.rect(-w / 2 - .14, -h / 2 - .14, w / 2 + .14, h / 2 + .14)
        else:
            o, c = g.circle(0, 0, r), g.circle(0, 0, r + .14)
        self.fuse(item, g.extrude(o, -depth, over).xf(B, p))
        self.cut(item, g.extrude(c, 0, over + .12 + clear).xf(B, p))

    def empty(self, name, at=(0, 0, 0), R=None, parent=None, group=None):
        """不可見的座標架（軌跡、複合運動的中間層）。名稱自訂，不列入 parts.csv。"""
        if name in self.items:
            raise KeyError("重複物件 " + name)
        parent = parent.name if isinstance(parent, Item) else parent
        if parent is not None:
            self._known(parent)
        up = self.items.get(parent)
        it = Item(name, "", None, np.eye(3) if R is None else R, at, parent, [],
                  group or (up.group if up else GROUPS[-1]), 0)
        self.items[name] = it
        self.dirty = True
        return it

    def __getitem__(self, k):
        return self.items[k]

    def cut(self, item, *tools):
        """在零件上加工（刀具為世界座標、正常位置）。目標可以是別的模組的零件，不論它是否已經建立。"""
        self._work(item, "cut", tools)

    def touch(self, a, b, reason, depth=0.02):
        """宣告正常接觸或嚙合（零件名稱，不含編號）。depth 為允許的重疊深度（mm）：剛性件最多 .10，
        其中一件是橡膠、皮革、纖維、毛氈時最多 .60（上限的依據是 checks/registry.py TOL）。

        只給真的會接觸的零件對：凸輪與滾子、齒面、座面、彈性件。單純貼合（重疊 ≤ .02 mm）不必宣告。
        """
        for q in (a, b):
            if q not in self.bom:
                raise KeyError(f"touch：parts.csv 沒有 {q}")
        soft = any(self.bom[q]["材質"] in ("橡膠", "皮革", "纖維", "毛氈") for q in (a, b))
        if not reason or depth > (0.60 if soft else 0.10):
            raise ValueError(f"touch({a}, {b})：要有理由；深度上限剛性件 .10 mm、彈性材料 .60 mm")
        self.contacts.append((a, b, reason, depth))

    # ── 機構宣告：驗收程式依這些資料量測（K05–K09、G02、M17） ──────
    def turn(self, item, axis, p=None):
        """宣告轉動件的真實軸線：通過 p（預設為物件原點）、方向 axis（世界座標、正常位置）。"""
        it = self.find(item)
        q = it.t if p is None else np.asarray(p, float)
        self.turns.append(dict(item=it.name, p=q, axis=np.asarray(axis, float) / np.linalg.norm(axis)))

    def free(self, item, reason):
        """宣告自由件：姿態由重力與導槽決定，沒有固定轉軸。只有 BOM 運動方式寫「自由件」的零件才能用，不能拿來略過轉軸檢查。"""
        it = self.find(item)
        if not reason or "自由件" not in self.bom[it.part]["運動方式"]:
            raise ValueError(f"free({it.name})：BOM 的運動方式不是「自由件」，或沒有寫理由")
        self.frees.append(dict(item=it.name, reason=reason))

    def joint(self, a, b, p, name=""):
        """宣告銷接：a、b 兩件上的 p 點（世界座標、正常位置）在任何姿態都必須重合（誤差 ≤ .01 mm）。"""
        self.joints.append(dict(a=self._ref(a), b=self._ref(b), p=np.asarray(p, float), name=name))

    def gear(self, a, b, ta, tb, ra, rb, axis_a, axis_b, sense=-1, master="drive", when=None, carrier=None, na=None, nb=None):
        """宣告嚙合的齒輪對：整圈齒數、節圓半徑（吋，數齒用；傘齒輪取齒面中段）、軸向、轉向關係（外嚙合 −1、內嚙合或經惰輪 +1）。

        when＝只在這些主控區間嚙合（模盤扇形齒）；carrier＝軸承所在的移動件（省略＝固定機架）；
        na、nb＝網格上實際有的齒數（扇形齒輪才需要，省略＝整圈）。
        """
        self.gears.append(dict(a=self._ref(a), b=self._ref(b), ta=ta, tb=tb, ra=ra, rb=rb, sense=sense, master=master, na=na, nb=nb,
                               axis_a=np.asarray(axis_a, float), axis_b=np.asarray(axis_b, float), when=when,
                               carrier=carrier and self._ref(carrier)))

    def cam(self, k, cam, roller, r):
        """宣告主凸輪 k（kin.CAMS 的編號）與從動滾子（半徑 r 吋）。"""
        self.cams.append(dict(k=k, cam=self._ref(cam), roller=self._ref(roller), r=r))

    def oil(self, item, p, n, d=0.125, depth=0.55):
        """鑽油孔（含錐口）：p 在表面、n 朝外。計入油孔數。"""
        n = np.asarray(n, float) / np.linalg.norm(n)
        p = np.asarray(p, float)
        self.cut(item, g.turned(p + n * .06, -n, [(0, d * .95 + .06), (.06 + d * .45, d / 2), (.06 + depth, d / 2)], 16))
        self.oils.append(dict(item=self._ref(item), p=p, n=n, d=d))

    def _ref(self, q):
        """記錄用的名稱：Item → 物件名稱；字串先檢查拼字，之後才解析。"""
        if isinstance(q, Item):
            return q.name
        self._known(q)
        return q

    def out(self, items, d, step=0):
        """拆解方向：items（零件或物件名稱，可為清單）往世界方向 d 抽出；step 小的先拆（同一機構內）。"""
        for q in ([items] if isinstance(items, (str, Item)) else items):
            hit = [q] if isinstance(q, Item) else [i for i in self.items.values() if i.name == q or i.part == q]
            if not hit:
                raise KeyError(q)
            for i in hit:
                i.props["out"] = tuple(float(c) for c in d)
                i.props["step"] = int(step)

    def route(self, item, legs):
        """拆解路徑：要轉彎才拿得出來的零件（例如箱形鑄件裡的螺栓）。legs＝[(dx, dy, dz)…]，世界座標、吋；
        最後一段只看方向，距離由規劃器決定。每一段會不會被擋仍由 explode.py 檢查。"""
        self.find(item).props["route"] = [float(c) for q in legs for c in q]

    def unit(self, name, roots, legs, keep=()):
        """拆解時整組拿下來的組合件：roots（零件或物件名稱）與它們的子零件一起沿 legs 移開，移開之後再拆散。

        已經先拆掉的成員（螺絲、壓板）自動略過；每一段會不會被擋仍由 explode.py 檢查。legs 的寫法同 route()。
        keep：掛在組合件上、但是留在機器裡的子零件（連同它的子零件），例如刀擦桿先走、刀擦片留在刀座後面。"""
        roots = [roots] if isinstance(roots, (str, Item)) else roots
        self.units.append(dict(name=name, roots=[self._ref(q) for q in roots], legs=[[float(c) for c in q] for q in legs],
                               keep=[self._ref(q) for q in keep]))

    def after(self, item, *others):
        """拆解順序：others（零件或物件名稱）全部拆走之後，才輪到 item（例如管夾的螺絲等軟管拿下來才鬆）。"""
        self.find(item).props["after"] = ",".join(self._ref(q) for q in others)

    def snap(self, item, fn):
        """彈性夾：拆裝時要撐開才放得進、拿得出工件的薄鋼片。fn 把完成網格的世界座標頂點（N×3）映射到撐開的位置。

        只在拆解動畫裡撐開（形狀鍵 open，由拆解規劃驅動），平常是 0；BOM 的運動方式要寫明「彈性」。"""
        self.find(item).flex = fn

    def draw(self, item, shapes):
        """軟管：拆裝時沿自己的中線抽出、穿回。shapes 是抽出過程中依序的形狀（局部座標、與基本網格同頂點數），最後一個已經全部離開機器。

        形狀鍵 pull001、pull002…只由拆解規劃驅動（whole.py），相鄰兩個線性內插，平常全部是 0。"""
        it = self.items[item] if isinstance(item, str) else item
        for k, m in enumerate(shapes):
            self.shape(it, f"pull{k + 1:03d}", m)

    # ── 緊固件與小零件 ────────────────────────────────────
    def screw(self, part, d, L, p, n, head="fil", through=(), into=None, parent="", hd=None, hh=None,
              seat=0.0, spot=0.0, **kw):
        """螺絲：p 為頭下承面位置、n 為鎖入方向；through 鑽過孔、into 攻牙孔。

        seat＝沉頭深（圓柱沉孔）；spot＝座面上方要清空的高度（魚眼座，鑄件上的螺栓頭用）。
        """
        n = np.asarray(n, float) / np.linalg.norm(n)
        p = np.asarray(p, float) + n * seat
        r = d / 2
        m, hr, hh = screw_mesh(d, L, head, hd, hh)
        R = g.basis(-n)
        if parent == "" and into is not None:
            parent = into if isinstance(into, str) else into.name
        it = self.add(part, m, p, R, parent, local=True, bevel=0, **kw)
        it.props["axis"] = tuple(-n)
        it.props["kind"] = "screw"
        for q in through:
            self.cut(q, g.hole(p - n * 3 * max(hh, .1), p + n * (L + .5), r + 0.012, 20))
            if head == "flat":
                self.cut(q, g.turned(p - n * (seat + .5), n, [(0, hr + .012), (seat + .5, hr + .012),
                                                              (seat + .5 + hr - r, r + .012)], 24))
            elif seat or spot:
                self.cut(q, g.hole(p - n * max(seat + 1.0 if seat else 0, spot), p, hr + 0.03, 28))
        if into is not None:
            self.cut(into, g.hole(p - n * .02, p + n * (L + 0.06), r + 0.002, 20))
        return it

    def pin(self, part, d, p0, p1, through=(), parent="", fit=0.002, ch=0.02, bore=0.0, **kw):
        """圓銷、短軸：由 p0 到 p1、直徑 d；through 的零件鑽出直徑 d+2·fit 的孔。原點在 p0、軸向為局部 Z。"""
        p0, p1 = np.asarray(p0, float), np.asarray(p1, float)
        L = float(np.linalg.norm(p1 - p0))
        m = g.cyl((0, 0, 0), (0, 0, L), d / 2, ch=min(ch, .2 * d), bore=bore)
        it = self.add(part, m, p0, g.basis(p1 - p0), parent, local=True, bevel=0, **kw)
        it.props["axis"] = tuple((p1 - p0) / L)
        it.props["kind"] = "pin"
        u = (p1 - p0) / L
        for q in through:
            self.cut(q, g.hole(p0 - u * .05, p1 + u * .05, d / 2 + fit))
        return it

    # ── 驅動 ─────────────────────────────────────────────
    def drive(self, item, ch, master, fn, xs=None, extend=False):
        """ch：x y z（父座標位移，吋）、rx ry rz（繞自身軸，度）、key:名稱（形狀鍵）、hide（>0.5 隱藏）。

        fn：主控值 → 位移或轉角（或現成的 Curve）；xs：取樣點，區間端點、轉折點一定要在內。
        同一個通道可以再掛第二個主控（例如傳送桿：kbd 送出、cam 送回），位移或轉角相加；
        程式會自動在上層加一個同軸的座標架 TRK_<物件>_<主控>。只適用純轉動或純平移的零件。
        """
        it = self.find(item)
        if master not in MASTERS:
            raise KeyError(f"沒有主控 {master}")
        c = fn if isinstance(fn, Curve) else Curve.sample(fn, xs, extend=extend, gap=2e-5 if master == "cam" else 2e-6)
        if c.const and abs(c.y[0]) <= 1e-12:
            return c
        if ch in it.drv and it.drv[ch][0] != master and ch in MOVE:
            it = self._pivot(it, master)
        if ch in it.drv:
            raise KeyError(f"{it.name}.{ch} 已有 {it.drv[ch][0]} 驅動")
        it.drv[ch] = (master, c)
        self.dirty = True
        return c

    def _pivot(self, it, master):
        """在 it（含既有座標架）與父零件之間插入同位置、同方向的座標架，承接第二個主控。"""
        e = it.pivots.get(master)
        if e is None:
            top = list(it.pivots.values())[-1] if it.pivots else it
            e = self.empty(f"TRK_{it.name}_{master}", it.t, it.R, None, it.group)
            e.want, top.want = top.want, e.name
            it.pivots[master] = e
        return e

    # ── 對準另一個零件的連桿、會伸縮的彈簧 ───────────────
    def aim(self, item, b, pb, xs):
        """連桿：原點銷在父零件上，另一端 pb（世界座標、正常位置）銷在 b 上。轉角由兩端位置算出，不必自己推公式。

        xs：{主控: 取樣點陣列}。item 的原點必須是父零件上的銷中心。
        """
        it = self.find(item)
        self.aims.append(dict(item=it.name, b=self._ref(b), pb=np.asarray(pb, float), xs=dict(xs), spring=None))
        self.joint(it, b, pb)
        self.dirty = True

    def spring(self, part, a, pa, b, pb, D, d, n, xs, ends="hook", master_len=None, **kw):
        """線圈彈簧：一端 pa 固定在 a、另一端 pb 固定在 b（世界座標、正常位置），長度與方向隨兩端位置變化。

        D 為平均直徑、d 線徑、n 有效圈數；ends 為 hook（拉伸，pa／pb 是鉤內側中心）或 closed（壓縮）。
        xs：{主控: 取樣點陣列}；兩端都不動的彈簧給 {}。
        """
        pa, pb = np.asarray(pa, float), np.asarray(pb, float)
        L = float(np.linalg.norm(pb - pa))
        it = self.add(part, g.helix_spring(L, D, d, n, ends), pa, g.basis(pb - pa), a, local=True, bevel=0, **kw)
        it.props["kind"] = "spring"
        it.smooth = 80.0
        if xs:                              # 兩端都不動的彈簧沒有長度形狀鍵（留著會以預設值 1 被算圖成長 1 吋）
            # 掃掠的截面座標會隨長度累積扭轉，直接內插兩個長度會把線材撐粗；只取各截面中心的位移，截面保持原樣
            k, v0 = g.WSEG, np.asarray(it.mesh.v)
            c = g.helix_spring(L + 1.0, D, d, n, ends).v.reshape(-1, k, 3).mean(1) - v0.reshape(-1, k, 3).mean(1)
            self.shape(it, "len", g.Mesh(v0 + np.repeat(c, k, 0), it.mesh.f, it.mesh.m))
        self.springs.append(dict(item=it.name, a=self._ref(a), pa=pa, b=self._ref(b), pb=pb, L=L, D=D, d=d, n=n,
                                 ends=ends, moving=bool(xs)))
        if xs:
            self.aims.append(dict(item=it.name, b=self._ref(b), pb=pb, xs=dict(xs), spring=(D, d, n, ends, L)))
        self.dirty = True
        return it

    def _solve_aim(self, a):
        """由 fk 取樣兩端位置，求出對準角（與彈簧長度）的曲線。"""
        from . import demo
        it, b = self.items[a["item"]], self.find(a["b"], a["item"])
        a["done"] = True
        pl = b.R.T @ (a["pb"] - b.t)            # 接點在 b 的局部座標
        d0 = it.R.T @ (a["pb"] - it.t)          # 正常位置時接點在本件局部座標的方向
        names = [it.name, b.name]

        def total(st):
            """只算兩端的位置（本件自己的轉動先歸零）→ (需要的轉動, 兩端距離)。"""
            keep = [(q, q.drv) for q in (it, *it.pivots.values())]
            for q, _ in keep:
                q.drv = {}
            try:
                pose = self.fk(st, names)
            finally:
                for q, dv in keep:
                    q.drv = dv
            (Ra, ta), (Rb, tb) = pose[it.name], pose[b.name]
            v = Ra.T @ (Rb @ pl + tb - ta)
            return g.arc_between(d0, v), float(np.linalg.norm(v))
        ref, L0 = np.eye(3), float(np.linalg.norm(d0))
        got = []
        for ms in ("kbd", "cam", "dist", "drive"):
            if ms not in a["xs"]:
                continue
            base, memo = demo.hold(ms), {}
            if got:                             # 後面的主控從前一段的終點接著算
                ref, L0 = total({**base, ms: 0.0})

            def f(x, k, ms=ms, base=base, memo=memo, ref=ref, L0=L0):
                q = round(float(x), 9)
                if q not in memo:
                    R, L = total({**base, ms: float(x)})
                    memo[q] = (*g.euler(R @ ref.T), L - L0)
                return memo[q][k]
            got.append((ms, [Curve.sample(lambda x, k=k: f(x, k), a["xs"][ms]) for k in range(4)]))
        for j, (ms, cs) in enumerate(got):
            for ch, c in zip(("rx", "ry", "rz"), cs):
                self.drive(it, ch, ms, c)
            if a["spring"]:
                key = "len" if not j else f"len_{ms}"
                if j:
                    it.keys[key] = it.keys["len"].copy()
                self.drive(it, "key:" + key, ms, cs[3])

    def shape(self, item, key, mesh):
        """加入形狀鍵（局部座標、與基本網格同頂點數）。"""
        it = self.items[item] if isinstance(item, str) else item
        assert len(mesh.v) == len(it.mesh.v), it.name
        it.keys[key] = mesh.v

    # ── 正向運動學（numpy） ───────────────────────────────
    def value(self, name, ch, state, over=None):
        """某個驅動通道在 state 下的數值；over 為情境測試用的覆寫 {物件: {通道: 值}}。"""
        if over and ch in over.get(name, {}):
            return over[name][ch]
        d = self.items[name].drv.get(ch)
        return d[1](state.get(d[0], 0.0)) if d else 0.0

    def fk(self, state, names=None, over=None):
        """state：{master: 值}。回傳 {name: (R, t)} 世界姿態（吋）。"""
        self.link() if self.dirty else None
        out = {}
        over = over or {}

        def solve(name):
            if name in out:
                return out[name]
            it = self.items[name]
            if it.parent:
                p = self.items[it.parent]
                Rl, tl = p.R.T @ it.R, p.R.T @ (it.t - p.t)
            else:
                Rl, tl = it.R, it.t
            if it.drv or name in over:
                tl = tl + np.array([self.value(name, ch, state, over) for ch in "xyz"])
                for ax in "zyx":            # Blender XYZ 歐拉角：R = Rz·Ry·Rx
                    q = self.value(name, "r" + ax, state, over)
                    if q:
                        Rl = Rl @ g.rotm(ax, q)
            if it.parent:
                Rp, tp = solve(it.parent)
                out[name] = (Rp @ Rl, Rp @ tl + tp)
            else:
                out[name] = (Rl, tl)
            return out[name]
        for n in (names or self.items):
            solve(n)
        return out

    @staticmethod
    def _driven(it):
        """自己有運動：位置、轉角或形狀鍵受驅動（只在拆裝時才用到的 open 形狀不算）。"""
        return any(c in ("x", "y", "z", "rx", "ry", "rz") or c.startswith("key:") and d[0] != "disasm" for c, d in it.drv.items())

    def moving(self):
        """受任何驅動影響的物件集合。"""
        self.link()
        mv = set()
        for n, it in self.items.items():
            if self._driven(it) or it.parent in mv:
                mv.add(n)
        return mv

    def bodies(self):
        """{物件: 剛體代表}：彼此沒有相對運動的物件屬於同一剛體。"""
        self.link()
        out = {}
        for n, it in self.items.items():
            out[n] = n if self._driven(it) else (out[it.parent] if it.parent else "GROUND")
        return out

    def verts(self, name, state, over=None):
        """局部座標頂點（含形狀鍵）。"""
        it = self.items[name]
        if not it.keys:
            return it.final.v
        v = it.final.v.copy()
        for k, co in it.keys.items():
            v += self.value(name, "key:" + k, state, over) * (co - it.final.v)
        return v

    def hidden(self, name, state):
        while name:
            if self.value(name, "hide", state) > .5:
                return True
            name = self.items[name].parent
        return False

    # ── 完成幾何 ─────────────────────────────────────────
    def finalize(self, verbose=True):
        self.link()
        if verbose and self.orphans:
            print(f"[asm] 父零件還沒建立（暫時固定在世界座標）{len(self.orphans)} 件：",
                  sorted({p for _, p in self.orphans})[:12])
        if verbose and self.later:
            print("[asm] 還沒建立的加工目標：", sorted(self.later)[:12])
        memo = {}
        bad = []
        for it in self.items.values():
            if it.empty:
                continue
            loc, fus, mns, crs = ([g.Mesh((c.v - it.t) @ it.R, c.f, [0] * len(c.f)) for c in q]
                                  for q in (it.cuts, it.fuses, it.minus, it.crisp))
            tag = repr((len(loc), len(fus), len(mns), it.bevel, bool(it.keys),
                        sorted(it.cast.items()) if it.cast else None, "v7")) + (f" crisp {len(crs)}" if crs else "")
            src = [it.mesh, *fus, *mns, *loc, *crs]
            k = hashlib.sha256((tag + "".join(g.mesh_hash(x) for x in src)).encode()).hexdigest()

            def make(it=it, loc=loc, fus=fus, mns=mns, crs=crs):
                m = g.weld(it.mesh, 1e-6)
                if fus:
                    m = g.union(m, *fus)
                if mns:
                    m = g.cut(m, *mns)
                if it.cast:
                    m = g.casting(m, **it.cast)
                if crs:
                    m = g.union(m, *crs)
                if loc:
                    m = g.boolean(m, loc)
                if it.bevel and not it.keys and not it.cast:
                    m = g.bevel_convex(m, it.bevel)
                return m
            if k not in memo:
                memo[k] = g.cached(tag, src, make)
            it.final = memo[k]
            if it.flex:
                it.keys["open"] = (np.asarray(it.flex(it.final.v @ it.R.T + it.t), float) - it.t) @ it.R
        seen = set()
        for it in self.items.values():
            if it.empty or id(it.final) in seen:
                continue
            seen.add(id(it.final))
            d = g.edge_defects(it.final)
            if d or g.signed_volume(it.final) <= 0:
                bad.append((it.name, d))
        if verbose and bad:
            print("[asm] 非封閉網格：", bad[:20], len(bad))
        return bad

    def report(self):
        miss = [(k, int(r["數量"]), self.count.get(k, 0)) for k, r in self.bom.items()
                if self.count.get(k, 0) != int(r["數量"])]
        return miss


# ── 緊固件網格 ───────────────────────────────────────────────
_SC = {}


def screw_mesh(d, L, head="fil", hd=None, hh=None):
    """局部座標：承面在 z=0，桿往 −Z，頭往 +Z。回傳 (mesh, 頭半徑, 頭高)。"""
    key = (round(d, 4), round(L, 4), head, hd, hh)
    if key in _SC:
        return _SC[key]
    r = d / 2
    tip = min(0.35 * r, 0.2 * L)
    shank = [(0, -L), (r - tip, -L), (r, -L + tip), (r, 0)]
    if head in ("hex", "sq"):
        hr = (hd or 1.5 * d) / 2 / math.cos(math.pi / (6 if head == "hex" else 4))
        hh = hh or 0.66 * d
        n = 6 if head == "hex" else 4
        poly = [(hr * math.cos(g.TAU * i / n), hr * math.sin(g.TAU * i / n)) for i in range(n)]
        hm = g.extrude(poly, 0, hh, ch0=0, ch1=0.08 * hr)
        sm = g.revolve(shank + [(0, 0)], 16)
        m = _fuse_head(hm, d, L, tip, poly, hh)
        del sm
    else:
        if head == "fil":
            hr, hh = (hd or 1.55 * d) / 2, hh or 0.62 * d
            top = [(hr, 0), (hr, hh * .72), (hr * .8, hh * .93), (0, hh)]
        elif head == "round":
            hr, hh = (hd or 1.8 * d) / 2, hh or 0.6 * d
            top = [(hr, 0), (hr * .97, hh * .35), (hr * .75, hh * .75), (hr * .4, hh * .96), (0, hh)]
        elif head == "flat":
            hr, hh = (hd or 1.9 * d) / 2, 0.02
            top = None
        elif head == "pan":
            hr, hh = (hd or 1.9 * d) / 2, hh or 0.45 * d
            top = [(hr * .94, 0), (hr, hh * .3), (hr * .85, hh * .85), (hr * .6, hh), (0, hh)]
        elif head == "set":
            hr, hh = r, hh or 0.0
            top = None
        elif head == "pin":
            hr, hh = r, 0.0
            top = None
        else:
            raise KeyError(head)
        if head == "flat":
            prof = [(0, -L), (r - tip, -L), (r, -L + tip), (r, -(hr - r)), (hr, 0), (hr, .012), (0, .012)]
            zt = .012
        elif head in ("set", "pin"):
            prof = [(0, -L), (r - tip, -L), (r, -L + tip), (r, -tip), (r - tip, 0), (0, 0)]
            zt = 0
        else:
            prof = shank + top
            zt = hh
        m = g.revolve(prof, 24)
        if head != "pin":
            sw = max(0.018, 0.16 * (hr if head != "set" else r) * 1.2)
            sd = 0.38 * max(hh, .5 * r) if head != "flat" else 0.4 * (hr - r) + .02
            m = g.boolean(m, [g.box(-hr * 1.2, hr * 1.2, -sw / 2, sw / 2, zt - sd, zt + 1)])
    _SC[key] = (m, hr, max(hh, 0.0))
    return _SC[key]


def _fuse_head(hm, d, L, tip, poly, hh):
    """六角頭與桿合成單一封閉網格（頭底面開孔接桿）。"""
    r = d / 2
    n = 16
    ringpts = [(r * math.cos(g.TAU * i / n), r * math.sin(g.TAU * i / n)) for i in range(n)]
    ch = 0.08 * max(abs(p[0]) for p in poly)
    k = len(poly)
    top_in = g.inset(poly, ch)
    v = [(x, y, 0) for x, y in poly] + [(x, y, hh - ch) for x, y in poly] + [(x, y, hh) for x, y in top_in]
    f = []
    for a in (0, k):
        for i in range(k):
            j = (i + 1) % k
            f.append((a + i, a + j, a + k + j, a + k + i))
    f.append(tuple(2 * k + i for i in range(k)))
    b = len(v)
    v += [(x, y, 0) for x, y in ringpts] + [(x, y, -L + tip) for x, y in ringpts]
    s = (r - tip) / r
    v += [(x * s, y * s, -L) for x, y in ringpts]
    for a in (b, b + n):
        for i in range(n):
            j = (i + 1) % n
            f.append((a + n + i, a + n + j, a + j, a + i))
    f.append(tuple(b + 2 * n + i for i in range(n))[::-1])
    tri = g._tess([list(map(tuple, poly)), ringpts[::-1]])

    def m_(i):
        return i if i < k else b + (n - 1 - (i - k))
    f += [tuple(m_(i) for i in t)[::-1] for t in tri]
    return g.Mesh(v, f)


def nut_mesh(d, h=None, af=None, n=6):
    h = h or 0.85 * d
    af = af or 1.55 * d
    hr = af / 2 / math.cos(math.pi / n)
    poly = [(hr * math.cos(g.TAU * i / n), hr * math.sin(g.TAU * i / n)) for i in range(n)]
    return g.extrude(poly, 0, h, [g.circle(0, 0, d / 2 + .002, 20)], ch=.06 * hr, chh=.01)


def washer_mesh(d, od=None, t=None):
    return g.extrude(g.circle(0, 0, (od or 2.1 * d) / 2, 24), 0, t or max(.03, .15 * d),
                     [g.circle(0, 0, d / 2 + .012, 20)], ch=.006)
