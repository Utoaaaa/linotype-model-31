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
MASTERS = ("cam", "kbd", "dist", "drive", "spin")


def read_bom():
    with open(os.path.join(P.ROOT, "parts.csv"), encoding="utf-8") as f:
        return OrderedDict((r["物件名稱"], r) for r in csv.DictReader(f))


class Curve:
    """單變數查表：節點 x、左右斜率，節點間三次 Hermite；兩端以端點斜率外插或保持。"""

    def __init__(self, x, y, sl, sr, extend=False):
        self.x, self.y, self.sl, self.sr = (np.asarray(a, float) for a in (x, y, sl, sr))
        self.extend = extend

    @staticmethod
    def sample(fn, xs, eps=1e-4, extend=False):
        xs = np.unique(np.round(np.asarray(xs, float), 9))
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
    __slots__ = ("name", "part", "mesh", "R", "t", "parent", "mats", "group", "cuts", "bevel",
                 "props", "drv", "keys", "final", "empty", "smooth", "cast", "fuses", "minus")

    def __init__(self, name, part, mesh, R, t, parent, mats, group, bevel):
        self.name, self.part, self.mesh, self.parent = name, part, mesh, parent
        self.R, self.t = np.asarray(R, float), np.asarray(t, float)
        self.mats, self.group, self.bevel = mats, group, bevel
        self.cuts, self.props, self.drv, self.keys = [], {}, {}, {}
        self.final, self.empty, self.smooth = None, mesh is None, 35.0
        self.cast, self.fuses, self.minus = None, [], []


class Asm:
    def __init__(self):
        self.bom = read_bom()
        self.items = OrderedDict()
        self.count = {}
        self.contacts = []      # (part_a, part_b, reason, depth_mm)
        self.notes = []
        self.cur_parent = None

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
            if parent and parent not in self.items:
                parent = self._resolve(parent, name)
        if parent is not None and parent not in self.items:
            raise KeyError(f"{name} 的父零件 {parent} 尚未建立")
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
        if (more or minus) and local:
            raise ValueError(f"{name}: local=True 時不能同時給多個實體或 minus")
        it.fuses, it.minus = more, list(minus)
        self.items[name] = it
        return it

    def fuse(self, item, *solids):
        """在鑄件上加長凸台、肋或耳座（世界座標、正常位置）；與本體一起長出鑄造圓角。"""
        it = self.items[item] if isinstance(item, str) else item
        it.fuses += list(solids)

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

    def _resolve(self, parent, name):
        cand = [k for k in self.items if self.items[k].part == parent]
        if len(cand) == 1:
            return cand[0]
        raise KeyError(f"{name} 的父零件 {parent} 有 {len(cand)} 個，請指定")

    def empty(self, name, at=(0, 0, 0), R=None, parent=None, group=None):
        it = Item(name, "", None, np.eye(3) if R is None else R, at, parent, [],
                  group or (self.items[parent].group if parent else GROUPS[-1]), 0)
        self.items[name] = it
        return it

    def proxy(self, name, mesh, group, mat="Proxy"):
        """灰模代塊：不在 parts.csv、part 屬性為空，所有驗收都忽略它。"""
        c = (mesh.v.min(0) + mesh.v.max(0)) / 2
        it = Item("PX_" + name, "", g.Mesh(mesh.v - c, mesh.f, mesh.m), np.eye(3), c, None, [mat],
                  GROUPS[group - 1], 0.03)
        it.empty = False
        it.props["proxy"] = 1
        self.items[it.name] = it
        return it

    def __getitem__(self, k):
        return self.items[k]

    def cut(self, item, *tools):
        """在零件上加工（刀具為世界座標、正常位置）。"""
        it = self.items[item] if isinstance(item, str) else item
        it.cuts += [t for t in tools]

    def touch(self, a, b, reason, depth=0.02):
        """宣告正常接觸或嚙合（零件名稱，不含編號）。depth 為允許的重疊深度（mm），上限見 checks/registry.py TOL。

        只給真的會接觸的零件對：凸輪與滾子、齒面、座面、彈性件。單純貼合（重疊 ≤ .02 mm）不必宣告。
        """
        self.contacts.append((a, b, reason, depth))

    def out(self, items, d, step=0):
        """拆解方向：items（零件或物件名稱，可為清單）往世界方向 d 抽出；step 小的先拆（同一機構內）。"""
        for q in ([items] if isinstance(items, str) else items):
            hit = [i for i in self.items.values() if i.name == q or i.part == q]
            if not hit:
                raise KeyError(q)
            for i in hit:
                i.props["out"] = tuple(float(c) for c in d)
                i.props["step"] = int(step)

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

    # ── 驅動 ─────────────────────────────────────────────
    def drive(self, item, ch, master, fn, xs=None, extend=False):
        """ch：x y z（父座標位移，吋）、rx ry rz（繞自身軸，度）、key:名稱（形狀鍵）、hide（>0.5 隱藏）。"""
        it = self.items[item] if isinstance(item, str) else item
        c = fn if isinstance(fn, Curve) else Curve.sample(fn, xs, extend=extend)
        if (ch, ) in it.drv or ch in it.drv:
            raise KeyError(f"{it.name}.{ch} 已有驅動")
        if not c.const or abs(c.y[0]) > 1e-12:
            it.drv[ch] = (master, c)
        return c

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

    def moving(self):
        """受任何驅動影響的物件集合。"""
        mv = set()
        for n, it in self.items.items():
            if any(c in it.drv for c in ("x", "y", "z", "rx", "ry", "rz")) or it.keys or it.parent in mv:
                mv.add(n)
        return mv

    def bodies(self):
        """{物件: 剛體代表}：彼此沒有相對運動的物件屬於同一剛體。"""
        out = {}
        for n, it in self.items.items():
            own = any(c in it.drv for c in ("x", "y", "z", "rx", "ry", "rz")) or it.keys
            out[n] = n if own else (out[it.parent] if it.parent else "GROUND")
        return out

    def verts(self, name, state):
        """局部座標頂點（含形狀鍵）。"""
        it = self.items[name]
        if not it.keys:
            return it.final.v
        v = it.final.v.copy()
        for k, co in it.keys.items():
            v += self.value(name, "key:" + k, state) * (co - it.final.v)
        return v

    def hidden(self, name, state):
        while name:
            if self.value(name, "hide", state) > .5:
                return True
            name = self.items[name].parent
        return False

    # ── 完成幾何 ─────────────────────────────────────────
    def finalize(self, verbose=True):
        memo = {}
        bad = []
        for it in self.items.values():
            if it.empty:
                continue
            loc, fus, mns = ([g.Mesh((c.v - it.t) @ it.R, c.f, [0] * len(c.f)) for c in q]
                             for q in (it.cuts, it.fuses, it.minus))
            tag = repr((len(loc), len(fus), len(mns), it.bevel, bool(it.keys),
                        sorted(it.cast.items()) if it.cast else None, "v5"))
            src = [it.mesh, *fus, *mns, *loc]
            k = hashlib.sha256((tag + "".join(g.mesh_hash(x) for x in src)).encode()).hexdigest()

            def make(it=it, loc=loc, fus=fus, mns=mns):
                m = g.weld(it.mesh, 1e-6)
                if fus:
                    m = g.union(m, *fus)
                if mns:
                    m = g.cut(m, *mns)
                if it.cast:
                    m = g.casting(m, **it.cast)
                if loc:
                    m = g.boolean(m, loc)
                if it.bevel and not it.keys and not it.cast:
                    m = g.bevel_convex(m, it.bevel)
                return m
            if k not in memo:
                memo[k] = g.cached(tag, src, make)
            it.final = memo[k]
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
