"""讀取器：把開啟中的 .blend 包成唯讀模型，介面與 linotype.asm.Asm 相同的部分可以直接交給 linotype.measure、linotype.collide 使用。

驗收量的必須是交付檔本身，所以：
- 網格直接取檔案裡物件的網格（含形狀鍵），單位由 mm 換回吋。
- 姿態先改 MASTER 的主控屬性，再由 Blender 的相依圖求值，讀 matrix_world；不呼叫建模程式，也不呼叫 linotype.kin。
- 接觸、銷接、齒輪、轉軸等宣告取自文字區塊 asm_meta.json；名稱解析規則與 Asm.find 相同。
"""
import json
import math
import re
from collections import OrderedDict

import bpy
import numpy as np

MM = 25.4
MASTER = "MASTER"
PROP = {"cam": "cam_deg", "kbd": "kbd_s", "dist": "dist_s", "drive": "drive_s", "disasm": "disasm"}
STAGE = "90_Stage"
OTHER = ("00_Master", STAGE)
MOVE = ("x", "y", "z", "rx", "ry", "rz")


class Mesh:
    __slots__ = ("v", "f")

    def __init__(self, v, f):
        self.v, self.f = v, f


class Part:
    """R、t：正常位置的世界姿態；loc：正常位置時的 location（mm，父座標）；now：主控全為 0 時實際的 location。"""
    __slots__ = ("name", "part", "group", "props", "parent", "empty", "keys", "drv", "R", "t", "final", "ob", "loc", "now", "mats")


def _array(me, co=None):
    v = np.empty(3 * len(me.vertices))
    (co or me.vertices).foreach_get("co", v)
    return v.reshape(-1, 3) / MM


def _faces(me):
    li = np.empty(len(me.loops), np.int64)
    me.loops.foreach_get("vertex_index", li)
    st = np.empty(len(me.polygons), np.int64)
    me.polygons.foreach_get("loop_start", st)
    n = np.empty(len(me.polygons), np.int64)
    me.polygons.foreach_get("loop_total", n)
    li = li.tolist()
    return [tuple(li[s:s + k]) for s, k in zip(st.tolist(), n.tolist())]


def _channel(fc):
    """驅動路徑 → 通道名稱；認不得的以 ? 開頭，hide_viewport 與 hide_render 成對，回傳 None。"""
    p, i = fc.data_path, fc.array_index
    if p == "location":
        return "xyz"[i]
    if p == "rotation_euler":
        return "r" + "xyz"[i]
    if p == "delta_location":
        return "d" + "xyz"[i]
    if p == "hide_render":
        return "hide"
    if p.startswith("key_blocks["):
        return "key:" + p.split('"')[1]
    return None if p == "hide_viewport" else "?" + p


def fcurves(ob):
    """物件（或其他資料塊）時間軸動作裡的函數曲線；Blender 5 的動作分層存放。"""
    ad = ob.animation_data
    if not ad or not ad.action:
        return []
    return [fc for ly in ad.action.layers for st in ly.strips for bag in st.channelbags
            if bag.slot == ad.action_slot for fc in bag.fcurves]


class Model:
    def __init__(self):
        self.master = bpy.data.objects[MASTER]
        # 時間軸：先把各主控的曲線取樣存起來，再從記憶體中拿掉，之後手動指定的主控值才不會被蓋掉
        sc = bpy.context.scene
        self.fps = sc.render.fps / sc.render.fps_base
        self.segments = json.loads(sc.get("segments", "{}"))
        cv = {fc.data_path: fc for fc in fcurves(self.master)}
        self._cv = {k: cv[f'["{p}"]'] for k, p in PROP.items() if f'["{p}"]' in cv}
        self.frames = {f: self.at(f) for f in range(sc.frame_start, sc.frame_end + 1)} if cv else {}
        if cv:
            self.master.animation_data.action = None
        # Blender 不對隱藏中的物件求值（姿態會停在上一次）；量測時全部顯示，看不看得見改查 hide_render 的曲線
        for o in bpy.data.objects:
            for fc in (o.animation_data.drivers if o.animation_data else ()):
                if fc.data_path == "hide_viewport":
                    fc.mute = True
                    o.hide_viewport = False
        for k in PROP.values():
            self.master[k] = 0.0
        self.master.update_tag()
        bpy.context.view_layer.update()
        txt = bpy.data.texts.get("asm_meta.json")
        self.meta = json.loads(txt.as_string()) if txt else {}
        self.items, self.by_part, self.count = OrderedDict(), {}, {}
        self.strange = []           # [(物件, 說明)]：認不得的驅動通道或驅動來源，由 K01、K03、K13 判定
        self._load()
        self.contacts = [tuple(c) for c in self.meta.get("contacts", ())]
        for n in ("joints", "turns", "gears", "cams", "springs", "oils", "frees"):
            setattr(self, n, [self._arrays(d) for d in self.meta.get(n, ())])
        self.aims = [{"item": n} for n in self.meta.get("aimed", ())]
        self.units = self.meta.get("units", [])
        self._over = {}
        self._layers = OrderedDict({None: [bpy.context.view_layer, None]})      # 量測範圍 → [檢視層, 目前的主控值]

    # ── 載入 ─────────────────────────────────────────────
    @staticmethod
    def _arrays(d):
        out = dict(d)
        for k in ("p", "pa", "pb", "axis", "axis_a", "axis_b", "n"):
            if isinstance(out.get(k), list):
                out[k] = np.asarray(out[k], float)
        return out

    def _load(self):
        skip = {o.name for c in OTHER for o in getattr(bpy.data.collections.get(c), "all_objects", ())}
        home = self.meta.get("home", {})
        mesh = {}
        obs = [o for o in bpy.data.objects if o.name not in skip and o.type in ("MESH", "EMPTY")]
        for ob in self._order(obs):
            it = Part()
            it.ob, it.name, it.part = ob, ob.name, ob.get("part", "")
            it.group = next((c.name for c in ob.users_collection), "")
            it.props = {k: ob[k] for k in ob.keys() if not k.startswith("_")}
            it.parent = ob.parent.name if ob.parent and ob.parent.name not in skip else None
            it.empty = ob.type == "EMPTY"
            it.keys, it.drv, it.final, it.mats = {}, {}, None, []
            h = home.get(it.name)
            if h:
                it.R, it.t = np.array(h[:9]).reshape(3, 3), np.array(h[9:])
            else:
                M = np.array(ob.matrix_world)
                it.R, it.t = M[:3, :3].copy(), M[:3, 3] / MM
            p = self.items.get(it.parent)
            it.loc = (it.t if p is None else p.R.T @ (it.t - p.t)) * MM
            it.now = np.array(ob.location)
            for fc in (ob.animation_data.drivers if ob.animation_data else ()):
                self._add(it, fc)
            if not it.empty:
                me = ob.data
                m = mesh.get(me.name)
                if m is None:
                    m = mesh[me.name] = Mesh(_array(me), _faces(me))
                it.final = m
                it.mats = [s.name if s else "" for s in me.materials]
                sk = me.shape_keys
                if sk:
                    for kb in sk.key_blocks[1:]:
                        it.keys[kb.name] = _array(me, kb.data)
                    for fc in (sk.animation_data.drivers if sk.animation_data else ()):
                        self._add(it, fc)
            self.items[it.name] = it
            if it.part:
                self.by_part.setdefault(it.part, []).append(it.name)
                self.count[it.part] = self.count.get(it.part, 0) + 1

    @staticmethod
    def _order(obs):
        """父先子後。"""
        def deep(o):
            n = 0
            while o.parent:
                o, n = o.parent, n + 1
            return n
        return sorted(obs, key=deep)

    @staticmethod
    def _plain(mods):
        """曲線修改器只接受一個全程、兩邊都「重複並累加」的循環（週期動作）；雜訊、限幅之類一律不行。"""
        m = list(mods)
        return not m or (len(m) == 1 and m[0].type == "CYCLES" and m[0].mode_before == m[0].mode_after == "REPEAT_OFFSET"
                         and not m[0].cycles_before and not m[0].cycles_after
                         and not (m[0].mute or m[0].use_influence or m[0].use_restricted_range))

    def _add(self, it, fc):
        ch = _channel(fc)
        if ch is None:
            return
        if ch[0] == "?" or it.drv.get(ch) is not None:
            self.strange.append((it.name, f"{fc.data_path}：不是允許的動作通道"))
            return
        d = fc.driver
        tg = [(v.type, t.id and t.id.name, t.data_path) for v in d.variables for t in v.targets]
        ms = {f'["{p}"]': k for k, p in PROP.items()}.get(tg[0][2]) if len(tg) == 1 and tg[0][:2] == ("SINGLE_PROP", MASTER) else None
        # 橫軸＝主控值 × 倍數；只接受「m」或「m*數字」這種不會夾帶其他相依的簡單運算式
        q = re.fullmatch(r"m\*(\d+(?:\.\d+)?)", d.expression.replace(" ", "")) if d.type == "SCRIPTED" else None
        if ms is None or not (q or d.type == "AVERAGE") or any(v.name != "m" for v in d.variables) or not self._plain(fc.modifiers):
            self.strange.append((it.name, f"{fc.data_path}：驅動來源不是單一的 MASTER 主控屬性"))
        it.drv[ch] = (ms, fc, float(q.group(1)) if q else 1.0)

    # ── 名稱 ─────────────────────────────────────────────
    def find(self, ref, child=""):
        if ref in self.items:
            return self.items[ref]
        c = self.by_part.get(ref)
        if not c:
            return None
        if len(c) == 1:
            return self.items[c[0]]
        tail = (child or "").rsplit("_", 1)[-1]
        q = f"{ref}_{tail}"
        if tail.isdigit() and q in self.items:
            return self.items[q]
        raise KeyError(f"{child or '?'} 指定的 {ref} 有 {len(c)} 件，請寫明編號")

    # ── 時間軸 ───────────────────────────────────────────
    def at(self, f):
        """時間軸第 f 格（可帶小數）的主控值。"""
        return {k: float(self._cv[k].evaluate(f)) if k in self._cv else 0.0 for k in PROP}

    def when(self, ms, v):
        """主控 ms 在完整循環段內第一次到達 v 的格（帶小數）；段內各主控的曲線都是單調的。"""
        q = [k.co.x for k in self._cv[ms].keyframe_points if k.co.x <= self.segments["cycle"][1] + .5]
        a, b = q[0], q[1]                   # 循環段內每個主控只有起、訖兩個關鍵影格
        for _ in range(48):
            m = (a + b) / 2
            if self._cv[ms].evaluate(m) < v:
                a = m
            else:
                b = m
        return b

    # ── 姿態 ─────────────────────────────────────────────
    def value(self, name, ch, state, over=None):
        """驅動通道的位移（吋）、轉角（度）或形狀鍵值，由檔案裡的函數曲線求出。"""
        if over and ch in over.get(name, {}):
            return over[name][ch]
        d = self.items[name].drv.get(ch)
        if d is None or d[0] is None:
            return 0.0
        v = d[1].evaluate(float(state.get(d[0], 0.0)) * d[2])
        if ch in "xyz":
            return (v - self.items[name].loc["xyz".index(ch)]) / MM
        return math.degrees(v) if ch in MOVE else v

    def restore(self):
        """取消情境覆寫，回到驅動控制。"""
        for n in self._over:
            it = self.items[n]
            for d in it.drv.values():
                d[1].mute = False
            it.ob.location, it.ob.rotation_euler = it.now, (0, 0, 0)
            it.ob.update_tag()
        self._over = {}
        self._stale()

    def _stale(self):
        for q in self._layers.values():
            q[1] = None

    def _layer(self, names):
        """只含 names 與其父物件的小場景：求值的範圍小，大量取樣時快幾十倍。全部物件用原來的場景。"""
        key = None if names is None or len(names) > 800 else frozenset(names)
        q = self._layers.get(key)
        if q is None:
            sc = bpy.data.scenes.new("_focus")
            need = {MASTER}
            for n in key:
                ob = self.items[n].ob
                while ob:
                    need.add(ob.name)
                    ob = ob.parent
            for n in need:
                sc.collection.objects.link(bpy.data.objects[n])
            q = self._layers[key] = [sc.view_layers[0], None]
            if len(self._layers) > 24:
                old = next(k for k in self._layers if k is not None)
                bpy.data.scenes.remove(self._layers.pop(old)[0].id_data)
        return q

    def _set(self, state, over, names=None):
        """over 的值與 Asm.fk 相同：父座標位移（吋）、繞自身軸（度）。先停用該通道的驅動，再直接寫值。"""
        key = tuple(float(state.get(k, 0.0)) for k in PROP)
        if self._over and self._over is not over:
            self.restore()
        if over and self._over is not over:
            for n, chs in over.items():
                it = self.items[n]
                for ch, v in chs.items():
                    if ch.startswith("key:") and ch[4:] in it.keys:
                        continue                                # 形狀鍵不影響姿態，由 verts() 依 over 計算
                    if ch not in MOVE:
                        raise KeyError(f"{n}.{ch}：情境測試只能覆寫位移、轉角與已有的形狀鍵")
                    if ch in it.drv:
                        it.drv[ch][1].mute = True
                    if len(ch) == 1:
                        k = "xyz".index(ch)
                        it.ob.location[k] = it.loc[k] + v * MM
                    else:
                        it.ob.rotation_euler["xyz".index(ch[1])] = math.radians(v)
                it.ob.update_tag()
            self._over = over
            self._stale()
        q = self._layer(names)
        if key != q[1]:
            for k, v in zip(PROP.values(), key):
                self.master[k] = v
            self.master.update_tag()
            q[0].update()
            q[1] = key

    def fk(self, state, names=None, over=None):
        """{物件: (R, t)} 世界姿態（吋），由 Blender 求值。"""
        self._set(state, over or {}, names)
        out = {}
        if names is None:
            obs = bpy.data.objects
            a = np.empty(16 * len(obs), np.float32)
            obs.foreach_get("matrix_world", a)
            a = a.reshape(-1, 4, 4).astype(float)
            for o, m in zip(obs, a):
                if o.name in self.items:
                    out[o.name] = (m[:3, :3].T, m[3, :3] / MM)
            return out
        for q in names:
            m = np.array(self.items[q].ob.matrix_world)
            out[q] = (m[:3, :3], m[:3, 3] / MM)
        return out

    def matrices(self, state, names):
        """names（同一個串列重複傳入時會記住順序）的世界矩陣：(R：N×3×3, t：N×3 吋)，一次取出，供逐格掃描使用。"""
        self._set(state, {})
        obs = bpy.data.objects
        a = np.empty(16 * len(obs), np.float32)
        obs.foreach_get("matrix_world", a)
        if getattr(self, "_rows", (None,))[0] is not names:
            at = {o.name: i for i, o in enumerate(obs)}
            self._rows = names, np.array([at[n] for n in names])
        m = a.reshape(-1, 4, 4)[self._rows[1]].astype(float)
        return m[:, :3, :3].transpose(0, 2, 1), m[:, 3, :3] / MM

    def _own(self, it):
        """自己有運動；拆解的位移與拆裝時才撐開的彈性夾不算。"""
        return any(c in MOVE or c.startswith("key:") and d[0] != "disasm" for c, d in it.drv.items())

    def bodies(self):
        out = {}
        for n, it in self.items.items():
            out[n] = n if self._own(it) else (out[it.parent] if it.parent else "GROUND")
        return out

    def moving(self):
        return {n for n, b in self.bodies().items() if b != "GROUND"}

    def cycle(self):
        """完整循環每一格的 [(格, 主控狀態)]。"""
        a, b = self.segments["cycle"]
        return [(f, self.frames[f]) for f in range(a, b + 1)]

    def verts(self, name, state, over=None):
        it = self.items[name]
        if not it.keys:
            return it.final.v
        v = it.final.v.copy()
        for k, co in it.keys.items():
            v += self.value(name, "key:" + k, state, over) * (co - it.final.v)
        return v

    def hidden(self, name, state):
        """Blender 的隱藏只作用在物件本身，不會傳給子物件。"""
        return self.value(name, "hide", state) > .5
