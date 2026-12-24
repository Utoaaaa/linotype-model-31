"""把 Asm 寫成 Blender 場景：共用網格、父子關係、主控變數與查表驅動。"""
import json
import math

import bpy
import numpy as np
from mathutils import Matrix

from . import geom as g
from .asm import GROUPS

MM = 25.4
MASTER = "MASTER"
PROP = {"cam": "cam_deg", "kbd": "kbd_s", "dist": "dist_s", "drive": "drive_s", "disasm": "disasm"}
DESC = {"cam_deg": "主凸輪角（度）：驅動傳送、齊行、鑄造、推出、移轉、回收",
        "kbd_s": "鍵盤組字流程時間（秒）",
        "dist_s": "分類歸位流程時間（秒）",
        "drive_s": "連續運轉時間（秒）：馬達、中間軸、皮帶",
        "disasm": "拆解進度（0＝組裝完成，1＝全部拆開）"}


def reset():
    bpy.ops.wm.read_factory_settings(use_empty=True)
    s = bpy.context.scene
    s.name = "Linotype_Model_31"
    s.unit_settings.system = "METRIC"
    s.unit_settings.scale_length = 0.001
    s.unit_settings.length_unit = "MILLIMETERS"
    s.render.fps = 24
    return s


def master():
    s = bpy.context.scene
    ob = bpy.data.objects.get(MASTER)
    if ob:
        return ob
    ob = bpy.data.objects.new(MASTER, None)
    c = bpy.data.collections.new("00_Master")
    s.collection.children.link(c)
    c.objects.link(ob)
    ob.empty_display_type = "SPHERE"
    ob.empty_display_size = 60
    ob.location = (0, 0, 2150)
    for k, d in DESC.items():
        ob[k] = 0.0
        ob.id_properties_ui(k).update(description=d, soft_min=0.0, soft_max=360.0 if k == "cam_deg" else 60.0)
    return ob


# 驅動曲線的橫軸＝主控值 × 這個倍數。Blender 會合併橫軸距離小於 .01 的關鍵點、並把 .0001 之內的位置吸附到關鍵點上；
# 以秒為單位時，鍵盤凸輪這類快動作（節點間距 .0025 秒）會被合併掉大半，所以放大到 1e-4 秒、1e-3 度為一單位。
XK = {"cam_deg": 1000, "kbd_s": 10000, "dist_s": 10000, "drive_s": 10000, "disasm": 10000}


def set_fcurve(fc, curve, scale, offset, k=1):
    """把 Curve 寫進 F-curve（自由握把＝精確 Hermite）。k：橫軸倍數。"""
    while fc.modifiers:
        fc.modifiers.remove(fc.modifiers[0])
    x = curve.x * k
    scale_s = scale / k
    y = curve.y * scale + offset
    n = len(x)
    kp = fc.keyframe_points
    if len(kp):
        kp.clear()
    kp.add(n)
    co = np.empty(2 * n)
    co[0::2], co[1::2] = x, y
    h = np.diff(x)
    hl = np.concatenate([[h[0] if n > 1 else 1.0], h]) / 3
    hr = np.concatenate([h, [h[-1] if n > 1 else 1.0]]) / 3
    L, R = np.empty(2 * n), np.empty(2 * n)
    L[0::2], L[1::2] = x - hl, y - curve.sl * scale_s * hl
    R[0::2], R[1::2] = x + hr, y + curve.sr * scale_s * hr
    kp.foreach_set("co", co)
    free = np.zeros(n, np.int32)
    for a in ("handle_left_type", "handle_right_type"):
        kp.foreach_set(a, free)
    kp.foreach_set("interpolation", np.full(n, 2, np.int32))
    kp.foreach_set("handle_left", L)
    kp.foreach_set("handle_right", R)
    fc.extrapolation = "LINEAR" if curve.extend is True else "CONSTANT"
    if curve.extend == "cycle":                 # 週期動作：重複並累加頭尾的差；checks/model.py 只接受這一種修改器
        md = fc.modifiers.new("CYCLES")
        md.mode_before = md.mode_after = "REPEAT_OFFSET"
    fc.update()
    if len(kp) != n:
        raise ValueError(f"Blender 把 {n} 個關鍵點合併成 {len(kp)} 個：節點間距太小（{h.min() / k:.2e}）")
    kp.foreach_set("handle_left", L)
    kp.foreach_set("handle_right", R)


def add_driver(idb, path, index, prop, curve, scale=1.0, offset=0.0):
    """由 MASTER 的主控屬性驅動。運算式只有「m*倍數」，屬於 Blender 的簡單運算式，不需要允許執行 Python。"""
    fc = idb.driver_add(path, index) if index is not None else idb.driver_add(path)
    d = fc.driver
    d.type = "SCRIPTED"
    v = d.variables.new()
    v.name = "m"
    v.type = "SINGLE_PROP"
    v.targets[0].id = bpy.data.objects[MASTER]
    v.targets[0].data_path = f'["{prop}"]'
    d.expression = f"m*{XK[prop]}"
    set_fcurve(fc, curve, scale, offset, XK[prop])
    return fc


def weighted_normals(me):
    """以面積加權的自訂法向，避免大平面被小倒角帶歪。"""
    ob = bpy.data.objects.new("tmp", me)
    bpy.context.scene.collection.objects.link(ob)
    md = ob.modifiers.new("wn", "WEIGHTED_NORMAL")
    md.mode = "FACE_AREA"
    md.weight = 80
    md.keep_sharp = True
    dg = bpy.context.evaluated_depsgraph_get()
    out = bpy.data.meshes.new_from_object(ob.evaluated_get(dg), preserve_all_data_layers=True, depsgraph=dg)
    name = me.name
    bpy.data.objects.remove(ob)
    bpy.data.meshes.remove(me)
    out.name = name
    return out


def flat_normals(me, edge=28.0, area=.25):
    """鑄件上的大平面用平面本身的法向。圓角的法向會沿著大三角形內插進平面，加工面看起來像矮金字塔。
    平面與相鄰小面的夾角小於 edge 度視為相切的圓角（共用平面法向，明暗接順），大於的是加工切出來的邊（銳邊）。area：平方吋。"""
    nf, nl = len(me.polygons), len(me.loops)

    def get(col, attr, n, w=1, dt=np.float64):
        a = np.empty(n * w, dt)
        col.foreach_get(attr, a)
        return a.reshape(n, w) if w > 1 else a
    fn, fa = get(me.polygons, "normal", nf, 3), get(me.polygons, "area", nf)
    lf = np.repeat(np.arange(nf), get(me.polygons, "loop_total", nf, dt=np.int32))
    lv, le = get(me.loops, "vertex_index", nl, dt=np.int32), get(me.loops, "edge_index", nl, dt=np.int32)
    o = np.argsort(le, kind="stable")
    two = np.nonzero(np.bincount(le, minlength=len(me.edges)) == 2)[0]
    first = np.searchsorted(le[o], two)
    a, b = lf[o[first]], lf[o[first + 1]]
    c = (fn[a] * fn[b]).sum(1)
    j = c > math.cos(math.radians(.6))
    lab = np.arange(nf)
    while True:                                         # 共面相連的面歸成一區
        x, y = lab[a[j]], lab[b[j]]
        if (x == y).all():
            break
        m = np.minimum(x, y)
        np.minimum.at(lab, x, m)
        np.minimum.at(lab, y, m)
        while (lab[lab] != lab).any():
            lab = lab[lab]
    A = np.bincount(lab, fa, nf)
    N = np.stack([np.bincount(lab, fa * fn[:, k], nf) for k in range(3)], 1)
    N /= np.maximum(np.linalg.norm(N, axis=1), 1e-12)[:, None]
    low = np.ones(nf)
    np.minimum.at(low, lab, (fn * N[lab]).sum(1))
    big = (A > area * 645.16) & (low > math.cos(math.radians(1.2)))     # 緩緩彎過去的面會連成一區，但各處法向差很多，不算平面
    # 緩彎的鑄面減面後剩下大三角形，每片自成一「平面」：周界有三成以上和另一片寬面（不是圓角的細條）以小角度相接，就是曲面上的小面
    ev, co = get(me.edges, "vertices", len(me.edges), 2, np.int32)[two], get(me.vertices, "co", len(me.vertices), 3)
    L = np.linalg.norm(co[ev[:, 0]] - co[ev[:, 1]], axis=1)
    out = lab[a] != lab[b]
    la, lb, L = lab[a][out], lab[b][out], L[out]
    rim = np.bincount(la, L, nf) + np.bincount(lb, L, nf)
    wide = 2 * A > .12 * 25.4 * rim
    near = (N[la] * N[lb]).sum(1) > math.cos(math.radians(14))
    soft = np.bincount(la, L * (near & wide[lb]), nf) + np.bincount(lb, L * (near & wide[la]), nf)
    big &= soft < .3 * rim
    flat = big[lab]
    if not flat.any():
        return
    lim = math.cos(math.radians(edge))
    sharp = np.empty(len(me.edges), bool)
    me.edges.foreach_get("use_edge_sharp", sharp)
    sharp[two[(flat[a] | flat[b]) & (lab[a] != lab[b]) & (c < lim)]] = True
    me.edges.foreach_set("use_edge_sharp", sharp)
    me.update()
    cn = get(me.corner_normals, "vector", nl, 3)
    f = np.nonzero(flat[lf])[0]
    own = np.full(len(me.vertices), -1)
    f = f[np.argsort(A[lab[lf[f]]], kind="stable")]
    own[lv[f]] = lab[lf[f]]                             # 每個頂點碰到的最大平面
    q = own[lv]
    ok = (q >= 0) & ~flat[lf]
    ok[ok] = ((fn[lf[ok]] * N[q[ok]]).sum(1) > lim) & ((cn[ok] * N[q[ok]]).sum(1) > lim)
    cn[ok] = N[q[ok]]
    cn[f] = N[lab[lf[f]]]
    me.normals_split_custom_set(cn)


def same_keys(a, b):
    """兩件的形狀鍵與驅動曲線都相同（1e-6 吋）才可以共用網格：形狀鍵的值存在網格上，不在物件上。"""
    if list(a.keys) != list(b.keys):
        return False
    for k in a.keys:
        da, db = a.drv.get("key:" + k), b.drv.get("key:" + k)
        if not np.allclose(a.keys[k], b.keys[k], atol=1e-6, rtol=0) or (da is None) != (db is None):
            return False
        if da is None:
            continue
        x = np.union1d(da[1].x, db[1].x)
        x = np.union1d(x, (x[1:] + x[:-1]) / 2)
        if da[0] != db[0] or max(abs(da[1](q) - db[1](q)) for q in x) > 1e-6:
            return False
    return True


def export(A, materials):
    """建立全部物件。materials(name) 回傳 bpy 材質。"""
    A.link()
    s = bpy.context.scene
    master()
    tx = bpy.data.texts.new("asm_meta.json")
    tx.write(json.dumps(A.meta(), ensure_ascii=False))
    s["note_molten_metal"] = "熔鉛流動為示意：液面與流道內的熔鉛只依柱塞位置顯示，不是流體模擬；凝固以鉛條出現表示。"
    cols = {}
    for n in GROUPS:
        c = bpy.data.collections.new(n)
        s.collection.children.link(c)
        cols[n] = c
    hc = bpy.data.collections.new("99_Tracks")
    s.collection.children.link(hc)
    cache, keyed = {}, {}
    made = {}
    for it in A.items.values():
        new = False
        if it.empty:
            ob = bpy.data.objects.new(it.name, None)
            ob.empty_display_size = 5
            hc.objects.link(ob)
        else:
            key = (g.mesh_hash(it.final), tuple(it.mats), it.smooth, bool(it.keys))
            if it.keys:
                twin = next((q for q in keyed.get(key, ()) if same_keys(A.items[q], it)), None)
                key += (twin or it.name,)
                keyed.setdefault(key[:4], []).append(it.name)
            me = cache.get(key)
            new = me is None
            if new:
                me = g.to_bmesh_data(it.final, it.name, MM)
                for m in it.mats:
                    me.materials.append(materials(m))
                me.shade_smooth()
                me.set_sharp_from_angle(angle=math.radians(it.smooth))
                if not it.keys and not it.cast:         # 鑄件由距離場取面、大小不一；依面積加權會讓圓角的法向忽左忽右，反光起波浪
                    me = weighted_normals(me)
                elif it.cast and not it.keys:
                    flat_normals(me)
                cache[key] = me
            ob = bpy.data.objects.new(it.name, me)
            cols[it.group].objects.link(ob)
            ob["part"] = it.part
            row = A.bom.get(it.part)
            if row:
                ob["bom_id"] = row["編號"]
                ob["grade"] = row["可信度"]
            for k, v in it.props.items():
                ob[k] = v
            if it.keys and new:
                ob.shape_key_add(name="Basis")
                for k, co in it.keys.items():
                    kb = ob.shape_key_add(name=k)
                    kb.data.foreach_set("co", (co * MM).ravel())
                    kb.slider_min, kb.slider_max = -10, 10
                    kb.value = 0.0                      # 新形狀鍵的預設值是 1；沒有驅動的（拆裝時才撐開的）必須停在 0
        made[it.name] = ob
        if it.parent:
            p = A.items[it.parent]
            ob.parent = made[it.parent]
            Rl, tl = p.R.T @ it.R, p.R.T @ (it.t - p.t)
        else:
            Rl, tl = it.R, it.t
        loc = tl * MM
        ob.location = loc
        ob.rotation_mode = "XYZ"
        ob.delta_rotation_euler = Matrix(Rl.tolist()).to_euler("XYZ")
        for ch, (ms, c) in it.drv.items():
            pr = PROP[ms]
            if ch in "xyz":
                k = "xyz".index(ch)
                add_driver(ob, "location", k, pr, c, MM, loc[k])
            elif ch in ("rx", "ry", "rz"):
                add_driver(ob, "rotation_euler", "xyz".index(ch[1]), pr, c, math.pi / 180)
            elif ch == "hide":
                add_driver(ob, "hide_render", None, pr, c)
                add_driver(ob, "hide_viewport", None, pr, c)
            elif ch.startswith("key:") and new:
                kb = ob.data.shape_keys.key_blocks[ch[4:]]
                add_driver(ob.data.shape_keys, f'key_blocks["{kb.name}"].value', None, pr, c)
        for k, c in enumerate(getattr(A, "dis", {}).get(it.name, ())):          # 拆解位移（linotype/whole.py），與運轉的位移分開放
            if c is not None:
                add_driver(ob, "delta_location", k, PROP["disasm"], c, MM)
    bpy.context.view_layer.update()
    return made


def set_state(**kw):
    """直接指定主控值（算圖、檢查用）。時間軸會在求值時蓋掉手動值，所以先在記憶體中拿掉；不影響磁碟上的檔案。"""
    ob = bpy.data.objects[MASTER]
    if ob.animation_data and ob.animation_data.action:
        ob.animation_data.action = None
    for k, v in kw.items():
        ob[PROP.get(k, k)] = float(v)
    ob.update_tag()
    bpy.context.view_layer.update()


TEARDOWN = (1.0, 90.0, 4.0, 50.0, 1.0)      # 拆解段（秒）：停、拆開、停、裝回、停


def timeline(teardown=False):
    """示範流程的時間軸：整個檔案只有 MASTER 有時間關鍵影格，其他物件都由主控變數驅動。

    各主控對影片時間都是直線，只在起訖點打關鍵影格。第 1 格＝0 秒；區段名稱與格數記在場景屬性 segments。
    teardown：示範流程之後接「拆開 → 裝回」與「裝回後再跑一遍同樣的流程」。
    """
    from . import demo
    s, sc, ob = demo.schedule(), bpy.context.scene, bpy.data.objects[MASTER]
    fps = sc.render.fps
    keys = {"kbd_s": [(demo.T_KBD0, 0.0), (demo.T_KBD0 + s["kbd_end"], s["kbd_end"])],
            "cam_deg": [(s["cam0"], 0.0), (s["cam0"] + demo.CYCLE_S, 360.0)],
            "dist_s": [(s["dist0"], 0.0), (s["dist0"] + s["dist_end"], s["dist_end"])],
            "drive_s": [(0.0, 0.0), (s["end"], s["end"])]}
    seg = {"cycle": [1, 1 + math.ceil(s["end"] * fps)]}
    if teardown:
        a, b, c, d, e = (round(q * fps) for q in TEARDOWN)
        f0 = seg["cycle"][1] + 1
        f1 = f0 + a + b + c + d + e
        seg.update(teardown=[f0, f1], open=[f0 + a + b, f0 + a + b + c], again=[f1 + 1, f1 + seg["cycle"][1]])
        sec = lambda f: (f - 1) / fps
        keys["disasm"] = [(sec(f0 + a), 0.0), (sec(f0 + a + b), 1.0), (sec(f0 + a + b + c), 1.0), (sec(f0 + a + b + c + d), 0.0)]
        for p in ("kbd_s", "cam_deg", "dist_s", "drive_s"):          # 第一遍的最後一格保持終值，下一格回到起點
            q = keys[p]
            keys[p] = q + [(sec(f0 - 1), q[-1][1]), (sec(f0), 0.0)] + [(t + sec(f1 + 1), v) for t, v in q]
    for p, pts in keys.items():
        for t, v in pts:
            ob[p] = float(v)
            # 格數以單精度存放：對齊到 1/1024 格，第二遍（四千多格之後）的捨入才會和第一遍完全相同
            ob.keyframe_insert(f'["{p}"]', frame=round((1 + t * fps) * 1024) / 1024)
    ac = ob.animation_data.action
    ac.name = "Timeline"
    for ly in ac.layers:
        for st in ly.strips:
            for bag in st.channelbags:
                for fc in bag.fcurves:
                    for kp in fc.keyframe_points:
                        kp.interpolation = "LINEAR"
                    fc.extrapolation = "CONSTANT"
    last = max(b for _, b in seg.values())
    sc.frame_start, sc.frame_end = 1, last
    for t, name in ((demo.T_KBD0, "鍵盤組字"), (demo.T_KBD0 + s["del0"], "傳送"), (s["cam0"], "鑄造循環"), (s["dist0"], "分類歸位")):
        sc.timeline_markers.new(name, frame=round(1 + t * fps))
    for k, name in (("teardown", "拆解"), ("open", "全部拆開"), ("again", "裝回後再運轉")):
        if k in seg:
            sc.timeline_markers.new(name, frame=seg[k][0])
    sc["segments"] = json.dumps(seg)
    sc.frame_set(1)
    return last
