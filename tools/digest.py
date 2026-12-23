"""模型指紋：每個物件的網格、正常位置、動作各一個雜湊，另有每個機構合計。重建兩次比對、照片比對的圖是否過期都用它。

blender -b <檔案.blend> --python-exit-code 1 --python tools/digest.py -- out.json [--pose]
輸出 {"mechanism": {"01": …}, "objects": {名稱: [網格, 正常位置, 動作]}, "motion": …, "look": …}。
--pose 才會取樣動作（較慢），否則每件的第三個與 motion 是空字串。look＝材質、背景與燈光；影片與靜態圖用它判斷是否過期。
"""
import hashlib
import json
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

import bpy
import numpy as np


def _sha(*parts):
    h = hashlib.sha256()
    for p in parts:
        h.update(p if isinstance(p, bytes) else str(p).encode())
        h.update(b"|")
    return h.hexdigest()[:20]


def mesh_hash(me):
    v = np.empty(3 * len(me.vertices), np.float32)
    me.vertices.foreach_get("co", v)
    li = np.empty(len(me.loops), np.int32)
    me.loops.foreach_get("vertex_index", li)
    st = np.empty(len(me.polygons), np.int32)
    me.polygons.foreach_get("loop_start", st)
    mi = np.empty(len(me.polygons), np.int32)
    me.polygons.foreach_get("material_index", mi)
    keys = b""
    if me.shape_keys:
        for kb in me.shape_keys.key_blocks:
            q = np.empty(3 * len(me.vertices), np.float32)
            kb.data.foreach_get("co", q)
            keys += kb.name.encode() + q.tobytes()
    return _sha(v.tobytes(), li.tobytes(), st.tobytes(), mi.tobytes(), ",".join(m.name if m else "" for m in me.materials), keys)


def digest(pose=False):
    """目前開啟的檔案的指紋。正常位置取自 asm_meta 的 home（主控全為 0 時不在正常位置的物件），其餘取 matrix_world。"""
    from checks.model import Model
    M = Model()
    seen, out, group = {}, {}, {}
    move = {n: hashlib.sha256() for n in M.items} if pose else {}
    if pose:
        fr = M.cycle()
        for f, s in fr[::12] + [fr[-1]]:
            for n, (R, t) in M.fk(s).items():
                move[n].update(np.float32(R).tobytes() + np.float32(t).tobytes())
    for n, it in M.items.items():
        me = it.ob.data if it.ob.type == "MESH" else None
        if me is not None and me.name not in seen:
            seen[me.name] = mesh_hash(me)
        h = seen[me.name] if me is not None else ""
        p = _sha(np.float32(it.R).tobytes(), np.float32(it.t).tobytes(), it.parent or "")
        out[n] = [h, p, move[n].hexdigest()[:20] if pose else ""]
        group.setdefault(it.group[:2], []).append(f"{n}:{h}:{p}")
    return {"mechanism": {g: _sha(*sorted(v)) for g, v in sorted(group.items())}, "objects": out,
            "motion": _sha(*(f"{n}:{q[2]}" for n, q in sorted(out.items()))) if pose else "", "look": look()}


def look():
    """外觀指紋：有在用的材質（節點、數值、連線）、世界背景與燈光。"""
    val = lambda q: tuple(round(float(x), 5) for x in q) if hasattr(q, "__len__") and not isinstance(q, str) else round(float(q), 5) if isinstance(q, (int, float)) else str(q)

    def tree(t):
        out = []
        for n in sorted(t.nodes, key=lambda n: n.name):
            if n.bl_idname in ("NodeFrame", "NodeReroute"):
                continue
            own = [f"{p.identifier}={val(getattr(n, p.identifier))}" for p in n.bl_rna.properties
                   if p.type in ("ENUM", "FLOAT", "INT", "BOOLEAN", "STRING") and not p.is_readonly and p.identifier not in SKIP]
            ramp = getattr(n, "color_ramp", None)
            own += [f"{val(e.position)}{val(e.color)}" for e in ramp.elements] if ramp else []
            sub = tree(n.node_tree) if getattr(n, "node_tree", None) else ""
            out.append(repr((n.bl_idname, n.name, own, [(i.identifier, val(i.default_value)) for i in n.inputs if hasattr(i, "default_value")], sub)))
        out += sorted(f"{k.from_node.name}.{k.from_socket.identifier}>{k.to_node.name}.{k.to_socket.identifier}" for k in t.links)
        return _sha(*out)
    q = [f"{m.name}:{tree(m.node_tree) if m.node_tree else ''}" for m in sorted(bpy.data.materials, key=lambda m: m.name) if m.users]
    s = bpy.context.scene
    if s.world and s.world.node_tree:
        q.append("world:" + tree(s.world.node_tree))
    for ob in sorted((o for o in s.objects if o.type == "LIGHT"), key=lambda o: o.name):
        d = ob.data
        q.append(repr((ob.name, [val(r) for r in ob.matrix_world], d.type, val(d.energy), val(d.color), [val(getattr(d, k)) for k in ("size", "size_y", "angle", "shadow_soft_size", "spot_size") if hasattr(d, k)])))
    return _sha(*q)


SKIP = {"name", "label", "location", "location_absolute", "width", "height", "width_hidden", "select", "show_options", "show_preview", "hide", "mute", "show_texture", "use_custom_color",
        "color", "color_tag", "bl_idname", "bl_label", "bl_description", "bl_icon", "bl_static_type", "bl_width_default", "bl_width_min", "bl_width_max", "bl_height_default",
        "bl_height_min", "bl_height_max", "warning_propagation", "parent_index", "is_active_output"}


if __name__ == "__main__":
    a = sys.argv[sys.argv.index("--") + 1:]
    r = digest("--pose" in a)
    with open(a[0], "w", encoding="utf-8") as f:
        json.dump(r, f, ensure_ascii=False)
    print(len(r["objects"]), "件", r["mechanism"])
