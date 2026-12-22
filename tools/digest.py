"""模型指紋：每個物件的網格、正常位置、動作各一個雜湊，另有每個機構合計。重建兩次比對、照片比對的圖是否過期都用它。

blender -b <檔案.blend> --python-exit-code 1 --python tools/digest.py -- out.json [--pose]
輸出 {"mechanism": {"01": …}, "objects": {名稱: [網格, 正常位置, 動作]}}。--pose 才會取樣動作（較慢），否則第三個是空字串。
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
    return {"mechanism": {g: _sha(*sorted(v)) for g, v in sorted(group.items())}, "objects": out}


if __name__ == "__main__":
    a = sys.argv[sys.argv.index("--") + 1:]
    r = digest("--pose" in a)
    with open(a[0], "w", encoding="utf-8") as f:
        json.dump(r, f, ensure_ascii=False)
    print(len(r["objects"]), "件", r["mechanism"])
