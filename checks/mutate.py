"""故意破壞：在 .blend 的暫存副本上動一個手腳，另存新檔。由 checks/py_sabotage.py 呼叫，交付檔本身不會被改到。

blender -b <blend> --python-exit-code 1 --python checks/mutate.py -- --case X02 --out <新檔> --info <說明.json>
X01 改錯一種字模的齒形、X02 把一支連桿的網格拉長 2 mm、X03 把一件推進鄰件、X04 刪掉一個必要零件、CTRL 只縮短掃描範圍（X03 的對照組）。

分兩步：先用 Model() 量好要改什麼（它會在記憶體裡改動顯示狀態和主控曲線），再重新開啟原檔，只動那一處後存檔，
副本和原檔的差別就只有那個手腳。每一種都先確認「手腳真的動到了」，沒動到就直接當掉，不會假裝測過。
"""
import argparse
import json
import os
import sys

import bpy
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from checks.model import Model  # noqa: E402
from linotype import collide, geom as g, matrix, measure, params as P  # noqa: E402

MM = 25.4
CHANNEL = 61                # 示範行的 e 就在這一槽
LINK = "AS_ElevLink"        # 組字升降架連桿
GONE = "CA_Plunger"         # 泵柱塞
STRETCH = 2.0               # mm
FRAMES = 3                  # X03 與對照組只掃這幾格


# ── 量測：回傳 (說明, 應該被點名的零件, {物件名: 新網格；None＝刪除}) ────
def teeth(M):
    keep = list(P.teeth_of(CHANNEL))
    k = keep.index(True)
    keep[k] = False
    m = matrix.matrix_mesh(CHANNEL, keep=tuple(keep), text=False)
    n = [it for it in M.items.values() if it.part == "MG_Matrix" and int(it.props["channel"]) == CHANNEL]
    assert n and m.v.shape != n[0].final.v.shape, "齒形沒有改到"
    return f"第 {CHANNEL} 槽的 {len(n)} 個字模拿掉第 {k + 1} 齒", [f"第 {CHANNEL} 槽"], {it.name: m for it in n}


def link(M):
    it = M.items[M.by_part[LINK][0]]
    p = [np.asarray(j["p"], float) for j in M.joints for a, b in ((j["a"], j["b"]), (j["b"], j["a"])) if (q := M.find(a, b)) and q.name == it.name]
    p += [np.asarray(it.t, float) for d in M.aims if d["item"] == it.name]
    q = np.array([(x - it.t) @ it.R for x in p])
    i, j = max(((a, b) for a in range(len(q)) for b in range(a)), key=lambda c: np.linalg.norm(q[c[0]] - q[c[1]]))
    u = (q[i] - q[j]) / np.linalg.norm(q[i] - q[j])
    m = g.Mesh(it.final.v.copy(), it.final.f)
    far = (m.v - (q[i] + q[j]) / 2) @ u > 0
    m.v = m.v + far[:, None] * u * STRETCH / MM
    assert measure.bore(m.v, m.f, q[i])[0] * MM > 1.9, "孔沒有移動"
    return f"{it.name} 由兩銷之間拉長 {STRETCH} mm", [it.name], {it.name: m}


def push(M):
    """找一對沒有宣告接觸、彼此不動、相距 .2–12 mm 的實心件，把前者推進後者 4 mm。依名稱排序取第一對，每次都一樣。"""
    s = M.frames[M.segments["cycle"][0]]
    known = {frozenset(c[:2]) for c in M.contacts}
    still = [n for n, b in M.bodies().items() if b == "GROUND" and not M.items[n].empty and not M.hidden(n, s) and abs(g.signed_volume(M.items[n].final)) > 1.0]
    pose = M.fk(s, still)
    V = {n: M.items[n].final.v @ pose[n][0].T + pose[n][1] for n in still}
    lo, hi = {n: v.min(0) for n, v in V.items()}, {n: v.max(0) for n, v in V.items()}
    for a in sorted(still):
        for b in sorted(still):
            if a == b or {frozenset(q) for q in ((a, b), (M.items[a].part, M.items[b].part), (M.items[a].part, b), (a, M.items[b].part))} & known:
                continue
            gap = np.maximum(lo[b] - hi[a], lo[a] - hi[b])
            k = int(np.argmax(gap))
            if not .2 / MM < gap[k] < 12 / MM or np.sort(gap)[1] > -.4:         # 只在一個方向上分開，另外兩個方向要有重疊
                continue
            d = np.zeros(3)
            d[k] = (gap[k] + 4 / MM) * (1 if lo[b][k] > hi[a][k] else -1)
            m = g.Mesh(M.items[a].final.v.copy(), M.items[a].final.f)
            if not collide._tree(V[a] + d, m.f).overlap(collide._tree(V[b], M.items[b].final.f)):
                continue
            m.v = m.v + d @ pose[a][0]
            return f"把 {a} 推進 {b} 4 mm", [a, b], {a: m}
    raise AssertionError("找不到可以推的一對")


def drop(M):
    n = M.by_part[GONE][0]
    return f"刪除 {n}", [GONE], {n: None}


# ── 動手 ─────────────────────────────────────────────────────────
def apply(edits):
    for n, m in edits.items():
        ob = bpy.data.objects[n]
        if m is None:
            bpy.data.objects.remove(ob, do_unlink=True)
            assert n not in bpy.data.objects
            continue
        me = g.to_bmesh_data(m, ob.data.name + "_mut", MM)      # 只換這幾個物件的網格，其他共用原網格的物件不受影響
        for x in ob.data.materials:
            me.materials.append(x)
        ob.data = me


def trim():
    s = bpy.context.scene
    d = json.loads(s["segments"])
    a, b = d["cycle"]
    mid = (a + b) // 2
    d["cycle"] = [mid, mid + FRAMES - 1]
    s["segments"] = json.dumps(d)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    for k in ("case", "out", "info"):
        ap.add_argument("--" + k, required=True)
    a = ap.parse_args(sys.argv[sys.argv.index("--") + 1:])
    src = bpy.data.filepath
    text, names, edits = ("沒有破壞", [], {}) if a.case == "CTRL" else {"X01": teeth, "X02": link, "X03": push, "X04": drop}[a.case](Model())
    bpy.ops.wm.open_mainfile(filepath=src)
    apply(edits)
    if a.case in ("X03", "CTRL"):
        trim()
    bpy.ops.wm.save_as_mainfile(filepath=os.path.abspath(a.out), compress=False, copy=True)
    with open(a.info, "w", encoding="utf-8") as f:
        json.dump({"text": text, "names": names}, f, ensure_ascii=False)
    print("[mutate]", a.case, text)
