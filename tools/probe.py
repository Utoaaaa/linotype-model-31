"""沿一條線列出穿過的零件：查「照片上這裡有螺栓，模型的這個位置前後是什麼」很好用。

blender -b build/X/work.blend --python-exit-code 1 --python tools/probe.py -- "x,y,z>dx,dy,dz[:長度]" ["x,y,z>…" …]
座標單位吋；每一行是「進入–離開的距離（吋）　零件」，依距離排序。只看目前顯示的物件、目前的姿態。
"""
import sys

import bpy
import numpy as np
from mathutils import Vector

MM = 25.4
dg = bpy.context.evaluated_depsgraph_get()
sc = bpy.context.scene
for a in sys.argv[sys.argv.index("--") + 1:]:
    p, d = a.split(">")
    d, _, n = d.partition(":")
    o = np.array([float(c) for c in p.split(",")])
    d = np.array([float(c) for c in d.split(",")])
    d /= np.linalg.norm(d)
    L, t, hits = float(n or 12), 0.0, {}
    while t < L:
        ok, q, nrm, _, ob, _ = sc.ray_cast(dg, Vector((o + d * t) * MM), Vector(d), distance=(L - t) * MM)
        if not ok:
            break
        s = float((np.array(q) / MM - o) @ d)
        hits.setdefault(ob.name, []).append((s, float(np.dot(nrm, d)) < 0))
        t = max(s, t) + 1e-4
    print("──", a)
    for name, h in sorted(hits.items(), key=lambda q: q[1][0][0]):
        print("   ", "、".join(f"{'進' if i else '出'} {s:.3f}" for s, i in h), " ", name)
