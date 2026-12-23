"""照片標定相機的往返檢查：3D 點經 Blender 相機投影，與標定公式的像素差必須 < 2 px。

blender -b --factory-startup --python-exit-code 1 --python tools/check_cameras.py
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import bpy  # noqa: E402
from bpy_extras.object_utils import world_to_camera_view  # noqa: E402
from mathutils import Vector  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import photo_xyz  # noqa: E402
from linotype import render, scene  # noqa: E402

scene.reset()
PTS = [(40.73, 10.90, 72.43), (35.6, -5.04, 37.04), (29.71, -20.31, 33.89), (26.92, -24.93, 24.19),
       (-14.75, 13.75, 0), (26.5, -16.375, 0), (34.88, 2.80, 54.5), (-4.7, -20.9, 34.72), (14, 10.40, 20.80)]
worst = 0
s = bpy.context.scene
n_pt = 0
for n in render.PHOTO:
    ob, (W, H) = render.photo_camera(n)
    s.render.resolution_x, s.render.resolution_y = W, H
    bpy.context.view_layer.update()
    err = 0
    for q in PTS:
        (u, v), k = photo_xyz.pixel(n.removeprefix("photo_"), q)
        if k <= 0:                      # 在相機後面的點不比
            continue
        c = world_to_camera_view(s, ob, Vector(q) * 25.4)
        err = max(err, abs(c.x * W - u), abs((1 - c.y) * H - v))
        n_pt += 1
    print("%-6s %.4f px" % (n, err))
    worst = max(worst, err)
print("max reprojection error %.4f px（%d 台相機、%d 點）" % (worst, len(render.PHOTO), n_pt))
sys.exit(0 if worst < 2 and n_pt >= 5 * len(render.PHOTO) else 1)
