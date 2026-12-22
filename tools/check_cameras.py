"""照片標定相機的往返檢查：3D 點經 Blender 相機投影，與標定公式的像素差必須 < 2 px。

blender -b --factory-startup --python-exit-code 1 --python tools/check_cameras.py
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import bpy  # noqa: E402
from bpy_extras.object_utils import world_to_camera_view  # noqa: E402
from mathutils import Vector  # noqa: E402

from linotype import render, scene  # noqa: E402

scene.reset()
PTS = [(40.73, 10.90, 72.43), (35.6, -5.04, 37.04), (29.71, -20.31, 33.89), (26.92, -24.93, 24.19),
       (-14.75, 13.75, 0), (26.5, -16.375, 0), (34.88, 2.80, 54.5), (-4.7, -20.9, 34.72), (14, 10.40, 20.80)]
worst = 0
s = bpy.context.scene
for n, p in render.PHOTO.items():
    ob, (W, H) = render.photo_camera(n)
    s.render.resolution_x, s.render.resolution_y = W, H
    bpy.context.view_layer.update()
    for X, Y, Z in PTS:
        if p["view"] == "front":
            k = p["f"] / (Y - p["loc"][1])
            u, v = p["pp"][0] + (X - p["loc"][0]) * k, p["pp"][1] + (p["loc"][2] - Z) * k
        else:
            k = p["f"] / (p["loc"][0] - X)
            u, v = p["pp"][0] + (Y - p["loc"][1]) * k, p["pp"][1] + (p["loc"][2] - Z) * k
        c = world_to_camera_view(s, ob, Vector((X, Y, Z)) * 25.4)
        d = max(abs(c.x * W - u), abs((1 - c.y) * H - v))
        worst = max(worst, d)
print("max reprojection error %.4f px" % worst)
sys.exit(0 if worst < 2 else 1)
