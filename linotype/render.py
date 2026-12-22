"""相機、快速灰模算圖與照片標定相機。"""
import json
import math
import os

import bpy
import numpy as np
from mathutils import Matrix, Vector

from . import params as P

MM = 25.4


def _photos():
    """照片相機（tools/photo3d.py、photo_hi.py 解算）：photo_front／left／right＝博物館三張、photo_h49＝LINE49 正面、photo_h<n>＝EP31 圖 n（原掃描）；l49、f6、f9、f11、f12 是舊的壓縮版。"""
    with open(os.path.join(P.ROOT, "verification", "photo3d.json"), encoding="utf-8") as fh:
        d = json.load(fh)["cameras"]
    out = {}
    for k, c in d.items():
        r, dn, fw = (np.array(a) for a in c["axes"])
        out["photo_" + k] = dict(img=c["img"], W=c["size"][0], H=c["size"][1], f=c["f"], pp=c["pp"], loc=P.plan(*c["loc"]), axes=(r, -dn, -fw))
    return out


PHOTO = _photos()
AXES = {  # 相機座標的 X、Y、Z（朝後）在世界中的方向
    "front": ((1, 0, 0), (0, 0, 1), (0, -1, 0)),
    "back": ((-1, 0, 0), (0, 0, 1), (0, 1, 0)),
    "left": ((0, -1, 0), (0, 0, 1), (-1, 0, 0)),
    "right": ((0, 1, 0), (0, 0, 1), (1, 0, 0)),
    "top": ((1, 0, 0), (0, 1, 0), (0, 0, 1)),
}


def _cam(name):
    cu = bpy.data.cameras.get(name) or bpy.data.cameras.new(name)
    ob = bpy.data.objects.get(name) or bpy.data.objects.new(name, cu)
    col = bpy.data.collections.get("12_Cameras")
    if col is None:
        col = bpy.data.collections.new("12_Cameras")
        bpy.context.scene.collection.children.link(col)
    if ob.name not in col.objects:
        col.objects.link(ob)
    cu.clip_start, cu.clip_end = 10, 60000
    return ob


def _place(ob, axes, loc_in):
    R = Matrix([[axes[c][r] for c in range(3)] for r in range(3)])
    ob.matrix_world = Matrix.Translation(Vector(loc_in) * MM) @ R.to_4x4()


def photo_camera(name):
    p = PHOTO[name]
    ob = _cam(name)
    cu = ob.data
    cu.type = "PERSP"
    cu.sensor_fit = "HORIZONTAL"
    cu.sensor_width = 36
    cu.lens = p["f"] * 36 / p["W"]
    cu.shift_x = (p["W"] / 2 - p["pp"][0]) / p["W"]
    cu.shift_y = (p["pp"][1] - p["H"] / 2) / p["W"]
    _place(ob, p["axes"], p["loc"])
    return ob, (p["W"], p["H"])


def ortho_camera(name, view, center, size):
    ob = _cam(name)
    cu = ob.data
    cu.type = "ORTHO"
    cu.ortho_scale = size * MM
    d = np.array(AXES[view][2], float) * 200
    _place(ob, AXES[view], np.array(center, float) + d)
    return ob


def look(name, eye, target, lens=50, up=(0, 0, 1), roll=0):
    """透視相機（吋）。"""
    ob = _cam(name)
    cu = ob.data
    cu.type = "PERSP"
    cu.lens = lens
    cu.shift_x = cu.shift_y = 0
    e, t = np.array(eye, float), np.array(target, float)
    z = (e - t) / np.linalg.norm(e - t)
    x = np.cross(up, z)
    if np.linalg.norm(x) < 1e-6:
        x = np.array([1.0, 0, 0])
    x /= np.linalg.norm(x)
    y = np.cross(z, x)
    _place(ob, (x, y, z), e)
    return ob


C0 = (9.0, 0.0, 40.0)
STD = {
    "front": lambda: look("front", (8, -190, 44), (8, 0, 40), 80),
    "back": lambda: look("back", (8, 190, 46), (8, 0, 40), 80),
    "left": lambda: look("left", (-190, 0, 46), (0, 0, 40), 80),
    "right": lambda: look("right", (210, 0, 46), (0, 0, 40), 80),
    "top": lambda: look("top", (9, 0, 270), (9, 0.001, 0), 95, up=(0, 1, 0)),
    "iso_front": lambda: look("iso_front", (-95, -150, 86), (9, 0, 39), 72),
    "iso_back": lambda: look("iso_back", (120, 140, 92), (9, 0, 39), 72),
}


def workbench(res=(1100, 1400), cavity=True, bg=(0.93, 0.92, 0.89)):
    s = bpy.context.scene
    s.render.engine = "BLENDER_WORKBENCH"
    d = s.display
    d.render_aa = "8"
    sh = d.shading
    sh.light = "STUDIO"
    sh.color_type = "MATERIAL"
    sh.show_cavity = cavity
    sh.cavity_type = "BOTH"
    sh.show_shadows = True
    sh.shadow_intensity = 0.35
    d.light_direction = (-0.45, -0.55, 0.70)
    s.render.resolution_x, s.render.resolution_y = res
    s.render.resolution_percentage = 100
    s.render.film_transparent = False
    w = s.world or bpy.data.worlds.new("World")
    s.world = w
    sh.background_type = "WORLD"
    w.color = bg
    s.view_settings.view_transform = "Standard"


def shoot(cam, path, res=None, fmt="JPEG"):
    s = bpy.context.scene
    s.camera = cam
    if res:
        s.render.resolution_x, s.render.resolution_y = res
    s.render.image_settings.file_format = fmt
    if fmt == "JPEG":
        s.render.image_settings.quality = 88
    s.render.filepath = os.path.abspath(path)
    os.makedirs(os.path.dirname(s.render.filepath), exist_ok=True)
    bpy.ops.render.render(write_still=True)


def only(groups=None, parts=None, hide=()):
    """只顯示指定機構或零件（算圖用）。"""
    for ob in bpy.data.objects:
        if ob.type != "MESH":
            continue
        g_ok = groups is None or any(c.name[:2] in groups for c in ob.users_collection)
        p_ok = parts is None or ob.get("part") in parts
        ob.hide_render = not (g_ok and p_ok) or ob.get("part") in hide


def bounds(names):
    lo, hi = np.full(3, 1e9), np.full(3, -1e9)
    for n in names:
        ob = bpy.data.objects[n]
        for c in ob.bound_box:
            w = np.array(ob.matrix_world @ Vector(c)) / MM
            lo, hi = np.minimum(lo, w), np.maximum(hi, w)
    return lo, hi


def frame_view(name, names, direction=(-0.6, -1, 0.5), lens=70, pad=1.1, aspect=1.0):
    """自動對準一組物件的透視相機。"""
    lo, hi = bounds(names)
    c = (lo + hi) / 2
    r = float(np.linalg.norm(hi - lo)) / 2 * pad
    d = np.array(direction, float)
    d /= np.linalg.norm(d)
    fov = 2 * math.atan(18 / lens)
    dist = r / math.sin(fov / 2) * max(1.0, 1 / aspect)
    return look(name, c + d * dist, c, lens)
