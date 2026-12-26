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
    "front": lambda: look("front", (12, -205, 42), (12, 0, 37.5), 74),
    "back": lambda: look("back", (12, 205, 44), (12, 0, 37.5), 74),
    "left": lambda: look("left", (-205, 1, 44), (0, 1, 37.5), 74),
    "right": lambda: look("right", (225, 1, 44), (0, 1, 37.5), 74),
    "top": lambda: look("top", (11, 1, 270), (11, 1.001, 0), 95, up=(0, 1, 0)),
    "iso_front": lambda: look("iso_front", (-95, -150, 86), (10, 0, 37.5), 64),
    "iso_back": lambda: look("iso_back", (120, 140, 92), (11, 0, 37), 64),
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


def _sun(name, energy, angle):
    ob = bpy.data.objects.get(name)
    if ob is None:
        ob = bpy.data.objects.new(name, bpy.data.lights.new(name, "SUN"))
        col = bpy.data.collections.get("13_Lights")
        if col is None:
            col = bpy.data.collections.new("13_Lights")
            bpy.context.scene.collection.children.link(col)
        col.objects.link(ob)
    ob.data.energy, ob.data.angle = energy, math.radians(angle)
    ob.data.shadow_maximum_resolution = .5              # 場景單位是公釐；預設值細到會塞爆陰影圖
    return ob


def _aim(ob, d):
    """平行光的方向：d 指向光源（世界座標）。"""
    ob.rotation_mode = "QUATERNION"
    ob.rotation_quaternion = Vector(d).to_track_quat("Z", "Y")


STUDIO = (("StudioKey", 3.0, 8.0, (-.55, .75, .80)), ("StudioFill", .9, 40.0, (.95, .25, .35)), ("StudioRim", 1.1, 20.0, (.25, .60, -.75)))     # 名稱、強度、張角、方向（相機的右、上、後）


def studio(res=(1100, 1400), samples=24, bg=(.93, .92, .89)):
    """EEVEE 灰模光照。Workbench 的模板陰影在細縫上會漏光成斜紋，判讀形狀與比對照片都用這個；燈的方位在 shoot() 裡跟著相機走。"""
    s = bpy.context.scene
    s.render.engine = "BLENDER_EEVEE"
    e = s.eevee
    e.taa_render_samples = samples
    e.use_shadows, e.shadow_pool_size, e.shadow_ray_count, e.shadow_step_count = True, "1024", 1, 6
    e.use_raytracing, e.use_fast_gi, e.fast_gi_method, e.fast_gi_distance = True, True, "AMBIENT_OCCLUSION_ONLY", 250.0
    for n, en, an, _ in STUDIO:
        _sun(n, en, an)
    w = s.world or bpy.data.worlds.new("World")
    s.world = w
    w.use_nodes = True
    t = w.node_tree
    t.nodes.clear()
    out, mix, path = (t.nodes.new("ShaderNode" + k) for k in ("OutputWorld", "MixShader", "LightPath"))
    amb, back = t.nodes.new("ShaderNodeBackground"), t.nodes.new("ShaderNodeBackground")
    amb.inputs["Color"].default_value, amb.inputs["Strength"].default_value = (1, 1, 1, 1), .42
    back.inputs["Color"].default_value = (*bg, 1)
    t.links.new(path.outputs["Is Camera Ray"], mix.inputs[0])
    t.links.new(amb.outputs[0], mix.inputs[1])
    t.links.new(back.outputs[0], mix.inputs[2])
    t.links.new(mix.outputs[0], out.inputs[0])
    s.render.resolution_x, s.render.resolution_y = res
    s.render.resolution_percentage = 100
    s.render.film_transparent = False
    s.view_settings.view_transform = "Standard"


def shoot(cam, path, res=None, fmt="JPEG"):
    bpy.context.view_layer.update()
    R = np.array(cam.matrix_world.to_3x3().normalized())
    for n, _, _, d in STUDIO:
        if n in bpy.data.objects:
            _aim(bpy.data.objects[n], R @ np.array(d))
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
    """只顯示指定機構或零件（算圖用）。hide 的名稱以 * 結尾時比對字首（例如 DR_Cam*）。"""
    pre, hide = tuple(h[:-1] for h in hide if h.endswith("*")) or ("\0",), {h for h in hide if not h.endswith("*")}
    for ob in bpy.data.objects:
        if ob.type != "MESH":
            continue
        g_ok = groups is None or any(c.name[:2] in groups for c in ob.users_collection)
        p_ok = parts is None or ob.get("part") in parts
        ob.hide_render = not (g_ok and p_ok) or ob.get("part") in hide or str(ob.get("part") or "").startswith(pre)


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
