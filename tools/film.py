"""依 linotype/shots.py 的分鏡表算影片的影格、靜態圖與字幕圖。通常由 tools/deliver.py 分工呼叫，也可以單獨試看。

blender -b linotype.blend --python-exit-code 1 --python tools/film.py -- full_cycle --out build/film/try [--frames 0:2000:120] [--shard 0/3] [--res 1920x1080]
    [--samples 32] [--clay] [--sheet 6]
blender -b linotype.blend … -- stills --out renders/stills [--only 06_Casting] --res 3840x2160
blender -b --factory-startup … -- captions --film full_cycle --out build/film/cap
--frames 起:訖:間隔（影片格數，0 起算）；--shard i/n 只算第 i 份；已經有的影格跳過（中斷後可以接著算），--force 重算。
--clay 灰模試看（攝影棚燈跟著相機）；不加就用檔案裡的材質與燈光。--sheet N 算完排成 N 欄的總覽圖。

剖面不改零件的形狀：材質加上裁切平面，平面這一側的面不畫，看進零件內部的背面塗成切面色。每件都是封閉實體，彼此不互穿，
所以看到的切面就是該處真正的截面，運動中的零件也逐格正確。只改記憶體裡的材質，不存檔。
"""
import argparse
import math
import os
import subprocess
import sys

import bpy

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

import json                                             # noqa: E402

from linotype import materials, render, shots           # noqa: E402

MM = 25.4
FONT = ("/System/Library/Fonts/PingFang.ttc", "/System/Library/Fonts/STHeiti Medium.ttc", "/System/Library/Fonts/Hiragino Sans GB.ttc")
# 切面色依材質分類；沒列到的用深灰
CUT = {"CastIronPaint": (.42, .055, .040), "CastIronBare": (.42, .055, .040), "Steel": (.16, .25, .36), "SteelDark": (.10, .16, .24), "SteelPaint": (.16, .25, .36),
       "Brass": (.72, .40, .045), "MatrixBrass": (.72, .40, .045), "TypeMetal": (.70, .72, .76), "MoltenMetal": (.95, .62, .25)}


class Stage:
    """逐個鏡頭切換：藏零件（換成空網格，不碰驅動器）、剖面材質。離開鏡頭時還原。"""

    def __init__(self):
        self.objs = [o for o in bpy.data.objects if o.type == "MESH"]
        self.mesh = {o.name: o.data for o in self.objs}
        self.slots = {me.name: [m for m in me.materials] for me in {o.data for o in self.objs}}
        self.none = bpy.data.meshes.new("_none")
        self.now, self.cuts = None, {}

    def enter(self, s):
        if self.now is s:
            return
        self.leave()
        self.now = s
        for o in self.objs:
            p = o.get("part")
            g = {c.name[:2] for c in o.users_collection}
            if p in s.hide or (s.groups and not g & set(s.groups)):
                o.data = self.none
            if p in s.whole:
                o["whole"] = 1.0
        if s.clip:
            self.cuts = {m.name: section(m, s.clip) for m in bpy.data.materials if m.users and m.node_tree and not m.name.endswith(".cut")}
            for n, ms in self.slots.items():
                me = bpy.data.meshes[n]
                for i, m in enumerate(ms):
                    if m and m.name in self.cuts:
                        me.materials[i] = self.cuts[m.name]

    def leave(self):
        if self.now is None:
            return
        for o in self.objs:
            if o.data is not self.mesh[o.name]:
                o.data = self.mesh[o.name]
            if "whole" in o:
                del o["whole"]
        if self.cuts:
            for n, ms in self.slots.items():
                for i, m in enumerate(ms):
                    bpy.data.meshes[n].materials[i] = m
            for m in self.cuts.values():
                bpy.data.materials.remove(m)
        self.now, self.cuts = None, {}


def section(m, planes):
    """材質 m 的剖面版本：planes＝[(軸, 吋, "+"／"-")]，各條件同時成立的區域移除。"""
    c = m.copy()
    c.name = m.name + ".cut"
    c.surface_render_method = "DITHERED"
    c.use_transparent_shadow = True
    c.use_backface_culling = False
    t = c.node_tree
    new, link = t.nodes.new, t.links.new
    out = next(n for n in t.nodes if n.bl_idname == "ShaderNodeOutputMaterial" and n.is_active_output)
    src = out.inputs["Surface"].links[0].from_socket
    geo, xyz, att = new("ShaderNodeNewGeometry"), new("ShaderNodeSeparateXYZ"), new("ShaderNodeAttribute")
    att.attribute_type, att.attribute_name = "OBJECT", "whole"
    link(geo.outputs["Position"], xyz.inputs[0])
    inv = new("ShaderNodeMath")
    inv.operation = "SUBTRACT"
    inv.inputs[0].default_value = 1.0
    link(att.outputs["Fac"], inv.inputs[1])
    fac = inv.outputs[0]
    for ax, v, side in planes:
        q, k = new("ShaderNodeMath"), new("ShaderNodeMath")
        q.operation = "GREATER_THAN" if side == "+" else "LESS_THAN"
        q.inputs[1].default_value = v * MM
        link(xyz.outputs["XYZ".index(ax.upper())], q.inputs[0])
        k.operation = "MULTIPLY"
        link(fac, k.inputs[0])
        link(q.outputs[0], k.inputs[1])
        fac = k.outputs[0]
    face, cap, a, b, clear = new("ShaderNodeEmission"), CUT.get(m.name.split(".")[0], (.12, .12, .13)), new("ShaderNodeMixShader"), new("ShaderNodeMixShader"), new("ShaderNodeBsdfTransparent")
    face.inputs["Color"].default_value = (*cap, 1)
    face.inputs["Strength"].default_value = 1.0
    link(geo.outputs["Backfacing"], a.inputs[0])
    link(src, a.inputs[1])
    link(face.outputs[0], a.inputs[2])
    link(fac, b.inputs[0])
    link(a.outputs[0], b.inputs[1])
    link(clear.outputs[0], b.inputs[2])
    link(b.outputs[0], out.inputs["Surface"])
    return c


def seek(shot, k):
    """把時間軸移到鏡頭第 k 格（可以落在兩格之間）。"""
    s = bpy.context.scene
    f0 = json.loads(s["segments"])[shot.seg][0]
    f = f0 + shot.time(k) * s.render.fps
    s.frame_set(int(f), subframe=min(.99999, max(0.0, f - int(f))))


def shoot(stage, shot, k, path, res):
    fmt = "PNG" if path.endswith(".png") else "JPEG"
    stage.enter(shot)
    seek(shot, k)
    eye, tgt, lens = shots.camera(shot, k)
    cam = render.look("film", eye, tgt, lens)
    part = path[:-4] + ".part" + path[-4:]          # 算完才改名：中斷留下的半張不會被當成完成
    render.shoot(cam, part, res, fmt)
    os.replace(part, path)


def caption(shot, path, res):
    """透明底的字幕圖：標題一行，說明一行小字。"""
    w, h = res
    s = bpy.data.scenes.new("cap")
    s.render.engine = "BLENDER_EEVEE"
    s.render.film_transparent = True
    s.render.resolution_x, s.render.resolution_y = w, h
    s.render.image_settings.file_format, s.render.image_settings.color_mode = "PNG", "RGBA"
    s.view_settings.view_transform = "Standard"
    s.eevee.taa_render_samples = 16
    cam = bpy.data.objects.new("cap", bpy.data.cameras.new("cap"))
    cam.data.type, cam.data.ortho_scale = "ORTHO", 16.0
    cam.location = (0, 0, 10)
    s.collection.objects.link(cam)
    s.camera = cam
    font = bpy.data.fonts.load(next(f for f in FONT if os.path.exists(f)))

    def flat(col, alpha=1.0):
        m = bpy.data.materials.new("t")
        m.use_nodes = True
        N, L = m.node_tree.nodes, m.node_tree.links
        N.clear()
        e, q = N.new("ShaderNodeEmission"), N.new("ShaderNodeOutputMaterial")
        e.inputs[0].default_value = (*col, 1)
        if alpha < 1:
            t, x = N.new("ShaderNodeBsdfTransparent"), N.new("ShaderNodeMixShader")
            x.inputs[0].default_value = alpha
            L.new(t.outputs[0], x.inputs[1])
            L.new(e.outputs[0], x.inputs[2])
            L.new(x.outputs[0], q.inputs[0])
            m.surface_render_method = "BLENDED"
        else:
            L.new(e.outputs[0], q.inputs[0])
        return m

    def text(body, size, y, col, z):
        c = bpy.data.curves.new("t", "FONT")
        c.body, c.font, c.size = body, font, size
        o = bpy.data.objects.new("t", c)
        o.location = (-8 + .72, y, z)
        c.materials.append(flat(col))
        s.collection.objects.link(o)
        return o
    bot = -8 * h / w
    rows = []
    if shot.title:
        rows.append(text(shot.title, .46, bot + (.98 if shot.note else .68), (.02, .02, .022), 1))
    if shot.note:
        rows.append(text(shot.note, .27, bot + .54, (.09, .09, .10), 1))
    # 淺色底板：字常常壓在深色機件上
    s.view_layers[0].update()
    x1 = -8 + .72 + max(o.dimensions[0] for o in rows) + .30
    x0, y0, y1, r = -8 + .42, bot + .34, bot + (1.56 if shot.note else 1.28), .07
    p = [(cx + r * math.cos(a), cy + r * math.sin(a), 0) for cx, cy, q in ((x1 - r, y1 - r, 0), (x0 + r, y1 - r, 1), (x0 + r, y0 + r, 2), (x1 - r, y0 + r, 3))
         for a in (q * math.pi / 2 + k * math.pi / 16 for k in range(9))]
    me = bpy.data.meshes.new("plate")
    me.from_pydata(p, [], [list(range(len(p)))])
    me.materials.append(flat((.90, .89, .85), .88))
    s.collection.objects.link(bpy.data.objects.new("plate", me))
    s.render.filepath = os.path.abspath(path)
    bpy.ops.render.render(write_still=True, scene=s.name)
    bpy.data.scenes.remove(s)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("what")
    ap.add_argument("--out", required=True)
    ap.add_argument("--film", default="")
    ap.add_argument("--only", default="")
    ap.add_argument("--frames", default="")
    ap.add_argument("--shard", default="0/1")
    ap.add_argument("--res", default="1920x1080")
    ap.add_argument("--samples", type=int, default=32)
    ap.add_argument("--clay", action="store_true")
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--sheet", type=int, default=0)
    a = ap.parse_args(sys.argv[sys.argv.index("--") + 1:])
    out, res = os.path.join(ROOT, a.out), tuple(int(x) for x in a.res.split("x"))
    os.makedirs(out, exist_ok=True)
    if a.what == "captions":
        for i, s in enumerate(shots.FILMS[a.film]):
            if s.title or s.note:
                caption(s, os.path.join(out, f"{i:02d}.png"), res)
        return
    if a.clay:
        materials.clay()
        render.studio(res, a.samples)
    else:
        s = bpy.context.scene
        s.render.engine = "BLENDER_EEVEE"
        s.render.resolution_percentage = 100
        s.eevee.taa_render_samples = a.samples
    stage, made = Stage(), []
    if a.what == "stills":
        for s in shots.STILLS:
            if a.only and s.key not in a.only.split(","):
                continue
            p = os.path.join(out, s.key + (".jpg" if a.clay else ".png"))
            if a.force or not os.path.exists(p):
                shoot(stage, s, 0, p, res)
            made.append(p)
    else:
        n = shots.total(a.what)
        lo, hi, st = (int(x) for x in (a.frames or f"0:{n}:1").split(":"))
        i, k = (int(x) for x in a.shard.split("/"))
        for f in range(lo, min(hi, n), st)[i::k]:
            p = os.path.join(out, f"f_{f:05d}.jpg")
            if a.force or not os.path.exists(p):
                shoot(stage, *shots.locate(a.what, f), p, res)
                print("[film]", a.what, f, "/", n, flush=True)
            made.append(p)
    if a.sheet and made:
        w = 640
        subprocess.run(["zsh", os.path.join(ROOT, "tools", "sheet.sh"), os.path.join(out, "sheet.jpg"), str(a.sheet), str(w), str(w * res[1] // res[0]), *made], check=True)
    print("[film] 完成", len(made), "張")


main()
