"""材質（第 2–7 階段用基本色；第 8 階段補上程序紋理與磨耗）。"""
import bpy

BASE = {   # 名稱: (基色, 金屬度, 粗糙度)
    "CastIronPaint": ((0.105, 0.115, 0.125), 0.0, 0.42),
    "CastIronBare": ((0.40, 0.40, 0.39), 1.0, 0.46),        # 沒有上漆、整面加工過的鑄鐵（模盤、鑄模本體、凸輪面）
    "NamePlate": ((0.36, 0.36, 0.35), 1.0, 0.35),
    "Steel": ((0.56, 0.56, 0.55), 1.0, 0.30),
    "SteelDark": ((0.16, 0.16, 0.17), 1.0, 0.42),
    "SteelPaint": ((0.115, 0.125, 0.135), 0.0, 0.38),       # 烤漆鋼板（護罩、箱體）
    "Brass": ((0.78, 0.55, 0.22), 1.0, 0.28),
    "MatrixBrass": ((0.72, 0.50, 0.20), 1.0, 0.34),
    "TypeMetal": ((0.62, 0.63, 0.65), 1.0, 0.36),
    "MoltenMetal": ((0.80, 0.80, 0.82), 1.0, 0.08),
    "Rubber": ((0.030, 0.028, 0.026), 0.0, 0.70),
    "Leather": ((0.20, 0.105, 0.055), 0.0, 0.68),
    "Fibre": ((0.33, 0.10, 0.06), 0.0, 0.60),
    "Felt": ((0.50, 0.48, 0.42), 0.0, 0.95),
    "Plastic": ((0.03, 0.03, 0.03), 0.0, 0.25),
    "KeyBlack": ((0.02, 0.02, 0.02), 0.0, 0.25),
    "KeyBlue": ((0.03, 0.09, 0.26), 0.0, 0.25),
    "KeyWhite": ((0.80, 0.79, 0.74), 0.0, 0.25),
    "Paper": ((0.82, 0.80, 0.74), 0.0, 0.90),
    "GlassClear": ((0.90, 0.95, 0.95), 0.0, 0.05),
    "InkBlack": ((0.02, 0.02, 0.02), 0.0, 0.6),
    "InkWhite": ((0.85, 0.85, 0.82), 0.0, 0.6),
    "Proxy": ((0.55, 0.42, 0.40), 0.0, 0.8),
}
CLASS = {  # 第四節要求的五大材質
    "CastIron": ("CastIronPaint", "CastIronBare"), "Steel": ("Steel", "SteelDark", "SteelPaint"), "Brass": ("Brass", "MatrixBrass"),
    "Rubber": ("Rubber",), "LeadAlloy": ("TypeMetal",),
}


def get(name):
    m = bpy.data.materials.get(name)
    if m:
        return m
    c, met, ro = BASE[name]
    m = bpy.data.materials.new(name)
    m.diffuse_color = (*c, 1)
    m.metallic, m.roughness = met, ro
    m.use_nodes = True
    b = m.node_tree.nodes.get("Principled BSDF")
    b.inputs["Base Color"].default_value = (*c, 1)
    b.inputs["Metallic"].default_value = met
    b.inputs["Roughness"].default_value = ro
    return m


def clay():
    """灰模顏色：依機構分色，便於判讀比例。"""
    for m in bpy.data.materials:
        if m.name in BASE:
            c = BASE[m.name][0]
            k = max(c)
            if m.name in ("CastIronPaint", "SteelPaint"):
                m.diffuse_color = (0.42, 0.45, 0.48, 1)
            elif BASE[m.name][1] > .5:
                m.diffuse_color = (min(1, c[0] / k * .78), min(1, c[1] / k * .78), min(1, c[2] / k * .78), 1)
            m.metallic = 0
            b = m.node_tree.nodes.get("Principled BSDF") if m.node_tree else None
            if b:                       # EEVEE 灰模（render.studio）讀節點，不讀上面的檢視色；檢視色是顯示值，換成線性
                b.inputs["Base Color"].default_value = (*(.75 * x ** 2.2 for x in m.diffuse_color[:3]), 1)
                b.inputs["Metallic"].default_value, b.inputs["Roughness"].default_value = 0, .5
