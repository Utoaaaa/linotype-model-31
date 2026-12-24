"""高解析原掃描的照片相機：EP31 各圖與 LINE49 正面照改用典藏頁面上的原始掃描（JP2），逐張解相機。

BP=/Applications/Blender.app/Contents/Resources/5.3/python/bin/python3.13
$BP tools/photo_hi.py                      解全部視角，印出每點誤差
$BP tools/photo_hi.py --write              寫進 verification/photo3d.json（鍵名 h1、h2…h12、h49；舊鍵不動）
$BP tools/photo_hi.py sheet h9 out.jpg [點名,…]     每個點裁一小格（中央十字＝目前相機算出的位置），一張看完 16 點；印出各格的原點與倍率
$BP tools/photo_hi.py images               由 research/raw/scan 的 JP2 產生 research/refimg/ep31_hi、line49_hi（Fig. 7、10 另存轉正的版本）

為什麼另做一套：先前用的是文字版 PDF（前景、背景分層的重度壓縮，照片變成色塊）。原掃描是同一張紙、同一個框，
像素多 1.63 倍而且沒有壓縮色塊，螺絲、孔、接縫都看得到。舊視角（f6、f9、f11、f12、l49）留給先前的比對紀錄使用。

點的座標是模型座標（吋）。PT 的來源：photo3d 聯合解（五張照片）、廠方圖面的 A 級尺寸、或 params 的中央常數；
每個視角只用該照片看得到、而且位置在模型裡已經定案的點，所以殘差同時反映「模型哪裡和照片不合」。
"""
import json
import os
import subprocess
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "tools"))

import photo3d as Q  # noqa: E402
from linotype import params as P  # noqa: E402

OUT = Q.OUT
W, H = 2007, 2599
F0, F_SIG = 2650.0, 0.025           # EP31 各圖的焦距幾乎相同（已解的四張 2588–2741 px，標準差 2.4 %），當作先驗

E, L = "research/refimg/ep31_hi/", "research/refimg/line49_hi/"
# 名稱：影像、尺寸、舊視角（由它換算初始值）或 (位置, (方位角, 俯角))、圖框中心與主點標準差
VIEW = {
    "h6": dict(img=E + "p016.jpg", size=(W, H), base="f6", pp=((1010, 1195), 130)),
    "h9": dict(img=E + "p022.jpg", size=(W, H), base="f9", pp=((1021, 1249), 160)),
    "h11": dict(img=E + "p026.jpg", size=(W, H), base="f11", pp=((1043, 1189), 130)),
    "h12": dict(img=E + "p028.jpg", size=(W, H), base="f12", pp=((1042, 1163), 200)),
    "h49": dict(img=L + "p004.jpg", size=(1988, 2764), base="l49", pp=((1000, 1150), 250), f=2820.0),
    # 以下是新解的視角；初始位置由照片的消失點與已知尺寸估出
    "h1": dict(img=E + "p008.jpg", size=(W, H), init=((-4.9, 78.0, 30.0), (180.0, 0.0)), pp=((1048, 1223), 60)),
    # h2 由立柱左壁的窗與頂角、底座圓環凸緣、左後腳的凸緣與腹板輪廓後方交會（2026-12-23）；均方根約 10 px（.25 吋），只用來讀底座左半邊，±.4 吋
    "h2": dict(img=E + "p010.jpg", size=(W, H), init=((-56.7, -35.2, 39.2), (60.2, 12.0)), pp=((986, 1200), 150), f=2721.0),
    "h5": dict(img=E + "p014.jpg", size=(W, H), init=((-2.45, -69.8, 28.25), (0.0, 0.0)), pp=((1024, 1215), 150)),
    # Fig. 7 是用可移軸的大型相機由正後上方拍的（影像平面和機器背面平行，鏡頭往下移），所以主點在圖外，先驗放寬。七個點只有 Fig. 11 也看得到，與它一起解。
    # 2026-12-24 更正：原本沒有約束左右，解到偏左 16 吋、滑柱斜 17 度的假位置；加上「中線上不同深度的零件在同一條直線」以後定得住。
    # 2026-12-24 再更正：校正點全在拱架附近，視線的俯角與放大率沒有約束，前方 9–17 吋深的東西偏 1.5–3 吋。補上護板軸（Fig. 6 定位）與長鍵桿束的左右兩支（鍵距 .164），
    # 焦距不套其他照片的先驗。沒參與求解的長鍵桿上導板落在照片位置的 .15–.3 吋內。拱架附近約 ±.3 吋，前方約 ±.3 吋
    "h7": dict(img=E + "p018r.jpg", size=(H, W), init=((20.0, 55.0, 83.0), (180.0, 30.0)), pp=((1050, 984), 600), f=3900.0, fs=0.2),
    "h10": dict(img=E + "p024r.jpg", size=(H, W), init=((-35.7, -10.8, 64.0), (80.8, 2.2)), pp=((1247, 1027), 50)),     # 點少，主點收緊
    # Fig. 3 是馬達、右支架、凸輪的近照（左上角起 138,130，寬約 1740、高約 970），放大率和整頁照片不同，焦距不套先驗；均方根 1.5 px（2026-12-24）
    "h3": dict(img=E + "p012.jpg", size=(W, H), init=((40.0, 55.0, 55.0), (-132.0, 24.0)), pp=((1010, 620), 83), f=4000.0, fs=1.0),
}
PT = {          # 點名：模型座標（由其他照片與圖面定案的位置；Fig. 1、2、7 用）
    "se_R": (9.45, *P.SE_PIVOT), "se_L": (-16.0, *P.SE_PIVOT), "se_joint": (6.65, *P.SE_PIVOT), "se_7": (7.0, *P.SE_PIVOT), "ju_R": (9.90, 18.8, 21.0), "ju_L": (-16.30, 18.8, 21.0), "fe_R": (11.20, 16.86, 9.66),
    "sp_R": (-0.85, 12.0, 3.0), "sp_L": (-10.05, 11.9, 3.0),              # 底座後方兩支彈簧座的中心（佔地圖 A3；同 m11_base.SPRING_AT。2026-12-24 更正：原本是換算前的舊座標，差約 1 吋，把 Fig. 1 的主點拉偏 270 px）
    "rim_r": (35.68, -11.32, 37.25), "rim_t": (35.68, -9.0, 39.41), "rim_b": (35.68, -9.25, 34.91),    # 中間軸外側皮帶輪外緣的最右、最上、最下點
    "rf_1": (31.01, .22, 44.83), "rf_2": (29.37, .22, 44.77), "rf_3": (31.01, .22, 43.46), "rf_4": (29.35, .22, 43.50), "rf_c": (27.20, .22, 46.84),    # 拱架右腳橫板背面的四個孔端、左上角（Fig. 11）
    **{f"sh_{x}": (float(x), 3.25, 50.4) for x in (31, 27, 24, 22, 16, 9)},                             # 拱架架板的後緣
    **{f"ll_o{z}": (5.95, 3.15, float(z)) for z in (51, 54, 57)}, **{f"ll_i{z}": (7.75, 3.15, float(z)) for z in (51, 54, 57)},     # 拱架左腿後面的外、內緣
    # 升降滑柱的中線：滑柱背面兩點、爪座、齒輪蓋、最下面庫框的橫樑。X 取 20.75：模型 20.5，由拱架腳板反推約 21.0
    # 護板軸（Fig. 7 的 13 號）：軸心由 Fig. 6 右端看得到的軸端定出。原本所有的點都在拱架附近（Y .2–3.3），俯角定不準；這是唯一的深處點
    **{f"gs_{x}": (float(x), -5.45, 45.32) for x in (28, 24, 13)},
    # 長鍵桿束最右（第 90 支）、最左（第 1 支）兩支在 Z 45、42、39 的中心：X 由鍵距 .164 與槽道位置定出，定住這張照片的放大率
    "kr90_45": (26.306, -13.52, 45.0), "kr90_42": (26.306, -13.52, 42.0), "kr90_39": (26.306, -13.52, 39.0),
    "kr1_45": (11.62, -13.52, 45.0), "kr1_42": (11.644, -13.52, 42.0), "kr1_39": (11.67, -13.52, 39.0),
    "es_c1": (20.75, -2.61, 50.88), "es_c2": (20.75, -.44, 48.14), "es_c3": (20.75, 2.49, 47.27), "es_c4": (20.75, 10.6, 40.85), "es_c5": (20.75, -5.43, 58.23),
}
FREE = {        # 位置未知、但在已解視角看得到的點：{點名: {視角: (u, v)}}，與新相機一起解
    "drum_face": {"front": (959, 1084), "left": (1108, 1034)},              # 字模庫升降平衡彈簧筒端面中心
    "side_screw": {"left": (1226.8, 1020.4)},                               # 升降側板右側大螺絲
    # Fig. 7、11 都看得到的後側點：左腳板的右上螺栓、右上角、右側缺口角、上肋尖端；升降軸殼的耳螺絲、止動爪彈簧眼、右腳翼板左後角
    "lf_bolt": {"h11": (1268, 1436)}, "lf_ur": {"h11": (1186, 1388)}, "lf_lr": {"h11": (1189.2, 1526)}, "lf_tip": {"h11": (1282.8, 1404)},
    "es_ear": {"h11": (1050.1, 1487.8)}, "es_eye": {"h11": (938.1, 1536.4)}, "rf_edge": {"h11": (878.4, 1657.7)},
}
# 視角：{點名: (u, v)}；值寫成 ((u1, v1), (u2, v2)) 時表示「這個點落在這條線上」（只知道輪廓線、不知道對應高度時用）
OBS = {
    "h9": dict(face_bolt_RH=(1186.4, 1817.5), asm_pulley=(1348.1, 1538), rv0_1=(389.1, 539.4), rv0_2=(552.4, 528), rv0_4=(881, 499.7), rv0_5=(1071.7, 485.4), rv0_6=(1350.3, 461.6),
               rv1_2=(660.5, 393.3), rv1_3=(832.7, 375.5), rv1_4=(1001.5, 358.8), rv1_5=(1202.9, 336.8), rv1_6=(1469.8, 310.9), rv2_4=(1110.8, 232.2), rv2_5=(1314.5, 207.7),
               rv2_6=(1576.1, 178.6)),
    "h11": dict(dist_knob=(556.2, 386), kb_pulley=(475.6, 2021.2), pad_rear_top=(708.7, 1028.4), pad_rear_bot=(708.4, 1154.3), pad2_front_top=(580, 1464.2), pad2_front_bot=(578.4, 1581.6),
                pad2_rear_top=(634.6, 1476.4), arm_front_top=(446.6, 2248.6), inter_pulley_face=(386, 1780.8)),
    "h12": dict(key_TL=(834, 1641), key_TR=(1484, 1610), key_BL=(965, 1843.5), key_BR=(1652, 1788), box_hub=(691.2, 771.3), chan_BR=(567.5, 850.5), chan_BM=(347.5, 840.5),
                chan_TR=(405.5, 598), crank_hub=(1706.5, 1288), rim_r=((1642.8, 1000), (1642.8, 1200)), rim_t=((1500, 1020), (1700, 1020)), rim_b=((1500, 1192), (1700, 1192))),
    "h49": dict(nameplate_L=(1073, 177.5), nameplate_R=(1326, 182.5), arch_bolt_L=(1001.3, 168.8), arch_bolt_R=(1401, 175.8), dist_knob=(1581, 292), crank_hub=(1509, 1117),
                crank_knob=(1506, 1271), kbar_L=(1064, 1387), kbar_R=(1467, 1381), key_TR=(1402, 1276.5), key_BR=(1446, 1361.5), belt_knob=(1383, 1082), plate_TL=(491.6, 823),
                plate_BL=(491.6, 921), plate_TR=(721, 821), plate_BR=(721, 920.5), vise_lock_L=(420, 1140.5), box_hub=(997, 874), foot_FR=(1418.5, 1885.5), foot_RR=(1292, 1637),
                rim_r=((1580, 900), (1580, 1100)), rim_b=((1500, 1056.8), (1600, 1056.8))),
    # Fig. 1：三支橫軸只當「軸線」用，不用軸端。照片上兩支架比模型開 1–2 吋，與第二升降臂軸 B-223 的目錄長度 23⅛ 吋衝突（矛盾 23）
    "h1": dict(**{k: ((348, 1015), (1528, 1053)) for k in ("se_R", "se_L")}, **{k: ((318, 1545), (1550, 1588)) for k in ("ju_R", "ju_L")},
               fe_R=((285, 1963), (1706, 2018)), foot_RL=(1410, 2250), sp_R=((898, 1820), (885, 2200)), sp_L=((1270, 1790), (1245, 2185))),
    # 第一升降滑座的凹槽（slide_pocket_*）高度會變、第二升降護蓋（stopcover_*）與館藏機不同件，都不拿來定相機
    "h5": dict(plate_TL=(616, 350.6), plate_TR=(1072.6, 350.6), plate_BL=(617.1, 542.6), plate_BR=(1073.1, 542.6), vise_lock_L=(414.5, 868.5), cap_block_screw=(752, 880.3),
               se_guide_screw=(1205.4, 227.1), box_hub=(1637.4, 414), chan_BR=(1519.1, 488.3), chan_BM=(1307.1, 488.3), chan_BL=(1098.6, 490), chan_TL=(1095.7, 254.6),
               chan_TR=(1354, 255.7)),
    "h7": dict(rf_1=(440.0, 1253.5), rf_2=(551.5, 1257.7), rf_3=(445.6, 1325.3), rf_4=(556.7, 1324.9), rf_c=(702.3, 1148.9),
               **{f"sh_{x}": ((230, 1094.3), (930, 1105.1)) for x in (31, 27, 22)}, **{f"sh_{x}": ((700, 1103.3), (1800, 1129)) for x in (24, 16, 9)},
               **{f"ll_o{z}": ((2057.5, 722), (2057.5, 1140.7)) for z in (51, 54, 57)}, **{f"ll_i{z}": ((1955, 750.8), (1949.3, 1119)) for z in (51, 54, 57)},
               lf_bolt=(1560.7, 1273.9), lf_ur=(1381.4, 1175.1), lf_lr=(1373.5, 1388.3), lf_tip=(1616.1, 1213.2), es_ear=(951.5, 1345.3), es_eye=(830.5, 1310.1),
               rf_edge=(636, 1516.7), **{f"es_c{i}": ((1060, 500), (1041.5, 1700)) for i in range(1, 6)}, **{f"gs_{x}": ((732.6, 1066.3), (1534, 1097)) for x in (28, 24, 13)},
               **{f"kr90_{z}": ((723.4, 842), (724.2, 940)) for z in (45, 42, 39)}, **{f"kr1_{z}": ((1463.6, 868), (1453.2, 960)) for z in (45, 42, 39)}),
    # Fig. 10 的銘板左端被拱架腿遮住，不用
    "h10": dict(nameplate_R=(1182, 434.7), arch_bolt_R=(1210, 446.7), drum_face=(1655.3, 1518.7), side_screw=(1978, 1514),
                **{f"leg_r{z}": ((853.3, 456.7), (826.7, 856.7)) for z in (62, 68, 73)}, **{f"leg_f{z}": ((1038, 456.7), (1056.7, 856.7)) for z in (62, 68, 73)}),
    # Fig. 3：第二升降臂軸在右支架的外端、支架與長桿的接縫、軸殼中線（讀三處，兩兩成線）
    "h3": dict(se_R=(529.2, 715.2), se_joint=(710.0, 732.8), se_7=((632.0, 731.2), (1430.0, 756.8)), se_L=((1430.0, 756.8), (1790.0, 776.0))),
}
# 已知圓的輪廓：視角：[((X, 軸心 Y, 軸心 Z, 半徑), 權重, 照片上的輪廓點)]。Fig. 3：主凸輪軸 132 齒大齒輪（齒頂圓 Ø16.75，齒數與徑節 A 級）的近、遠兩面齒頂
_TIP = P.CAM_AXIS + ((132 + 2) / 8 / 2,)
CURVE = {
    "h3": [((-1.75, *_TIP), .5, [(900, 1086), (912, 1066), (922, 1052), (932, 1040), (943.2, 1024), (954, 1010), (964, 994), (975.2, 978), (984, 960), (993.2, 940), (1002, 922), (1010, 900),
                                 (1018, 880), (962, 226), (974, 238), (982, 250), (990, 266), (996.8, 280), (1006, 296)]),
           ((-3.35, *_TIP), .5, [(968.8, 1092), (980, 1080), (992, 1068), (1004, 1055.2), (1015.2, 1040), (1026, 1026), (1037.2, 1008), (1047.2, 992), (1057.2, 974), (1067.2, 954),
                                 (1076.8, 938), (1084, 918), (1092, 898), (1100, 876), (1124, 426), (1130, 446), (1135.2, 470), (1138, 496)])],
}


def model_points():
    """photo3d 聯合解的點（底座圖座標）換成模型座標，再加上 PT。"""
    with open(OUT, encoding="utf-8") as f:
        d = json.load(f)
    p = {k: np.array(P.plan(*v["xyz"])) for k, v in d["points"].items()}
    p.update({k: np.array(P.plan(*v)) for k, v in Q.KNOWN.items()})
    p.update({k: np.array(v, float) for k, v in PT.items()})
    from linotype import m11_frame as FR
    for z in (50, 56, 62, 68, 73):                      # 拱架左腿外側面的前、後緣
        for k, y in zip("fr", FR.arch_y(z)):
            p[f"leg_{k}{z}"] = np.array((FR.LEG_XO[0], y, z), float)
    return d, p


def known_cam(v, d):
    """已解視角的相機（模型座標）。"""
    c = d["cameras"][v]
    return dict(c=np.array(P.plan(*c["loc"])), R=np.array(c["axes"]), f=c["f"], pp=np.array(c["pp"]), size=c["size"])


def miss(c, x, uv):
    """點 x 在相機 c 的誤差向量；uv 是兩點時為到該線的垂直距離。"""
    q = Q.project(c, x)
    if isinstance(uv[0], (tuple, list)):
        a, b = np.array(uv[0], float), np.array(uv[1], float)
        n = np.array([-(b - a)[1], (b - a)[0]]) / np.linalg.norm(b - a)
        return n * float((q - a) @ n)
    return q - np.array(uv, float)


def ring_miss(c, ring, uv):
    """輪廓點 uv 到「軸線沿 X 的圓」投影曲線的帶號距離（像素）。ring＝(X, 軸心 Y, 軸心 Z, 半徑)。"""
    x, y, z, r = ring
    t = np.linspace(0, 2 * np.pi, 240, endpoint=False)
    q = (np.stack([np.full(240, x), y + r * np.cos(t), z + r * np.sin(t)], 1) - c["c"]) @ c["R"].T
    a = c["pp"] + c["f"] * q[:, :2] / q[:, 2:3]
    e, uv = np.roll(a, -1, 0) - a, np.asarray(uv, float)
    s = np.clip(((uv[:, None] - a) * e).sum(-1) / (e * e).sum(-1), 0, 1)
    w = uv[:, None] - (a + s[..., None] * e)
    m = np.linalg.norm(w, axis=-1)
    i, k = m.argmin(1), np.arange(len(uv))
    return np.sign(e[i, 0] * w[k, i, 1] - e[i, 1] * w[k, i, 0]) * m[k, i]


def start(v, d):
    """初始相機（模型座標）。"""
    o = VIEW[v]
    if "base" in o:
        c = d["cameras"][o["base"]]
        s = np.array(o["size"], float) / np.array(c["size"], float)
        return dict(c=np.array(P.plan(*c["loc"])), R=np.array(c["axes"]), f=c["f"] * float(s.mean()), pp=np.array(c["pp"]) * s, size=o["size"])
    loc, (az, el) = o["init"]
    return dict(c=np.array(loc, float), R=Q.base_axes(az, el), f=o.get("f", F0), pp=np.array(o["pp"][0], float), size=o["size"])


def solve(v, d, pts):
    """後方交會：三維點固定，解位置、姿態、焦距、主點；焦距與主點帶先驗。回傳 (相機, {點名: 誤差向量})。"""
    c0, o, obs, curves = start(v, d), VIEW[v], OBS.get(v, {}), CURVE.get(v, [])
    if len(obs) + sum(len(q[2]) for q in curves) < 6:                           # 沒有新讀點：直接沿用換算過來的（或估計的）相機
        return c0, {}
    f0 = o.get("f", F0)
    free = [k for k in obs if k in FREE]
    other = {k: {w: known_cam(w, d) for w in FREE[k]} for k in free}
    guess = {}
    for k in free:                              # 自由點的初值：舊視角的視線上、離新相機視線最近處（至少有一個舊視角）
        w = next(iter(FREE[k]))
        a, uv = other[k][w], FREE[k][w]
        r = a["R"].T @ np.array([(uv[0] - a["pp"][0]) / a["f"], (uv[1] - a["pp"][1]) / a["f"], 1.0])
        guess[k] = a["c"] + r * float(np.median([a["R"][2] @ (pts[j] - a["c"]) for j in obs if j in pts]))

    def cam(p):
        return dict(c=c0["c"] + p[:3] * 10.0, R=Q.rot(p[3:6]) @ c0["R"], f=c0["f"] * np.exp(p[6]), pp=c0["pp"] + p[7:9] * 100.0, size=c0["size"])

    def where(p):
        return {**pts, **{k: guess[k] + p[9 + 3 * i:12 + 3 * i] * 10.0 for i, k in enumerate(free)}}

    def res(p, loss=6.0):
        c, x = cam(p), where(p)
        r = [p * 1e-3, (c["pp"] - o["pp"][0]) / o["pp"][1], [np.log(c["f"] / f0) / o.get("fs", F_SIG)]]
        pair = [(c, x[k], uv) for k, uv in obs.items()] + [(other[k][w], x[k], uv) for k in free for w, uv in FREE[k].items()]
        for a, q, uv in pair:
            e = miss(a, q, uv)
            m = np.linalg.norm(e)
            r.append(e if m <= loss else e * np.sqrt(2 * loss * m - loss ** 2) / m)
        r += [w * ring_miss(c, ring, uv) for ring, w, uv in curves]
        return np.concatenate(r)

    p = Q.lm(res, np.zeros(9 + 3 * len(free)), 400)
    c, x = cam(p), where(p)
    pts.update({k: x[k] for k in free})
    return c, {k: miss(c, x[k], uv) for k, uv in obs.items()}


def report(v, c, e, pts):
    az, el, ro = Q.angles(c["R"])
    print(f"{v:4s} 位置 {np.round(c['c'], 1)} 方位 {az:.1f} 俯角 {el:.1f} 側滾 {ro:.1f} f {c['f']:.0f} 主點 {np.round(c['pp'])}")
    if e:
        s = {k: c["f"] / float((c["R"] @ (pts[k] - c["c"]))[2]) for k in e}
        print("     誤差（吋）" + " ".join("%s:%.2f" % (k, np.linalg.norm(q) / s[k]) for k, q in e.items()))
        print("     均方根 %.1f px，%d 點" % (np.sqrt(np.mean([q @ q for q in e.values()])), len(e)))


def sheet(v, out, names, d, pts, half=60, cell=330, cols=5):
    """每個點裁 2·half 像素見方，放大後排成一張；中央十字是相機算出的位置。"""
    c = d["cameras"].get(v)
    c = dict(c=np.array(P.plan(*c["loc"])), R=np.array(c["axes"]), f=c["f"], pp=np.array(c["pp"]), size=c["size"]) if c else start(v, d)
    img, ok = os.path.join(ROOT, VIEW[v]["img"]), []
    for k in names or pts:
        q = c["R"] @ (pts[k] - c["c"])
        u, w = Q.project(c, pts[k])
        if q[2] > 0 and half < u < c["size"][0] - half and half < w < c["size"][1] - half:
            ok.append((k, int(round(u)), int(round(w))))
    z = cell / (2 * half)
    f, tags = [], []
    for i, (k, u, w) in enumerate(ok):
        f.append(f"[0:v]crop={2 * half}:{2 * half}:{u - half}:{w - half},scale={cell}:{cell}:flags=lanczos,setsar=1,"
                 f"drawbox=x={cell // 2 - 14}:y={cell // 2}:w=28:h=1:color=red:t=fill,drawbox=x={cell // 2}:y={cell // 2 - 14}:w=1:h=28:color=red:t=fill,"
                 f"drawbox=x=0:y=0:w={cell}:h={cell}:color=yellow:t=1[t{i}]")
        tags.append(f"[t{i}]")
        print(f"第 {i // cols + 1} 列第 {i % cols + 1} 格 {k}：格心 {u},{w}，每原圖像素 {z:.2f}")
    lay = "|".join(f"{(i % cols) * cell}_{(i // cols) * cell}" for i in range(len(ok)))
    subprocess.run(["ffmpeg", "-v", "error", "-y", "-i", img, "-filter_complex", ";".join(f) + ";" + "".join(tags) +
                    f"xstack=inputs={len(ok)}:layout={lay}:fill=black[o]", "-map", "[o]", "-q:v", "2", "-frames:v", "1", out], check=True)


def images():
    """JP2 → JPEG（sips）；Fig. 7、10 的照片在書上是橫放的，另存逆時針轉正的版本。"""
    for src, dst, n in (("ep31", E, 34), ("line49", L, 16)):
        os.makedirs(os.path.join(ROOT, dst), exist_ok=True)
        base = os.path.join(ROOT, "research/raw/scan", src)
        folder = [os.path.join(base, x) for x in sorted(os.listdir(base)) if x.endswith("_jp2")][0]
        for i, fn in enumerate(sorted(x for x in os.listdir(folder) if x.endswith(".jp2"))):
            subprocess.run(["sips", "-s", "format", "jpeg", "-s", "formatOptions", "96", os.path.join(folder, fn), "--out",
                            os.path.join(ROOT, dst, f"p{i + 1:03d}.jpg")], check=True, stdout=subprocess.DEVNULL)
    for p in ("p018", "p024"):
        subprocess.run(["sips", "-r", "270", os.path.join(ROOT, E, p + ".jpg"), "--out", os.path.join(ROOT, E, p + "r.jpg")], check=True, stdout=subprocess.DEVNULL)


def main(a):
    if a[:1] == ["images"]:
        return images()
    d, pts = model_points()
    if a[:1] == ["sheet"]:
        return sheet(a[1], a[2], a[3].split(",") if len(a) > 3 else None, d, pts)
    for v in VIEW:
        c, e = solve(v, d, pts)
        report(v, c, e, pts)
        loc = c["c"] - np.array(P.PLAN0)
        d["cameras"][v] = {"img": VIEW[v]["img"], "size": list(c["size"]), "f": round(float(c["f"]), 3), "pp": [round(float(x), 3) for x in c["pp"]],
                           "loc": [round(float(x), 4) for x in loc], "axes": [[round(float(x), 7) for x in row] for row in c["R"]]}
    if "--write" in a:
        with open(OUT, "w", encoding="utf-8") as f:
            json.dump(d, f, ensure_ascii=False, indent=1)
        print("已寫入", os.path.relpath(OUT, ROOT))


if __name__ == "__main__":
    main(sys.argv[1:])
