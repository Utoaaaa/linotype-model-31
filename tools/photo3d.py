"""多視角定位：用多張 Model 31 實機照片量外部零件的三維位置。

執行：/Applications/Blender.app/Contents/Resources/5.3/python/bin/python3.13 tools/photo3d.py [--write] [--drop 視角,…]
照片：華盛頓郵報展示機三張（CM-B，DSC05521／05524／05526，焦距由 EXIF 8.8 mm、13.2×8.8 mm 感光元件得 1824 px）、
      LINE49 p.4 正面照、EP31 Fig. 6 右側照（後兩張的焦距、主點未知，一起求解）。
基準：底座四腳孔的平面座標取 EP31 p.3 的尺寸，腳面高 FOOT_Z 為推定值，以總高 79 吋（EP31 p.3）核對。
其餘共同點的三維座標與各相機以最小平方（Huber）一起求解；--write 把相機與量測點寫到
verification/photo3d.json（算圖端由 linotype/render.py 讀相機，照片比對由 checks/py_compare.py 讀量測點）。

點以裁切圖讀值登錄，CROPS 記錄裁切位置與倍率，可回查。
"""
import json
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "verification", "photo3d.json")

# 視角: (影像檔, 寬, 高, 已知焦距或 None, 初始位置, (方位角, 俯角), 初始焦距, 初始主點)
VIEW = {
    "front": ("research/refimg/commons/wp_front.jpg", 1824, 2736, 1824.0, (9.0, -110.0, 52.0), (0.0, 8.0), 0, None),
    "left": ("research/refimg/commons/wp_left.jpg", 1824, 2736, 1824.0, (-40.0, -85.0, 55.0), (32.0, 10.0), 0, None),
    "right": ("research/refimg/commons/wp_right.jpg", 1824, 2736, 1824.0, (55.0, -85.0, 55.0), (-28.0, 12.0), 0, None),
    "l49": ("research/refimg/ep31/line49_p4.jpg", 1581, 2200, None, (2.3, -137.6, 45.4), (0.0, 0.0), 2343.0, (654.6, 661.7)),
    "f6": ("research/refimg/ep31/fig_p016.jpg", 1234, 1600, None, (138.6, 1.1, 50.2), (-90.0, 0.0), 2262.0, (649.3, 626.1)),
}
# 事後定位的照片：不參與共同求解，只用上面解出的點反推相機（後方交會），供疊圖比對
EXTRA = {
    "f12": ("research/refimg/ep31/fig_p028.jpg", 1234, 1600, None, (5.0, -100.0, 55.0), (10.0, 12.0), 1900.0, (645.0, 715.0)),
    "f11": ("research/refimg/ep31/fig_p026.jpg", 1234, 1600, None, (102.0, 88.0, 70.0), (-137.0, 8.0), 2900.0, (640.0, 730.0)),
    "f9": ("research/refimg/ep31/fig_p022.jpg", 1234, 1600, None, (36.5, -57.1, 42.8), (-17.0, 0.0), 1690.0, (628.0, 768.0)),
}

CROPS = {   # 名稱: (視角, x0, y0, 放大倍率)
    "wf": ("front", 0, 0, 1.0), "wl": ("left", 0, 0, 1.0), "wr": ("right", 0, 0, 1.0), "l": ("l49", 0, 0, 1.0), "s": ("f6", 0, 0, 1.0),
    "wf1": ("front", 900, 560, 1300 / 760), "wf2": ("front", 520, 1640, 1.3), "wf3": ("front", 1000, 1300, 1300 / 640),
    "wf4": ("front", 440, 1120, 1300 / 700), "wf5": ("front", 400, 1400, 1300 / 700),
    "wl1": ("left", 560, 500, 1300 / 900), "wl2": ("left", 380, 1900, 1.0), "wl4": ("left", 620, 1060, 1.625),
    "wl5": ("left", 260, 1320, 1300 / 900),
    "wr1": ("right", 780, 150, 1.0), "wr2": ("right", 200, 2050, 1.0), "wr3": ("right", 480, 1480, 1.0),
    "wr4": ("right", 1080, 1080, 1000 / 560), "wr5": ("right", 0, 960, 1300 / 760),
    "wf6": ("front", 900, 920, 1300 / 640), "wl6": ("left", 940, 820, 1300 / 700), "wr6": ("right", 560, 640, 1300 / 900),
    "wf7": ("front", 980, 830, 3.0), "wl7": ("left", 980, 760, 2.2), "wr7": ("right", 720, 500, 2.0),
    "wr8": ("right", 1240, 180, 2.0), "wr9": ("right", 1160, 1520, 2.5),
    "wr11": ("right", 1220, 1020, 2.5),
    "s6c": ("f6", 560, 80, 2.0), "s6d": ("f6", 300, 820, 2.0), "s6j": ("f6", 600, 640, 3.5),
    "f12a": ("f12", 440, 350, 2.5), "f12b": ("f12", 440, 680, 2.0), "f12c": ("f12", 140, 330, 2.5),
    "wf8": ("front", 500, 1380, 3.0), "wl8": ("left", 640, 1240, 2.5), "wr12": ("right", 150, 1200, 2.5),
    "lf1": ("l49", 260, 560, 1300 / 560), "lf2": ("l49", 760, 820, 1300 / 560), "lf3": ("l49", 700, 90, 1300 / 620),
    "lf4": ("l49", 310, 1160, 1300 / 900),
    "s6a": ("f6", 640, 60, 2.5), "s6b": ("f6", 100, 740, 2.5),
    "f11a": ("f11", 290, 80, 2.5), "f11b": ("f11", 130, 840, 1400 / 480),
    "f9": ("f9", 0, 0, 1.0),
}

# 未知主點的先驗：印刷圖框的中心，標準差（px）。照片若未大幅裁切，主點應在圖框中央附近
PP = {"f6": ((620, 735), 80.0), "l49": ((790, 900), 200.0), "f12": ((645, 715), 200.0), "f11": ((640, 730), 80.0),
      "f9": ((628, 768), 150.0)}

FOOT_Z = 2.10       # 腳面高（C）
FIXED = {"foot_FL": (-13.75, -11.0, FOOT_Z), "foot_RL": (-14.75, 13.75, FOOT_Z), "foot_FR": (26.5, -16.375, FOOT_Z),
         "foot_RR": (26.5, 18.375, FOOT_Z)}

OBS = {     # 點名: [(裁切名, x, y), …]
    "foot_FL": [("wf2", 131, 540), ("wl2", 409, 565), ("wr2", 73, 84), ("lf4", 75, 468)],
    "foot_FR": [("wf2", 1114, 593), ("wl2", 1201, 264), ("wr2", 911, 474), ("lf4", 1178, 492)],
    "foot_RR": [("wf2", 962, 270), ("lf4", 1030, 208)],
    "foot_RL": [("wl2", 113, 296)],
    "nameplate_L": [("wf1", 340, 220), ("wl1", 714, 120), ("wr1", 245, 162), ("lf3", 322, 107)],
    "nameplate_R": [("wf1", 693, 218), ("wl1", 971, 172), ("wr1", 551, 110), ("lf3", 745, 115)],
    "arch_bolt_R": [("wf1", 799, 206), ("wl1", 1044, 179), ("wr1", 650, 80), ("lf3", 866, 106)],
    "arch_bolt_L": [("wf1", 235, 210), ("wl1", 637, 91), ("wr1", 157, 165), ("lf3", 203, 95)],
    "dist_knob": [("wf1", 1058, 379), ("wr1", 944, 233), ("lf3", 1170, 298), ("s6c", 632, 73)],
    "inter_pulley_face": [("wf3", 1045, 165), ("wr4", 743, 553), ("l", 1252, 799.8), ("s6d", 427, 195)],
    "asm_pulley": [("wf3", 813, 208), ("wr4", 221, 577)],
    "crank_hub": [("wf3", 957, 376), ("wr4", 193, 841), ("wl", 1705, 1463), ("lf2", 1022, 165)],
    "crank_knob": [("wf3", 948, 637), ("wr3", 680, 298), ("wl", 1720, 1603), ("lf2", 1017, 440)],
    "kbar_L": [("wf3", 183, 845), ("wr3", 35, 350), ("lf2", 203, 656)],
    "kbar_R": [("wf3", 884, 838), ("wr3", 523, 462), ("lf2", 944, 653), ("s6b", 60, 1025)],
    "elev_handle_tip": [("wf3", 1020, 915), ("wr3", 497, 575)],
    "key_TL": [("wf3", 179, 650), ("wr3", 163, 203)],
    "key_TR": [("wf3", 761, 645), ("wr3", 568, 275), ("lf2", 825, 458)],
    "key_BL": [("wf3", 232, 815), ("wr3", 91, 335)],
    "key_BR": [("wf3", 845, 808), ("wr3", 525, 430), ("lf2", 905, 612)],
    "tension_pulley": [("wf", 1380.8, 1271), ("wr4", 102, 174), ("l", 1116.6, 696.3)],
    "belt_knob": [("wf3", 728, 305), ("wr4", 43, 702), ("lf2", 790, 95)],
    "plate_TL": [("wf4", 341, 216), ("wl4", 357, 278), ("wr5", 367, 222), ("lf1", 303, 222)],
    "plate_BL": [("wf4", 342, 358), ("wl4", 364, 459), ("wr5", 373, 398), ("lf1", 303, 400)],
    "plate_TR": [("wf4", 681, 218), ("wl4", 698, 264), ("lf1", 727, 220)],
    "plate_BR": [("wf4", 682, 358), ("wl4", 703, 437), ("lf1", 729, 400)],
    "chan_BR": [("wf4", 1012, 349), ("wl4", 1050, 398), ("wr5", 977, 416)],
    "chan_BL": [("wf4", 698, 350), ("wl4", 787, 424), ("wr5", 637, 403)],
    "chan_BM": [("wf4", 855, 351), ("wl4", 927, 410), ("wr5", 798, 408)],
    "chan_TL": [("wf4", 697, 175), ("wl4", 781, 208), ("wr5", 638, 170)],
    "chan_TR": [("wf4", 889, 173), ("wl4", 946, 205), ("wr5", 838, 171)],
    "se_guide_screw": [("wf4", 778, 157), ("wl4", 865, 186), ("wr5", 709, 150)],
    "stopcover_TL": [("wf4", 89, 94), ("wl4", 134, 108), ("wr5", 86, 62)],
    "stopcover_BL": [("wf4", 89, 166), ("wl4", 134, 210), ("wr5", 86, 148)],
    "stopcover_oval": [("wf4", 196, 121), ("wl4", 262, 146), ("wr5", 172, 94)],
    "vise_lock_R": [("wf4", 791, 741), ("wl4", 1214, 850), ("wr5", 390, 906), ("lf1", 875, 800)],
    "vise_lock_L": [("wf4", 220, 711), ("wl4", 522, 927), ("wr5", 21, 796), ("lf1", 176, 806)],
    "box_hub": [("wf4", 1107, 285), ("wl4", 1102, 324), ("wr5", 1101, 334), ("lf1", 1237, 314)],
    # 夾口與第一升降滑座
    "cap_block_screw": [("wf8", 550, 330), ("wl8", 997, 865)],
    "slide_pocket_TL": [("wf8", 650, 508), ("wl8", 1128, 1052)],
    "slide_pocket_TR": [("wf8", 822, 506), ("wl8", 1283, 1030)],
    "slide_pocket_BL": [("wf8", 655, 560), ("wl8", 1128, 1135)],
    # 右側：鍵盤滾筒皮帶輪與齒輪、底座右臂端面角點、拱架右腿外側兩塊凸台的角點
    "kb_pulley": [("wr9", 408, 335), ("s6d", 280, 540), ("wf3", 898, 502)],
    "kb_gear": [("wr9", 245, 380), ("s6d", 160, 520)],
    "arm_front_top": [("wr9", 490, 762), ("s6d", 316, 812)],
    "arm_rear_top": [("wr9", 635, 533), ("s6d", 760, 806)],
    "arm_front_bot": [("wr9", 490, 925), ("s6d", 318, 908)],
    "pad_front_top": [("wr8", 558, 1175), ("s6c", 275, 768)],
    "pad_rear_top": [("wr8", 607, 1207), ("s6c", 498, 772)],
    "pad_front_bot": [("wr8", 556, 1350), ("s6c", 262, 912)],
    "pad_rear_bot": [("wr8", 592, 1385), ("s6c", 500, 912)],
    "pad2_front_top": [("wr11", 716, 180), ("s6j", 300, 243)],
    "pad2_front_bot": [("wr11", 709, 388), ("s6j", 293, 483)],
    "pad2_rear_top": [("wr11", 739, 182), ("s6j", 495, 243)],
    # 字模庫上板的鉚釘：rv<排，由下往上>_<行，由左往右>
    "rv0_1": [("wf7", 252, 754), ("wr7", 67, 745)],
    "rv0_2": [("wf7", 434, 752), ("wl7", 707, 595), ("wr7", 229, 738)],
    "rv0_3": [("wf7", 613, 750), ("wl7", 814, 600), ("wr7", 393, 733)],
    "rv0_4": [("wf7", 770, 748), ("wl7", 906, 602), ("wr7", 545, 727)],
    "rv0_5": [("wf7", 965, 747), ("wl7", 1013, 605), ("wr7", 741, 719)],
    "rv0_6": [("wf7", 1223, 745), ("wl7", 1150, 608), ("wr7", 1015, 708)],
    "rv1_1": [("wf7", 196, 553), ("wr7", 172, 567)],
    "rv1_2": [("wf7", 400, 551), ("wr7", 347, 555)],
    "rv1_3": [("wf7", 592, 550), ("wl7", 644, 440), ("wr7", 527, 543)],
    "rv1_4": [("wf7", 766, 549), ("wl7", 749, 448), ("wr7", 697, 534)],
    "rv1_5": [("wf7", 966, 547), ("wl7", 864, 454), ("wr7", 898, 522)],
    "rv1_6": [("wf7", 1224, 546), ("wr7", 1175, 507)],
    "rv2_2": [("wf7", 370, 367), ("wr7", 456, 390)],
    "rv2_4": [("wf7", 765, 360), ("wl7", 603, 305), ("wr7", 829, 358)],
    "rv2_5": [("wf7", 968, 365), ("wl7", 726, 317), ("wr7", 1043, 342)],
    "rv2_6": [("wf7", 1225, 357), ("wl7", 866, 328), ("wr7", 1316, 320)],
    "rv3_2": [("wf7", 335, 197), ("wl7", 197, 146), ("wr7", 553, 243)],
    "rv3_3": [("wf7", 547, 193), ("wl7", 337, 161), ("wr7", 747, 224)],
    "rv3_4": [("wf7", 758, 191), ("wl7", 470, 177), ("wr7", 951, 205)],
    "rv3_5": [("wf7", 975, 188), ("wl7", 598, 189), ("wr7", 1175, 181)],
    # 槽道入口前緣的淺色壓條兩端
    "entr_strip_L": [("wf7", 90, 50), ("wr7", 430, 143)],
    "entr_strip_R": [("wf7", 1216, 37), ("wl7", 636, 103), ("wr1", 706, 357)],
}

EXTRA_OBS = {   # 事後定位照片的讀點：{視角: {點名: (裁切名, x, y)}}；搖把與橫桿左端在這張照片中位置不同，不用
    "f12": {"belt_knob": ("f12a", 1062, 1007), "box_hub": ("f12c", 715, 372), "key_TL": ("f12b", 147, 662), "key_TR": ("f12b", 946, 620),
            "key_BL": ("f12b", 305, 905), "key_BR": ("f12b", 1155, 841), "kbar_R": ("f12b", 1243, 885), "crank_hub": ("f12b", 1222, 222)},
    "f11": {"dist_knob": ("f11a", 140, 393), "inter_pulley_face": ("f11b", 318, 747), "kb_pulley": ("f11b", 462, 1175),
            "pad_rear_top": ("f11a", 367, 1380), "pad_rear_bot": ("f11a", 373, 1575), "pad_front_bot": ("f11a", 188, 1570),
            "pad2_front_top": ("f11b", 662, 180), "pad2_front_bot": ("f11b", 660, 396)},
    # Fig. 9：入口蓋與護板已拆下，看得到面板架右段、間隔楔橫桿、鍵桿框。面板架右下螺栓的位置取自 C51-1 p.220 的平面校正
    "f9": {"face_bolt_RH": ("f9", 730, 1119), "key_TR": ("f9", 655, 1407), "asm_pulley": ("f9", 832, 945), "crank_hub": ("f9", 847.5, 1127.5),
           "rv0_1": ("f9", 238, 333), "rv0_2": ("f9", 340, 325), "rv0_5": ("f9", 660, 298), "rv0_6": ("f9", 830, 283),
           "rv1_2": ("f9", 405.5, 243), "rv1_3": ("f9", 510, 231), "rv1_4": ("f9", 614.5, 219), "rv1_5": ("f9", 737, 206.7), "rv1_6": ("f9", 904, 191)},
}
KNOWN = {"face_bolt_RH": (25.42, -15.72, 34.00)}      # 不在共同求解裡、但位置已知的點（平面圖座標）


# 已知直徑的圓（軸線沿 X）：由照片上的半徑定出遠近。x＝圓所在平面的 X 推定值與容許的標準差（吋）
RINGS = {
    # 驅動輪齒圈的齒頂圓：256 齒、徑節 16 → 外徑 16.125（A）；影像讀值為 17 個齒頂點擬合，標準差 .7 px
    "drive_gear": dict(view="f6", c=(842.2, 1160.3), r=144.3, R=258 / 16 / 2, x=(13.0, 1.0)),
}


def px(crop, x, y):
    v, x0, y0, s = CROPS[crop]
    return v, np.array([x0 + x / s, y0 + y / s])


def rot(w):
    a = np.linalg.norm(w)
    if a < 1e-12:
        return np.eye(3)
    k = w / a
    K = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
    return np.eye(3) + np.sin(a) * K + (1 - np.cos(a)) * K @ K


def base_axes(az, el):
    """方位角 az（0＝朝 +Y、−90＝朝 −X）、俯角 el（正＝往下看）；三列＝相機的右、下、前。"""
    a, e = np.radians(az), np.radians(el)
    fwd = np.array([np.sin(a) * np.cos(e), np.cos(a) * np.cos(e), -np.sin(e)])
    right = np.array([np.cos(a), -np.sin(a), 0.0])
    return np.array([right, np.cross(fwd, right), fwd])


def project(cam, X):
    q = cam["R"] @ (np.asarray(X, float) - cam["c"])
    return np.array([cam["pp"][0] + cam["f"] * q[0] / q[2], cam["pp"][1] + cam["f"] * q[1] / q[2]])


def layout(views):
    """每台相機在參數向量中的位置：6 個姿態參數，焦距未知者再加 3 個。"""
    at, n = {}, 0
    for v in views:
        at[v] = n
        n += 6 if VIEW[v][3] else 9
    return at, n


def cams_of(p, views, at):
    out = {}
    for v in views:
        _, w, h, f, loc, (az, el), f0, pp0 = VIEW[v]
        q = p[at[v]:]
        c = dict(c=np.array(loc) + q[:3] * 10.0, R=rot(q[3:6]) @ base_axes(az, el), size=(w, h))
        if f:
            c.update(f=f, pp=np.array([w / 2, h / 2]))
        else:
            c.update(f=f0 * np.exp(q[6]), pp=np.array(pp0) + q[7:9] * 100.0)
        out[v] = c
    return out


def on_plane(cam, uv, axis, val):
    """像素 uv 的視線與「座標 axis ＝ val」平面的交點。"""
    r = cam["R"].T @ np.array([(uv[0] - cam["pp"][0]) / cam["f"], (uv[1] - cam["pp"][1]) / cam["f"], 1.0])
    return cam["c"] + r * (val - cam["c"][axis]) / r[axis]


def ring_px(cam, X, R):
    """圓心 X、半徑 R、軸線沿 X 的圓投影後的 (中心, 平均半徑)。"""
    a = np.radians(np.arange(0, 360, 45))
    q = np.array([project(cam, X + np.array([0, R * np.cos(t), R * np.sin(t)])) for t in a])
    c = q.mean(0)
    return c, np.hypot(*(q - c).T).mean()


def ray_point(cams, obs):
    A, b = np.zeros((3, 3)), np.zeros(3)
    for v, uv in obs:
        c = cams[v]
        d = c["R"].T @ np.array([(uv[0] - c["pp"][0]) / c["f"], (uv[1] - c["pp"][1]) / c["f"], 1.0])
        d /= np.linalg.norm(d)
        M = np.eye(3) - np.outer(d, d)
        A += M
        b += M @ c["c"]
    return np.linalg.solve(A, b)


def lm(res, p, it=200, lam=1e-2):
    r = res(p)
    for _ in range(it):
        J = np.zeros((len(r), len(p)))
        for k in range(len(p)):
            q = p.copy()
            q[k] += 1e-6
            J[:, k] = (res(q) - r) / 1e-6
        A, g = J.T @ J, J.T @ r
        gain = 0
        for _try in range(14):
            step = np.linalg.solve(A + lam * np.diag(np.diag(A) + 1e-9), -g)
            rq = res(p + step)
            if rq @ rq < r @ r:
                gain = r @ r - rq @ rq
                p, r, lam = p + step, rq, lam * .3
                break
            lam *= 4
        if gain < 1e-9 * (r @ r):
            break
    return p


def solve(views=tuple(VIEW), verbose=True):
    obs = {k: [o for o in (px(*q) for q in v) if o[0] in views] for k, v in OBS.items()}
    obs = {k: v for k, v in obs.items() if v and (k in FIXED or len(v) >= 2)}
    first = [v for v in views if VIEW[v][3]]

    def run(vs, p0, pts0):
        at, n = layout(vs)
        use = {k: [o for o in v if o[0] in vs] for k, v in obs.items()}
        use = {k: v for k, v in use.items() if v and (k in FIXED or len(v) >= 2)}
        free = [k for k in use if k not in FIXED]
        ring = [k for k in RINGS if RINGS[k]["view"] in vs]
        m0 = n + 3 * len(free)
        p = np.zeros(m0 + 3 * len(ring))
        for v in vs:
            m = 6 if VIEW[v][3] else 9
            if v in p0:
                p[at[v]:at[v] + m] = p0[v]
        cams = cams_of(p, vs, at)
        for i, k in enumerate(free):
            p[n + 3 * i:n + 3 * i + 3] = (pts0[k] if k in pts0 else ray_point(cams, use[k])) / 10.0
        for i, k in enumerate(ring):
            p[m0 + 3 * i:m0 + 3 * i + 3] = on_plane(cams[RINGS[k]["view"]], RINGS[k]["c"], 0, RINGS[k]["x"][0]) / 10.0

        def res(p, loss=4.0):
            cams = cams_of(p, vs, at)
            r = [p[:n] * 1e-3]
            r += [(cams[v]["pp"] - PP[v][0]) / PP[v][1] for v in vs if v in PP]
            for i, k in enumerate(list(FIXED) + free):
                X = np.array(FIXED[k], float) if k in FIXED else p[n + 3 * (i - len(FIXED)):n + 3 * (i - len(FIXED)) + 3] * 10.0
                for v, uv in use.get(k, ()):
                    e = project(cams[v], X) - uv
                    m = np.linalg.norm(e)
                    r.append(e if m <= loss else e * np.sqrt(2 * loss * m - loss ** 2) / m)       # Huber
            for i, k in enumerate(ring):
                q, X = RINGS[k], p[m0 + 3 * i:m0 + 3 * i + 3] * 10.0
                c, rr = ring_px(cams[q["view"]], X, q["R"])
                r.append(np.r_[c - q["c"], rr - q["r"], (X[0] - q["x"][0]) / q["x"][1]])
            return np.concatenate(r)

        p = lm(res, p, 300)
        pts = {k: np.array(FIXED[k], float) for k in FIXED}
        pts.update({k: p[n + 3 * i:n + 3 * i + 3] * 10.0 for i, k in enumerate(free)})
        pts.update({k: p[m0 + 3 * i:m0 + 3 * i + 3] * 10.0 for i, k in enumerate(ring)})
        use.update({k: [(RINGS[k]["view"], np.array(RINGS[k]["c"], float))] for k in ring})
        return cams_of(p, vs, at), pts, {v: p[at[v]:at[v] + (6 if VIEW[v][3] else 9)] for v in vs}, use

    # 先解焦距已知的三張，再把其餘照片加進來一起解
    cams, pts, p0, use = run(first, {}, {})
    rest = [v for v in views if v not in first]
    if rest:
        cams, pts, p0, use = run(list(first) + rest, p0, pts)
    if verbose:
        report(cams, pts, use)
    return cams, pts, use


def resect(v, pts):
    """後方交會：三維點固定，只解照片 v 的相機。回傳 (相機, {點名: 誤差 px})。"""
    img, w, h, _, loc, (az, el), f0, pp0 = EXTRA[v]
    pts = {**{k: np.array(q, float) for k, q in KNOWN.items()}, **pts}
    obs = {k: px(*q)[1] for k, q in EXTRA_OBS[v].items()}

    def cam(p):
        return dict(c=np.array(loc) + p[:3] * 10.0, R=rot(p[3:6]) @ base_axes(az, el), size=(w, h),
                    f=f0 * np.exp(p[6]), pp=np.array(pp0) + p[7:9] * 100.0)

    def res(p, loss=4.0):
        c = cam(p)
        r = [p * 1e-3, (c["pp"] - PP[v][0]) / PP[v][1]]
        for k, uv in obs.items():
            e = project(c, pts[k]) - uv
            m = np.linalg.norm(e)
            r.append(e if m <= loss else e * np.sqrt(2 * loss * m - loss ** 2) / m)
        return np.concatenate(r)

    c = cam(lm(res, np.zeros(9), 400))
    return c, {k: float(np.linalg.norm(project(c, pts[k]) - uv)) for k, uv in obs.items()}


def angles(R):
    f = R[2]
    return (np.degrees(np.arctan2(f[0], f[1])), -np.degrees(np.arcsin(f[2])),
            np.degrees(np.arctan2(R[0][2], np.hypot(R[0][0], R[0][1]))))


def report(cams, pts, obs):
    for v, c in cams.items():
        az, el, ro = angles(c["R"])
        print(f"相機 {v:6s} 位置 {np.round(c['c'], 2)}  方位 {az:7.2f}  俯角 {el:5.2f}  側滾 {ro:5.2f}  f {c['f']:.0f}  主點 {np.round(c['pp'])}")
    err = {v: [] for v in cams}
    for k in obs:
        e = [(v, np.linalg.norm(project(cams[v], pts[k]) - uv)) for v, uv in obs[k]]
        for v, x in e:
            err[v].append(x)
        print(f"{k:18s} {np.round(pts[k], 2)}  px " + " ".join(f"{v}:{x:.1f}" for v, x in e))
    for v, e in err.items():
        if e:
            print(f"{v:6s} 均方根 {np.sqrt(np.mean(np.square(e))):.2f} px，最大 {max(e):.2f}，點數 {len(e)}")


def write(cams, pts, obs):
    img = {v: q[0] for v, q in {**VIEW, **EXTRA}.items()}
    d = {"_note": "由 tools/photo3d.py 產生；單位吋、像素；底座平面圖座標（模型座標＝本檔座標＋params.PLAN0）。axes 三列＝相機的右、下、前方向。",
         "cameras": {v: {"img": img[v], "size": list(c["size"]), "f": round(float(c["f"]), 3),
                         "pp": [round(float(x), 3) for x in c["pp"]], "loc": [round(float(x), 4) for x in c["c"]],
                         "axes": [[round(float(x), 7) for x in row] for row in c["R"]]} for v, c in cams.items()},
         "points": {k: {"xyz": [round(float(x), 3) for x in pts[k]],
                        "err_px": {v: round(float(np.linalg.norm(project(cams[v], pts[k]) - uv)), 2) for v, uv in obs[k]}}
                    for k in obs}}
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(d, fh, ensure_ascii=False, indent=1)
    print("已寫入", os.path.relpath(OUT, ROOT))


if __name__ == "__main__":
    a = sys.argv[1:]
    drop = a[a.index("--drop") + 1].split(",") if "--drop" in a else []
    got = solve(tuple(v for v in VIEW if v not in drop))
    for v in EXTRA:
        if v not in drop:
            got[0][v], e = resect(v, got[1])
            report({v: got[0][v]}, {}, {})
            print(f"{v:6s} 後方交會誤差 px " + " ".join(f"{k}:{x:.1f}" for k, x in e.items()))
    if "--write" in a:
        write(*got)
