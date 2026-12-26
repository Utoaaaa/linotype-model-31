"""影片與靜態圖的分鏡表（純資料，不需要 bpy）。算圖由 tools/film.py，合成與登錄由 tools/deliver.py。

時間：t 是 .blend 時間軸上的秒數（第 1 格＝0 秒）；sec 是這個鏡頭在影片裡的長度，兩者不同就是慢動作或快轉。
相機：[(比例 0–1, 眼, 目標, 焦距)…]，單位吋，中間以平滑曲線內插。
clip：剖面。[(軸, 值, 移除側)]，移除的是各條件同時成立的區域；whole 列出不剖開的零件。只在算圖時改材質，不存檔。
"""
from dataclasses import dataclass, field

FPS = 24


@dataclass
class Shot:
    key: str
    title: str                          # 字幕；空字串＝不加
    t: tuple                            # (起, 訖) 秒，相對於 seg 的起點
    sec: float
    cams: list
    seg: str = "cycle"                  # cycle、teardown、again（場景屬性 segments）
    hide: tuple = ()
    clip: tuple = ()
    whole: tuple = ()
    groups: tuple = ()                  # 只顯示這些機構；空＝全部
    note: str = ""                      # 第二行小字（例如「金屬流動為示意」）
    extra: dict = field(default_factory=dict)

    @property
    def frames(self):
        return round(self.sec * FPS)

    def time(self, k):
        """第 k 格（0 起算）的時間軸秒數。"""
        return self.t[0] + (self.t[1] - self.t[0]) * k / max(1, self.frames - 1)


def smooth(x):
    return x * x * (3 - 2 * x)


def camera(shot, k):
    """第 k 格的 (眼, 目標, 焦距)。兩個關鍵點之間緩起緩停；三個以上用 Catmull-Rom，途中不停頓。"""
    c, u = shot.cams, k / max(1, shot.frames - 1)
    flat = lambda q: [*q[1], *q[2], q[3]]
    if len(c) == 1:
        v = flat(c[0])
    elif len(c) == 2:
        s = smooth(u)
        v = [a + (b - a) * s for a, b in zip(flat(c[0]), flat(c[1]))]
    else:
        i = max(j for j in range(len(c) - 1) if c[j][0] <= u + 1e-9)
        x0, x1 = c[i][0], c[i + 1][0]
        s, h = (u - x0) / (x1 - x0), x1 - x0
        a, b = flat(c[i]), flat(c[i + 1])

        def slope(j):                   # 頭尾速度為零：鏡頭緩起緩停
            if j in (0, len(c) - 1):
                return [0.0] * 7
            return [(q - p) / (c[j + 1][0] - c[j - 1][0]) for p, q in zip(flat(c[j - 1]), flat(c[j + 1]))]
        m, n = slope(i), slope(i + 1)
        v = [(2 * s ** 3 - 3 * s * s + 1) * a[q] + (s ** 3 - 2 * s * s + s) * h * m[q] + (3 * s * s - 2 * s ** 3) * b[q] + (s ** 3 - s * s) * h * n[q] for q in range(7)]
    return v[:3], v[3:6], v[6]


def still(key, t, eye, target, lens, **kw):
    return Shot(key, "", (t, t), 1 / FPS, [(0, eye, target, lens)], **kw)


def cam_t(deg):
    """主凸輪角度 → 時間軸秒數。"""
    from . import demo
    return demo.schedule()["cam0"] + deg / 360.0 * demo.CYCLE_S


# 組字入口與組字器前面的護蓋：真機打開或拿掉才看得到字模落下
FRONT = ("AS_EntranceCover", "AS_CoverHinge", "AS_CoverHingePin", "AS_CoverHingePinLong", "AS_CoverFrame", "AS_CoverFramePin", "AS_CoverSupport", "AS_CoverSupportWasher", "AS_BufferBar",
         "AS_CoverBuffer", "AS_CoverLatch", "AS_AssemblerCover", "AS_FacePlateCover", "AS_CoverPost", "AS_CoverHandle", "AS_CoverLever", "AS_CoverSpring", "AS_CoverSpringEye", "AS_CoverStop")
# 分類桿前面的兩支螺桿與護罩：擋住掛在分類桿上的字模（後螺桿留著，看得到是誰在推）
SCREWS = ("DI_ScrewFrontUpper", "DI_ScrewFrontLower", "DI_Guard", "DI_ScrewGuardShaft", "DI_ScrewGuardArm", "DI_ScrewGuardStop", "DI_ScrewGuardPin")
# 左大梁上的電氣盒與軟管：從左上方看鍋與模盤時擋在前面
BOXES = ("CA_ControlBox", "CA_ControlBoxDoor", "CA_ControlBoxLatch", "CA_PilotLamp", "CA_ToggleSwitch", "CA_MouthThermostat", "CA_MouthThermostatBracket", "CA_MouthThermostatDial",
         "CA_MouthThermostatLabel", "CA_Conduit", "CA_ConduitClip", "CA_ThermostatConduit")
FILMS = {
    # 完整循環：前段分站跟著同一行字走，最後一個鏡頭是不剪接的實際速度
    "full_cycle": [
        Shot("open", "Linotype Model 31", (0.0, .45), 4.0, [(0, (-70, -172, 76), (8, -4, 40), 46), (1, (-22, -180, 62), (9, -4, 40), 46)], note="示範行：ETAOIN SHRDLU"),
        Shot("keys", "按鍵：每按一次，擒縱機構放出一個字模", (.45, 3.4), 7.0, [(0, (6, -78, 57), (16, -17, 37.5), 34), (1, (20, -74, 57), (17, -17, 38), 35)], hide=FRONT, note="組字入口的護蓋已拿掉"),
        # 跟著最後兩片字模（N、U 之前的一片先走）：6.00–6.45 秒由擒縱口落到組字器
        Shot("fall", "字模落到輸送皮帶，滑進組字器", (5.55, 6.60), 9.0, [(0, (24, -54, 50), (20.5, -17, 46.5), 54), (.45, (22, -52, 49), (19.5, -17, 45.5), 54), (.62, (20, -50, 48), (18.5, -17, 45), 56), (.80, (12, -46, 41), (13, -17, 38), 60), (1, (8, -44, 38), (10.8, -17, 35.6), 66)], hide=FRONT, note="慢動作；組字入口的護蓋已拿掉"),
        Shot("raise", "組字升降架升起，傳送臂把整行送到夾口", (6.6, 9.2), 6.0, [(0, (10, -56, 42), (9, -17, 37), 50), (1, (-8, -58, 42), (1, -17, 38), 46)]),
        Shot("descend", "第一升降臂下降，字模行對正鑄模", (9.0, cam_t(95)), 6.0, [(0, (6, -48, 46), (-3, -17, 37.5), 60), (1, (2, -44, 43), (-3.5, -16.5, 33.5), 72)], clip=(("y", -17.1, "-"), ("z", 33.1, "+")), note="夾板前側剖開，才看得到字模行"),
        Shot("cast", "齊行、鎖緊、壓入熔鉛", (cam_t(85), cam_t(200)), 7.0, [(0, (-46, -22, 62), (-5, -5, 34), 52), (1, (-38, -30, 58), (-4.5, -6, 34), 56)], hide=BOXES, note="左大梁上的控制盒與溫控盒已拿掉"),
        Shot("turn", "鑄模盤轉四分之三圈，背刀修平鉛條底面", (cam_t(195), cam_t(272)), 4.5, [(0, (-38, -30, 58), (-4.5, -12, 31), 62), (1, (-42, -22, 52), (-5, -13, 29), 62)], hide=BOXES, note="左大梁上的控制盒與溫控盒已拿掉"),
        Shot("eject", "推出片把鉛條推過左右修刀，滑進收集盤", (cam_t(268), cam_t(346)), 7.0, [(0, (-30, -36, 36), (1.0, -19, 26), 84), (.55, (-30, -40, 37), (1.0, -20.5, 25.2), 76), (1, (-26, -48, 40), (1.0, -23, 23.5), 66)],
             clip=(("x", .985, "-"), ("y", -14.4, "-")), note="夾口架在鉛條左邊剖開"),
        Shot("transfer", "第二升降臂把字模送上分類器", (cam_t(250), cam_t(360)), 7.0, [(0, (-52, -62, 60), (0, -10, 52), 46), (1, (-44, -40, 80), (4, 2, 66), 48)]),
        Shot("sort", "分類：齒形失去支撐的地方就是自己的槽道", (18.4, 30.6), 13.0, [(0, (4, -34, 77), (10, 6.8, 69.8), 58), (1, (21, -27, 74), (24, 5, 69), 62)], hide=SCREWS, note="前面兩支分類螺桿與護罩已拿掉，才看得到字模"),
        Shot("again", "同一個循環，實際速度", (0.0, 31.0), 31.0, [(0, (-70, -172, 76), (8, -4, 40), 46), (.5, (6, -184, 64), (9, -4, 40), 46), (1, (88, -166, 82), (11, -3, 40), 45)]),
    ],
    # 剖面慢動作：沿行長中央縱剖，看喉管、鑄模、字模行與柱塞
    "section_slow": [
        Shot("wedge", "齊行：齊行桿把間隔楔往上頂，整行撐滿行長", (cam_t(30), cam_t(125)), 8.0, [(0, (-7, -52, 37), (-1.5, -17, 32.5), 80), (1, (3, -50, 36), (-1.0, -17, 32.5), 92)], clip=(("y", -17.0, "-"),), note="前半剖開；字模與間隔楔從中間剖切"),
        Shot("lock", "鍋往前擺，噴口、鑄模與字模行鎖緊", (cam_t(60), cam_t(134)), 7.0, [(0, (52, -26, 46), (-4.7, -5, 34), 50), (1, (40, -18, 40), (-4.7, -7, 33), 56)], clip=(("x", -4.7, "+"),), note="沿柱塞中心縱剖"),
        Shot("pour", "柱塞下壓，熔鉛經喉管進入鑄模", (cam_t(132), cam_t(192)), 9.0, [(0, (40, -18, 40), (-4.7, -7, 33), 56), (1, (30, -17, 37), (-4.7, -9, 32.5), 58)], clip=(("x", -4.7, "+"),), note="熔鉛流動為示意，不是流體模擬"),
    ],
    # 拆解與組裝：時間軸的 teardown 段（停 1、拆 90、停 4、裝 50、停 1 秒），之後接裝回後再運轉
    "disassembly": [
        Shot("apart", "拆解：依真實可拆順序", (0.0, 91.0), 40.0, [(0, (-60, -190, 90), (9, 0, 42), 46), (.5, (20, -260, 120), (12, 0, 48), 40), (1, (150, -280, 170), (14, 0, 48), 38)], seg="teardown"),
        Shot("all", "全部零件", (91.0, 95.0), 6.0, [(0, (150, -280, 170), (14, 0, 48), 38), (1, (190, -240, 160), (14, 0, 48), 38)], seg="teardown"),
        Shot("back", "依原路裝回", (95.0, 146.0), 22.0, [(0, (190, -240, 160), (14, 0, 48), 38), (.6, (60, -240, 110), (12, 0, 46), 42), (1, (-60, -190, 90), (9, 0, 42), 46)], seg="teardown"),
        Shot("run", "裝回後繼續運轉", (0.0, 31.0), 16.0, [(0, (-60, -190, 90), (9, 0, 42), 46), (1, (-30, -170, 66), (9, -2, 42), 56)], seg="again"),
    ],
}

STILLS = [
    still("00_Whole", 7.3, (-78, -174, 78), (8, -3, 39), 45),
    still("01_Keyboard", 1.3, (6, -70, 54), (18.5, -19, 29), 60),
    still("02_Magazine", 1.3, (-26, -66, 88), (20, -6, 60), 58),
    still("03_Assembling", 5.4, (-4, -52, 42), (13, -17, 39), 52, hide=FRONT),
    still("04_Delivery", 8.2, (-16, -56, 50), (3, -16, 40), 60),
    still("05_Justification", cam_t(118), (3, -50, 36), (-1.0, -17, 32.5), 84, clip=(("y", -17.0, "-"),)),
    still("06_Casting", cam_t(155), (38, -22, 41), (-4.7, -4, 33), 54, clip=(("x", -4.7, "+"),)),
    still("07_EjectionTrim", cam_t(326), (15, -54, 46), (0, -21, 25.5), 56),
    still("08_Recovery", cam_t(300), (-52, -50, 66), (0, -8, 56), 56),
    still("09_Distributor", 24.0, (5, -36, 78), (14.5, 6.8, 69.8), 50, hide=SCREWS),
    still("10_Drive", cam_t(150), (-52, 78, 52), (0, 12, 32), 58),
    still("11_FrameCovers", 0.0, (96, -150, 76), (12, -2, 40), 46),
]


def total(name):
    return sum(s.frames for s in FILMS[name])


def locate(name, n):
    """影片第 n 格（0 起算）→ (鏡頭, 鏡頭內的格數)。"""
    for s in FILMS[name]:
        if n < s.frames:
            return s, n
        n -= s.frames
    raise IndexError(n)
