"""中央參數（單位：吋、度）。建立 Blender 物件時才乘上 MM。

座標：X 向右（站在正面看）、Y 向後、Z 向上；原點在底座圓環中心的地面。
證據表：research/notes/07_layout_levels.md；衝突取捨：sources.md 第四節。
每一行的 A／B／C 是可信度等級。高度只有一個絕對基準 Z_CAP，其餘都由它推得。
"""
import csv
import math
import os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MM = 25.4
IN = 1.0

# ── 故意破壞測試用的覆寫（tools/sabotage.py 以環境變數傳入；平常為空） ──
SABOTAGE = os.environ.get("LINOTYPE_SABOTAGE", "")


# ── 時序表：所有行程幅度的唯一來源 ─────────────────────────────
def _timing():
    out = {}
    with open(os.path.join(ROOT, "timing.csv"), encoding="utf-8") as f:
        for r in csv.DictReader(f):
            out.setdefault(r["變數"], []).append(
                (float(r["起始"]), float(r["結束"]), float(r["起始值"]),
                 float(r["結束值"]), r["運動規律"], r["單位"], r["主控"], r["動作"]))
    return out


TIMING = _timing()


def stroke(var):
    v = [x for r in TIMING[var] for x in r[2:4]]
    return min(v), max(v)


# ── 字模（LMP Fig. 1-1、2-2；A 除非另註） ────────────────────────
MAT_H = 1.25            # 高 A
MAT_EARS = 0.750        # 耳到耳寬 A
MAT_BODY = 0.562        # 體寬 A
MAT_UEAR = 0.266        # 上耳高 A
MAT_LEAR = 0.125        # 下耳高 A
MAT_CHAR_DEPTH = 0.043  # 字面凹深 A
MAT_TWO_LETTER = 7 / 32  # 兩字距離 A
MAT_CONST = MAT_LEAR + 7 / 16   # 字模底到鑄模固定邊 A（由下耳上緣起算）
V_HALF_ANGLE = 32.0     # V 口半角（夾角 64 度）B
V_PITCH = 0.050         # 齒的垂直間距 A
V_TIP_GAP = 1 / 32      # V 底兩側齒尖距 B
V_DEPTH = 0.36          # V 口深 B
N_TEETH = 7

# ── 高度鏈 ───────────────────────────────────────────────────────
Z_CAP = 34.72                                   # 夾口蓋頂面，唯一絕對基準 B
Z_CAST_REST = Z_CAP - MAT_H                     # 坐在夾口蓋上時的字模底
Z_DEL = Z_CAST_REST - stroke("first_elevator")[0]   # 傳送高度 38.67
Z_CAST = Z_DEL + sorted({r[2] for r in TIMING["first_elevator"]})[1]  # 對齊後 33.48
Z_TRF = Z_DEL + stroke("first_elevator")[1]     # 移轉高度 46.47
Z_ASM = Z_DEL - stroke("assembling_elevator")[1]    # 組字低位 34.40
Z_DIST = 71.70                                  # 分類器梁上字模底 B（手輪軸 72.43）

# ── 字模平面（Y） ────────────────────────────────────────────────
Y_L = -17.0                                     # 組字、傳送、鑄造、移轉共用的字模中心面 B
Y_FACE = Y_L + MAT_BODY / 2                     # 鑄模正面＝字模鑄字邊 −16.719
Y_DIST = 12.60                                  # 分類器梁上字模中心面 B

# ── 鑄造（LMP Fig. 1-13、4-2、7-10） ─────────────────────────────
MOLD_T = 0.875                  # 鑄模前後厚 A
SLUG_H = 0.918                  # 鉛條高（type high） A
POINT = 0.013837                # 1 點 A
SLUG_PT = 10                    # 示範鉛條點數
SLUG_T = SLUG_PT * POINT        # 鉛條厚
MEASURE = 6.5 * 12 * POINT      # 示範行寬 6½ pica
DISK_X = -4.70                  # 模盤中心 B
SLOT_R = 5.70                   # 固定邊到模盤中心 B
Z_CONST = Z_CAST + MAT_CONST    # 鑄造時固定邊高度
DISK_Z = Z_CONST - SLOT_R       # 模盤中心高
DISK_T = 124                    # 模盤齒數 B
DISK_DP = 9                     # 徑節 B：L49 照片量得盤緣半徑 7.04、盤心到小齒輪軸 8.67（見 09 筆記第 7 節）
DISK_PR = DISK_T / DISK_DP / 2
DISK_OR = DISK_PR + 1 / DISK_DP
MOLD_STROKE = stroke("mold_slide")[1]           # 模滑座行程 .625
X_RJAW = -2.20                  # 右夾口面（固定邊） B
X_EJ = DISK_X + SLOT_R          # 推出位置固定邊的 X（1.00）
PINION_T = 31                   # 模盤小齒輪 B（4：1，A）
PINION_C = (DISK_T + PINION_T) / DISK_DP / 2
PINION_Z = DISK_Z - 0.62                        # 長軸（手輪軸）高 27.72 B：L49 照片
PINION_X = DISK_X - math.sqrt(PINION_C ** 2 - 0.62 ** 2)    # −13.29 B
MT_SPUR = (44, 22)              # 模盤轉動正齒輪 22 號（短軸）／23 號（長軸）B：LMP Fig. 5-12 數齒
MT_SPUR_DP = 10                 # 同圖以傘齒輪外徑校正得 9.9 B
MT_BEVEL = (105, 14)            # 齒環當量齒數／傘齒輪齒數：14 由 EP31 Fig. 1 照片數得 A；105＝360°÷(24°/7) B
MT_BEVEL_DP = 6.25              # 大端徑節 B：齒環外徑 ≈8.5（C52 p.136）、傘齒輪外徑 ≈2.55（EP31 Fig. 1）

# 鍋、泵、鎖緊桿的支點（Y, Z） B
POT_WELL_Y = -4.79
PUMP_PIVOT = (6.66, 37.96)
PUMP_ROLL = (4.37, 33.53)
PUMP_ROLL_R = 1.03
PUMP_PIN = (-4.50, 40.45)
POTLEV_PIVOT = (0.46, 34.94)
POTLEV_ROLL = (2.83, 30.58)
POTLEV_ROLL_R = 1.17
POTLEV_END = (2.21, 22.16)
VISE_SHAFT = (-15.20, 13.00)    # 夾口架軸＝鍋腳支軸（圖上 −15.57, 12.48 ±4 %；取此值讓第一升降長桿能從下方通過）
PLUNGER_D = 1.998               # 柱塞直徑 A
WELL_D = 2.000                  # 井筒內徑 A

# ── 驅動（B，除非另註） ──────────────────────────────────────────
CAM_AXIS = (11.0, 29.8)         # 主凸輪軸（Y, Z）
DRIVE_AXIS = (11.95, 20.83)     # 驅動軸（Y, Z）
CAM_GEAR_T = 132                # A
CAM_PINION_T = 12               # 由 11：1
DRIVE_DP = 8
PULLEY_T = 256                  # A
MOTOR_T = 21                    # B
PULLEY_DP = 16
MOTOR_RPM = 850.0               # A
INTER_AXIS = (-5.04, 37.04)     # 中間軸（Y, Z）
SE_PIVOT = (21.44, 32.85)       # 第二升降臂支點（Y, Z）
FE_SHAFT = (16.86, 9.66)        # 第一升降臂與推出桿軸（Y, Z）
JUST_SHAFT = (18.8, 21.0)       # 齊行與夾口閉合桿軸（Y, Z）

# ── X 向配置（主凸輪軸一帶；證據與推導見 research/notes/09_cam_lane_layout.md） ──
# 凸輪 1 在左支架外側：C52 p.136 總圖（軸頸在凸輪 1 與 3 之間）、EP31 Fig. 1（下軸伸出左支架外）
# 齒環的齒朝右（LMP Fig. 5-12 後視圖、EP31 Fig. 1）；傘齒輪與方塊位在齒環（3）與凸輪 4 之間的槽內
MT_SHORT = (PINION_X + math.sqrt((sum(MT_SPUR) / MT_SPUR_DP / 2) ** 2 - (CAM_AXIS[1] - PINION_Z) ** 2), CAM_AXIS[1])
MT_RING_R = MT_BEVEL[0] / MT_BEVEL_DP / 2       # 齒環大端節圓半徑 8.40
MT_RING_X = MT_SHORT[0] - MT_BEVEL[1] / MT_BEVEL_DP / 2     # 大端節圓所在的 X（−11.85）
CAM_X = {1: (-18.70, -17.30), 2: (-13.65, -12.70), 3: (-12.65, -11.50), 4: (-9.35, -8.50),
         5: (-8.40, -7.45), 6: (-7.20, -6.30), 7: (-5.70, -4.70), 8: (-4.45, -3.50),
         9: (-3.35, -1.75), 10: (0.80, 1.90)}
CAM_SHAFT_D = 3.25              # 主凸輪軸直徑 B：C52 p.136 以大齒輪外徑 16.75 校正得 3.2；LMP Fig. 1-13 為 3.3
CAM_SHAFT_X = (-18.95, 9.95)    # 主凸輪軸兩端 B
BRK_L = (-16.20, -12.90)        # 左支架主軸承的 X 範圍 B
BRK_R = (6.60, 9.80)            # 右支架主軸承的 X 範圍 B
SE_SHAFT_X = (-15.35, 7.775)    # 第二升降臂軸兩端：長 23⅛ A（兩端各插入支架軸承）
JUST_SHAFT_X = (-16.30, 9.90)   # 齊行軸兩端 B
FE_SHAFT_X = (-20.50, 11.20)    # 第一升降臂與推出桿共用軸兩端 B
LANE_EJ = (-1.35, -0.50)        # 推出桿所在的 X 道（大齒輪右側與凸輪 10 之間）
LANE_MCL = (-1.65, -0.45)       # 鑄模凸輪桿所在的 X 道（在推出桿前方，Y 4–6）
LANE_EJLINK = (-0.40, 0.25)     # 推出連桿
LANE_SHOE = (-0.40, 0.70)       # 推出桿回位片與凸輪 10 左側凸耳
LANE_SE = (0.65, 1.95)          # 第二升降長桿
LANE_FEAUX = (-20.40, -18.95)   # 第一升降輔助桿（凸輪 1 外側，滾子伸進凸輪 1 的道）

# 桿軸直徑與立柱前方三支長桿的 Y 道（面板架背面 Y −15.5、立柱前面 Y −12.5 之間）
SHAFT_D = dict(fe=1.25, just=1.25, se=1.25, vise=1.25, tr=1.0, dl=1.0, sb=0.875)    # B：EP31 Fig. 1、LMP Fig. 1-13 比例
LANE_TRLEV = (-13.45, -12.95)   # 移轉長桿與短臂
LANE_SBLEV = (-14.20, -13.70)   # 間隔楔長桿
LANE_DLLEV = (-15.05, -14.45)   # 傳送長桿
COL = dict(x0=2.30, x1=9.60, y0=-12.50, y1=0.20, z1=44.60)      # 立柱主箱外形 B
FACE_Y = (-16.20, -15.50)       # 面板架前後面 B
BASE_TOP = 18.80                # 底座台面 B
ARM_TOP = 20.50                 # 底座右臂頂面 B：EP31 Fig. 6

# ── 分類器 ───────────────────────────────────────────────────────
DIST_KNOB = (40.73, 10.90, 72.43)               # 手輪中心 B
SCREW_LEAD = 0.5                # 導程 A
SCREW_OD = 1.0
SCREW_CORE = 0.78
SCREW_DY = 0.767                # 上、後螺桿到梁中心 B
SCREW_UP_Z = Z_DIST + 1.29      # 上螺桿、後螺桿高 72.99
SCREW_LO_Z = Z_DIST + 0.17      # 下螺桿高 71.87

# ── 字模庫與槽道 ─────────────────────────────────────────────────
CH_N = 91                       # 槽道 0–90 A
CH_X0 = 9.25                    # 0 號槽中心 X（上緣） B
CH_PITCH_UP = 0.25              # 上緣槽距 A
MAG_SLOPE = 37.0                # 傾角 B
MAG_UP = (8.5, 68.0)            # 操作中字模庫上端（Y, Z） B
MAG_LO = (-11.3, 53.1)          # 下端
MAG_L = 24.75                   # 長 A
MAG_GAP = 2.5                   # 庫距 A
MAG_LO_RATIO = 0.68             # 下緣與上緣寬度比 B
MAG_T = 1.0
MAG_PER_CH = 20                 # 每槽字模數 A

# 槽道表：(字元, 耳厚＝槽道寬 − .010 之前的槽道寬)。槽道號就是列序。A（LMP 90 槽表）
CHANNELS = [
    ("e", .050), ("e", .050), ("t", .050), ("a", .060), ("o", .050), ("i", .040),
    ("n", .060), ("s", .050), ("h", .060), ("r", .050), ("d", .060), ("l", .040),
    ("u", .070), ("c", .060), ("m", .090), ("f", .050), ("w", .090), ("y", .060),
    ("p", .060), ("v", .060), ("b", .060), ("g", .060), ("k", .070), ("q", .060),
    ("j", .040), ("x", .070), ("z", .050), ("fi", .060), ("fl", .060), ("ff", .070),
    ("ffi", .090), ("ffl", .090), ("emsp", .090), (",", .040), (".", .040), (":", .050),
    (";", .050), ("?", .060), ("figsp", .060), ("(", .040), ("rule", .040), ("lq", .040),
    ("!", .050), ("-", .040), ("thin", .040), (")", .040), ("enldr", .055), ("rq", .040),
    ("*", .055), ("1", .055), ("2", .055), ("3", .055), ("4", .055), ("5", .055),
    ("6", .055), ("7", .055), ("8", .055), ("9", .055), ("0", .055), ("$", .055),
    ("emldr", .100), ("E", .090), ("T", .080), ("A", .090), ("O", .080), ("I", .060),
    ("N", .090), ("S", .070), ("H", .100), ("R", .090), ("D", .090), ("L", .080),
    ("U", .090), ("C", .070), ("M", .100), ("F", .080), ("W", .100), ("Y", .090),
    ("P", .080), ("V", .090), ("B", .080), ("G", .080), ("K", .090), ("Q", .080),
    ("J", .060), ("X", .090), ("Z", .070), ("oe", .090), ("ae", .090), ("&", .060),
    ("emdash", .090),
]
assert len(CHANNELS) == CH_N

DEMO_TEXT = "ETAOIN SHRDLU"
_CAP = {c: i for i, (c, _) in enumerate(CHANNELS) if i >= 61}
DEMO_CHANNELS = [None if c == " " else _CAP[c] for c in DEMO_TEXT]


def teeth_of(channel):
    """槽道 n 的字模保留的齒（n+2 的二進位；第 1 齒在最上緣）。A（LMP p.271）"""
    code = channel + 2
    keep = [bool(code >> k & 1) for k in range(N_TEETH)]
    if SABOTAGE.startswith("tooth:"):
        ch, k = (int(v) for v in SABOTAGE.split(":")[1].split(","))
        if ch == channel:
            keep[k - 1] = not keep[k - 1]
    return keep


# ── 組字 ─────────────────────────────────────────────────────────
BELT_LO = (14.30, 35.70, 1.60)  # 主動輪 X, Z, 半徑 B
BELT_ANGLE = 41.3               # 上帶傾角 B
BELT_LEN = 43.75                # A
STAR = (11.35, 34.60, 0.50)     # 星輪 X, Z, 半徑 B
ELEV_X = (5.5, 10.9)            # 組字升降架左右端 B
X_TRF_FINGER = -7.375           # 移轉滑座手指右面（正常位置，距通道左端 5⅝ 吋） A
X_CHANNEL = -1.75               # 中間通道左端 B
DELIVERY_TRAVEL = stroke("delivery")[1]


def rad(d):
    return d * math.pi / 180.0
