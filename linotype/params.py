"""中央參數（單位：吋、度）。建立 Blender 物件時才乘上 MM。

座標：X 向右（站在正面看）、Y 向後、Z 向上。原點是核心機構（鑄造、齊行、傳送、凸輪軸）的製圖基準；
地面在 FLOOR_Z，廠方底座平面圖的原點（圓環中心的地面）在 PLAN0。兩者的平移量由五張實機照片聯合解算（tools/photo3d.py）。
證據表：research/notes/07_layout_levels.md、verification/photo3d.json；衝突取捨：sources.md 第四節。
每一行的 A／B／C 是可信度等級。核心高度只有一個絕對基準 Z_CAP，其餘都由它推得。
"""
import csv
import math
import os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MM = 25.4
IN = 1.0

# ── 故意破壞測試用的覆寫（tools/sabotage.py 以環境變數傳入；平常為空） ──
SABOTAGE = os.environ.get("LINOTYPE_SABOTAGE", "")

# 新底座與新支架的開關：2026-12-23 起預設為新外形；LINOTYPE_BASE2=0 只供和舊外形比對，2c 整合後連同舊程式一起刪掉
BASE2 = os.environ.get("LINOTYPE_BASE2", "1") == "1"
# 傳動組右移 2.75 吋、馬達機身加長（docs/segment2d.md 第 0.2 節）；10、11、02、04 都改好以後把預設改成 1，再刪掉舊值
DRIVE2 = os.environ.get("LINOTYPE_DRIVE2", "0") == "1"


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

# ── 地面與底座平面圖（EP31 p.3）原點 ─────────────────────────────
FLOOR_Z = -1.30                                 # 地面 B：照片解算的核心各點都比底座圖低 1.30（殘差 ≤ .12）；總高 79 A → 機頂 77.70
PLAN0 = (0.50, -0.90, FLOOR_Z)                  # 底座圖原點在模型座標的位置：模型＝底座圖＋PLAN0 B


def plan(x, y, z=0.0):
    """底座平面圖座標（EP31 p.3；verification/photo3d.json 也用這組座標）→ 模型座標。"""
    return x + PLAN0[0], y + PLAN0[1], z + PLAN0[2]


# ── 高度鏈 ───────────────────────────────────────────────────────
Z_CAP = 34.72                                   # 夾口蓋頂面，核心高度的唯一基準 B
Z_CAST_REST = Z_CAP - MAT_H                     # 坐在夾口蓋上時的字模底
Z_DEL = Z_CAST_REST - stroke("first_elevator")[0]   # 傳送高度 38.67
Z_CAST = Z_DEL + sorted({r[2] for r in TIMING["first_elevator"]})[1]  # 對齊後 33.48
Z_TRF = Z_DEL + stroke("first_elevator")[1]     # 移轉高度 46.47
Z_ASM = Z_DEL - stroke("assembling_elevator")[1]    # 組字低位 34.40
Z_DIST = 70.70                                  # 分類器梁上字模底 B：三張照片交會前方上、下螺桿中心 Z 72.07／70.82（殘差 ≤ .15）
BOX_SHOULDER = 0.22                             # 分類箱上軌肩高（字模耳要抬過的高度） B：LMP Fig. 4-18 比例
BOX_LIFT = BOX_SHOULDER + 1 / 32                # 抬升行程：耳底高過軌肩 1/32 A（LMP p.255）
BOX_DROP = 0.40                                 # 分類箱內字模低於分類器梁的高度（肩高＋上軌斜面） B：LMP Fig. 4-18、6-18 比例
Z_BOX = Z_DIST - BOX_DROP                       # 第二升降臂上位與分類箱內的字模底 70.30

# ── 字模平面（Y） ────────────────────────────────────────────────
Y_L = -17.0                                     # 組字、傳送、鑄造、移轉共用的字模中心面 B
Y_FACE = Y_L + MAT_BODY / 2                     # 鑄模正面＝字模鑄字邊 −16.719
Y_DIST = 6.80                                   # 分類器梁上字模中心面 B：前方螺桿中心 Y 6.05（±.35）加 SCREW_DY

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
if BASE2:                       # Model 31 實機：正面照 × 右側照交會右軸承塊的軸孔 (−14.77, 14.78)，左軸承筒 Z 14.86 B；LMP 圖上的讀值低約 2 吋，記在 sources.md
    VISE_SHAFT = (-14.80, 14.85)
PLUNGER_D = 1.998               # 柱塞直徑 A
WELL_D = 2.000                  # 井筒內徑 A

# ── 驅動（B，除非另註） ──────────────────────────────────────────
CAM_AXIS = (11.0, 29.8)         # 主凸輪軸（Y, Z）
DRIVE_AXIS = (10.40, 20.80)     # 驅動軸（Y, Z）：EP31 Fig. 6 以多視角相機求解得 Y 10.0–10.6；與主凸輪軸的中心距 9.02 由齒數定，Z 隨之
CAM_GEAR_T = 132                # A
CAM_PINION_T = 12               # 由 11：1
DRIVE_DP = 8
PULLEY_T = 256                  # A
MOTOR_T = 21                    # B
PULLEY_DP = 16
MOTOR_RPM = 850.0               # A
INTER_AXIS = (-9.07, 37.16)     # 中間軸（Y, Z）：四張照片交會；在塔的前方，由塔前的托架承住（EP31 p.24）
# 第二升降臂支點（Y, Z） B ±.4：EP31 Fig. 6 以齒圈 Ø16.125 為尺，量得比驅動軸後 11.2±.5、高 11.9±.3；實機左側照量得比凸輪軸高 3.1–3.2。
# 2026-12-24 由 (21.01, 34.46) 改正，舊值來自沒有定位點的單張相機；推導見 research/notes/07_layout_levels.md §E
SE_PIVOT = (21.45, 32.80)
FE_SHAFT = (16.86, 9.66)        # 第一升降臂與推出桿軸（Y, Z）
JUST_SHAFT = (18.8, 21.0)       # 齊行與夾口閉合桿軸（Y, Z）

# ── 馬達、中間軸與皮帶（多個機構共用；推導與證據見 docs/module_contract.md 第 6 節） ──
# 轉向以「繞 +X（或 +Y）為正」表示。馬達裝在右凸輪軸支架與上蓋上（EP31 p.14），與主凸輪軸幾乎同心（EP31 Fig. 6、11）
MOTOR_C = (MOTOR_T + PULLEY_T) / PULLEY_DP / 2      # 馬達小齒輪與驅動輪的中心距 8.656
MOTOR_AXIS = (DRIVE_AXIS[0] + MOTOR_C * math.cos(math.radians(83)),
              DRIVE_AXIS[1] + MOTOR_C * math.sin(math.radians(83)))     # (11.455, 29.39) B
MOTOR_OD = 11.0                 # 馬達外徑 B：EP31 Fig. 6、11 照片；C52 p.144 背蓋
MOTOR_X = (10.15, 15.10) if DRIVE2 else (10.15, 12.85)              # 馬達機身的 X 範圍：後端 EP31 Fig. 3（10.3–10.55）、前端 Fig. 11（15.0） B ±.4
PULLEY_GEAR_X = (15.81, 16.75) if DRIVE2 else (13.06, 14.00)        # 驅動輪齒圈（面寬 15/16 A）；右面 X：Fig. 11 重解 16.0–17.0 B
MOTOR_PIN_X = (15.75, 16.8125) if DRIVE2 else (13.00, 14.0625)      # 馬達小齒輪（面寬 1 1/16 A）
PULLEY_FACE_D = 14.5            # 驅動輪平皮帶面直徑 C
BELT_MAIN_X = 17.50 if DRIVE2 else 14.75    # 平皮帶中心面 X：穿過 #15 前腹板的開口 16.4–18.9（Fig. 8、11） B；寬 1.2、厚 .18 C
BELT_MAIN = (1.20, 0.18)
RPM = dict(motor=MOTOR_RPM, pulley=-MOTOR_RPM * MOTOR_T / PULLEY_T, inter=-240.0)       # 驅動輪 −69.73、中間軸 −240（C：由分類螺桿轉速反推）
INTER_PULLEY_D = (PULLEY_FACE_D + BELT_MAIN[1]) * RPM["pulley"] / RPM["inter"] - BELT_MAIN[1]    # 中間軸驅動輪直徑 4.09 C
INTER_X = (13.25, 35.625)       # 中間軸兩端：長 22⅜ A；右端與皮帶輪外面齊平（照片外面 X 35.67）
# 分類器皮帶：交叉 V 帶（EP31 Fig. 11），1：1，分類器離合器輪 +240 rpm
# 中間軸右端是雙槽輪 C-1402：交叉皮帶走外（右）槽，內槽空著；疊字器的短皮帶另由左邊的小環輪 D-1282 帶動。
# EP31 Figs. 11、12 原掃描的皮帶線聯合求解：外槽面 35.42 ±.1、環輪面 34.15 ±.1、環輪節圓半徑 1.28 ±.1（search_log S047）
BELT_IDLE_X = 34.87             # 內槽中心面 X（拱架右腿外側面 34.4 之外） B：照片
BELT_GROOVE = .47               # 兩溝中心距 C
BELT_RUN_X = BELT_IDLE_X + BELT_GROOVE      # 外槽中心面 35.34：分類器的交叉皮帶 B：照片
PI_RING_X = (33.97, 34.34)      # D-1282 左右端面 B：EP31 Fig. 9 原掃描；右邊緊接雙槽輪輪轂的大徑段
PI_BELT_X = 34.155              # 疊字器皮帶中心面 B：Fig. 9 的 V 槽中心
PI_RING_D = (1.70, 1.68, 1.156) # D-1282 外徑、節圓徑、內徑 B：Fig. 9 量外徑 1.69–1.70、寬 .37、槽底 1.37；寬徑比 .217、內外徑比 .68 與 C51-2 p.362 單件圖一致
PI_HUB_D = 1.89                 # 雙槽輪輪轂大徑（環輪右邊那一段） B：Fig. 9
DIST_PULLEY_D = (4.50, 4.05)    # 外徑 A、節圓徑 C；中間軸端與分類器端相同
RPM["dist_clutch"] = -RPM["inter"]
# 鍵盤皮帶：中間軸 → 後滾筒軸，同向
BELT_KB_X = 30.82               # 皮帶中心面 X B：EP31 Fig. 9 的皮帶與實機右側照的皮帶輪，都比原先的 31.20 偏左約 .4
KB_PULLEY_D = (2.54 * 7 / 6, 2.54)      # 中間軸端、滾筒軸端節圓徑 B：滾筒端外徑 2.57（實機右側照）、2.65–2.69（EP31 Fig. 6）；中間軸端 H-2075 外徑約 3.3（C52 p.132，和同頁印有外徑的帶輪比）；比值取 280：240 rpm
RPM["kb_roll"] = RPM["inter"] * KB_PULLEY_D[0] / KB_PULLEY_D[1]         # 後滾筒 −280（HL p.17）；前滾筒 +280
KB_ROLL_REAR = (-12.07, 28.71)  # 後滾筒軸 Y, Z B：EP31 Fig. 6 與博物館照片聯合解算
KB_ROLL_FRONT = (-14.97, 28.75)     # 前滾筒軸 B：同上
KB_ROLL_D = 1.0                 # 滾筒直徑 A（HL p.5）
KB_GEAR_X = (29.0, 29.9)        # 兩滾筒的嚙合齒輪 X 範圍 B：照片外面 X 29.9
# 組字器傳動：中間軸 → 螺旋傘齒輪 → 前後向短軸 → 圓皮帶 → 組字皮帶輪軸
ASM_SHAFT = (28.00, INTER_AXIS[1])      # 組字器皮帶輪軸 X, Z（沿 Y 方向） B：照片 Z 36.87；傘齒輪兩軸必須相交，故與中間軸同高 37.16
AS_BEVEL = (28, 15, 10)         # 主動齒數、從動齒數、徑節 C；主動輪在軸的 +X 側，從動輪在中間軸前方
RPM["asm_shaft"] = -240.0 * AS_BEVEL[0] / AS_BEVEL[1]                   # 繞 +Y：−448（正面看逆時針）
BELT_ASM_Y = -14.80             # 圓皮帶中心面 Y（鍵桿前方、面板架後方） B：照片皮帶輪前面 Y −15.29
ASM_PULLEY_D = (3.75, 3.00)     # 節圓徑：DR_AssemblerPulley（外徑 4 1/16 A）、AS_LoosePulley／AS_TightPulley C
RPM["as_pulley"] = RPM["asm_shaft"] * ASM_PULLEY_D[0] / ASM_PULLEY_D[1]     # −560（正面看逆時針） B：HL p.83 建議低於 600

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
# 右支架上蓋兩耳的 3/4 螺栓（A-464）：X、離凸輪軸心的 Y、孔口凸台頂面 Z。螺栓由上往下穿過馬達後蓋的耳、上蓋，鎖進支架（EP5 步驟 44）
CAP_EAR = dict(x=8.20, dy=3.65, z=CAM_AXIS[1] + .70)     # dy：C52 p.142 上蓋 3.64、p.144 馬達後蓋兩耳 3.6–3.75 B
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
# 由立柱往前依序是間隔楔桿、移轉桿、傳送桿 B：EP31 Fig. 2、LMP Fig. 9-17（間隔楔桿在後面，上端越過移轉桿頂再往前彎）
SHAFT_D = dict(fe=1.25, just=1.25, se=1.25, vise=1.25, tr=1.0, dl=1.0, sb=0.875)    # B：EP31 Fig. 1、LMP Fig. 1-13 比例
if BASE2:
    SHAFT_D["vise"] = 0.875     # E-131：C52 p.11 圖的長徑比（全長約 16）與實機軸孔 B
LANE_SBLEV = (-13.45, -12.95)   # 間隔楔長桿
LANE_TRLEV = (-14.20, -13.70)   # 移轉長桿與短臂
LANE_DLLEV = (-15.05, -14.45)   # 傳送長桿
COL = dict(x0=2.30, x1=9.60, y0=-12.50, y1=0.20, z1=44.60)      # 立柱主箱外形 B
FACE_Y = (-16.20, -15.50)       # 面板架前後面 B
BASE_TOP = 18.80                # 底座台面 B
ARM_TOP = 22.80                 # 底座右臂頂面 B：EP31 Fig. 6 與博物館照片聯合解算
ARCH_BACK = 2.95                # 拱架上梁背面的 Y＝分類器梁凸台的座面 C：由 EP5 步驟 40 的 5/8 × 2 1/16 螺栓反推（頭在 Y 1.90，旋入梁 1.0）；照片上這個面被腿擋住

# ── 分類器 ───────────────────────────────────────────────────────
# 手輪中心 B：X 由照片；Y、Z 取前方上、下螺桿的正中間高、往前 .91（同一支離合器軸齒輪要等距咬到兩螺桿齒輪）。
# 照片直接量得 (4.79, 71.16)，差 .31／.27，列入偏離紀錄
DIST_KNOB = (39.49, Y_DIST - 1.70, Z_DIST + 0.73)
SCREW_LEAD = 0.5                # 導程 A
SCREW_OD = 1.0
SCREW_CORE = 0.78
SCREW_DY = 0.79                 # 上、後螺桿到梁中心 B：LMP Fig. 6-18 剖面量得 .77；取 .79 讓牙頂只咬字模耳、不碰字模身
SCREW_LAND = 0.18               # 牙頂寬；牙槽寬＝導程 − 牙頂寬＝.32 C：LMP Fig. 6-18 比例
SCREW_UP_Z = Z_DIST + 1.29      # 上螺桿、後螺桿高 71.99（照片 72.07）
SCREW_LO_Z = Z_DIST + 0.17      # 下螺桿高 70.87（照片 70.82）

# ── 字模庫與槽道 ─────────────────────────────────────────────────
CH_N = 91                       # 槽道 0–90 A
CH_X0 = 9.25                    # 0 號槽中心 X（上緣） B
CH_PITCH_UP = 0.25              # 上緣槽距 A
MAG_SLOPE = 38.5                # 傾角 B：上板 20 顆鉚釘的三維位置擬合 38.48°（離散 .03 吋）
MAG_LO = (-14.66, 52.16)        # 操作中字模庫（最上層）下端的上表面（Y, Z） B：鉚釘面；下緣取最下排鉚釘再往下 1.70 C
MAG_L = 25.30                   # 長 B：20 個字模 × 1.25 ＝ 25.0，加兩端餘量（資料只說略大於 24.5）
MAG_UP = (MAG_LO[0] + MAG_L * math.cos(math.radians(MAG_SLOPE)),
          MAG_LO[1] + MAG_L * math.sin(math.radians(MAG_SLOPE)))    # 上端的上表面 (5.14, 67.91)；照片槽道入口橫條 (4.95, 67.75)
MAG_GAP = 2.5                   # 庫距 A
# 下端每一槽的中心 X。真機的扇形**左右不對稱**（右側斜率 .19–.21、左側 −.09），下端槽距也不相等（窄槽擠、寬槽疏，分隔片與鉚釘那幾列最寬）：
# 28–90 號由博物館 Model 8 的 90 字字模庫下端照片逐槽讀出，以上板鉚釘列（18|19、36|37、54|55、72|73 槽之間）與板緣的三維位置換算，殘差 ≤ .06 吋 B；
# 0–27 號以同一張照片的「槽距對槽寬」關係內插，兩端固定在鉚釘列與板緣 C。推導見 research/notes/13
MAG_LO_X = (
    11.58, 11.71, 11.84, 11.98, 12.12, 12.24, 12.37, 12.51, 12.65, 12.78, 12.92, 13.05, 13.19, 13.34, 13.51, 13.66, 13.82, 13.99, 14.13,
    14.40, 14.55, 14.69, 14.84, 15.00, 15.13, 15.26, 15.41, 15.55, 15.69, 15.85, 16.05, 16.25, 16.45, 16.60, 16.72, 16.84, 16.97,
    17.29, 17.43, 17.56, 17.69, 17.80, 18.01, 18.13, 18.26, 18.39, 18.50, 18.64, 18.84, 18.96, 19.08, 19.20, 19.33, 19.45, 19.57,
    19.82, 19.95, 20.07, 20.20, 20.39, 20.59, 20.77, 20.93, 21.12, 21.30, 21.42, 21.60, 21.77, 21.96, 22.14, 22.34, 22.51, 22.69,
    23.00, 23.20, 23.39, 23.62, 23.82, 24.01, 24.20, 24.38, 24.56, 24.78, 24.96, 25.13, 25.33, 25.54, 25.74, 25.96, 26.16, 26.38)
assert len(MAG_LO_X) == CH_N
MAG_EDGE_LO = (11.05, 27.45)    # 字模庫下端左、右板緣 B：正面照的板緣與鉚釘面交會
MAG_EDGE_UP = (8.83, 32.17)     # 上端左、右板緣 B：同上（照片 8.87、32.17）
MAG_T = 1.0
MAG_PER_CH = 20                 # 每槽字模數 A

# 槽道表：(字元, 耳厚＝槽道寬 − .010 之前的槽道寬)。槽道號就是列序。A（LMP p.271）
# 第 38 槽 figsp（LMP 印 .055）、第 76 槽 W（LMP 印 .110）不是抄錯：依 1966 年表與 pawl 尺寸取 .060、.100（sources.md 矛盾 8、9）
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
KEY_CHANNEL = [0] + list(range(2, CH_N))    # 90 個鍵（逐行由上到下、由左到右）→ 槽道號；鍵 0「e」輪流放 0、1 號槽

DEMO_TEXT = "ETAOIN SHRDLU"
_CAP = {c: i for i, (c, _) in enumerate(CHANNELS) if i >= 61}
DEMO_CHANNELS = [None if c == " " else _CAP[c] for c in DEMO_TEXT]

# 字寬（10 點字體，單位：點）C：Linotype 各字體的字寬表不同，這裡取常見 10 點內文字體的比例；字模體厚＝字寬與耳厚取大者
_SET = dict(zip("e t a o i n s h r d l u c m f w y p v b g k q j x z".split(),
                (4.4, 3.2, 4.6, 5.0, 2.8, 5.4, 4.0, 5.4, 3.9, 5.3, 2.8, 5.5, 4.4, 8.2, 3.1, 7.4, 5.0, 5.3, 5.0, 5.2, 4.9,
                 5.5, 5.2, 2.8, 5.1, 4.4)))
_SET.update(zip("E T A O I N S H R D L U C M F W Y P V B G K Q J X Z".split(),
                (5.9, 6.0, 6.8, 6.8, 3.7, 6.9, 5.3, 7.0, 6.4, 6.6, 5.7, 6.4, 6.7, 8.9, 5.5, 10.0, 6.5, 5.9, 6.6, 6.3, 7.0,
                 6.7, 6.8, 4.2, 6.6, 6.0)))
_SET.update({c: 5.0 for c in "0123456789$*"})
_SET.update({"fi": 5.5, "fl": 5.5, "ff": 6.0, "ffi": 8.3, "ffl": 8.3, "emsp": 10.0, ",": 2.77, ".": 2.77, ":": 3.0,
             ";": 3.0, "?": 4.5, "figsp": 5.0, "(": 3.3, "rule": 3.3, "lq": 2.77, "!": 3.3, "-": 3.3, "thin": 2.5,
             ")": 3.3, "enldr": 5.0, "rq": 2.77, "emldr": 10.0, "oe": 8.5, "ae": 8.5, "&": 7.4, "emdash": 10.0})


def ear_t(ch):
    """字模耳厚（槽道寬減 .010 的滑動間隙）。A"""
    return CHANNELS[ch][1] - 0.010


def mat_w(ch):
    """字模體厚（沿行方向）。"""
    return max(_SET[CHANNELS[ch][0]] * POINT, ear_t(ch))


def ch_x_up(ch):
    """槽道中心在字模庫上端的 X。"""
    return CH_X0 + CH_PITCH_UP * ch


def ch_x_lo(ch):
    """槽道中心在字模庫下端的 X；ch 可為小數（導片所在位置），頭尾之外照最外一格延伸。"""
    i = min(max(int(math.floor(ch)), 0), CH_N - 2)
    return MAG_LO_X[i] + (ch - i) * (MAG_LO_X[i + 1] - MAG_LO_X[i])


# 間隔楔：雙楔。套片在右、長楔在左，外側兩面永遠平行，內側共用一個斜面；長楔往上擠，整支變厚（LMP p.87、INT p.3、Swan p.32）
# 尺寸由 LMP Figs. 1-10、5-17、6-17、7-11、8-11 的剖面與 INT p.3 換算，見 research/notes/11
BAND_T = (0.0375, 0.1035)       # 行內最薄、最厚 A
BAND_RISE = 2.70                # 由最薄到最厚的長楔滑動量 C（S020）：必須小於 BAND_DOWN；太小則長楔頂端會沒有厚度
BAND_EARS = 0.90                # 兩耳外緣寬 B
BAND_EAR_H = 0.091              # 耳高 A
BAND_EAR_T = 0.037              # 耳與兩臂的厚度 C：不超過最薄的 .0375
BAND_SLV_T = 0.0085             # 套片底端的厚度（往上漸厚到 BAND_EAR_T） C
BAND_W = 0.560                  # 長楔寬 B：照片比例 .575；必須不寬於字模體 .562，鎖緊時後緣才不會頂進鑄模正面
BAND_SLEEVE = 1.351             # 套片高（底到耳頂） B：耳底 1.260，剛好高過字模頂 1.25
BAND_DOWN = 2.90                # 正常時長楔底端低於套片底端的距離 B
BAND_L = 3.775                  # 長楔全長 B：頂端在 .875，低於第二升降齒條的底 .904
BAND_N = 12                     # 盒內支數（含示範行用掉的一支）
BAND_TAPER = (BAND_T[1] - BAND_T[0]) / BAND_RISE        # 每吋斜 .0244
BAND_RIGHT = BAND_TAPER * BAND_DOWN - BAND_SLV_T        # 正常時長楔底端右緣突出套片右面的距離 .0624

LINE_W = sum(mat_w(c) for c in DEMO_CHANNELS if c is not None)      # 示範行字模總寬 1.017
BAND_JUST = MEASURE - LINE_W    # 齊行後間隔楔厚度 .0623
BAND_H = (BAND_JUST - BAND_T[0]) / BAND_TAPER       # 齊行時長楔上升量 1.013
Z_JBAR = Z_CAST - BAND_DOWN + BAND_H    # 齊行桿頂面升到頂（撐緊示範行）的高度 31.593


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
BELT_LO = (14.05, 36.32, 1.60)  # 主動輪 X, Z, 半徑 B：EP31 Fig. 12 輪緣；C51 p.229 對正面照換算（notes/14）
BELT_ANGLE = 39.4               # 上帶傾角 B：EP31 Fig. 12 上帶外緣
BELT_LEN = 43.75                # 皮帶長 A（D-4059）；目錄沒說量哪一側，以外側計才與照片的兩輪中心距相符 C
BELT_T = 0.1875                 # 皮帶厚 B：EP31 Fig. 12 可見厚度 .22，上帶外緣離兩輪緣 .225
BELT_W = 0.50                   # 皮帶寬 C（S018）
BELT_R2 = 1.60                  # 惰輪半徑 B：C51 p.204 與主動輪同款三輻；以 3/8-16 軸柱校正
BELT_TENSION = (-0.58, -2.80, 0.86)     # 張力輪：中心相對惰輪的 X、Z，半徑；壓在下行帶外側 B：EP31 Fig. 12（步驟 152）、博物館照片


def belt_loop(c):
    """主動輪到惰輪中心距 c 時的皮帶中線：(總長, [(起點, 終點)×3], 惰輪中心, 張力輪中心)。

    走向：主動輪 → 上帶 → 惰輪 → 張力輪（帶外側，反向繞） → 主動輪；正面看順時針描述，實際行進相反。
    """
    a = math.radians(BELT_ANGLE)
    i = (BELT_LO[0] + c * math.cos(a), BELT_LO[1] + c * math.sin(a))
    t = (i[0] + BELT_TENSION[0], i[1] + BELT_TENSION[1])
    h = BELT_T / 2
    cs = [(BELT_LO[:2], BELT_LO[2] + h), (i, BELT_R2 + h), (t, -(BELT_TENSION[2] + h))]     # 負半徑＝帶從另一側繞
    seg = []
    for k in range(3):
        (c1, q1), (c2, q2) = cs[k], cs[(k + 1) % 3]
        d = (c2[0] - c1[0], c2[1] - c1[1])
        phi = math.atan2(d[1], d[0]) - math.asin((q1 - q2) / math.hypot(*d))
        n = (-math.sin(phi), math.cos(phi))
        seg.append(((c1[0] + n[0] * q1, c1[1] + n[1] * q1), (c2[0] + n[0] * q2, c2[1] + n[1] * q2), phi))
    total = sum(math.dist(s[0], s[1]) for s in seg)
    for k in range(3):
        q = cs[(k + 1) % 3][1]
        turn = seg[k][2] - seg[(k + 1) % 3][2]
        total += abs(q) * ((turn if q > 0 else -turn) % (2 * math.pi))
    return total, [s[:2] for s in seg], i, t


def _belt_c():
    a, b = 15.0, 17.5
    for _ in range(60):
        m = (a + b) / 2
        a, b = (m, b) if belt_loop(m)[0] + math.pi * BELT_T < BELT_LEN else (a, m)      # 外側長＝中線長＋π×厚
    return (a + b) / 2


BELT_C = _belt_c()              # 兩輪中心距：由皮帶長與張力輪繞路解出
IDLER, TENSION = belt_loop(BELT_C)[2:]      # 惰輪中心（Fig. 12 量得 26.46, 46.38）、張力輪中心（可調；Fig. 12 25.77, 43.63，另一台 26.34, 43.60）
BELT_RPM = 560.0                # 主動輪轉速 B：HL p.83 建議低於 600
STAR = (11.02, 34.60, 0.50)     # 星輪 X, Z, 半徑（外徑 1 吋 A） B
STAR_ARMS = 4                   # A
# 星輪傳動（標準速度 D-6437，不是 fast speed）：皮帶輪齒輪 → 複合齒輪大齒‖小齒 → 惰輪一 → 惰輪二 → 星輪小齒輪。
# 外嚙合四次，星輪與皮帶輪同向。26 齒是數出來的（B）；32、52 由軸距反推（C）。見 research/notes/14 第 3 節
AS_GEARS = (32, 52, 26, 26, 26, 26)
AS_GEAR_DP = 24                 # B：26 齒小齒輪外徑
STAR_RPM = BELT_RPM * AS_GEARS[0] / AS_GEARS[1] * AS_GEARS[2] / AS_GEARS[5]     # 星輪轉速 344.6 C


def _as_axes(a=210.0, b=299.5):
    """(皮帶輪軸, 複合齒輪, 惰輪一, 惰輪二, 星輪軸) 的 (X, Z)。

    a、b 是「皮帶輪軸 → 複合齒輪」「複合齒輪 → 惰輪一」的方位角（C51 p.229 背面照擬合）；惰輪二取兩圓下方的交點。
    """
    r = lambda i, j: (AS_GEARS[i] + AS_GEARS[j]) / AS_GEAR_DP / 2
    go = lambda p, d, q: (p[0] + d * math.cos(math.radians(q)), p[1] + d * math.sin(math.radians(q)))
    c = go(BELT_LO[:2], r(0, 1), a)
    i = go(c, r(2, 3), b)
    s = STAR[:2]
    ra, rb, d = r(3, 4), r(4, 5), math.dist(i, s)
    x = (ra ** 2 - rb ** 2 + d ** 2) / 2 / d
    h = math.sqrt(ra ** 2 - x ** 2)
    e = ((s[0] - i[0]) / d, (s[1] - i[1]) / d)
    return BELT_LO[:2], c, i, min(((i[0] + e[0] * x - k * e[1] * h, i[1] + e[1] * x + k * e[0] * h) for k in (1, -1)), key=lambda p: p[1]), s


AS_AXES = _as_axes()
X_LINE_ASM = STAR[0] - STAR[2]  # 組字中行右端面的 X（星輪推到底的位置）10.52
ELEV_X = (5.20, 10.87)          # 組字升降架左右端 B：右端由 WP、LINE49 兩張照片（notes/14）
# 入口板轉彎處（字模庫中心線延長到 Y_L）的高度 49.66 B；LINE49 蓋板鉸鏈 Z 49.06
ENT_BEND_Z = MAG_LO[1] - MAG_T / 2 * math.cos(math.radians(MAG_SLOPE)) \
    + (Y_L - MAG_LO[0] - MAG_T / 2 * math.sin(math.radians(MAG_SLOPE))) * math.tan(math.radians(MAG_SLOPE))
X_JAW = (-7.40, -1.80)          # 第一升降夾板左右端 B
X_TRF_FINGER = -7.375           # 移轉滑座手指右面（正常位置，距通道左端 5⅝ 吋） A
X_CHANNEL = -1.75               # 中間通道（前板 31）左端 B
X_SE_BAR = (-1.74, 3.75)        # 第二升降齒條左右端 B：左端緊接中間桿 pawl；C51-2 p.274 換算長 5.45，容得下 30 em
DELIVERY_TRAVEL = stroke("delivery")[1]
X_DEL_FINGER = X_JAW[1] - 13 / 32 + DELIVERY_TRAVEL     # 傳送短指左面（右端等待位置）10.664；左端時在夾板右端內側 13/32 A
X_SHOULDER = 8.10               # 分類箱軌肩（抬升位置，字模右面貼住） B


def rad(d):
    return d * math.pi / 180.0
