"""示範流程：主控變數與影片時間的對應，以及鍵盤、星輪、分類螺桿的共同節拍。

五個主控變數（都由影片時間 t 決定，也可以各自手動拉動）
- kbd：組字時間（秒）。按鍵、鍵盤凸輪、擒縱、落下、組字升降架、傳送。
- cam：主凸輪角 0–360 度。鑄造循環的唯一主控。
- dist：分類時間（秒）。抬升、螺桿輸送、落回字模庫。
- drive：連續運轉時間（秒）＝影片時間。馬達、皮帶、星輪、橡膠滾筒、分類螺桿。
- disasm：拆解進度（0–1），見 linotype/explode.py。

銜接：整行送到第一升降夾口時起動主凸輪；第二升降臂把字模交給分類箱後分類開始。
星輪與分類螺桿掛在 drive，字模的動作掛在 kbd／dist，所以兩者的相位由下面的起始時刻保證。
"""
import math

from . import params as P

# ── 節拍 ─────────────────────────────────────────────────────────
KEY_DT = P.TIMING["key_press"][0][1]        # 兩次按鍵的間隔 .42 s
KEY0 = 0.30                                 # 第一次按鍵（kbd）
N_KEYS = len(P.DEMO_CHANNELS)
CAM_TURN = P.TIMING["keyboard_cam"][0][1]   # 鍵盤凸輪轉一圈 .24 s
SB_TURN = P.TIMING["spaceband_cam"][0][1]   # 間隔楔凸輪轉一圈 .28 s：比字模鍵的大
KEY_DROP = 0.030                            # 按下 → 凸輪落到滾筒上開始轉
KEY_REL = 0.100                             # 按下 → 前擋低於字模下耳，字模開始滑
KEY_HOLD = 0.215                            # 按下 → 後擋放開，整疊開始下滑一格
GAP_MIN = 0.16                              # 相鄰兩件到達組字升降架的最短間隔
STAR_DEG_S = P.STAR_RPM * 6.0               # 星輪角速度（度／秒，正面看逆時針）
STAR_ARRIVE = 27.0                          # 字模站定時，下一支星輪臂的角度（除以 90 的餘數） C
SCREW_REV_S = P.TIMING["distributor_screw"][0][3] / 60.0    # 分類螺桿每秒圈數 4
LIFT_DT = 1.0 / SCREW_REV_S                 # 抬升週期＝螺桿一圈 .25 s
CYCLE_S = 9.47                              # 主凸輪一圈秒數：6.33 rpm（sources.md）

T_KBD0 = 0.50                               # 組字開始的影片時間
ELEV_DT = P.TIMING["assembling_elevator"][0][1]
DELIV_DT = P.TIMING["delivery"][0][1]
DELIV_LEN = P.TIMING["delivery"][0][3]


def star(kbd):
    """kbd 時刻的星輪角度（第 0 臂；正面看逆時針為正）。"""
    return STAR_DEG_S * (T_KBD0 + kbd)


def lock_star(arrive):
    """把到站時刻往後挪到最近的正確星輪相位，回傳要加的秒數（< 1/32 s）。"""
    return ((STAR_ARRIVE - star(arrive)) % 90.0) / STAR_DEG_S


# ── 時刻表（由 path 解出每個字模的落下時間後填入） ───────────────
_T = {}


def schedule():
    """{keys, arrive, up0, up1, del0, del1, st0, st1, kbd_end, cam0, dist0, dist_end, end}，單位秒。

    st0–st1：停機掣子離開上停止桿 → 離合器咬合（kbd）。cam0、dist0、end 是影片時間，其餘是 kbd 時間。
    """
    if _T:
        return _T
    from . import kin, path
    keys, arr = [], []
    for i, ch in enumerate(P.DEMO_CHANNELS):
        k = KEY0 + KEY_DT * i
        a = k + KEY_REL + path.transit(ch)
        if arr:                                 # 前一個還沒入行就等：兩件太近時操作員慢一點按
            k += max(0.0, arr[-1] + GAP_MIN - a)
            a = k + KEY_REL + path.transit(ch)
        d = lock_star(a)
        keys.append(k + d)
        arr.append(a + d)
    up0 = round(arr[-1] + 0.45, 2)
    up1 = up0 + ELEV_DT
    del0 = round(up1 + 0.15, 2)
    del1 = del0 + DELIV_DT
    kend = round(del1 + 0.10, 2)
    cam0 = T_KBD0 + kend
    # 分類起點：整行已被推到軌肩之後，螺桿轉到整圈的時刻
    ready = cam0 + 356.0 / 360.0 * CYCLE_S
    dist0 = math.ceil(ready * SCREW_REV_S - 1e-9) / SCREW_REV_S
    dend = math.ceil(path.dist_end() * 2 + 0.5) / 2
    _T.update(keys=keys, arrive=arr, up0=up0, up1=up1, del0=del0, del1=del1, kbd_end=kend, cam0=cam0,
              dist0=dist0, dist_end=dend, end=max(dist0 + dend, cam0 + CYCLE_S) + 0.5)
    # 滑座到底前一刻，傳送滾輪把停機掣子推離上停止桿，離合器接合；凸輪軸在滑座停穩後起轉
    q, a, b = kin.ST.clear_left(), del0, del1
    for _ in range(60):
        m = (a + b) / 2
        if DELIV_LEN * kin.cyc((m - del0) / DELIV_DT) < q:
            a = m
        else:
            b = m
    _T.update(st0=b, st1=b + kin.ST.ENGAGE)
    if _T["st1"] >= kend:
        raise ValueError("離合器要在凸輪軸起轉前接合")
    return _T


def clutch(kbd):
    """kbd 時刻離合器的脫開量（1＝脫開、0＝咬合）；主凸輪轉動中的部分見 timing.csv 的 clutch_release。"""
    from . import kin
    s = schedule()
    return 1.0 - kin.cyc(min(1.0, max(0.0, (kbd - s["st0"]) / (s["st1"] - s["st0"]))))


def masters(t):
    """影片時間（秒） → 各主控變數。"""
    s = schedule()
    return {"kbd": min(max(t - T_KBD0, 0.0), s["kbd_end"]),
            "cam": min(max((t - s["cam0"]) / CYCLE_S, 0.0), 1.0) * 360.0,
            "dist": min(max(t - s["dist0"], 0.0), s["dist_end"]),
            "drive": t}


def hold(ms):
    """掃描主控 ms 時，其餘主控應有的值：前面的流程在終點、後面的在起點。"""
    s = schedule()
    return {"kbd": {"cam": 0.0, "dist": 0.0}, "cam": {"kbd": s["kbd_end"], "dist": 0.0},
            "dist": {"kbd": s["kbd_end"], "cam": 360.0}, "drive": {"kbd": 0.0, "cam": 0.0, "dist": 0.0}}[ms]


def state(ms, v):
    """單獨檢查某一段時的完整主控狀態（連續運轉的 drive 也對上相位）。"""
    s = schedule()
    t = {"kbd": T_KBD0 + v, "cam": s["cam0"] + v / 360.0 * CYCLE_S, "dist": s["dist0"] + v, "drive": v}[ms]
    return {**hold(ms), ms: float(v), "drive": t}


def report():
    s = schedule()
    out = [f"{k:9s} " + (" ".join(f"{x:.4f}" for x in v) if isinstance(v, list) else f"{v:.4f}") for k, v in s.items()]
    return "\n".join(out)


if __name__ == "__main__":
    print(report())
