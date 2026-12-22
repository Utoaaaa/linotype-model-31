"""驗收用的情境，寫進 .blend 的 asm_meta.json（檢查程式只讀成品檔，不匯入機構模組）。

- safety：五個安全停機情境觸發後，整條聯鎖鏈的姿態，以及應該頂住、分開的零件（格式見 docs/second_delivery.md 0.6）。
- press：每個按鍵按下後整條動作鏈的姿態。示範行只用到 12 個字，其餘的鍵在時間軸上沒有動作，靠這裡的資料逐鍵檢查。
  按鍵名稱：「0」–「89」、「space」；「0b」是鍵 0（e）輪到 1 號槽的那一次。
模組還沒提供、或算不出來的情境不寫入，並在 missing 說明原因；對應的檢查會因為缺少情境而不通過。
"""
from importlib import import_module

import numpy as np

SAFETY = (("vise_open", "m05_justify"), ("pump_stop", "m05_justify"), ("second_elevator", "m08_recovery"),
          ("distributor_stop", "m09_distributor"), ("clutch_stop", "m10_drive"))
KEYS = [(str(n), n, 0) for n in range(90)] + [("0b", 0, 1), ("space", "space", 0)]
PRESS_T = np.round(np.arange(0, .2601, .005), 4)        # 按鍵後的秒數；鍵盤凸輪 .255 秒轉完一圈


def _try(out, name, fn):
    try:
        return fn()
    except Exception as e:
        out["missing"].append(f"{name}：{type(e).__name__} {e}")


def press(n, turn):
    """{物件: {通道: [各取樣時刻的值]}}。"""
    f = import_module("linotype.m01_keyboard").press
    rows = [f(n, float(u), turn) for u in PRESS_T]
    return {ob: {ch: [round(float(r[ob][ch]), 7) for r in rows] for ch in v} for ob, v in rows[0].items()}


def collect():
    out = {"safety": {}, "press": {"t": PRESS_T.tolist(), "keys": {}}, "missing": []}
    for name, mod in SAFETY:
        q = _try(out, name, lambda: import_module("linotype." + mod).safety(name))
        if q is not None:
            out["safety"][name] = q
    for name, n, turn in KEYS:
        q = _try(out, "按鍵 " + name, lambda: press(n, turn))
        if q is not None:
            out["press"]["keys"][name] = q
    return out
