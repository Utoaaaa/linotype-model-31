"""各檢查模組共用：讀取成品檔、主控狀態、工件清單、結果格式。"""
import csv
import os
import traceback
from functools import lru_cache

import numpy as np

from .model import MM, Model

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BAD = 999.0         # 量不到（缺零件、缺宣告）時的數值，一定不會通過


def res(value, detail=""):
    return {"value": value, "detail": detail}


def head(items, n=6):
    items = [str(i) for i in items]
    return "；".join(items[:n]) + (f"…等 {len(items)} 項" if len(items) > n else "")


def runner(table):
    """{編號: 函數} → 模組的 run(ids)；單項失敗不影響其他項，數值留空＝FAIL。"""
    def run(ids):
        out = {}
        for i in ids:
            try:
                out[i] = table[i]()
            except Exception:
                out[i] = res(None, "執行失敗：" + traceback.format_exc(limit=-3).strip().replace("\n", "｜"))
        return out
    return run


@lru_cache(None)
def model():
    return Model()


def table(name):
    with open(os.path.join(ROOT, name), encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


@lru_cache(None)
def bom():
    return {r["物件名稱"]: r for r in table("parts.csv")}


# ── 主控狀態 ─────────────────────────────────────────────────────
@lru_cache(None)
def ends():
    """(kbd, cam, dist) 三段流程的終點，取自檔案的時間軸。"""
    f = [s for _, s in model().cycle()]
    return {k: max(s[k] for s in f) for k in ("kbd", "cam", "dist")}


def st(ms, v):
    """單看某一段流程時的主控狀態：前面的流程在終點、後面的在起點；連續運轉的 drive 取時間軸上同一時刻的值。"""
    e = ends()
    base = {"kbd": dict(cam=0.0, dist=0.0), "cam": dict(kbd=e["kbd"], dist=0.0), "dist": dict(kbd=e["kbd"], cam=e["cam"])}[ms]
    return {**base, ms: float(v), "drive": model().at(model().when(ms, float(v)))["drive"]}


def frames():
    """完整循環每一格的 [(格, 主控狀態)]。"""
    return model().cycle()


# ── 工件 ─────────────────────────────────────────────────────────
def pieces():
    """走完全程的字模（依行內順序）。"""
    M = model()
    return sorted((n for n in M.by_part.get("MG_Matrix", ()) if "order" in M.items[n].props), key=lambda n: M.items[n].props["order"])


def band():
    """走完全程的間隔楔：[套筒, 楔]。"""
    M = model()
    return [M.by_part["AS_SBSleeve"][0], M.by_part["AS_SBWedge"][0]]


def first(part):
    """零件的第一個物件；不存在就丟出 LookupError。"""
    c = model().by_part.get(part)
    if not c:
        raise LookupError(f"沒有 {part}")
    return c[0]


def box(name, s):
    """物件在狀態 s 的世界包圍盒（吋）。"""
    v = world(name, s)
    return v.min(0), v.max(0)


def world(name, s):
    """物件在狀態 s 的世界頂點（吋）。"""
    M = model()
    R, t = M.fk(s, [name])[name]
    return M.verts(name, s) @ R.T + t


def carried(name, p, pose):
    """零件 name 上（正常位置、世界座標）的點 p 在 pose 下的位置。"""
    it = model().items[name]
    R, t = pose[name]
    return R @ (it.R.T @ (np.asarray(p, float) - it.t)) + t


__all__ = ["ROOT", "BAD", "MM", "res", "head", "runner", "model", "table", "bom", "ends", "st", "frames", "pieces", "band", "first", "box",
           "world", "carried"]
