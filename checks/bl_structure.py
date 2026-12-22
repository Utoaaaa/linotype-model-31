"""結構檢查：開啟 .blend 後，只看檔案裡實際存在的物件、網格與宣告，不呼叫任何建模程式。

涵蓋 R08、M01、M02、M04、M07、M14、M15、M17、M18、G01、G03–G08、P05。
能由網格量到的一律由網格量：字模庫的槽、分類軌的層數、螺桿的螺旋、字模的齒、油孔的深度。
對照資料是 parts.csv 與 research/channel_teeth_LMP271.csv（LMP p.271 的表逐列抄錄，不是建模用的公式）。
"""
import csv
import hashlib
import json
import math
import os
import re
import traceback
from collections import Counter, defaultdict
from functools import lru_cache

import bpy
import numpy as np
from mathutils import Vector
from mathutils.bvhtree import BVHTree

from .registry import TOL

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MM = 25.4
GROUPS = ("01_Keyboard", "02_Magazine", "03_Assembling", "04_Delivery", "05_Justification", "06_Casting",
          "07_EjectionTrim", "08_Recovery", "09_Distributor", "10_Drive", "11_FrameCovers")
OTHER = ("00_Master", "99_Tracks", "90_Stage")      # 主控、軌跡座標架、攝影棚（燈光、相機、背景）：不是機器的零件
MASTERS = ("cam_deg", "kbd_s", "dist_s", "drive_s", "disasm")
MATERIAL = {    # 材質名稱 → parts.csv 材質欄可以寫的值
    "CastIronPaint": ("鑄鐵",), "CastIronBare": ("鑄鐵",), "SteelPaint": ("鋼",), "NamePlate": ("鑄鐵", "鋼", "黃銅"), "Steel": ("鋼",),
    "SteelDark": ("鋼", "鑄鐵"),
    "Brass": ("黃銅",), "MatrixBrass": ("黃銅",), "TypeMetal": ("鉛合金",), "MoltenMetal": ("鉛合金",), "Rubber": ("橡膠",),
    "Leather": ("皮革",), "Fibre": ("纖維",), "Felt": ("毛氈",), "Plastic": ("塑料",)}
FIVE = {"鑄鐵": ("CastIronPaint", "CastIronBare"), "鋼": ("Steel", "SteelDark", "SteelPaint"), "黃銅": ("Brass", "MatrixBrass"), "橡膠": ("Rubber",),
        "鉛合金": ("TypeMetal",)}


def res(value, detail=""):
    return {"value": value, "detail": detail}


def head(items, n=6):
    items = [str(i) for i in items]
    return "；".join(items[:n]) + (f"…等 {len(items)} 項" if len(items) > n else "")


# ── 讀資料 ───────────────────────────────────────────────────────
@lru_cache(None)
def rows():
    with open(os.path.join(ROOT, "parts.csv"), encoding="utf-8", newline="") as f:
        return {r["物件名稱"]: r for r in csv.DictReader(f)}


@lru_cache(None)
def meta():
    t = bpy.data.texts.get("asm_meta.json")
    return json.loads(t.as_string()) if t else {}


@lru_cache(None)
def solids():
    """機器的實體物件（攝影棚裡的背景、地板不算）。"""
    stage = {o.name for o in getattr(bpy.data.collections.get("90_Stage"), "all_objects", ())}
    return [o for o in bpy.data.objects if o.type == "MESH" and o.name not in stage]


@lru_cache(None)
def by_part():
    out = defaultdict(list)
    for o in solids():
        out[o.get("part", "")].append(o)
    return out


def have(part):
    return len(by_part().get(part, ()))


def lack(need):
    """need：{零件: 數量}。回傳缺少的件數與說明。"""
    miss = {p: n - have(p) for p, n in need.items() if have(p) < n}
    return sum(miss.values()), [f"{p} 缺 {n}" for p, n in miss.items()]


def arrays(me):
    v = np.empty(3 * len(me.vertices))
    me.vertices.foreach_get("co", v)
    li = np.empty(len(me.loops), np.int64)
    me.loops.foreach_get("vertex_index", li)
    st = np.empty(len(me.polygons), np.int64)
    me.polygons.foreach_get("loop_start", st)
    n = np.empty(len(me.polygons), np.int64)
    me.polygons.foreach_get("loop_total", n)
    return v.reshape(-1, 3), li, st, n


def tree_of(ob):
    """世界座標（mm）的 BVH。"""
    v, li, st, n = arrays(ob.data)
    M = np.array(ob.matrix_world)
    w = v @ M[:3, :3].T + M[:3, 3]
    return BVHTree.FromPolygons(w.tolist(), [li[s:s + k].tolist() for s, k in zip(st, n)]), w


def crossings(tree, o, d, length):
    """由 o 沿 d 前進，穿過表面的距離。"""
    out, s = [], 0.0
    o, d = Vector(o), Vector(d)
    while s < length:
        hit = tree.ray_cast(o + d * s, d, length - s)
        if hit[0] is None:
            break
        s += hit[3]
        out.append(s)
        s += 2e-3
    return out


# ── 零件表與場景的對應 ───────────────────────────────────────────
def r08():
    want = {k: int(r["數量"]) for k, r in rows().items()}
    bad = [f"{p} 場景 {have(p)}／表 {n}" for p, n in want.items() if have(p) != n]
    bad += [f"{o.name} 不在零件表" for p, obs in by_part().items() if p not in want for o in obs]
    bad += [f"{o.name} 名稱與零件 {o['part']} 不符" for o in solids()
            if o.get("part") in want and not re.fullmatch(re.escape(o["part"]) + r"(_\d{3,4})?", o.name)]
    return res(len(bad), head(bad))


def m18():
    miss = [p for p in rows() if not have(p)]
    return res(len(miss), head(miss))


# ── 各機構必要零件 ───────────────────────────────────────────────
def m01():
    keys = by_part().get("KB_KeyButton", [])
    spots = {tuple(round(c, 1) for c in o.matrix_world.translation) for o in keys}
    levers = {o.parent.name for o in keys if o.parent and o.parent.get("part") == "KB_KeyLever"}
    return res(min(len(keys), len(spots), len(levers)), f"鍵帽 {len(keys)}、不同位置 {len(spots)}、各自的鍵桿 {len(levers)}")


def m02():
    n, why = lack({"KB_KeyLever": 90, "KB_KeyBar": 90, "KB_Trigger": 90, "KB_CamYoke": 90, "KB_Cam": 90, "KB_RubberRoll": 2,
                   "KB_SpacebandKey": 1})
    return res(n, head(why))


def m07():
    n, why = lack({
        "AS_EntrancePlateUpper": 1, "AS_EntrancePlateLower": 1, "AS_Guide": 28, "AS_Belt": 1, "AS_BeltPulley": 1, "AS_IdlerPulley": 1,
        "AS_StarWheel": 1, "AS_StarShaft": 1, "AS_StarPinion": 1, "AS_FrictionDisk": 1, "AS_ChuteRailFront": 1, "AS_ChuteRailBack": 1,
        "AS_ChuteFinger": 1, "AS_CatchSpring": 1, "AS_Slide": 1, "AS_SlideFinger": 1, "AS_ElevFront": 1, "AS_ElevBack": 1, "AS_ElevGate": 1,
        "AS_RailLong": 1, "AS_RailShort": 1, "AS_RailBack": 1, "AS_ElevPawl": 1, "AS_ReleasePin": 1, "AS_ElevLever": 1, "AS_ElevHandle": 1,
        "AS_ElevLink": 1, "AS_ElevSpring": 1, "AS_GibL": 1, "AS_GibR": 1, "AS_SBBoxFront": 1, "AS_SBBoxBack": 1, "AS_SBPawl": 2,
        "AS_SBPawlLever": 1, "AS_SBCenterBar": 1, "AS_SBChuteFront": 1, "AS_SBChuteBack": 1, "AS_SBWedge": 12, "AS_SBSleeve": 12})
    return res(n, head(why))


def _levels(ob):
    """齒軌截面有幾層軌肋：沿 X 取樣，各截面取最多的一處（起點是全齒，往右逐層切掉）。"""
    t, w = tree_of(ob)
    lo, hi = w.min(0), w.max(0)
    ym = (lo[1] + hi[1]) / 2
    return max(_steps(t, x, lo, hi, ym) for x in np.linspace(lo[0] + 1.0, hi[0] - 1.0, 60))


def _steps(t, x, lo, hi, ym):
    """由上往下量側面到中心面的距離，往外凸出一次算一層。"""
    ys = []
    for z in np.arange(hi[2] - 0.05, lo[2], -0.05):
        hit = t.ray_cast(Vector((x, hi[1] + 5, z)), Vector((0, -1, 0)))
        if hit[0]:
            ys.append(hit[0].y - ym)
    n, base, up = 0, ys[0] if ys else 0.0, False
    for y in ys[1:]:
        if y < base:
            base, up = y, False
        elif y - base > 0.30 and not up:        # 軌肋凸出約 .018–.022 吋（.45–.56 mm）
            n, up = n + 1, True
        elif up and y < base + 0.10:
            up = False
    return n


def _lead(ob):
    """螺桿的導程（mm）：四個角度量牙頂沿軸向的位置，必須各差四分之一導程。量不到回傳 0。"""
    t, w = tree_of(ob)
    lo, hi = w.min(0), w.max(0)
    c = np.array(ob.matrix_world.translation)
    r = float(np.sort(np.hypot(w[:, 1] - c[1], w[:, 2] - c[2]))[-max(8, len(w) // 50)])
    xs = np.arange(lo[0] + (hi[0] - lo[0]) * .30, lo[0] + (hi[0] - lo[0]) * .60, 0.25)
    first, lead = [], 0.0
    for a in (0, 90, 180, 270):
        u = Vector((0, math.cos(math.radians(a)), math.sin(math.radians(a))))
        on = []
        for x in xs:
            hit = t.ray_cast(Vector((x, c[1], c[2])) + u * (r + 10), -u, r + 10)
            on.append(hit[0] is not None and (r + 10 - hit[3]) > r - 0.6)
        up = [xs[i] for i in range(1, len(on)) if on[i] and not on[i - 1]]
        if len(up) < 5:
            return 0.0
        lead = float(np.median(np.diff(up)))
        first.append(up[0])
    step = [((b - a) / lead + .5) % 1 - .5 for a, b in zip(first, first[1:])]
    return lead if all(abs(abs(s) - .25) < .06 for s in step) and len({s > 0 for s in step}) == 1 else 0.0


def m14():
    n, why = lack({
        "DI_Beam": 1, "DI_Bar": 3, "DI_BracketL": 1, "DI_BracketR": 1, "DI_BoxFront": 1, "DI_BoxBack": 1, "DI_BoxRail": 4, "DI_BoxBar": 1,
        "DI_BoxBarPoint": 1, "DI_Lift": 1, "DI_LiftCam": 1, "DI_LiftLever": 1, "DI_LiftCamLever": 1, "DI_LiftRoll": 1, "DI_LiftSpring": 1,
        "DI_ScrewBack": 1, "DI_ScrewFrontUpper": 1, "DI_ScrewFrontLower": 1, "DI_GearLarge": 2, "DI_GearUpper": 1, "DI_GearLower": 1,
        "DI_ShifterSlide": 1, "DI_ShifterLever": 1, "DI_ClutchShaft": 1, "DI_ClutchPulley": 1, "DI_ClutchFlange": 1, "DI_Belt": 1,
        "DI_EntranceFrame": 1, "DI_EntrancePlate": 1, "DI_PartitionCrimped": 52, "DI_PartitionLug": 36, "DI_PartitionLugAsm": 4})
    lev = [_levels(o) for o in by_part().get("DI_Bar", [])]
    if not lev or max(lev) != 7:
        n += 1
        why.append(f"分類軌量到 {max(lev, default=0)} 層")
    leads = {}
    for p in ("DI_ScrewBack", "DI_ScrewFrontUpper", "DI_ScrewFrontLower"):
        leads[p] = _lead(by_part()[p][0]) if have(p) else 0.0
        if not leads[p]:
            n += 1
            why.append(f"{p} 量不到螺旋")
    return res(n, head(why) or f"分類軌 {max(lev)} 層；螺桿導程 " + "、".join(f"{v / MM:.3f} 吋" for v in leads.values()))


FOLLOWERS = {1: "DL_FELever", 2: "DI_ShifterArm", 3: "DR_SegmentLong", 4: "JU_ViseClosingLever", 5: "JU_JustificationLever", 6: "RE_SECamLever",
             7: "CA_PumpLever", 8: "CA_PotLever", 9: "CA_MoldCamLever", 10: "DL_CamRollArm"}


def m15():
    n, why = lack({
        "DR_Motor": 1, "DR_MotorRotor": 1, "DR_MotorPinion": 1, "DR_PulleyGear": 1, "DR_DriveShaft": 1, "DR_DrivePinion": 1, "DR_DriveBearing": 1,
        "DR_ClutchArm": 1, "DR_FrictionShoe": 2, "DR_FrictionBuffer": 2, "DR_FrictionLink": 2, "DR_ClutchRod": 1, "DR_ClutchSpring": 1,
        "DR_ClutchFlange": 1, "DR_CamShaft": 1, "DR_InterShaft": 1, "DR_InterPulley": 1, "DR_InterBelt": 1, "DR_DistPulley": 1,
        "DR_AssemblerPulley": 1, "DR_KeyboardPulley": 1,
        # 安全停機
        "DR_StopPawl": 1, "DR_SafetyPawl": 1, "DR_SafetyBuffer": 1, "DR_StopLeverUpper": 1, "DR_StopLeverLower": 1, "DR_VerticalLever": 1,
        "DR_ForkedLever": 1, "DR_StartLever": 1, "DR_StartRod": 1, "JU_VAStopRod": 1, "JU_VADog": 1, "JU_VALever": 1, "JU_VABar": 1,
        "JU_PumpStopLong": 1, "JU_PumpStopShort": 1, "JU_PumpStopRod": 1, "RE_SESafetyPawl": 1, "DR_SafetyPawlCam": 1,
        "DI_AutomaticUpper": 1, "DI_AutomaticLower": 1, "DI_ClutchLever": 1})
    cams = {k: [o for o in solids() if re.match(rf"DR_Cam{k:02d}[A-Z]", o.name)] for k in range(1, 11)}
    names = {o.name for o in solids()} | {o.get("part") for o in solids()}
    said = {c["k"]: c for c in meta().get("cams", [])}
    for k in range(1, 11):
        if not cams[k]:
            n += 1
            why.append(f"凸輪 {k}")
        if not have(FOLLOWERS[k]):
            n += 1
            why.append(f"凸輪 {k} 的從動臂 {FOLLOWERS[k]}")
        # 凸輪 3 用齒段推動模盤，沒有滾子
        if k != 3 and (k not in said or said[k]["cam"] not in names or said[k]["roller"] not in names):
            n += 1
            why.append(f"凸輪 {k} 沒有宣告從動滾子")
    spr = [s for s in meta().get("springs", []) if (s.get("item") or s.get("part")) in names]
    if len(spr) < 10:
        n += 1
        why.append(f"會伸縮的彈簧只有 {len(spr)} 支")
    return res(n, head(why) or f"十個凸輪與從動臂齊全；會伸縮的彈簧 {len(spr)} 支")


SMALL = {"screw": r".*(螺絲|螺栓)(與手柄)?$", "bearing": r".*(軸承|軸承套|軸套|襯套|軸套管|軸承座)$", "pin": r".*銷$",
         "handle": r".*(手柄|手把|手輪|旋鈕|曲柄|操作長桿)$"}


def m17():
    cnt = Counter()
    for p, r in rows().items():
        for k, pat in SMALL.items():
            if re.match(pat, r["零件名稱"]):
                cnt[k] += have(p)
    bad_oil = []
    for o in meta().get("oils", []):
        if _is_hole(o):
            cnt["oil_hole"] += 1
        else:
            bad_oil.append(o["item"])
    low = [f"{k} {cnt[k]}／{n}" for k, n in TOL["min_counts"].items() if cnt[k] < n]
    text = "、".join(f"{k} {cnt[k]}" for k in TOL["min_counts"])
    return res(len(low), (("不足：" + head(low) + "；") if low else "") + text + (f"；宣告了但量不到孔：{head(bad_oil, 3)}" if bad_oil else ""))


def _is_hole(o):
    """油孔：孔心量得的深度至少 .25 吋，周圍一圈的表面在 .12 吋以內。"""
    obs = [q for q in solids() if q.name == o["item"]] or by_part().get(o["item"], [])
    p, n = np.array(o["p"], float) * MM, np.array(o["n"], float)
    a = np.cross(n, (0, 0, 1.0) if abs(n[2]) < .9 else (1.0, 0, 0))
    a /= np.linalg.norm(a)
    b = np.cross(n, a)
    for ob in obs:
        t, _ = tree_of(ob)
        s = p + n * 5.0
        hit = t.ray_cast(Vector(s), Vector(-n), 80)
        deep = 80 if hit[0] is None else hit[3] - 5.0
        ring = []
        for k in range(8):
            q = s + (a * math.cos(k * math.pi / 4) + b * math.sin(k * math.pi / 4)) * o["d"] * MM * 1.3
            h = t.ray_cast(Vector(q), Vector(-n), 80)
            ring.append(80 if h[0] is None else h[3] - 5.0)
        if deep >= .25 * MM and np.median(ring) <= .12 * MM:
            return True
    return False


# ── 字模庫的槽與字模的齒 ─────────────────────────────────────────
@lru_cache(None)
def table():
    """LMP p.271：{槽道: (齒的集合, 槽寬)}。槽 38、76 的寬度另有較新的資料（sources.md 矛盾 8、9）。"""
    with open(os.path.join(ROOT, "research", "channel_teeth_LMP271.csv"), encoding="utf-8", newline="") as f:
        t = {int(r["channel"]): (frozenset(int(k) for k in r["teeth"].split("-")), float(r["channel_size"])) for r in csv.DictReader(f)}
    t[38], t[76] = (t[38][0], .060), (t[76][0], .100)
    return t


def _frame(w, me, ob):
    """板的座標：n＝板面法向（朝上）、x＝世界 X、s＝沿坡向上。"""
    N = np.empty(3 * len(me.polygons))
    me.polygons.foreach_get("normal", N)
    A = np.empty(len(me.polygons))
    me.polygons.foreach_get("area", A)
    N = N.reshape(-1, 3) @ np.array(ob.matrix_world)[:3, :3].T
    _, vec = np.linalg.eigh((N * A[:, None]).T @ N)
    n = vec[:, -1]
    n = n if n[2] > 0 else -n
    x = np.array((1.0, 0, 0))
    s = np.cross(n, x)
    s = s if s[2] > 0 else -s
    return x, s / np.linalg.norm(s), n


@lru_cache(None)
def plate(name):
    """一片槽板：兩個截面上每一槽的 (中心 X, 寬)、截面的 s、槽口面的 n 與座標軸。"""
    ob = bpy.data.objects[name]
    t, w = tree_of(ob)
    x, s, n = _frame(w, ob.data, ob)
    ps, pn = w @ s, w @ n
    x0, x1 = w[:, 0].min() - 5, w[:, 0].max() + 5
    cut = []
    for f in (.35, .80):
        S = ps.min() + (ps.max() - ps.min()) * f
        best = []
        for h in np.linspace(pn.min(), pn.max(), 42)[1:-1]:
            o = s * S + n * h
            c = crossings(t, (x0, o[1], o[2]), (1, 0, 0), x1 - x0)
            gap = [(x0 + (a + b) / 2, b - a) for a, b in zip(c[1::2], c[2::2])]
            if len(gap) > len(best) or (len(gap) == len(best) and gap and sum(g[1] for g in gap) > sum(g[1] for g in best)):
                best = gap
        cut.append((S, best))
    return dict(cut=cut, s=s, n=n, lo=pn.min(), hi=pn.max())


def m04():
    names = [o.name for p in ("MG_PlateLower", "MG_PlateUpper") for o in by_part().get(p, [])]
    if not names:
        return res(0, "沒有字模庫板")
    want = table()
    good, note = [], []
    for q in names:
        k = []
        for S, gap in plate(q)["cut"]:
            ok = sum(1 for ch, (c, wd) in enumerate(gap) if ch in want and abs(wd - want[ch][1] * MM) <= .05)
            k.append(ok if len(gap) == len(want) else min(ok, len(gap)))
            if len(gap) != len(want):
                note.append(f"{q} 量到 {len(gap)} 條空隙")
        good.append(min(k))
    v = min(good) if min(good) == max(good) else min(good, key=lambda g: g == len(want))
    return res(v, head(note) or f"{len(names)} 片板、每片兩個截面，槽數與槽寬都逐槽量測")


@lru_cache(None)
def mesh_teeth(name):
    """由網格量 V 口：每層在齒尖高度與齒根高度各量一次半寬，齒尖處較窄就是有齒；前後兩側都要一致。"""
    me = bpy.data.meshes[name]
    v, li, st, n = arrays(me)
    t = BVHTree.FromPolygons(v.tolist(), [li[s:s + k].tolist() for s, k in zip(st, n)])
    top = v[:, 2].max()
    # 兩耳：y 最外側的面，x 範圍就是耳厚
    ear = v[np.abs(v[:, 1]) > np.abs(v[:, 1]).max() - .02]
    xm = (ear[:, 0].min() + ear[:, 0].max()) / 2
    out = []
    for side in (1, -1):
        got = set()
        for k in range(1, 8):
            z = top - (k - 1) * .05 * MM
            g = []
            for d in (.0075, .044):
                hit = t.ray_cast(Vector((xm, 0, z - d * MM)), Vector((0, side, 0)))
                g.append(np.inf if hit[0] is None else abs(hit[0].y))
            if g[1] - g[0] > .010 * MM:
                got.add(k)
        out.append(frozenset(got))
    return out[0] if out[0] == out[1] else None


def g06():
    want = table()
    lows = [plate(o.name) for o in by_part().get("MG_PlateLower", [])]
    bad = []
    mats = by_part().get("MG_Matrix", [])
    for o in mats:
        me = o.data
        teeth = mesh_teeth(me.name)
        M = np.array(o.matrix_world)
        b = np.array(o.bound_box)
        c = M[:3, :3] @ np.array((b[:, 0].max(), 0.0, (b[:, 2].min() + b[:, 2].max()) / 2)) + M[:3, 3]     # +X 面、字模中段
        ch = None
        for p in lows:
            h = c @ p["n"] - p["hi"]
            if -0.6 * MM < h < 1.0 * MM and all(len(g) == len(want) for _, g in p["cut"]):
                (s0, g0), (s1, g1) = p["cut"]
                u = (c @ p["s"] - s0) / (s1 - s0)
                line = [g0[i][0] + (g1[i][0] - g0[i][0]) * u for i in range(len(g0))]
                ch = int(np.argmin([abs(x - c[0]) for x in line]))
        if teeth is None:
            bad.append(f"{o.name} 前後兩側的齒不一致")
        elif ch is None:
            bad.append(f"{o.name} 靜止時不在字模庫的槽內")
        elif teeth != want[ch][0] or o.get("channel") != ch:
            bad.append(f"{o.name} 在 {ch} 號槽，齒 {sorted(teeth)}，表列 {sorted(want[ch][0])}")
    return res(len(bad) if mats else None, head(bad) or f"{len(mats)} 個字模、{len({o.data.name for o in mats})} 種齒形，逐一由網格量測並對照所在的槽")


# ── 建模規則 ─────────────────────────────────────────────────────
def g01():
    u = bpy.context.scene.unit_settings
    bad = []
    if u.system != "METRIC":
        bad.append("單位系統 " + u.system)
    if u.length_unit != "MILLIMETERS":
        bad.append("長度單位 " + u.length_unit)
    m = by_part().get("MG_Matrix", [])
    z = np.ptp([c[2] for c in m[0].bound_box]) if m else 0.0       # 字模高 1.25 吋（A）
    if abs(u.scale_length - .001) > 1e-9 or abs(z * u.scale_length - .03175) > 1e-5:
        bad.append(f"比例 {u.scale_length:g}、字模高 {z * u.scale_length * 1000:.3f} mm")
    return res(len(bad), head(bad) or f"字模高量得 {z:.3f} mm（1.25 吋）")


def g03():
    bad = []
    for o in bpy.data.objects:
        cols = [c.name for c in o.users_collection]
        if not o.name.isascii():
            bad.append(o.name + " 不是英文")
        elif o in solids():
            r = rows().get(o.get("part"))
            mine = [c for c in cols if c in GROUPS]
            if not re.fullmatch(r"[A-Z]{2}_[A-Za-z0-9]+(_\d{3,4})?", o.name):
                bad.append(o.name + " 格式不符")
            elif len(mine) != 1 or len(cols) != 1:
                bad.append(f"{o.name} 不在機構 Collection")
            elif r and int(r["所屬機構"].split()[0]) != int(mine[0][:2]):
                bad.append(f"{o.name} 放錯機構 {mine[0]}")
        elif not any(c in OTHER for c in cols):
            bad.append(f"{o.name} 不在任何指定的 Collection")
    return res(len(bad), head(bad))


@lru_cache(None)
def meshes():
    """機器用到的網格 {名稱: 使用的物件}。"""
    out = defaultdict(list)
    for o in solids():
        out[o.data.name].append(o)
    return out


def _signature(me):
    v, li, st, n = arrays(me)
    h = hashlib.sha1()
    for a in (np.round(v * 1e4).astype(np.int64), li, st):
        h.update(a.tobytes())
    h.update("|".join(m.name if m else "-" for m in me.materials).encode())
    mi = np.empty(len(me.polygons), np.int32)
    me.polygons.foreach_get("material_index", mi)
    h.update(mi.tobytes())
    sk = me.shape_keys
    if sk:              # 形狀鍵存在網格上：驅動不同就不可能共用
        for kb in sk.key_blocks:
            c = np.empty(3 * len(kb.data))
            kb.data.foreach_get("co", c)
            h.update(np.round(c * 1e4).astype(np.int64).tobytes())
        for fc in (sk.animation_data.drivers if sk.animation_data else ()):
            co = np.empty(2 * len(fc.keyframe_points))
            fc.keyframe_points.foreach_get("co", co)
            h.update(fc.data_path.encode() + fc.driver.variables[0].targets[0].data_path.encode() + np.round(co, 6).tobytes())
    return h.hexdigest()


def g04():
    same = defaultdict(list)
    for name in meshes():
        same[_signature(bpy.data.meshes[name])].append(name)
    dup = [v for v in same.values() if len(v) > 1]
    return res(sum(len(v) - 1 for v in dup), head(["＝".join(v[:3]) for v in dup])
               or f"{len(solids())} 個物件共用 {len(meshes())} 份網格")


def _parts_of(n, a, b):
    """連通分量：每個頂點標上所屬分量的最小編號。"""
    p = np.arange(n)
    while True:
        q = p.copy()
        m = np.minimum(p[a], p[b])
        np.minimum.at(q, p[a], m)
        np.minimum.at(q, p[b], m)
        while True:
            r = q[q]
            if (r == q).all():
                break
            q = r
        if (q == p).all():
            return p
        p = q


def _defect(me):
    """空字串＝封閉且法向一致朝外。"""
    v, li, st, n = arrays(me)
    if not len(st):
        return "沒有面"
    nxt = np.arange(len(li)) + 1
    nxt[st + n - 1] = st
    a, b = li, li[nxt]
    N = len(v)
    e = np.sort(a * N + b)
    if (np.diff(e) == 0).any():
        return "同向的邊重複（法向不一致或非流形）"
    if not np.array_equal(e, np.sort(b * N + a)):
        return "有開放的邊"
    me.calc_loop_triangles()
    tri = np.empty(3 * len(me.loop_triangles), np.int64)
    me.loop_triangles.foreach_get("vertices", tri)
    tri = tri.reshape(-1, 3)
    comp = _parts_of(N, a, b)
    c = v - v.mean(0)
    vol = np.einsum("ij,ij->i", c[tri[:, 0]], np.cross(c[tri[:, 1]], c[tri[:, 2]])) / 6
    tot = np.zeros(N)
    np.add.at(tot, comp[tri[:, 0]], vol)
    ids = np.unique(comp[tri[:, 0]])
    neg = [i for i in ids if tot[i] < -1e-9]
    if len(neg) == len(ids):
        return "法向全部朝內"
    if neg:             # 負體積只有一種合理情形：完全包在實體裡的空腔
        keep = ~np.isin(comp[tri[:, 0]], neg)
        t = BVHTree.FromPolygons(v.tolist(), tri[keep].tolist())
        for i in neg:
            p = Vector(v[np.flatnonzero(comp == i)[0]])
            if len(crossings(t, p, (0.5773, 0.5774, 0.5773), 1e5)) % 2 == 0:
                return "有一塊殼的法向朝內"
    return ""


def g05():
    bad = []
    for name, obs in meshes().items():
        why = _defect(bpy.data.meshes[name])
        if why:
            bad.append(f"{obs[0].name}：{why}")
    return res(len(bad), head(bad) or f"{len(meshes())} 份網格都封閉、法向朝外")


def g07():
    bad = []
    for o in solids():
        me = o.data
        ms = [s.material for s in o.material_slots]
        mi = np.empty(len(me.polygons), np.int32)
        me.polygons.foreach_get("material_index", mi)
        if not ms or any(m is None for m in ms) or mi.max(initial=0) >= len(ms):
            bad.append(o.name + " 沒有材質")
            continue
        r = rows().get(o.get("part"))
        main = ms[int(np.bincount(mi).argmax())].name.split(".")[0]
        if r and r["材質"] not in MATERIAL.get(main, (r["材質"],)):
            bad.append(f"{o.name} 用 {main}，零件表寫{r['材質']}")
    return res(len(bad), head(bad))


def g08():
    used = {s.material.name.split(".")[0] for o in solids() for s in o.material_slots if s.material}
    miss = [k for k, names in FIVE.items() if not used & set(names)]
    return res(len(miss), "缺：" + head(miss) if miss else "五類都有零件使用")


# ── 可獨立編輯的工程檔 ───────────────────────────────────────────
def p05():
    bad = []
    if not bpy.data.filepath:
        bad.append("檔案沒有存檔")
    bad += [f"外部連結 {q.filepath}" for q in bpy.data.libraries]
    bad += [f"外部影像 {i.filepath}" for i in bpy.data.images
            if i.source in ("FILE", "SEQUENCE", "MOVIE", "TILED") and not i.packed_file and not i.packed_files]
    bad += [f"外部字型 {f.filepath}" for f in bpy.data.fonts if f.filepath != "<builtin>" and not f.packed_file]
    bad += [f"外部聲音 {s.filepath}" for s in bpy.data.sounds if not s.packed_file]
    bad += [f"外部快取 {c.filepath}" for c in bpy.data.cache_files]
    if not meta():
        bad.append("沒有 asm_meta.json")
    m = bpy.data.objects.get("MASTER")
    bad += [f"MASTER 缺少主控變數 {k}" for k in MASTERS if m is None or k not in m]
    for o in bpy.data.objects:
        for idb in (o, getattr(o.data, "shape_keys", None) if o.type == "MESH" else None):
            for fc in (idb.animation_data.drivers if idb and idb.animation_data else ()):
                if not fc.driver.is_valid or not fc.is_valid or any(t.id is None for q in fc.driver.variables for t in q.targets):
                    bad.append(f"{o.name} 的驅動失效")
        for md in o.modifiers:
            if hasattr(md, "object") and md.object is None:
                bad.append(f"{o.name} 的修改器 {md.name} 沒有對象")
    return res(len(bad), head(bad) or f"{len(bpy.data.objects)} 個物件都在檔內、驅動全部有效")


CHECKS = {"R08": r08, "M01": m01, "M02": m02, "M04": m04, "M07": m07, "M14": m14, "M15": m15, "M17": m17, "M18": m18, "G01": g01,
          "G03": g03, "G04": g04, "G05": g05, "G06": g06, "G07": g07, "G08": g08, "P05": p05}


def run(ids):
    m = bpy.data.objects.get("MASTER")
    if m:
        for k in MASTERS:
            if k in m:
                m[k] = 0.0
        m.update_tag()
        bpy.context.view_layer.update()
    out = {}
    for i in ids:
        try:
            out[i] = CHECKS[i]()
        except Exception as e:      # 檢查本身出錯：沒有數值，驗收總控會記成 FAIL
            traceback.print_exc()
            out[i] = res(None, f"檢查程式錯誤：{type(e).__name__}: {e}")
    return out
