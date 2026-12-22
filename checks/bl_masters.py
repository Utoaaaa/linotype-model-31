"""主控與時序檢查：K01–K05、K13、K16、G02。全部由 .blend 求值後的姿態量測；期望值取自 timing.csv 的角度。

K05 的量法：每個主凸輪動作選一個代表零件，量它的實際位移，找出「開始動」與「停下」的角度，和 timing.csv 的起訖角相減。
動作由零速度起步，直接用門檻判斷會晚報；起步時位移與角度的立方成正比，所以取位移 .02 %–5 % 的取樣點，外插回零位移的角度。
停留段也要真的靜止：段內還在動的話，以離端點的角度計入誤差。
"""
import csv
import math
import os
import random
import traceback
from functools import lru_cache

import bpy
import numpy as np

from linotype import collide, kin, measure
from mathutils import Vector

from .model import MM, Model, fcurves

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BAD = 999.0


def res(value, detail=""):
    return {"value": value, "detail": detail}


def head(items, n=6):
    items = [str(i) for i in items]
    return "；".join(items[:n]) + (f"…等 {len(items)} 項" if len(items) > n else "")


@lru_cache(None)
def model():
    return Model()


@lru_cache(None)
def bom():
    with open(os.path.join(ROOT, "parts.csv"), encoding="utf-8", newline="") as f:
        return {r["物件名稱"]: r for r in csv.DictReader(f)}


@lru_cache(None)
def ends():
    """(kbd, cam, dist) 三段流程的終點，取自檔案的時間軸。"""
    f = [s for _, s in model().cycle()]
    return {k: max(s[k] for s in f) for k in ("kbd", "cam", "dist")}


def st(ms, v):
    """單看某一段流程時的主控狀態：前面的流程在終點、後面的在起點。"""
    e = ends()
    base = {"kbd": dict(cam=0.0, dist=0.0), "cam": dict(kbd=e["kbd"], dist=0.0), "dist": dict(kbd=e["kbd"], cam=e["cam"])}[ms]
    return {**base, ms: float(v), "drive": 0.0}


def pieces():
    """走完全程的字模（依行內順序）。"""
    M = model()
    return sorted((n for n in M.by_part.get("MG_Matrix", ()) if "order" in M.items[n].props), key=lambda n: M.items[n].props["order"])


# ── K01、K13、K03：動作的來源 ────────────────────────────────────
def machine():
    """機器的全部物件（主控與攝影棚以外）。"""
    return [i.ob for i in model().items.values()]


def k01():
    bad = []
    for ob in machine():
        sk = ob.data.shape_keys if ob.type == "MESH" else None
        for idb in (ob, sk):
            ad = idb.animation_data if idb else None
            if ad and (ad.action or len(ad.nla_tracks)):
                bad.append(f"{ob.name}：有時間關鍵影格")
        if len(ob.constraints) or ob.rigid_body or len(ob.particle_systems) or len(ob.modifiers):
            bad.append(f"{ob.name}：有約束、模擬或修改器")
    bad += [f"{n}：{why}" for n, why in model().strange]
    ms = [o.name for o in bpy.data.objects if o.name != "MASTER" and o.name not in model().items and fcurves(o)
          and o.type not in ("CAMERA", "LIGHT", "EMPTY")]
    return res(len(bad) + len(ms), head(bad + ms) or f"{len(machine())} 件都只由 MASTER 的主控屬性驅動")


def k13():
    M, bad = model(), []
    for n, it in M.items.items():
        ob = it.ob
        if any(abs(v - 1) > 1e-6 for v in (*ob.scale, *ob.delta_scale)):
            bad.append(f"{n}：有縮放")
        paths = [fc.data_path for fc in (ob.animation_data.drivers if ob.animation_data else ())] + [fc.data_path for fc in fcurves(ob)]
        if any("scale" in p for p in paths):
            bad.append(f"{n}：縮放有動畫")
        # 變形只限真的會伸縮、彎曲的零件：parts.csv 的運動方式要這樣寫；間隔楔無論如何都不可以
        way = bom().get(it.part, {}).get("運動方式", "")
        if it.keys and (it.part.startswith("AS_SB") and it.part != "AS_SBSpring" or not any(w in way for w in ("伸縮", "壓縮", "彎曲", "彈性", "循環", "變形"))):
            bad.append(f"{n}：有變形動畫，但零件表的運動方式是「{way}」")
    return res(len(bad), head(bad) or f"沒有縮放；變形只用在 {sum(bool(i.keys) for i in M.items.values())} 件會伸縮或彎曲的零件")


def _links():
    """機械連結：父子、銷接、彈簧兩端。用來判斷某零件是否真的由凸輪從動件帶動。"""
    M = model()
    g = {n: set() for n in M.items}

    def join(a, b):
        if a in g and b in g:
            g[a].add(b)
            g[b].add(a)
    for n, it in M.items.items():
        if it.parent:
            join(n, it.parent)
    for q in (*M.joints, *M.springs):
        i, j = M.find(q["a"], q.get("b", "")), M.find(q["b"], q.get("a", ""))
        if i and j:
            join(i.name, j.name)
        if "item" in q:
            for o in (i, j):
                if o:
                    join(q["item"], o.name)
    return g


def _touching(W, a, others, s, gap=.10):
    """others 之中與 a 的實測間隙 ≤ gap mm 的物件：兩邊的面各往外長一半，再測相交。"""
    M = model()
    pose = M.fk(s, [a, *others])

    def grown(n):
        R, t = pose[n]
        return W.small(n, s, -gap / 2 / MM) @ R.T + t
    va = grown(a)
    la, ha, ta, out = va.min(0), va.max(0), None, []
    for n in others:
        v = grown(n)
        lo, hi = v.min(0), v.max(0)
        if (lo > ha).any() or (hi < la).any():
            continue
        ta = ta or collide._tree(va, W.solid(a).f)
        if W._hit(ta, collide._tree(v, W.solid(n).f), va, v, la, ha, lo, hi):
            out.append(n)
    return out


def k03():
    """鍵盤、字模庫、組字、分類四個機構裡，由主凸輪角驅動的物件，必須真的是被主凸輪的從動件帶著動：

    有父子、銷接或彈簧相連；或是在它動的每個角度，都量得到有正在移動的工件（字模、間隔楔）頂著它。工件由所在的機構帶著走，不列入。
    """
    M = model()
    g, body = _links(), M.bodies()

    def spread(todo):
        seen = set()
        while todo:
            n = todo.pop()
            if n not in seen and body[n] != "GROUND":
                seen.add(n)
                todo += g[n]
        return seen
    seen = spread([M.find(c["roller"]).name for c in M.cams if M.find(c["roller"])])
    free = {f["item"] for f in M.frees}
    line = pieces() + [M.by_part["AS_SBSleeve"][0], M.by_part["AS_SBWedge"][0]]
    work = {n for p in ("MG_Matrix", "AS_SBSleeve", "AS_SBWedge") for n in M.by_part.get(p, ())}
    cand, legal, pushed = [], [], []
    for n, it in M.items.items():
        if it.group[:2] not in ("01", "02", "03", "09") or n in free or n in work:
            continue
        if any(d[0] == "cam" for c, d in it.drv.items() if c != "hide"):
            (legal if n in seen else cand).append(n)
    W, X = collide.World(M, set(cand) | set(line)), np.arange(0, 360.01, .5)
    pose = {n: [] for n in (*cand, *line)}
    for x in X:
        for n, q in M.fk(st("cam", x), list(pose)).items():
            pose[n].append(q)

    def moves(n):
        """每個取樣間隔內是否移動。"""
        p = pose[n]
        r = np.linalg.norm(M.items[n].final.v, axis=1).max() if M.items[n].final else 1.0
        return np.array([np.linalg.norm(a[1] - b[1]) + r * np.abs(a[0] - b[0]).max() > 2e-4 for a, b in zip(p, p[1:])])
    run_, bad = {n: moves(n) for n in pose}, []
    hold = {}
    for n in cand:
        ks = np.nonzero(run_[n])[0]
        miss = None
        for k in ks:
            mov = [q for q in line if run_[q][k]]
            s = st("cam", (X[k] + X[k + 1]) / 2)
            hold[n, k] = bool(M.items[n].final and _touching(W, n, mov, s))
        lone = [k for k in ks if not (hold[n, k] or any(hold.get((m, k)) for m in g[n]))]
        miss = f"{n}：主凸輪 {X[lone[0]]:g}–{X[lone[-1] + 1]:g}° 在動，但沒有東西頂著它" if len(lone) else None
        (bad.append(miss) if miss else pushed.append(n))
    return res(len(bad), head(bad, 8) or f"由主凸輪帶動：有機構相連的 {len(legal)} 件（{head(legal, 3)}）、被移動中的字模頂著的 {len(pushed)} 件（{head(pushed, 3)}）")


# ── K02：順序無關 ────────────────────────────────────────────────
def k02():
    M = model()
    xs = [float(x) for x in np.arange(0, 360, 7.3)]
    ref = {x: M.fk(st("cam", x)) for x in xs}
    mix = xs[:]
    random.Random(3).shuffle(mix)
    worst, who = 0.0, ""
    for x in mix:
        M.fk(st("kbd", (x * .037) % ends()["kbd"]))            # 中間先跳去別的流程
        b = M.fk(st("cam", x))
        for n, (R, t) in ref[x].items():
            d = max(float(np.abs(b[n][1] - t).max()), float(np.abs(b[n][0] - R).max())) * MM
            if d > worst:
                worst, who = d, f"{n} @cam {x:g}"
    return res(round(worst, 6), f"{len(xs)} 個角度、{len(ref[xs[0]])} 件；{who or '完全相同'}")


# ── K04：流程銜接 ────────────────────────────────────────────────
def k04():
    M, e = model(), ends()
    names = pieces() + [M.by_part["AS_SBSleeve"][0], M.by_part["AS_SBWedge"][0]]
    worst, who = 0.0, ""

    def note(d, text):
        nonlocal worst, who
        if d > worst:
            worst, who = d, text
    for (a, b, text) in ((st("kbd", e["kbd"] - 1e-4), st("kbd", e["kbd"]), "組字末端"), (st("cam", 0), st("cam", .002), "鑄造起點"),
                         (st("cam", e["cam"] - .002), st("cam", e["cam"]), "鑄造末端"), (st("dist", 0), st("dist", 1e-4), "分類起點")):
        pa = {n: q[1] for n, q in M.fk(a, names).items()}
        pb = M.fk(b, names)
        for n in names:
            note(float(np.linalg.norm(pb[n][1] - pa[n])) * MM, f"{text} {n}")
    # 循環末端 → 下一次的起點：每一槽的字模、盒內的間隔楔，位置的集合必須相同
    groups = {}
    for n in M.by_part["MG_Matrix"]:
        groups.setdefault(("字模槽", M.items[n].props["channel"]), []).append(n)
    groups[("間隔楔盒", 0)] = list(M.by_part["AS_SBSleeve"])
    groups[("間隔楔盒", 1)] = list(M.by_part["AS_SBWedge"])
    p0 = {n: q[1] for n, q in M.fk(st("kbd", 0)).items()}
    p1 = {n: q[1] for n, q in M.fk(st("dist", e["dist"])).items()}
    for k, ns in groups.items():
        rest = [p1[n] for n in ns]
        for n in ns:
            d = [float(np.linalg.norm(p0[n] - q)) for q in rest]
            i = int(np.argmin(d))
            note(d[i] * MM, f"循環末端 {k[0]} {k[1]} {n}")
            rest.pop(i)
    return res(round(worst, 5), f"{len(names)} 件工件、{len(groups)} 個存放位置；最大處 {who or '無'}")


# ── K05：起訖角 ──────────────────────────────────────────────────
# 變數 → (代表零件, 量測方式, 世界軸, 方向, 基準)。
# 量測方式：pos＝沿世界軸的位移（吋）、turn＝繞世界軸的累積轉角（度）、rad＝滾子中心到主凸輪軸線的距離（吋）。
# 基準：None＝直接比對 timing.csv 的實際單位；數字＝timing.csv 只給比例，以該凸輪角的實測值當作那時的比例。
MAP = {
    "first_elevator": ("DL_FESlide", "pos", "z", 1, None),
    "mold_disk": ("CA_MoldDisk", "turn", "y", -1, None),
    "mold_slide": ("CA_MoldSlide", "pos", "y", -1, None),
    "vise_closing": ("JU_RodFirst", "pos", "z", 1, 150),
    "justification": ("JU_RodSecond", "pos", "z", 1, 150),
    "pot": ("CA_PotCamRoll", "rad", "x", 1, 150),
    "pump": ("CA_PumpLever", "turn", "x", 1, 160),              # 柱塞掛在會前後擺的鍋裡，所以量泵桿
    "second_elevator": ("RE_SEShaft", "turn", "x", 1, 262),
    "transfer": ("RE_TransferSlide", "pos", "x", 1, None),
    "delivery_return": ("DL_SlideBar", "pos", "x", 1, 87),
    "ejector": ("TR_EjectorSlide", "pos", "y", -1, None),
    "shifter": ("DI_ShifterSlide", "pos", "x", -1, 325),
    "safety_pawl_se": ("RE_SESafetyPawl", "turn", "x", 1, 213),
    "clutch_release": ("DR_ClutchRod", "pos", "x", 1, 360),
}
# 凸輪退開時，從動件會先被別的東西擋住（傳送滑座被 pawl 扣住、推桿被頂到箱肩的字模擋住），量從動件看不到凸輪的終點；
# 這幾段改由凸輪的網格量：從動件若一直貼著凸輪會落在哪裡。值＝(凸輪編號, 從動件貼著凸輪走過同一段路徑的角度區間)
SURFACE = {("delivery_return", 96.0): (10, (30.0, 78.0)), ("shifter", 334.0): (2, (286.0, 316.0))}
STILL = {"pos": .002, "rad": .002, "turn": .03}         # 停留段內允許的位移（吋、度）
TINY = {"pos": .0006 / MM, "rad": .0006 / MM, "turn": .0006}    # 單精度下可靠量到的最小位移


def rows():
    with open(os.path.join(ROOT, "timing.csv"), encoding="utf-8", newline="") as f:
        return [r for r in csv.DictReader(f)]


def _first(part):
    M = model()
    c = M.by_part.get(part)
    if not c:
        raise LookupError(f"沒有 {part}")
    return c[0]


@lru_cache(None)
def _timing():
    """{變數: [(起, 訖, 起始值, 結束值)]}，只取主凸輪角。"""
    by = {}
    for r in rows():
        if r["主控"] == "cam_deg":
            by.setdefault(r["變數"], []).append(tuple(float(r[c]) for c in ("起始", "結束", "起始值", "結束值")))
    return {k: sorted(v) for k, v in by.items()}


@lru_cache(None)
def _tracks():
    """一次掃完整圈：(取樣角, {變數: 實測值})。每段動作的兩端加密取樣。"""
    M, by = model(), _timing()
    xs = [np.arange(0, 360.01, .1)]
    for rs in by.values():
        for a, b, v0, v1 in rs:
            if v0 != v1:
                xs += [a + (b - a) * np.linspace(-.1, .25, 29), b + (b - a) * np.linspace(-.25, .1, 29)]
    xs = np.unique(np.round(np.clip(np.concatenate(xs), 0, 360), 4))
    name = {v: M.by_part[m[0]][0] for v, m in MAP.items() if m[0] in M.by_part}
    ax = M.fk(st("cam", 0), [_first("DR_CamShaft")])[_first("DR_CamShaft")][1]
    pose = [M.fk(st("cam", float(x)), list(name.values())) for x in xs]
    out = {}
    for v, n in name.items():
        _, kind, axis, sign, _ = MAP[v]
        k = "xyz".index(axis)
        if kind == "turn":
            u = np.eye(3)[k]
            y = np.concatenate([[0.0], np.cumsum([measure._angle(p[n][0], q[n][0], u) for p, q in zip(pose, pose[1:])])])
        elif kind == "rad":
            y = np.array([float(np.linalg.norm(np.delete(p[n][1] - ax, k))) for p in pose])
        else:
            y = np.array([p[n][1][k] for p in pose])
        out[v] = sign * (y - y[0])
    return xs, out


def _implied(k, span, X, y, lo, hi):
    """凸輪網格在每個角度會把從動件放在哪裡（與 y 同單位），只算 lo–hi 這一段，其餘沿用 y。

    從動件的路徑取自它貼著凸輪走過的 span 區間；圓頭或滾子的半徑取那一段的實測距離，不讀設計值。
    """
    M = model()
    c = next(q for q in M.cams if q["k"] == k)
    cam, rol = M.find(c["cam"]), M.find(c["roller"])
    tree = measure._track(cam.final, cam.R.T @ np.array((1.0, 0.0, 0.0)), kin.CAMS[k][2] == "axial")

    def near(p, x):
        R, t = M.fk(st("cam", x), [cam.name])[cam.name]
        return tree.find_nearest(Vector(R.T @ (p - t)))[3]
    q = np.nonzero((X >= span[0]) & (X <= span[1]))[0]
    P = np.array([M.fk(st("cam", float(X[i])), [rol.name])[rol.name][1] for i in q])
    r = float(np.median([near(p, float(X[i])) for p, i in zip(P[::7], q[::7])]))
    o = np.argsort(y[q], kind="stable")
    Y, P = y[q][o], P[o]
    # 凸輪低段通常比從動件的止點再低一點（讓滾子不受壓），路徑兩端各順著原方向延長 5 %，才量得到凸輪面真正的終點
    w = .05 * (Y[-1] - Y[0])
    pt = lambda v: np.array([np.interp(v, Y, P[:, j]) for j in range(3)])
    P = np.vstack([2 * pt(Y[0]) - pt(Y[0] + w), P, 2 * pt(Y[-1]) - pt(Y[-1] - w)])
    Y = np.concatenate([[Y[0] - w], Y, [Y[-1] + w]])
    at = lambda v: np.array([np.interp(v, Y, P[:, j]) for j in range(3)])
    up = near(P[-1], (span[0] + span[1]) / 2) > near(P[0], (span[0] + span[1]) / 2)       # y 變大時離開凸輪
    out = y.copy()
    for i in np.nonzero((X >= lo) & (X <= hi))[0]:
        a, b = float(Y[0]), float(Y[-1])
        for _ in range(24):
            m = (a + b) / 2
            if (near(at(m), float(X[i])) > r) == up:
                b = m
            else:
                a = m
        out[i] = (a + b) / 2
    return out


def _onset(x, s, tiny):
    """由靜止起步的角度：用位移 .02 %–5 % 的取樣點擬合，外插到零。x 由靜止端往動作中段排列。

    起步的形式由資料決定：位移與角度的一次方（齒輪嚙合、直接頂到）、二次方或三次方（擺線凸輪）成正比，取殘差最小的一種。
    """
    lo, hi = max(2e-4, tiny), .05
    i0 = next((i for i, v in enumerate(s) if v > lo), None)
    if i0 is None:
        return None
    k = [i for i in range(i0, len(s)) if s[i] <= hi]
    k = k if len(k) >= 2 else [i0, min(i0 + 1, len(s) - 1)]
    best = None
    for p in (3, 2, 1) if len(k) > 3 else (3,):
        c, r, *_ = np.polyfit(s[k] ** (1 / p), x[k], 1, full=True)
        r = float(r[0]) if len(r) else 0.0
        if best is None or r < .5 * best[0]:
            best = r, float(c[1])
    return best[1]


def k05():
    by = _timing()
    X, got = _tracks()
    bad, lines, seen = [], [], 0
    for var in sorted(set(by) | set(MAP)):
        if var not in MAP or var not in by or var not in got:
            bad.append(f"{var}：沒有代表零件 {MAP.get(var, ['?'])[0]} 或沒有時序")
            continue
        kind, unit = MAP[var][1], MAP[var][4]
        rs, y = by[var], got[var]
        f = lambda x: float(np.interp(x, X, y))
        k = 1.0
        if unit is not None:
            one = next(v1 for a, b, v0, v1 in rs if a <= unit <= b and (v0 == v1 or b == unit))
            zero = f(next((a + b) / 2 for a, b, v0, v1 in rs if v0 == v1 == 0))
            k = (f(unit) - zero) / one
        for i, (a, b, v0, v1) in enumerate(rs):
            y = got[var]
            note = ""
            if (var, a) in SURFACE:
                y, note = _implied(*SURFACE[var, a], X, y, a - .3 * (b - a), b + .3 * (b - a)), "（凸輪面）"
            if v0 == v1:                            # 停留段：找出離兩端最遠的晃動
                q = (X > a) & (X < b)
                off = np.abs(y[q] - f((a + b) / 2)) > STILL[kind]
                if off.any():
                    d = float(np.minimum(X[q][off] - a, b - X[q][off]).max())
                    lines.append((d, f"{var} {a:g}–{b:g}° 應靜止，離端點 {d:.2f}° 處還在動"))
                continue
            seen += 1
            stroke, real = (v1 - v0) * k, f(b) - f(a)
            # 只給比例的變數，代表零件的位移不一定和比例成正比，只檢查有沒有這段動作；有實際單位的要相符
            if abs(real) < 1e-9 or abs(real - stroke) > max((.004 if unit is None and not note else .15) * abs(stroke), STILL[kind]):
                bad.append(f"{var} {a:g}–{b:g}°：行程量到 {real:.4f}，應為 {stroke:.4f}")
                continue
            s = (y - f(a)) / real
            w, m = b - a, (a + b) / 2
            # 相鄰的一段是停留才往外看；緊接著另一段動作時，交界是速度為零的點，只看段內
            q0 = a - (min(.3 * w, .8 * (rs[i - 1][1] - rs[i - 1][0])) if i and rs[i - 1][2] == rs[i - 1][3] else 0)
            q1 = b + (min(.3 * w, .8 * (rs[i + 1][1] - rs[i + 1][0])) if i + 1 < len(rs) and rs[i + 1][2] == rs[i + 1][3] else 0)
            p, q = (X >= q0) & (X <= m), (X >= m) & (X <= q1)
            tiny = TINY[kind] / abs(real)
            e = _onset(X[p], s[p], tiny), _onset(X[q][::-1], 1 - s[q][::-1], tiny)
            if None in e:
                bad.append(f"{var} {a:g}–{b:g}°：找不到起訖")
                continue
            lines.append((max(abs(e[0] - a), abs(e[1] - b)), f"{var} {a:g}–{b:g}°{note}：實測 {e[0]:.2f}–{e[1]:.2f}°"))
    lines.sort(reverse=True)
    v = BAD if bad else round(lines[0][0], 3)
    return res(v, f"量了 {seen} 段動作、{len(X)} 個角度。" + (head(bad, 5) + "。" if bad else "") + "最大：" + head([t for _, t in lines], 4))


# ── K16：十個階段的先後 ──────────────────────────────────────────
STAGES = ("按鍵", "字模落下", "組行", "傳送", "齊行", "鑄造", "修整", "推出鉛條", "字模回收", "分類歸位")


def _box(name, s, R=None, t=None):
    """物件在狀態 s 的世界包圍盒。"""
    M = model()
    R, t = M.fk(s, [name])[name]
    v = M.items[name].final.v @ R.T + t
    return v.min(0), v.max(0)


def k16():
    """每個階段取「做完」的那一格，十格必須依序遞增。"""
    M = model()
    fr = M.cycle()
    line = pieces()
    sb = M.by_part["AS_SBSleeve"][0]
    keys = M.by_part["KB_KeyButton"]
    slug = M.by_part["TR_Slug"][0]
    plunger = _first("CA_Plunger")
    jaw = _first("DL_FEJawFront")
    knife = [n for p in ("TR_KnifeLeft", "TR_KnifeRight") for n in M.by_part.get(p, ())]
    if not knife:
        raise LookupError("沒有修刀")
    names = [*line, sb, *keys, slug, plunger, jaw]
    pose = {f: M.fk(s, names) for f, s in fr}
    P = {n: np.array([pose[f][n][1] for f, _ in fr]) for n in names}
    F = [f for f, _ in fr]
    S = dict(fr)
    wid = {n: M.items[n].final.v @ np.array([1.0, 0, 0]) for n in line}
    first = lambda ok: next((F[i] for i in range(len(F)) if ok(i)), None)
    out = {}
    out["按鍵"] = first(lambda i: max(np.linalg.norm(P[k][i] - P[k][0]) for k in keys) > .02)
    out["字模落下"] = first(lambda i: max(np.linalg.norm(P[n][i] - P[n][0]) for n in line) > .5)

    def span(i):
        lo = min(P[n][i][0] + wid[n].min() for n in line)
        hi = max(P[n][i][0] + wid[n].max() for n in line)
        return lo, hi
    thick = sum(float(np.ptp(wid[n])) for n in line)
    together = lambda i: np.ptp([P[n][i][2] for n in line]) < .02 and span(i)[1] - span(i)[0] < thick + .30
    out["組行"] = first(together)
    lo, hi = _box(jaw, fr[0][1])
    out["傳送"] = first(lambda i: out["組行"] and F[i] >= out["組行"] and lo[0] < span(i)[0] and span(i)[1] < hi[0] and np.ptp([P[n][i][2] for n in line]) < .02
                      and np.linalg.norm(P[line[0]][i] - P[line[0]][min(i + 1, len(F) - 1)]) < .02)
    cast = [i for i in range(len(F)) if 0 < S[F[i]]["cam"] < 200]
    w = np.array([span(i)[1] - span(i)[0] for i in cast])
    out["齊行"] = F[cast[int(np.argmax(w > w.max() - .0008))]]
    z = np.array([P[plunger][i][2] for i in cast])
    out["鑄造"] = F[cast[int(np.argmax(z < z.min() + .01 * np.ptp(z)))]]
    ky = min(_box(n, fr[0][1])[0][1] for n in knife)
    last = [i for i in range(len(F)) if S[F[i]]["cam"] > 280]

    def slug_max(i):
        R, t = pose[F[i]][slug]
        return float((M.items[slug].final.v @ R.T + t)[:, 1].max())
    out["修整"] = next((F[i] for i in last if slug_max(i) < ky), None)
    end = P[slug][-1]
    still = [i for i in last if np.linalg.norm(P[slug][i:] - end, axis=1).max() < .002]
    out["推出鉛條"] = F[still[0]] if still else None
    boxed = np.array([P[n][last[-1] if S[F[-1]]["dist"] == 0 else next(i for i in last if S[F[i]]["dist"] > 0) - 1] for n in line])
    out["字模回收"] = next((F[i] for i in last if max(np.linalg.norm(P[n][i] - q) for n, q in zip(line, boxed)) < .02), None)
    home = {n: P[n][-1] for n in line}
    done = [i for i in last if S[F[i]]["dist"] > 0 and max(np.linalg.norm(P[n][i] - home[n]) for n in line) < .002]
    out["分類歸位"] = F[done[0]] if done else None
    seq = [out[k] for k in STAGES]
    bad = [f"{a}→{b}" for a, b, x, y in zip(STAGES, STAGES[1:], seq, seq[1:]) if x is None or y is None or x >= y]
    txt = "、".join(f"{k} {(v - 1) / M.fps:.2f}s" if v else f"{k} 沒有發生" for k, v in out.items())
    return res(len(bad), (head(bad) + "；" if bad else "") + "各階段完成時刻：" + txt)


# ── G02：轉軸 ────────────────────────────────────────────────────
def g02():
    r = measure.turns(model())
    none = [n for n, off, _ in r if off is None]
    tilt = [f"{n} 軸向差 {a:.3f}°" for n, off, a in r if off is not None and a > .02]
    worst = max(((off, n) for n, off, _ in r if off is not None), default=(0.0, ""))
    v = BAD if none or tilt else round(worst[0], 5)
    return res(v, f"{len(r)} 個轉動件；最大 {worst[0]:.5f} mm（{worst[1]}）" + ("；沒有宣告真實軸線：" + head(none) if none else "")
               + ("；" + head(tilt) if tilt else ""))


TABLE = {"K01": k01, "K02": k02, "K03": k03, "K04": k04, "K05": k05, "K13": k13, "K16": k16, "G02": g02}


def run(ids):
    out = {}
    for i in ids:
        try:
            out[i] = TABLE[i]()
        except Exception:
            out[i] = res(None, "執行失敗：" + traceback.format_exc(limit=-3).strip().replace("\n", "｜"))
    return out
