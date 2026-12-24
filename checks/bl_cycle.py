"""鑄造循環：M08–M13、M19、M20、K14、V06、V07。

全部由檔案裡的網格與姿態量測：用射線量面與面的距離，用「試著移動一小段會不會撞到」判斷有沒有被托住或夾住。
鑄造的時刻、柱塞行程、第二升降臂起訖都由零件實際的動作找出來，不讀設計角度。
"""
import math
from functools import lru_cache

import numpy as np
from mathutils import Vector

from linotype import collide
from linotype import params as P

from .common import BAD, MM, band, ends, first, head, model, pieces, res, runner, solid, st, world

LOWER = .012                    # 吋（.3 mm）：試著往下移的距離
SIDE = .050                     # 吋：試著往前、往後移的距離（字模與夾板之間的間隙遠小於此）


# ── 共用 ─────────────────────────────────────────────────────────
def tree(parts, s, items=None):
    """幾個零件（全部物件）在狀態 s 的世界座標干涉樹。"""
    M, V, F, k = model(), [], [], 0
    names = items or [n for p in parts for n in M.by_part.get(p, ())]
    if not names:
        raise LookupError("沒有 " + "、".join(parts))
    pose = M.fk(s, names)
    for n in names:
        R, t = pose[n]
        v = M.verts(n, s) @ R.T + t
        V.append(v)
        F += [tuple(k + int(i) for i in f) for f in M.items[n].final.f]
        k += len(v)
    return collide._tree(np.vstack(V), F)


def hits(name, s, wall, d):
    """物件 name 在狀態 s 平移 d（吋）後，會不會撞到 wall。"""
    v = world(name, s) + np.asarray(d, float)
    return bool(wall.overlap(collide._tree(v, model().items[name].final.f)))


def ray(wall, p, d):
    """由 p 沿 d（單位向量）到 wall 的距離（吋）；沒有碰到回傳 None。"""
    return wall.ray_cast(Vector(p), Vector(d))[3]


def cross(wall, p, d, far):
    """由 p 沿 d 走到 far，依序穿過 wall 各面的距離。"""
    out, o, u = [], Vector(p), Vector(d)
    run = 0.0
    while True:
        q = wall.ray_cast(o, u, far - run)
        if q[0] is None:
            return out
        run += q[3]
        out.append(run)
        run += 1e-4
        o = Vector(p) + u * run


def sweep(ms, a, b, step, names):
    """[(值, 姿態)]：主控 ms 由 a 到 b。"""
    n = max(2, int(round((b - a) / step)) + 1)
    return [(float(v), model().fk(st(ms, float(v)), names)) for v in np.linspace(a, b, n)]


@lru_cache(None)
def cast():
    """(柱塞開始下降, 柱塞到底, 柱塞開始回升) 的凸輪角，由柱塞相對坩堝的位移找出。"""
    p, c = first("CA_Plunger"), first("CA_Crucible")
    q = sweep("cam", 0, 360, 1.0, [p, c])
    d = np.array([np.linalg.norm((a[c][0].T @ (a[p][1] - a[c][1])) - (q[0][1][c][0].T @ (q[0][1][p][1] - q[0][1][c][1]))) for _, a in q])
    top = d.max()
    if top < .1:
        raise LookupError("柱塞沒有下降")
    on = np.nonzero(d > .99 * top)[0]
    go = np.nonzero(d > .01 * top)[0]
    return q[go[0]][0], q[on[0]][0], q[on[-1]][0], float(top)


def casting():
    """鑄造保壓中段的主控狀態。"""
    _, a, b, _ = cast()
    return st("cam", (a + b) / 2)


# ── M08 ──────────────────────────────────────────────────────────
def m08():
    """整行送到左端後（鍵盤流程終點、主凸輪起轉前），每件都要坐在第一升降臂夾板的軌上、前後都被夾板擋住、左右都在夾板範圍內。"""
    M, s = model(), st("kbd", ends()["kbd"])
    jaw = ["DL_FEJawFront", "DL_FEJawBack", "DL_FEDuplexRail"]
    wall = tree(jaw, s)
    v = np.vstack([world(n, s) for p in jaw[:2] for n in M.by_part[p]])
    x0, x1 = v[:, 0].min(), v[:, 0].max()
    bad, line = [], pieces() + band()[:1]
    for n in line:
        w = world(n, s)
        why = []
        if not hits(n, s, wall, (0, 0, -LOWER)):
            why.append("沒有坐在軌上")
        if not hits(n, s, wall, (0, -SIDE, 0)) or not hits(n, s, wall, (0, SIDE, 0)):
            why.append("前後沒有被夾板擋住")
        if w[:, 0].min() < x0 or w[:, 0].max() > x1:
            why.append("超出夾板左右範圍")
        if why:
            bad.append(f"{n}：" + "、".join(why))
    return res(len(bad), head(bad) or f"12 個字模與 1 支間隔楔全部坐在夾板軌上（夾板 X {x0:.2f}–{x1:.2f} 吋）")


# ── M09 ──────────────────────────────────────────────────────────
def m09():
    """鑄造時沿整行打水平射線：左右夾口面的距離＝設定行寬；行內各件之間的空隙總和也要在門檻內（真的撐緊）。"""
    s = casting()
    line = pieces() + band()
    jaws = tree(["JU_JawLeft", "JU_JawRight"], s)
    own = [tree((), s, [n]) for n in line]                  # 每件各自求區間：相鄰兩件的端面重合，合成一棵樹會漏算
    v = np.vstack([world(n, s) for n in pieces()])
    xm = (v[:, 0].min() + v[:, 0].max()) / 2
    z0 = v[:, 2].min()
    y0 = P.Y_L
    worst, out = 0.0, []
    for y, z in ((.15, .30), (.15, .45), (-.15, .30), (-.15, .45), (.15, .75), (-.15, .75)):
        p = (xm, y0 + y, z0 + z)
        a, b = ray(jaws, p, (-1, 0, 0)), ray(jaws, p, (1, 0, 0))
        if a is None or b is None:
            continue
        w = a + b
        seg = []
        for t in own:
            x = cross(t, (xm - a - .2, p[1], p[2]), (1, 0, 0), w + .4)
            seg += [(max(q - .2, 0.0), min(r - .2, w)) for q, r in zip(x[::2], x[1::2])]
        gap, end = 0.0, 0.0
        for q, r in sorted(seg):
            gap, end = gap + max(0.0, q - end), max(end, r)
        gap += max(0.0, w - end)
        out.append((abs(w - P.MEASURE), gap, w))
        worst = max(worst, abs(w - P.MEASURE), gap)
    if len(out) < 3:
        return res(BAD, f"只有 {len(out)} 條射線量到左右夾口")
    e, g, w = max(q[0] for q in out), max(q[1] for q in out), out[0][2]
    return res(worst * MM, f"行寬 {w * MM:.3f} mm（設定 {P.MEASURE * MM:.3f}），差 {e * MM:.4f}；整行 13 件之間與兩端的空隙合計最多 {g * MM:.4f} mm")


# ── M10 ──────────────────────────────────────────────────────────
JAW_GAP = (.003, .008)          # 吋：第二次前進後鑄模到夾口的間隙（EP31 p.36；LMP p.149 為 .003–.005）


def rim(own, mold, x, zs):
    """在 x 處、高度 zs 各打一條往後的射線：own 朝鑄模那一面到鑄模正面的距離，取這一排的最小值（有一圈貼緊就不漏）。"""
    out = []
    for z in zs:
        p = (x, P.Y_L, z)
        c = cross(own, p, (0, 1, 0), .6)
        if not c:
            continue
        k = ray(mold, (x, P.Y_L + c[-1] - .05, z), (0, 1, 0))
        if k is not None and k < .5:
            out.append(abs(k - .05))
    return min(out) if out else BAD / MM


def m10():
    """鑄造時的鎖緊間隙，取最大：

    - 字模鑄字邊到鑄模正面：模槽上緣、下緣外側各打一排射線；
    - 噴口到鑄模背面；
    - 左右夾口到鑄模正面超出原廠間隙範圍（.003–.008 吋）的部分。
    """
    M, s = model(), casting()
    # 位在鑄造位置的那一組鑄模：離整行最近的本體
    line = np.vstack([world(n, s) for n in pieces()]).mean(0)
    body = min(M.by_part["CA_MoldBody"], key=lambda n: float(np.linalg.norm(world(n, s).mean(0) - line)))
    near = lambda part: min(M.by_part[part], key=lambda n: float(np.linalg.norm(world(n, s).mean(0) - world(body, s).mean(0))))
    mold = tree((), s, [body, near("CA_MoldCap"), near("CA_MoldLinerL"), near("CA_MoldLinerR")])
    slug = world(first("TR_Slug"), s)
    z0, z1 = slug[:, 2].min(), slug[:, 2].max()             # 模槽的下緣、上緣
    out = np.linspace(.006, .16, 12)
    face = {}
    for n in pieces():
        v, own = world(n, s), tree((), s, [n])
        a, b = v[:, 0].min(), v[:, 0].max()
        face[n] = max(rim(own, mold, a + (b - a) * u, z) for u in (.3, .5, .7) for z in (z0 - out, z1 + out))
    jaw = {}
    for part in ("JU_JawLeft", "JU_JawRight"):
        v, own = world(first(part), s), tree([part], s)
        x = v[:, 0].max() - .06 if part == "JU_JawLeft" else v[:, 0].min() + .06
        jaw[part] = min(rim(own, mold, x, z) for z in (z0 - out, z1 + out))
    slack = max(0.0, *(max(JAW_GAP[0] - g, g - JAW_GAP[1]) for g in jaw.values()))
    mp = first("CA_Mouthpiece")
    v = world(mp, s)
    y = v[:, 1].min()
    d = []
    for p in v[v[:, 1] < y + .004]:
        k = ray(mold, p + np.array((0, .05, 0)), (0, -1, 0))
        if k is not None and k < .5:
            d.append(k - .05)
    if len(d) < 4:
        return res(BAD, f"噴口前面只有 {len(d)} 點對到鑄模")
    seat, f = max(d), max(face.values())
    text = f"凸輪 {s['cam']:.0f}°：字模到鑄模最大 {f * MM:.4f} mm（{len(face)} 個，{max(face, key=face.get)}），噴口到鑄模背面最大 {seat * MM:.4f} mm（{len(d)} 點），"
    text += "左、右夾口到鑄模 " + "、".join(f"{g:.4f}" for g in jaw.values()) + f" 吋（原廠 {JAW_GAP[0]}–{JAW_GAP[1]}）"
    return res(max(f, seat, slack) * MM, text)


# ── M11、M20、M12 ────────────────────────────────────────────────
@lru_cache(None)
def slug_size():
    """鑄造位置（字面朝前）量到的鉛條 (長, 高＝字面到底, 厚, 底面的 Y)，單位吋。"""
    v = world(first("TR_Slug"), casting())
    lo, hi = v.min(0), v.max(0)
    return hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]


def m11():
    """鉛條網格的高度，以及鉛條通過背刀時底面與刀刃所在平面的距離，取較大者。"""
    M = model()
    sl, kn = first("TR_Slug"), first("TR_KnifeBack")
    _, h, _ = slug_size()
    e = abs(h - P.SLUG_H)
    _, _, up, _ = cast()
    pas = []
    for c in np.arange(up, 300, 1.0):
        s = st("cam", float(c))
        if M.hidden(sl, s):
            continue
        a, b = world(sl, s), world(kn, s)
        edge = b[b[:, 1] < b[:, 1].min() + .002]
        lo, hi = a.min(0), a.max(0)
        q = edge[(edge[:, 0] > lo[0] - .2) & (edge[:, 0] < hi[0] + .2)]
        if len(q) and hi[2] > edge[:, 2].min() and lo[2] < edge[:, 2].max() and lo[0] < edge[:, 0].max() + .02 and hi[0] > edge[:, 0].min() - .02 and a[:, 1].max() < b[:, 1].max():
            pas.append((abs(float(edge[:, 1].min() - a[:, 1].max())), float(c)))
    if not pas:
        return res(BAD, f"鉛條高 {h * MM:.3f} mm，但轉動途中沒有經過背刀")
    d, c = min(pas)
    return res(max(e, d) * MM, f"鉛條高 {h * MM:.4f} mm（.918 吋＝{P.SLUG_H * MM:.4f}）；{pas[0][1]:.0f}–{pas[-1][1]:.0f}° 經過背刀，刀刃離底面 {d * MM:.4f} mm")


def m20():
    """鉛條厚度與左右修刀刀刃間距，和設定點數比較，取較大的誤差。"""
    want = P.SLUG_PT * P.POINT
    _, _, t = slug_size()
    s = st("cam", 0)
    a, b = world(first("TR_KnifeLeft"), s), world(first("TR_KnifeRight"), s)
    z0, z1 = max(a[:, 2].min(), b[:, 2].min()), min(a[:, 2].max(), b[:, 2].max())
    ta, tb = tree(["TR_KnifeLeft"], s), tree(["TR_KnifeRight"], s)
    y0, y1 = max(a[:, 1].min(), b[:, 1].min()), min(a[:, 1].max(), b[:, 1].max())
    xm = (a[:, 0].max() + b[:, 0].min()) / 2
    w = []
    for z in np.linspace(z0 + .05, z1 - .05, 7):
        d = [(ray(ta, (xm, y, z), (-1, 0, 0)), ray(tb, (xm, y, z), (1, 0, 0))) for y in np.linspace(y0 + .003, y1 - .003, 25)]
        d = [p + q for p, q in d if p is not None and q is not None]
        if d:
            w.append(min(d))
    if len(w) < 5:
        return res(BAD, "量不到左右修刀的間距")
    k = max(w, key=lambda q: abs(q - want))
    return res(max(abs(t - want), abs(k - want)) * MM, f"設定 {P.SLUG_PT} 點＝{want * MM:.4f} mm；鉛條厚 {t * MM:.4f}、兩刀刃間距 {k * MM:.4f} mm")


def m12():
    """循環結束時，鉛條到收集盤底面、到前緣導條的距離，取較大者。方向取收集盤本身的座標軸。

    前緣導條是鎖在盤上的獨立零件（C52 p.76），所以盤底只量收集盤、前緣只量導條；缺任何一件都算失敗。
    """
    M, s = model(), st("cam", ends()["cam"])
    sl, gl = first("TR_Slug"), first("TR_Galley")
    if M.hidden(sl, s):
        return res(BAD, "循環結束時看不到鉛條")
    R = M.fk(s, [gl])[gl][0]
    v = world(sl, s)
    c = v.mean(0)
    out = []
    for part, d in (("TR_Galley", -R[:, 2]), ("TR_GalleyRail", -R[:, 1])):
        first(part)
        wall = tree([part], s)
        q = [ray(wall, p + (c - p) * 1e-3, d) for p in v]
        q = [k for k in q if k is not None]
        out.append(min(q) if q else BAD / MM)
    return res(max(out) * MM, f"到盤底 {out[0] * MM:.4f} mm、到前緣擋條 {out[1] * MM:.4f} mm")


# ── M13 ──────────────────────────────────────────────────────────
def m13():
    """第二升降臂帶著字模上升時，每個字模都要由齒條的齒托住；循環結束時間隔楔要坐在盒軌上。"""
    M = model()
    bar = first("RE_SEBar")
    q = sweep("cam", 200, 360, 1.0, [bar])
    z = np.array([p[bar][1][2] for _, p in q])
    lo, hi = int(np.argmin(z)), int(np.argmax(z))
    low = np.nonzero(z < z.min() + .002)[0][-1]
    top = next((i for i in range(low, len(z)) if z[i] > z[low:].max() - .002), len(z) - 1)
    if z.max() - z.min() < 10:
        return res(BAD, "第二升降臂沒有帶字模上升")
    bad = set()
    at = np.linspace(q[low][0], q[top][0], 7)[1:]
    for c in at:
        s = st("cam", float(c))
        wall = tree(["RE_SEBar"], s)
        x = world(bar, s)[:, 0]
        for n in pieces():
            v = world(n, s)
            if not hits(n, s, wall, (0, 0, -LOWER)) or v[:, 0].min() < x.min() - .05 or v[:, 0].max() > x.max() + .05:
                bad.add(f"{n}：凸輪 {c:.0f}° 沒有掛在齒條上")
    s = st("cam", ends()["cam"])
    rail = tree(["AS_SBRailFront", "AS_SBRailBack"], s)
    sl = band()[0]
    if not hits(sl, s, rail, (0, 0, -LOWER)):
        bad.add(f"{sl}：循環結束時沒有坐在盒軌上")
    del lo, hi
    return res(len({b.split('：')[0] for b in bad}), head(sorted(bad)) or f"凸輪 {at[0]:.0f}–{at[-1]:.0f}° 之間 12 個字模都由齒條托著上升；間隔楔回到盒軌上")


# ── M19 ──────────────────────────────────────────────────────────
def m19():
    """柱塞有效行程（進料孔被柱塞封住之後）× 柱塞截面積，除以鉛條體積。"""
    M = model()
    p, c = first("CA_Plunger"), first("CA_Crucible")
    a, b = st("cam", 0), casting()
    P0, P1 = M.fk(a, [p, c]), M.fk(b, [p, c])
    q0 = P0[c][0].T @ (P0[p][1] - P0[c][1])
    q1 = P1[c][0].T @ (P1[p][1] - P1[c][1])
    u = (q1 - q0) / np.linalg.norm(q1 - q0)                 # 行程方向（坩堝座標）
    L = float(np.linalg.norm(q1 - q0))
    v = M.verts(p, a) @ (P0[c][0].T @ P0[p][0]).T + q0       # 柱塞頂點（坩堝座標，起點位置）
    e1 = np.cross(u, (0, 1, 0))
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(u, e1)
    low = v[v @ u > (v @ u).max() - .02]                     # 柱塞底面
    o = (np.array(((low @ e1).min() + (low @ e1).max(), (low @ e2).min() + (low @ e2).max())) / 2)
    r = float(np.hypot(low @ e1 - o[0], low @ e2 - o[1]).max())
    # 井壁上的進料孔：由軸線往外打射線，比井壁遠的方向就是孔
    wall = collide._tree(M.items[c].final.v, M.items[c].final.f)
    z0 = float((v @ u).max())
    shut = 0.0
    for k in np.arange(0, L, .02):
        ax = e1 * o[0] + e2 * o[1] + u * (z0 + k)
        ds = [ray(wall, ax, tuple(math.cos(t) * e1 + math.sin(t) * e2)) for t in np.linspace(0, 2 * math.pi, 72, endpoint=False)]
        if any(d is None or d > r + .08 for d in ds):
            shut = k + .02
    vol = math.pi * r * r * (L - shut)
    sv = solid(first("TR_Slug"))[0]
    return res(vol / sv, f"柱塞直徑 {2 * r:.4f} 吋、行程 {L:.3f} 吋（進料孔在 {shut:.2f} 吋封住），排出 {vol:.4f} 立方吋；鉛條 {sv:.4f} 立方吋")


# ── K14 ──────────────────────────────────────────────────────────
def k14():
    """間隔楔：在鑄造線高度量整支厚度（套片右面到長楔左面），和「起始厚度＋斜度 × 長楔上升量」比較。

    斜度由長楔網格的斜面量得，上升量由兩件的相對位置量得；整個鑄造循環每 2 度量一次。
    """
    M = model()
    sl, wd = band()
    m = M.items[wd].final.v @ M.items[wd].R.T
    # 長楔右面（斜面）的斜度：每一小段高度取最右側的點，做直線擬合
    z = m[:, 2]
    zs = np.linspace(z.min() + .15, z.max() - .15, 60)
    t = collide._tree(m, M.items[wd].final.f)
    y = m[:, 1].mean() + .22
    pts = [(h, 10 - d) for h, d in ((h, ray(t, (10, y, h), (-1, 0, 0))) for h in zs) if d is not None and d < 20]
    if len(pts) < 20:
        return res(BAD, "量不到長楔的斜面")
    k = np.polyfit([p[0] for p in pts], [p[1] for p in pts], 1)
    taper = -float(k[0])
    worst, at, rise, thick = 0.0, 0, 0.0, []
    ref = None
    for c in np.arange(0, 311, 2.0):
        s = st("cam", float(c))
        pose = M.fk(s, [sl, wd])
        a, b = world(sl, s), world(wd, s)
        h = float((pose[wd][1] - pose[sl][1])[2])
        z0 = a[:, 2].min() + P.MAT_CONST
        w = tree((), s, [sl, wd])
        x0, x1 = min(a[:, 0].min(), b[:, 0].min()), max(a[:, 0].max(), b[:, 0].max())
        yy = (a[:, 1].min() + a[:, 1].max()) / 2 + .22
        q = ray(w, (x0 - .5, yy, z0), (1, 0, 0)), ray(w, (x1 + .5, yy, z0), (-1, 0, 0))
        if None in q:
            return res(BAD, f"凸輪 {c:.0f}° 量不到間隔楔的厚度")
        d = (x1 + .5 - q[1]) - (x0 - .5 + q[0])
        if ref is None:
            ref = d, h
        e = abs(d - (ref[0] + taper * (h - ref[1])))
        rise = max(rise, h - ref[1])
        thick.append(d)
        if e > worst:
            worst, at = e, c
    return res(worst * MM, f"斜度由網格量得 {taper:.5f}；長楔上升 {rise * MM:.2f} mm，厚度 {min(thick) * MM:.3f}→{max(thick) * MM:.3f} mm，與計算最多差 {worst * MM:.4f} mm（{at:.0f}°）")


# ── V06、V07 ─────────────────────────────────────────────────────
@lru_cache(None)
def stock(end):
    """循環開始（False）或結束（True）時，收在字模庫裡的字模與盒裡的間隔楔 {名稱: 位置}。

    收在字模庫：由字模中心往庫面法向兩側打射線，兩側都碰到上、下板。收在盒裡：耳坐在盒軌上。
    """
    M = model()
    f = M.cycle()
    s = f[-1][1] if end else f[0][1]
    names = [n for p in ("MG_Matrix", "AS_SBSleeve") for n in M.by_part[p]]
    pose = M.fk(s)
    wall = tree(["MG_PlateUpper", "MG_PlateLower"], s)
    rail = tree(["AS_SBRailFront", "AS_SBRailBack"], s)
    out = {}
    for n in names:
        if M.hidden(n, s):
            continue
        R, t = pose[n]
        if M.items[n].part == "MG_Matrix":
            v = M.items[n].final.v
            c = R @ ((v.min(0) + v.max(0)) / 2) + t
            u = R[:, 1]                                     # 字模前後方向＝庫面法向
            a, b = ray(wall, c, u), ray(wall, c, -u)
            if a is not None and b is not None and a < .6 and b < .6:
                out[n] = c
        elif hits(n, s, rail, (0, 0, -LOWER)):
            out[n] = t
    return out


def _count(q):
    M = model()
    return tuple(sum(M.items[n].part == p for n in q) for p in ("MG_Matrix", "AS_SBSleeve"))


def v06():
    a, b = _count(stock(False)), _count(stock(True))
    M = model()
    n = [M.count.get(p, 0) for p in ("MG_Matrix", "AS_SBSleeve", "AS_SBWedge")]
    miss = abs(n[0] - a[0]) + abs(n[1] - a[1]) + abs(n[1] - n[2])
    return res(abs(a[0] - b[0]) + abs(a[1] - b[1]) + miss, f"循環前：字模庫 {a[0]} 個、間隔楔盒 {a[1]} 支；循環後：{b[0]} 個、{b[1]} 支；檔案中共 {n[0]} 個字模、{n[1]} 支間隔楔")


def v07():
    """每一槽循環後的字模位置要和循環前一一對應（.05 mm），示範行的字模還要在自己齒形的那一槽；間隔楔盒的格位也一樣。"""
    M = model()
    a, b = stock(False), stock(True)
    group = lambda q, n: int(M.items[n].props["channel"]) if M.items[n].part == "MG_Matrix" else "間隔楔"
    A, B = {}, {}
    for src, dst in ((a, A), (b, B)):
        for n, p in src.items():
            dst.setdefault(group(src, n), []).append((n, p))
    bad, worst = [], 0.0
    for k in A:
        q = np.array([p for _, p in A[k]])
        for n, p in B.get(k, ()):
            d = float(np.linalg.norm(q - p, axis=1).min()) * MM
            if d > .05:
                bad.append(f"{n} 離最近的格位 {d:.2f} mm")
            else:
                worst = max(worst, d)
        if len(B.get(k, ())) != len(A[k]):
            bad += [f"{n} 沒有歸位" for n, _ in A[k] if n not in b]
    for n in pieces() + band()[:1]:
        if n not in b:
            bad.append(f"{n} 沒有歸位")
    return res(len(set(bad)), head(sorted(set(bad))) or f"{len(b)} 件全部在原有的格位上，最多差 {worst:.4f} mm；示範行 12 個字模回到自己的槽、間隔楔回到盒內")


run = runner({"M08": m08, "M09": m09, "M10": m10, "M11": m11, "M12": m12, "M13": m13, "M19": m19, "M20": m20, "K14": k14, "V06": v06, "V07": v07})
