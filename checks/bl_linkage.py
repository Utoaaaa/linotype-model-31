"""傳動誤差：K06 凸輪與滾子、K07 齒輪、K08 連桿、K09 彈簧。全部由 .blend 的網格與求值後的姿態量測。"""
import math

import numpy as np

from linotype import kin, measure

from .common import BAD, MM, bom, carried, frames, head, model, res, runner, st

PAIRS = tuple(sorted(kin.CAMS))         # 要量的凸輪面：十個凸輪位置上的從動件（編號見 kin.CAMS）


# ── K06 ──────────────────────────────────────────────────────────
def k06():
    """十個凸輪：滾子表面到凸輪輪廓的最大間隙（應接觸的角度）與最深穿入（全程），每度一次。"""
    M = model()
    r = measure.cams(M, 1.0)
    have = {q[0] for q in r if q[1] is not None}
    miss = [k for k in PAIRS if k not in have]
    off = {k: sum(bool(kin.free(k, float(t))) for t in range(360)) for k in have}      # 依機構離開凸輪的角度數
    worst = max(((max(g, p), k, a if g >= p else b, "間隙" if g >= p else "穿入") for k, g, a, p, b in r if g is not None), default=(BAD,) * 4)
    note = f"{len(have)} 個凸輪面 × 360 個角度；最大在凸輪 {worst[1]} 的 {worst[2]:g}°（{worst[3]}）" if have else ""
    note += "；依機構離開凸輪的角度：" + "、".join(f"凸輪 {k} {n}°" for k, n in sorted(off.items()) if n)
    return res(BAD if miss else round(worst[0], 4), (f"沒有滾子可量的凸輪：{miss}。" if miss else "") + note)


# ── K07 ──────────────────────────────────────────────────────────
def _chain(M, n, stop):
    """n 往上到 stop（不含）之間，會轉的 (物件, 通道, 正常位置的世界轉軸)。"""
    out = []
    while n and n != stop:
        it = M.items[n]
        out += [(n, c, it.R[:, "xyz".index(c[1])]) for c in ("rx", "ry", "rz") if c in it.drv]
        n = it.parent
    return out


def _turned(M, chain, axis, s):
    """齒輪相對軸承、繞 axis 的總轉角（度）：把整條父子鏈上同軸的轉角加起來。"""
    return sum(M.value(n, c, s) * float(ax @ axis) for n, c, ax in chain)


def k07():
    """齒數由網格數出來；轉角取整個嚙合區間的累積值，區間內每一點都要維持同一比例。另以求值後的姿態核對轉角。"""
    M = model()
    count = {n: (want, got) for n, want, got in measure.teeth(M)}
    span = {"drive": (0.0, max(s["drive"] for _, s in frames())), "cam": (0.0, 360.0)}
    worst, bad, seen = (0.0, ""), [], []
    for q in M.gears:
        a, b = M.find(q["a"], q["b"]), M.find(q["b"], q["a"])
        c = M.find(q["carrier"], q["a"]) if q.get("carrier") else None
        if not a or not b:
            bad.append(f"{q['a']}×{q['b']}：缺零件")
            continue
        tag = f"{a.name}×{b.name}"
        for it in (a, b):
            if count[it.name][0] != count[it.name][1]:
                bad.append(f"{it.name}：宣告 {count[it.name][0]} 齒，網格有 {count[it.name][1]} 齒")
        want = q["sense"] * q["ta"] / q["tb"]
        zones = q.get("when") or [span[q["master"]]]
        zones = [zones] if np.ndim(zones) == 1 else zones
        ua, ub = q["axis_a"] / np.linalg.norm(q["axis_a"]), q["axis_b"] / np.linalg.norm(q["axis_b"])
        ca, cb = _chain(M, a.name, c and c.name), _chain(M, b.name, c and c.name)
        if any(abs(abs(float(ax @ u)) - 1) > 1e-6 for ch, u in ((ca, ua), (cb, ub)) for _, _, ax in ch):
            bad.append(f"{tag}：轉軸與宣告的方向不平行")
            continue
        state = (lambda v: {"kbd": 0.0, "cam": 0.0, "dist": 0.0, "drive": v}) if q["master"] == "drive" else (lambda v: st("cam", v))
        for z0, z1 in zones:
            xs = np.linspace(z0, z1, 13)
            A = np.array([_turned(M, ca, ua, state(x)) for x in xs])
            B = np.array([_turned(M, cb, ub, state(x)) for x in xs])
            tot = abs(B[-1] - B[0])
            if tot < 1:
                bad.append(f"{tag}：{z0:g}–{z1:g} 之間沒有轉動")
                continue
            e = float(np.abs((B - B[0]) - want * (A - A[0])).max()) / tot
            seen.append((e, f"{tag} {abs(want):.4g}"))
            worst = max(worst, (e, f"{tag}，{z0:g}–{z1:g}"))
            # 曲線上的轉角必須就是畫面上的轉角
            for it, u, T in ((a, ua, A), (b, ub, B)):
                names = [it.name] + ([c.name] if c else [])
                for i in (3, 8):
                    p0, p1 = M.fk(state(xs[0]), names), M.fk(state(xs[i]), names)
                    C = lambda p: p[c.name][0] @ c.R.T if c else np.eye(3)
                    d = measure._angle(C(p0).T @ p0[it.name][0], C(p1).T @ p1[it.name][0], u) - (T[i] - T[0])
                    d = (d + 180) % 360 - 180
                    if abs(d) > .12:
                        bad.append(f"{it.name}：姿態與轉角曲線差 {d:.3f}°")
    return res(BAD if bad or not seen else float(f"{worst[0]:.3g}"), (head(bad) + "。" if bad else "") + f"{len(M.gears)} 對齒輪、{len(count)} 個齒輪的齒數由網格數出；最大誤差在 {worst[1]}")


# ── K08 ──────────────────────────────────────────────────────────
def _hole(M, n, p, kids):
    """連桿 n 在銷點 p（世界座標、正常位置）的孔：回傳 (measure.bore 的結果, 帶孔的零件)。

    先看 n 自己的網格；附近 .5 吋內都沒有孔時，才往鎖死在 n 身上的零件找（連桿管端的眼螺栓）。
    n 自己有孔但位置偏了，會照偏差回報，不會被子件蓋掉；銷、螺絲、彈簧、軸套不算帶孔的零件。"""
    p = np.asarray(p, float)
    look = lambda it, **kw: measure.bore(it.final.v, it.final.f, (p - it.t) @ it.R, **kw)
    it = M.items[n]
    r = look(it) or look(it, reach=1.1, shift=.5)
    if r:
        return r, n
    todo, best = list(kids.get(n, ())), (None, n)
    while todo:
        c = M.items[todo.pop()]
        todo += kids.get(c.name, ())
        if c.empty or c.props.get("kind") in ("screw", "pin", "spring") or any(w in c.part for w in ("Pin", "Bushing", "Bearing")):
            continue
        r = look(c)
        if r and (best[0] is None or r[0] < best[0][0]):
            best = r, c.name
    return best


def k08():
    """每個銷接在兩件上的位置必須重合；同一支連桿的兩個銷接，由相鄰零件量到的孔距必須等於連桿本身的孔距。

    連桿本身的孔距由它的網格量（孔壁或銷身的圓柱面），不是只看宣告的銷點：把網格拉長、孔畫錯位置都會被抓到。"""
    M = model()
    by, pairs, miss = {}, [], []
    for j in M.joints:
        a, b = M.find(j["a"], j["b"]), M.find(j["b"], j["a"])
        if not a or not b:
            miss.append(j["name"] or f"{j['a']}–{j['b']}")
            continue
        pairs.append((a.name, b.name, j["p"], j["name"]))
    # 用 aim() 對準的連桿：一端的銷就是物件原點，銷在父零件上
    spring = {s["item"] for s in M.springs}
    for d in M.aims:
        it = M.items[d["item"]]
        if it.name not in spring and it.parent:
            pairs.append((it.name, it.parent, it.t, f"{it.name}–{it.parent}"))
    for a, b, p, _ in pairs:
        by.setdefault(a, []).append((b, p))
        by.setdefault(b, []).append((a, p))
    # 彈簧端點由 K09 量；連桿＝至少有兩個不同位置的銷接
    links = {n: v for n, v in by.items() if len(v) > 1 and np.ptp(np.array([p for _, p in v]), axis=0).max() > .1}
    want = [p for p, r in bom().items() if r["零件名稱"].endswith("連桿") and r["運動方式"].startswith("平面運動")]
    miss += [f"{n}（連桿要有兩端的銷接點）" for p in want for n in (M.by_part.get(p) or [p]) if n not in links]
    hole, hwho, kids = 0.0, "", {}
    aimed = {d["item"] for d in M.aims}
    for it in M.items.values():
        if it.parent and not it.drv and it.name not in aimed:             # 相對父零件不動的子件
            kids.setdefault(it.parent, []).append(it.name)
    for n, v in links.items():
        for m, p in v:
            r, by_kid = _hole(M, n, p, kids)
            if r is None:
                miss.append(f"{n} 與 {m} 的銷接處，{n} 的網格上沒有孔或銷")
            elif r[0] * MM > hole:
                hole, hwho = r[0] * MM, f"{n} 與 {m} 的銷接處" + (f"，孔在 {by_kid}" if by_kid != n else "")
    need = sorted({n for a, b, *_ in pairs for n in (a, b)})
    worst, who, longest, lwho = 0.0, "", 0.0, ""
    fr = frames()
    for f, s in fr:
        pose = M.fk(s, need)
        for a, b, p, name in pairs:
            e = float(np.linalg.norm(carried(a, p, pose) - carried(b, p, pose))) * MM
            if e > worst:
                worst, who = e, f"{name or a + '–' + b} @第 {f} 格"
        for n, v in links.items():
            q = [carried(m, p, pose) for m, p in v]
            for i in range(1, len(v)):
                e = abs(float(np.linalg.norm(q[i] - q[0])) - float(np.linalg.norm(v[i][1] - v[0][1]))) * MM
                if e > longest:
                    longest, lwho = e, f"{n} @第 {f} 格"
    v = BAD if miss or len(want) < 10 else round(max(worst, longest, hole), 4)
    return res(v, (f"量不到：{head(miss, 10)}。" if miss else "") + f"{len(pairs)} 個銷接、{len(links)} 支連桿 × {len(fr)} 格；"
               f"銷接最大錯開 {worst:.4f} mm（{who}），孔距最大變化 {longest:.4f} mm（{lwho}），網格上的孔心離銷點最多 {hole:.4f} mm（{hwho}）")


# ── K09 ──────────────────────────────────────────────────────────
def k09():
    """彈簧兩端跟著接點走；兩個接點的距離在循環中有變化時，彈簧長度必須跟著變；最短時各圈不可以擠進彼此。"""
    M = model()
    decl = {s["item"] for s in M.springs}
    bad = [f"{n}：零件表是彈簧，但沒有宣告兩端接點" for n, it in M.items.items()
           if it.props.get("kind") == "spring" and n not in decl
           or it.part.split("_")[-1].startswith("Spring") and it.part.endswith("Spring") and n not in decl and "線" in bom().get(it.part, {}).get("尺寸", "")]
    need = sorted({m.name for s in M.springs for m in (M.items[s["item"]], M.find(s["a"], s["item"]), M.find(s["b"], s["item"])) if m})
    fr = frames()[::2]
    rec = {s["item"]: [0.0, math.inf, 0.0, math.inf, 0.0] for s in M.springs}         # 端點誤差、長度下上限、接點距離下上限
    for f, s0 in fr:
        pose = M.fk(s0, need)
        for s in M.springs:
            n = s["item"]
            a, b = M.find(s["a"], n), M.find(s["b"], n)
            if not a or not b:
                continue
            it, r = M.items[n], rec[n]
            R, t = pose[n]
            L = s["L"] + sum(M.value(n, "key:" + k, s0) for k in it.keys)
            pa, pb = carried(a.name, s["pa"], pose), carried(b.name, s["pb"], pose)
            r[0] = max(r[0], float(np.linalg.norm(t - pa)) * MM, float(np.linalg.norm(R @ np.array((0, 0, L)) + t - pb)) * MM)
            r[1], r[2] = min(r[1], L * MM), max(r[2], L * MM)
            d = float(np.linalg.norm(pa - pb)) * MM
            r[3], r[4] = min(r[3], d), max(r[4], d)
    still = 0
    for s in M.springs:
        n = s["item"]
        e, lo, hi, dlo, dhi = rec[n]
        if hi == 0:
            bad.append(f"{n}：接點的零件不存在")
            continue
        if e > .05:
            bad.append(f"{n}：端點離接點 {e:.3f} mm")
        if s["moving"] and dhi - dlo > .05 and hi - lo < .5 * (dhi - dlo):
            bad.append(f"{n}：接點距離變化 {dhi - dlo:.2f} mm，彈簧沒有伸縮")
        if s.get("n") and lo / s["n"] / (s["d"] * MM) < .98:
            bad.append(f"{n}：最短時每圈只有 {lo / s['n']:.2f} mm，小於線徑 {s['d'] * MM:.2f} mm")
        still += dhi - dlo <= .05
    ends = max((r[0] for r in rec.values()), default=BAD)
    return res(len(bad) if M.springs else BAD, (head(bad) + "。" if bad else "") + f"{len(M.springs)} 支彈簧，其中 {len(M.springs) - still} 支在循環中伸縮；端點最大誤差 {ends:.4f} mm")


run = runner({"K06": k06, "K07": k07, "K08": k08, "K09": k09})
