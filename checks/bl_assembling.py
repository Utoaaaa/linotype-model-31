"""逐鍵放字：M03、M05、M06。

每個按鍵按下後 0–.26 秒整條動作鏈的姿態存在成品檔的 asm_meta（linotype/cases.py）。示範行只用到 12 個字，其餘的鍵在時間軸上
沒有動作，靠這些姿態逐鍵檢查。這裡不採信「哪個字模會被放出」的說法，全部由網格判斷：
- 動作鏈的每一節都要真的頂住下一節，否則下一節會動就是假的；也不可以撞到鄰鍵或其他零件；
- 字模每一刻只受重力沿槽道往下滑，擋片（pawl）的網格還擋著就停住；
- 放出的是哪一槽，由字模網格的齒形讀出，再和鍵帽上的字比對。
"""
import math
from functools import lru_cache

import numpy as np

from linotype import collide
from linotype import params as P

from .bl_structure import mesh_teeth, table
from .common import BAD, MM, band, ends, head, model, pieces, res, runner, st
from .pose import Pose, resolve, scan_world

TOUCH = .05 / MM
SLOP = .10                      # 沒有宣告深度時的互穿容許值不適用；宣告的接觸一律以宣告深度為準（collide.World.judge）
G = 386.0886                    # 吋／秒²
MU = .20                        # 黃銅對黃銅，和 linotype/path.py 相同
SETTLE = .16                    # 鍵盤凸輪轉完後，再讓整疊字模滑動的時間（秒）
PUSH = [("KB_KeyLever", "KB_KeyBar"), ("KB_KeyBar", "KB_Trigger")]                                      # 手指按下時
LIFT = [("KB_Cam", "KB_RubberRoll"), ("KB_CamYoke", "KB_ShortKeyrod"), ("KB_ShortKeyrod", "KB_LongKeyrod"), ("KB_LongKeyrod", "MG_OperatingLever"),
        ("MG_OperatingLever", "MG_EscapementLever"), ("MG_EscapementLever", "MG_Plunger"), ("MG_Plunger", "MG_Verge"),
        ("MG_Verge", "MG_PawlFront"), ("MG_Verge", "MG_PawlRear")]                                      # 凸輪抬到最高時


# ── 資料 ─────────────────────────────────────────────────────────
@lru_cache(None)
def presses():
    """({鍵: {物件: {通道: 值}}}, 時刻)；形狀鍵（verge 彈簧的彎曲）不覆寫。"""
    q = model().meta.get("press") or {"t": [], "keys": {}}
    return {k: {n: {c: v for c, v in d.items() if len(c) <= 2} for n, d in o.items()} for k, o in q["keys"].items()}, np.array(q["t"], float)


def rest():
    """全部零件在靜止位置（循環開始）。"""
    return st("kbd", 0.0)


@lru_cache(None)
def home():
    """靜止時的姿態與每件的包圍盒。"""
    M = model()
    names = [n for n, it in M.items.items() if not it.empty and it.group[:2] in ("01", "02")] + [n for n in M.by_part["MG_Matrix"]]
    names = list(dict.fromkeys(names))
    p = Pose(rest(), names)
    lo, hi = np.empty((len(names), 3)), np.empty((len(names), 3))
    for i, n in enumerate(names):
        R, t = p.rt[n]
        v = M.items[n].final.v @ R.T + t
        lo[i], hi[i] = v.min(0), v.max(0)
    return p, names, lo, hi


@lru_cache(None)
def stacks():
    """{槽號（由齒形量得）: 由低到高的字模}。"""
    M = model()
    code = {t: ch for ch, (t, _) in table().items()}
    p = home()[0]
    out = {}
    for n in M.by_part["MG_Matrix"]:
        out.setdefault(code.get(mesh_teeth(M.items[n].ob.data.name)), []).append(n)
    for ns in out.values():
        ns.sort(key=lambda n: p.rt[n][1][2])
    return out


def at(key, k):
    """按鍵 key 第 k 個取樣時刻的覆寫值。"""
    q = presses()[0][key]
    return {n: {c: v[k] for c, v in d.items()} for n, d in q.items() if d}


def peak(key, part, ch):
    """該鍵的零件 part 位移最大的取樣序號。"""
    n, d = next((n, d) for n, d in presses()[0][key].items() if n.rsplit("_", 1)[0] == part)
    v = np.array(d[ch])
    return int(np.argmax(np.abs(v - v[0]))), n


# ── 字模沿槽滑動 ─────────────────────────────────────────────────
@lru_cache(None)
def slide(key):
    """按一次鍵：[(擋片擋住的那一槽, 放出幾個, 說明)]。

    用這個鍵帶動的前、後擋片網格，對它們所擋的那一槽最低兩個字模逐步推進：每步依重力加速前進，碰到擋片就停。
    """
    M, W, s = model(), scan_world(), rest()
    q, T = presses()
    par = lambda p: [n for n in q[key] if n.rsplit("_", 1)[0] == p]
    front, rear = par("MG_PawlFront"), par("MG_PawlRear")
    if len(front) != 1 or len(rear) != 1:
        return None, 0, f"動作鏈帶動 {len(front)} 片前擋片、{len(rear)} 片後擋片"
    pawls = [front[0], rear[0]]
    P0 = home()[0]
    pose = [M.fk(s, pawls, over=at(key, k)) for k in range(len(T))]
    M.restore()
    dt = float(T[1] - T[0])
    pose += [pose[-1]] * int(math.ceil(SETTLE / dt))

    def blocks(n, d, m, rt):
        """擋片 n 在姿態 rt 時，會不會擋到已經下滑 d（向量）的字模 m。"""
        R, t = rt[n]
        v = W.small(n, s) @ R.T + t - d
        return bool(tree[m].overlap(collide._tree(v, W.solid(n).f)))
    # 這兩片擋片擋的是哪一槽：靜止時字模往下推一點就會碰到前擋片的那一疊
    tree, hold = {}, []
    c0 = P0.rt[front[0]][1]
    for ch, ns in stacks().items():
        if len(ns) < 2 or np.linalg.norm(P0.rt[ns[0]][1] - c0) > 3.0:
            continue
        a, b = (P0.rt[n][1] for n in ns[:2])
        u = (a - b) / np.linalg.norm(a - b)
        R, t = P0.rt[ns[0]]
        tree[ns[0]] = collide._tree(W.small(ns[0], s) @ R.T + t, W.solid(ns[0]).f)
        if blocks(front[0], u * .012, ns[0], pose[0]):
            hold.append((ch, ns[:2], u, float(np.linalg.norm(a - b))))
    if len(hold) != 1:
        return None, 0, f"前擋片 {front[0]} 擋住 {len(hold)} 槽"
    ch, m, u, pitch = hold[0]
    R, t = P0.rt[m[1]]
    tree[m[1]] = collide._tree(W.small(m[1], s) @ R.T + t, W.solid(m[1]).f)
    acc = G * (-u[2] - MU * math.hypot(u[0], u[1]))
    d, v = [0.0, 0.0], [0.0, 0.0]
    for rt in pose[1:]:
        for i in (0, 1):
            v[i] += acc * dt
            go = d[i] + v[i] * dt
            if i:
                go = min(go, d[0])                              # 第二個不會超過第一個
            while d[i] < go - 1e-9:
                n = min(d[i] + .03, go)
                if d[i] < 2 * pitch and any(blocks(p, u * n, m[i], rt) for p in pawls):
                    v[i] = 0.0
                    break
                d[i] = n
    out = (d[0] > pitch) + (d[1] > pitch + .05)
    return ch, out, f"第一個滑出 {d[0]:.2f} 吋、第二個前進 {d[1]:.3f} 吋（字模節距 {pitch:.3f}）"


# ── M05 ──────────────────────────────────────────────────────────
def m05():
    q = presses()[0]
    keys = [str(n) for n in range(90)] + ["0b"]
    if any(k not in q for k in keys):
        return res(BAD, "檔案裡缺少逐鍵動作：" + head([k for k in keys if k not in q]))
    seen, bad = {}, []
    for k in keys:
        ch, n, why = slide(k)
        seen.setdefault(ch, []).append(k)
        if n != 1 or ch is None:
            bad.append(f"鍵 {k}：放出 {n} 個（{why}）")
    miss = [c for c in range(P.CH_N) if c not in seen]
    bad += [f"第 {c} 槽沒有任何鍵能放字" for c in miss] + [f"第 {c} 槽由 {len(v)} 個鍵放字" for c, v in seen.items() if c is not None and len(v) > 1]
    d = slide("20")[2]
    return res(len(bad), head(bad) or f"91 槽各作動一次，前擋片退開時放出第一個、後擋片同時擋住第二個，每次剛好放出 1 個（例：鍵 20，{d}）")


# ── M03 ──────────────────────────────────────────────────────────
def chain(key):
    """一個鍵的動作鏈：每一節有沒有頂住下一節、有沒有撞到別的零件。回傳問題清單。"""
    M, W, s = model(), scan_world(), rest()
    P0, names, lo, hi = home()
    q = presses()[0][key]
    mine = {n.rsplit("_", 1)[0]: n for n in q}
    bad = []
    times = {}
    for part, ch, pairs in (("KB_KeyBar", "z", PUSH), ("KB_LongKeyrod", "z", LIFT)):
        k, _ = peak(key, part, ch)
        times[k] = pairs
    k9 = len(presses()[1]) // 2
    for k in {*times, k9}:
        over = at(key, k)
        p = Pose(s, list(q), over)
        M.restore()
        moved = set(q)
        p.rt = {**P0.rt, **p.rt}
        for a, b in times.get(k, ()):
            best = min((p.gap(mine.get(a, a), o) for o in ([mine[b]] if b in mine else resolve(b))), default=9)
            if best > TOUCH:
                bad.append(f"{mine.get(a, a)} 沒有頂到 {mine.get(b, b)}（{best * MM:.2f} mm 以上）")
        for n in moved:
            if n not in M.items or M.items[n].keys:
                continue
            R, t = p.rt[n]
            v = M.items[n].final.v @ R.T + t
            near = np.nonzero(np.all(lo <= v.max(0), axis=1) & np.all(hi >= v.min(0), axis=1))[0]
            for o in {names[i] for i in near} - {n}:
                if o in moved or M.items[o].keys:
                    continue
                if p.meet(n, o, -2 * collide.EPS):
                    dep = -p.gap(n, o) * MM
                    if W.judge(n, o, dep)[0] == "BAD":
                        bad.append(f"{n} 撞到 {o} {dep:.2f} mm")
    return bad


def m03():
    M = model()
    q = presses()[0]
    keys = [str(n) for n in range(90)] + ["0b"]
    if any(k not in q for k in keys):
        return res(BAD, "檔案裡缺少逐鍵動作：" + head([k for k in keys if k not in q]))
    wrong, note = [], []
    cap = {n: M.items[n].props.get("legend") for n in M.by_part.get("KB_KeyButton", ())}
    for k in keys:
        n = int(k.rstrip("b"))
        ch, cnt, why = slide(k)
        got = M.items[stacks()[ch][0]].props.get("letter") if ch is not None and cnt else None
        want = cap.get(f"KB_KeyButton_{n + 1:03d}")
        bad = chain(k)
        if want is None or got != want or bad:
            wrong.append(f"鍵 {k}（鍵帽 {want or '沒有標字'}）放出 {got or '無'}" + ("，" + head(bad, 2) if bad else ""))
        note.append(got)
    return res(len(wrong), head(wrong) or f"90 鍵逐一按下（e 鍵輪流兩槽，共 91 次）：動作鏈 {len(PUSH) + len(LIFT)} 個接點都頂住、沒有撞到別的零件，放出的字模都和鍵帽相同")


# ── M06 ──────────────────────────────────────────────────────────
def m06():
    """組字完成時由左到右讀字模的齒形、換成鍵帽上的字；按鍵的先後也由檔案裡鍵桿的動作讀出。"""
    M, text = model(), P.DEMO_TEXT
    code = {t: ch for ch, (t, _) in table().items()}
    cap = {}
    for k in presses()[0]:
        if k != "space":
            ch = slide(k)[0]
            cap[ch] = M.items[f"KB_KeyButton_{int(k.rstrip('b')) + 1:03d}"].props.get("legend")
    s = st("kbd", ends()["kbd"])
    line = pieces() + band()[:1]
    pose = M.fk(s, line)
    order = sorted(line, key=lambda n: pose[n][1][0])
    got = [" " if M.items[n].part == "AS_SBSleeve" else cap.get(code.get(mesh_teeth(M.items[n].ob.data.name))) for n in order]
    # 按鍵順序：每支鍵桿第一次離開靜止位置的時刻
    hit = []
    for n in M.by_part["KB_KeyLever"] + M.by_part.get("KB_SpacebandKeyRod", []):
        d = M.items[n].drv.get("rx")
        if d is None:
            continue
        T = np.arange(0, ends()["kbd"], .01)
        v = np.array([M.value(n, "rx", {"kbd": t}) for t in T])
        k = np.nonzero(np.abs(v - v[0]) > .05)[0]
        if len(k):
            hit.append((T[k[0]], " " if "Spaceband" in n else M.items["KB_KeyButton_" + n.rsplit("_", 1)[1]].props.get("legend")))
    keyed = [c for _, c in sorted(hit, key=lambda q: q[0])]
    bad = [f"第 {i + 1} 位是 {a or '?'}，應為 {b}" for i, (a, b) in enumerate(zip(got, text)) if a != b]
    bad += [f"第 {i + 1} 次按鍵是 {a or '?'}，應為 {b}" for i, (a, b) in enumerate(zip(keyed, text)) if a != b]
    n = len(bad) + abs(len(got) - len(text)) + abs(len(keyed) - len(text))
    return res(n, head(bad) or f"按鍵順序與組好的行都是「{''.join(got)}」（字模由齒形讀出槽號，再查鍵帽）")


run = runner({"M03": m03, "M05": m05, "M06": m06})
