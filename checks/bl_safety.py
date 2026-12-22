"""安全停機情境：M16。

情境（觸發後整條聯鎖鏈的姿態、應該頂住與分開的零件）由各機構模組提供，存在成品檔的 asm_meta；這裡用成品檔的網格逐項量測：
1. contacts：依作用順序，每一對都要真的頂住（≤ .05 mm）；
2. clear：觸發後必須分開（≥ .10 mm），例如離合器的摩擦塊與輪緣；
3. normal：同一時刻正常運轉時不可碰到（≥ .10 mm），否則平常就會誤停；
4. 觸發後所有銷接點仍要接著（≤ .01 mm），連桿不可以為了湊位置而脫開；
5. 觸發後不可多出沒有宣告、或超過宣告深度的互穿。
"""
import numpy as np

from .common import BAD, MM, carried, head, model, res, runner, st
from .pose import Pose, near, resolve, scan_world, shifted

NAMES = {"vise_open": "夾口沒有關好", "pump_stop": "行沒撐滿、鎖泵", "second_elevator": "移轉滑座沒有回位、第二升降臂擋住",
         "distributor_stop": "分類器螺桿卡住", "clutch_stop": "移轉沒有到底、主離合器脫開"}
TOUCH, CLEAR, JOINT = .05 / MM, .10 / MM, .01


def full(q):
    """情境只寫主要的主控值時，其餘主控依示範流程補齊。"""
    q = {k: float(v) for k, v in q.items()}
    if len(q) == 1 and "drive" not in q:
        return st(*next(iter(q.items())))
    return {**dict(kbd=0.0, cam=0.0, dist=0.0, drive=0.0), **q}


def trial(name):
    """一個情境的 (問題清單, 摘要)。"""
    M = model()
    q = M.meta.get("safety", {}).get(name)
    if q is None:
        why = next((m for m in M.meta.get("missing", ()) if m.startswith(name)), "檔案裡沒有這個情境")
        return [why], ""
    s, over, bad = full(q["state"]), q["over"], []
    lost = [n for n in over if n not in M.items]
    if lost:
        return ["覆寫的物件不存在：" + "、".join(lost)], ""
    base = M.fk(s)
    P0 = Pose(s, base)
    trig = M.fk(s, over=over)
    P1 = Pose(s, base, over)
    moved = shifted(base, trig)
    text = []
    for a, b in q["contacts"]:
        g = near(P1, a, b)
        text.append(f"{a}–{b} {g * MM:.3f}")
        if g > TOUCH:
            bad.append(f"{a} 沒有頂到 {b}（{'超過 .5' if g * MM > .499 else f'{g * MM:.3f}'} mm）")
    for a, b in q["clear"]:
        g = near(P1, a, b)
        if g < CLEAR:
            bad.append(f"{a} 與 {b} 沒有分開（{g * MM:.3f} mm）")
    for a, b in q["normal"]:
        g = near(P0, a, b)
        if g < CLEAR:
            bad.append(f"平常 {a} 就碰到 {b}（{g * MM:.3f} mm）")
    if not q["contacts"] or not q["clear"] or not q["normal"]:
        bad.append("沒有寫明 contacts、clear、normal")
    n = 0
    for j in M.joints:
        a, b = M.find(j["a"], j["b"]), M.find(j["b"], j["a"])
        if a is None or b is None or not {a.name, b.name} & moved:
            continue
        n += 1
        e = float(np.linalg.norm(carried(a.name, j["p"], trig) - carried(b.name, j["p"], trig))) * MM
        if e > JOINT:
            bad.append(f"銷接點 {j.get('name') or a.name + '–' + b.name} 脫開 {e:.3f} mm")
    # 互穿：只看有動的物件對全部，和同一時刻正常運轉時相比
    W, skip = scan_world(), {n for k in q.get("skip", ()) for n in (resolve(k) if k in M.items or k in M.by_part else ())}
    pairs = {frozenset((x, y)) for a, b in q["contacts"] for x in resolve(a) for y in resolve(b)}
    before = W.scan([("0", s)], focus=moved)
    for a, b in W.scan([("1", s)], focus=moved, over=over):
        if a in skip or b in skip:
            continue
        lo = W.depth(a, b, s, over)[0]
        if W.judge(a, b, lo)[0] != "BAD" or (frozenset((a, b)) in pairs and lo <= .05):
            continue
        if (a, b) in before and W.depth(a, b, s)[0] >= lo - .02:
            continue                                                # 原本就有的，由 V02、V03 處理
        bad.append(f"{a} 與 {b} 互穿 {lo:.2f} mm")
    M.restore()
    return bad, f"{NAMES[name]}：{len(moved)} 件連動、{n} 個銷接點；" + "、".join(text) + " mm"


def m16():
    fail, text = [], []
    for k in NAMES:
        try:
            bad, t = trial(k)
        except Exception as e:
            model().restore()
            bad, t = [f"量測失敗：{type(e).__name__} {e}"], ""
        if bad:
            fail.append(f"{NAMES[k]}（{k}）：" + head(bad, 3))
        text.append(t)
    return res(len(fail) if text else BAD, head(fail, 5) or "｜".join(text))


run = runner({"M16": m16})
