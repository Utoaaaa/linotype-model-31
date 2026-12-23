"""單一機構的自我檢查（干涉另外用 tools/collide.py）。

blender -b --factory-startup --python-exit-code 1 --python tools/selfcheck.py -- --own 06 [--only 11,10,06,LN] [--fast]

--own   自己負責的機構編號（逗號分隔）；只看這些機構的物件
--only  要建立的模組（省略＝全部已存在的模組）
--fast  略過懸空檢查與凸輪網格量測
每一行是 PASS／FAIL／WAIT（對方機構還沒做，先不判定）／TODO（清單上還沒建立的零件：如實列出，不計 FAIL，
但最後驗收一定要補齊）。有 FAIL 時結束碼 3。判定本身由 tools/test_selfcheck.py 用做壞的機構驗證。
"""
import os
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

import numpy as np  # noqa: E402

LIMIT_ONE, LIMIT_MANY = 25000, 300      # 單件頂點上限；≥ 90 件的零件每件上限（算圖與檢視效能的預算，不是驗收門檻）
LIMIT_PART = {"MG_Matrix": 1200,        # 字模身 ≤ 300，其餘是兩個字面凹字與側面印字；1,820 件共用 91 個網格，相異頂點共約 5.4 萬
              "FR_Base": 60000}         # 全機最大的鑄件（1.3 公尺）：點數不夠時大圓角的反光會起波浪，鑄造外形給 52,000，其餘留給各組的加工面


def report(A, own, fast=False, say=print):
    """檢查 own 這幾個機構，逐行輸出；回傳 FAIL 的項目名稱。"""
    from linotype import demo, geom as g, measure as M
    mine = {n for n, i in A.items.items() if i.group[:2] in own and not i.empty and i.part}
    s = demo.schedule()
    fails = []

    def line(ok, title, info=""):
        if ok is False:
            fails.append(title)
        say(f"{'WAIT' if ok is None else 'PASS' if ok else 'FAIL'}  {title}  {info}")

    def many(title, bad, show=str, lim=14, info=""):
        line(not bad, title, (f"{info}；" if info else "") + f"{len(bad)} 項" +
             ("" if not bad else "：" + "；".join(show(b) for b in bad[:lim])))

    say(f"\n==== 自我檢查 {','.join(own)}：{len(mine)} 個物件 ====")
    rows = M.bom(A, own)
    many("沒有超出 parts.csv 數量的零件", [b for b in rows if b[2] > b[1]], lambda b: f"{b[0]} {b[1]}→{b[2]}")
    less = [b for b in rows if b[2] < b[1]]
    say(f"{'TODO' if less else 'PASS'}  清單上的零件都已建立  還缺 {len(less)} 種" +
        ("：" + "；".join(f"{b[0]} {b[2]}/{b[1]}" for b in less[:60]) if less else ""))
    many("網格封閉且法向朝外", [n for n in mine if g.edge_defects(A.items[n].final) or g.signed_volume(A.items[n].final) <= 0])
    many("父零件都存在", [f"{n}→{p}" for n, p in A.orphans
                          if n in mine and A.bom[p.rsplit('_', 1)[0] if p not in A.bom else p]["編號"][:2] in own])
    wait = sorted({p for n, p in A.orphans if n in mine})
    if wait:
        say("      （父零件還沒建立：" + "、".join(wait[:12]) + "）")

    states = M.states_of(cam=np.arange(0, 360.1, 3), kbd=np.arange(0, s["kbd_end"], .04), dist=np.arange(0, s["dist_end"], .06),
                         drive=np.arange(0, 1, .05))
    rows = [r for r in M.joints(A, states) if r[1] in mine or r[2] in mine]
    many("銷接與連桿長度誤差 ≤ .01 mm", [r for r in rows if r[3] is not None and r[3] > .01],
         lambda r: f"{r[0]}[{r[1]}×{r[2]}] {r[3]:.3f} mm @{r[4]}", info=f"{len(rows)} 處")
    w = [r[0] for r in rows if r[3] is None]
    if w:
        line(None, "銷接：對方機構還沒做", "、".join(w[:10]))
    sp = [r for r in M.springs(A, states) if r["name"] in mine]
    many("彈簧兩端跟著接點 ≤ .01 mm", [r for r in sp if r["end"] is not None and r["end"] > .01],
         lambda r: f"{r['name']} {r['end']:.3f} mm", info=f"{len(sp)} 支")
    many("彈簧沒有壓到併圈（最短時圈距 ≥ 線徑）", [r for r in sp if r["pitch"] is not None and r["pitch"] < 1.0],
         lambda r: f"{r['name']} {r['pitch']:.2f}")
    many("會動的彈簧有伸縮（> .05 mm）", [r for r in sp if r["moving"] and r["end"] is not None and r["hi"] - r["lo"] < .05],
         lambda r: r["name"])
    for r in sp:
        if r["end"] is not None:
            say(f"      {r['name']} 長 {r['lo']:.1f}–{r['hi']:.1f} mm，最短圈距／線徑 {r['pitch'] or 0:.2f}")
    gs = [r for r in M.gears(A) if r[0] in mine or r[1] in mine]
    many("齒輪轉速比（相對誤差 ≤ 1e-6）", [r for r in gs if r[2] is not None and (r[4] is None or r[4] > 1e-6)],
         lambda r: f"{r[0]}×{r[1]} 要 {r[2]:.6f} 實測 {r[3] if r[3] is not None else '不會轉'}", info=f"{len(gs)} 對")
    for r in gs:
        say(f"      {r[0]}×{r[1]} " + ("對方還沒做" if r[2] is None else f"比 {r[2]:+.5f} 實測 {r[3]}"))
    many("由網格數到的齒數＝宣告齒數", [t for t in M.teeth(A) if t[0] in mine and t[1] != t[2]], lambda t: f"{t[0]} 宣告 {t[1]} 數到 {t[2]}")
    tn = [r for r in M.turns(A) if r[0] in mine]
    many("轉動件都宣告了軸線 turn()", [r for r in tn if r[1] is None], lambda r: r[0],
         info=f"{len(tn)} 件，另有自由件 {sum(f['item'] in mine for f in A.frees)} 件沒有固定轉軸")
    many("轉動件原點在真實軸線上 ≤ .01 mm、轉向軸平行", [r for r in tn if r[1] is not None and (r[1] > .01 or r[2] > .01)],
         lambda r: f"{r[0]} 偏 {r[1]:.3f} mm、夾角 {r[2]:.2f}°")
    if not fast:
        def own_cam(c):
            return any(q is not None and q.name in mine for q in (A.find(c["cam"]), A.find(c["roller"])))
        for c, (k, gap, ga, pen, pa) in zip(list(A.cams), M.cams(A)):
            if own_cam(c):
                if gap is None:
                    line(None, f"凸輪 {k} 網格與滾子", "對方還沒做")
                else:
                    line(gap <= .05 and pen <= .05, f"凸輪 {k} 網格與滾子",
                         f"接觸區間間隙 {gap:.3f} mm @{ga:g}°；最深穿入 {pen:.3f} mm @{pa:g}°")
        fl = M.connected(A, names=mine)
        if getattr(A, "failed", None) or wait:
            line(None if fl else True, "與底座有接觸路徑（間隙 ≤ .3 mm）",
                 f"{len(fl)} 件沒接上（部分機構還沒做，僅供參考）：" + "；".join(fl[:30]) if fl else "0 項")
        else:
            many("與底座有接觸路徑（間隙 ≤ .3 mm）", fl, lim=40)
    def limit(p):
        return LIMIT_PART.get(p, LIMIT_MANY if A.count[p] >= 90 else LIMIT_ONE)
    many("頂點數在上限內", [(n, len(A.items[n].final.v)) for n in mine if len(A.items[n].final.v) > limit(A.items[n].part)],
         lambda b: f"{b[0]} {b[1]}", lim=8)
    say(f"      小零件統計 {M.tally(A, own)}；沒有拆出方向 A.out 的 {sum('out' not in A.items[n].props for n in mine)} 件")
    if getattr(A, "failed", None):
        say("      沒有納入（建立失敗）：" + "、".join(A.failed))
    say(f"==== {'沒有 FAIL' if not fails else f'{len(fails)} 項 FAIL'}{f'，還缺 {len(less)} 種零件' if less else ''} ====")
    return fails


def main():
    import build
    from linotype import scene
    o = build.options(sys.argv)
    own = build.lists(o, "own")
    if not own:
        raise SystemExit("要指定 --own")
    t0 = time.time()
    scene.reset()
    A = build.assemble(build.lists(o, "only"), own=own)
    fails = report(A, own, fast=bool(o.get("fast")))
    print(f"[selfcheck] {time.time() - t0:.1f} s")
    sys.stdout.flush()
    if fails:
        os._exit(3)


if __name__ == "__main__":
    main()
