"""單一機構的自我檢查（干涉另外用 tools/collide.py）。

blender -b --factory-startup --python-exit-code 1 --python tools/selfcheck.py -- --own 06 [--only 11,10,06,LN] [--fast]

--own   自己負責的機構編號（逗號分隔）；只看這些機構的物件
--only  要建立的模組（省略＝全部已存在的模組）
--fast  略過懸空檢查與凸輪網格量測
每一行是 PASS／FAIL／WAIT（對方機構還沒做，先不判定）。有 FAIL 時結束碼 3。
"""
import os
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

import numpy as np  # noqa: E402


def main():
    import build
    from linotype import demo, geom as g, measure as M, scene
    o = build.options(sys.argv)
    own = build.lists(o, "own")
    if not own:
        raise SystemExit("要指定 --own")
    scene.reset()
    A = build.assemble(build.lists(o, "only"), own=own)
    mine = {n for n, i in A.items.items() if i.group[:2] in own and not i.empty and i.part}
    s = demo.schedule()
    fails = []

    def line(ok, title, info=""):
        tag = "WAIT" if ok is None else "PASS" if ok else "FAIL"
        if ok is False:
            fails.append(title)
        print(f"{tag}  {title}  {info}")

    def many(title, bad, show=str, lim=14):
        line(not bad, title, f"{len(bad)} 項" + ("" if not bad else "：" + "；".join(show(b) for b in bad[:lim])))

    print(f"\n==== 自我檢查 {','.join(own)}：{len(mine)} 個物件 ====")
    many("零件與 parts.csv 一致（名稱、清單數量、已建立數量）", M.bom(A, own), lambda b: f"{b[0]} {b[1]}→{b[2]}")
    many("網格封閉且法向朝外", [n for n in mine if g.edge_defects(A.items[n].final) or g.signed_volume(A.items[n].final) <= 0])
    many("父零件都存在", [f"{n}→{p}" for n, p in A.orphans if n in mine and A.bom[p.rsplit('_', 1)[0] if p not in A.bom else p]["編號"][:2] in own])
    wait = sorted({p for n, p in A.orphans if n in mine})
    if wait:
        print("      （別的機構的父零件還沒建立：" + "、".join(wait[:12]) + "）")

    states = M.states_of(cam=np.arange(0, 360.1, 3), kbd=np.arange(0, s["kbd_end"], .04), dist=np.arange(0, s["dist_end"], .06),
                         drive=np.arange(0, 1, .05))
    rows = [r for r in M.joints(A, states) if r[1] in mine or r[2] in mine]
    many(f"銷接與連桿長度誤差 ≤ .01 mm（{len(rows)} 處）", [r for r in rows if r[3] is not None and r[3] > .01],
         lambda r: f"{r[0]}[{r[1]}×{r[2]}] {r[3]:.3f} mm @{r[4]}")
    w = [r[0] for r in rows if r[3] is None]
    if w:
        line(None, "銷接：對方機構還沒做", "、".join(w[:10]))
    sp = [r for r in M.springs(A, states) if r["name"] in mine]
    many(f"彈簧兩端跟著接點（{len(sp)} 支）", [r for r in sp if r["end"] is not None and r["end"] > .01], lambda r: f"{r['name']} {r['end']:.3f} mm")
    many("彈簧沒有壓到併圈（最短時圈距 ≥ 線徑）", [r for r in sp if r["pitch"] is not None and r["pitch"] < 1.0],
         lambda r: f"{r['name']} {r['pitch']:.2f}")
    many("會動的彈簧有伸縮（> .05 mm）", [r for r in sp if r["moving"] and r["end"] is not None and r["hi"] - r["lo"] < .05], lambda r: r["name"])
    for r in sp:
        if r["end"] is not None:
            print(f"      {r['name']} 長 {r['lo']:.1f}–{r['hi']:.1f} mm，最短圈距／線徑 {r['pitch'] or 0:.2f}")
    gs = [r for r in M.gears(A) if r[0] in mine or r[1] in mine]
    many(f"齒輪轉速比（{len(gs)} 對，相對誤差 ≤ 1e-6）", [r for r in gs if r[4] is not None and r[4] > 1e-6],
         lambda r: f"{r[0]}×{r[1]} 要 {r[2]:.6f} 實測 {r[3]}")
    for r in gs:
        print(f"      {r[0]}×{r[1]}", "對方還沒做" if r[2] is None else f"比 {r[2]:+.5f} 實測 {r[3]}")
    tn = [r for r in M.turns(A) if r[0] in mine]
    many(f"轉動件都宣告了軸線 turn()（{len(tn)} 件）", [r for r in tn if r[1] is None], lambda r: r[0])
    many("轉動件原點在真實軸線上 ≤ .01 mm、轉向軸平行", [r for r in tn if r[1] is not None and (r[1] > .01 or r[2] > .01)],
         lambda r: f"{r[0]} 偏 {r[1]:.3f} mm、夾角 {r[2]:.2f}°")
    if not o.get("fast"):
        cs = [c for c in A.cams if (A.find(c["cam"]) and A.find(c["cam"]).name in mine) or (A.find(c["roller"]) and A.find(c["roller"]).name in mine)]
        ks = {c["k"] for c in cs}
        for k, gap, ga, pen, pa in M.cams(A):
            if k in ks:
                if gap is None:
                    line(None, f"凸輪 {k}", "對方還沒做")
                else:
                    line(gap <= .05 and pen <= .05, f"凸輪 {k} 網格與滾子", f"接觸區間間隙 {gap:.3f} mm @{ga:g}°；最深穿入 {pen:.3f} mm @{pa:g}°")
        fl = M.connected(A, names=mine)
        if A.failed or wait:
            line(None if fl else True, "與底座有接觸路徑（間隙 ≤ .3 mm）", f"{len(fl)} 件沒接上（部分機構還沒做，僅供參考）：" + "；".join(fl[:30]))
        else:
            many("與底座有接觸路徑（間隙 ≤ .3 mm）", fl, lim=40)
    print("      小零件統計", M.tally(A, own))
    if A.failed:
        print("      沒有納入（建立失敗）：", *A.failed)
    print(f"==== {'全部通過' if not fails else f'{len(fails)} 項 FAIL'} ====")
    sys.stdout.flush()
    if fails:
        os._exit(3)


t0 = time.time()
main()
print(f"[selfcheck] {time.time() - t0:.1f} s")
