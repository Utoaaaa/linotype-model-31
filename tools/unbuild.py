"""拆解規劃的單元測試與診斷：對已建好的 .blend，把一個機構拆到每件分開，列出順序、方向與卡死的零件。

用法：
  timeout 1800 blender -b build/<tag>/work.blend --python-exit-code 1 --python tools/unbuild.py -- --own 06 [--out plan.json] [--only 名稱開頭,…] [--strict 0] [--base 物件名,…]

離開碼：0 全部拆得開、3 有零件卡死、1 程式出錯。--base 指定留在原地的底座（預設是最大的一件；整機裡實際固定在機架上的那件才對，例如 02 用 MG_ElevatingBracket）。

和驗收 D02 同一套容許值：沒有宣告過接觸（A.touch）的一對只容許 .02 mm 的重疊，抽出時擦到就算擋住。
--strict 0 改回寬鬆的舊規則（每件內縮 .055 mm），只用來診斷是不是「擦到」而不是「擋住」。
卡死的零件＝在真機上也裝不進去（或少了可以分開的接縫），要改設計；不是改這支程式。
"""
import json
import os
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from checks.model import Model
from linotype import explode as X


def main():
    args = sys.argv[sys.argv.index("--") + 1:]
    opt = dict(zip(args[0::2], args[1::2]))
    t = time.time()
    M = Model()
    own = {q.zfill(2) for q in opt.get("--own", "").split(",") if q}
    only = tuple(q for q in opt.get("--only", "").split(",") if q)
    names = [n for n, it in M.items.items() if not it.empty and it.part and it.group[:2] in own
             and it.part not in ("MG_Matrix",) and (not only or it.part.startswith(only)) and not M.hidden(n, {})
             and not it.props.get("schematic")]                 # 示意的熔鉛：拆解時隱藏（真機先舀乾），見 linotype/whole.py apply()
    print(f"[unbuild] {len(names)} 件，載入 {time.time() - t:.0f} 秒", flush=True)
    g = X.Geo(M, names, strict=opt.get("--strict", "1") != "0")
    P = X.Planner(g, lambda s: print("[unbuild]", s, flush=True))
    base = {q for q in opt.get("--base", "").split(",") if q}
    if base - set(names):
        sys.exit(f"[unbuild] 底座不在這個機構裡：{'、'.join(sorted(base - set(names)))}")
    ops, base = P.peel(names, base or None)
    print(f"[unbuild] 剝除完成 {time.time() - t:.0f} 秒；留在原地：{'、'.join(base)}", flush=True)
    at = P.park(ops, base)
    for dep, o in X.flat(ops):
        a = "→".join("({:+.2f},{:+.2f},{:+.2f})×{:.2f}".format(*X.unit(d), o.L if L is None else L) for d, L in o.path)
        parts = {}
        for n in o.names:
            parts[M.items[n].part] = parts.get(M.items[n].part, 0) + 1
        s = "、".join(f"{k}×{v}" if v > 1 else k for k, v in parts.items())
        print(f"{'    ' * dep}第 {o.wave + 1:2d} 輪 {a}  {o.why}{s[:150]}")
    left = [n for S, _, _ in P.stuck for n in S]
    print(f"[unbuild] {len(names)} 件：{len(at)} 件有停放位置，卡死 {len(left)} 件；{time.time() - t:.0f} 秒")
    for S, rest, b in P.stuck:
        print(f"  卡死 {len(S)} 件，底座 {'、'.join(sorted(b))}：" + "、".join(S[:40]))
        for n in S[:20]:
            why = []
            for d in P.dirs([n])[:8]:
                lo, hi = g.box(d)
                hit = sorted((w[0], m, w[1]) for m in g.blockers({n}, d, rest, first=False) for w in [g.where(n, m, d)] if w)
                why.append("({:+.1f},{:+.1f},{:+.1f}) 自身長 {:.2f}，".format(*d, float(hi[g.no[n], 2] - lo[g.no[n], 2]))
                           + "、".join("走 {:.2f} 碰到 {}@({:.2f},{:.2f},{:.2f})".format(s, m, *p) for s, m, p in hit[:3]))
            print(f"    {n}：" + "；".join(why))
    if "--out" in opt:
        with open(opt["--out"], "w", encoding="utf-8") as f:
            json.dump({n: [round(float(c), 4) for c in o] for n, o in at.items()}, f, ensure_ascii=False, indent=0)
    return 3 if left else 0


r = main()
sys.stdout.flush()
os._exit(r)                                                     # 有卡死就回 3；Blender 對腳本裡的 sys.exit 不一定照給離開碼
