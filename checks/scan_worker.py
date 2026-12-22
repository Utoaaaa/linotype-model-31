"""逐格干涉掃描的分工程序：開啟同一個 .blend，掃指定的格，把結果寫成 JSON。由 checks/bl_collision.py、bl_disassembly.py 啟動。"""
import json
import os
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from checks import scan
from checks.model import Model

args = sys.argv[sys.argv.index("--") + 1:]
opt = dict(zip(args[0::2], args[1::2]))
t = time.time()
M = Model()
done, count, out = [], 0, {}
for part in opt["--frames"].split(","):
    a, b = (int(x) for x in part.split(":"))
    fr = [(f, M.at(f)) for f in range(a, b + 1)]
    n, rec, W = scan.sweep(M, fr, M.at)
    count += n
    done += [f for f, _ in fr]
    for k, q in rec.items():
        r = out.setdefault("|".join(k), {"bad": 0, "frames": [], "ex": []})
        r["frames"] = sorted(set(r["frames"]) | q["frames"])
        if q["bad"] > r["bad"]:
            r["bad"], r["ex"] = q["bad"], []
        if q["bad"] == r["bad"]:
            r["ex"] += q["ex"]
# 每一對違規的零件挑幾個樣本量深度
for k, r in out.items():
    if r["bad"]:
        ex = r["ex"]
        pick = ex[::max(1, len(ex) // 5)][:6]
        dep = [(*W.depth(a, b, M.at(f)), a, b, f) for a, b, f in pick]
        lo, hi, at, a, b, f = max(dep, key=lambda q: q[0])
        r["worst"] = [lo, None if hi == float("inf") else hi, None if at is None else [round(float(x), 2) for x in at], a, b, f]
    r["ex"] = r["ex"][:3]
with open(opt["--out"], "w", encoding="utf-8") as f:
    json.dump({"frames": sorted(set(done)), "samples": count, "objects": len(W.names), "seconds": round(time.time() - t, 1), "pairs": out}, f, ensure_ascii=False)
