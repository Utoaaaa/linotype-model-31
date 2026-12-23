"""拆解掃描的分工程序：開啟同一個 .blend，掃第 i/n 份步驟，把結果寫成 JSON。由 checks/bl_disassembly.py 啟動。"""
import json
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from checks import teardown
from checks.model import Model

args = sys.argv[sys.argv.index("--") + 1:]
opt = dict(zip(args[0::2], args[1::2]))
i, n = (int(x) for x in opt["--part"].split("/"))
T = teardown.Teardown(Model())
hit, count = T.scan(i, n)
with open(opt["--out"], "w", encoding="utf-8") as f:
    json.dump({"samples": count, "events": len(T.events), "bad": T.bad, "pairs": {"|".join(k): v[:4] + v[-1:] for k, v in hit.items()}}, f, ensure_ascii=False)
