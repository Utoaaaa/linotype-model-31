"""在 Blender 內執行某個檢查模組，把 {編號: {"value":…, "detail":…}} 寫成 JSON。"""
import importlib
import json
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

args = sys.argv[sys.argv.index("--") + 1:]
opt = dict(zip(args[0::2], args[1::2]))
ids = opt["--ids"].split(",")
mod = importlib.import_module("checks.bl_" + opt["--module"])
res = mod.run(ids)
with open(opt["--out"], "w", encoding="utf-8") as f:
    json.dump(res, f, ensure_ascii=False)
