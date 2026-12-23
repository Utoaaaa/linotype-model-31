#!/usr/bin/env python3
"""驗收總控。只用標準函式庫；需要幾何的檢查會呼叫 Blender 背景執行。

用法：
  python verify.py --all                 跑全部
  python verify.py --only M01,V04        只跑指定編號（或編號字首，例如 --only K,V02）
  python verify.py --list                列出所有項目
結果寫到 verification/results.json（最新一次）與 verification/history.jsonl（逐次累加）。
任何一項 FAIL 時 exit code 為 1。檢查程式當掉或沒有回報數值一律算 FAIL。
"""
import argparse
import datetime
import importlib
import json
import os
import subprocess
import sys
import tempfile
import time
import traceback

ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ROOT)

from checks import registry  # noqa: E402

BLENDER = os.environ.get("BLENDER", "blender")
BLEND = os.path.join(ROOT, "linotype.blend")
OUT = os.path.join(ROOT, "verification")


def run_py(module, ids, ctx):
    mod = importlib.import_module("checks.py_" + module)
    return mod.run(ids, ctx)


def run_blender(module, ids, ctx):
    fd, tmp = tempfile.mkstemp(suffix=".json", prefix="linocheck_")
    os.close(fd)
    os.unlink(tmp)
    if not os.path.exists(ctx["blend"]):
        return {i: {"value": None, "detail": f"找不到檔案 {os.path.relpath(ctx['blend'], ROOT)}"} for i in ids}
    cmd = [BLENDER, "-b", ctx["blend"], "--factory-startup", "--python-exit-code", "1",
           "--python", os.path.join(ROOT, "checks", "blender_entry.py"), "--",
           "--module", module, "--ids", ",".join(ids), "--out", tmp]
    t = time.time()
    p = subprocess.run(cmd, cwd=ROOT, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    log = os.path.join(OUT, "logs", f"bl_{module}.log")
    os.makedirs(os.path.dirname(log), exist_ok=True)
    with open(log, "w", encoding="utf-8") as f:
        f.write(p.stdout)
    if p.returncode != 0 or not os.path.exists(tmp):
        tail = " / ".join([ln for ln in p.stdout.strip().splitlines() if ln.strip()][-3:])
        return {i: {"value": None, "detail": f"Blender 檢查失敗 rc={p.returncode}: {tail[:300]}"} for i in ids}
    with open(tmp, encoding="utf-8") as f:
        res = json.load(f)
    os.unlink(tmp)
    for r in res.values():
        r.setdefault("seconds", round(time.time() - t, 1))
    return res


def fmt(v):
    if v is None:
        return "（無回報）"
    if isinstance(v, float):
        if v == 0:
            return "0"
        return f"{v:.3g}" if abs(v) < 0.01 else f"{v:.4g}"
    return str(v)


def compare_last(results):
    """與 history.jsonl 中最近一次完整驗收逐項比對，列出新通過與退步的編號。"""
    path = os.path.join(OUT, "history.jsonl")
    if not os.path.exists(path):
        return
    with open(path, encoding="utf-8") as f:
        full = [r for r in map(json.loads, filter(str.strip, f)) if "--all" in r["args"]]
    if not full:
        return
    last = full[-1]
    was = set(last["failed_ids"])
    now = {i for i, r in results.items() if not r["pass"]}
    gained, lost = sorted((was & set(results)) - now), sorted(now - was)
    print(f"與上一次（{last['time']}、{last['commit'] or '未提交'}、{last['passed']}／{last['total']}）相比："
          f"新通過 {len(gained)} 項 {'、'.join(gained)}；退步 {len(lost)} 項 {'、'.join(lost)}")


def git_head():
    try:
        return subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT, text=True,
                              stdout=subprocess.PIPE, stderr=subprocess.DEVNULL).stdout.strip()
    except OSError:
        return ""


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--only", default="")
    ap.add_argument("--list", action="store_true")
    ap.add_argument("--blend", default=BLEND)
    ap.add_argument("--no-record", action="store_true", help="不寫入 results.json（破壞測試內部使用）")
    ap.add_argument("--json", default="", help="另外把結果寫到這個路徑")
    a = ap.parse_args(argv)

    checks = registry.as_dicts()
    if a.list:
        for c in checks:
            print(f"{c['id']}  §{c['clause']:<5} {c['title']}  {c['op']} {c['limit']} {c['unit']}  [{c['runner']}]")
        print(f"共 {len(checks)} 項")
        return 0
    if a.only:
        keys = [k.strip() for k in a.only.split(",") if k.strip()]
        checks = [c for c in checks if any(c["id"] == k or c["id"].startswith(k) for k in keys)]
    elif not a.all:
        ap.error("請指定 --all 或 --only")

    ctx = {"root": ROOT, "blend": os.path.abspath(a.blend), "out": OUT, "blender": BLENDER}
    os.makedirs(OUT, exist_ok=True)

    groups = {}
    for c in checks:
        groups.setdefault(c["runner"], []).append(c["id"])

    results = ctx["results"] = {}           # 破壞測試要看同一次驗收裡「沒有破壞時」的結果
    for runner, ids in groups.items():
        kind, module = runner.split(":")
        t = time.time()
        try:
            res = run_py(module, ids, ctx) if kind == "py" else run_blender(module, ids, ctx)
        except Exception as e:  # 檢查程式本身出錯也算 FAIL
            tb = traceback.format_exc().strip().splitlines()[-1]
            res = {i: {"value": None, "detail": f"檢查程式錯誤：{tb or e}"} for i in ids}
        for i in ids:
            results[i] = res.get(i) or {"value": None, "detail": "沒有回報"}
            results[i].setdefault("seconds", round(time.time() - t, 1))

    print(f"{'編號':<5}{'條文':<7}{'結果':<6}{'實測':>12}  {'門檻':<12} 項目")
    n_pass = 0
    for c in checks:
        r = results[c["id"]]
        ok = registry.passes(c["op"], r.get("value"), c["limit"])
        r["pass"] = ok
        n_pass += ok
        lim = f"{c['op']} {fmt(c['limit'])} {c['unit']}"
        print(f"{c['id']:<6}§{c['clause']:<7}{'PASS' if ok else 'FAIL':<6}{fmt(r.get('value')):>12}  {lim:<14} {c['title']}")
        if r.get("detail"):
            print(f"{'':<14}↳ {r['detail']}")
    n = len(checks)
    print(f"\n通過 {n_pass}／{n}　失敗 {n - n_pass}")
    compare_last(results)

    stamp = datetime.datetime.now().isoformat(timespec="seconds")
    record = {"time": stamp, "commit": git_head(), "args": sys.argv[1:], "passed": n_pass, "total": n,
              "failed_ids": [c["id"] for c in checks if not results[c["id"]]["pass"]], "results": results}
    if a.json:
        with open(a.json, "w", encoding="utf-8") as f:
            json.dump(record, f, ensure_ascii=False, indent=1)
    if not a.no_record:
        name = "results.json" if a.all else "results_partial.json"
        with open(os.path.join(OUT, name), "w", encoding="utf-8") as f:
            json.dump(record, f, ensure_ascii=False, indent=1)
        with open(os.path.join(OUT, "history.jsonl"), "a", encoding="utf-8") as f:
            slim = {k: record[k] for k in ("time", "commit", "args", "passed", "total", "failed_ids")}
            f.write(json.dumps(slim, ensure_ascii=False) + "\n")
    return 0 if n_pass == n else 1


if __name__ == "__main__":
    sys.exit(main())
