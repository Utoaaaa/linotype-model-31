"""V11：從頭重建兩次，逐件比對網格、正常位置與動作的指紋；再和正在驗收的 .blend 比對一次。

兩次都在全新的程序裡執行 build.py，網格快取各指到一個空的資料夾，所以不會讀到以前算過的結果。
兩次結果不同（有亂數、雜湊順序、時間相依）或和交付檔不同（交付檔不是由目前的程式碼建出來的）都算不一致。
"""
import json
import os
import shutil
import subprocess
import tempfile
import time


def res(value, detail=""):
    return {"value": value, "detail": detail}


def head(items, n=6):
    items = list(items)
    return "；".join(items[:n]) + (f"…等 {len(items)} 項" if len(items) > n else "")


def _run(cmd, root, log, env=None):
    return subprocess.Popen(cmd, cwd=root, stdout=open(log, "w", encoding="utf-8"), stderr=subprocess.STDOUT, env={**os.environ, **(env or {})})


def _tail(log):
    with open(log, encoding="utf-8", errors="replace") as f:
        return " / ".join([ln.strip() for ln in f.read().splitlines() if ln.strip()][-3:])[:300]


def check_v11(ctx):
    root, bl = ctx["root"], ctx["blender"]
    tmp, t = tempfile.mkdtemp(prefix="rebuild_"), time.time()
    try:
        jobs = []
        for k in "ab":
            env = {"LINOTYPE_CACHE": os.path.join(tmp, "cache_" + k), "PYTHONHASHSEED": {"a": "1", "b": "2"}[k]}
            out, log = os.path.join(tmp, k + ".blend"), os.path.join(tmp, k + ".log")
            jobs.append((_run([bl, "-b", "--factory-startup", "--python-exit-code", "1", "--python", "build.py", "--", "--out", out], root, log, env), out, log))
        for p, out, log in jobs:
            if p.wait() or not os.path.exists(out):
                return res(None, "重建失敗：" + _tail(log))
        built = time.time() - t
        digs = []
        for name, path in (("a", jobs[0][1]), ("b", jobs[1][1]), ("now", ctx["blend"])):
            out, log = os.path.join(tmp, name + ".json"), os.path.join(tmp, name + "_digest.log")
            if _run([bl, "-b", path, "--python-exit-code", "1", "--python", os.path.join(root, "tools", "digest.py"), "--", out, "--pose"], root, log).wait():
                return res(None, "指紋程式失敗：" + _tail(log))
            with open(out, encoding="utf-8") as f:
                digs.append(json.load(f)["objects"])
        a, b, now = digs
        d1 = sorted(n for n in set(a) | set(b) if a.get(n) != b.get(n))
        d2 = sorted(n for n in set(a) | set(now) if a.get(n) != now.get(n))
        kinds = lambda x, y, d: "、".join(f"{k} {sum((x.get(n) or [0] * 3)[i] != (y.get(n) or [0] * 3)[i] for n in d)}" for i, k in enumerate(("網格", "位置", "動作")))
        note = f"兩次各 {len(a)} 件，不用快取，{built:.0f} 秒"
        if d1:
            note = f"兩次重建不同 {len(d1)} 件（{kinds(a, b, d1)}）：{head(d1)}。" + note
        if d2:
            note = f"和交付檔不同 {len(d2)} 件（{kinds(a, now, d2)}）：{head(d2)}。" + note
        return res(len(set(d1) | set(d2)), note)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def run(ids, ctx):
    fn = {"V11": check_v11}
    return {i: fn[i](ctx) for i in ids}
