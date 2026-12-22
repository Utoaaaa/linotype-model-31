"""照片比對的紀錄檢查：V08 輪數與差異數、V09 沒有處理的重大差異、V10 圖檔是否存在且對得上目前的幾何。

紀錄檔 verification/compare/s<階段>_r<輪>_<機構>.json，格式見 tools/compare.py 開頭。
- 階段 2–8 各要 3 輪、每輪合計至少 10 個差異；機構 01–11 與整機（00）也各要 3 輪、每輪至少 10 個差異。
  同一機構重複寫過的差異只算一次；沒有寫明內容、已修正卻沒寫怎麼修的不算。
- 重大差異只有「已修正並寫明作法」才算處理；寫 accepted 或 open 都算沒處理，不管在哪一輪。
- 每個機構的最後一輪，模型圖必須用目前的幾何算出（指紋相同），而且看過之後用 tools/compare.py --viewed 簽過。
"""
import collections
import glob
import json
import os
import subprocess
import tempfile

STAGES = range(2, 9)
MECHS = ["00"] + [f"{i:02d}" for i in range(1, 12)]
ROUNDS, DIFFS, SIZE = 3, 10, 20_000


def res(value, detail=""):
    return {"value": value, "detail": detail}


def head(items, n=6):
    items = list(items)
    return "；".join(items[:n]) + (f"…等 {len(items)} 項" if len(items) > n else "")


def records(ctx):
    out = []
    for path in sorted(glob.glob(os.path.join(ctx["root"], "verification", "compare", "*.json"))):
        with open(path, encoding="utf-8") as f:
            r = json.load(f)
        r["file"] = os.path.splitext(os.path.basename(path))[0]
        if r["file"] != f"s{r['stage']}_r{r['round']}_{r['mechanism']}":
            raise ValueError(f"{r['file']}：檔名與內容的階段、輪次、機構不一致")
        out.append(r)
    return sorted(out, key=lambda r: (r["mechanism"], r["stage"], r["round"]))


def good(d):
    """寫得完整的差異：有內容；已修正或接受的要寫明作法或理由。"""
    return (d.get("severity") in ("major", "minor") and d.get("status") in ("fixed", "open", "accepted")
            and len(d.get("text", "").strip()) >= 8 and (d["status"] == "open" or len(d.get("resolution", "").strip()) >= 4))


def counts(recs):
    """每份紀錄有效的差異數；同一機構重複的文字只算第一次。"""
    seen, n = collections.defaultdict(set), {}
    for r in recs:
        k = 0
        for d in r["diffs"]:
            t = "".join(d.get("text", "").split())
            if good(d) and t not in seen[r["mechanism"]] and r["pairs"]:
                seen[r["mechanism"]].add(t)
                k += 1
        n[r["file"]] = k
    return n


def check_v08(ctx, recs, now):
    n = counts(recs)
    bad = []
    by = collections.defaultdict(lambda: collections.defaultdict(int))
    for r in recs:
        by[r["stage"]][r["round"]] += n[r["file"]]
    for s in STAGES:
        k = sum(v >= DIFFS for v in by[s].values())
        if k < ROUNDS:
            bad += [f"階段 {s} 只有 {k} 輪"] * (ROUNDS - k)
    for m in MECHS:
        k = sum(n[r["file"]] >= DIFFS for r in recs if r["mechanism"] == m)
        if k < ROUNDS:
            bad += [f"機構 {m} 只有 {k} 輪"] * (ROUNDS - k)
    return res(len(bad), head(dict.fromkeys(bad), 20) or f"{len(recs)} 份紀錄、{sum(n.values())} 個差異")


def check_v09(ctx, recs, now):
    if not recs:
        return res(None, "沒有任何比對紀錄")
    bad = [f"{r['file']}:{d['id']}" for r in recs for d in r["diffs"] if d.get("severity") != "minor" and not (d.get("status") == "fixed" and good(d))]
    has = {r["mechanism"] for r in recs}
    bad += [f"機構 {m} 沒有比對過" for m in MECHS if m not in has]
    small = sum(d.get("severity") == "minor" and d.get("status") == "open" for r in recs for d in r["diffs"])
    return res(len(bad), head(bad, 12) or f"另有 {small} 個未處理的次要差異，列在 known_issues.md")


def check_v10(ctx, recs, now):
    cur, bad = now(), []
    last = {r["mechanism"]: r for r in recs}
    for r in recs:
        old = r is last[r["mechanism"]] and not (r.get("digest") == want(r, cur) and (r.get("viewed") or {}).get("digest") == r.get("digest"))
        for i, p in enumerate(r["pairs"]):
            f = os.path.join(ctx["root"], p.get("render") or "—")
            if not os.path.exists(f) or os.path.getsize(f) < SIZE:
                bad.append(f"{r['file']} 第 {i + 1} 張缺")
            elif old:
                bad.append(f"{r['file']} 第 {i + 1} 張" + ("還沒看過就沒簽" if r.get("digest") == want(r, cur) else "的幾何已經改過"))
    bad += [f"機構 {m} 沒有比對圖" for m in MECHS if m not in last]
    return res(len(bad), head(bad, 10))


def want(r, cur):
    return cur if r["mechanism"] == "00" else {r["mechanism"]: cur.get(r["mechanism"], "")}


def digest(ctx):
    """目前 .blend 每個機構的幾何指紋。"""
    fd, tmp = tempfile.mkstemp(suffix=".json", prefix="linodigest_")
    os.close(fd)
    p = subprocess.run([ctx["blender"], "-b", ctx["blend"], "--python-exit-code", "1", "--python", os.path.join(ctx["root"], "tools", "digest.py"), "--", tmp],
                       cwd=ctx["root"], capture_output=True, text=True)
    if p.returncode:
        raise RuntimeError("指紋程式失敗：" + (p.stdout + p.stderr).strip().splitlines()[-1][:200])
    with open(tmp, encoding="utf-8") as f:
        d = json.load(f)["mechanism"]
    os.unlink(tmp)
    return d


def run(ids, ctx):
    recs, cache = records(ctx), []

    def now():
        if not cache:
            cache.append(digest(ctx))
        return cache[0]
    fn = {"V08": check_v08, "V09": check_v09, "V10": check_v10}
    return {i: fn[i](ctx, recs, now) for i in ids}
