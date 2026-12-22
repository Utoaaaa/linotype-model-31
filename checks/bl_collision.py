"""逐格干涉檢查：V01–V03。

掃過完整循環的每一格（含動作件在兩格之間的細分取樣），每一格檢查全部可見物件兩兩之間的重疊。
同一個 .blend 由數個 Blender 程序分工，各掃一段連續的格（checks/scan_worker.py），結果在這裡合併。
"""
import json
import os
import subprocess
import tempfile
import time
from functools import lru_cache

import bpy

from .common import BAD, ROOT, head, model, res, runner
from linotype import collide

JOBS = int(os.environ.get("LINOTYPE_JOBS", max(2, (os.cpu_count() or 4) - 2)))
CHUNK = 12          # 每段連續格數


def spread(frames, extra=()):
    """把格分給 JOBS 個程序，回傳合併結果 {frames, samples, objects, seconds, pairs}。"""
    a, b = frames[0], frames[-1]
    parts = [(x, min(x + CHUNK, b)) for x in range(a, b + 1, CHUNK)]        # 相鄰兩段共用一格，段與段之間才有細分取樣
    jobs = [parts[i::JOBS] for i in range(JOBS)]
    tmp = tempfile.mkdtemp(prefix="scan_")
    run_, t = [], time.time()
    for i, ps in enumerate(j for j in jobs if j):
        out = os.path.join(tmp, f"{i}.json")
        log = open(os.path.join(tmp, f"{i}.log"), "w", encoding="utf-8")
        # 每個程序只給一條執行緒：場景求值的多執行緒會彼此搶核心，反而變慢
        cmd = [bpy.app.binary_path, "-t", "1", "-b", bpy.data.filepath, "--python-exit-code", "1", "--python", os.path.join(ROOT, "checks", "scan_worker.py"),
               "--", "--frames", ",".join(f"{x}:{y}" for x, y in ps), "--out", out, *extra]
        run_.append((subprocess.Popen(cmd, stdout=log, stderr=subprocess.STDOUT), out, log))
    tot = {"frames": set(), "samples": 0, "objects": 0, "pairs": {}, "failed": []}
    for p, out, log in run_:
        rc = p.wait()
        log.close()
        if rc or not os.path.exists(out):
            with open(log.name, encoding="utf-8") as f:
                tot["failed"].append(f.read().strip().splitlines()[-1:])
            continue
        with open(out, encoding="utf-8") as f:
            r = json.load(f)
        tot["frames"] |= set(r["frames"])
        tot["samples"] += r["samples"]
        tot["objects"] = r["objects"]
        for k, q in r["pairs"].items():
            m = tot["pairs"].setdefault(k, {"bad": 0, "frames": set(), "ex": [], "worst": None})
            m["frames"] |= set(q["frames"])
            if q["bad"] > m["bad"]:
                m["bad"], m["ex"], m["worst"] = q["bad"], [], None
            if q["bad"] == m["bad"]:
                m["ex"] += q["ex"]
                if q.get("worst") and (not m["worst"] or q["worst"][0] > m["worst"][0]):
                    m["worst"] = q["worst"]
    tot["seconds"] = time.time() - t
    return tot


def line(k, q):
    lo, hi, at, a, b, f = q["worst"] or (0, 0, None, "?", "?", 0)
    span = f"{lo:g} mm 以上" if hi is None else f"{lo:g}–{hi:g} mm"
    return f"{a}×{b} {span}，第 {min(q['frames'])}–{max(q['frames'])} 格共 {len(q['frames'])} 格，位置 {at}"


@lru_cache(None)
def result():
    M = model()
    fr = [f for f, _ in M.cycle()]
    r = spread(fr)
    out = os.path.join(ROOT, "build", "collision.json")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    with open(out, "w", encoding="utf-8") as f:
        json.dump({**r, "frames": sorted(r["frames"]), "pairs": {k: {**q, "frames": sorted(q["frames"])} for k, q in sorted(r["pairs"].items())}}, f, ensure_ascii=False, indent=1)
    return fr, r


def v01():
    fr, r = result()
    miss = sorted(set(fr) - r["frames"])
    want = len([1 for it in model().items.values() if not it.empty])
    bad = r["failed"] or r["objects"] != want
    return res(BAD if bad else len(miss), (f"分工程序失敗：{r['failed']}。" if r["failed"] else "") + f"{len(fr)} 格全部檢查，加上兩格之間的細分共 {r['samples']} 個姿態；"
               f"每個姿態 {r['objects']}／{want} 個物件；{r['seconds']:.0f} 秒")


def v02():
    fr, r = result()
    bad = {k: q for k, q in r["pairs"].items() if q["bad"] == 1}
    v = BAD if r["failed"] or not r["frames"] else len(bad)
    o = sorted(bad.items(), key=lambda kv: -(kv[1]["worst"] or [0])[0])
    return res(v, head([line(k, q) for k, q in o], 12) or "沒有未宣告的互穿")


def v03():
    """白名單＝模型內宣告的接觸（asm_meta 的 contacts）：必須有理由；深度不可超過宣告值，宣告值不可超過登錄表的上限。"""
    from .registry import TOL
    fr, r = result()
    M = model()
    bad = [f"{a}×{b}：沒有理由" for a, b, why, _ in M.contacts if len(why.strip()) < 4]
    soft = {"橡膠", "皮革", "軟木", "毛氈", "皮帶"}
    for a, b, why, dep in M.contacts:
        mats = " ".join(M.items[n].mats[0] if M.items[n].mats else "" for p in (a, b) for n in M.by_part.get(p, ())[:1])
        lim = TOL["elastic_contact_max_mm"] if any(w in mats for w in ("Rubber", "Leather", "Belt", "Felt", "Cork")) or any(w in why for w in soft) else TOL["declared_contact_max_mm"]
        if dep > lim + 1e-9:
            bad.append(f"{a}×{b}：宣告深度 {dep} mm 超過上限 {lim} mm")
    over = {k: q for k, q in r["pairs"].items() if q["bad"] == 2}
    bad += [line(k, q) for k, q in sorted(over.items(), key=lambda kv: -(kv[1]["worst"] or [0])[0])]
    seen = [k for k, q in r["pairs"].items() if not q["bad"]]
    v = BAD if r["failed"] or not r["frames"] else len(bad)
    return res(v, (head(bad, 12) + "。" if bad else "") + f"白名單 {len(M.contacts)} 對都有理由；循環中實際接觸而重疊超過 {TOL['contact_depth_mm']} mm、但在宣告深度內的有 {len(seen)} 對")


run = runner({"V01": v01, "V02": v02, "V03": v03})
assert abs(collide.EPS * 2 * 25.4 - .02) < 1e-9
