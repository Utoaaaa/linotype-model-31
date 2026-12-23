"""交付檔：O01 檔案齊全、O02–O04 影片長度與解析度、O05 4K 靜態圖。

影片與靜態圖由 tools/film.py 算出，同時把當時 .blend 的指紋寫進 renders/manifest.json。
指紋和目前的 .blend 不同（模型、動作、材質或燈光改過之後沒有重算）的，一律當作沒有這個檔案。
"""
import glob
import json
import os
import struct
import subprocess
import tempfile

FILES = {"linotype.blend": 5_000_000, "sources.md": 4000, "parts.csv": 100_000, "timing.csv": 4000, "known_issues.md": 4000, "acceptance_report.md": 4000,
         "build.py": 1000, "verify.py": 1000}
VIDEOS = {"O02": "renders/full_cycle.mp4", "O03": "renders/section_slow.mp4", "O04": "renders/disassembly.mp4"}
STILLS = ["00_Whole", "01_Keyboard", "02_Magazine", "03_Assembling", "04_Delivery", "05_Justification", "06_Casting", "07_EjectionTrim", "08_Recovery",
          "09_Distributor", "10_Drive", "11_FrameCovers"]
W4K, H4K = 3840, 2160


def res(value, detail=""):
    return {"value": value, "detail": detail}


def head(items, n=8):
    items = list(items)
    return "；".join(items[:n]) + (f"…等 {len(items)} 項" if len(items) > n else "")


def digest(ctx):
    """目前 .blend 的 {"mechanism", "motion", "look"} 指紋。"""
    if "_look" not in ctx:
        fd, tmp = tempfile.mkstemp(suffix=".json", prefix="linodigest_")
        os.close(fd)
        p = subprocess.run([ctx["blender"], "-b", ctx["blend"], "--python-exit-code", "1", "--python", os.path.join(ctx["root"], "tools", "digest.py"), "--", tmp, "--pose"],
                           cwd=ctx["root"], capture_output=True, text=True)
        if p.returncode:
            raise RuntimeError("指紋程式失敗：" + (p.stdout + p.stderr).strip().splitlines()[-1][:200])
        with open(tmp, encoding="utf-8") as f:
            d = json.load(f)
        os.unlink(tmp)
        ctx["_look"] = {k: d[k] for k in ("mechanism", "motion", "look")}
    return ctx["_look"]


def manifest(ctx):
    p = os.path.join(ctx["root"], "renders", "manifest.json")
    if not os.path.exists(p):
        return {}
    with open(p, encoding="utf-8") as f:
        return json.load(f)


def stale(ctx, rel):
    """成品圖或影片是不是由目前的 .blend 算出來的；是就回傳空字串，不是就回傳原因。"""
    r = manifest(ctx).get(rel)
    if not r:
        return "renders/manifest.json 沒有紀錄"
    now = digest(ctx)
    old = [k for k in now if r.get("digest", {}).get(k) != now[k]]
    return f"算圖之後{'、'.join({'mechanism': '模型', 'motion': '動作', 'look': '材質或燈光'}[k] for k in old)}改過" if old else ""


def png_size(path):
    with open(path, "rb") as f:
        b = f.read(24)
    return struct.unpack(">II", b[16:24]) if b[:8] == b"\x89PNG\r\n\x1a\n" else (0, 0)


def still(ctx, name):
    rel = f"renders/stills/{name}.png"
    path = os.path.join(ctx["root"], rel)
    if not os.path.exists(path):
        return f"{rel} 沒有檔案"
    w, h = png_size(path)
    if w < W4K or h < H4K:
        return f"{rel} 只有 {w}×{h}"
    why = stale(ctx, rel)
    return f"{rel} {why}" if why else ""


def check_o01(ctx):
    root, bad, seen = ctx["root"], [], []
    for rel, least in FILES.items():
        p = os.path.join(root, rel)
        n = os.path.getsize(p) if os.path.exists(p) else 0
        (seen if n >= least else bad).append(f"{rel}（{n / 1e6:.2f} MB）" if n else rel)
    for rel in [*VIDEOS.values(), *(f"renders/stills/{s}.png" for s in STILLS)]:
        p = os.path.join(root, rel)
        n = os.path.getsize(p) if os.path.exists(p) else 0
        (seen if n > 200_000 else bad).append(rel)
    src = [os.path.relpath(p, root) for d in ("linotype", "checks", "tools") for p in glob.glob(os.path.join(root, d, "*.py"))] + ["build.py", "verify.py"]
    git = subprocess.run(["git", "ls-files", "--", *src], cwd=root, capture_output=True, text=True)
    lost = sorted(set(src) - set(git.stdout.split())) if git.returncode == 0 else []
    bad += [f"{p} 沒有納入版本控制" for p in lost]
    return res(len(bad), head(bad, 20) or f"{len(seen)} 個檔案齊全；Python 原始碼 {len(src)} 個檔")


def film(ctx, rel):
    p = os.path.join(ctx["root"], rel)
    if not os.path.exists(p):
        return res(0, f"{rel} 沒有檔案")
    q = subprocess.run(["ffprobe", "-v", "error", "-select_streams", "v:0", "-count_packets", "-show_entries", "stream=width,height,avg_frame_rate,nb_read_packets,codec_name",
                        "-of", "json", p], capture_output=True, text=True)
    s = (json.loads(q.stdout or "{}").get("streams") or [None])[0]
    if q.returncode or not s:
        return res(0, f"{rel} 讀不出影像：{q.stderr.strip()[:200]}")
    a, b = (int(x) for x in s["avg_frame_rate"].split("/"))
    n = int(s["nb_read_packets"])
    sec = n * b / a if a else 0             # 由實際的影格數算，不採信檔頭寫的長度
    note = f"{rel}：{s['width']}×{s['height']}、{n} 格、{a / b if b else 0:g} fps、{s['codec_name']}、{sec:.2f} 秒"
    if s["width"] < 1920 or s["height"] < 1080:
        return res(0, note + "，解析度不足 1080p")
    why = stale(ctx, rel)
    return res(0, note + "，" + why) if why else res(round(sec, 3), note)


def check_o05(ctx):
    bad = [w for w in (still(ctx, s) for s in STILLS) if w]
    return res(len(bad), head(bad, 12) or f"{len(STILLS)} 張 {W4K}×{H4K} 以上，都由目前的 .blend 算出")


def run(ids, ctx):
    fn = {"O01": check_o01, "O05": check_o05, **{k: (lambda c, r=r: film(c, r)) for k, r in VIDEOS.items()}}
    return {i: fn[i](ctx) for i in ids}
