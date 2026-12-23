"""把 .blend 算成交付用的影片與靜態圖，並登錄這些檔案是由哪一版模型算出來的。

python3 tools/deliver.py [full_cycle section_slow disassembly stills] [--blend linotype.blend] [--jobs 3] [--threads 3] [--samples 48] [--clay] [--res 1920x1080]

影格放在 build/film/<模型指紋>/<影片>/，中斷後重跑會接著算；模型、動作、材質或燈光一改，指紋就變，全部重算。
字幕另外算成透明 PNG，由 ffmpeg 疊上去並淡入淡出，不會影響三維畫面。輸出 renders/<影片>.mp4、renders/stills/*.png 與 renders/manifest.json。
"""
import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
BL = shutil.which("blender") or "/Applications/Blender.app/Contents/MacOS/Blender"
FILMS = ("full_cycle", "section_slow", "disassembly")
FADE = 10                               # 字幕淡入淡出的格數


def blender(blend, threads, *args, script="film.py"):
    cmd = [BL, "-t", str(threads), "-b", *([blend] if blend else ["--factory-startup"]), "--python-exit-code", "1", "--python", os.path.join(ROOT, "tools", script), "--", *map(str, args)]
    return subprocess.Popen(cmd, cwd=ROOT, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)


def finish(procs, what):
    bad = []
    for p in procs:
        out = p.communicate()[0]
        if p.returncode:
            bad.append("\n".join(out.strip().splitlines()[-12:]))
    if bad:
        sys.exit(f"{what} 失敗：\n" + "\n---\n".join(bad))


def digest(blend):
    fd, tmp = tempfile.mkstemp(suffix=".json")
    os.close(fd)
    finish([blender(blend, 4, tmp, "--pose", script="digest.py")], "模型指紋")
    with open(tmp, encoding="utf-8") as f:
        d = json.load(f)
    os.unlink(tmp)
    return {k: d[k] for k in ("mechanism", "motion", "look")}


def shot_table():
    """[(格數, 有沒有字幕)…]。分鏡表會用到 numpy，由 Blender 內附的 Python 讀。"""
    code = "import sys,json;sys.path.insert(0,'.');from linotype import shots as s;print(json.dumps({k:[[q.frames,bool(q.title or q.note)] for q in v] for k,v in s.FILMS.items()}));print(json.dumps([q.key for q in s.STILLS]))"
    base = os.path.join(os.path.dirname(os.path.dirname(os.path.realpath(BL))), "Resources")
    if not os.path.isdir(base):
        base = "/Applications/Blender.app/Contents/Resources"
    py = next(os.path.join(r, f) for r, _, fs in os.walk(base) if r.endswith("python/bin") for f in fs if f.startswith("python3"))
    a, b = subprocess.run([py, "-c", code], cwd=ROOT, capture_output=True, text=True, check=True).stdout.strip().splitlines()
    return json.loads(a), json.loads(b)


def encode(name, frames, caps, table, dst):
    """影格＋字幕 → H.264。字幕在每個鏡頭的頭尾淡入淡出。"""
    cmd, fc, last = ["ffmpeg", "-v", "error", "-y", "-framerate", "24", "-i", os.path.join(frames, "f_%05d.jpg")], [], "0:v"
    at, k = 0, 0
    for i, (n, has) in enumerate(table):
        if has:
            k += 1
            t0, d = at / 24, n / 24
            cmd += ["-loop", "1", "-framerate", "24", "-t", f"{d:.5f}", "-i", os.path.join(caps, f"{i:02d}.png")]
            fc.append(f"[{k}:v]format=rgba,fade=in:0:{FADE}:alpha=1,fade=out:{n - FADE}:{FADE}:alpha=1,setpts=PTS+{t0:.5f}/TB[c{k}]")
            fc.append(f"[{last}][c{k}]overlay=0:0:eof_action=pass[v{k}]")
            last = f"v{k}"
        at += n
    fc.append(f"[{last}]format=yuv420p[o]")
    cmd += ["-filter_complex", ";".join(fc), "-map", "[o]", "-frames:v", str(at), "-c:v", "libx264", "-preset", "slow", "-crf", "17", "-movflags", "+faststart", dst]
    p = subprocess.run(cmd, capture_output=True, text=True)
    if p.returncode:
        sys.exit(f"{name} 編碼失敗：{p.stderr.strip()[-600:]}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("what", nargs="*", default=[*FILMS, "stills"])
    ap.add_argument("--blend", default="linotype.blend")
    ap.add_argument("--jobs", type=int, default=3)
    ap.add_argument("--threads", type=int, default=3)
    ap.add_argument("--samples", type=int, default=48)
    ap.add_argument("--res", default="1920x1080")
    ap.add_argument("--clay", action="store_true", help="灰模試片：輸出到 build/film，不登錄成交付檔")
    a = ap.parse_args()
    films, stills = shot_table()
    d = digest(a.blend)
    with open(os.path.join(ROOT, "linotype", "shots.py"), "rb") as f:
        tag = hashlib.sha256(json.dumps(d, sort_keys=True).encode() + f.read()).hexdigest()[:12] + ("c" if a.clay else "") + f"_{a.res}_{a.samples}"
    work, out = os.path.join("build", "film", tag), os.path.join("build", "film", tag, "out") if a.clay else "renders"
    os.makedirs(os.path.join(ROOT, out), exist_ok=True)
    man = os.path.join(ROOT, "renders", "manifest.json")
    rec = {}
    if os.path.exists(man):
        with open(man, encoding="utf-8") as f:
            rec = json.load(f)
    opt = ["--samples", a.samples] + (["--clay"] if a.clay else [])
    for w in a.what:
        t0 = time.time()
        if w == "stills":
            dst = os.path.join(out, "stills")
            finish([blender(a.blend, 6, "stills", "--out", dst, "--res", "3840x2160", "--force", *opt)], "靜態圖")
            made = [os.path.join(dst, s + (".jpg" if a.clay else ".png")) for s in stills]
        else:
            fr, cap, n = os.path.join(work, w), os.path.join(work, w + "_cap"), sum(q[0] for q in films[w])
            finish([blender(None, 2, "captions", "--film", w, "--out", cap, "--res", a.res)], f"{w} 字幕")
            finish([blender(a.blend, a.threads, w, "--out", fr, "--res", a.res, "--shard", f"{i}/{a.jobs}", *opt) for i in range(a.jobs)], w)
            lost = [i for i in range(n) if not os.path.exists(os.path.join(ROOT, fr, f"f_{i:05d}.jpg"))]
            if lost:
                sys.exit(f"{w} 少了 {len(lost)} 格：{lost[:10]}")
            made = [os.path.join(out, w + ".mp4")]
            encode(w, os.path.join(ROOT, fr), os.path.join(ROOT, cap), films[w], os.path.join(ROOT, made[0]))
        for p in made:
            if not a.clay:
                rec[p] = {"digest": d, "blend": a.blend, "samples": a.samples}
            print(f"[deliver] {p}  {os.path.getsize(os.path.join(ROOT, p)) / 1e6:.1f} MB")
        print(f"[deliver] {w}：{time.time() - t0:.0f} 秒", flush=True)
        if not a.clay:
            with open(man, "w", encoding="utf-8") as f:
                json.dump(rec, f, ensure_ascii=False, indent=1, sort_keys=True)


if __name__ == "__main__":
    main()
