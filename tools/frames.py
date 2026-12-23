"""連續畫面：沿一個主控取一段動作，逐格算圖後排成總覽圖，用來審查動畫。

blender -b build/work.blend --python-exit-code 1 --python tools/frames.py -- --ms kbd --range 2.95:3.55:24 \
    --view v:10.9,-60,38:10.9,-17,38:90 --hide AS_AssemblerCover,AS_ElevFront --out build/frames/sb [--cols 8] [--res 300x600]
--ms     kbd、cam、dist、drive、disasm、t（影片時間）；--range 起:訖:格數（含兩端），或用逗號列出各時刻
--view   v:眼:目標:焦距（吋）、o:視圖:中心 x,y,z:寬度（正投影，視圖 front／back／left／right／top）
--only   只顯示這些零件；--groups 只顯示這些機構；--hide 藏起這些零件（剖開看內部）
輸出 <out>/f_000.jpg … 與 <out>/sheet.jpg（由左到右、由上到下），並印出每格的主控值。
"""
import argparse
import os
import subprocess
import sys

import bpy
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from linotype import demo, materials, render, scene     # noqa: E402


def times(s):
    if ":" in s:
        a, b, n = s.split(":")
        return np.linspace(float(a), float(b), int(n))
    return np.array([float(x) for x in s.split(",")])


def camera(s):
    p = s.split(":")
    v = lambda q: [float(x) for x in q.split(",")]
    if p[0] == "v":
        return render.look("frames", v(p[1]), v(p[2]), float(p[3]))
    if p[0] == "o":
        return render.ortho_camera("frames", p[1], v(p[2]), float(p[3]))
    return render.STD[s]()


def state(ms, v):
    if ms == "t":
        return demo.masters(v)
    if ms == "disasm":
        return {"disasm": v}
    return demo.state(ms, v)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ms", default="kbd")
    ap.add_argument("--range", required=True)
    ap.add_argument("--view", required=True)
    ap.add_argument("--only", default="")
    ap.add_argument("--groups", default="")
    ap.add_argument("--hide", default="")
    ap.add_argument("--out", required=True)
    ap.add_argument("--cols", type=int, default=8)
    ap.add_argument("--res", default="300x600")
    ap.add_argument("--material", action="store_true", help="用正式材質（預設灰模）")
    a = ap.parse_args(sys.argv[sys.argv.index("--") + 1:])
    if not a.material:
        materials.clay()
    render.studio(samples=10)
    render.only(groups=a.groups.split(",") if a.groups else None, parts=set(a.only.split(",")) if a.only else None, hide=set(a.hide.split(",")) if a.hide else ())
    cam = camera(a.view)
    w, h = map(int, a.res.split("x"))
    out = os.path.join(ROOT, a.out)
    ts, fs = times(a.range), []
    for i, t in enumerate(ts):
        scene.set_state(**state(a.ms, float(t)))
        f = os.path.join(out, f"f_{i:03d}.jpg")
        render.shoot(cam, f, (w, h))
        fs.append(f)
    subprocess.run(["zsh", os.path.join(ROOT, "tools", "sheet.sh"), os.path.join(out, "sheet.jpg"), str(a.cols), str(w), str(h), *fs], check=True)
    print("[frames]", a.ms, " ".join(f"{t:.4f}" for t in ts))
    print("[frames]", os.path.join(a.out, "sheet.jpg"))


main()
