"""在已定位的實機照片上量座標：像素 ↔ 模型座標（吋），以及以模型座標為中心裁切照片。

BP=/Applications/Blender.app/Contents/Resources/5.3/python/bin/python3.13
$BP tools/photo_xyz.py f9 at y=-16.2 610,700 655,712        像素（原圖）→ 模型座標；要先說明點落在哪個平面（x=、y= 或 z=）
$BP tools/photo_xyz.py f9 to 27.15,-14.9,42.5 11.7,-16.3,42.8   模型座標 → 像素
$BP tools/photo_xyz.py f9 crop 25,-16,42 4 build/crop/a.jpg  以該點為中心、半徑 4 吋裁切並放大到長邊 1400；印出原點與倍率
$BP tools/photo_xyz.py f9 at 412,300,3.2 y=-16.2 500,620     在裁切圖上讀：前面加「x0,y0,倍率」（crop 印出的值）
$BP tools/photo_xyz.py meet front:933,1410 l49:707,889 f9:…  同一點在兩張以上照片的像素 → 交會出三維座標與殘差

視角：front、left、right（華盛頓郵報展示機）、l49（1949 年型錄整機正面）、f6、f9、f11、f12（EP31 圖）。相機在 verification/photo3d.json。
誤差：單張照片加平面約 ±.1–.2 吋，取決於平面給得準不準；能在兩張以上看到的點用 meet。
展示機的外露小件（燈、托盤、掛鏈、護罩）可能不是原廠；與原廠照片（l49、f*）不一致時以原廠為準。
"""
import json
import os
import subprocess
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from linotype import params as P  # noqa: E402

with open(os.path.join(ROOT, "verification", "photo3d.json"), encoding="utf-8") as _f:
    CAMS = json.load(_f)["cameras"]


def cam(k):
    c = CAMS[k]
    return np.array(c["axes"]), np.array(P.plan(*c["loc"])), c["f"], np.array(c["pp"])


def pixel(k, p):
    """模型座標 → (像素, 每吋像素數)。"""
    R, C, f, pp = cam(k)
    q = R @ (np.asarray(p, float) - C)
    return pp + f * q[:2] / q[2], f / q[2]


def ray(k, uv):
    R, C, f, pp = cam(k)
    d = R.T @ np.array([(uv[0] - pp[0]) / f, (uv[1] - pp[1]) / f, 1.0])
    return C, d / np.linalg.norm(d)


def nums(s):
    return [float(v) for v in s.split(",")]


def main(a):
    if a[0] == "meet":
        A, b, obs = np.zeros((3, 3)), np.zeros(3), []
        for q in a[1:]:
            k, uv = q.split(":")
            C, d = ray(k, nums(uv))
            Q = np.eye(3) - np.outer(d, d)
            A, b = A + Q, b + Q @ C
            obs.append((k, nums(uv), C, d))
        p = np.linalg.solve(A, b)
        print("交會 X %.2f Y %.2f Z %.2f" % tuple(p))
        for k, uv, C, d in obs:
            e = (p - C) - d * ((p - C) @ d)
            print("  %-6s 離視線 %.3f 吋" % (k, np.linalg.norm(e)))
        return
    k, cmd, rest = a[0], a[1], a[2:]
    if cmd == "to":
        for q in rest:
            w, s = pixel(k, nums(q))
            print(q, "→ 像素 %.1f, %.1f（%.1f 像素／吋）" % (*w, s))
    elif cmd == "crop":
        c, r, out = nums(rest[0]), float(rest[1]), rest[2]
        (u, v), s = pixel(k, c)
        W, H = CAMS[k]["size"]
        x0, y0, x1, y1 = int(max(u - r * s, 0)), int(max(v - r * s, 0)), int(min(u + r * s, W)), int(min(v + r * s, H))
        m = 1400 / max(x1 - x0, y1 - y0)
        out = os.path.join(ROOT, out)
        os.makedirs(os.path.dirname(out), exist_ok=True)
        subprocess.run(["ffmpeg", "-v", "error", "-y", "-i", os.path.join(ROOT, CAMS[k]["img"]), "-vf",
                        f"crop={x1 - x0}:{y1 - y0}:{x0}:{y0},scale=iw*{m}:-1:flags=lanczos", "-q:v", "2", out], check=True)
        print(f"{out}：原點與倍率 {x0},{y0},{m:.4f}；原圖範圍 [{x0}, {y0}, {x1}, {y1}]")
    elif cmd == "at":
        x0, y0, m = 0.0, 0.0, 1.0
        if len(rest[0].split(",")) == 3:
            x0, y0, m = nums(rest.pop(0))
        ax = val = None
        for q in rest:
            if "=" in q:
                n, v = q.split("=")
                ax, val = "xyz".index(n), float(v)
                continue
            u, v = nums(q)
            C, d = ray(k, (x0 + u / m, y0 + v / m))
            p = C + d * (val - C[ax]) / d[ax]
            print("(%.0f, %.0f) %s=%.2f → X %.2f Y %.2f Z %.2f" % (u, v, "xyz"[ax], val, *p))
    else:
        raise SystemExit(__doc__)


main(sys.argv[1:] or ["?", "?"])
