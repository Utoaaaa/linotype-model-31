"""把推定的立體線條畫在實機照片上，用眼睛確認位置與尺寸對不對（不必先建模）。

BP=/Applications/Blender.app/Contents/Resources/5.3/python/bin/python3.13
$BP tools/photo_draw.py h12 1500,920,240,200 out.jpg "c:x:34.26,-9.07,37.16:1.05:red" "l:34.2,-9,37;34.2,-15,41:cyan"

第二個參數是裁切範圍 x0,y0,寬,高（原圖像素）。圖形（座標為模型座標，吋）：
  c:軸:x,y,z:半徑[:顏色]          圓；軸為 x、y、z 或 dx,dy,dz（法線方向）
  l:x,y,z;x,y,z;…[:顏色]          折線
  p:x,y,z[:顏色]                  十字
  o:代號[:顏色]                   （保留）
輸出長邊 1500 px。線條用 SVG 畫，由 macOS 的 qlmanage 轉圖，不需要另外安裝套件。
"""
import base64
import os
import shutil
import subprocess
import sys
import tempfile

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "tools"))

import photo_xyz as X  # noqa: E402

AX = {"x": (1, 0, 0), "y": (0, 1, 0), "z": (0, 0, 1)}


def circle(ax, c, r, n=96):
    a = np.array(AX[ax] if ax in AX else X.nums(ax), float)
    a /= np.linalg.norm(a)
    u = np.cross(a, (0, 0, 1.0) if abs(a[2]) < .9 else (0, 1.0, 0))
    u /= np.linalg.norm(u)
    v = np.cross(a, u)
    t = np.linspace(0, 2 * np.pi, n + 1)
    return [np.array(c) + r * (np.cos(k) * u + np.sin(k) * v) for k in t]


def parse(s):
    k, *f = s.split(":")
    if k == "c":
        return circle(f[0], X.nums(f[1]), float(f[2])), (f[3] if len(f) > 3 else "red")
    if k == "l":
        return [np.array(X.nums(q)) for q in f[0].split(";")], (f[1] if len(f) > 1 else "cyan")
    if k == "p":
        c, col = np.array(X.nums(f[0])), (f[1] if len(f) > 1 else "yellow")
        return c, col
    raise SystemExit(f"看不懂的圖形：{s}")


def main(a):
    if len(a) < 4:
        raise SystemExit(__doc__)
    k, (x0, y0, w, h), out = a[0], [int(q) for q in X.nums(a[1])], a[2]
    m = 1500 / max(w, h)
    tmp = tempfile.mkdtemp()
    jpg = os.path.join(tmp, "c.jpg")
    subprocess.run(["ffmpeg", "-v", "error", "-y", "-i", os.path.join(ROOT, X.CAMS[k]["img"]), "-vf",
                    f"crop={w}:{h}:{x0}:{y0},scale={round(w * m)}:{round(h * m)}:flags=lanczos", "-q:v", "2", jpg], check=True)
    with open(jpg, "rb") as f:
        b = base64.b64encode(f.read()).decode()
    W, H = round(w * m), round(h * m)
    S = 1500                                                    # qlmanage 只輸出正方形：畫布補成正方形，最後再裁掉
    el = [f'<image x="0" y="0" width="{W}" height="{H}" href="data:image/jpeg;base64,{b}"/>']

    def px(p):
        (u, v), _ = X.pixel(k, p)
        return (u - x0) * m, (v - y0) * m
    for s in a[3:]:
        g, col = parse(s)
        if isinstance(g, list):
            el.append('<polyline fill="none" stroke="%s" stroke-width="2.5" points="%s"/>' % (col, " ".join("%.1f,%.1f" % px(p) for p in g)))
        else:
            u, v = px(g)
            el.append(f'<path d="M{u - 14:.1f} {v:.1f}h28M{u:.1f} {v - 14:.1f}v28" stroke="{col}" stroke-width="2.5"/>')
    svg = os.path.join(tmp, "a.svg")
    with open(svg, "w", encoding="utf-8") as f:
        f.write(f'<svg xmlns="http://www.w3.org/2000/svg" width="{S}" height="{S}" viewBox="0 0 {S} {S}"><rect width="{S}" height="{S}" fill="#fff"/>{"".join(el)}</svg>')
    subprocess.run(["qlmanage", "-t", "-s", str(S), "-o", tmp, svg], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    out = os.path.abspath(out)
    subprocess.run(["ffmpeg", "-v", "error", "-y", "-i", svg + ".png", "-vf", f"crop={W}:{H}:0:0", "-q:v", "2", out], check=True)
    shutil.rmtree(tmp)
    print(out)


if __name__ == "__main__":
    main(sys.argv[1:])
