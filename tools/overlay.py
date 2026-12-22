"""照片比對圖：左＝參考照片、中＝同相機算圖、右＝疊合（照片灰階＋模型邊線紅色）。

用法：python3 tools/overlay.py photo_front build/shots/photo_front.jpg out.jpg [x0,y0,x1,y1]
名稱：photo_front、photo_left、photo_right（博物館三張）；原掃描 photo_h5、h6、h9、h10、h11、h12（EP31 圖號）、photo_h49（LINE49 正面）、photo_h1（圖 1，誤差約 9 px）；
      photo_h2、photo_h7 只有估計視角，並排看可以，不能量。舊的壓縮版 photo_l49、f6、f9、f11、f12 還留著給先前的比對紀錄用。
裁切座標為照片像素。相機由 tools/photo3d.py、tools/photo_hi.py 解算（verification/photo3d.json）。只用 ffmpeg。
"""
import json
import os
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def photo(name):
    with open(os.path.join(ROOT, "verification", "photo3d.json"), encoding="utf-8") as fh:
        c = json.load(fh)["cameras"][name.removeprefix("photo_")]
    return os.path.join(ROOT, c["img"]), *c["size"]


def run(name, shot, out, crop=None, h=1100):
    img, W, H = photo(name)
    x0, y0, x1, y1 = crop or (0, 0, W, H)
    c = f"crop={x1 - x0}:{y1 - y0}:{x0}:{y0},scale=-2:{h}"
    fc = (f"[0:v]scale={W}:{H},setsar=1,format=gbrp,split=2[p0][p1];[1:v]scale={W}:{H},setsar=1,format=gbrp,split=2[r0][r1];"
          f"[r1]format=gray,edgedetect=low=0.06:high=0.14,dilation,format=gbrp,colorchannelmixer=rr=1:gg=0.05:bb=0.05[e];"
          f"[p1]format=gray,format=gbrp,lutrgb=r='val*0.75+60':g='val*0.75+60':b='val*0.75+60'[pg];"
          f"[pg][e]blend=all_mode=lighten[o];"
          f"[p0]{c}[a];[r0]{c}[b];[o]{c}[d];[a][b][d]hstack=inputs=3[z]")
    subprocess.run(["ffmpeg", "-v", "error", "-y", "-i", img, "-i", shot, "-filter_complex", fc, "-map", "[z]",
                    "-q:v", "3", "-frames:v", "1", out], check=True)


if __name__ == "__main__":
    a = sys.argv[1:]
    run(a[0], a[1], a[2], tuple(int(v) for v in a[3].split(",")) if len(a) > 3 else None)
