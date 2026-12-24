"""照片比對：依紀錄檔算出同視角的模型圖，並和參考照片並排。

用法：python3 tools/compare.py verification/compare/s3_r1_09.json --blend build/e/work.blend [--style clay|material]
      python3 tools/compare.py verification/compare/s3_r3_09.json --viewed E      看過最新的並排圖之後簽名（最後一輪才需要）

做的事：
1. 對每一組 pairs 算一張圖，存成 verification/compare/img/<紀錄名>_<序號>.jpg（只有模型，提交進版本庫，留下每一輪當時的樣子）。
2. 產生並排圖 build/compare/<紀錄名>_<序號>.jpg（不提交，因為含掃描照片）：左＝照片、右＝模型；視角是 photo_* 時再加一欄疊合（照片灰階＋模型邊線紅色）。
3. 把模型圖的檔名與該機構的幾何指紋寫回紀錄檔，驗收（V10）用它判斷圖有沒有過期。只重算其中幾張（--only）時不更新指紋。

最後定稿時，主控會用成品檔把每個機構最後一輪的圖重算一次、看過、簽名；前面幾輪的圖不重算。

紀錄檔格式（一輪一檔，檔名 s<階段>_r<輪>_<機構兩碼>.json；整機寫 00）：
{"stage": 3, "round": 1, "mechanism": "09", "date": "2026-12-23", "by": "E",
 "pairs": [{"photo": "research/refimg/ep31/fig_p026.jpg", "source": "EP31 Fig. 11", "crop": [x0, y0, x1, y1],
            "view": "photo_f11[:機構.機構] 或 v:眼x,y,z:目標x,y,z:焦距mm[:機構.機構]", "state": "cam=0", "hide": ["要隱藏的零件名稱，* 結尾＝字首"]}],
 "diffs": [{"id": "s3r1-09-01", "severity": "major|minor", "text": "…", "status": "fixed|open|accepted", "resolution": "…"}]}
view 是 photo_* 時，crop 是照片的像素範圍，模型圖取同一個範圍。自訂視角時，模型圖的長寬比跟著 crop。state 可寫 "cam=148"、"kbd=3.2"、"dist=5"。
pairs 另可寫 "lift": k，把字模庫升起 k 個庫距再算圖（照片拍的是用下面的庫的時候）。
自訂視角怎麼找：先用 --only 序號 反覆改 view 再算那一組，對準照片的消失點與主要輪廓；座標單位是吋。
"""
import datetime
import json
import os
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "tools"))

IMG = os.path.join("verification", "compare", "img")


def _args(argv):
    opt = {"--blend": "build/all/work.blend", "--style": "clay", "--only": "", "--viewed": ""}
    rec = [a for i, a in enumerate(argv) if not a.startswith("--") and (i == 0 or not argv[i - 1].startswith("--"))]
    for k in opt:
        if k in argv:
            opt[k] = argv[argv.index(k) + 1]
    return rec, opt


def _name(rec, i):
    return f"{os.path.splitext(os.path.basename(rec))[0]}_{i + 1:02d}.jpg"


def size_of(path):
    p = subprocess.run(["ffprobe", "-v", "error", "-select_streams", "v:0", "-show_entries", "stream=width,height", "-of", "csv=p=0", path],
                       capture_output=True, text=True, check=True)
    return tuple(int(x) for x in p.stdout.strip().split(",")[:2])


# ── 在 Blender 內：算圖 ──────────────────────────────────────────
def lift(k):
    """把字模庫升起 k 個庫距（只改記憶體裡的位置）。EP31 的 Figs. 6、7、10、11 拍攝時用的是下面的庫，示範行用最上面的庫。"""
    import bpy
    from math import radians
    from mathutils import Matrix
    from linotype import m02_magazine
    for name, v in m02_magazine.shift(k).items():
        ob = bpy.data.objects[name]
        M = ob.matrix_world.copy()
        p = Matrix.Translation(M.translation)
        ob.matrix_world = Matrix.Translation([25.4 * v.get(c, 0) for c in "xyz"]) @ p @ Matrix.Rotation(radians(v.get("rx", 0)), 4, "X") @ p.inverted() @ M
    bpy.context.view_layer.update()


def render_all(jobs, style):
    import bpy
    from linotype import demo, materials, render, scene
    from tools import digest
    dig = digest.digest()["mechanism"]
    if style == "clay":
        materials.clay()
    now = 0
    for j in jobs:
        ms, v = (j["state"] or "cam=0").split("=")
        scene.set_state(**demo.state(ms, float(v)))
        if j["lift"] != now:
            lift(j["lift"] - now)
            now = j["lift"]
        render.studio()
        s = bpy.context.scene
        if j["view"].startswith("photo_"):
            name, _, g = j["view"].partition(":")
            render.only(groups=g.split(".") if g else None, hide=j["hide"])
            cam, res = render.photo_camera(name)
        else:
            p = j["view"].split(":")
            render.only(groups=p[4].split(".") if len(p) > 4 else None, hide=j["hide"])
            cam = render.look("custom", [float(x) for x in p[1].split(",")], [float(x) for x in p[2].split(",")], float(p[3]))
            w, h = j["aspect"]
            k = 1300 / max(w, h)
            res = (max(64, round(w * k)), max(64, round(h * k)))
        render.shoot(cam, j["out"], res)
        s.render.use_border = False
    return dig


# ── 系統 Python：並排 ────────────────────────────────────────────
def side(photo, crop, shot, out, h=1000):
    c = "crop={}:{}:{}:{},".format(crop[2] - crop[0], crop[3] - crop[1], crop[0], crop[1]) if crop else ""
    fc = f"[0:v]{c}scale=-2:{h},setsar=1,format=rgb24[a];[1:v]scale=-2:{h},setsar=1,format=rgb24[b];[a][b]hstack=inputs=2[z]"
    subprocess.run(["ffmpeg", "-v", "error", "-y", "-i", photo, "-i", shot, "-filter_complex", fc, "-map", "[z]", "-q:v", "3", "-frames:v", "1", out], check=True)


def save(rec, d):
    with open(rec, "w", encoding="utf-8") as f:
        json.dump(d, f, ensure_ascii=False, indent=1)
        f.write("\n")


def viewed(recs, who):
    """看過最新的並排圖之後簽名：記下當時的幾何指紋。之後幾何再改，簽名就失效。"""
    for rec in recs:
        with open(rec, encoding="utf-8") as f:
            d = json.load(f)
        if not d.get("digest"):
            raise SystemExit(f"{rec}：還沒算過圖")
        d["viewed"] = {"digest": d["digest"], "by": who, "date": datetime.date.today().isoformat()}
        save(rec, d)
        print("已簽", rec)


def main(argv):
    import overlay
    recs, opt = _args(argv)
    if not recs:
        raise SystemExit(__doc__)
    if opt["--viewed"]:
        return viewed(recs, opt["--viewed"])
    os.makedirs(os.path.join(ROOT, "build", "compare"), exist_ok=True)
    os.makedirs(os.path.join(ROOT, IMG), exist_ok=True)
    jobs, meta = [], []
    for rec in recs:
        with open(rec, encoding="utf-8") as f:
            d = json.load(f)
        for i, p in enumerate(d["pairs"]):
            if opt["--only"] and str(i + 1) not in opt["--only"].split(","):
                continue
            photo = os.path.join(ROOT, p["photo"])
            crop = p.get("crop") or [0, 0, *size_of(photo)]
            out = os.path.join(ROOT, IMG, _name(rec, i))
            jobs.append({"view": p["view"], "state": p.get("state", ""), "hide": p.get("hide", []), "lift": p.get("lift", 0), "out": out, "aspect": [crop[2] - crop[0], crop[3] - crop[1]]})
            meta.append((rec, i, photo, crop, out, p["view"]))
    tmp = os.path.join(ROOT, "build", "compare", f"jobs_{os.getpid()}.json")
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump({"jobs": jobs, "style": opt["--style"]}, f)
    r = subprocess.run([os.environ.get("BLENDER", "blender"), "-b", os.path.abspath(opt["--blend"]), "--python-exit-code", "1", "--python", os.path.abspath(__file__), "--", "--render", tmp],
                       capture_output=True, text=True)
    if r.returncode:
        raise SystemExit("算圖失敗：\n" + (r.stdout + r.stderr)[-2500:])
    with open(tmp + ".out", encoding="utf-8") as f:
        dig = json.load(f)
    os.remove(tmp)
    os.remove(tmp + ".out")
    for rec, i, photo, crop, out, view in meta:
        comp = os.path.join(ROOT, "build", "compare", _name(rec, i))
        if view.startswith("photo_"):
            overlay.run(view.partition(":")[0], out, comp, tuple(crop))
        else:
            side(photo, crop, out, comp)
        print(comp)
    for rec in recs:
        with open(rec, encoding="utf-8") as f:
            d = json.load(f)
        for i, p in enumerate(d["pairs"]):
            if os.path.exists(os.path.join(ROOT, IMG, _name(rec, i))):
                p["render"] = os.path.join(IMG, _name(rec, i))
        if not opt["--only"]:
            d["digest"] = dig if d["mechanism"] == "00" else {d["mechanism"]: dig.get(d["mechanism"], "")}
            d["style"] = opt["--style"]
        save(rec, d)


if __name__ == "__main__":
    a = sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else sys.argv[1:]
    if a and a[0] == "--render":
        with open(a[1], encoding="utf-8") as f:
            q = json.load(f)
        g = render_all(q["jobs"], q["style"])
        with open(a[1] + ".out", "w", encoding="utf-8") as f:
            json.dump(g, f)
    else:
        main(a)
