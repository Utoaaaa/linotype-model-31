"""快速灰模算圖。可由 build.py --shots 呼叫，或單獨對 .blend 執行：

blender -b build/work.blend --python-exit-code 1 --python tools/shots.py -- front,iso_front [輸出資料夾]
名稱：標準視角（render.STD）、photo_<鍵>（照片同視角，鍵名見 verification/photo3d.json 與 tools/overlay.py 檔頭；原掃描用 h1…h49）、g01..g11（單一機構）、
      v:ex,ey,ez:tx,ty,tz:lens[:群組.群組]（自訂相機，吋）
photo_<鍵> 後面可以加 :11.FR_Column.TR_Lever，只畫這些機構（兩碼）與零件（名稱開頭）；
      開頭帶減號的是藏起來：photo_h1:-DR_Cam.-RE_SELever（只寫減號時，其他照常全畫）。檔名太長時改用 photo_h1=後面，檔名就是 photo_h1.jpg
"""
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)


def run(names, A=None, out="build/shots", clay=True):
    import bpy
    from linotype import materials, render
    if clay:
        materials.clay()
    done = []
    for n in names:
        render.studio()
        render.only()
        fn = os.path.join(ROOT, out, n.split("=")[0].replace(":", "_").replace(",", "_") + ".jpg")
        n = n.replace("=", ":", 1)
        if n.startswith("photo_") and ":" in n:         # photo_h2:11 或 photo_h2:FR_Column.TR_Lever
            n, pick = n.split(":")
            pick = pick.split(".")
            drop = tuple(p[1:] for p in pick if p.startswith("-"))
            names_ = tuple(p for p in pick if not p.isdigit() and not p.startswith("-"))
            keep_all = not names_ and not any(p.isdigit() for p in pick)
            for ob in bpy.data.objects:
                if ob.type == "MESH":
                    q = str(ob.get("part", ""))
                    on = keep_all or any(c.name[:2] in pick for c in ob.users_collection) or bool(names_ and q.startswith(names_))
                    if drop and q.startswith(drop) or not on:       # 開頭帶 - 的藏起來（照片拍的時候還沒裝）；原本就藏著的不要叫出來
                        ob.hide_render = True
                    elif not keep_all:
                        ob.hide_render = False
        if n in render.PHOTO:
            cam, res = render.photo_camera(n)
        elif n in render.STD:
            cam, res = render.STD[n](), (1100, 1400) if n != "top" else (1300, 1200)
        elif n[0] == "g" and n[1:3].isdigit():
            render.only(groups=[n[1:3]])
            nm = [o.name for o in bpy.data.objects if o.type == "MESH" and not o.hide_render]
            cam, res = render.frame_view(n, nm), (1300, 1300)
        elif n.startswith("v:"):
            p = n.split(":")
            if len(p) > 4:
                pick = p[4].split(".")
                names_ = tuple(q for q in pick if not q.isdigit())      # 群組兩碼或零件名稱開頭
                for ob in bpy.data.objects:
                    if ob.type == "MESH":
                        ob.hide_render = not (any(c.name[:2] in pick for c in ob.users_collection) or (names_ and str(ob.get("part", "")).startswith(names_)))
            cam = render.look("custom", [float(x) for x in p[1].split(",")], [float(x) for x in p[2].split(",")],
                              float(p[3]))
            res = (1300, 1300)
        else:
            raise KeyError(n)
        render.shoot(cam, fn, res)
        done.append(fn)
    render.only()
    print("[shots]", *done, sep="\n  ")
    return done


if __name__ == "__main__":
    a = sys.argv[sys.argv.index("--") + 1:]
    run(a[0].split(";") if ";" in a[0] else a[0].split(",") if not a[0].startswith("v:") else [a[0]],
        out=a[1] if len(a) > 1 else "build/shots")
