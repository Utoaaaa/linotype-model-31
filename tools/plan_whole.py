"""產生整機拆解計畫 linotype/explode.json（見 linotype/whole.py）。零件形狀改過就要重跑。

blender -b build/work.blend --python-exit-code 1 --python tools/plan_whole.py -- [--out 計畫檔] [--plan 現成的計畫檔] [--blend 輸出.blend]
--plan   不重新規劃，直接用這份計畫
--rank   各組自己驗收用：只試第 N 組（1 外殼、2 字模庫、3 分類、4 組字與鍵盤、5 升降傳送、6 鑄造齊行推出、7 主凸輪軸、8 機架），
         前面的組當作已經拿走、後面的組都還在。不寫檔；列出每一步、拿不下來的零件與互相卡住的核心。有剩就以 3 結束
--skip   試算用：這幾組（例如 2 或 2,3）當作已經拿走，先看後面的組拆不拆得開；一定要另外指定 --out
--blend  把計畫套到目前這個 .blend 另存一份，不必整機重建就能看動畫、跑 D01–D06；正式成品仍由 build.py 產生
"""
import json
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

import bpy  # noqa: E402

from checks.model import Model  # noqa: E402
from linotype import scene, whole  # noqa: E402


def attach(plan, out):
    src = bpy.data.filepath
    M = Model()
    M.link = lambda: None
    gone, extra = whole.apply(M, plan)
    dis, clips = M.dis, {n: it.drv["key:open"][1] for n, it in M.items.items() if it.drv.get("key:open", (None,))[0] == "disasm"}
    fluid = {n: it.drv["hide"][1] for n, it in M.items.items() if it.drv.get("hide", (None,))[0] == "disasm"}
    bpy.ops.wm.open_mainfile(filepath=src)              # Model() 拿掉了時間軸，改從原檔套用
    for n, c in fluid.items():
        for p in ("hide_render", "hide_viewport"):
            scene.add_driver(bpy.data.objects[n], p, None, "disasm", c)
    for n, cs in dis.items():
        ob = bpy.data.objects[n]
        for k, c in enumerate(cs):
            if ob.animation_data:
                ob.driver_remove("delta_location", k)
            if c is not None:
                scene.add_driver(ob, "delta_location", k, "disasm", c, scene.MM)
    for n, c in clips.items():
        ob = bpy.data.objects[n]
        if ob.data.users > 1:
            ob.data = ob.data.copy()
        ob.data.shape_keys.driver_remove('key_blocks["open"].value')
        scene.add_driver(ob.data.shape_keys, 'key_blocks["open"].value', None, "disasm", c)
    ms = bpy.data.objects[scene.MASTER]
    ms.animation_data_clear()
    for p in scene.PROP.values():
        ms[p] = 0.0
    bpy.context.scene.timeline_markers.clear()
    scene.timeline(True)
    bpy.ops.wm.save_as_mainfile(filepath=os.path.abspath(out), compress=True, copy=True)
    print(f"[plan] {len(dis)} 件有自己的位移、彈性夾 {len(clips)} 件；計畫裡有、模型沒有 {len(gone)} 件，模型有、計畫沒有 {len(extra)} 件 → {out}")


def main():
    args = sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else []
    opt = dict(zip(args[0::2], args[1::2]))
    if "--rank" in opt:
        r = int(opt["--rank"])
        W = whole.Whole(Model(), lambda s: print(s, flush=True), range(1, r) or (0,), r)
        W.run()
        mine = [n for n, *_ in W.late if W.home[n] <= r]        # 後面組別的緊固件只是碰得到這一組，留到自己那一組再拆不算延後
        print(f"[plan] 第 {r} 組 {whole.TITLES[r - 1]}：拿不下來 {len(mine)} 件（另有後面組別的緊固件 {len(W.late) - len(mine)} 件留到自己那一組）", flush=True)
        os._exit(3 if mine else 0)
    if "--plan" in opt:
        plan = whole.load(opt["--plan"])
    else:
        skip = [int(q) for q in opt.get("--skip", "").split(",") if q]
        if skip and "--out" not in opt:
            sys.exit("--skip 只供試算，請用 --out 指定別的檔名")
        plan = whole.Whole(Model(), lambda s: print(s, flush=True), skip).run()
        with open(opt.get("--out", whole.FILE), "w", encoding="utf-8") as f:
            json.dump(plan, f, ensure_ascii=False, separators=(",", ":"))
    if "--blend" in opt:
        if "--plan" not in opt:
            bpy.ops.wm.open_mainfile(filepath=bpy.data.filepath)
        attach(plan, opt["--blend"])


main()
