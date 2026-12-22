"""從頭建立 linotype.blend。

用法：blender -b --factory-startup --python-exit-code 1 --python build.py -- [選項]
  --only 11,06      只建立指定機構（開發用）
  --out 檔案        輸出 .blend（預設 build/work.blend；正式輸出用 --out linotype.blend）
  --shots a,b       建完後直接算快速灰模圖到 build/shots/
"""
import importlib
import os
import sys
import time

ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ROOT)

ORDER = [("11", "m11_frame"), ("10", "m10_drive"), ("06", "m06_casting"), ("05", "m05_justify"),
         ("07", "m07_eject"), ("04", "m04_delivery"), ("08", "m08_recovery"), ("09", "m09_distributor"),
         ("02", "m02_magazine"), ("01", "m01_keyboard"), ("03", "m03_assembling"),
         ("LN", "lines"), ("PX", "proxy")]


def options(argv):
    a = argv[argv.index("--") + 1:] if "--" in argv else []
    o = {}
    i = 0
    while i < len(a):
        k = a[i].lstrip("-")
        if i + 1 < len(a) and not a[i + 1].startswith("--"):
            o[k] = a[i + 1]
            i += 2
        else:
            o[k] = True
            i += 1
    return o


def assemble(only=None, finalize=True):
    from linotype.asm import Asm
    A = Asm()
    for key, name in ORDER:
        if only and key not in only:
            continue
        if not os.path.exists(os.path.join(ROOT, "linotype", name + ".py")):
            continue
        t = time.time()
        importlib.import_module("linotype." + name).build(A)
        print(f"[build] {name:16s} {len(A.items):5d} items  {time.time() - t:6.2f} s", flush=True)
    if finalize:
        t = time.time()
        bad = A.finalize()
        print(f"[build] finalize {time.time() - t:.1f} s, bad meshes {len(bad)}", flush=True)
    return A


def main():
    import bpy
    from linotype import materials, scene
    o = options(sys.argv)
    t0 = time.time()
    scene.reset()
    A = assemble(o["only"].split(",") if o.get("only") else None)
    scene.export(A, materials.get)
    miss = A.report()
    print(f"[build] 與 parts.csv 不符 {len(miss)} 項", miss[:12] if len(miss) < 80 else "")
    out = os.path.join(ROOT, o.get("out", "build/work.blend"))
    os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
    if o.get("shots"):
        from tools import shots
        shots.run(o["shots"].split(","), A)
    bpy.ops.wm.save_as_mainfile(filepath=out, compress=True)
    print(f"[build] total {time.time() - t0:.1f} s, objects {len(bpy.data.objects)}, meshes {len(bpy.data.meshes)}")


if __name__ == "__main__":
    main()
