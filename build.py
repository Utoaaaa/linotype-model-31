"""從頭建立 linotype.blend。

用法：blender -b --factory-startup --python-exit-code 1 --python build.py -- [選項]
  --only 11,06      只建立指定機構（開發用）；LN＝字模與間隔楔
  --own 06          自己負責的機構：其他機構建立失敗時只印出錯誤並退回，不中斷（多人同時修改時用）
  --tag 名稱        輸出到 build/<名稱>/work.blend 與 build/<名稱>/shots/，避免互相覆寫
  --out 檔案        輸出 .blend（正式輸出用 --out linotype.blend）
  --shots a,b       建完後直接算快速灰模圖（名稱見 tools/shots.py）
  --state cam=125   算圖前的主控狀態：kbd=秒、cam=度、dist=秒（其餘主控自動對上相位）
  --plan 檔案       拆解計畫，預設 linotype/explode.json（tools/plan_whole.py 產生）；沒有這個檔就只有運轉、沒有拆解
"""
import importlib
import os
import sys
import time
import traceback

ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ROOT)

ORDER = [("11", "m11_frame"), ("10", "m10_drive"), ("06", "m06_casting"), ("05", "m05_justify"),
         ("07", "m07_eject"), ("04", "m04_delivery"), ("08", "m08_recovery"), ("09", "m09_distributor"),
         ("02", "m02_magazine"), ("01", "m01_keyboard"), ("03", "m03_assembling"),
         ("12", "m12_fittings"), ("13", "m13_base_fittings"), ("LN", "lines")]       # 12、13：機架與護蓋的第二、三個模組，零件仍屬 11_FrameCovers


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


def assemble(only=None, finalize=True, own=None):
    """建立所有（或指定）機構。own：自己負責的機構編號；其他機構出錯時退回並繼續。"""
    from linotype import names
    from linotype.asm import Asm
    names.check("params", "kin", "path", "matrix", "geom", "asm")
    A = Asm()
    A.failed = []
    for key, name in ORDER:
        if only and key not in only:
            continue
        if not os.path.exists(os.path.join(ROOT, "linotype", name + ".py")):
            continue
        t = time.time()
        snap = A.snapshot()
        try:
            names.check(name, *(["m11_base"] if key == "11" else []))
            importlib.import_module("linotype." + name).build(A)
        except Exception:
            if own is None or key in own or key in ("12", "13") and "11" in own:
                raise
            A.restore(snap)
            A.failed.append(name)
            print(f"[build] {name} 建立失敗（別人的模組，略過）：{traceback.format_exc(limit=-1).strip().splitlines()[-1]}")
            continue
        print(f"[build] {name:16s} {len(A.items):5d} items  {time.time() - t:6.2f} s", flush=True)
    if finalize:
        t = time.time()
        bad = A.finalize()
        print(f"[build] finalize {time.time() - t:.1f} s, bad meshes {len(bad)}", flush=True)
        from linotype import cases
        A.cases = cases.collect()
        for q in A.cases["missing"][:12]:
            print("[build] 缺驗收情境 " + q)
    return A


def lists(o, k):
    return o[k].split(",") if isinstance(o.get(k), str) else None


def state_of(o):
    """--state 選項 → 完整主控狀態。"""
    from linotype import demo
    if not o.get("state"):
        return {}
    k, v = o["state"].split("=")
    return demo.state(k, float(v))


def main():
    import bpy
    from linotype import materials, scene
    o = options(sys.argv)
    t0 = time.time()
    scene.reset()
    A = assemble(lists(o, "only"), own=lists(o, "own"))
    from linotype import whole
    plan = o.get("plan", whole.FILE)
    teardown = os.path.exists(plan) and (not o.get("only") or "plan" in o)       # 整機拆解要全部零件都在才有意義
    if teardown:
        gone, extra = whole.apply(A, whole.load(plan))
        print(f"[build] 拆解計畫：{len(A.dis)} 件有自己的位移；計畫裡有、模型沒有 {len(gone)} 件 {gone[:8]}；模型有、計畫沒有 {len(extra)} 件 {extra[:8]}")
    scene.export(A, materials.get)
    miss = A.report()
    print(f"[build] 與 parts.csv 不符 {len(miss)} 項", miss[:12] if len(miss) < 80 else "")
    base = os.path.join("build", o["tag"]) if o.get("tag") else "build"
    out = os.path.join(ROOT, o.get("out", os.path.join(base, "work.blend")))
    os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
    if o.get("shots"):
        from tools import shots
        st = state_of(o)
        if st:
            scene.set_state(**st)
        shots.run(o["shots"].split(";") if ";" in o["shots"] else o["shots"].split(",") if "v:" not in o["shots"] else [o["shots"]],
                  A, out=os.path.join(base, "shots"))
        if st:
            scene.set_state(kbd=0, cam=0, dist=0, drive=0)
    scene.timeline(teardown)
    for f in list(bpy.data.fonts):      # 文字都已轉成網格；留著會讓工程檔依賴系統字型
        if f.users == 0:
            bpy.data.fonts.remove(f)
        elif f.filepath != "<builtin>" and not f.packed_file:
            f.pack()
    bpy.ops.wm.save_as_mainfile(filepath=out, compress=True)
    print(f"[build] total {time.time() - t0:.1f} s, objects {len(bpy.data.objects)}, meshes {len(bpy.data.meshes)}")


if __name__ == "__main__":
    main()
