"""讀取器 checks/model.py 的測試：由 .blend 讀回的姿態、網格、宣告，與建模程式記憶體裡的 Asm 逐件比對。

用法：blender -b <work.blend> --python-exit-code 1 --python tools/test_model.py -- [--own 11]
.blend 必須是同一份程式碼剛建立的；兩邊的物件數不同就算失敗。
"""
import os
import random
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

import numpy as np

import build
from checks import model
from linotype import demo

MM = 25.4
TURN = 1.5e-3       # Blender 以 float32 存轉角與驅動值：小皮帶輪連轉二十幾秒後約 4,000 弧度，解析度 5e-4 弧度，不是曲線的誤差


def main():
    own = sys.argv[sys.argv.index("--own") + 1].split(",") if "--own" in sys.argv else None
    t = time.time()
    M = model.Model()
    print(f"讀取 {len(M.items)} 件 {time.time() - t:.1f} s，認不得的驅動 {len(M.strange)}：{M.strange[:4]}")
    A = build.assemble(own=own, finalize=False)
    A.link()
    fail = 0

    def check(ok, text):
        nonlocal fail
        fail += not ok
        print("PASS" if ok else "FAIL", text)
    check(set(A.items) == set(M.items), f"物件名稱相同（{len(A.items)}／{len(M.items)}）")
    check(all((A.items[n].parent or None) == M.items[n].parent for n in A.items if n in M.items), "父子關係相同")
    check({n: b for n, b in A.bodies().items()} == M.bodies(), "剛體分組相同")
    rnd = random.Random(31)
    sts = [demo.state("kbd", rnd.uniform(0, 8.4)) for _ in range(4)] + [demo.state("cam", rnd.uniform(0, 360)) for _ in range(6)]
    sts += [demo.state("dist", rnd.uniform(0, 11.5)) for _ in range(4)] + [demo.state("drive", rnd.uniform(0, 1)) for _ in range(2)]
    dt, dr, th, hid, val = 0.0, 0.0, 0.0, 0, 0.0
    who = {}
    for st in sts:
        a = A.fk(st)
        t = time.time()
        b = M.fk(st)
        th += time.time() - t
        for n in a:
            if n not in b or A.value(n, "hide", st) > .5:       # Blender 不對隱藏中的物件求值
                continue
            e = float(np.linalg.norm(a[n][1] - b[n][1])) * MM
            r = float(np.abs(a[n][0] - b[n][0]).max())
            if e > dt:
                dt, who["t"] = e, (n, st)
            if r > dr:
                dr, who["r"] = r, (n, st)
        for n, it in A.items.items():
            hid += (A.value(n, "hide", st) > .5) != M.hidden(n, st)
            for ch in it.drv:
                if ch in ("x", "y", "z"):
                    val = max(val, abs(A.value(n, ch, st) - M.value(n, ch, st)) * MM)
    check(dt < .01, f"世界位置最大差 {dt:.5f} mm {who.get('t')}")
    check(dr < TURN, f"旋轉矩陣最大差 {dr:.2e} {who.get('r')}")
    check(val < .003, f"位移通道最大差 {val:.5f} mm")
    check(hid == 0, f"隱藏狀態不同 {hid} 次")
    print(f"一次求值平均 {th / len(sts) * 1000:.0f} ms")
    # 只對少數物件求值，結果要和全部求值相同；交替切換也不可以殘留
    few = [n for n, it in A.items.items() if it.drv and not it.empty][::17][:24]
    t, e = 0.0, 0.0
    for st in sts:
        a = M.fk(st)
        t0 = time.time()
        b = M.fk(st, few)
        t += time.time() - t0
        e = max([e] + [float(np.abs(a[n][1] - b[n][1]).max()) * MM for n in few] + [float(np.abs(a[n][0] - b[n][0]).max()) for n in few])
    # 容許值是單精度座標在 2,000 mm 處的一個最小刻度；姿態殘留的話差距會大好幾個數量級
    check(e < 1.3e-4, f"只對 {len(few)} 件求值與全部求值的差 {e:.2e}；一次 {t / len(sts) * 1000:.1f} ms")
    # 覆寫與還原
    pick = [n for n, it in A.items.items() if it.drv and set(it.drv) & {"rx", "ry", "rz", "x", "y", "z"} and not it.empty][::97][:12]
    over = {n: {ch: (.35 if len(ch) == 1 else 7.0) for ch in A.items[n].drv if ch in model.MOVE} for n in pick}
    st = demo.state("cam", 123.0)
    a, b = A.fk(st, over=over), M.fk(st, over=over)
    see = [n for n in a if A.value(n, "hide", st) < .5]
    e = max((float(np.linalg.norm(a[n][1] - b[n][1])) * MM, n) for n in see)
    r = max((float(np.abs(a[n][0] - b[n][0]).max()), n) for n in see)
    check(e[0] < .01 and r[0] < TURN, f"覆寫 {len(over)} 件後的姿態差 {e} mm、{r}")
    a, b = A.fk(st), M.fk(st)
    e = max((float(np.linalg.norm(a[n][1] - b[n][1])) * MM, n) for n in see)
    check(e[0] < .01, f"還原後的姿態差 {e} mm")
    sys.stdout.flush()
    sys.exit(1 if fail else 0)


main()
