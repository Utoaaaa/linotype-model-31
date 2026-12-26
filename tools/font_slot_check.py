#!/usr/bin/env python3
"""字體辨別器的小驗證：缺口對得上的字模過得去，缺口錯位或前後顛倒的字模被擋在抬升片前面。

用法：<Blender 內附的 python> tools/font_slot_check.py      （需要 numpy，不需要 Blender 本體）
結束碼 0＝全部通過。

做法：刀片的方框取自 m09_distributor.font_blade()；字模的實體取自 matrix.matrix_mesh()，在刀片高度沿 Y 打線求實心區段；
字模的位置取自 path 的 cam_pose（第二升降臂放下、推桿推右）與 dist_pose（等候、抬升、離開）。數字都由模型取得，這裡不另抄一份。
"""
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

import numpy as np

from linotype import kin as K, m09_distributor as D, matrix as M, params as P, path as W

EPS = 1e-6


def solids(ch, depth):
    """字模在離底面 0–depth 之間的實心 Y 區段（取三個高度的聯集）。"""
    m = M.matrix_mesh(ch, text=False)
    out = []
    for f in (.03, .5, .97):
        out += D.solid_y(m, -P.mat_w(ch) / 2, depth * f)
    return out


def overlap(seg, y0, y1):
    """實心區段與刀片前後範圍重疊的長度（0＝沒有碰到）。"""
    return max([0.0] + [min(b, y1) - max(a, y0) for a, b in seg])


def main():
    x0, x1, y0, y1, top = D.font_blade()
    yb = (y0 + D.S[1] - P.Y_DIST, y1 + D.S[1] - P.Y_DIST)          # 刀片相對字模中心面
    zt = top + D.S[2]
    bad = []
    chans = {P.DEMO_CHANNELS[i] for i in W.ORDER}
    depth = zt - P.Z_BOX                                            # 刀片伸進在箱內等候的字模的深度
    seg = {ch: solids(ch, depth) for ch in chans}
    print(f"刀片 X {x0:.3f}–{x1:.3f}，離字模中心 {yb[0]:+.4f}–{yb[1]:+.4f}，高出字模底 {depth:.4f} 吋")
    if depth <= 0:
        bad.append("刀片沒有伸進字模底")

    # 1 示範字模沿整條路走一遍
    n = hit = 0
    clear = min(min(abs(s - e) for a, b in q for s, e in ((b, yb[0]), (a, yb[1]))) for q in seg.values())
    end = W.dist_end()
    for i in W.ORDER:
        ch = P.DEMO_CHANNELS[i]
        w = P.mat_w(ch)
        poses = [W.cam_pose(i, c) for c in np.arange(K.SH.PUSH - 60, 360, .5)] + [W.dist_pose(i, t) for t in np.arange(0, end, .01)]
        for p in poses:
            if abs(p[1] - P.Y_DIST) > .3 or p[0] < x0 or p[0] - w > x1 or p[2] >= zt or p[2] < P.Z_BOX - .5:
                continue
            n += 1
            if overlap(seg[ch], *yb) > EPS or p[2] < P.Z_BOX - 1e-3:
                hit += 1
    print(f"示範字模：{len(W.ORDER)} 個，經過刀片上方的取樣 {n} 個，碰到刀片 {hit} 個；缺口每邊的間隙 {clear:.4f} 吋")
    if hit or not n:
        bad.append("示範字模沒有通過")

    # 2 缺口錯位：掃過字模底前後都放得下缺口的範圍
    ch = P.DEMO_CHANNELS[W.ORDER[0]]
    s0, s1 = D.font_slot(ch)
    half = P.MAT_BODY / 2
    ds = np.round(np.arange(-half - s0 + .02, half - s1 - .02, .001), 4)
    block = [overlap([(-half, s0 + d), (s1 + d, half)], *yb) > EPS for d in ds]
    free = [float(d) for d, b in zip(ds, block) if not b]
    print(f"缺口錯位 {ds[0]:+.3f} 到 {ds[-1]:+.3f}：放行的只有 {min(free):+.3f} 到 {max(free):+.3f}，其餘 {sum(block)} 個位置都被擋")
    step = .0055                                                    # 缺口每邊的間隙加一點：錯開超過這個量就要被擋
    if max(map(abs, free)) > step:
        bad.append("錯位的字模沒有被擋")

    # 3 字模前後顛倒（LMP p.255）
    rev = overlap([(-b, -a) for a, b in seg[ch]], *yb)
    print(f"字模前後顛倒：與刀片重疊 {rev:.4f} 吋，{'被擋' if rev > EPS else '放行'}")
    if rev <= EPS:
        bad.append("顛倒的字模沒有被擋")

    # 4 被擋下的字模右面停在刀片左面，抬升片的擱架碰不到它
    gap = D.SHELF_X - D.LEAN - x0
    print(f"被擋的字模右面停在 X {x0:.3f}，離抬升片擱架最左的位置 {gap:.3f} 吋")
    if gap <= 0:
        bad.append("抬升片碰得到被擋的字模")
    print("不通過：" + "；".join(bad) if bad else "通過")
    return bool(bad)


if __name__ == "__main__":
    sys.exit(main())
