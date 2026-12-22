"""字模、間隔楔：1,820 個字模（91 槽 × 20）與 12 支間隔楔，以及示範行 ETAOIN SHRDLU 的全程動作。

動作來自 path.py。每個走完全程的字模掛在兩層座標架下，三段流程各有自己的主控：
    TRK_D（dist） → TRK_C（cam） → 字模（kbd）
每一層在自己那段流程的起點都是零位移，所以任何一段都能單獨拉動，段與段的端點自動相接。
"""
import numpy as np

from . import demo, geom as g, matrix as M, params as P, path as W

CH = ("x", "y", "z", "rx", "ry", "rz")


def _tracks(A, tag, fns, knots):
    """依序建立座標架，回傳最內層的父物件名稱與零件原點。fns：[(主控, 姿態函數)]，由外層到內層。"""
    parent, at = None, None
    for ms, fn, xs in zip(("dist", "cam"), fns, knots):
        if fn is None:
            continue
        ref = np.array(fn(0.0)) if ms == "dist" else None
        start = np.array(fn(0.0))
        e = A.empty(f"TRK_{tag}_{ms}", start[:3], parent=parent, group="03_Assembling")
        del ref
        _drive(A, e, ms, fn, xs, start)
        parent, at = e.name, start[:3]
    return parent, at


def _drive(A, it, ms, fn, xs, ref):
    memo = {}

    def f(t, k):
        q = round(float(t), 9)
        if q not in memo:
            memo[q] = fn(q)
        return memo[q][k] - ref[k]
    for k, ch in enumerate(CH):
        A.drive(it, ch, ms, lambda t, k=k: f(t, k), xs)


def build(A):
    s = demo.schedule()
    demo_of = {c: i for i, c in enumerate(P.DEMO_CHANNELS) if c is not None}
    for ch in range(P.CH_N):
        mesh = M.matrix_mesh(ch)
        stack = None
        if ch in demo_of:
            i = demo_of[ch]
            # 其餘 19 個字模：釋放後整疊沿槽道重力下滑一格
            stack = A.empty(f"TRK_stack_{ch:02d}", W.mag_pose(ch, 0)[0], group="02_Magazine")
            step = W.mag_step(ch)
            L = float(np.linalg.norm(step))
            acc = W.G * (W.ES[1] - W.MU * W.ES[0])
            t0 = s["keys"][i] + demo.KEY_HOLD
            t1 = t0 + float(np.sqrt(2 * L / acc))
            xs = np.concatenate([[0, s["kbd_end"]], np.linspace(t0, t1, 9)])
            for k, c in enumerate("xyz"):
                A.drive(stack, c, "kbd", lambda t, k=k: step[k] * min(1.0, acc * max(0.0, t - t0) ** 2 / 2 / L), xs)
        for k in range(P.MAG_PER_CH):
            p, R = W.mag_pose(ch, k)
            idx = ch * P.MAG_PER_CH + k + 1
            if stack is not None and k == 0:
                i = demo_of[ch]
                parent, at = _tracks(A, P.DEMO_TEXT[i], [lambda t, i=i: W.dist_pose(i, t), lambda t, i=i: W.cam_pose(i, t)],
                                     [W.dist_knots(i), W.cam_knots(i)])
                it = A.add("MG_Matrix", mesh, at, None, parent, mat=["MatrixBrass", "InkBlack"], local=True, bevel=0, idx=idx,
                           channel=ch, letter=P.CHANNELS[ch][0], order=i)
                _drive(A, it, "kbd", lambda t, i=i: W.kbd_pose(i, t), W.kbd_knots(i), np.array([*at, 0, 0, 0]))
                A.free(it, "沿導槽、皮帶、滑槽落下，姿態由導引面與重力決定")
            else:
                A.add("MG_Matrix", mesh, p, R, stack.name if stack is not None else None, mat=["MatrixBrass", "InkBlack"],
                      local=True, bevel=0, idx=idx, channel=ch, letter=P.CHANNELS[ch][0])
    _bands(A, s)
    A.touch("MG_Matrix", "MG_Matrix", "同槽字模上下端面相接、行內字模側面相貼", 0.02)
    A.touch("MG_Matrix", "AS_SBSleeve", "間隔楔套片夾在字模之間，齊行時撐緊", 0.02)
    A.touch("MG_Matrix", "AS_SBWedge", "長楔左面撐緊相鄰字模", 0.02)
    A.touch("AS_SBWedge", "AS_SBSleeve", "長楔沿套片的斜面滑動，最低時掛在停止銷上", 0.02)
    A.touch("AS_SBWedge", "AS_SBWedge", "盒內相鄰間隔楔的厚端互相靠住", 0.02)


def _bands(A, s):
    """12 支間隔楔：0 號為示範行所用，其餘在盒內往前遞補一格。長楔沿斜面上升時同時往左移，整支兩側保持平行。"""
    slv, wdg = M.sleeve_mesh(), M.wedge_mesh()
    i = W.I_SB
    for k in range(P.BAND_N):
        if k == 0:
            c0 = np.array(W.cam_pose(i, 0.0))
            e = A.empty("TRK_SB_cam", c0[:3], group="03_Assembling")
            _drive(A, e, "cam", lambda t: W.cam_pose(i, t), W.cam_knots(i), c0)
            b = A.add("AS_SBSleeve", slv, c0[:3], None, e.name, local=True, bevel=0, idx=1)
            _drive(A, b, "kbd", lambda t: W.kbd_pose(i, t), W.kbd_knots(i), np.array([*c0[:3], 0, 0, 0]))
            A.free(b, "由盒內傾斜的掛姿擺正後自由落下")
            w = A.add("AS_SBWedge", wdg, c0[:3], None, b.name, local=True, bevel=0, idx=1)
            xs = np.unique(np.concatenate([np.arange(0, 361, 1.0), np.arange(31, 61, 0.25), np.arange(W.DROP_AT, W.DROP_AT + 4, 0.05)]))
            A.drive(w, "z", "cam", W.rise, xs)
            A.drive(w, "x", "cam", lambda c: -P.BAND_TAPER * W.rise(c), xs)
        else:
            p0 = np.array(W.sb_queue_pose(k, 0.0))
            R = g.rotm("y", p0[4])
            key = s["keys"][i]
            xs = np.concatenate([[0, s["kbd_end"]], np.linspace(key + W.SB_BACK, key + W.SB_BACK + 0.06, 13)])
            b = A.add("AS_SBSleeve", slv, p0[:3], R, None, local=True, bevel=0, idx=k + 1)
            _drive(A, b, "kbd", lambda t, k=k: W.sb_queue_pose(k, t), xs, p0)
            A.add("AS_SBWedge", wdg, p0[:3], R, b.name, local=True, bevel=0, idx=k + 1)
