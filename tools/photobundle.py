"""兩張照片聯合校正：正面照 LINE49 p.4 與右側照 EP31 Fig. 6。

執行：/Applications/Blender.app/Contents/Resources/5.3/python/bin/python3.13 tools/photobundle.py
做法：正面照相機用腳座與機高（A 級尺寸）校正；右側照相機用兩張照片都看得到的特徵點
聯合求解，再把只出現在右側照的軸心換算成機器座標（吋）。
座標：X 向操作者右方、Y 向後、Z 向上，原點在底座圓筒中心的地面。
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from photocal import FRONT, gauss_newton  # noqa: E402

Y_FR = -16.375  # 正面照的深度 0 平面＝右前腳中心

# 名稱: (正面照像素 or None, 右側照像素 or None, 先驗 (X, Y, Z), 先驗標準差)
INF = 1e3
PTS = {
    "distributor_knob": ((1261, 231.5), (876, 116), (40.8, 12.85, 72.4), (INF, 1.5, INF)),
    "intermediate_shaft": ((1243.7, 804), (515.2, 921.2), (34.0, 0, 38), (1.0, INF, INF)),
    "crank_hub": ((1201, 890), (205, 967), (30.6, 0, 34), (INF, INF, INF)),
    "kb_front_bar_right": ((1166, 1103), (124.8, 1152), (27, -25.9, 24.5), (INF, 1.0, INF)),
    "driving_pulley": (None, (846.8, 1159), (14.0, 0, 17), (2.0, INF, INF)),
    "second_elev_pivot": (None, (1013.2, 936), (12.0, 0, 29), (3.0, INF, INF)),
    "first_elev_shaft": (None, (922.8, 1328), (8.0, 0, 8), (3.0, INF, INF)),
    "motor_cap": (None, (862, 834), (22.0, 0, 38), (3.0, INF, INF)),
    "arch_front_edge_mid": ((1196, 520), (686, 520), (35.2, 6, 55), (0.7, INF, INF)),
    "kb_roll_front": (None, (376, 1082), (27.5, 0, 28), (2.0, INF, INF)),
    "kb_roll_rear": (None, (440, 1088), (27.5, 0, 28), (2.0, INF, INF)),
}
MAG_SPACING = (21.1, 0.8, 33.0)  # 右側照中四層字模庫間距 2.5 吋的像素比例（px/in, 標準差, X 平面）


def solve():
    names = list(PTS)
    n = len(names)

    def unpack(p):
        return p[:6], p[6:12], p[12:].reshape(n, 3)

    def res(p):
        c1, c2, P = unpack(p)
        out = []
        f, D, A0, u0, H, v0 = c1
        for X, d, Z, u, v, w in FRONT:
            s = f / (D + d)
            if u is not None:
                out.append((u0 + s * (X - A0) - u) / 5)
            out.append((v0 + s * (H - Z) - v) / 5)
        out.append((u0 - 760) / 60)
        f2, D2, Y0, u2, H2, v2 = c2
        for k, nm in enumerate(names):
            a, b, pr, sg = PTS[nm]
            X, Y, Z = P[k]
            if a:
                s = f / (D + (Y - Y_FR))
                out += [(u0 + s * (X - A0) - a[0]) / 5, (v0 + s * (H - Z) - a[1]) / 5]
            if b:
                s = f2 / (D2 - X)
                out += [(u2 + s * (Y - Y0) - b[0]) / 6, (v2 + s * (H2 - Z) - b[1]) / 6]
            out += [(P[k][i] - pr[i]) / sg[i] for i in range(3)]
        out.append((f2 / (D2 - MAG_SPACING[2]) - MAG_SPACING[0]) / MAG_SPACING[1])
        out += [(u2 - 555) / 150, (v2 - 730) / 150, (H2 - 45) / 15, (Y0 - 0) / 30, (D2 - 120) / 40]
        return np.array(out)

    p0 = [2437, 126.9, 1.07, 633, 47.7, 623, 1600, 110, -5, 555, 45, 760]
    for nm in names:
        p0 += list(PTS[nm][2])
    p, r = gauss_newton(res, p0, it=800)
    return names, unpack(p), r


if __name__ == "__main__":
    np.set_printoptions(precision=2, suppress=True)
    names, (c1, c2, P), r = solve()
    print("front cam  f,D,A0,u0,H,v0 =", c1)
    print("right cam  f,D,Y0,u0,H,v0 =", c2)
    print("cost", float(r @ r), "max |r|", float(np.abs(r).max()))
    for nm, q in zip(names, P):
        print(f"{nm:22s} X={q[0]:7.2f} Y={q[1]:7.2f} Z={q[2]:7.2f}")
