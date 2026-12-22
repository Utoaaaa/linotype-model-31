"""由參考照片上的已知點反推相機，再把照片上的點換算成機器座標。

執行：/Applications/Blender.app/Contents/Resources/5.3/python/bin/python3.13 tools/photocal.py
座標：機器座標單位為吋，X 向操作者右方、Y 向後、Z 向上，原點在底座圓筒中心的地面。
相機模型：鏡頭朝 +Y（正面照）或 -X（右側照），垂直線保持平行（技術相機平移），
影像 x = u0 + s·(A − A0)，影像 y = v0 + s·(H − Z)，s = f /(D + 深度)。
"""
import numpy as np


def gauss_newton(res, p, it=200, lam=1e-3):
    p = np.array(p, float)
    r = res(p)
    for _ in range(it):
        J = np.zeros((len(r), len(p)))
        for k in range(len(p)):
            h = 1e-5 * max(1.0, abs(p[k]))
            q = p.copy()
            q[k] += h
            J[:, k] = (res(q) - r) / h
        A = J.T @ J
        step = np.linalg.solve(A + lam * np.diag(np.diag(A) + 1e-12), -J.T @ r)
        q = p + step
        rq = res(q)
        if rq @ rq < r @ r:
            p, r, lam = q, rq, lam * 0.4
        else:
            lam *= 3
        if np.abs(step).max() < 1e-9:
            break
    return p, r


class ShiftCam:
    """p = [f, D, A0, u0, H, v0]；D 為相機到深度 0 平面的距離。"""

    def __init__(self, p):
        self.p = p

    def s(self, d):
        return self.p[0] / (self.p[1] + d)

    def project(self, a, d, z):
        s = self.s(d)
        return self.p[3] + s * (a - self.p[2]), self.p[5] + s * (self.p[4] - z)

    def back(self, u, v, d):
        s = self.s(d)
        return self.p[2] + (u - self.p[3]) / s, self.p[4] - (v - self.p[5]) / s


# 正面照 LINE49 p.4：腳座中心（EP31 佔地圖，A 級）在照片上的像素位置
# (X, 深度 d＝FR 腳平面往後, Z, u, v, 權重)
FRONT = [
    (-13.75, 5.375, 0.0, 356, 1515, 1.0),
    (26.50, 0.000, 0.0, 1125, 1527, 1.0),
    (-14.75, 30.125, 0.0, 380, 1371, 1.0),
    (26.50, 34.750, 0.0, 1023, 1330, 1.0),
    (None, 22.5, 79.0, None, 119, 1.0),       # 機頂 79 吋（分類器支架前緣上邊）
]


def fit_front():
    def res(p):
        c = ShiftCam(p)
        out = []
        for X, d, Z, u, v, w in FRONT:
            pu, pv = c.project(X if X is not None else 0.0, d, Z)
            if u is not None:
                out.append(w * (pu - u))
            out.append(w * (pv - v))
        # u0 與 A0 只靠腳座的深度差分辨，加很弱的先驗（主點在照片中央附近）
        out.append(0.02 * (p[3] - 760))
        return np.array(out)
    p, r = gauss_newton(res, [3600, 200, 6, 760, 60, 500])
    return ShiftCam(p), r


if __name__ == "__main__":
    cam, r = fit_front()
    np.set_printoptions(precision=2, suppress=True)
    print("front cam f,D,A0,u0,H,v0 =", cam.p)
    print("residual px", r)
    for name, u, v, d in [
        ("arch left leg outer top", 716, 119, 22.5), ("arch right leg outer top", 1190, 130, 22.5),
        ("arch left leg inner", 745, 200, 22.5), ("arch right leg inner", 1168, 200, 22.5),
        ("nameplate center", 954, 143, 22.5), ("pulley nut right end", 1262, 232, 27.0),
        ("distributor shifter guide left end", 508, 190, 27.0),
        ("second elev head left", 578, 220, 27.0), ("second elev head right", 676, 220, 27.0),
        ("magazine top left", 754, 280, 24.0), ("magazine top right", 1141, 280, 24.0),
        ("magazine bottom left", 822, 530, 6.0), ("magazine bottom right", 1131, 530, 6.0),
        ("assembler cover TL", 830, 590, 2.0), ("assembler cover BR", 1160, 905, 2.0),
        ("belt upper pulley", 1115, 695, 2.0), ("belt lower pulley", 925, 818, 2.0),
        ("keyboard top-left key", 852, 1015, -2.0), ("keyboard top-right key", 1110, 1022, -2.0),
        ("keyboard bot-left key", 868, 1086, -8.0), ("keyboard bot-right key", 1143, 1080, -8.0),
        ("keyboard front bar L", 810, 1104, -9.0), ("keyboard front bar R", 1166, 1103, -9.0),
        ("vise cap left", 360, 890, 3.0), ("vise cap right", 640, 885, 3.0),
        ("slide left", 482, 760, 1.0), ("slide right", 560, 760, 1.0),
        ("slide top", 520, 752, 1.0), ("slide bottom", 520, 1118, 1.0),
        ("face plate transfer channel L", 388, 655, 4.0), ("face plate R", 757, 655, 4.0),
        ("crank handle top", 1200, 890, 0.0), ("crank handle bottom", 1197, 1010, 0.0),
        ("intermediate pulley", 1243, 800, 6.0), ("mold disk pinion", 341, 1016, 5.0),
        ("galley L", 298, 1200, -4.0), ("galley R", 628, 1175, -4.0),
        ("spaceband box", 795, 670, 4.0),
    ]:
        X, Z = cam.back(u, v, d)
        print(f"{name:38s} X={X:7.2f} Z={Z:7.2f}  (d={d})")
