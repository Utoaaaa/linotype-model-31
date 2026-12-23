"""拆解診斷：一組零件沿指定的多段路徑離開整機時，每一段撞到誰、走多遠才碰到。

blender -b build/<tag>/work.blend --python-exit-code 1 --python tools/leave.py -- "零件[+零件][@N][%零件…]:dx,dy,dz[;dx,dy,dz…]" …

零件    零件名稱（全部份數）或物件名稱（單一件），掛在它下面的零件一起走；前面加 - 表示不要帶走（例如已經先抽掉的螺絲），加 = 表示只有它自己
@N      第 1–N 組的零件當作已經拿走（組別見 linotype/whole.py），預設 0
%零件   這個零件也當作已經拿走，可以寫好幾個；只拿走它自己，掛在它下面的零件留在原處
路徑    單位吋；最後一段視為一直走到離開整機
例：    "FR_PiTubeUpper+FR_PiTubeClipUpper+-FR_PiTubeScrew@2%DI_Belt:0,-.1,-.5;1,0,0"
只列前 14 對；真正的判定以 tools/plan_whole.py -- --rank N 與 checks/bl_disassembly.py 為準。
"""
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from checks.model import Model
from linotype import explode as X, whole


def main():
    W = whole.Whole(Model(), print, skip=(2,))
    M = W.M
    rank = {n: whole.group_rank(M.items[n]) for n in W.names}
    kids = {}
    for n in M.items:
        kids.setdefault(M.items[n].parent, []).append(n)

    def grow(n):
        return {n} | {m for k in kids.get(n, []) for m in grow(k)}

    def pick(q, alone=False):
        if q[0] == "=":
            q, alone = q[1:], True
        S = {m for n in W.names if n == q or W.part[n] == q for m in ({n} if alone else grow(n))} & set(W.names)
        if not S:
            sys.exit(f"[leave] 找不到零件 {q}")
        return S

    for arg in sys.argv[sys.argv.index("--") + 1:]:
        who, legs = arg.split(":")
        who, *gone = who.split("%")
        who, _, r = who.partition("@")
        r, U = int(r or 0), set()
        for q in who.split("+"):
            U = U - pick(q[1:]) if q[0] == "-" else U | pick(q)
        rest = {n for n in W.names if rank[n] > r} - U
        for q in gone:
            rest -= pick(q, alone=True)
        L =[np.array([float(c) for c in q.split(",")]) for q in legs.split(";")]
        off = np.zeros(3)
        print(f"[leave] {arg}：{len(U)} 件要走，其餘 {len(rest)} 件")
        for i, q in enumerate(L):
            d, far = X.unit(q), float(np.linalg.norm(q)) if i + 1 < len(L) else math.inf
            hit = []
            for n in sorted(U):
                for m in W.g.blockers({n}, d, rest, off=off, limit=far, first=False):
                    w = None if off.any() else W.g.where(n, m, d)
                    hit.append((w[0] if w else math.inf, n, m, w and w[1]))
            hit.sort(key=lambda h: h[:3])
            print(f"[leave]   第 {i + 1} 段 ({d[0]:+.2f},{d[1]:+.2f},{d[2]:+.2f})×{far:.2f}：" + (f"擋住 {len(hit)} 對" if hit else "沒有東西擋"))
            for s, n, m, p in hit[:14]:
                print(f"[leave]      {n} 碰 {m}" + (f"，走 {s:.3f}，在 ({p[0]:.2f},{p[1]:.2f},{p[2]:.2f})" if p else ""))
            off = off + q


main()
