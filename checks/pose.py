"""單一姿態下兩件之間的距離與互穿（M03、M05、M16 共用）。

距離：兩件的面各往外（往內）平移一半，恰好開始相交時的平移量；量到的是面與面的距離，平面、稜線、點接觸都適用。
"""
from functools import lru_cache

import numpy as np

from linotype import collide

from .common import MM, model

FAR = .5 / MM           # 距離超過 .5 mm 就不再細量


@lru_cache(None)
def scan_world():
    return collide.World(model())


class Pose:
    """狀態 state（可加上情境覆寫 over）下，names 這些物件的姿態。"""

    def __init__(self, state, names, over=None):
        self.W, self.s, self.over = scan_world(), state, over
        self.rt = model().fk(state, list(names), over=over)
        self.kept = {}

    def _at(self, n, d):
        """物件 n 每個面往外平移 d（吋，負＝往內）之後的 (頂點, 樹)。"""
        k = n, round(d, 9)
        if k not in self.kept:
            R, t = self.rt[n]
            v = self.W.small(n, self.s, -d, self.over) @ R.T + t
            self.kept[k] = v, collide._tree(v, self.W.solid(n).f)
        return self.kept[k]

    def meet(self, a, b, d=0.0):
        """兩件的面合計再靠近 d（吋）時是否相交。"""
        (va, ta), (vb, tb) = self._at(a, d / 2), self._at(b, d / 2)
        la, ha, lb, hb = va.min(0), va.max(0), vb.min(0), vb.max(0)
        if (la > hb).any() or (lb > ha).any():
            return False
        return self.W._hit(ta, tb, va, vb, la, ha, lb, hb)

    def gap(self, a, b, far=FAR):
        """兩件表面的距離（吋）；重疊時為負值；超過 far 回傳 far。"""
        if not self.meet(a, b, far):
            return far
        lo, hi = 0.0, far
        if self.meet(a, b, 0.0):
            lo, hi = -.004, 0.0
            while self.meet(a, b, lo) and lo > -1.0:
                lo, hi = 2 * lo, lo
        for _ in range(12):
            m = (lo + hi) / 2
            lo, hi = (lo, m) if self.meet(a, b, m) else (m, hi)
        return hi


def resolve(ref):
    """物件名稱或零件名稱 → 物件名稱的清單。"""
    M = model()
    if ref in M.items:
        return [ref]
    c = M.by_part.get(ref)
    if not c:
        raise LookupError("檔案裡沒有 " + ref)
    return list(c)


def near(pose, a, b, far=FAR):
    """兩個名稱（可為多件）之間最小的距離（吋）。"""
    return min(pose.gap(p, q, far) for p in resolve(a) for q in resolve(b))


def shifted(P0, P1):
    """兩組姿態不同的物件。"""
    return {n for n in P1 if np.abs(P1[n][0] - P0[n][0]).max() > 1e-5 or np.abs(P1[n][1] - P0[n][1]).max() > 1e-5}
