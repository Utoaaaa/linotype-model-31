"""干涉檢查核心：驗收（checks/bl_collision.py、bl_disassembly.py）與設計工具（tools/collide.py）共用。

方法
- 每個網格先把所有面往內縮 e（預設 .01 mm，兩件合計 .02 mm＝登錄表的接觸容許值），
  縮完仍相交的零件對，就是重疊超過 .02 mm 的真正互穿；單純貼合不會被誤報。
- 相交用 Blender BVHTree 的三角形對三角形測試；一件完全包在另一件實體內時，用射線奇偶數判斷。
- 深度：逐級加大內縮量再測，直到不再相交，得到深度的上下界。內縮量不超過當地材料厚度的 .45 倍，
  薄處才不會翻面（字模筆畫之間的材料只有約 .1 mm）。
- 彼此沒有相對運動的零件對只算一次；其餘每個取樣姿態都算。
"""
import math

import bpy
import numpy as np
from mathutils import Vector
from mathutils.bvhtree import BVHTree

MM = 25.4
EPS = 0.01 / MM
LEVELS = [0.01, 0.025, 0.05, 0.10, 0.15, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0]      # 單側內縮量（mm）


def _tess(v, poly):
    """五邊以上的面與凹四邊形先依未變形的形狀切成三角形，其餘照舊。

    布林運算會留下上百邊、帶搭橋邊的凹多邊形；若等內縮之後才切，搭橋處稍微錯開就會切錯，把凹字、孔口蓋住。
    """
    ln = np.fromiter(map(len, poly), np.int64, len(poly))
    cut, k = ln > 4, np.flatnonzero(ln == 4)
    if len(k):                          # 四邊形一次算完：任一角的外積和總法向相反就是凹的
        q = v[np.array([poly[i] for i in k.tolist()])]
        r = np.roll(q, -1, 1)
        c = np.cross(r - q, np.roll(q, -2, 1) - r)
        cut[k] = (np.matmul(c, c.sum(1)[:, :, None])[:, :, 0] < 0).any(1)
    if not cut.any():
        return poly
    big, keep = [], []
    for p, b in zip(poly, cut.tolist()):
        (big if b else keep).append(p)
    me = bpy.data.meshes.new("_tess")
    me.from_pydata(v.tolist(), [], big)
    me.calc_loop_triangles()
    t = np.empty(3 * len(me.loop_triangles), np.int32)
    me.loop_triangles.foreach_get("vertices", t)
    bpy.data.meshes.remove(me)
    return keep + [tuple(q) for q in t.reshape(-1, 3).tolist()]


class Solid:
    """單一網格（局部座標、吋）與其內縮版本。"""

    def __init__(self, mesh):
        poly = [tuple(int(i) for i in p) for p in mesh.f]
        self.nv, self.T = len(mesh.v), None
        idx = np.fromiter((i for p in poly for i in p), np.int64)
        ln = np.fromiter((len(p) for p in poly), np.int64)
        self._loops(idx, ln)
        self.f = _tess(np.asarray(mesh.v, float), poly)         # 建樹用的面；法向仍由原本的多邊形算

    def _loops(self, idx, ln):
        self.idx, self.ln = idx, ln
        st = np.concatenate([[0], np.cumsum(ln)[:-1]])
        self.face = np.repeat(np.arange(len(ln)), ln)
        pos = np.arange(len(idx)) - st[self.face]
        self.nxt = idx[st[self.face] + (pos + 1) % ln[self.face]]
        self.prv = idx[st[self.face] + (pos - 1) % ln[self.face]]

    def shrink(self, v, e):
        """每個面往內移 e 的近似：沿角度加權法向移動，並依最偏的相鄰面放大。"""
        a, b, c = v[self.prv], v[self.idx], v[self.nxt]
        cr = np.cross(v[self.idx], v[self.nxt])
        fn = np.zeros((len(self.ln), 3))
        np.add.at(fn, self.face, cr)
        fn /= np.maximum(np.linalg.norm(fn, axis=1, keepdims=True), 1e-30)
        p, q = a - b, c - b
        cosang = np.sum(p * q, 1) / np.maximum(np.linalg.norm(p, axis=1) * np.linalg.norm(q, axis=1), 1e-30)
        w = np.arccos(np.clip(cosang, -1, 1))[:, None]
        n = np.zeros_like(v)
        np.add.at(n, self.idx, fn[self.face] * w)
        n /= np.maximum(np.linalg.norm(n, axis=1, keepdims=True), 1e-30)
        d = np.sum(fn[self.face] * n[self.idx], 1)
        lo = np.full(len(v), 1.0)
        np.minimum.at(lo, self.idx, d)
        s = e / np.clip(lo, 0.25, 1.0)
        if e > EPS * 1.001:         # 縮得比較多時，不可超過當地材料厚度的一半，否則薄處會翻面，變成假的交集
            s = np.minimum(s, .45 * self.thick(v, n))
        return v - n * s[:, None]

    def thick(self, v, n):
        """每個頂點沿內法向到對面的距離（材料厚度）；量不到的當作無限厚。變形件只量第一次。"""
        if self.T is None:
            t = _tree(v, self.f)
            T = np.full(len(v), np.inf)
            for i, (p, q) in enumerate(zip(v, -n)):
                hit = t.ray_cast(Vector(p + q * 2 * _STEP), Vector(q))
                if hit[0] is not None and hit[1].dot(Vector(q)) > 0:       # 由裡往外穿出才是厚度；由外往內表示起點不在材料裡
                    T[i] = hit[3] + 2 * _STEP
            self.T = T
        return self.T


def _tree(v, f):
    return BVHTree.FromPolygons(v.tolist(), f, all_triangles=False, epsilon=0.0)


_DIRS = [Vector(d).normalized() for d in ((.5773, .5211, .6286), (-.4142, .7321, .5412), (.2217, -.6413, .7346),
                                          (-.6123, -.3310, -.7181), (.8112, .1034, -.5751))]


_STEP = 1e-4        # 射線穿過一個面之後的前進量（吋）；BVHTree 以 float32 儲存，座標 80 吋時間距 7.6e-6，太小會重複命中同一面


def _inside(tree, p):
    """奇偶數射線：p 是否在封閉網格內。五個方向表決，避免射線擦過邊線時誤判。"""
    votes = 0
    for d in _DIRS:
        o, n = Vector(p), 0
        for _ in range(200):
            hit = tree.ray_cast(o, d)
            if hit[0] is None:
                break
            n += 1
            o = hit[0] + d * _STEP
        votes += n % 2
    return votes >= 3


class World:
    def __init__(self, A, names=None):
        self.A = A
        self.names = [n for n, it in A.items.items() if not it.empty and it.final is not None
                      and (names is None or n in names)]
        self.body = A.bodies()
        self._solid, self._small = {}, {}
        self.decl = {}
        for a, b, why, dep in A.contacts:
            self.decl[frozenset((a, b))] = (why, dep)

    def part(self, n):
        return self.A.items[n].part or n

    def solid(self, n):
        m = self.A.items[n].final
        s = self._solid.get(id(m))
        if s is None:
            s = self._solid[id(m)] = Solid(m)
        return s

    def small(self, n, state, e=EPS, over=None):
        """內縮 e 後的局部頂點。over：情境覆寫，形狀鍵的值也要跟著換。"""
        it = self.A.items[n]
        if it.keys:
            return self.solid(n).shrink(self.A.verts(n, state, over) if over else self.A.verts(n, state), e)
        k = (id(it.final), round(e, 9))
        v = self._small.get(k)
        if v is None:
            v = self.solid(n).shrink(it.final.v, e)
            if e == EPS:
                self._small[k] = v
        return v

    def _pairs(self, lo, hi, idx, only):
        """包圍盒相交的配對（掃掠線）；only：至少一方在集合內。"""
        order = idx[np.argsort(lo[idx, 0], kind="stable")]
        x0 = lo[order, 0]
        for i, a in enumerate(order):
            j = int(np.searchsorted(x0, hi[a, 0], "right"))
            c = order[i + 1:j]
            if len(c) == 0:
                continue
            ok = np.all(lo[c] <= hi[a], axis=1) & np.all(hi[c] >= lo[a], axis=1)
            if only is not None and not only[a]:
                ok &= only[c]
            for b in c[ok]:
                yield (a, b) if a < b else (b, a)

    def scan(self, states, focus=None, progress=None, over=None):
        """states：[(標籤, {master: 值})]。focus：只查這些物件對全部。回傳 {(a, b): [標籤…]}。"""
        A, names = self.A, self.names
        bod = [self.body[n] for n in names]
        fo = None if focus is None else np.array([n in focus for n in names])
        hits, done = {}, {}
        static_tree = {}
        for si, (label, st) in enumerate(states):
            pose = A.fk(st, over=over)
            V, lo, hi = [None] * len(names), np.empty((len(names), 3)), np.empty((len(names), 3))
            vis = np.array([not A.hidden(n, st) for n in names])
            for i, n in enumerate(names):
                R, t = pose[n]
                v = self.small(n, st, over=over) @ R.T + t
                V[i] = v
                lo[i], hi[i] = v.min(0), v.max(0)
            trees = {}

            def tree(i):
                if bod[i] == "GROUND":
                    if i not in static_tree:
                        static_tree[i] = _tree(V[i], self.solid(names[i]).f)
                    return static_tree[i]
                if i not in trees:
                    trees[i] = _tree(V[i], self.solid(names[i]).f)
                return trees[i]
            for a, b in self._pairs(lo, hi, np.nonzero(vis)[0], fo):
                key = (names[a], names[b])
                same = bod[a] == bod[b]
                if same and key in done:
                    if done[key]:
                        hits[key].append(label)
                    continue
                r = self._hit(tree(a), tree(b), V[a], V[b], lo[a], hi[a], lo[b], hi[b])
                if same:
                    done[key] = r
                if r:
                    hits.setdefault(key, []).append(label)
            if progress:
                progress(si, label, len(hits))
        return hits

    @staticmethod
    def _hit(ta, tb, va, vb, la, ha, lb, hb):
        if ta.overlap(tb):
            return True
        if np.all(la >= lb) and np.all(ha <= hb) and _inside(tb, va[0]):
            return True
        return bool(np.all(lb >= la) and np.all(hb <= ha) and _inside(ta, vb[0]))

    def depth(self, a, b, state, over=None):
        """重疊深度的區間（mm）與大略位置（吋）。"""
        pose = self.A.fk(state, [a, b], over=over)
        prev, where = 0.0, None
        for e in LEVELS:
            t, V = [], []
            for n in (a, b):
                R, q = pose[n]
                v = self.small(n, state, e / MM, over) @ R.T + q
                V.append(v)
                t.append(_tree(v, self.solid(n).f))
            ov = t[0].overlap(t[1])
            if not ov:
                (la, ha), (lb, hb) = ((v.min(0), v.max(0)) for v in V)
                if not self._hit(t[0], t[1], V[0], V[1], la, ha, lb, hb):
                    return prev, 2 * e, where
            elif where is None:
                f = self.solid(a).f
                where = np.mean([V[0][list(f[i])].mean(0) for i, _ in ov[:400]], axis=0)
            prev = 2 * e
        return prev, math.inf, where

    def judge(self, a, b, lo_mm):
        """回傳 'ok'／'declared'／'BAD' 與理由。"""
        d = self.decl.get(frozenset((self.part(a), self.part(b))))
        if d and lo_mm <= d[1] + 1e-9:
            return "declared", d[0]
        return "BAD", (f"超過宣告深度 {d[1]} mm：{d[0]}" if d else "")

    def report(self, states, hits, limit=80):
        """逐對量深度，回傳列（零件對合併）。"""
        lut = dict(states)
        rows = {}
        for (a, b), labs in hits.items():
            pick = labs if len(labs) <= 3 else [labs[0], labs[len(labs) // 2], labs[-1]]
            best = max((self.depth(a, b, lut[q]) + (q,) for q in pick), key=lambda r: r[0])
            verdict, why = self.judge(a, b, best[0])
            k = (self.part(a), self.part(b), verdict)
            r = rows.setdefault(k, dict(n=0, lo=0.0, hi=0.0, at=None, where=None, labs=set(), why=why, ex=(a, b)))
            r["n"] += 1
            r["labs"].update(labs)
            if best[0] >= r["lo"]:
                r.update(lo=best[0], hi=best[1], where=best[2], at=best[3], ex=(a, b))
        out = sorted(rows.items(), key=lambda kv: (kv[0][2] != "BAD", -kv[1]["lo"]))
        return out[:limit] if limit else out
