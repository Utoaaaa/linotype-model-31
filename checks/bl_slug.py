"""鉛條字面：K15 凸字與鏡像輸入文字的重疊率、K17 熔鉛流動標明為示意、K18 凸字高度。

做法：把鉛條網格最前面的平面（字面）逐個多邊形塗成點陣，和直接由字型檔產生的字形比較；不使用建模程式的字形函數。
26 個大寫字母、四種擺法（正、左右翻、上下翻、轉 180 度）都比一次，最像的必須是輸入的那個字母，而且必須是鏡像的擺法。
"""
import os
from functools import lru_cache

import bpy
import numpy as np

from linotype import matrix
from linotype import params as P

from .bl_cycle import casting, ray, tree
from .common import MM, ROOT, first, head, model, pieces, res, runner, world

DPI = 2400                      # 點陣解析度（點／吋）
TEXT = "ETAOIN SHRDLU"          # spec.md 三：示範行
ABC = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"
FLIPS = {"正讀": lambda a: a, "左右翻": lambda a: a[:, ::-1], "上下翻": lambda a: a[::-1], "轉 180 度": lambda a: a[::-1, ::-1]}
MIRROR = ("左右翻", "上下翻")     # 鏡像的兩種擺法（差 180 度）


# ── 點陣 ─────────────────────────────────────────────────────────
def paint(polys, x0, y0, nx, ny, k):
    """把平面多邊形 [(n×2)] 塗到 ny×nx 的點陣；k 為每單位的點數，像素中心取樣，奇偶規則。"""
    out = np.zeros((ny, nx), bool)
    for q in polys:
        u, v = (q[:, 0] - x0) * k - .5, (q[:, 1] - y0) * k - .5
        a, b = max(0, int(np.ceil(v.min()))), min(ny - 1, int(np.floor(v.max())))
        for r in range(a, b + 1):
            w = np.roll(np.arange(len(q)), -1)
            on = (v <= r) != (v[w] <= r)
            if not on.any():
                continue
            i = np.nonzero(on)[0]
            xs = np.sort(u[i] + (r - v[i]) / (v[w[i]] - v[i]) * (u[w[i]] - u[i]))
            for p, s in zip(xs[::2], xs[1::2]):
                out[r, max(0, int(np.ceil(p))):max(0, int(np.floor(s)) + 1)] ^= True
    return out


def crop(a):
    r, c = np.nonzero(a.any(1))[0], np.nonzero(a.any(0))[0]
    return a[r[0]:r[-1] + 1, c[0]:c[-1] + 1] if len(r) else a[:0, :0]


@lru_cache(None)
def letter(ch):
    """字型檔裡字母 ch 的平面多邊形與外框（右＝+x、上＝+y）。"""
    f = next(p for p in matrix.FONTS if os.path.exists(p))
    cu = bpy.data.curves.new("_ref", "FONT")
    cu.font = bpy.data.fonts.load(f, check_existing=True)
    cu.body, cu.size, cu.resolution_u = ch, 1.0, 12
    ob = bpy.data.objects.new("_ref", cu)
    me = bpy.data.meshes.new_from_object(ob)
    v = np.empty(3 * len(me.vertices))
    me.vertices.foreach_get("co", v)
    v = v.reshape(-1, 3)[:, :2]
    polys = [v[list(p.vertices)] for p in me.polygons]
    bpy.data.objects.remove(ob)
    bpy.data.curves.remove(cu)
    bpy.data.meshes.remove(me)
    q = np.vstack(polys)
    return polys, q.min(0), q.max(0)


def reference(ch, shape):
    """字母 ch 塞滿 shape 外框的點陣（列由下往上，與鉛條的點陣相同）。"""
    polys, lo, hi = letter(ch)
    ny, nx = shape
    s = np.array((nx, ny)) / (hi - lo)
    return paint([(q - lo) * s for q in polys], 0, 0, nx, ny, 1.0)


def iou(a, b):
    return float((a & b).sum() / max(1, (a | b).sum()))


# ── K15 ──────────────────────────────────────────────────────────
@lru_cache(None)
def face():
    """(字面點陣, 左端 X, 下緣 Z, 字面的 Y, 每個字模的 X 範圍)。鑄造位置，由正面看：右＝+X、上＝+Z。"""
    M, s = model(), casting()
    n = first("TR_Slug")
    v = world(n, s)
    y = v[:, 1].min()
    top = [v[list(f)][:, [0, 2]] for f in M.items[n].final.f if (v[list(f)][:, 1] < y + 1e-4).all()]
    q = np.vstack(top)
    x0, z0 = q.min(0) - .01
    x1, z1 = q.max(0) + .01
    a = paint(top, x0, z0, int((x1 - x0) * DPI), int((z1 - z0) * DPI), DPI)
    span = [(float(w[:, 0].min()), float(w[:, 0].max())) for w in (world(p, s) for p in pieces())]
    return a, x0, z0, y, span


def cells():
    """每個字模寬度範圍內的字面點陣（裁到字的外框）。"""
    a, x0, _, _, span = face()
    return [crop(a[:, max(0, int((p - x0) * DPI)):max(0, int((q - x0) * DPI))]) for p, q in span]


def k15():
    want = TEXT.replace(" ", "")
    got, low, bad = [], 1.0, []
    for i, c in enumerate(cells()):
        if min(c.shape) < 20:
            bad.append(f"第 {i + 1} 個字模的位置沒有字")
            got.append("·")
            continue
        q = [(iou(f(c), reference(ch, c.shape)), ch, k) for ch in ABC for k, f in FLIPS.items()]
        s, ch, k = max(q)
        mir = max(e for e, h, t in q if h == want[i] and t == "上下翻")      # 由正面看：文字方向往右、字頂朝下
        got.append(ch)
        low = min(low, mir)
        if ch != want[i]:
            bad.append(f"第 {i + 1} 字讀成 {ch}（應為 {want[i]}）")
        elif s - mir > .004:                                               # 左右對稱的字母兩種擺法一樣像，差距在取樣誤差內
            bad.append(f"第 {i + 1} 字 {ch} 的擺法是{k}，不是鏡像")
    # 有沒有多餘的字面：所有字的點數總和要等於整條的點數
    a = face()[0]
    extra = int(a.sum()) - sum(int(c.sum()) for c in cells())
    if abs(extra) > .002 * a.sum():
        bad.append(f"字模範圍外還有 {extra} 點字面")
    name = "".join(got[:6]) + " " + "".join(got[6:])
    if bad:
        return res(0.0, head(bad) + f"；讀到「{name}」")
    return res(round(low, 4), f"由字面點陣讀回「{name}」，全部是鏡像（字頂朝下）；12 個字與字型輪廓的重疊率最低 {low:.4f}")


# ── K18 ──────────────────────────────────────────────────────────
def k18():
    """在每個字的外框內、沒有字面的地方，由正面往後打射線量到字肩的深度，取最小值。"""
    s = casting()
    wall = tree(["TR_Slug"], s)
    a, x0, z0, y, span = face()
    low, n = 9.0, 0
    for p, q in span:
        b = a[:, max(0, int((p - x0) * DPI)):max(0, int((q - x0) * DPI))]
        r, c = np.nonzero(b.any(1))[0], np.nonzero(b.any(0))[0]
        if not len(r):
            continue
        for i in range(r[0], r[-1] + 1, 8):
            for j in range(c[0], c[-1] + 1, 8):
                w = b[max(0, i - 2):i + 3, max(0, j - 2):j + 3]
                if w.any():                                 # 離字的邊緣至少 2 點，避免打在側壁上
                    continue
                d = ray(wall, (p + (j + .5) / DPI, y - .5, z0 + (i + .5) / DPI), (0, 1, 0))
                if d is None:
                    continue
                n += 1
                low = min(low, d - .5)
    if not n:
        return res(None, "量不到字肩")
    return res(low * MM, f"{n} 個取樣點，字面高出字肩最少 {low * MM:.3f} mm（字模凹字深 {P.MAT_CHAR_DEPTH * MM:.3f} mm）")


# ── K17 ──────────────────────────────────────────────────────────
def k17():
    said = [k for k in bpy.context.scene.keys() if isinstance(bpy.context.scene[k], str) and "熔鉛" in bpy.context.scene[k] and "示意" in bpy.context.scene[k]]
    said = said or [k for sc in bpy.data.scenes for k in sc.keys() if isinstance(sc[k], str) and "熔鉛" in sc[k] and "示意" in sc[k]]
    with open(os.path.join(ROOT, "known_issues.md"), encoding="utf-8") as f:
        doc = [ln.strip() for ln in f if "熔鉛" in ln and "示意" in ln]
    return res(bool(said) + bool(doc), f"場景屬性：{'、'.join(said) or '沒有'}；known_issues.md：{(doc or ['沒有'])[0][:60]}")


run = runner({"K15": k15, "K17": k17, "K18": k18})
