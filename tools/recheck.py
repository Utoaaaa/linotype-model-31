"""只重算上次整機掃描（V01–V03）找到的互穿零件對，不必再跑一次整圈掃描。

blender -b build/X/work.blend --python-exit-code 1 --python tools/recheck.py -- [--file build/collision.json] [--own 03 04 …] [--n 8]

每一對取上次最深的那一格加上最多 n 個有重疊的格，在這個 .blend 上重新判定並量深度。
只能確認「上次有問題的現在好了沒有」；新冒出來的互穿要靠整圈掃描或 tools/collide.py。
"""
import json
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "tools"))

from checks.model import Model  # noqa: E402
from linotype import collide  # noqa: E402
from pairs import own, when  # noqa: E402


def opt(a, k, d):
    return a[a.index(k) + 1] if k in a else d


def over(W, a, b, s):
    """和整圈掃描相同的判定：沒有宣告就看 .02 mm，有宣告就看有沒有超過宣告深度。"""
    d = W.decl.get(frozenset((W.part(a), W.part(b))))
    e = max(collide.EPS, (d[1] / 2 + 5e-4) / collide.MM) if d else collide.EPS
    V, T = [], []
    pose = W.A.fk(s, [a, b])
    for n in (a, b):
        R, t = pose[n]
        V.append(W.small(n, s, e) @ R.T + t)
        T.append(collide._tree(V[-1], W.solid(n).f))
    return W._hit(T[0], T[1], V[0], V[1], V[0].min(0), V[0].max(0), V[1].min(0), V[1].max(0))


def main(a):
    path = opt(a, "--file", os.path.join(ROOT, "build", "collision.json"))
    n = int(opt(a, "--n", 8))
    mods = []
    if "--own" in a:
        for q in a[a.index("--own") + 1:]:
            if q.startswith("--"):
                break
            mods.append(q)
    with open(path, encoding="utf-8") as fh:
        bad = {k: q for k, q in json.load(fh)["pairs"].items() if q["bad"]}
    M = Model()
    W = collide.World(M)
    left, gone, lost = [], [], []
    for k, q in sorted(bad.items()):
        x, y = k.split("|")
        if mods and not {own(x), own(y)} & set(mods):
            continue
        ex = {(e[0], e[1], e[2]) for e in q["ex"]}
        ex = sorted(ex, key=lambda e: e[2])
        ex = ex[::max(1, len(ex) // n)][:n]
        if q["worst"]:
            ex.insert(0, tuple(q["worst"][3:6]))
        best = None
        for p, r, f in ex:
            if p not in M.items or r not in M.items:
                continue
            s = M.at(f)
            lo, hi, at = W.depth(p, r, s)
            c = (over(W, p, r, s), lo, hi, at, p, r, f)
            if best is None or c[:2] > best[:2]:
                best = c
        if best is None:
            lost.append(k)
            continue
        no, lo, hi, at, p, r, f = best
        row = f"{p} × {r}｜{lo:g}–{hi:g} mm｜{when(f)}｜" + ("(" + ", ".join(f"{v:.2f}" for v in at) + ")" if at is not None else "—")
        (left if no else gone).append(row)
    print(f"\n已清除 {len(gone)} 對：")
    print("\n".join("  " + q for q in gone))
    if lost:
        print(f"零件已不存在（改名或拆分）{len(lost)} 對：" + "、".join(lost))
    print(f"\n還在 {len(left)} 對：")
    print("\n".join("  " + q for q in sorted(left)))
    sys.stdout.flush()


main(sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else [])
