"""列出整機掃描找到的互穿零件對，可只看某幾個機構。

BP=/Applications/Blender.app/Contents/Resources/5.3/python/bin/python3.13
$BP tools/pairs.py 03 [04 …] [--file build/p2/collision.json]     兩邊任一件屬於這些機構的零件對
$BP tools/pairs.py --count                                        各機構的對數

資料由 checks/bl_collision.py（V01–V03）寫出。種類：
  未宣告＝沒有 A.touch 宣告過卻重疊（要改幾何，或真的會接觸才宣告）；過深＝宣告過但超過容許深度。
深度是三分法量到的範圍（mm）；位置是模型座標（吋）；主控值是最深那一格的 kbd 秒、cam 度、dist 秒。
同一對若牽涉兩個機構，依約定表第 5–7 節「乙方先讓」；看不出來就在回報裡寫出來。
"""
import collections
import json
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from linotype import demo  # noqa: E402

FPS = 24
OWN = {"KB": "01", "MG": "02", "AS": "03", "DL": "04", "JU": "05", "CA": "06", "TR": "07", "RE": "08", "DI": "09", "DR": "10", "FR": "11"}
LINE = ("MG_Matrix", "AS_SBSleeve", "AS_SBWedge", "TR_Slug_")        # 字模、間隔楔、鉛條：位置由中央路徑決定


def own(n):
    return "LN" if n.startswith(LINE) and not n.startswith("MG_MatrixGuard") else OWN.get(n.split("_")[0], "??")


def when(f):
    m = demo.masters((f - 1) / FPS)
    at = [f"kbd {m['kbd']:.2f}"] if m["cam"] == 0 else [f"cam {m['cam']:.1f}"] if m["dist"] == 0 else [f"dist {m['dist']:.2f}"]
    return at[0]


def main(a):
    path = a[a.index("--file") + 1] if "--file" in a else os.path.join(ROOT, "build", "collision.json")
    mods = [q for q in a if q.isdigit() or q == "LN"]
    with open(path, encoding="utf-8") as fh:
        d = json.load(fh)
    bad = {k: q for k, q in d["pairs"].items() if q["bad"]}
    if "--count" in a:
        c = collections.Counter()
        for k in bad:
            for m in {own(n) for n in k.split("|")}:
                c[m] += 1
        print(f"共 {len(bad)} 對；", "、".join(f"{m} {n}" for m, n in sorted(c.items())))
        return
    rows = []
    for k, q in bad.items():
        x, y = k.split("|")
        if mods and not {own(x), own(y)} & set(mods):
            continue
        lo, hi, at, xa, ya, f = q["worst"] or (0, 0, None, x, y, q["frames"][0])
        rows.append((lo, "未宣告" if q["bad"] == 1 else "過深", f"{lo:g}+" if hi is None else f"{lo:g}–{hi:g}", f"{xa} × {ya}",
                     "全程" if len(q["frames"]) > .9 * len(d["frames"]) else f"{min(q['frames'])}–{max(q['frames'])} 格（{len(q['frames'])}）",
                     when(f), "(" + ", ".join(f"{v:.2f}" for v in at) + ")" if at else "—"))
    for r in sorted(rows, key=lambda r: -r[0]):
        print("｜".join(r[1:]))
    print(f"{len(rows)} 對（全機 {len(bad)} 對）")


main(sys.argv[1:])
