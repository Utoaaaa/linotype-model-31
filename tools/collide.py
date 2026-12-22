"""設計階段的干涉檢查。

blender -b --factory-startup --python-exit-code 1 --python tools/collide.py -- --only 11,06,LN --focus 06 --own 06 \
        --cam 0:360:15 [--kbd 0:8.5:0.25] [--dist 0:12:0.5] [--drive 0:2:0.1] [--nopx]

--only   要建立的模組（省略＝全部已存在的模組）
--own    自己負責的機構；其他機構建立失敗時略過，不中斷
--focus  只檢查這些機構的零件對全部零件（機構編號，或零件名稱開頭；逗號分隔）
--cam    主凸輪角取樣 起:訖:間隔；--kbd／--dist／--drive 同理。各軸分開掃，其餘主控依示範流程自動帶入
         （掃 cam 時 kbd 在終點；掃 dist 時 cam＝360；drive 一律對上相位）
--fix    不照示範流程時的固定值，例：--fix cam=125,kbd=9
--nopx   不含代塊（PX_ 開頭的包絡體只供參考，與它相交列在最後一段）
輸出：互穿的零件對、深度區間（mm）、發生的取樣、大略位置（吋）。沒有未宣告互穿時結束碼 0，否則 3。
"""
import os
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)


def span(s):
    a = [float(v) for v in s.split(":")]
    if len(a) == 1:
        return a
    n = int(round((a[1] - a[0]) / a[2]))
    return [a[0] + a[2] * i for i in range(n + 1)]


def main():
    import build
    from linotype import collide, demo, scene
    o = build.options(sys.argv)
    scene.reset()
    A = build.assemble(build.lists(o, "only"), own=build.lists(o, "own"))
    W = collide.World(A, proxies=not o.get("nopx"))
    fix = {}
    for kv in (o.get("fix") or "").split(","):
        if kv:
            k, v = kv.split("=")
            fix[k] = float(v)
    states = [("rest", dict(fix))]
    for ms in ("kbd", "cam", "dist", "drive"):
        if o.get(ms):
            states += [(f"{ms}={v:g}", {**demo.state(ms, v), **fix}) for v in span(o[ms])]
    focus = None
    if o.get("focus"):
        fs = o["focus"].split(",")
        focus = {n for n, it in A.items.items() if it.group[:2] in fs or any(it.name.startswith(f) for f in fs if not f.isdigit())}
        if not focus:
            raise SystemExit("--focus 沒有符合的物件")
    t = time.time()
    hits = W.scan(states, focus)
    rows = W.report(states, hits, limit=0)
    bad = [r for r in rows if r[0][2] == "BAD" and not (r[0][0].startswith("PX_") or r[0][1].startswith("PX_"))]
    px = [r for r in rows if r[0][2] == "BAD" and r not in bad]
    dec = [r for r in rows if r[0][2] == "declared"]

    def show(title, rs, lim=60):
        print(f"\n== {title}：{len(rs)} 對")
        for (a, b, _), r in rs[:lim]:
            w = "" if r["where"] is None else " @(%.2f, %.2f, %.2f)" % tuple(r["where"])
            labs = sorted(r["labs"], key=lambda s: (s.split("=")[0], float(s.split("=")[1]) if "=" in s else 0))
            print(f"  {a} × {b}  {r['lo']:.2f}–{r['hi']:.2f} mm{w}  x{r['n']}  最深 {r['at']}；{len(labs)} 個取樣 {labs[0]}…{labs[-1]}"
                  + (f"  例：{r['ex'][0]} × {r['ex'][1]}" if r["n"] > 1 else "") + (f"  [{r['why']}]" if r["why"] else ""))
    show("未宣告的互穿", bad)
    show("與代塊相交（僅供參考）", px, 25)
    show("已宣告的接觸", dec, 25)
    if A.failed:
        print("[collide] 沒有納入（建立失敗）：", *A.failed)
    print(f"[collide] {len(W.names)} 件 × {len(states)} 個姿態，{time.time() - t:.1f} s；未宣告互穿 {len(bad)} 對")
    sys.stdout.flush()
    if bad:
        os._exit(3)


main()
