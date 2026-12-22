"""照片比對檢查（checks/py_compare.py）的自我測試：紀錄齊全時三項都是 0，每一種缺漏都要被抓到。

python3 tools/test_compare.py        不需要 Blender；紀錄檔建在暫存目錄，用完刪除。
"""
import json
import os
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from checks import py_compare as C  # noqa: E402

STAGE = {"00": 2, "09": 3, "01": 4, "02": 4, "03": 4, "04": 5, "05": 5, "06": 5, "07": 5, "08": 5, "10": 6, "11": 7}
CUR = {f"{i:02d}": f"h{i}" for i in range(1, 12)}
OK = []


def main():
    with tempfile.TemporaryDirectory() as root:
        folder = os.path.join(root, "verification", "compare")
        os.makedirs(os.path.join(folder, "img"))
        img = "verification/compare/img/x.jpg"
        with open(os.path.join(root, img), "wb") as f:
            f.write(b"0" * 30_000)
        C.digest = lambda ctx: CUR

        def rec(s, r, m, n=10, change=None, **k):
            d = {"stage": s, "round": r, "mechanism": m, "pairs": [{"photo": "p", "view": "v", "render": img}],
                 "diffs": [{"id": f"s{s}r{r}-{m}-{i}", "severity": "minor" if i else "major", "text": f"第 {s}-{r}-{m}-{i} 個差異的內容",
                            "status": "fixed", "resolution": "照照片改好尺寸"} for i in range(n)],
                 "digest": CUR if m == "00" else {m: CUR[m]}}
            d["viewed"] = {"digest": d["digest"]}
            d.update(k)
            if change:
                change(d)
            with open(os.path.join(folder, f"s{s}_r{r}_{m}.json"), "w", encoding="utf-8") as f:
                json.dump(d, f)

        def see(name, want):
            got = {k: v["value"] for k, v in C.run(["V08", "V09", "V10"], {"root": root, "blend": "", "blender": ""}).items()}
            good = all(got[k] == v for k, v in want.items())
            OK.append(good)
            print(f"{'PASS' if good else 'FAIL'}  {name}：{got}（應為 {want}）")
        see("沒有任何紀錄", {"V08": 57, "V09": None, "V10": 12})
        for m, s in STAGE.items():
            for r in (1, 2, 3):
                rec(s, r, m)
        for r in (1, 2, 3):
            rec(8, r, "00")
        see("全部齊全", {"V08": 0, "V09": 0, "V10": 0})
        rec(3, 3, "09", n=9)
        see("階段 3 第三輪只有 9 個差異", {"V08": 2, "V09": 0})
        rec(3, 3, "09", change=lambda d: d["diffs"].__setitem__(3, dict(d["diffs"][2])))
        see("同一個差異寫兩次", {"V08": 2})
        rec(3, 3, "09", change=lambda d: d["diffs"][4].update(resolution=""))
        see("已修正卻沒寫怎麼修", {"V08": 2, "V09": 0})
        rec(3, 3, "09", digest={"09": "舊"}, viewed={"digest": {"09": "舊"}})
        see("算圖之後幾何又改過", {"V10": 1})
        rec(3, 3, "09", viewed=None)
        see("重算過卻沒有看過簽名", {"V10": 1})
        rec(3, 3, "09", change=lambda d: d["pairs"][0].update(render="verification/compare/img/none.jpg"))
        see("圖檔不存在", {"V10": 1})
        rec(3, 3, "09")
        rec(5, 1, "06", change=lambda d: d["diffs"][0].update(status="accepted"))
        see("重大差異寫成接受", {"V09": 1})
        rec(5, 1, "06", change=lambda d: d["diffs"][0].update(status="open"))
        see("前面某一輪的重大差異沒有結案", {"V09": 1})
        rec(5, 1, "06")
        rec(5, 1, "06", digest={"06": "舊"})
        see("前面幾輪的圖是舊幾何（允許）", {"V08": 0, "V09": 0, "V10": 0})
    print(f"{sum(OK)}/{len(OK)} 通過")
    return 0 if all(OK) else 1


sys.exit(main())
