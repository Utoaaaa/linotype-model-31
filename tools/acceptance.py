#!/usr/bin/env python3
"""產生 acceptance_report.md：驗收數據取自 verification/results.json，零件等級取自 parts.csv，
獨立審查取自 verification/reviews/，偏離與最不確定的地方取自 docs/acceptance_notes.md（手寫）。

python3 tools/acceptance.py

只抄錄實際跑過的結果：紀錄裡沒有的檢查寫「沒有執行紀錄」，不寫通過。每次 verify.py --all 之後要重新產生。
"""
import collections
import csv
import glob
import json
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
OUT = "acceptance_report.md"
FILES = ["linotype.blend", "sources.md", "parts.csv", "timing.csv", "known_issues.md", OUT, "build.py", "verify.py"]


def load(*p):
    with open(os.path.join(ROOT, *p), encoding="utf-8") as f:
        return json.load(f)


def num(v):
    if v is None:
        return "—"
    if isinstance(v, float) and not v.is_integer():
        return f"{v:.4g}"
    return str(int(v)) if isinstance(v, (int, float)) else str(v)


def cell(s):
    return str(s).replace("|", "／").replace("\n", " ")


def grades():
    with open(os.path.join(ROOT, "parts.csv"), encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))
    groups = sorted({r["所屬機構"] for r in rows}, key=lambda s: int(s.split()[0]))
    kinds, pcs = collections.Counter(), collections.Counter()
    for r in rows:
        for k in (r["所屬機構"], ""):
            kinds[k, r["可信度"]] += 1
            pcs[k, r["可信度"]] += int(r["數量"]) if r["數量"].isdigit() else 0
    out = ["## 各等級零件的數量與比例", "",
           "A＝有 Model 31 或適用全部機型的文件；B＝存在有資料，形狀或尺寸由其他機型、圖面比例或照片推得；C＝沒有資料，依機構關係推定（都附搜尋紀錄編號，見 `known_issues.md`）。",
           "", "| 機構 | A 級 | B 級 | C 級 | 合計（種） |", "|---|---|---|---|---|"]

    def line(k, name):
        n = [kinds[k, g] for g in "ABC"]
        return f"| {name} | " + " | ".join(f"{v}（{v / max(sum(n), 1):.0%}）" for v in n) + f" | {sum(n)} |"
    out += [line(k, k) for k in groups] + [line("", "**全機**")]
    p = [pcs["", g] for g in "ABC"]
    out += ["", f"以件數計（重複件各算一件）：A {p[0]}（{p[0] / sum(p):.0%}）、B {p[1]}（{p[1] / sum(p):.0%}）、C {p[2]}（{p[2] / sum(p):.0%}），共 {sum(p)} 件。", ""]
    return out


def data():
    from checks.registry import CHECKS
    try:
        rec = load("verification", "results.json")
    except OSError:
        return ["## 驗收數據", "", "還沒有執行紀錄。", ""]
    res = rec["results"]
    out = ["## 驗收數據", "",
           f"`python3 verify.py {cell(' '.join(a.replace(ROOT + os.sep, '') for a in rec['args']))}`，{rec['time']}，commit `{rec['commit']}`："
           f"通過 {rec['passed']}／{rec['total']}。" + ("" if rec["passed"] == rec["total"] else f"未通過：{'、'.join(rec['failed_ids'])}。"), "",
           "| 編號 | 條文 | 量測內容 | 實測 | 門檻 | 結果 | 說明 |", "|---|---|---|---|---|---|---|"]
    for i, clause, title, op, limit, unit, _ in CHECKS:
        r = res.get(i)
        if r is None:
            out.append(f"| {i} | {clause} | {cell(title)} | — | {op} {num(limit)} {unit} | 沒有執行紀錄 | |")
        else:
            out.append(f"| {i} | {clause} | {cell(title)} | {num(r['value'])} {unit} | {op} {num(limit)} {unit} | {'通過' if r['pass'] else '**未通過**'} | {cell(r['detail'])[:160]} |")
    return out + [""]


def reviews():
    fs = sorted(glob.glob(os.path.join(ROOT, "verification", "reviews", "*.json")))
    if not fs:
        return ["## 專業審查", "", "還沒有審查紀錄。", ""]
    out = ["## 專業審查", "", "| 階段 | 輪 | 面向 | 審查者 | 日期 | 發現 | 已處理 | 未處理的重大問題 |", "|---|---|---|---|---|---|---|---|"]
    for f in fs:
        r = load(f)
        fd = r["findings"]
        out.append(f"| {r['stage']} | {r['round']} | {r['discipline']} | {cell(r['reviewer'])} | {r['date']} | {len(fd)} | "
                   f"{sum(x['status'] != 'open' for x in fd)} | {sum(x['status'] == 'open' and x['severity'] == 'major' for x in fd)} |")
    return out + [""]


def delivered():
    out = ["## 交付檔案", "", "| 檔案 | 大小 |", "|---|---|"]
    extra = sorted(os.path.relpath(p, ROOT) for pat in ("renders/*.mp4", "renders/stills/*.png") for p in glob.glob(os.path.join(ROOT, pat)))
    for f in FILES + extra:
        p = os.path.join(ROOT, f)
        size = "本檔" if f == OUT else f"{os.path.getsize(p) / 1e6:.2f} MB" if os.path.exists(p) else "**尚未產生**"
        out.append(f"| `{f}` | {size} |")
    return out + [""]


def main():
    with open(os.path.join(ROOT, "docs", "acceptance_notes.md"), encoding="utf-8") as f:
        notes = f.read().strip()
    out = ["# 驗收報告", "",
           "這份檔案由 `tools/acceptance.py` 產生。數字抄錄自最近一次完整驗收的紀錄（`verification/results.json`），沒有執行過的檢查不會寫成通過。", ""]
    out += grades() + data() + [notes, ""] + reviews() + delivered()
    with open(os.path.join(ROOT, OUT), "w", encoding="utf-8") as f:
        f.write("\n".join(out).rstrip() + "\n")
    print(f"{OUT}：{len(out)} 行")


if __name__ == "__main__":
    main()
