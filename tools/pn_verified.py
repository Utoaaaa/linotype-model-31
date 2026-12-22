#!/usr/bin/env python3
"""收集「在頁面影像上看過」的料號，合併成 research/pn_verified.csv。

執行：python3 tools/pn_verified.py          合併並列出 parts.csv 還沒核對的料號
      python3 tools/pn_verified.py D-1857 …  只查這幾個料號有沒有核對過

來源（先列的優先）：
1. research/notes/parts_0N.csv 中 verified_on_page_image 為 yes 的列
2. research/pn_checked*.csv（之後另外看頁面影像核對的料號；新核對的一律寫在這裡）
3. 現有的 research/pn_verified.csv：已經在清單裡的列一定保留，重跑不會變少（2026-12-23 曾因此遺失 142 筆，由版本庫還原）

parts.csv 只能填這份清單裡的料號（檢查項目 R06）。
"""
import csv
import glob
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "research", "pn_verified.csv")
PN = re.compile(r"\b[A-Z]{1,2}-\d{1,4}\b")
YES = {"yes", "y", "是", "true"}
HEAD = ["part_no", "name_en", "source", "models"]


def read(path):
    with open(path, encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def main(ask):
    rows, seen = [], set()

    def put(pn, r):
        if pn not in seen:
            seen.add(pn)
            rows.append([pn, *((r[k] or "").strip() for k in HEAD[1:])])

    for path in sorted(glob.glob(os.path.join(ROOT, "research", "notes", "parts_0*.csv"))):
        for r in read(path):
            if r["verified_on_page_image"].strip().lower() in YES:
                for pn in PN.findall(r["part_no"]):
                    put(pn, r)
    for path in sorted(glob.glob(os.path.join(ROOT, "research", "pn_checked*.csv"))):
        for r in read(path):
            put(r["part_no"].strip(), r)
    n, old = len(rows), read(OUT) if os.path.exists(OUT) else []
    for r in old:
        put(r["part_no"].strip(), r)
    if ask:
        have = {r[0]: r for r in rows}
        for pn in ask:
            print(pn, "→", " | ".join(have[pn][1:]) if pn in have else "還沒核對")
        return
    with open(OUT, "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(HEAD)
        w.writerows(rows)
    print(f"{len(rows)} 個料號（只剩現有清單裡有紀錄的 {len(rows) - n} 個；新增 {len(rows) - len(old)} 個）")
    missing = [(r["編號"], r["零件名稱"], r["原廠料號"], r["來源"]) for r in read(os.path.join(ROOT, "parts.csv"))
               if r["原廠料號"] and r["原廠料號"] not in seen]
    print("parts.csv 尚未核對的料號：", len(missing))
    for m in missing:
        print("  ", *m)


if __name__ == "__main__":
    main(sys.argv[1:])
