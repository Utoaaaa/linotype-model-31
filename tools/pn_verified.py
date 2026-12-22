#!/usr/bin/env python3
"""從研究筆記的零件表收集「在頁面影像上看過」的料號，寫成 research/pn_verified.csv。

來源：research/notes/parts_0N.csv 中 verified_on_page_image 為 yes 的列，
加上 research/pn_checked.csv（主工作階段另外看頁面影像核對的料號，若檔案存在）。
parts.csv 只能填這份清單裡的料號（檢查項目 R06）。
"""
import csv
import glob
import os
import re

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "research", "pn_verified.csv")
PN = re.compile(r"\b[A-Z]{1,2}-\d{1,4}\b")
YES = {"yes", "y", "是", "true"}


def main():
    rows, seen = [], set()
    for path in sorted(glob.glob(os.path.join(ROOT, "research", "notes", "parts_0*.csv"))):
        with open(path, encoding="utf-8", newline="") as f:
            for r in csv.DictReader(f):
                if r["verified_on_page_image"].strip().lower() not in YES:
                    continue
                for pn in PN.findall(r["part_no"]):
                    if pn not in seen:
                        seen.add(pn)
                        rows.append([pn, r["name_en"].strip(), r["source"].strip(), r["models"].strip()])
    extra = os.path.join(ROOT, "research", "pn_checked.csv")
    if os.path.exists(extra):
        with open(extra, encoding="utf-8", newline="") as f:
            for r in csv.DictReader(f):
                if r["part_no"] not in seen:
                    seen.add(r["part_no"])
                    rows.append([r["part_no"], r["name_en"], r["source"], r["models"]])
    with open(OUT, "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["part_no", "name_en", "source", "models"])
        w.writerows(rows)
    print(len(rows), "個料號")
    with open(os.path.join(ROOT, "parts.csv"), encoding="utf-8", newline="") as f:
        missing = [(r["編號"], r["零件名稱"], r["原廠料號"]) for r in csv.DictReader(f)
                   if r["原廠料號"] and r["原廠料號"] not in seen]
    print("parts.csv 尚未核對的料號：", len(missing))
    for m in missing:
        print("  ", *m)


if __name__ == "__main__":
    main()
