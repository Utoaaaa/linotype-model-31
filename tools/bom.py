#!/usr/bin/env python3
"""把 bom/*.csv（各機構手寫的零件表）合併成 parts.csv。

- 檔名決定所屬機構與 Collection 名稱（01_Keyboard … 11_FrameCovers）。
- 編號為「機構兩碼-流水號」，順序與原檔相同。
- 只做合併與基本檢查，不改內容；內容錯誤要回原檔修。
"""
import csv
import glob
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC = os.path.join(ROOT, "bom")
OUT = os.path.join(ROOT, "parts.csv")

MECHANISM = {
    "01_Keyboard": "1 鍵盤",
    "02_Magazine": "2 字模庫與擒縱",
    "03_Assembling": "3 組字",
    "04_Delivery": "4 傳送與第一升降臂",
    "05_Justification": "5 夾口與齊行",
    "06_Casting": "6 鑄造",
    "07_EjectionTrim": "7 推出與修整",
    "08_Recovery": "8 回收（移轉與第二升降臂）",
    "09_Distributor": "9 分類",
    "10_Drive": "10 動力與控制",
    "11_FrameCovers": "11 機架與外殼",
}
HEAD_IN = ["物件名稱", "零件名稱", "原廠料號", "數量", "尺寸", "父零件", "運動方式", "材質", "來源", "可信度", "搜尋紀錄", "備註"]
HEAD_OUT = ["編號", "零件名稱", "物件名稱", "原廠料號", "所屬機構", "數量", "尺寸", "父零件", "運動方式", "材質", "來源", "可信度",
            "搜尋紀錄", "備註"]


def load():
    rows, errors = [], []
    names = {}
    for path in sorted(glob.glob(os.path.join(SRC, "*.csv"))):
        key = os.path.splitext(os.path.basename(path))[0]
        with open(path, encoding="utf-8", newline="") as f:
            rd = csv.reader(f)
            head = next(rd)
            if head != HEAD_IN:
                errors.append(f"{key}: 欄位名稱不符 {head}")
                continue
            for n, rec in enumerate(rd, 1):
                if len(rec) != len(HEAD_IN):
                    errors.append(f"{key}:{n + 1} 欄數 {len(rec)}（{rec[:2]}）")
                    continue
                r = dict(zip(HEAD_IN, (c.strip() for c in rec)))
                r["編號"] = f"{key[:2]}-{n:03d}"
                r["所屬機構"] = MECHANISM[key]
                if r["物件名稱"] in names:
                    errors.append(f"{key}:{n + 1} 物件名稱重複 {r['物件名稱']}")
                names[r["物件名稱"]] = r["編號"]
                rows.append(r)
    for r in rows:
        if r["父零件"] and r["父零件"] not in names:
            errors.append(f"{r['編號']} {r['物件名稱']}：父零件 {r['父零件']} 不存在")
    return rows, errors


def main():
    rows, errors = load()
    if errors:
        print("\n".join(errors))
        return 1
    tmp = f"{OUT}.{os.getpid()}.tmp"            # 先寫暫存檔再換名：多個行程同時執行也不會讀到半個檔案
    with open(tmp, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, HEAD_OUT, lineterminator="\n")
        w.writeheader()
        w.writerows({k: r[k] for k in HEAD_OUT} for r in rows)
    os.replace(tmp, OUT)
    grades = {g: sum(r["可信度"] == g for r in rows) for g in "ABC"}
    print(len(rows), "列；", grades, "；總件數", sum(int(r["數量"]) for r in rows))
    return 0


if __name__ == "__main__":
    code = main()
    if code == 0:
        import known_issues                     # known_issues.md 列出全部 B、C 級零件：零件表一改就跟著重產，兩邊才不會脫節

        known_issues.main()
    sys.exit(code)
