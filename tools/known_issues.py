#!/usr/bin/env python3
"""產生 known_issues.md：docs/known_issues_notes.md（手寫）＋ parts.csv、timing.csv 的 B／C 級清單。"""
import csv
import os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def rows(name):
    with open(os.path.join(ROOT, name), encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def main():
    parts, timing = rows("parts.csv"), rows("timing.csv")
    with open(os.path.join(ROOT, "docs", "known_issues_notes.md"), encoding="utf-8") as f:
        notes = f.read().rstrip()
    out = ["# 已知問題", "",
           "這份檔案由 `tools/known_issues.py` 產生：前三節手寫於 `docs/known_issues_notes.md`，後兩節取自 `parts.csv` 與 `timing.csv`。",
           "", notes, ""]
    n = {g: sum(r["可信度"] == g for r in parts) for g in "ABC"}
    out += ["## 四、B／C 級零件清單", "",
            f"零件表共 {len(parts)} 種：A 級 {n['A']}、B 級 {n['B']}、C 級 {n['C']}。"
            "B＝存在有資料，但形狀或尺寸由其他機型、圖面比例或照片推得；C＝沒有資料，依機構關係推定。", ""]
    for g in "CB":
        out += [f"### {g} 級零件（{n[g]} 種）", "", "| 編號 | 零件 | 尺寸 | 依據 | 搜尋紀錄 |", "|---|---|---|---|---|"]
        for r in parts:
            if r["可信度"] == g:
                note = r["來源"] + (f"。{r['備註']}" if r["備註"] else "")
                out.append(f"| {r['編號']} | {r['零件名稱']} | {r['尺寸']} | {note} | {r['搜尋紀錄'] or '—'} |")
        out.append("")
    t = {g: sum(r["可信度"] == g for r in timing) for g in "ABC"}
    out += ["## 五、時序資料等級", "",
            f"`timing.csv` 共 {len(timing)} 列：A 級 {t['A']}、B 級 {t['B']}、C 級 {t['C']}。沒有找到任何原廠角度表（搜尋紀錄 T01–T17）。", ""]
    path = os.path.join(ROOT, "known_issues.md")
    tmp = f"{path}.{os.getpid()}.tmp"           # 與 bom.py 相同：先寫暫存檔再換名
    with open(tmp, "w", encoding="utf-8") as f:
        f.write("\n".join(out))
    os.replace(tmp, path)
    print("known_issues.md：", n, t)


if __name__ == "__main__":
    main()
