#!/usr/bin/env python3
"""把 research/raw 與 research/refimg 的下載檔列成 research/manifest.json（網址、大小、sha256）。

原始掃描檔不進版本庫；要重建研究環境時，依這份清單下載即可。
"""
import hashlib
import json
import os
import urllib.parse

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW = os.path.join(ROOT, "research", "raw")
IMG = os.path.join(ROOT, "research", "refimg", "commons")
OUT = os.path.join(ROOT, "research", "manifest.json")


SCAN = {        # research/raw/scan/<代號>：典藏編號、JP2 壓縮檔的主檔名（解開後的資料夾名稱去掉 _jp2）
    "ep31": ("ErectionProcedureForTheModel31BlueStreakLinotype", "erection-procedure-for-the-model-31-blue-streak-linotype"),
    "ep32": ("ErectionProcedureForTheModel32BlueStreakLinotype", "erection-procedure-for-the-model-32-blue-streak-linotype"),
    "ep5": ("InstructionsForErectingBlueStreakModel5Linotype", "instructions-for-erecting-blue-streak-model-5-linotype"),
    "line49": ("MLCTheLinotypeLine1949", "mlc-the-linotype-line-190-08-1-G-NN-7X-0600rgbjpg"),
    "c51a": ("LinotypePartsCatalogNo51AssemblingDistributingPt1", "linotype-catalog-51-741-51-F-QQ-7-5X-1952-assembling-distributing-5-29-30-31-32-part1of2-600dpijpg"),
    "c51b": ("LinotypePartsCatalogNo51AssemblingDistributingPt2", "linotype-catalog-51-741-51-F-QQ-7-5X-1952-assembling-distributing-5-29-30-31-32-part2of2-600dpijpg"),
    "c52": ("LinotypePartsCatalogNo52CastingAndDrivingMechanisms", "linotype-catalog-52-300dpi-jpgs"),
}


def url_for(rel):
    p = rel.split(os.sep)
    if p[0] == "lmp":
        return "https://linotype.org/OnLineDocs/LinotypeMachinePrinciples-1940/" + p[1]
    if p[0] == "gutenberg":
        return f"https://www.gutenberg.org/ebooks/{p[1]}"
    if p[0] == "archive" and len(p) >= 3:
        return f"https://archive.org/download/{p[1]}/" + urllib.parse.quote("/".join(p[2:]))
    if p[0] == "scan" and p[-1].endswith(".zip"):           # 原始掃描整包 JP2；檔名在典藏頁面的檔案清單裡
        item, name = SCAN[p[1]]
        return f"https://archive.org/download/{item}/" + urllib.parse.quote(name + "_jp2.zip")
    if p[:2] == ["web", "timing-ia"] and p[2] != "crops":   # n12.jpg＝第 12 頁影像；text_djvu.txt＝全文
        return f"https://archive.org/details/{p[2]}"
    if p[:2] == ["web", "timing-patents"]:
        return f"https://patents.google.com/patent/{os.path.splitext(p[2])[0]}/en"
    if "crops" in p:
        return "（由同資料夾的頁面影像裁切，非另外下載）"
    return ""


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def main():
    rows = []
    for base, kind in ((RAW, "raw"), (IMG, "commons")):
        for d, _, names in sorted(os.walk(base)):
            for n in sorted(names):
                if n.startswith(".") or n.endswith(".jp2"):          # .jp2 由列出的壓縮檔解開
                    continue
                path = os.path.join(d, n)
                rel = os.path.relpath(path, base)
                if rel.startswith("pages" + os.sep) or n.startswith("wp_"):        # 由 PDF 轉出的頁面影像（tools/pages.sh）、縮小的館藏照片：不是下載檔
                    continue
                url = url_for(rel) if kind == "raw" else (
                    "https://commons.wikimedia.org/wiki/File:" + urllib.parse.quote(n))
                rows.append({"file": f"{kind}/{rel}", "url": url,
                             "bytes": os.path.getsize(path), "sha256": sha(path)})
    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(rows, f, ensure_ascii=False, indent=1)
    print(len(rows), "files,", sum(r["bytes"] for r in rows) // 1_000_000, "MB; without url:",
          [r["file"] for r in rows if not r["url"]][:12])


if __name__ == "__main__":
    main()
