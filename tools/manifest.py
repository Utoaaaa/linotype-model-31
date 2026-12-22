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


def url_for(rel):
    p = rel.split(os.sep)
    if p[0] == "lmp":
        return "https://linotype.org/OnLineDocs/LinotypeMachinePrinciples-1940/" + p[1]
    if p[0] == "gutenberg":
        return f"https://www.gutenberg.org/ebooks/{p[1]}"
    if p[0] == "archive" and len(p) >= 3:
        return f"https://archive.org/download/{p[1]}/" + urllib.parse.quote("/".join(p[2:]))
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
                if n.startswith("."):
                    continue
                path = os.path.join(d, n)
                rel = os.path.relpath(path, base)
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
