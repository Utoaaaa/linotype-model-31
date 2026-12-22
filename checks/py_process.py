"""製作過程檢查：各階段多角度算圖、分專業審查、連續影格審查、進度紀錄。

這些是紀錄檢查：確認該做的審查真的留下可追溯的檔案，不代表程式自己判斷了畫面好壞。

資料格式
  renders/stages/stage<N>/<視角>.jpg|png
  verification/reviews/*.json
      {"stage": 8, "round": 2, "discipline": "光影", "reviewer": "子 Agent 識別", "date": "…",
       "images": ["…"], "findings": [{"id": "…", "severity": "major|minor", "text": "…",
                                      "status": "open|fixed|rejected", "resolution": "…"}]}
  verification/frame_reviews.json
      {"renders/full_cycle.mp4": {"sha256": "…", "frames": 120, "sheets": ["…"], "unresolved": 0, "notes": "…"}}
"""
import glob
import hashlib
import json
import os
import re

STAGES = range(2, 9)
VIEWS = ("front", "back", "left", "right", "top", "iso_front", "iso_back")
DISCIPLINES = ("模型結構", "材質", "光影", "空間關係", "動畫", "真實感", "美術風格")
MIN_FRAMES = 24     # 每支影片至少看過的連續影格數


def res(value, detail=""):
    return {"value": value, "detail": detail}


def head(items, n=5):
    items = list(items)
    return "；".join(items[:n]) + (f"…等 {len(items)} 項" if len(items) > n else "")


def reviews(ctx):
    out = []
    for path in sorted(glob.glob(os.path.join(ctx["root"], "verification", "reviews", "*.json"))):
        with open(path, encoding="utf-8") as f:
            r = json.load(f)
        r["file"] = os.path.basename(path)
        out.append(r)
    return out


def check_p01(ctx):
    missing = []
    for n in STAGES:
        for v in VIEWS:
            base = os.path.join(ctx["root"], "renders", "stages", f"stage{n}", v)
            if not any(os.path.exists(base + e) and os.path.getsize(base + e) > 20_000 for e in (".jpg", ".png")):
                missing.append(f"stage{n}/{v}")
    return res(len(missing), head(missing))


def check_p02(ctx):
    """每個方向至少兩輪（找問題＋複驗），而且最後一輪是在階段 8 的成品上做的。"""
    bad, revs = [], reviews(ctx)
    for d in DISCIPLINES:
        mine = [r for r in revs if r["discipline"] == d]
        if len({(r["stage"], r["round"]) for r in mine}) < 2 or not any(r["stage"] == 8 for r in mine):
            bad.append(d)
    return res(len(bad), head(bad))


def check_p03(ctx):
    revs = reviews(ctx)
    if not revs:
        return res(None, "沒有任何審查紀錄")
    bad = []
    for r in revs:
        for f in r["findings"]:
            if f["severity"] == "major" and (f["status"] == "open" or not f.get("resolution", "").strip()):
                bad.append(f"{r['file']}:{f['id']}")
    return res(len(bad), head(bad) or f"{sum(len(r['findings']) for r in revs)} 個問題，{len(revs)} 份審查")


def check_p04(ctx):
    videos = sorted(glob.glob(os.path.join(ctx["root"], "renders", "*.mp4")))
    if not videos:
        return res(None, "還沒有影片")
    path = os.path.join(ctx["root"], "verification", "frame_reviews.json")
    data = {}
    if os.path.exists(path):
        with open(path, encoding="utf-8") as f:
            data = json.load(f)
    bad = []
    for v in videos:
        key = os.path.relpath(v, ctx["root"])
        r = data.get(key)
        with open(v, "rb") as f:
            sha = hashlib.sha256(f.read()).hexdigest()
        if not r or r.get("sha256") != sha or r.get("frames", 0) < MIN_FRAMES or r.get("unresolved", 1) != 0:
            bad.append(key)
    return res(len(bad), head(bad))


def check_p06(ctx):
    with open(os.path.join(ctx["root"], "PROGRESS.md"), encoding="utf-8") as f:
        text = f.read()
    bad = []
    for n in range(1, 9):
        m = re.search(rf"^### 階段 {n}\b.*?\n(.*?)(?=^##|\Z)", text, re.S | re.M)
        body = m.group(1) if m else ""
        if not all(re.search(rf"^- {k}：\S.{{8,}}", body, re.M) for k in ("進度", "發現的問題", "後續優化")):
            bad.append(f"階段 {n}")
    return res(len(bad), head(bad, 8))


def run(ids, ctx):
    fn = {"P01": check_p01, "P02": check_p02, "P03": check_p03, "P04": check_p04, "P06": check_p06}
    return {i: fn[i](ctx) for i in ids}
