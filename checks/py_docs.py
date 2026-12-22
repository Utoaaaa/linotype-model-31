"""文件檢查：sources.md、parts.csv、timing.csv、known_issues.md、驗收報告。只用標準函式庫。"""
import csv
import os
import re

PARTS_HEAD = ["編號", "零件名稱", "物件名稱", "原廠料號", "所屬機構", "數量", "尺寸", "父零件", "運動方式", "材質", "來源", "可信度",
              "搜尋紀錄", "備註"]
# 父零件可以空白：機架根件、自由件、皮帶
PARTS_REQUIRED = ["編號", "零件名稱", "物件名稱", "所屬機構", "數量", "尺寸", "運動方式", "材質", "來源", "可信度"]
TIMING_HEAD = ["變數", "動作", "凸輪", "主控", "起始", "結束", "起始值", "結束值", "單位", "類型", "運動規律", "來源", "可信度",
               "搜尋紀錄", "備註"]
TIMING_REQUIRED = ["變數", "動作", "主控", "起始", "結束", "起始值", "結束值", "單位", "類型", "運動規律", "來源", "可信度"]
REPORT = "acceptance_report.md"


def read(ctx, name):
    path = os.path.join(ctx["root"], name)
    if not os.path.exists(path):
        return None
    with open(path, encoding="utf-8") as f:
        return f.read()


def table(ctx, name):
    path = os.path.join(ctx["root"], name)
    if not os.path.exists(path):
        return None, []
    with open(path, encoding="utf-8", newline="") as f:
        rd = csv.DictReader(f)
        rows = list(rd)
        return rd.fieldnames, rows


def res(value, detail=""):
    return {"value": value, "detail": detail}


def head(items, n=4):
    items = list(items)
    return "；".join(str(i) for i in items[:n]) + (f"…等 {len(items)} 項" if len(items) > n else "")


def sources(ctx):
    """來源表（## 二）的資料列：編號、資料、連結、適用機型、頁碼圖號。"""
    text = read(ctx, "sources.md")
    if text is None:
        return None
    m = re.search(r"^## 二.*?$(.*?)^## ", text, re.S | re.M)
    rows = []
    for ln in (m.group(1) if m else "").splitlines():
        cells = [c.strip() for c in ln.strip().strip("|").split("|")]
        if not ln.startswith("|") or len(cells) < 5 or cells[0] in ("編號", "") or set(cells[0]) <= set("-: "):
            continue
        rows.append(cells)
    return rows


def search_ids(ctx):
    text = read(ctx, "research/search_log.md") or ""
    return set(re.findall(r"^\| ([ST]\d{2,3}) \|", text, re.M))


def split_ids(cell):
    return [i for i in re.split(r"[；;、,\s]+", cell) if i]


def check_r01(ctx):
    rows = sources(ctx)
    return res(None, "沒有 sources.md") if rows is None else res(len(rows))


def check_r02(ctx):
    rows = sources(ctx)
    if not rows:
        return res(None, "讀不到來源表")
    bad = [r[0] for r in rows if "http" not in r[2] or not r[3] or not r[4]]
    return res(len(bad), head(bad))


def check_r03(ctx):
    fields, rows = table(ctx, "parts.csv")
    return res(None, "沒有 parts.csv") if fields is None else res(len(rows))


def check_r04(ctx):
    fields, rows = table(ctx, "parts.csv")
    if fields != PARTS_HEAD:
        return res(None, f"欄位名稱不符：{fields}")
    ids = {r["物件名稱"] for r in rows}
    bad = []
    for r in rows:
        why = [k for k in PARTS_REQUIRED if not (r[k] or "").strip()]
        if r["可信度"] not in ("A", "B", "C"):
            why.append("可信度")
        if not re.fullmatch(r"[1-9]\d*", r["數量"] or ""):
            why.append("數量")
        if r["父零件"] and r["父零件"] not in ids:
            why.append("父零件不存在")
        if not re.fullmatch(r"[A-Z]{2}_[A-Za-z0-9]+", r["物件名稱"] or ""):
            why.append("物件名稱")
        if None in r or None in r.values():
            why.append("欄數")
        if why:
            bad.append(f"{r['編號']}（{'、'.join(why)}）")
    if len(ids) != len(rows):
        bad.append("物件名稱重複")
    # 父子關係不可成環
    parent = {r["物件名稱"]: r["父零件"] for r in rows}
    for name in parent:
        seen, cur = set(), name
        while cur:
            if cur in seen:
                bad.append(f"{name} 父子成環")
                break
            seen.add(cur)
            cur = parent.get(cur, "")
    return res(len(bad), head(bad))


def check_r05(ctx):
    known = search_ids(ctx)
    bad = []
    for name in ("parts.csv", "timing.csv"):
        fields, rows = table(ctx, name)
        if fields is None:
            return res(None, f"沒有 {name}")
        for n, r in enumerate(rows, 2):
            ids = split_ids(r["搜尋紀錄"] or "")
            if any(i not in known for i in ids) or (r["可信度"] == "C" and not ids):
                bad.append(f"{name}:{n}")
    return res(len(bad), head(bad))


def check_r06(ctx):
    _, rows = table(ctx, "parts.csv")
    fields, ver = table(ctx, "research/pn_verified.csv")
    if fields is None or not rows:
        return res(None, "沒有 pn_verified.csv 或 parts.csv")
    ok = {r["part_no"] for r in ver}
    bad = [f"{r['編號']} {r['原廠料號']}" for r in rows if r["原廠料號"] and r["原廠料號"] not in ok]
    return res(len(bad), head(bad))


def check_r07(ctx):
    """欄位齊全；cam_deg 變數的區段必須首尾相接鋪滿 0–360，且數值連續。

    一圈的終值要等於起值；凸輪軸停在 0 度時由別的主控改變狀態的變數（離合器），備註寫明「由 X 接回」，
    此時改查 X 的起值＝終值、X 的終值＝起值，整個循環一樣要閉合。
    """
    fields, rows = table(ctx, "timing.csv")
    if fields != TIMING_HEAD:
        return res(None, f"欄位名稱不符：{fields}")
    bad, tracks, other, back = [], {}, {}, {}
    for n, r in enumerate(rows, 2):
        why = [k for k in TIMING_REQUIRED if not (r[k] or "").strip()]
        if r["可信度"] not in ("A", "B", "C"):
            why.append("可信度")
        try:
            a, b, va, vb = (float(r[k]) for k in ("起始", "結束", "起始值", "結束值"))
        except (TypeError, ValueError):
            bad.append(f"{n}（數值）")
            continue
        if not a < b:
            why.append("起訖順序")
        if r["類型"] == "停留" and va != vb:
            why.append("停留區間數值不同")
        if r["主控"] == "cam_deg":
            if not (0 <= a < b <= 360):
                why.append("角度範圍")
            if not re.fullmatch(r"10|[1-9]", r["凸輪"] or ""):
                why.append("凸輪編號")
            tracks.setdefault(r["變數"], []).append((a, b, va, vb, r["單位"], n))
            m = re.search(r"由 (\w+) 接回", r["備註"] or "")
            if m:
                back[r["變數"]] = m.group(1)
        else:
            other.setdefault(r["變數"], []).append((a, b, va, vb))
        if why:
            bad.append(f"{n}（{'、'.join(why)}）")
    for name, seg in tracks.items():
        seg.sort()
        if seg[0][0] != 0 or seg[-1][1] != 360:
            bad.append(f"{name} 沒有鋪滿 0–360")
        for p, q in zip(seg, seg[1:]):
            if p[1] != q[0]:
                bad.append(f"{name} 在 {p[1]}–{q[0]} 度不連續")
            if p[3] != q[2]:
                bad.append(f"{name} 在 {q[0]} 度數值跳動 {p[3]}→{q[2]}")
        turn = 360 if seg[0][4] == "deg" else 0
        if name in back:
            q = sorted(other.get(back[name], []))
            if not q or (q[0][2], q[-1][3]) != (seg[-1][3], seg[0][2]):
                bad.append(f"{name} 沒有由 {back[name]} 接回起值")
        elif abs(seg[-1][3] - seg[0][2]) not in (0, turn):
            bad.append(f"{name} 循環首尾不相接")
    return res(len(bad), head(bad) or f"{len(rows)} 列、{len(tracks)} 個凸輪變數")


def check_o06(ctx):
    _, rows = table(ctx, "parts.csv")
    text = read(ctx, "known_issues.md")
    if text is None or not rows:
        return res(None, "沒有 known_issues.md 或 parts.csv")
    listed = set(re.findall(r"\b\d{2}-\d{3}\b", text))
    bad = [r["編號"] for r in rows if r["可信度"] in "BC" and r["編號"] not in listed]
    return res(len(bad), head(bad))


def sections(ctx, name, patterns):
    text = read(ctx, name)
    if text is None:
        return res(None, f"沒有 {name}")
    parts = re.split(r"^#+ +", text, flags=re.M)[1:]
    missing = []
    for label, pat in patterns:
        body = [p for p in parts if re.search(pat, p.splitlines()[0])]
        if not any(len(re.sub(r"\s", "", "".join(p.splitlines()[1:]))) >= 30 for p in body):
            missing.append(label)
    return res(len(missing), head(missing))


def check_o07(ctx):
    out = sections(ctx, REPORT, [("各等級零件數量與比例", "等級"), ("驗收數據", "驗收數據"),
                                 ("最不確定的 10 個地方", "最不確定"), ("與 spec 不同之處", "偏離|不同")])
    text = read(ctx, REPORT)
    if text:
        m = re.search(r"^#+ +[^\n]*最不確定[^\n]*\n(.*?)(?=^#+ |\Z)", text, re.S | re.M)
        n = len(re.findall(r"^\s*(?:\d+\.|\|\s*\d+\s*\|)", m.group(1), re.M)) if m else 0
        if n < 10 and "最不確定的 10 個地方" not in out["detail"]:
            out["value"] += 1
            out["detail"] = (out["detail"] + "；" if out["detail"] else "") + f"最不確定項目只有 {n} 條"
    return out


def check_o08(ctx):
    out = sections(ctx, "known_issues.md", [("B／C 級零件", "級零件"), ("簡化之處", "簡化"), ("未完成項目", "未完成")])
    if out["value"] is not None and "製作進行中" in read(ctx, "known_issues.md"):
        out = res(out["value"] + 1, "未完成項目仍是佔位文字")   # 佔位文字不能算數
    return out


def run(ids, ctx):
    table_ = {k[len("check_"):].upper(): f for k, f in globals().items() if k.startswith("check_")}
    return {i: table_[i](ctx) for i in ids}
