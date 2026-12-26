"""拆解檢查 D01–D06：全部由成品檔的位移曲線與求值後的姿態量測（量法見 checks/teardown.py），不讀拆解計畫。

D01 每件的組別依 spec 第五節的八大項目，由 collection 與零件名稱決定（和規劃程式各寫各的）。
    某件離開時，後面組別的機件（緊固件不算）已經有人先離開，就算違反順序。
    緊固件，以及旋在機件上的油杯、油管等附件，跟著它所在的零件走：組別取自己的機構與父零件兩者較後面的。
D02 沿拆解路徑每 5 mm 取一個位置，掃全部有相對位移的配對；彈性夾撐開、彈回的過程也掃。
D03 disasm＝1 時每件都要離開原位，而且和其他每一件至少相距 1 mm；只有底座鑄件留在原位。
D04 第一段拆出方向與「整機中心指向該件中心」的夾角小於 10 度的比例，用來排除整機從中心往外炸開的作法。
D05 時間軸走到全部拆開、再走回來之後，和拆解前比對每件八個角點的位置。
D06 裝回後再跑的那一遍，與第一遍同一格的姿態相比。
"""
import json
import math
import os
import re
import subprocess
import tempfile
import time
from collections import Counter
from functools import lru_cache

import bpy
import numpy as np

from linotype import collide

from .bl_collision import JOBS
from .common import MM, ROOT, head, model, res, runner
from .teardown import BASE, Teardown

GROUP = {"11": 1, "02": 2, "09": 3, "01": 4, "03": 4, "04": 5, "08": 5, "05": 6, "06": 6, "07": 6, "10": 7}
ORDER = ("外殼與固定件", "字模庫", "分類機構", "組字機構", "升降與傳送", "鑄造機構", "主凸輪軸", "機架")
# Elev(Adjust|Side)Screw、ElevAdjustNut、ElevPin(Nut)：#15 與 #18 之間的調整螺絲與錐銷（EP31 Fig. 8 的 16、17 號），和 BoltLarge 一樣是機架自己的緊固件
RACK = re.compile(r"FR_(Base|Column|Elev(Bracket)?Support|Elev((Adjust|Side)Screw|AdjustNut|Pin(Nut)?)|DistSupport|Arch|BoltLarge|BoltWasher|Dowel)$")
FAST = re.compile(r"Screw|Bolt|Nut|Pin(?!ion)|Dowel|Cotter|Washer|Stud|Key$|Woodruff|Clip|Rivet|Ring$")
# 旋在機件上的油杯、油管，與夾在分類器驅動輪上的疊字器驅動輪：是所在機件的附件，不是外殼，組別比照緊固件跟著它所在的機件
# 軸承襯套也是附件，跟著它所在的支架
FITTED = re.compile(r"FR_(GreaseCup(Pulley)?|OilCup|OilTube(Bent)?|PiDrivePulley|ShaftBearing)$")
# 零件檔的分法和拆機手冊的階段不一致的地方，以手冊為準（逐條出處；與 whole.py 各寫各的）
STAGE = {
    # 疊字器軟管上節與上口：型錄 C51-2 pp.360–375 列在「分類機構」，實物也穿在分類器皮帶裡側
    # 第二升降臂上導座 G-1354 裝在分類器梁上（同書 pp.304–305 的梁組圖有它的座與定位銷孔），是梁的附件
    3: r"FR_PiTube(Upper|Entrance)|RE_SEUpperGuide[A-Za-z]*",
    # 釋放線的黃銅襯套與調整螺絲在組字升降架底部：Harding & Loomis（1958）是把升降架拿下來、翻過來才調它
    # 擒縱桿導架整組與左右前導引托架：WT 的 31 型原廠拆機表第二部分，四個擒縱座在 1–15 步先拆，導架 25–26 步鬆螺絲、36–42 步拆蓋與左右托架，鍵盤在 30 步，是同一批
    4: r"DL_ReleasingWire(Bushing|Screw)|MG_(Lever(Support|Comb|Bracket[A-Za-z]*|Cover[A-Za-z]*)|Support(Screw|Pin)|(Operating|Escapement)(Lever|Rod)|CoverScrew|FrontGuideBracket[LR])",
    # LMP p.388 第 40–42 步：收鉛條盤與托架 → 推鉛條桿 → 第一升降滑座。
    # WT 原廠拆機表第三部分：20 步拿行安全桿；12–13 步的刀擦片要打開夾口才拿得到，所以不算在這裡
    # 吊住模盤護罩右端的螺絲鎖在傳送通道後板上，通道要拿走就得先鬆它
    5: r"FR_ShieldSupportScrew|JU_AuxRod[A-Za-z]*|TR_Slug|TR_SlugFin|TR_(Galley|Adjuster|Wiper(?!Bar$|Flag))[A-Za-z]*|TR_Slug(Arm|Cam|Crank|Lever|Link|OneWay|Screw|Spring)[A-Za-z]*",
    # 同表 12 步先打開夾口、31 步才拿面板（面板左下角在夾口蓋與修刀座後面）；兩支連桿的螺絲在面板背後，跟著面板
    # 模盤護罩在同表 25 步，夾在第一升降滑座（9）與面板（31）之間
    6: r"FR_FacePlate|FR_MoldDiskShield|FR_ShieldScrew|DL_Link[A-Za-z]*|RE_TransferLink(Pin)?",
    # LMP pp.389–390 第 55、59、61、65、70 步：拉桿、軸承蓋、凸輪、右支架、左支架，立柱（72）最後；型錄 C52 pp.142–143 把支架的附件列在「Cams」
    # 從動臂依 spec 第二節第 10 項和主凸輪同一組：齊行桿、夾口閉合桿（LMP 64），傳送、移轉、間隔楔三支長桿與軸（WT 整機拆解表 77、85、86，都在鍋與刀座之後）、傳送氣缸（WT 三人拆機表 65）
    7: r"FR_CamBracket(L|R|Cap)|FR_CapTieRod|FR_TieRodScrew"
       r"|JU_LeverShaft|JU_SpringRod(Nut)?|JU_SpringWasher(Upper|Lower)|JU_(Justification|ViseClosing)(Lever|Spring|Roll|RollPin)"
       r"|DL_CamRoll(Arm|Pin)?|DL_Lever(Shaft|Plate)?|DL_Air[A-Za-z]+|RE_TransferShaft|RE_TransferLever|RE_TransferCam[A-Za-z]+"
       r"|RE_SpacebandLever(Shaft)?|RE_SpacebandShaftCollar|RE_SpacebandPawl(Pin|Spring)?|RE_Buffer|(DL_|RE_|RE_Transfer)OilCover"
       # 第一升降長桿、輔助桿與推出桿同在一根軸上：WT 原廠拆機表第三部分 35、52 步，夾在第二升降軸（51）與凸輪軸拉桿（53）之間
       r"|DL_FELever(Shaft)?|DL_FEAux[A-Za-z]+|DL_FECamRoll(Stud|StudNut)?|TR_EjectorLever(Spacer)?|TR_EjectorPawl[A-Za-z]*|TR_EjectorShoe(Screw)?"
       # 鍵盤皮帶在中間軸帶輪上的那一段（實物是一條，模型分成兩段）：EP31 組裝時是穿中間軸的同時把帶輪與皮帶套上，拆的時候也就和中間軸一起
       r"|KB_DriveBelt_001",
    # WT 整機拆解表 82 步：立柱裡的三支彈簧；85、86 步：掛彈簧的臂與鉤；69 步只拿鍋平衡彈簧和蓋，彈簧座留在底座上。
    # 泵彈簧桿不在這裡：WT 原廠拆機表第三部分 53 步在泵托架上抽軸拿桿，排在 60 步吊起凸輪之前（EP31 pp.8–9 也是裝在泵托架的下軸上）
    8: r"DL_Spring|DL_SpringArm(Pin)?|DL_SpringHook(Nut)?|RE_TransferHook|RE_TransferSpring(Hook|HookNut)?|RE_ShortArm(Screw)?|RE_Turnbuckle(Pin)?"
       r"|CA_PumpSpring(Hook)?|CA_PotSpringBase",
}
STAGE = {k: re.compile(f"({v})$") for k, v in STAGE.items()}
APART = 1.0 / MM


@lru_cache(None)
def tear():
    return Teardown(model())


def rank(it):
    return 8 if RACK.match(it.part) else next((k for k, p in STAGE.items() if p.match(it.part) or p.match(it.name)), GROUP[it.group[:2]])


def first():
    """{物件: (離開時刻, 第一段方向)}。"""
    return {n: (L[0][0], L[0][2] / np.linalg.norm(L[0][2])) for n, L in tear().legs.items() if L}


def d01():
    M, go = model(), first()
    r = {}
    for n in go:
        it = M.items[n]
        r[n] = rank(it)
        if (FAST.search(it.part) or FITTED.match(it.part)) and it.parent:
            p = M.items[it.parent]
            while (p.empty or FITTED.match(p.part)) and p.parent:       # 油杯鎖在油管上，油管再鎖在機件上：看最後那個機件
                p = M.items[p.parent]
            if not p.empty:
                r[n] = max(r[n], rank(p))
    lead = {}
    for n, (t, _) in go.items():
        if not (FAST.search(M.items[n].part) or FITTED.match(M.items[n].part)):
            lead[r[n]] = min(lead.get(r[n], (math.inf, "")), (t, n))
    bad = []
    for n, (t, _) in go.items():
        early = min((lead[k] for k in lead if k > r[n]), default=(math.inf, ""))
        if early[0] < t - 1e-7:
            bad.append((n, early[1]))
    c = Counter(M.items[n].part for n, _ in bad)
    note = "；".join(f"{ORDER[k - 1]} {v[0]:.3f} 起（{v[1]}）" for k, v in sorted(lead.items()))
    if len(lead) < 8:
        return res(None, f"只有 {len(lead)} 組有零件被拆下：{note}")
    return res(len(bad), (head([f"{p}×{k}" for p, k in c.most_common()], 12) + "，例如 " + "、".join(f"{a} 晚於 {b}" for a, b in bad[:4]) + "｜" if bad else "") + note)


@lru_cache(None)
def swept():
    tmp, run_, t = tempfile.mkdtemp(prefix="tear_"), [], time.time()
    for i in range(JOBS):
        out, log = os.path.join(tmp, f"{i}.json"), open(os.path.join(tmp, f"{i}.log"), "w", encoding="utf-8")
        cmd = [bpy.app.binary_path, "-t", "1", "-b", bpy.data.filepath, "--python-exit-code", "1", "--python", os.path.join(ROOT, "checks", "teardown_worker.py"),
               "--", "--part", f"{i}/{JOBS}", "--out", out]
        run_.append((subprocess.Popen(cmd, stdout=log, stderr=subprocess.STDOUT), out, log))
    tot = {"samples": 0, "events": 0, "pairs": {}, "bad": [], "failed": []}
    for p, out, log in run_:
        rc = p.wait()
        log.close()
        if rc or not os.path.exists(out):
            with open(log.name, encoding="utf-8") as f:
                tot["failed"].append((f.read().strip().splitlines() or ["?"])[-1])
            continue
        with open(out, encoding="utf-8") as f:
            r = json.load(f)
        tot["samples"] += r["samples"]
        tot["events"], tot["bad"] = r["events"], r["bad"]
        for k, v in r["pairs"].items():
            tot["pairs"].setdefault(k, []).extend(v)
    tot["seconds"] = round(time.time() - t, 1)
    os.makedirs(os.path.join(ROOT, "build"), exist_ok=True)
    with open(os.path.join(ROOT, "build", "teardown.json"), "w", encoding="utf-8") as f:
        json.dump(tot, f, ensure_ascii=False, indent=0)
    return tot


def d02():
    T, r = tear(), swept()
    if r["failed"] or T.bad or not r["events"]:
        return res(None, f"掃描沒有完成：{head(r['failed'] + T.bad) or '檔案裡沒有拆解動作'}")
    same = set(T.names) == {n for n, L in T.legs.items() if L} | {BASE}
    back = max((np.abs(model().fk({**T.zero, "disasm": s})[n][1] - T.pose[n][1] - T.at(s)[T.no[n]]).max() for s in (.13, .37, .61, .88) for n in T.names[::23]), default=0) * MM
    if back > .01:
        return res(None, f"量到的位移曲線與 Blender 求值差 {back:.3f} mm")
    bad = sorted(r["pairs"].items())
    return res(len(bad), (head([f"{k.replace('|', '×')}（disasm {min(v):.4f}）" for k, v in bad], 10) + "｜" if bad else "")
               + f"{len(T.names)} 件、{r['events']} 步、{r['samples']} 個取樣（每 5 mm），{r['seconds']} 秒" + ("" if same else "；有零件沒有動作，見 D03"))


def d03():
    T = tear()
    P = T.at(1.0)
    stay = [n for i, n in enumerate(T.names) if n != BASE and np.linalg.norm(P[i]) < APART]
    e = -APART / 2
    lo, hi = T.wlo + P - APART / 2, T.whi + P + APART / 2
    near = set()
    for a, b in T.W._pairs(lo, hi, np.arange(len(T.names)), None):
        A, B = T.names[a], T.names[b]
        va, vb = T.verts(A, e, T.form_at(A, 1.0)) + P[a], T.verts(B, e, T.form_at(B, 1.0)) + P[b]
        tr = [collide._tree(v, T.W.solid(n).f) for v, n in ((va, A), (vb, B))]
        if T.W._hit(*tr, va, vb, va.min(0), va.max(0), vb.min(0), vb.max(0)):
            near |= {A, B} - {BASE}
    bad = sorted(set(stay) | near)
    return res(len(bad), (f"沒有離開原位 {len(stay)} 件、與別件相距不到 1 mm {len(near)} 件：{head(bad, 12)}｜" if bad else "")
               + f"{len(T.names)} 件中 {sum(bool(L) for L in T.legs.values())} 件有拆解動作，移動最遠 {np.linalg.norm(P, axis=1).max() * MM / 1000:.2f} m；留在原位：{BASE}"
               + (f"；拆解時隱藏的示意熔鉛（不是零件）：{'、'.join(T.fluid)}" if T.fluid else ""))


def d04():
    T, go = tear(), first()
    c = (T.lo.min(0) + T.hi.max(0)) / 2
    m = {n: (T.lo[T.no[n]] + T.hi[T.no[n]]) / 2 - c for n in go}
    hit = [n for n, (_, d) in go.items() if m[n] @ d > math.cos(math.radians(10)) * np.linalg.norm(m[n])]
    axis = Counter("前後左右上下"[2 * [1, 0, 2].index(k) + (0 if (d[k] < 0) == (k != 2) else 1)] if abs(d[k]) > .999 else "斜"
                   for _, d in go.values() for k in [int(np.argmax(np.abs(d)))])
    if not go:
        return res(None, "檔案裡沒有拆解動作")
    return res(round(len(hit) / len(go), 4), f"{len(hit)}／{len(go)} 件；拆出方向：" + "、".join(f"{k} {v}" for k, v in axis.most_common()))


def corners(state):
    M, T = model(), tear()
    C = np.array([[x, y, z] for x in (0, 1) for y in (0, 1) for z in (0, 1)])
    if not hasattr(corners, "box"):
        corners.box = [(it.final.v.min(0), np.ptp(it.final.v, axis=0)) for it in (M.items[n] for n in T.names)]
    R, t = M.matrices(state, T.names)
    B = np.array([lo + C * s for lo, s in corners.box])
    return np.einsum("nij,nkj->nki", R, B) + t[:, None]


def d05():
    M, T = model(), tear()
    if "teardown" not in M.segments:
        return res(None, "時間軸沒有拆解段")
    a, b = M.segments["teardown"]
    top = max(M.frames[f]["disasm"] for f in range(a, b + 1))
    p = corners(M.frames[a])
    far = 0.0
    for f in range(a, b + 1, max(1, (b - a) // 40)):
        far = max(far, float(np.abs(corners(M.frames[f]) - p).max()))
    q = corners(M.frames[b])
    if top < 1 or far < 1:
        return res(None, f"拆解段沒有走到全部拆開（disasm 最大 {top:.3f}）")
    e = np.linalg.norm(q - p, axis=2).max(1) * MM
    i = int(np.argmax(e))
    return res(round(float(e[i]), 6), f"第 {a} 格與第 {b} 格相比，{len(T.names)} 件的八個角點；最大在 {T.names[i]}；中途移動最遠 {far * MM / 1000:.2f} m")


def d06():
    M, T = model(), tear()
    if "again" not in M.segments:
        return res(None, "時間軸沒有裝回後再運轉的一段")
    (a, b), (c, d) = M.segments["cycle"], M.segments["again"]
    if b - a != d - c:
        return res(None, f"兩遍的長度不同：{b - a + 1}、{d - c + 1} 格")
    worst, seen, hide = (0.0, "", 0), 0, []
    vis = [n for n, it in M.items.items() if "hide" in it.drv]
    span = [corners(M.frames[a])]
    for f in range(a, b + 1, 5):
        s, u = M.frames[f], M.frames[f - a + c]
        p, q = corners(s), corners(u)
        e = np.linalg.norm(q - p, axis=2).max(1) * MM
        i = int(np.argmax(e))
        worst = max(worst, (float(e[i]), T.names[i], f))
        hide += [n for n in vis if M.hidden(n, s) != M.hidden(n, u)]
        span.append(p) if f in (a + (b - a) // 5 * 2, b) else None
        seen += 1
    ran = max(float(np.abs(p - span[0]).max()) for p in span[1:]) if len(span) > 1 else float(np.abs(corners(M.frames[(a + b) // 2]) - span[0]).max())
    if ran < 1 or hide:
        return res(None, f"第二遍沒有真的運轉，或顯示狀態不同：{head(hide)}")
    return res(round(worst[0], 6), f"逐格比對 {seen} 格、{len(T.names)} 件；最大在 {worst[1]}（第 {worst[2]} 格）")


run = runner({"D01": d01, "D02": d02, "D03": d03, "D04": d04, "D05": d05, "D06": d06})
