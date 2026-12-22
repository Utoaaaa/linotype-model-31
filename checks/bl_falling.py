"""落下與分類：K10–K12、V04、V05。

- 支撐：把字模往下移 .3 mm，還會撞到分類軌（DI_Bar 的網格）就是有齒被軌托住；撞不到就是失去支撐。只看網格，不讀齒碼。
- 落槽：字模由分類軌左端往右走，第一個失去支撐的位置，落在哪兩片隔片（DI_Partition* 的網格）之間，就是落進哪一槽。
"""
import hashlib
import json
import os
import subprocess
import sys
from functools import lru_cache

import numpy as np

from linotype import collide, matrix, path
from linotype import params as P

from .common import BAD, MM, ROOT, band, carried, ends, head, model, pieces, res, runner, solid, st

LOWER = .012                    # 吋（.3 mm）：試著往下移的距離
G = 386.0886                    # 重力加速度，吋／秒²


# ── 軌與隔片 ─────────────────────────────────────────────────────
def _placed(n, v=None):
    it = model().items[n]
    return (it.final.v if v is None else v) @ it.R.T + it.t


@lru_cache(None)
def rail():
    """分類軌的 (干涉樹, 左端 X, 右端 X)。"""
    V, F, k = [], [], 0
    for n in model().by_part["DI_Bar"]:
        v = _placed(n)
        V.append(v)
        F += [tuple(k + int(i) for i in f) for f in model().items[n].final.f]
        k += len(v)
    V = np.vstack(V)
    return collide._tree(V, F), float(V[:, 0].min()), float(V[:, 0].max())


@lru_cache(None)
def walls():
    """隔片上緣的 X，由左到右；第 n 槽在第 n 與第 n+1 片之間。"""
    out = []
    for p, ns in model().by_part.items():
        if p.startswith("DI_Partition") and p[12:] in ("Crimped", "Lug", "LugAsm"):
            for n in ns:
                v = _placed(n)
                out.append(float(v[v[:, 2] > v[:, 2].max() - .04][:, 0].mean()))
    return np.array(sorted(out))


@lru_cache(None)
def types():
    """{槽號: 該種字模的物件}：每種齒形取一個。"""
    M, out = model(), {}
    for n in M.by_part["MG_Matrix"]:
        out.setdefault(int(M.items[n].props["channel"]), n)
    return out


def held(m, x, dz=LOWER):
    """右面在 x、掛在軌上的字模網格 m，往下移 dz 是否會被分類軌擋住。"""
    v = m.v + np.array((x, P.Y_DIST, P.Z_DIST - dz))
    return bool(rail()[0].overlap(collide._tree(v, m.f)))


def drop(m):
    """由左端往右走，第一個失去支撐的右面 X；一直有支撐就回傳 None。"""
    _, x0, x1 = rail()
    w = float(np.ptp(m.v[:, 0]))
    x = x0 + w + .01
    if not held(m, x):
        return x
    step = P.CH_PITCH_UP / 4
    while x < x1:
        if not held(m, x + step):
            a, b = x, x + step
            for _ in range(12):
                c = (a + b) / 2
                a, b = (c, b) if held(m, c) else (a, c)
            return b
        x += step
    return None


def slot(m, x):
    """在右面 X＝x 處落下時，落在第幾槽（−1＝第一片隔片之前，91＝最後一片之後）。"""
    top = m.v[m.v[:, 2] > m.v[:, 2].max() - .03]
    c = x + (top[:, 0].min() + top[:, 0].max()) / 2         # 上耳中央
    return int(np.searchsorted(walls(), c)) - 1


# ── V04、V05 ─────────────────────────────────────────────────────
@lru_cache(None)
def landed():
    M = model()
    out = {}
    for ch, n in sorted(types().items()):
        x = drop(M.items[n].final)
        clear = x is not None and not any(held(M.items[n].final, x + .004, d) for d in (.03, .08, .15, .30))      # 落下途中也不再被軌碰到
        out[ch] = (x, None if x is None else slot(M.items[n].final, x), clear)
    return out


def v04():
    r = landed()
    bad = [f"第 {ch} 槽的字模落進{'分類軌末端' if x is None else f'第 {s} 槽'}{'' if ok or x is None else '，落下時還會擦到軌'}" for ch, (x, s, ok) in r.items() if s != ch or not ok]
    if len(walls()) != 92 or len(r) != P.CH_N:
        return res(0.0, f"隔片 {len(walls())} 片（應為 92）、字模 {len(r)} 種（應為 {P.CH_N}）")
    d = [abs(x - (walls()[ch] + walls()[ch + 1]) / 2) for ch, (x, s, ok) in r.items() if x is not None]
    return res(round(100.0 * (len(r) - len(bad)) / P.CH_N, 2), head(bad) or f"{len(r)} 種齒形由網格逐一沿分類軌走過，全部落在自己的槽；落點離槽中央最多 {max(d) * MM:.2f} mm（槽寬 {P.CH_PITCH_UP * MM:.2f}）")


def code(keep):
    """只看齒碼表：留下的齒全部屬於某一槽的齒時，就在那一槽失去支撐。沒有齒＝軌的起點就掉（−1）；沒有這種槽＝走到末端（None）。"""
    if not any(keep):
        return -1
    return next((c for c in range(P.CH_N) if all(t or not k for k, t in zip(keep, P.teeth_of(c)))), None)


def v05():
    """每種齒形改錯一齒再走一次分類軌，落點不可以是原來的槽。

    改錯的規則固定、和結果無關：拿掉編號最小的齒（齒崩掉）。另外把 7 個齒逐一改錯（有的拿掉、沒有的補上）全部走一次，
    每一種由網格量到的落點都要等於齒碼表推得的位置；有一種不符，數值就低於 100。
    """
    home = landed()
    same, odd, stay, n, end = [], [], [], 0, 0
    for ch in range(P.CH_N):
        keep = list(P.teeth_of(ch))
        for k in range(7):
            q = keep[:]
            q[k] = not q[k]
            m = matrix.matrix_mesh(ch, keep=tuple(q), text=False)
            x = drop(m)
            s = None if x is None else slot(m, x)
            n += 1
            end += s is None
            if s != code(q):
                odd.append(f"第 {ch} 槽改第 {k + 1} 齒：網格落在 {s}，齒碼表推得 {code(q)}")
            if s == home.get(ch, (0, None))[1]:
                (same if k == keep.index(True) else stay).append(f"第 {ch} 槽改第 {k + 1} 齒")
    v = min(100.0 * (P.CH_N - len(same)) / P.CH_N, 100.0 * (n - len(odd)) / n)
    why = f"；仍落在原槽的 {len(stay)} 種（{head(stay)}）是原廠齒碼本身的性質：剩下的齒在該槽本來就全部放行" if stay else ""
    return res(round(v, 2), head([q + " 仍落在原槽" for q in same] + odd) or
               f"{P.CH_N} 種各拿掉一齒，全部落到別處；{P.CH_N} 種 × 7 齒＝{n} 種改法的落點都和齒碼表推得的相同，其中 {end} 種走到軌的末端{why}")


# ── K12 ──────────────────────────────────────────────────────────
def k12():
    """示範行的字模在檔案裡實際的走法：在軌上時每一刻都要有齒被托住，開始落下時必須已經沒有。"""
    M = model()
    names = pieces()
    _, x0, x1 = rail()
    T = np.arange(0, ends()["dist"], 1 / 240)
    pose = {n: np.empty((len(T), 3)) for n in names}
    for i, t in enumerate(T):
        for n, (_, q) in M.fk(st("dist", t), names).items():
            pose[n][i] = q
    bad, seen, fell = [], 0, 0
    for n in names:
        p, m = pose[n], M.items[n].final
        w = float(np.ptp(m.v[:, 0]))
        on = np.nonzero((p[:, 0] - w > x0) & (np.abs(p[:, 2] - P.Z_DIST) < .002))[0]
        if not len(on):
            bad.append(f"{n}：沒有走上分類軌")
            continue
        up = [held(m, float(p[i, 0])) for i in on]
        seen += len(on)
        lone = [i for i, h in zip(on, up) if not h]
        if len(lone) > 2:                                        # 取樣間隔 1/240 秒，容許一兩格的時間差
            bad.append(f"{n}：失去支撐後還在軌上走了 {len(lone)} 格")
        off = on[-1] + 1
        if off >= len(T) or p[off:, 2].max() > P.Z_DIST - .0001:
            bad.append(f"{n}：沒有落下")
            continue
        fell += 1
        # 開始落下的位置：高度才低了不到 .3 mm，此時還有齒被托住就是穿過軌掉下去
        if held(m, float(p[off, 0])):
            bad.append(f"{n}：X＝{p[off, 0]:.3f} 處還有齒被托住就落下")
    return res(len(bad), head(bad) or f"{len(names)} 個字模、軌上 {seen} 個取樣點都有齒被托住，{fell} 個都在齒全部失去支撐後才落下")


# ── K10 ──────────────────────────────────────────────────────────
SIM = """
import hashlib, json, sys
import numpy as np
sys.path.insert(0, sys.argv[1])
from linotype import demo, path
from linotype import params as P
s = demo.schedule()
out = {}
for i in range(len(P.DEMO_CHANNELS)):
    a = np.array([path.kbd_pose(i, float(t)) for t in np.linspace(0, s["kbd_end"], 1201)])
    c = np.array([path.cam_pose(i, float(t)) for t in np.linspace(0, 360, 721)])
    b = np.array([path.dist_pose(i, float(t)) for t in np.linspace(0, s["dist_end"], 1201)]) if i in path.ORDER else np.zeros((1, 6))
    out[i] = [hashlib.sha256(np.ascontiguousarray(q).tobytes()).hexdigest() for q in (a, c, b)]
    out[f"p{i}"] = [a[::60, :3].tolist(), b[::60, :3].tolist()]
print("RESULT" + json.dumps(out))
"""


def _python():
    exe = os.path.join(sys.prefix, "bin", f"python{sys.version_info[0]}.{sys.version_info[1]}")
    if not os.path.exists(exe):
        raise FileNotFoundError(exe)
    return exe


def k10():
    """模擬在兩個獨立的程序各跑一次（雜湊種子不同），逐件比對；再和檔案裡的動作比對。"""
    runs = []
    for seed in ("1", "77"):
        p = subprocess.run([_python(), "-c", SIM, ROOT], capture_output=True, text=True, timeout=600, env={**os.environ, "PYTHONHASHSEED": seed})
        q = [ln for ln in p.stdout.splitlines() if ln.startswith("RESULT")]
        if p.returncode or not q:
            return res(BAD, "模擬失敗：" + p.stderr.strip()[-300:])
        runs.append(json.loads(q[0][6:]))
    A, B = runs
    n = len(P.DEMO_CHANNELS)
    bad = [f"第 {i} 件兩次結果不同" for i in range(n) if A[str(i)] != B[str(i)]]
    M, names = model(), pieces()
    worst = 0.0
    at = {}
    for ms, k in (("kbd", 0), ("dist", 1)):
        T = np.linspace(0, ends()[ms], 1201)[::60]
        at[ms] = [M.fk(st(ms, t), names) for t in T], k
    for m in names:
        i = int(M.items[m].props["order"])
        for ms, (ps, k) in at.items():
            e = max(float(np.linalg.norm(p[m][1] - np.array(q))) * MM for p, q in zip(ps, A[f"p{i}"][k]))
            worst = max(worst, e)
            if e > .01:
                bad.append(f"{m}（{ms}）檔案與模擬差 {e:.3f} mm")
    sha = hashlib.sha256(json.dumps([A[str(i)] for i in range(n)]).encode()).hexdigest()[:16]
    return res(len(bad), head(bad) or f"{n} 件各跑兩次，雜湊全部相同（{sha}）；檔案內的動作與模擬最多差 {worst:.4f} mm")


# ── K11 ──────────────────────────────────────────────────────────
def k11():
    """重力段：每一步增加的動能不可超過重力在這一步作的功（容許 3 % 的取樣誤差）。位置取檔案裡字模重心的實際位置。"""
    M = model()
    line = {int(M.items[n].props["order"]): n for n in pieces()}
    line[path.I_SB] = band()[0]
    h = 1 / 96
    bad, steps, free = [], 0, []
    for i, ms, a, b, kind, why in path.phases():
        if kind != "gravity":
            continue
        n = line[i]
        T = np.arange(a, b, h)
        if len(T) < 4:
            bad.append(f"{n}：{why} 只有 {b - a:.3f} 秒")
            continue
        it = M.items[n]
        c = it.R @ solid(n)[1] + it.t               # 質心（由網格體積積分）；用頂點平均會偏向齒與字面，轉彎時速度高估
        p = np.array([carried(n, c, M.fk(st(ms, t), [n])) for t in T])
        v = np.linalg.norm(np.diff(p, axis=0), axis=1) / h
        gain = np.diff(v ** 2) / 2
        work = G * (p[:-2, 2] - p[2:, 2]) / 2
        steps += len(gain)
        lim = 1.03 * np.maximum(work, 0) + .02 * G * h * np.maximum(v[1:], 1.0) + .5
        over = np.nonzero(gain > lim)[0]
        bad += [f"{n}（{why}）{ms} {T[k + 1]:.3f} 秒：增加 {gain[k] / max(work[k], 1e-9):.2f} 倍" for k in over]
        d = np.diff(p, axis=0)
        down = np.nonzero((-d[:-1, 2] > .98 * np.linalg.norm(d[:-1], axis=1)) & (-d[1:, 2] > .98 * np.linalg.norm(d[1:], axis=1)))[0]
        free += [(v[k + 1] - v[k]) / h / G for k in down]
    return res(len(bad), head(bad) or f"{steps} 步都沒有超過；垂直段實測加速度為重力的 {np.median(free):.3f} 倍（{len(free)} 步的中位數）")


run = runner({"K10": k10, "K11": k11, "K12": k12, "V04": v04, "V05": v05})
