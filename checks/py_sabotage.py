"""故意破壞測試 X01–X04：在交付檔的暫存副本上動手腳，再用正式的 verify.py 去驗那個副本。

算「抓到」要同時成立：
1. 沒有破壞的檔案，指定的檢查項目全部 PASS（否則 FAIL 可能是別的原因）；
2. 破壞後的副本，指定的檢查項目全部 FAIL，而且說明文字裡點名了被動手腳的零件；
3. 破壞後的副本，那次驗收的 exit code 不是 0。
"""
import json
import os
import shutil
import subprocess
import sys
import tempfile

from . import registry

CASES = {"X01": ["V04"], "X02": ["K08"], "X03": ["V02"], "X04": ["M18", "R08"]}       # 破壞方式: 應該抓到它的檢查項目
RULE = {c["id"]: c for c in registry.as_dicts()}


def res(value, detail=""):
    return {"value": value, "detail": detail}


def ok(i, r):
    return registry.passes(RULE[i]["op"], r.get("value"), RULE[i]["limit"])


def verify(ctx, blend, ids, tmp):
    """跑 verify.py，回傳 (exit code, {編號: 結果})。"""
    out = os.path.join(tmp, "r.json")
    if os.path.exists(out):
        os.remove(out)
    p = subprocess.run([sys.executable, os.path.join(ctx["root"], "verify.py"), "--only", ",".join(ids), "--blend", blend, "--no-record", "--json", out],
                       cwd=ctx["root"], capture_output=True, text=True)
    if not os.path.exists(out):
        raise RuntimeError("verify.py 沒有寫出結果：" + (p.stdout + p.stderr)[-300:])
    with open(out, encoding="utf-8") as f:
        r = json.load(f)["results"]
    return p.returncode, {i: r[i] for i in ids}


def mutate(ctx, case, tmp):
    blend, info = os.path.join(tmp, case + ".blend"), os.path.join(tmp, case + ".json")
    p = subprocess.run([ctx["blender"], "-b", ctx["blend"], "--python-exit-code", "1", "--python", os.path.join(ctx["root"], "checks", "mutate.py"), "--",
                        "--case", case, "--out", blend, "--info", info], cwd=ctx["root"], capture_output=True, text=True)
    if p.returncode or not os.path.exists(blend):
        raise RuntimeError(f"{case} 的破壞沒有做成：" + " / ".join((p.stdout + p.stderr).strip().splitlines()[-3:])[:300])
    with open(info, encoding="utf-8") as f:
        return blend, json.load(f)


def one(ctx, case, tmp):
    ids = CASES[case]
    if case == "X03":                   # 全程掃描要很久：對照組與破壞組都只掃同樣的幾格
        base = verify(ctx, mutate(ctx, "CTRL", tmp)[0], ids, tmp)[1]
    else:
        base = {i: ctx.get("results", {}).get(i) for i in ids}
        if not all(base.values()):
            base = verify(ctx, ctx["blend"], ids, tmp)[1]
    sick = [i for i in ids if not ok(i, base[i])]
    if sick:
        return res(0, f"沒有破壞時 {'、'.join(sick)} 就沒通過，無法判斷：{(base[sick[0]].get('detail') or '')[:160]}")
    blend, info = mutate(ctx, case, tmp)
    rc, r = verify(ctx, blend, ids, tmp)
    os.remove(blend)
    miss = [f"{i} 沒有抓到（{r[i].get('value')}）" for i in ids if ok(i, r[i])]
    miss += [f"{i} 的說明沒有點名 {n}" for i in ids if not ok(i, r[i]) for n in info["names"] if n not in (r[i].get("detail") or "")]
    if rc == 0:
        miss.append("破壞後 exit code 仍是 0")
    said = "；".join(f"{i} 由 {base[i].get('value')} 變成 {r[i].get('value')}（{(r[i].get('detail') or '')[:110]}）" for i in ids)
    return res(0 if miss else 1, ("；".join(miss) + "。" if miss else "") + f"{info['text']} → {said}")


def run(ids, ctx):
    tmp, out = tempfile.mkdtemp(prefix="sabotage_"), {}
    try:
        for i in ids:
            try:
                out[i] = one(ctx, i, tmp)
            except Exception as e:      # 一種做不成不影響其他三種；做不成就是沒有通過
                out[i] = res(0, f"測試沒有做成：{str(e)[:300]}")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    return out
