"""模組層級的名稱重複指定：同一個檔案裡後面的常數蓋掉前面同名的常數，前面的使用者會默默拿到錯的值。

2026-12-24 一天內發生兩次：m11_base 的 ARM_X（底座右臂 → 支架彎臂）讓底座多出一道牆；m08_recovery 的 SE_END（角度 → X 座標）
讓回程末段的動作取樣消失。兩次都不會報錯，所以建置時直接擋下。只用標準函式庫；直接執行會列出整個 linotype/。
"""
import ast
import os

HERE = os.path.dirname(os.path.abspath(__file__))


def _targets(x):
    if isinstance(x, ast.Name):
        yield x.id
    elif isinstance(x, (ast.Tuple, ast.List)):
        for e in x.elts:
            yield from _targets(e)
    elif isinstance(x, ast.Starred):
        yield from _targets(x.value)


def dupes(source):
    """→ {名稱: [行號…]}。右邊用到自己的（X = f(X)）是刻意改寫，不算；底線開頭的單一 _ 是丟棄用，也不算。"""
    seen, bad = {}, {}
    for n in ast.parse(source).body:
        if isinstance(n, ast.Assign):
            used = {q.id for q in ast.walk(n.value) if isinstance(q, ast.Name)}
            names = [k for t in n.targets for k in _targets(t) if k not in used]
        elif isinstance(n, ast.AnnAssign) and n.value is not None:
            names = list(_targets(n.target))
        elif isinstance(n, (ast.FunctionDef, ast.ClassDef)):
            names = [n.name]
        elif isinstance(n, (ast.Import, ast.ImportFrom)):
            names = [a.asname or a.name for a in n.names]
        else:
            continue
        for k in names:
            if k == "_":
                continue
            if k in seen:
                bad.setdefault(k, [seen[k]]).append(n.lineno)
            seen[k] = n.lineno
    for c in ast.walk(ast.parse(source)):               # 類別裡：兩個同名方法，或 self.x = … 蓋掉同名方法
        if isinstance(c, ast.ClassDef):
            own = {}
            for f in c.body:
                if isinstance(f, (ast.FunctionDef, ast.AsyncFunctionDef)) and not f.decorator_list:
                    if f.name in own:
                        bad.setdefault(f"{c.name}.{f.name}", [own[f.name]]).append(f.lineno)
                    own[f.name] = f.lineno
            for a in ast.walk(c):
                if isinstance(a, ast.Assign):
                    for t in (e for x in a.targets for e in ([x] if isinstance(x, ast.Attribute) else getattr(x, "elts", []))):
                        if isinstance(t, ast.Attribute) and isinstance(t.value, ast.Name) and t.value.id == "self" and t.attr in own:
                            bad.setdefault(f"{c.name}.{t.attr}", [own[t.attr]]).append(a.lineno)
    return bad


def check(*modules):
    """modules：linotype/ 底下的模組名稱；有重複就拋出 NameError。"""
    out = []
    for m in modules:
        with open(os.path.join(HERE, m + ".py"), encoding="utf-8") as f:
            out += [f"{m}.py 的 {k} 在第 {'、'.join(map(str, v))} 行重複指定" for k, v in dupes(f.read()).items()]
    if out:
        raise NameError("同名常數互相覆蓋：" + "；".join(out))


if __name__ == "__main__":
    check(*sorted(f[:-3] for f in os.listdir(HERE) if f.endswith(".py")))
    print("沒有重複指定的模組層級名稱")
