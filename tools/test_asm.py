"""組裝核心的自我測試：連桿對準、彈簧伸縮、第二主控、銷、油孔，以及 numpy fk 與 Blender 結果一致。

blender -b --factory-startup --python-exit-code 1 --python tools/test_asm.py
只借用 parts.csv 的名稱建立玩具機構，不會寫入任何檔案。
"""
import math
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

import numpy as np  # noqa: E402

from linotype import collide, demo, geom as g, materials, scene  # noqa: E402
from linotype.asm import Asm, Curve  # noqa: E402

OK = []


def check(name, value, limit):
    good = value <= limit
    OK.append(good)
    print(f"{'PASS' if good else 'FAIL'}  {name:44s} {value:.3e} ≤ {limit:g}")


def toy():
    """曲柄（cam）→ 連桿（aim）→ 搖桿；彈簧由搖桿拉到底座；另一件同時受 kbd 與 cam 驅動。"""
    A = Asm()
    base = A.add("FR_Base", g.box(-20, 20, -10, 10, -2, 0), parent=None)
    p0, p1, p2 = np.array((0.0, 0, 5)), np.array((3.0, 0, 5)), np.array((9.0, 2.0, 8))
    crank = A.add("DL_Lever", g.box(-.4, 3.4, -.2, .2, 4.6, 5.4), at=p0, parent=base)
    A.drive(crank, "ry", "cam", lambda c: 25 * math.sin(math.radians(c)), np.arange(0, 361, 3.0))
    A.turn(crank, (0, 1, 0))
    slide = A.add("DL_SlideHead", g.box(8.5, 9.5, 1.5, 2.5, 7.5, 8.5), at=p2, parent=base)
    A.drive(slide, "x", "kbd", lambda t: 1.5 * t, np.arange(0, 1.01, .1))
    A.drive(slide, "x", "cam", lambda c: -1.5 * c / 360, np.arange(0, 361, 10.0))
    d = p2 - p1
    link = A.add("DL_Link", g.cyl(p1, p1 + d * .98, .15), at=p1, R=g.basis(d), parent=crank)
    xs = {"kbd": np.arange(0, 1.01, .05), "cam": np.arange(0, 361, 3.0)}
    A.aim(link, slide, p2, xs)
    A.spring("DL_Spring", base, (-6, 0, 0), crank, (3.2, 0, 5.2), .7, .08, 20, {"cam": xs["cam"]})
    pin = A.pin("DL_LeverShaft", .5, (0, -1, 5), (0, 1, 5), through=(crank,), parent=base)
    A.oil(crank, (1.0, 0, 5.4), (0, 0, 1))
    return A, crank, link, slide, pin, (p0, p1, p2)


def inside_test():
    """干涉檢查的內外判斷：遠離原點時，套在孔裡的點不可算在內、埋在實體裡的點必須算在內。"""
    c = np.array((23.7, 12.3, 71.9))
    ring = g.cut(g.cyl(c - (0, 0, .5), c + (0, 0, .5), 1.0, 64), g.hole(c - (0, 0, 1), c + (0, 0, 1), .5, 64))
    t = collide._tree(ring.v, [tuple(int(i) for i in p) for p in ring.f])
    wrong = 0
    for a in np.linspace(0, 2 * math.pi, 40, endpoint=False):
        for r, want in ((0.0, False), (.3, False), (.49, False), (.51, True), (.75, True), (.98, True), (1.02, False)):
            for z in (-.45, -.1, 0.0, .2, .45):
                wrong += collide._inside(t, c + (r * math.cos(a), r * math.sin(a), z)) != want
    check("內外判斷錯誤（1,400 點，座標約 70）", wrong, 0)


def comb(gap, web, n=6):
    """凹模（n 道深 .02、寬 gap 的槽，槽間材料厚 web）與填滿它的凸件；兩者表面完全相同。"""
    w = n * gap + (n + 1) * web
    slots = [g.box(web + i * (gap + web), web + i * (gap + web) + gap, -.02, .1, -.2, .2) for i in range(n)]
    die = g.cut(g.box(0, w, -.10, 0, -.15, .15), *slots)
    ribs = [g.box(web + i * (gap + web), web + i * (gap + web) + gap, -.02, .1, -.15, .15) for i in range(n)]
    return die, g.union(g.box(0, w, 0, .1, -.15, .15), *ribs)


def depth_test():
    """重疊深度：筆畫間只剩 .1 mm 材料的凹凸面剛好貼合時不可誤報，真的壓進去時也不可漏報。

    薄處的內縮量受材料厚度限制，壓進去時會多報（偏嚴）；厚件不可多報。
    """
    def level(m1, m2, dy, dx=0.0):
        a, b, prev = collide.Solid(m1), collide.Solid(m2), 0.0
        for e in collide.LEVELS:
            va, vb = a.shrink(m1.v, e / 25.4), b.shrink(m2.v, e / 25.4) + (dx, dy, 0)
            ta, tb = collide._tree(va, a.f), collide._tree(vb, b.f)
            if not collide.World._hit(ta, tb, va, vb, va.min(0), va.max(0), vb.min(0), vb.max(0)):
                return prev
            prev = 2 * e
        return prev
    die, slug = comb(.012, .004)
    mm = 1 / 25.4
    check("薄壁凹凸面貼合時的重疊（mm）", level(die, slug, 0.0), 0.0)
    check("薄壁壓進 .30 mm 時少報的量（mm）", max(0.0, .20 - level(die, slug, -.30 * mm)), 0.0)
    check("薄壁側移 .06 mm 時少報的量（mm）", max(0.0, .05 - level(die, slug, 0.0, .06 * mm)), 0.0)
    bad = ""
    for ch in "ETAOINSHRDLUÆ&8":        # 凹字面是帶搭橋邊的上百邊凹多邊形，切三角形切錯就會誤報
        t = g.text_mesh(ch, .14, .05)
        lo, hi = t.v.min(0), t.v.max(0)
        t = t.move(0, 0, -.043)
        face = g.cut(g.box(lo[0] - .02, hi[0] + .02, lo[1] - .3, hi[1] + .2, -.2, 0), t)
        bad += ch * (level(face, g.union(g.box(lo[0], hi[0], lo[1] - .02, hi[1] + .02, 0, .1), t), 0.0) > 0)
    check(f"凹字面與凸字面貼合時誤報的字{'：' + bad if bad else ''}", len(bad), 0)
    lo, hi = g.box(0, 1, -1, 0, -.5, .5), g.box(.2, .8, 0, 1, -.3, .3)
    for d, a, b in ((0.0, 0.0, 0.0), (.04, .02, .04), (.30, .20, .30), (3.0, 2.0, 3.0)):
        q = level(lo, hi, -d * mm)
        check(f"厚件壓進 {d:.2f} mm，回報 {q:.2f} 超出容許區間的量", max(a - q, q - b, 0.0), 0.0)


def cycle_test():
    """週期曲線：往兩邊重複並累加頭尾差，Blender 的循環修改器要和 numpy 同值；讀取器只認這一種修改器。"""
    import bpy
    from checks.model import Model
    T = .175
    fn = lambda t: 2057.0 * t + 9.0 * math.sin(4 * math.pi * t / T)        # 每圈快慢兩次的轉角，和萬向接頭同型
    c = Curve.sample(fn, np.linspace(0, T, 61), eps=1e-6, extend="cycle")
    e = bpy.data.objects.new("cycle_test", None)
    e["v"] = 0.0
    fc = e.driver_add('["v"]')
    k = scene.XK["drive_s"]
    scene.set_fcurve(fc, c, 1.0, 0.0, k)
    ts = np.linspace(-1.3, 2.9, 997)
    check("週期曲線與原函數（度）", max(abs(c(t) - fn(t)) for t in ts), 2e-3)
    check("週期曲線在 Blender 與 numpy 的差（度）", max(abs(fc.evaluate(t * k) - c(t)) for t in ts), 5e-3)
    good = Model._plain(fc.modifiers)
    fc.modifiers.new("NOISE")
    check("讀取器接受循環、拒絕雜訊（判錯的數量）", (not good) + Model._plain(fc.modifiers), 0)
    bpy.data.objects.remove(e)


def crisp_test():
    """薄凸墊：一般接法的邊角會被鑄造圓角圓掉，crisp 接法的角要留在原位；兩種都要封閉。"""
    out = []
    for crisp in (False, True):
        A = Asm()
        it = A.add("FR_Base", g.box(0, 4, 0, 3, 0, 1), (0, 0, 0), cast=dict(fillet=.2, round_=.1, voxel=.06))
        A.fuse(it, g.box(1, 3, 1, 2, .9, 1.04), crisp=crisp)
        bad = A.finalize()
        out.append((len(bad), max(float(np.linalg.norm(it.final.v - c, axis=1).min()) for c in ((1, 1, 1.04), (3, 1, 1.04), (3, 2, 1.04), (1, 2, 1.04)))))
    check("鑄件加薄凸墊後非封閉的網格", out[0][0] + out[1][0], 0)
    check("crisp 凸墊四角的偏移（吋）", out[1][1], 1e-5)
    check(f"對照：一般接法的角偏移 {out[0][1]:.3f} 吋，應大於 .01（不足的量）", max(0.0, .01 - out[0][1]), 0)


def main():
    scene.reset()
    cycle_test()
    crisp_test()
    A, crank, link, slide, pin, (p0, p1, p2) = toy()
    bad = A.finalize()
    check("非封閉網格", len(bad), 0)
    sp = next(i for i in A.items.values() if i.props.get("kind") == "spring")
    states = [demo.state("kbd", v) for v in np.linspace(0, 1, 7)] + [demo.state("cam", v) for v in np.linspace(0, 360, 41)]
    # kbd 在示範流程會停在終點；玩具機構的曲線在 1 秒之後保持不變
    aim_dir, len_err, sp_err = 0.0, 0.0, 0.0
    L0 = float(np.linalg.norm(p2 - p1))
    d0 = link.R.T @ (p2 - link.t)
    for st in states:
        pose = A.fk(st)
        R, t = pose[link.name]
        Rs, ts = pose[slide.name]
        end = Rs @ (slide.R.T @ (p2 - slide.t)) + ts
        u = R @ d0 / np.linalg.norm(d0)
        w = end - t
        aim_dir = max(aim_dir, float(np.linalg.norm(np.cross(u, w / np.linalg.norm(w)))))
        len_err = max(len_err, abs(float(np.linalg.norm(w)) - L0))
        v = A.verts(sp.name, st)
        Rq, tq = pose[sp.name]
        top = Rq @ np.array((0, 0, np.linalg.norm(np.array((3.2, 0, 5.2)) - np.array((-6, 0, 0))) + A.value(sp.name, "key:len", st))) + tq
        Rc, tc = pose[crank.name]
        sp_err = max(sp_err, float(np.linalg.norm(Rc @ (crank.R.T @ (np.array((3.2, 0, 5.2)) - crank.t)) + tc - top)))
        assert len(v) == len(sp.mesh.v)
    check("連桿指向誤差（弧度）", aim_dir, 2e-5)
    print(f"      玩具連桿兩端距離變化 {len_err:.2f} in（曲柄與滑座互不相干，本來就不等長）")
    check("彈簧上端與接點距離（吋）", sp_err, 4e-4)
    made = scene.export(A, materials.get)
    import bpy
    worst, vw = 0.0, 0.0
    for st in states:
        scene.set_state(**st)
        dg = bpy.context.evaluated_depsgraph_get()
        pose = A.fk(st)
        for n, ob in made.items():
            m = np.array(ob.evaluated_get(dg).matrix_world)
            R, t = pose[n]
            worst = max(worst, float(np.abs(m[:3, :3] - R).max()), float(np.abs(m[:3, 3] / 25.4 - t).max()))
        ob = made[sp.name].evaluated_get(dg)
        me = ob.to_mesh()
        co = np.empty(3 * len(me.vertices))
        me.vertices.foreach_get("co", co)
        vw = max(vw, float(np.abs(co.reshape(-1, 3) / 25.4 - A.verts(sp.name, st)).max()))
        ob.to_mesh_clear()
    check("numpy fk 與 Blender 矩陣（吋／無因次）", worst, 2e-6)
    check("彈簧形狀鍵與 Blender 網格（吋）", vw, 5e-6)
    check("第二主控座標架數量", abs(len(slide.pivots) - 1), 0)
    check("油孔紀錄", abs(len(A.oils) - 1), 0)
    # 銷孔 π·.252²·.4 ＝ .080、油孔柱段 π·.0625²·.55 ＝ .007 立方吋；倒角只會讓差值更大
    vol = g.signed_volume(crank.mesh) - g.signed_volume(crank.final)
    check("銷孔與油孔體積（立方吋，少切的量）", max(0.0, .0865 - vol), 0)
    inside_test()
    depth_test()
    sys.stdout.flush()
    if not all(OK):
        os._exit(1)
    print(f"{len(OK)}/{len(OK)} 通過")


main()
