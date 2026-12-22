"""幾何核心自我測試：blender -b --python-exit-code 1 --python tools/test_geom.py"""
import math
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from linotype import geom as g  # noqa: E402

bad = 0


def chk(name, m, vol=None, tol=0.02):
    global bad
    d = g.edge_defects(m)
    v = g.signed_volume(m)
    ok = d == 0 and v > 0 and (vol is None or abs(v - vol) <= tol * abs(vol))
    bad += not ok
    print(f"{'OK ' if ok else 'BAD'} {name:28s} v={len(m.v):6d} f={len(m.f):6d} vol={v:.5f}"
          f"{'' if vol is None else f' / {vol:.5f}'} defects={d}")


t0 = time.time()
chk("box", g.box(0, 2, 0, 1, 0, .5), 1.0)
chk("box ch", g.box(0, 2, 0, 1, 0, .5, ch=.03))
chk("extrude holes", g.ex("x", g.rrect(0, 0, 3, 2, .4), 0, .5, [g.circle(1, 1, .3), g.circle(2, 1, .3)], ch=.03))
chk("extrude y", g.ex("y", g.rect(0, 0, 3, 2), 0, .5, [g.circle(1, 1, .3)]), (6 - math.pi * .09) * .5)
chk("cyl bore", g.cyl((0, 0, 0), (3, 1, 2), .5, bore=.2, ch=.03))
chk("cyl", g.cyl((0, 0, 0), (0, 0, 2), .5), math.pi * .25 * 2)
chk("sphere", g.sphere((1, 2, 3), .5), 4 / 3 * math.pi * .125, .04)
chk("turned", g.turned((0, 0, 0), (1, 0, 0), [(0, .5), (.5, .5), (.5, .3), (2, .3)]))
chk("lever", g.ex("x", g.thick([(0, 0), (3, 1), (6, 0)], [1, .6, .8], r=1), 0, .4))
chk("rod", g.rod([(0, 0, 0), (2, 0, 0), (2, 2, 0), (2, 2, 3)], .125, .4))
chk("strap", g.strap([(0, 0, 0), (2, 0, 0), (2, 0, 3)], .75, .125, .3, ref=(0, 1, 0)))
chk("spring closed", g.helix_spring(3, 1, .12, 6))
chk("spring hook", g.helix_spring(5, .8, .1, 12, "hook"))
chk("spur 132", g.extrude(g.gear_profile(132, 8, backlash=.005), 0, 1, [g.circle(0, 0, 7.5)]))
chk("spur 12", g.extrude(g.gear_profile(12, 8, shift=.5, backlash=.005), 0, 1, [g.circle(0, 0, .4)]))
p, q, n = g.bevel_teeth(14, 7.5, 7.595, 1.0)
chk("bevel 14", g.loft([p, p * q]))
a = g.box(-2, 2, -2, 2, 0, 1)
tools = [g.cyl((x, y, -1), (x, y, 2), .3) for x in (-1, 0, 1) for y in (-1, 1)] + [g.box(-1.2, 1.2, -.2, .2, .5, 2)]
b = g.cut(a, *tools)
chk("bool diff", b, 16 - 6 * math.pi * .09 - 2.4 * .4 * .5)
chk("bool union", g.union(g.box(0, 1, 0, 1, 0, 1), g.box(.5, 1.5, .5, 1.5, .5, 1.5)), 1.875)
chk("bevel convex", g.bevel_convex(b, .04))
chk("text", g.text_mesh("LINOTYPE", 1.0, .1))
chk("letter A", g.text_mesh("A", 1.0, .1))
# 鑄件減面：體積、封閉性、外形偏差（95 % ≤ .008 吋＝.2 mm，最大 ≤ .04 吋＝1 mm）、點數
parts = [g.box(0, 9, 0, 7, 0, .8), g.box(0, .8, 0, 7, 0, 8), g.cyl((4, 3, 0), (4, 3, 5), 1.4)]
full = g.weld(g._eval_modifiers(g.union(*parts), [("NODES", dict(node_group=g._sdf_group(.045, .35, .10, .03)))]), 1e-6)
c = g.casting(*parts)
chk("casting", c, abs(g.signed_volume(full)), .002)
dv = g.deviation(full, c)
ok = np.quantile(dv, .95) <= .008 and dv.max() <= .040 and len(c.v) < .25 * len(full.v)
bad += not ok
print(f"{'OK ' if ok else 'BAD'} casting {len(full.v)} → {len(c.v)} 點；偏差 95% {np.quantile(dv, .95) * 25.4:.3f} mm、最大 {dv.max() * 25.4:.3f} mm")
print("time %.2f s, bad=%d" % (time.time() - t0, bad))
sys.exit(1 if bad else 0)
