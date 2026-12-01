import sys, time, numpy as np
sys.path.insert(0, "/home/claude/paper2pinnaya/solver")
import aya_gbt_v32 as m
mat = m._STUDY_MATS["cfrp"]; lay = [45, -45, -45, 45]
shape, fam, which = sys.argv[1], sys.argv[2], sys.argv[3]
nodes, walls, cells, f = m.make_section(shape, dict(a=50.0, b=100.0, a1=20.0, a2=30.0), mat, lay, lay, 0.25, 0.25)
cfg = dict(material=mat, layup=lay, nodes=nodes, walls=walls, cells=cells, family=f, shape=shape, layup_b=lay, layup_s=lay)
sec = m.GBTSection(cfg, 2.5, fam, 8)
r0 = m.gbt_fsm_solve(sec, 500.0, "SS", method="spline", hx=10.0, pre_only=True)
Pxx, Pss, Pxs = r0["pre"]
if which == "noNss": pre = (Pxx, 0 * Pss, Pxs)
elif which == "noNxs": pre = (Pxx, Pss, 0 * Pxs)
else: pre = (Pxx, 0 * Pss, 0 * Pxs)
t0 = time.time()
r = m.gbt_fsm_solve(sec, 500.0, "SS", method="spline", hx=10.0, pre=pre)
print(shape, fam, which, round(r["P"], 2), round(time.time() - t0), "s", flush=True)
