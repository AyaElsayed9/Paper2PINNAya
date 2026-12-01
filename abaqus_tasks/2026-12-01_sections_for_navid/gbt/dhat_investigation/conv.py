import sys, time
sys.path.insert(0, "/home/claude/paper2pinnaya/solver")
import aya_gbt_v32 as m
mat = m._STUDY_MATS["cfrp"]; lay = [45, -45, -45, 45]
shape, fam, seg, hx, nmin = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5])
nodes, walls, cells, f = m.make_section(shape, dict(a=50.0, b=100.0, a1=20.0, a2=30.0), mat, lay, lay, 0.25, 0.25)
cfg = dict(material=mat, layup=lay, nodes=nodes, walls=walls, cells=cells, family=f, shape=shape, layup_b=lay, layup_s=lay)
t0 = time.time(); sec = m.GBTSection(cfg, seg, fam, nmin)
r = m.gbt_fsm_solve(sec, 500.0, "SS", method="spline", hx=hx)
print(shape, fam, "seg", seg, "hx", hx, "nmin", nmin, "->", round(r["P"], 2), round(time.time() - t0), "s", flush=True)
