import sys, time
sys.path.insert(0, "/home/claude/paper2pinnaya/solver")
import aya_gbt_v32 as m
mat = m._STUDY_MATS["cfrp"]; lay = [45, -45, -45, 45]
shape, solver = sys.argv[1], sys.argv[2]
nodes, walls, cells, f = m.make_section(shape, dict(a=50.0, b=100.0, a1=20.0, a2=30.0), mat, lay, lay, 0.25, 0.25)
pb = [(x, 0.25) for x in lay]
for w in walls: w["plies"] = pb                        # every wall the same laminate (1 mm)
cfg = dict(material=mat, layup=lay, nodes=nodes, walls=walls, cells=cells, family=f, shape=shape, layup_b=lay, layup_s=lay)
t0 = time.time()
if solver == "strip":
    r = m.unified_member_buckling(cfg, 500.0, "SS"); P = r["P"]
else:
    sec = m.GBTSection(cfg, 2.5, solver, 8); P = m.gbt_fsm_solve(sec, 500.0, "SS", method="spline", hx=10.0)["P"]
print(shape, "uniform t", solver, round(P, 2), round(time.time() - t0), "s", flush=True)
