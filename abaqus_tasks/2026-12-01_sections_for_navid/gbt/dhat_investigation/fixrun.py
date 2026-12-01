import sys, time
sys.path.insert(0, sys.argv[1])
import aya_gbt_v32 as m
mat = m._STUDY_MATS["cfrp"]; lay = [45, -45, -45, 45]
shape, bc = sys.argv[2], sys.argv[3]
nodes, walls, cells, f = m.make_section(shape, dict(a=50.0, b=100.0, a1=20.0, a2=30.0), mat, lay, lay, 0.25, 0.25)
cfg = dict(material=mat, layup=lay, nodes=nodes, walls=walls, cells=cells, family=f, shape=shape, layup_b=lay, layup_s=lay)
t0 = time.time(); sec = m.GBTSection(cfg, 2.5, "CSTMR", 8)
r = m.gbt_fsm_solve(sec, 500.0, bc, method="spline", hx=10.0)
print(sys.argv[1].split("/")[-1], shape, bc, "nmx", sec.nmx, "P", round(r["P"], 2), round(time.time() - t0), "s", flush=True)
