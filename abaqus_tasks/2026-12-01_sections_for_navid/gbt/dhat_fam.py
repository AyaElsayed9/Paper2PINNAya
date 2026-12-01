import sys, time
sys.path.insert(0, "solver")
import aya_gbt_v32 as m
mat = m._STUDY_MATS["cfrp"]; lay = [45, -45, -45, 45]
_, fam0, meth, seg, hx = m._gbt_opts({})
nodes, walls, cells, f = m.make_section("dhat", dict(a=50.0, b=100.0, a1=20.0, a2=30.0), mat, lay, lay, 0.25, 0.25)
cfg = dict(material=mat, layup=lay, nodes=nodes, walls=walls, cells=cells, family=f, shape="dhat", layup_b=lay, layup_s=lay)
print("cells", cells, "nodes", len(nodes), "walls", len(walls))
for fam in sys.argv[1:]:
    t0 = time.time()
    sec = m.GBTSection(cfg, seg, fam, m.GBT_NMIN)
    r = m.gbt_fsm_solve(sec, 500.0, "SS", method="spline", hx=min(hx, 25.0))
    pr = r["participation"]
    print(fam, round(r["P"], 2), {k: round(v, 2) for k, v in pr.items()}, round(time.time() - t0), "s", flush=True)
