import sys, time
sys.path.insert(0, "solver")
import aya_gbt_v32 as m
mat = m._STUDY_MATS["cfrp"]; lay = [45, -45, -45, 45]
for shape in ("hat", "dhat"):
    nodes, walls, cells, f = m.make_section(shape, dict(a=50.0, b=100.0, a1=20.0, a2=30.0), mat, lay, lay, 0.25, 0.25)
    cfg = dict(material=mat, layup=lay, nodes=nodes, walls=walls, cells=cells, family=f, shape=shape, layup_b=lay, layup_s=lay)
    t0 = time.time()
    r = m.unified_member_buckling(cfg, 500.0, "SS")
    print(shape, "strip P =", round(r["P"], 3), r.get("m"), r.get("kind"), round(time.time() - t0, 1), "s", flush=True)
