"""Blind GBT values (frozen solver) for the default case of the section files:
Sym1 [45/-45/-45/45] x 0.25 mm, L = 500 mm, end condition from the command line
(SS or CC; the GBT code has no CS option). Computed before any Abaqus run."""
import sys, time
sys.path.insert(0, "solver")
import aya_gbt_v32 as m
BC = sys.argv[1] if len(sys.argv) > 1 else "SS"
mat = m._STUDY_MATS["cfrp"]; lay = [45, -45, -45, 45]
solver, fam, meth, seg, hx = m._gbt_opts({})
for name, shape in (("C", "c"), ("T", "t"), ("I", "i"), ("Z", "z"), ("RHS", "box"), ("L", "l"), ("Single hat", "hat"), ("Double hat", "dhat")):
    if shape in ("hat", "dhat"):
        nodes, walls, cells, f = m.make_section(shape, dict(a=50.0, b=100.0, a1=20.0, a2=30.0), mat, lay, lay, 0.25, 0.25)
        cfg = dict(material=mat, layup=lay, nodes=nodes, walls=walls, cells=cells, family=f, shape=shape, layup_b=lay, layup_s=lay)
    else:
        cfg = m._study_cfg(shape, mat, lay)
    t0 = time.time()
    sec = m.GBTSection(cfg, seg, fam, m.GBT_NMIN)
    r = m.gbt_fsm_solve(sec, 500.0, BC, method=("sine" if (meth == "sine" and BC == "SS") else "spline"), hx=min(hx, 500.0 / 20.0))
    pr = r["participation"]; dom = max(pr, key=pr.get)
    print(f"{BC} {name:>11}: P_cr = {r['P']:10.3f} N   dominant family {dom} ({100*pr[dom]:.0f} %)   {time.time()-t0:.1f} s", flush=True)
print("solver", solver, "families", fam, "method", meth)
