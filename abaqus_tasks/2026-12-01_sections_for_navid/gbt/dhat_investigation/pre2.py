import sys, numpy as np
sys.path.insert(0, "/home/claude/paper2pinnaya/solver")
import aya_gbt_v32 as m
mat = m._STUDY_MATS["cfrp"]; lay = [45, -45, -45, 45]
_, fam0, meth, seg, hx = m._gbt_opts({})
shape, fam = sys.argv[1], sys.argv[2]
nodes, walls, cells, f = m.make_section(shape, dict(a=50.0, b=100.0, a1=20.0, a2=30.0), mat, lay, lay, 0.25, 0.25)
cfg = dict(material=mat, layup=lay, nodes=nodes, walls=walls, cells=cells, family=f, shape=shape, layup_b=lay, layup_s=lay)
sec = m.GBTSection(cfg, seg, fam, m.GBT_NMIN)
r = m.gbt_fsm_solve(sec, 500.0, "SS", method="spline", hx=min(hx, 25.0), pre_only=True)
Pxx, Pss, Pxs = r["pre"]; xg = r["lb"].xg
for name, P in (("Nxx", Pxx), ("Nss", Pss), ("Nxs", Pxs)):
    i, j = np.unravel_index(np.argmax(abs(P)), P.shape)
    print(shape, fam, name, "max|.| %.5f at x = %.1f" % (abs(P).max(), xg[i]), " min %.5f max %.5f" % (P.min(), P.max()))
# Nxx along x at the point of max
prof = Pxx.max(axis=1); prof2 = Pxx.min(axis=1)
idx = np.linspace(0, len(xg)-1, 11).astype(int)
print("x:", [round(xg[k]) for k in idx]); print("Nxx max:", [round(prof[k],5) for k in idx]); print("Nxx min:", [round(prof2[k],5) for k in idx])
