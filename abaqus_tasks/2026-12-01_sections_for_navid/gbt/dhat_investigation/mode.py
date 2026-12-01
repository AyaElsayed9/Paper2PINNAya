import sys, numpy as np
sys.path.insert(0, "/home/claude/paper2pinnaya/solver")
import aya_gbt_v32 as m
mat = m._STUDY_MATS["cfrp"]; lay = [45, -45, -45, 45]
_, fam0, meth, seg, hx = m._gbt_opts({})
shape, fam = sys.argv[1], sys.argv[2]
nodes, walls, cells, f = m.make_section(shape, dict(a=50.0, b=100.0, a1=20.0, a2=30.0), mat, lay, lay, 0.25, 0.25)
cfg = dict(material=mat, layup=lay, nodes=nodes, walls=walls, cells=cells, family=f, shape=shape, layup_b=lay, layup_s=lay)
sec = m.GBTSection(cfg, seg, fam, m.GBT_NMIN)
r = m.gbt_fsm_solve(sec, 500.0, "SS", method="spline", hx=min(hx, 25.0), return_mode=True, nev=3)
lb, C = r["lb"], r["coef"]
print(shape, fam, "eigs", [round(e, 1) for e in r["eigs"]])
A = np.asarray(lb.B[0] @ C.T)                      # (nx, nm)
nip = sec.nip
F = np.einsum("pck,xk->xpc", sec.VW, A[:, :nip])   # v, w at sample points (nx, np, 2)
wmag = np.abs(F[..., 1])                           # |w|
prof = wmag.max(axis=1); prof /= prof.max()
idx = np.linspace(0, len(lb.xg) - 1, 13).astype(int)
print("x  :", [int(lb.xg[k]) for k in idx]); print("|w|:", [round(prof[k], 2) for k in idx])
k = int(np.argmax(wmag.max(axis=1)))
# per wall at the x of the maximum
npw = {}
for p_ in range(wmag.shape[1]):
    s = sec.S[p_ // 4]; npw.setdefault(s["w"], []).append(wmag[k, p_])
names = [w["part"] for w in walls]
print("at x = %.0f:" % lb.xg[k], {"%d %s" % (iw, names[iw]): round(max(v) / wmag[k].max(), 2) for iw, v in sorted(npw.items())})
# M rotation field
ks = [i for i, g in enumerate(sec.group) if g == "M"]
if ks:
    Mf = np.einsum("pck,xk->xpc", sec.E[:, 6:8, ks, 0], A[:, ks])
    print("max gamma_xz/gamma_sz (M):", np.abs(Mf).max(axis=(0, 1)))
