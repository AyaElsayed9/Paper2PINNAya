import sys, numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla
sys.path.insert(0, "/home/claude/paper2pinnaya/solver")
import aya_gbt_v32 as m
mat = m._STUDY_MATS["cfrp"]; lay = [45, -45, -45, 45]
shape, fam = sys.argv[1], sys.argv[2]
nodes, walls, cells, f = m.make_section(shape, dict(a=50.0, b=100.0, a1=20.0, a2=30.0), mat, lay, lay, 0.25, 0.25)
cfg = dict(material=mat, layup=lay, nodes=nodes, walls=walls, cells=cells, family=f, shape=shape, layup_b=lay, layup_s=lay)
sec = m.GBTSection(cfg, 2.5, fam, 8)
print("N", sec.N, "nip", sec.nip, "nm", sec.nm, "groups", {g: sec.group.count(g) for g in set(sec.group)})
# independence of the in-plane basis
U = sec.U; print("rank U", np.linalg.matrix_rank(U), "of", U.shape[1], " rank [U;Th]", np.linalg.matrix_rank(np.vstack([U, sec.Th])))
# section stiffness at one wave number: K(k) = sum A_de * k^(d+e) with signs (cosine/sine families ignored: magnitude test)
Kcs = m._gbt_Kcs(sec)
for lam in (30.0, 60.0, 200.0):
    k = np.pi / lam
    Kk = sum(A * k ** (d + e) for (d, e), A in Kcs.items())
    Kk = 0.5 * (Kk + Kk.T)
    ev = np.linalg.eigvalsh(Kk)
    print("half-wave %5.0f mm: #(|ev| < 1e-9 max) =" % lam, int((abs(ev) < 1e-9 * ev.max()).sum()), " next:", np.round(ev[(abs(ev) < 1e-9 * ev.max()).sum():][:3], 6))
k = np.pi / 60.0
Kk = sum(A * k ** (d + e) for (d, e), A in Kcs.items()); Kk = 0.5 * (Kk + Kk.T)
ev, V = np.linalg.eigh(Kk); nz = abs(ev) < 1e-9 * ev.max(); N0 = V[:, nz]
grp = np.array(sec.group)
P = {g: float((N0[grp == g] ** 2).sum()) for g in sorted(set(grp))}
print("null-space content by group:", {g: round(v, 2) for g, v in P.items() if v > 1e-6})
# which nodes carry the M part of the null space?
if "M" in P:
    ks = np.nonzero(grp == "M")[0]
    mx = ks[ks < sec.o_ms]; ms = ks[ks >= sec.o_ms]
    print("M-x part", round(float((N0[mx] ** 2).sum()), 2), " M-s part", round(float((N0[ms] ** 2).sum()), 2))
    wt = (N0[ms] ** 2).sum(axis=1)
    top = np.argsort(-wt)[:8]
    print("M-s nodes with most null content:", [(int(i), tuple(np.round(sec.X[i], 1)), round(float(wt[i]), 3)) for i in top])
