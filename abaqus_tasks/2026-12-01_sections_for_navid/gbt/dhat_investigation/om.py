import sys, numpy as np, scipy.linalg as sla
sys.path.insert(0, "/home/claude/paper2pinnaya/solver")
import aya_gbt_v32 as m
mat = m._STUDY_MATS["cfrp"]; lay = [45, -45, -45, 45]
shape = sys.argv[1]
nodes, walls, cells, f = m.make_section(shape, dict(a=50.0, b=100.0, a1=20.0, a2=30.0), mat, lay, lay, 0.25, 0.25)
cfg = dict(material=mat, layup=lay, nodes=nodes, walls=walls, cells=cells, family=f, shape=shape, layup_b=lay, layup_s=lay)
sec = m.GBTSection(cfg, 2.5, "CSTMR", 8)
two = []
for n in range(sec.N):
    ts = np.array([s_["t"] for s_ in sec.S if n in (s_["a"], s_["b"])])
    sv = np.linalg.svd(ts.T, compute_uv=False)
    r = sla.orth(ts.T).shape[1]
    if r == 2: two.append((n, tuple(np.round(sec.X[n], 2)), len(ts), sv[-1]))
print(shape, "nodes with 2 M-x vectors:", len(two))
for t in two[:14]: print("  node %d at %s, %d segments, 2nd singular value %.2e" % t)
