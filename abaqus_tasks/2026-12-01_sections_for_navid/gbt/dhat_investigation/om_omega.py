import sys, numpy as np, scipy.linalg as sla
sys.path.insert(0, "/home/claude/paper2pinnaya/src")
from pinnbuck.basis import reference_sample
from pinnbuck.oracle import omega_panel
from pinnbuck.solver import configure
for side in ("periodic", "symmetry"):
    for bs in (150.0, 285.5):
        s = reference_sample("periodic", bs=bs)
        with configure(OMEGA_SIDE_BC=side) as m:
            sec = m.omega_gbt_section(omega_panel(s))
            bad = []
            for n in range(sec.N):
                ts = np.array([s_["t"] for s_ in sec.S if n in (s_["a"], s_["b"])])
                sv = np.linalg.svd(ts.T, compute_uv=False)
                if len(sv) > 1 and 0 < sv[-1] < 1e-8 and sla.orth(ts.T).shape[1] == 2:
                    bad.append(n)
            print(side, bs, "N", sec.N, "nmx", sec.nmx, "spurious M-x vectors:", len(bad))
