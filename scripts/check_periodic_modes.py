import sys, numpy as np
sys.path.insert(0, "src")
from pinnbuck.basis import reference_sample
from pinnbuck.oracle import omega_panel
from pinnbuck.solver import configure
for bs in (150.0, 285.5):
    s = reference_sample("periodic", bs=bs)
    with configure(OMEGA_SIDE_BC="periodic") as m:
        sec = m.omega_gbt_section(omega_panel(s))
        S3 = np.vstack([sec.U, sec.Th])
        R = sec._constraint_rows(sec.U, sec.Th)
        res = np.abs(R @ S3).max(axis=0)
        N = sec.N
        print(f"bs={bs}: N={N}, conventional modes={S3.shape[1]}, 3N-3={3*N-3}, "
              f"rank={np.linalg.matrix_rank(S3)}, max|R v| over all modes={res.max():.1e}")
