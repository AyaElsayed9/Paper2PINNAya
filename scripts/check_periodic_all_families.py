"""Periodicity check of every GBT mode family of the periodic omega cell
(frozen solver): side-node values must be equal for every mode."""
import sys, numpy as np
sys.path.insert(0, "src")
from pinnbuck.basis import reference_sample
from pinnbuck.oracle import omega_panel
from pinnbuck.solver import configure
for bs in (150.0, 285.5):
    s = reference_sample("periodic", bs=bs)
    with configure(OMEGA_SIDE_BC="periodic") as m:
        sec = m.omega_gbt_section(omega_panel(s))
        sL, sR = sec.sides; N = sec.N
        R = sec._constraint_rows(sec.U, sec.Th)
        conv = np.abs(R @ np.vstack([sec.U, sec.Th])).max()
        warp = np.abs(sec.Uw[sL] - sec.Uw[sR]).max()
        shear = np.abs(sec.Us[sL] - sec.Us[sR]).max() if sec.ns else 0.0
        om = sec.Om.reshape(N, 2, -1)
        mind_r = np.abs(om[sL] - om[sR]).max() if sec.nmx else 0.0
        mind_s = np.abs(sec.Ms[sL] - sec.Ms[sR]).max() if sec.nms else 0.0
        tL = [x["t"] for x in sec.S if sL in (x["a"], x["b"])]
        tR = [x["t"] for x in sec.S if sR in (x["a"], x["b"])]
        print(f"b_s={bs}: modes nip={sec.nip} ns={sec.ns} nmx={sec.nmx} nms={sec.nms} total={sec.nm}")
        print(f"  conventional in-plane |R v|max = {conv:.1e}")
        print(f"  warping of G/D modes  |u_L-u_R| = {warp:.1e}")
        print(f"  shear (S) modes       |u_L-u_R| = {shear:.1e}")
        print(f"  Mindlin rotation      |L-R|     = {mind_r:.1e}, Mindlin shear |L-R| = {mind_s:.1e}")
        print(f"  side-node wall tangents L {np.round(tL,6).tolist()} R {np.round(tR,6).tolist()}")
