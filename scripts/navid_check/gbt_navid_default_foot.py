import sys, time, numpy as np
sys.path.insert(0, "src")
from pinnbuck.solver import configure
mat = {"type": "orthotropic", "E1": 180000.0, "E2": 70000.0, "G12": 3500.0, "G13": 3500.0, "G23": 3000.0, "nu12": 0.27}
skin = [10, 70, 70, 10, 10, 70, 70, 10]; stf = [10, 70, 70, 10, 10, 70, 70]
spec = dict(material=mat, pskin=[(a, 0.2) for a in skin], pstiff=[(a, 0.2) for a in stf], b3=30.0, h=35.0, theta=30.0)
for side in ("symmetry", "periodic"):
    with configure(OMEGA_SIDE_BC=side) as m:
        pan = m.make_omega_panel(220.0, None, [], [], spec=spec)
        t = time.time(); r = m.omega_gbt_buckling(pan, 352.0, bc="SS", nmodes=3)
        print(side, "b1 =", pan["info"]["b1"], "ht =", round(pan["info"]["ht"], 3), "->", r if not isinstance(r, dict) else {k: r[k] for k in list(r)[:3]}, f"{time.time()-t:.1f}s")
