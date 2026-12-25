"""Comment #60 (25 Dec 2026): N_cr of the periodic SS cell for a cell that is really free to widen.  Spline strip solver of the frozen aya_gbt_v32.py,
whose option OMEGA_PERIODIC_MACRO adds the constant jumps of U1 (transverse extension) and U3 (in-plane shear) between the side edges, in the pre-buckling and the
buckling step.  Solver file unchanged; variants are set from outside:
 fixed   : constant width (all Paper-2 results)          free    : both jumps
 free_U1 : transverse jump only                          fixed_us: constant width, uniform end shortening (U3 of the loaded end common), same total load
 free_us : transverse jump and uniform end shortening    free_pre: both jumps in the pre-buckling state only, buckling step with constant width (as a periodic GBT basis has it)
 python3 scripts/free_width.py <layup> <bs> <beta> <variants,comma> ...   -> results/free_width.csv (appends)"""
import csv, sys, time
from pathlib import Path
sys.path[:0] = ["src", "manuscript"]
from pinnbuck.designspace import Sample, FAMILIES, VALIDATED_LAYUPS
from pinnbuck.oracle import omega_panel
from pinnbuck.solver import configure
LAY = {"crossply": VALIDATED_LAYUPS["omega"]["Cross-ply"], "quasiiso": ([45, -45, 0, 90, 90, 0, -45, 45], [45, -45, 0, 90, 0, -45, 45]),
       "zerorich": ([45, 0, -45, 0, 0, -45, 0, 45], [45, 0, -45, 0, -45, 0, 45]), "pm45": VALIDATED_LAYUPS["omega"]["Sym1"]}
F = Path("results/free_width.csv"); new = not F.exists()
done = set() if new else {(r["layup"], float(r["bs"]), float(r["beta"]), r["variant"]) for r in csv.DictReader(open(F))}
with open(F, "a", newline="") as fh:
    w = csv.DictWriter(fh, ["layup", "bs", "beta", "variant", "N1", "N2", "m1", "m2", "mode", "ndof", "time_s"]); new and w.writeheader()
    for a in sys.argv[1:]:
        lay, bs, be, vs = a.split(":"); bs, be = float(bs), float(be); sk, st = LAY[lay]
        s = Sample("omega", dict(bs=bs, beta=be, bc="SS", side="periodic"), {"skin": [float(x) for x in sk], "stringer": [float(x) for x in st]}, dict(FAMILIES["omega"]["fixed"]))
        for v in vs.split(","):
            if (lay, bs, be, v) in done: continue
            with configure(OMEGA_SIDE_BC="periodic", OMEGA_MESH="standard", OMEGA_PERIODIC_MACRO=v.startswith("free")) as m:
                orig = m._omega_spline_supports
                def sup(M, panel, links, bc):
                    fixed, merge = orig(M, panel, links, bc)
                    if v in ("free_U1", "free_us"): M.jumps = M.jumps[:1]
                    if v in ("fixed_us", "free_us"):
                        sl = {x for x, _ in links}; sL, sR = panel["sides"]; e = M.nb - 1
                        merge = [g for g in merge if g != [(sR, 0, e), (sL, 0, e)]] + [[(n, 0, e) for n in range(M.N) if n not in sl]]
                    if v == "free_us": M.jumps = [[t for t in M.jumps[0]]]
                    if v == "free_pre":
                        import numpy as np, scipy.sparse.linalg as spla
                        def buckle(fixed, f, merge=(), nev=2, return_modes=False, tol=1e-10):
                            K = M.stiffness(); C = M.reduction(fixed, merge); Kr = (C.T @ K @ C).tocsc(); u = C @ spla.splu(0.5 * (Kr + Kr.T)).solve(C.T @ f)
                            Nr = M.resultants(u); M.jumps = None; fx = set(fixed) - {(panel["sides"][1], 1, M.nb - 1)}; C = M.reduction(fx, merge)
                            Kr = (C.T @ K @ C).tocsc(); Kr = 0.5 * (Kr + Kr.T); Gr = (C.T @ M.geometric(Nr) @ C).tocsc(); Gr = 0.5 * (Gr + Gr.T); lu = spla.splu(Kr)
                            mu, V = spla.eigsh(Gr, k=nev, M=Kr, Minv=spla.LinearOperator(Kr.shape, matvec=lu.solve, dtype=float), which="LA", ncv=max(2 * nev + 16, 20), tol=tol)
                            o = np.argsort(-mu); return 1 / mu[o], dict(u=u, N=Nr, modes=[C @ V[:, i] for i in o])
                        M.buckle = buckle
                    return fixed, merge
                m._omega_spline_supports = sup; t = time.time()
                try: md, info = m.omega_spline_eigs(omega_panel(s), be * bs, "SS", nmodes=2)
                finally: m._omega_spline_supports = orig
            r = dict(layup=lay, bs=bs, beta=be, variant=v, N1=round(md[0][0], 4), N2=round(md[1][0], 4), m1=md[0][1], m2=md[1][1], mode=info["mode_type"], ndof=info["ndof"], time_s=round(time.time() - t, 1))
            w.writerow(r); fh.flush(); print(r, flush=True)
