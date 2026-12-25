"""Comment #61 (25 Dec 2026), cross-ply symmetry, 40 unseen designs, two threads, operators on disk.
(a) iterations / time of the check from random vectors and from the 120-label network at eta <= 5, 2, 1, 0.5 %;
(b) load of the shared model with pre-buckling forces predicted by POD + GP (scripts/prebuckling_pod.py, NL = 10, 40, 120 training designs): start = converged block with the exact forces,
    6 more iterations with the predicted forces.  -> results/check_cost61.csv (resumable)"""
import csv, sys, time
from pathlib import Path
import numpy as np, torch
sys.path[:0] = ["src", "scripts", "tool"]; torch.set_num_threads(2)
from pinnbuck import epinn, opio
from engine import _lobpcg
tag = "symmetry_crossply_SS_v2"; epinn.INPUT_COLS = [0, 1]; F = Path("results/check_cost61.csv"); t00 = time.time(); TOL = (.05, .02, .01, .005)
done = {r["sid"] for r in csv.DictReader(open(F))} if F.exists() else set(); new = not F.exists(); net = None
keys = ["sid", "bs", "beta", "N_full"] + [f"{s}_{q}{int(1000*t)}" for s in ("rnd", "net") for t in TOL for q in ("k", "t", "e")] + ["dN10", "dN40", "dN120"]
with open(F, "a", newline="") as fh:
    w = csv.DictWriter(fh, keys); new and w.writeheader()
    for f in sorted(Path(f"data/operators/{tag}/test").glob("*.pkl")):
        if f.stem in done or time.time() - t00 > float(sys.argv[1]): continue
        op = opio.load(f); d = epinn.prepare(op); rs = d.rs; r = dict(sid=f.stem, bs=op.params["bs"], beta=op.params["beta"], N_full=op.lam_full)
        if net is None: net = epinn.net_from_ckpt(torch.load(f"runs/experts/{tag}_hybrid_L120.pt", weights_only=False), d)
        for s in ("rnd", "net"):
            H = []; t0 = time.perf_counter()
            if s == "rnd": X = [x.double() for x in rs.random(8, gen=torch.Generator().manual_seed(0))]
            else:
                with torch.no_grad(): X = rs.unflat(d.fm.color(net(torch.as_tensor(d.x[None]))[0][0, :, d.sel].double()))
            X, N, eta, it = _lobpcg(rs, X, d.em.solve, .005 if s == "net" else .003, 60, lambda i, n, e: H.append((i, n, e, time.perf_counter() - t0)))
            for t in TOL:
                h = next((h for h in H if h[2] <= t), None)
                if h: r[f"{s}_k{int(1000*t)}"], r[f"{s}_t{int(1000*t)}"], r[f"{s}_e{int(1000*t)}"] = h[0], round(h[3], 3), round(100 * (h[1] / op.lam_full - 1), 4)
            if s == "rnd": X0 = X
        run = lambda: _lobpcg(rs, X0, d.em.solve, 0., 6, lambda *a: None)[1]
        ref = run(); keep = rs.wP; P0 = np.asarray(op.P, float); nc = keep[0].shape[1] // P0.shape[2]
        wt = np.asarray(keep[0])[:, ::nc] / np.where(P0[0] == 0, 1, P0[0]) if False else None
        for nl in (10, 40, 120):
            Pt = np.load(f"/tmp/Pt_{nl}_{f.stem}.npy").astype(float)
            new_ = [k * torch.as_tensor(np.repeat(np.where(np.abs(a) > 1e-14, b / np.where(np.abs(a) > 1e-14, a, 1), 1.), nc, axis=1)) for k, a, b in zip(keep, P0, Pt)]
            rs.wP = new_; r[f"dN{nl}"] = round(100 * (run() / ref - 1), 5)
        rs.wP = keep; w.writerow(r); fh.flush(); del d, rs, op
R = list(csv.DictReader(open(F))); g = lambda k: np.array([float(r[k]) for r in R if r[k]])
print(len(R)); [print(s, 100 * t, "k", g(f"{s}_k{int(1000*t)}").mean().round(1), g(f"{s}_k{int(1000*t)}").max(), "t", g(f"{s}_t{int(1000*t)}").mean().round(2), "err", g(f"{s}_e{int(1000*t)}").mean().round(3), g(f"{s}_e{int(1000*t)}").max().round(3), len(g(f"{s}_k{int(1000*t)}"))) for s in ("rnd", "net") for t in TOL]
[print("pre-buckling from", n, "designs: |dN| mean", abs(g(f"dN{n}")).mean().round(4), "max", abs(g(f"dN{n}")).max().round(4)) for n in (10, 40, 120)]
