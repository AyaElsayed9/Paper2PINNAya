"""Comment #56 (25 Dec 2026): reduced-basis / POD-Galerkin baseline.  Cross-ply symmetry, 40 unseen test designs, operators and labels on disk.
Global basis: SVD of the three lowest label modes of the first NL training designs (unit vectors in the network's whitened coordinates, energy metric;
same transfer between designs as 'nearest labelled design' in cost_study.py), first r vectors.  Online: Rayleigh-Ritz of the design in that span
(load N_RB, an upper bound in the shared space), its 8 lowest vectors start the same check (cost_study.trace, stop eta <= 5 %).  Two threads, as there.
 -> results/rb_baseline/symmetry_crossply_SS_v2.csv (resumable)"""
import csv, json, sys, time
from pathlib import Path
import numpy as np, torch
sys.path[:0] = ["src", "scripts"]; torch.set_num_threads(2)
from pinnbuck import epinn, opio
import cost_study
tag = "symmetry_crossply_SS_v2"; epinn.INPUT_COLS = [0, 1]; OUT = Path("results/rb_baseline"); OUT.mkdir(exist_ok=True); fc = OUT / f"{tag}.csv"
CASES = [(10, 30), (40, 120), (120, 30), (120, 60), (120, 120), (120, 240), (120, 360)]; t0 = time.time(); budget = float(sys.argv[1])
tab = list(csv.DictReader(open(f"results/expert_tables/{tag}_train.csv")))[:120]; fT = Path("/tmp/rb_T.pt")
if not fT.exists():
    L = []
    for r in tab:
        op = opio.load(f"data/operators/{tag}/train/{r['sid']}.pkl"); L.append((epinn.design_sel(op, epinn.layout_labels(op)), torch.load(f"data/exact_targets/{tag}/train/{r['sid']}.pt", weights_only=False)["T"][:3].double()))
    n = max(int(s.max()) for s, _ in L) + 1; F = torch.zeros(3 * len(L), n, dtype=torch.float64)
    for i, (s, T) in enumerate(L): F[3 * i:3 * i + 3, s] = T
    torch.save(F, fT); print("labels loaded", F.shape, round(time.time() - t0), "s", flush=True)
F = torch.load(fT); POD = {}
for NL in {c[0] for c in CASES}:
    w, V = torch.linalg.eigh(F[:3 * NL] @ F[:3 * NL].T); o = torch.argsort(w, descending=True); w, V = w[o], V[:, o]; POD[NL] = (V.T @ F[:3 * NL]) / w.clamp(min=1e-14).sqrt()[:, None]
    print(NL, "labels: POD energy outside r", {r: f"{float(w[r:].sum() / w.sum()):.1e}" for r in (30, 60, 120, 240) if r < 3 * NL}, flush=True)
done = {(r["sid"], int(r["NL"]), int(r["r"])) for r in csv.DictReader(open(fc))} if fc.exists() else set()
new = not fc.exists(); fh = open(fc, "a", newline=""); W = csv.DictWriter(fh, ["sid", "bs", "beta", "N_full", "NL", "r", "N_rb", "t_rb", "k5", "N5", "t_check", "eta0"]); new and W.writeheader()
for f in sorted(Path(f"data/operators/{tag}/test").glob("*.pkl")):
    todo = [c for c in CASES if (f.stem, *c) not in done]
    if not todo or time.time() - t0 > budget: continue
    d = epinn.prepare(opio.load(f)); rs = d.rs; m = int(d.sel.max()) + 1
    for NL, r in todo:
        B = POD[NL][:r]; B = torch.cat([B, torch.zeros(len(B), max(0, m - B.shape[1]), dtype=B.dtype)], 1)[:, d.sel]
        t = time.perf_counter(); X = d.fm.color(B); K = torch.zeros(r, r, dtype=torch.float64); G = K.clone()
        for i in range(0, r, 40):
            A = rs.unflat(X[i:i + 40]); K[:, i:i + 40] = X @ rs.flat(rs.apply_K(A)).T; G[:, i:i + 40] = X @ rs.flat(rs.apply_G(A)).T
        K, G = .5 * (K + K.T), .5 * (G + G.T); s = K.diag().rsqrt(); lam, U = torch.linalg.eigh(s[:, None] * K * s); keep = lam > 1e-12 * lam.max(); Q = s[:, None] * U[:, keep] / lam[keep].sqrt()
        mu, C = torch.linalg.eigh(Q.T @ G @ Q); C = (Q @ C).flip(1)[:, :8]; Nrb = 1 / float(mu[-1]); X0 = rs.unflat(C.T @ X); trb = time.perf_counter() - t
        Ns, et, ts = cost_study.trace(rs, X0, d.em.solve); k = next(i for i, v in enumerate(et) if v <= .05)
        W.writerow(dict(sid=f.stem, bs=d.params["bs"], beta=d.params["beta"], N_full=d.lam_full, NL=NL, r=r, N_rb=Nrb, t_rb=trb, k5=k, N5=Ns[k], t_check=ts[k], eta0=et[0]))
    fh.flush(); del d, rs
fh.close(); R = list(csv.DictReader(open(fc)))
for NL, r in CASES:
    q = [x for x in R if (int(x["NL"]), int(x["r"])) == (NL, r)]
    if q:
        g = lambda k: np.array([float(x[k]) for x in q]); e = 100 * (g("N_rb") / g("N_full") - 1); e5 = 100 * (g("N5") / g("N_full") - 1)
        print(f"NL {NL} r {r} n={len(q)} | RB load mean {e.mean():.2f} med {np.median(e):.2f} max {e.max():.2f} | start->5 %: steps {g('k5').mean():.2f} max {g('k5').max():.0f}, err {e5.mean():.2f}/{e5.max():.2f} | t_rb {g('t_rb').mean():.2f} + check {g('t_check').mean():.2f} s | eta0<=5 %: {(g('eta0')<=.05).sum()}")
