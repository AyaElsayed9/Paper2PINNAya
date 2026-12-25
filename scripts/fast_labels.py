"""Comment #51 (25 Dec 2026): labels without 400 iterations.  Cross-ply symmetry designs with stored labels (400 block-LOBPCG iterations).
 A: direct: Cholesky factor of K in the cleaned space, block Lanczos from 8 random vectors, G matrix-free, until eta_K <= 1e-5 (3 modes)
 B: project the three full GBT modes onto the shared space (least squares in the K metric, same factor), then 0 / 1 / 2 / 3 such steps
Loads compared with the stored labels N_ritz and with full GBT.  Two threads.  -> results/fast_labels.json
 python3 scripts/fast_labels.py <sid> ..."""
import json, sys, time, warnings
from pathlib import Path
import numpy as np, torch, scipy.linalg as sla
from scipy.sparse.linalg import lobpcg, LinearOperator
sys.path[:0] = ["src", "tool", "scripts"]; warnings.filterwarnings("ignore")
from pinnbuck import epinn, opio
from certify_final import class_transforms, dense_K_fast
import os; torch.set_num_threads(int(os.environ.get("THREADS", "2"))); tag = "symmetry_crossply_SS_v2"; OUT = Path(os.environ.get("OUT", "results/fast_labels.json")); out = json.load(open(OUT)) if OUT.exists() else {}
flat = lambda A: torch.cat([x.reshape(x.shape[0], -1) for x in A], 1)
for sid in sys.argv[1:]:
    op = opio.load(f"data/operators/{tag}/train/{sid}.pkl"); L = torch.load(f"data/exact_targets/{tag}/train/{sid}.pt", weights_only=False)
    t0 = time.perf_counter(); d = epinn.prepare(op); rs = d.rs; t_prep = time.perf_counter() - t0
    t0 = time.perf_counter(); Tc = class_transforms(rs, 1e-12); kc, nb = rs.k, [T.shape[1] for T in Tc]; nt = sum(k * b for k, b in zip(kc, nb))
    Kt = dense_K_fast(rs, Tc); Lk = sla.cholesky(Kt, lower=True); t_fac = time.perf_counter() - t0
    Ki = lambda v: sla.cho_solve((Lk, True), v)
    dual = lambda D: flat([torch.einsum("rkf,fj->rkj", Do, torch.as_tensor(T)) for Do, T in zip(D, Tc)]).numpy().T
    def old(Y):
        Y = torch.as_tensor(np.ascontiguousarray(Y.T)); r, o = [], 0
        for k, b, T in zip(kc, nb, Tc): r.append(torch.einsum("rkj,fj->rkf", Y[:, o:o + k * b].reshape(-1, k, b), torch.as_tensor(T))); o += k * b
        return r
    Gm = lambda Y: dual(rs.apply_G(old(Y.reshape(nt, -1))))
    Go = LinearOperator((nt, nt), matvec=lambda v: Gm(v).ravel(), matmat=Gm, dtype=float); Mo = LinearOperator((nt, nt), matvec=Ki, matmat=Ki)
    def ritz(Y):
        KY, GY = Kt @ Y, Gm(Y); w, C = sla.eigh(Y.T @ GY, Y.T @ KY); C = C[:, ::-1][:, :3]; w = w[::-1][:3]; R = GY @ C - (KY @ C) * w
        return w, np.sqrt((R * Ki(R)).sum(0)) / w, Y @ C
    ref = np.asarray(L["N_ritz"])[:3]; rec = dict(n=rs.n, kept=nt, t_prep=t_prep, t_factor=t_fac, t_label=L["time"], N_full=float(op.lam_full), label_vs_full=100 * (ref[0] / op.lam_full - 1))
    t0 = time.perf_counter(); k = 0; ort = lambda Y: sla.solve_triangular(sla.cholesky(Y.T @ (Kt @ Y), lower=True), Y.T, lower=True).T
    V = [ort(Ki(np.random.default_rng(0).standard_normal((nt, 8))))]                       # block Lanczos for K^-1 G, full K-orthogonalisation
    while True:
        W = Ki(Gm(V[-1])); B_ = np.hstack(V); KB = Kt @ B_
        for _ in (0, 1): W = W - B_ @ (KB.T @ W)
        V.append(ort(W)); k += 1
        if k % 4 == 0:
            w, e, Y = ritz(np.hstack(V))
            if e.max() < 1e-5 or k >= 24: break
    rec["A"] = dict(steps=k, t=time.perf_counter() - t0, eta_K=e.tolist(), dN_label=(100 * (1 / w / ref - 1)).tolist(), err_full=100 * (1 / w[0] / op.lam_full - 1)); NA = 1 / w
    t0 = time.perf_counter(); Q = torch.as_tensor(np.asarray(op.teacher, float)); K4 = torch.as_tensor(op.K.reshape(3, op.nm, 3, op.nm))
    Yp = Ki(dual(rs.dual(torch.einsum("dmen,rezn->rdzm", K4, Q)))); rec["B"] = {"t_project": time.perf_counter() - t0}
    x = rs.random(1); chk = rs.dual(torch.einsum("dmen,rezn->rdzm", K4, rs.field(x))); rec["K_check"] = float(max((a - b).abs().max() / b.abs().max() for a, b in zip(chk, rs.apply_K(x))))
    for k in (0, 1, 2, 3):
        t0 = time.perf_counter(); Z = Yp if not k else lobpcg(Go, Yp, B=Kt, M=Mo, maxiter=k, tol=1e-15, largest=True)[1]; t1 = time.perf_counter() - t0; w, e, _ = ritz(Z)
        rec["B"][str(k)] = dict(t=t1, eta_K=e.tolist(), dN_A=(100 * (1 / w / NA - 1)).tolist(), dN_label=(100 * (1 / w / ref - 1)).tolist())
    out[sid] = rec; json.dump(out, open(OUT, "w"), indent=1, default=float)
    print(sid, "bs", round(op.params["bs"], 1), "beta", round(op.params["beta"], 2), "n", rs.n, nt, f"| label {L['time']:.0f}s vs full {rec['label_vs_full']:+.4f} % | prep {t_prep:.1f} factor {t_fac:.1f} Kcheck {rec['K_check']:.0e}")
    print("   A", rec["A"]["steps"], f"{rec['A']['t']:.1f}s etaK {max(rec['A']['eta_K']):.1e} vs full {rec['A']['err_full']:+.4f} vs label", np.round(rec["A"]["dN_label"], 4))
    print("   B project %.1fs" % rec["B"]["t_project"], {k: (round(v["t"], 1), f"{max(v['eta_K']):.1e}", np.round(v["dN_label"], 4).tolist()) for k, v in rec["B"].items() if k != "t_project"}, flush=True); del op, d, rs, Kt, Lk

# note: a first version of A with scipy lobpcg from raw random vectors did not converge in 40 steps (25 Dec)
