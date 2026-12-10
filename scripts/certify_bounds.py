"""Rigorous error bound and inertia check for the reduced GBT eigenproblem of one design (10 Dec 2026).

Measures, for one stored operator:
  1. the spectrum of the whitened stiffness L^-T K L^-1 and the near-dependent directions,
  2. the critical load of the reduced model after removing directions with whitened energy below tau*max,
     for several tau (does the removal change N_cr?), and how much G acts on the removed directions,
  3. a check (LOBPCG from random vectors, as in the tool) and, after every iteration, the estimate eta (M^-1 norm)
     and the rigorous bound eta_K = ||r||_{K^-1}/mu of the nearest load (in the truncated space),
  4. the cost of the inertia check: LDL^T factorisation of G_t - sigma I with sigma = mu (1 + eta_K) and the
     number of eigenvalues above sigma.
Usage: python3 scripts/certify_bounds.py data/operators/<tag>/test/<sid>.pkl [--tau 1e-10]
"""
import argparse, json, sys, time
from pathlib import Path
import numpy as np
import scipy.linalg as sla
import torch
sys.path.insert(0, "src")
from pinnbuck import epinn, opio


def dense(apply, rs, n, chunk=256):
    cols = []
    for i in range(0, n, chunk):
        I = torch.zeros(min(chunk, n - i), n, dtype=torch.float64)
        I[torch.arange(I.shape[0]), torch.arange(i, i + I.shape[0])] = 1.0
        cols.append(rs.flat(apply(rs.unflat(I))))
    A = torch.cat(cols, 0).numpy()
    return 0.5 * (A + A.T)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("op"); ap.add_argument("--tau", type=float, default=1e-10); ap.add_argument("--iters", type=int, default=20)
    ap.add_argument("--threads", type=int, default=1); ap.add_argument("--out", default="results/certify")
    a = ap.parse_args()
    torch.set_num_threads(a.threads)
    res = {}
    op = opio.load(a.op); d = epinn.prepare(op); rs = d.rs; n = rs.n
    res.update(sid=op.sid, bs=op.params["bs"], beta=op.params["beta"], n=n, N_full=float(op.lam_full))
    t = time.perf_counter(); K = dense(rs.apply_K, rs, n); res["t_dense_K"] = time.perf_counter() - t
    t = time.perf_counter(); G = dense(rs.apply_G, rs, n); res["t_dense_G"] = time.perf_counter() - t
    # whitening matrix: rows of C = colour(I), x = C^T y  ->  K_w = C K C^T
    C = d.fm.color(torch.eye(n, dtype=torch.float64)).numpy()
    Kw = C @ K @ C.T; Kw = 0.5 * (Kw + Kw.T)
    Gw = C @ G @ C.T; Gw = 0.5 * (Gw + Gw.T)
    del K, G
    t = time.perf_counter(); lam, V = np.linalg.eigh(Kw); res["t_eig_Kw"] = time.perf_counter() - t
    res["Kw_eig_max"] = float(lam.max()); res["Kw_eig_median"] = float(np.median(lam))
    res["Kw_eig_min"] = float(lam.min())
    for tau in (1e-14, 1e-12, 1e-10, 1e-8, 1e-6):
        keep = lam > tau * lam.max()
        Vk = V[:, keep] / np.sqrt(lam[keep])[None, :]            # K-orthonormal basis of the kept space
        Gt = Vk.T @ Gw @ Vk; Gt = 0.5 * (Gt + Gt.T)
        mu = np.linalg.eigvalsh(Gt)
        res[f"tau_{tau:g}"] = dict(n_kept=int(keep.sum()), N_cr=float(1 / mu[-1]), N2=float(1 / mu[-2]),
                                   err_vs_full_pct=float(100 * (1 / mu[-1] / op.lam_full - 1)))
        print(f"tau {tau:g}: kept {keep.sum()} of {n}, N_cr {1 / mu[-1]:.5f} ({100 * (1 / mu[-1] / op.lam_full - 1):+.4f} % vs full GBT)", flush=True)
    # G on the removed directions: largest |Rayleigh-type| value relative to the critical mu
    drop = lam <= a.tau * lam.max()
    if drop.any():
        Vd = V[:, drop]; Gd = Vd.T @ Gw @ Vd
        res["G_on_removed_norm_rel"] = float(np.linalg.norm(Gd, 2) / np.linalg.norm(Gw, 2))
    keep = ~drop
    Vk = V[:, keep] / np.sqrt(lam[keep])[None, :]
    Gt = Vk.T @ Gw @ Vk; Gt = 0.5 * (Gt + Gt.T); nt = Gt.shape[0]
    # M^-1 in these coordinates: M = identity in whitened coordinates -> in the kept K-orthonormal basis z (q_w = Vk z)
    # the M-norm of a dual vector r_w is ||r_w||; we evaluate eta exactly as the tool (whitened residual norm).
    mus_ref = np.linalg.eigvalsh(Gt); mu1 = mus_ref[-1]
    rng = np.random.default_rng(0); Z = np.linalg.qr(rng.standard_normal((nt, 8)))[0]
    P = None; hist = []
    for it in range(a.iters + 1):
        # Rayleigh-Ritz on span (K_t = I)
        H = Z.T @ Gt @ Z; S = Z.T @ Z
        w, Y = sla.eigh(0.5 * (H + H.T), 0.5 * (S + S.T))
        idx = np.argsort(w)[::-1][:8]; w, Y = w[idx], Y[:, idx]; X = Z @ Y
        x = X[:, 0] / np.linalg.norm(X[:, 0]); mu = float(x @ Gt @ x)
        r = Gt @ x - mu * x                                     # residual in K-orthonormal coordinates
        eta_K = float(np.linalg.norm(r) / mu)                   # ||r||_{K^-1}/mu (K_t = I)
        qw = Vk @ x; rw = Gw @ qw - mu * Kw @ qw                # same vector in whitened coordinates
        eta_M = float(np.linalg.norm(rw) / mu)                  # tool's eta: M = I in whitened coordinates
        err = 1 / mu / (1 / mu1) - 1
        hist.append(dict(it=it, N=1 / mu, err_pct=100 * err, eta_M=eta_M, eta_K=eta_K))
        if it == a.iters:
            break
        R = Gt @ X - X * w[None, :]
        Wn = R          # no preconditioner in this K-orthonormal basis (simplified LOBPCG, not the tool's)
        blocks = [X, Wn] + ([P] if P is not None else [])
        Znew = np.linalg.qr(np.hstack(blocks))[0]
        P = X - (Z @ (Z.T @ X)) if it > 0 else None
        Z = Znew
    res["history"] = hist
    # inertia check at sigma = mu (1 + eta_K) of the last iterate
    sigma = mu * (1 + eta_K)
    t = time.perf_counter()
    Lf, D, perm = sla.ldl(Gt - sigma * np.eye(nt), lower=True)
    res["t_ldl"] = time.perf_counter() - t
    ev = np.linalg.eigvalsh(D)                                  # D is block diagonal (1x1 and 2x2 blocks)
    res["n_above_sigma"] = int((ev > 0).sum()); res["n_above_sigma_exact"] = int((mus_ref > sigma).sum())
    res["sigma_bound"] = dict(N=1 / mu, N_lower=1 / sigma, N_cr_reduced=1 / mu1)
    print(json.dumps({k: v for k, v in res.items() if k != "history"}, indent=1, default=float))
    for h in hist:
        print(f"  it {h['it']:2d}: N {h['N']:.5f}  err {h['err_pct']:+.4f} %  eta_M {100 * h['eta_M']:.4f} %  eta_K {100 * h['eta_K']:.4f} %")
    Path(a.out).mkdir(parents=True, exist_ok=True)
    json.dump(res, open(Path(a.out) / f"{op.sid}.json", "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
