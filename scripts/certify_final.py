"""Certified two-sided bound for the final answer of a check (10 Dec 2026).

1. check as in the tool: block LOBPCG from random vectors with the M^-1 preconditioner until eta <= tol;
2. removal of near-dependent longitudinal functions: per class, the Gram matrix of the normalised functions
   (values and first two derivatives) is diagonalised and directions with eigenvalue < tau * max are dropped
   (cheap: n_f x n_f matrices); the kept combinations are orthonormal in that Gram metric;
3. dense K_t and G_t in the kept space, Rayleigh-Ritz of the check's eight vectors (K-orthogonal projection);
4. rigorous bound eta_K = ||r||_{K_t^-1} / mu (Cholesky of K_t);
5. inertia of G_t - sigma K_t, sigma = mu (1 + eta_K) (LDL^T): 0 eigenvalues above sigma =>
   N / (1 + eta_K) <= N_cr <= N for the reduced model without the near-dependent directions.
Usage: python3 scripts/certify_final.py <operator.pkl> [--tol 0.05] [--tau 1e-12]
"""
import argparse, json, sys, time
from pathlib import Path
import numpy as np
import scipy.linalg as sla
import torch
sys.path.insert(0, "src"); sys.path.insert(0, "tool")
from pinnbuck import epinn, opio
from engine import _lobpcg


def class_transforms(rs, tau):
    T = []
    w = rs.wz.double().numpy()
    for B in rs.B:
        Bn = B.double().numpy()
        Gm = sum(Bn[d].T @ (w[:, None] * Bn[d]) for d in range(3))
        s = np.sqrt(np.diag(Gm)); Gs = Gm / np.outer(s, s)
        lam, V = np.linalg.eigh(Gs)
        keep = lam > tau * lam.max()
        T.append((V[:, keep] / np.sqrt(lam[keep])[None, :]) / s[:, None])   # old coefficients of new functions
    return T


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("op"); ap.add_argument("--tol", type=float, default=0.05); ap.add_argument("--tau", type=float, default=1e-12)
    ap.add_argument("--threads", type=int, default=1); ap.add_argument("--out", default="results/certify")
    a = ap.parse_args(); torch.set_num_threads(a.threads)
    op = opio.load(a.op); d = epinn.prepare(op); rs = d.rs
    res = dict(sid=op.sid, bs=op.params["bs"], beta=op.params["beta"], n=rs.n, N_full=float(op.lam_full), tol=a.tol, tau=a.tau)
    t0 = time.perf_counter()
    X0 = [x.double() for x in rs.random(8, gen=torch.Generator().manual_seed(0))]
    X, N, eta, it = _lobpcg(rs, X0, d.em.solve, a.tol, 40, lambda *s: None)
    res.update(t_check=time.perf_counter() - t0, check_N=N, check_eta=eta, check_iters=it,
               check_err_pct=100 * (N / op.lam_full - 1))
    # --- removal of near-dependent functions
    t = time.perf_counter(); Tc = class_transforms(rs, a.tau)
    kc, nbn = rs.k, [Tm.shape[1] for Tm in Tc]
    nt = sum(k * nb for k, nb in zip(kc, nbn)); res.update(n_kept=nt, t_transform=time.perf_counter() - t)

    def new_to_old(Anew):               # list of (R, k, nb') -> list of (R, k, nb)
        return [torch.einsum("rkj,fj->rkf", An, torch.as_tensor(Tm)) for An, Tm in zip(Anew, Tc)]

    def dual_to_new(Dold):              # dual vectors (R, k, nb) -> (R, k, nb')
        return [torch.einsum("rkf,fj->rkj", Do, torch.as_tensor(Tm)) for Do, Tm in zip(Dold, Tc)]

    def unflat_new(Y):
        out, o = [], 0
        for k, nb in zip(kc, nbn):
            out.append(Y[:, o:o + k * nb].reshape(-1, k, nb)); o += k * nb
        return out

    flat = lambda A: torch.cat([x.reshape(x.shape[0], -1) for x in A], 1)

    def dense(apply):
        rows = []
        for i in range(0, nt, 256):
            I = torch.zeros(min(256, nt - i), nt, dtype=torch.float64)
            I[torch.arange(I.shape[0]), torch.arange(i, i + I.shape[0])] = 1.0
            rows.append(flat(dual_to_new(apply(new_to_old(unflat_new(I))))))
        A = torch.cat(rows, 0).numpy(); return 0.5 * (A + A.T)

    t = time.perf_counter(); Kt = dense(rs.apply_K); res["t_dense_K"] = time.perf_counter() - t
    t = time.perf_counter(); Gt = dense(rs.apply_G); res["t_dense_G"] = time.perf_counter() - t
    t = time.perf_counter(); Lk = sla.cholesky(Kt, lower=True); res["t_chol_K"] = time.perf_counter() - t
    # project the check's vectors (K-orthogonal projection) and Rayleigh-Ritz in the kept space
    KX = flat(dual_to_new(rs.apply_K(X))).numpy().T                        # T^T K q  (nt x 8)
    Y = sla.cho_solve((Lk, True), KX)
    H = Y.T @ Gt @ Y; S = Y.T @ Kt @ Y
    w, C = sla.eigh(0.5 * (H + H.T), 0.5 * (S + S.T)); y = Y @ C[:, -1]; y /= np.sqrt(y @ Kt @ y)
    mu = float(y @ Gt @ y); r = Gt @ y - mu * (Kt @ y)
    eta_K = float(np.sqrt(r @ sla.cho_solve((Lk, True), r)) / mu)
    sigma = mu * (1 + eta_K)
    t = time.perf_counter(); _, D, _ = sla.ldl(Gt - sigma * Kt, lower=True); res["t_ldl"] = time.perf_counter() - t
    n_above = int((np.linalg.eigvalsh(D) > 0).sum())
    res.update(N=1 / mu, eta_K=eta_K, n_above_sigma=n_above, certified=n_above == 0,
               N_lower=1 / sigma if n_above == 0 else None,
               N_err_pct=100 * (1 / mu / op.lam_full - 1),
               N_lower_err_pct=100 * (1 / sigma / op.lam_full - 1) if n_above == 0 else None)
    # Temple bound: if exactly one eigenvalue lies above rho (rho < mu), then mu <= lambda_1 <= mu + ||r||^2 / (mu - rho)
    mu2 = float(w[-2]); res["mu2_ritz_N"] = 1 / mu2; r2 = (eta_K * mu) ** 2
    for frac in (0.5, 0.25, 0.1):
        rho = mu - frac * (mu - mu2)
        t = time.perf_counter(); _, D2, _ = sla.ldl(Gt - rho * Kt, lower=True); res["t_ldl_temple"] = time.perf_counter() - t
        cnt = int((np.linalg.eigvalsh(D2) > 0).sum())
        if cnt == 1:
            lam_up = mu + r2 / (mu - rho)
            res.update(temple_rho_frac=frac, temple_count=cnt, N_lower_temple=1 / lam_up,
                       N_lower_temple_err_pct=100 * (1 / lam_up / op.lam_full - 1),
                       temple_rel_width_pct=100 * (1 / mu - 1 / lam_up) / (1 / mu))
            break
        res.setdefault("temple_counts", []).append((frac, cnt))
    res["t_certificate"] = sum(res[k] for k in ("t_transform", "t_dense_K", "t_dense_G", "t_chol_K", "t_ldl", "t_ldl_temple"))
    print(json.dumps(res, indent=1, default=float))
    Path(a.out).mkdir(parents=True, exist_ok=True)
    json.dump(res, open(Path(a.out) / f"final_{op.sid}_tol{a.tol:g}.json", "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
