"""Comment #48 (25 Dec 2026): why eta_K > eta in Table 7, and the bound on coupled lay-ups near a half-wave change.
For one operator and tolerance: check from random vectors (as certify_final.py), clean-up and K-orthogonal projection, then
 eta        : the check's estimate (M^-1 norm) of the original vector
 eta_proj   : the SAME M^-1 norm for the projected vector (original coordinates)  -> effect of the projection
 eta_K      : K^-1 norm of the projected vector                                   -> effect of the norm
and after 2 / 4 / 8 further LOBPCG steps in the cleaned space, preconditioned with the Cholesky factor of K that the bound needs anyway:
N, eta_K, residual bound, Temple bound (rho = mu - f (mu - mu2), count = 1), direct inertia bound.
 python3 scripts/bound_diagnosis.py <tag> <sid> <tol> [...]    (operator built if it is not stored) -> results/bound_diagnosis/"""
import csv, json, pickle, sys, time, warnings
from pathlib import Path
import numpy as np, torch, scipy.linalg as sla
from scipy.sparse.linalg import lobpcg, LinearOperator
sys.path[:0] = ["src", "tool", "scripts"]; warnings.filterwarnings("ignore")
from pinnbuck import epinn, opio
from certify_final import class_transforms, dense_K_fast, dense_G_fast, n_positive
from engine import _lobpcg
torch.set_num_threads(2); tag, sid = sys.argv[1:3]; tols = [float(t) for t in sys.argv[3:]]; OUT = Path("results/bound_diagnosis"); OUT.mkdir(exist_ok=True)
f = next((p for p in (Path(f"data/operators/{tag}/{r}/{sid}.pkl") for r in ("train", "test")) if p.exists()), None)
if f: op = opio.load(f); Nf = float(op.lam_full)
else:
    from pinnbuck.designspace import FAMILIES, LAYUP_CATALOG, Sample
    from pinnbuck.operators import build_operator
    side, lay = tag.split("_")[:2]; r = next(r for r in csv.DictReader(open(f"results/expert_tables/{tag}_test.csv")) if r["sid"] == sid); sk, st = LAYUP_CATALOG[lay]
    s = Sample("omega", dict(bs=float(r["bs"]), beta=float(r["beta"]), bc="SS", side=side), {"skin": [float(a) for a in sk], "stringer": [float(a) for a in st]}, dict(FAMILIES["omega"]["fixed"]), "v2")
    Nf = float(r["N_full"]); op = build_operator(s, pickle.load(open(f"data/shared_basis/basis_{side}.pkl", "rb")), lam_full=Nf)
    op.G = op.G.astype(np.float32); op.P = op.P.astype(np.float32); op.info["dictionary"] = "d2"
d = epinn.prepare(op); rs = d.rs; Tc = class_transforms(rs, 1e-12); kc, nb = rs.k, [T.shape[1] for T in Tc]; nt = sum(k * b for k, b in zip(kc, nb))
flat = lambda A: torch.cat([x.reshape(x.shape[0], -1) for x in A], 1)
dual = lambda D: [torch.einsum("rkf,fj->rkj", Do, torch.as_tensor(T)) for Do, T in zip(D, Tc)]
def old(Y):
    out, o = [], 0
    for k, b, T in zip(kc, nb, Tc): out.append(torch.einsum("rkj,fj->rkf", Y[:, o:o + k * b].reshape(-1, k, b), torch.as_tensor(T))); o += k * b
    return out
Kt, Gt = dense_K_fast(rs, Tc), dense_G_fast(rs, Tc); Lk = sla.cholesky(Kt, lower=True); Ki = lambda v: sla.cho_solve((Lk, True), v)
print(tag, sid, "bs", op.params["bs"], "beta", op.params["beta"], "n", rs.n, "kept", nt, flush=True)
for tol in tols:
    X, N, eta, it = _lobpcg(rs, [x.double() for x in rs.random(8, gen=torch.Generator().manual_seed(0))], d.em.solve, tol, 40, lambda *s: None)
    Y = Ki(flat(dual(rs.apply_K(X))).numpy().T); rec = dict(tag=tag, sid=sid, bs=op.params["bs"], beta=op.params["beta"], n=rs.n, kept=nt, N_full=Nf, tol=tol, eta=eta, iters=it, err_check=100 * (N / Nf - 1), steps=[]); done = 0
    for k in (0, 2, 4, 8):
        if k: Y = lobpcg(Gt, Y, B=Kt, M=LinearOperator((nt, nt), matvec=Ki, matmat=Ki), maxiter=k - done, tol=1e-15, largest=True)[1]; done = k
        w, C = sla.eigh(Y.T @ Gt @ Y, Y.T @ Kt @ Y); y = Y @ C[:, -1]; y /= np.sqrt(y @ Kt @ y); mu = float(y @ Gt @ y); res = Gt @ y - mu * (Kt @ y); eK = float(np.sqrt(res @ Ki(res)) / mu)
        q = dict(k=k, err=100 * (1 / mu / Nf - 1), eta_K=eK, gap_ritz=100 * (mu / float(w[-2]) - 1), count=n_positive(Gt - mu * (1 + eK) * Kt))
        q["width_residual"] = 100 * eK / (1 + eK) if q["count"] == 0 else None
        if k == 0:
            xo = old(torch.as_tensor(y[None])); ro = [g - mu * kk for g, kk in zip(rs.apply_G(xo), rs.apply_K(xo))]; q["eta_proj"] = float(sum((a * b).sum() for a, b in zip(ro, d.em.solve(ro)))) ** .5 / mu
        for fr in (.5, .25, .1):
            rho = mu - fr * (mu - float(w[-2]))
            if n_positive(Gt - rho * Kt) == 1: up = mu + (eK * mu) ** 2 / (mu - rho); q["width_temple"] = 100 * (1 - mu / up); q["fr"] = fr; break
        if k in (0, 8):
            for dl in (.01, .005, .002, .001, .0005, .0002):
                if n_positive(Gt - mu * (1 + dl) * Kt): break
                q["width_direct"] = 100 * dl / (1 + dl)
        rec["steps"].append(q); print(f"  tol {tol} eta {eta:.4f}", {a: (round(v, 4) if isinstance(v, float) else v) for a, v in q.items()}, flush=True)
    json.dump(rec, open(OUT / f"{tag}_{sid}_tol{tol:g}.json", "w"), indent=1, default=float)
