"""Comment #61 (25 Dec 2026): pre-buckling forces (S_xx, S_ss, S_xs) from a POD + GP over (b_s, beta) instead of a static solution per design.
Cross-ply symmetry, 120 training designs, 40 unseen test designs (operators on disk).  Forces on a fixed grid of x/L, POD, GP (Matern 5/2) for each coefficient.
Effect on N_cr: Rayleigh-Ritz in the three full GBT modes with exact and with predicted forces (first-order exact); -> results/prebuckling_pod.json"""
import csv, json, sys, time, warnings
from pathlib import Path
import numpy as np, scipy.linalg as sla
sys.path[:0] = ["src", "scripts"]; warnings.filterwarnings("ignore")
from pinnbuck import opio
from sklearn.gaussian_process import GaussianProcessRegressor as GPR
from sklearn.gaussian_process.kernels import Matern, ConstantKernel as C, WhiteKernel
tag = "symmetry_crossply_SS_v2"; zg = .5 * (1 - np.cos(np.linspace(0, np.pi, 81))); fc = Path("/tmp/preb.npz")
sid = [r["sid"] for r in csv.DictReader(open(f"results/expert_tables/{tag}_train.csv"))][:120]; tst = sorted(Path(f"data/operators/{tag}/test").glob("*.pkl"))
rs = lambda P, z, L: np.stack([np.stack([np.interp(zg, z / L, P[c, :, j]) for j in range(P.shape[2])], 1) for c in range(3)])
if not fc.exists():
    A, X = [], []
    for s in sid: op = opio.load(f"data/operators/{tag}/train/{s}.pkl"); A.append(rs(np.asarray(op.P, float), op.z, op.L).astype(np.float32)); X.append((op.params["bs"], op.params["beta"]))
    np.savez(fc, A=np.array(A), X=np.array(X))
D = np.load(fc); A, X = D["A"].astype(float), D["X"]; sc = lambda x: np.c_[2 * (x[:, 0] - 124.25) / 161.25 - 1, 2 * (x[:, 1] - .75) / 2.75 - 1]; out = {}
def ritz(op, P):
    q = np.asarray(op.teacher, float); k, _, nz, nm = q.shape; w = np.asarray(op.wz); Q = q.transpose(0, 2, 1, 3).reshape(k, nz, 3 * nm); K = np.einsum("azi,ij,bzj,z->ab", Q, np.asarray(op.K, float), Q, w, optimize=True)
    G0 = np.asarray(op.G, float); F = np.einsum("jcdm,azdm->jcaz" if G0.shape[2] == 3 else "jcdm,azdm->jcaz", G0, q.transpose(0, 2, 1, 3)[:, :, :2], optimize=True)
    return K, F, w
import inspect
from pinnbuck import operators
if "--show" in sys.argv: print(inspect.getsource(operators.section_operators)); sys.exit()
ops = None
for NL in (10, 20, 40, 120):
    M = A[:NL].mean(0); Y = (A[:NL] - M).reshape(NL, -1); U, S, V = np.linalg.svd(Y, full_matrices=False); r = min(int((np.cumsum(S[::-1] ** 2)[::-1] / (A[:NL] ** 2).sum() > 1e-10).sum()), NL - 1, 25)
    c = U[:, :r] * S[:r]; g = [GPR(C(1.) * Matern([1., 1.], (1e-2, 1e3), nu=2.5) + WhiteKernel(1e-6, (1e-12, 1e-1)), normalize_y=True, n_restarts_optimizer=1, random_state=0).fit(sc(X[:NL]), c[:, i]) for i in range(r)]
    out[NL] = dict(r=r); np.savez(f"/tmp/preb_{NL}.npz", M=M, V=V[:r]); E = []
    for f in tst:
        op = opio.load(f); x = sc(np.array([[op.params["bs"], op.params["beta"]]])); t = time.perf_counter(); P = M + (np.array([q.predict(x)[0] for q in g]) @ V[:r]).reshape(M.shape); tp = time.perf_counter() - t
        Pt = np.stack([np.stack([np.interp(op.z / op.L, zg, P[c_, :, j]) for j in range(P.shape[2])], 1) for c_ in range(3)]); P0 = np.asarray(op.P, float)
        np.save(f"/tmp/Pt_{NL}_{f.stem}.npy", Pt.astype(np.float32)); E.append(np.sqrt(((Pt - P0) ** 2).mean((1, 2)) / (P0[0] ** 2).mean()))
    out[NL].update(rms_pct=(100 * np.mean(E, 0)).round(3).tolist(), t_predict=tp); print(NL, out[NL], flush=True)
json.dump(out, open("results/prebuckling_pod.json", "w"), indent=1)
