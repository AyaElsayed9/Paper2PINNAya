"""Comment #37 of Dr. Kharghani (24 Dec 2026): kernels of the GP baseline, and a GP on half-wave branches.
Existing labels only (first n of 120, 40 test designs).  Error vs full GBT.
 single  : GP on log N1(b_s, beta); kernels RBF, Matern 5/2, Matern 3/2
 collapse: (cross-ply symmetry only, where the label modes are stored) for every design the loads of the three lowest modes with
           their number of half-waves m; one smooth GP log N(b_s, log(a/m)); N_cr = min over m with a/m in the training range
 python3 scripts/kinks_test.py -> results/kinks_test.json"""
import csv, json, sys, warnings
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
from sklearn.gaussian_process import GaussianProcessRegressor as GPR
from sklearn.gaussian_process.kernels import RBF, Matern, ConstantKernel as C, WhiteKernel
warnings.filterwarnings("ignore")
rd = lambda p: list(csv.DictReader(open(p)))
KER = {"RBF": lambda d: RBF(np.ones(d), (1e-2, 1e3)), "Matern52": lambda d: Matern(np.ones(d), (1e-2, 1e3), nu=2.5),
       "Matern32": lambda d: Matern(np.ones(d), (1e-2, 1e3), nu=1.5)}
def gp(X, y, ker, noise=1e-6):
    return GPR(C(1.0) * KER[ker](X.shape[1]) + WhiteKernel(noise, (1e-10, 1e-2)), normalize_y=True, n_restarts_optimizer=2, random_state=0).fit(X, y)
sc = lambda b, be: np.c_[2 * (b - 124.25) / 161.25 - 1, 2 * (be - .75) / 2.75 - 1]
def st(e, cov=None):
    a = abs(e); r = dict(mean=a.mean(), max=a.max(), bias=e.mean());  r.update(cov2=cov) if cov is not None else None
    return {k: round(float(v), 3) for k, v in r.items()}
out = {}
for tag in [f"periodic_{l}_SS_v2" for l in ("crossply", "quasiiso", "zerorich", "pm45")] + ["symmetry_crossply_SS_v2"]:
    tr = [r for r in rd(ROOT / f"results/expert_tables/{tag}_train.csv") if r["role"] == "train"]; te = rd(ROOT / f"results/expert_tables/{tag}_test.csv")
    f = lambda R, k: np.array([float(r[k]) for r in R])
    X, y = sc(f(tr, "bs"), f(tr, "beta")), np.log(f(tr, "N_ritz1")); Xt, yt = sc(f(te, "bs"), f(te, "beta")), np.log(f(te, "N_full"))
    hw = {r["sid"]: float(r["gap12_pct"]) for r in rd(ROOT / f"results/half_waves/{tag}.csv")}; be = f(te, "beta")
    for n in (10, 20, 40, 120):
        for k in KER:
            p, s = gp(X[:n], y[:n], k).predict(Xt, return_std=True); e = 100 * (np.exp(p - yt) - 1)
            out[f"{tag}|{n}|{k}"] = st(e, 100 * np.mean(abs(p - yt) <= 2 * s))
            if n == 120 and k == "RBF": out[f"{tag}|120|RBF|split"] = dict(beta_lt2=round(abs(e)[be < 2].mean(), 3), beta_ge2=round(abs(e)[be >= 2].mean(), 3), n_lt2=int((be < 2).sum()))
        print(tag, n, {k: out[f"{tag}|{n}|{k}"] for k in KER}, flush=True)
json.dump(out, open(ROOT / "results/kinks_test.json", "w"), indent=1)
# ------------------------------------------------ half-wave branches, cross-ply symmetry
from pinnbuck import opio
from half_waves import m_of
tag = "symmetry_crossply_SS_v2"; T = {}
tr = [r for r in rd(ROOT / f"results/expert_tables/{tag}_train.csv") if r["role"] == "train"]
fm = ROOT / "results/half_waves/train_modes_symmetry_crossply.csv"
if not fm.exists():
    with open(fm, "w") as fh:
        fh.write("sid,mode,m,share,N,L\n")
        for r in tr:
            op = opio.load(ROOT / f"data/operators/{tag}/train/{r['sid']}.pkl"); q = np.asarray(op.teacher, float)
            for i in range(3):
                m, sh = m_of(q[i][0], np.asarray(op.z), np.asarray(op.wz), op.L); fh.write(f"{r['sid']},{i+1},{m},{sh:.3f},{op.teacher_eigs[i]},{op.L}\n")
M = {}
for r in rd(fm): M.setdefault(r["sid"], []).append(r)
te = rd(ROOT / f"results/expert_tables/{tag}_test.csv"); hw = {r["sid"]: r for r in rd(ROOT / f"results/half_waves/{tag}.csv")}
print("shares below 0.8:", sum(float(r["share"]) < .8 for v in M.values() for r in v), "of", 3 * len(M))
for n in (10, 20, 40, 120):
    P, Y = [], []
    for r in tr[:n]:
        seen = set()
        for q in M[r["sid"]]:                                  # lowest load of every half-wave number among the three modes
            if q["m"] not in seen: seen.add(q["m"]); P.append((float(r["bs"]), np.log(float(q["L"]) / int(q["m"])))); Y.append(np.log(float(q["N"])))
    P, Y = np.array(P), np.array(Y); mu, sd = P.mean(0), P.std(0); lo, hi = P[:, 1].min(), P[:, 1].max()
    for k in ("RBF", "Matern52"):
        g = gp((P - mu) / sd, Y, k); e, ok = [], 0
        for r in te:
            L = float(hw[r["sid"]]["L"]); ms = np.array([m for m in range(1, 40) if lo - .05 <= np.log(L / m) <= hi + .05])
            p = g.predict((np.c_[np.full(len(ms), float(r["bs"])), np.log(L / ms)] - mu) / sd); j = p.argmin()
            e.append(100 * (np.exp(p[j]) / float(r["N_full"]) - 1)); ok += ms[j] == int(hw[r["sid"]]["m_gbt1"])
        out[f"{tag}|{n}|collapse {k}"] = dict(st(np.array(e)), points=len(Y), m_right=int(ok)); print("collapse", n, k, out[f"{tag}|{n}|collapse {k}"], flush=True)
json.dump(out, open(ROOT / "results/kinks_test.json", "w"), indent=1)
