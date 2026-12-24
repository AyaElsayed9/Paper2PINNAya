"""Comment #36 of Dr. Kharghani (24 Dec 2026): do lamination parameters matter, and does a model reach lay-ups it
has not seen?  Existing GBT labels only (periodic, SS, v2 space, 598 industrial designs); GP as in a_surrogate.py
(ARD RBF + noise, trained on log N_ritz, error vs full GBT).  6-fold cross-validation, folds either random or by
skin stacking sequence (4 of the 24 sequences left out at a time).
    OMP_NUM_THREADS=2 python3 scripts/layup_generalisation.py   -> results/layup_generalisation.json"""
import csv, json, sys, time, warnings
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / "src"))
from pinnbuck.designspace import sample_design
from pinnbuck.net import physics_features
from pinnbuck.epinn import wave_features
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import RBF, ConstantKernel as C, WhiteKernel
warnings.filterwarnings("ignore")
lab = {}
for sub in ("train", "test"):
    for r in csv.DictReader(open(ROOT / f"results/b1_targets/periodic_mixed_SS_v2_{sub}.csv")): lab[r["sid"]] = r
S = [s for seed, n in ((11, 1064), (99, 100)) for s in
     sample_design("omega", n, seed=seed, categorical={"side": "periodic", "bc": "SS"}, layups="mixed", space="v2")]
S = [s for s in S if s.sid in lab and lab[s.sid]["industrial"] == "1"]
y = np.array([np.log(float(lab[s.sid]["N_ritz"])) for s in S]); yf = np.array([float(lab[s.sid]["N_full"]) for s in S])
F = np.array([s.features() for s in S]); cf = np.array([np.r_[physics_features(s), wave_features(s)] for s in S], float)
hot = np.array([[float(a == b) for a in s.layups["skin"][:4] + s.layups["stringer"][:4] for b in (0., 45., -45., 90.)] for s in S])
sets = {"38 inputs (lamination parameters + closed-form)": np.c_[F, cf], "geometry + lamination parameters": F,
        "geometry + ply angles": np.c_[F[:, :2], hot]}
rng = np.random.default_rng(0); skins = sorted({tuple(s.layups["skin"]) for s in S})
fs = dict(zip(skins, rng.permutation(np.arange(len(skins)) % 6)))
folds = {"random": rng.permutation(np.arange(len(S)) % 6), "unseen skin sequences": np.array([fs[tuple(s.layups["skin"])] for s in S])}
print(len(S), "designs", len(skins), "skin sequences", flush=True); out = {"n": len(S), "skins": len(skins)}
for fn, f in folds.items():
    for xn, X in sets.items():
        X = X[:, X.std(0) > 1e-9]; e = np.zeros(len(S)); t = time.time()
        for k in range(6):
            tr = f != k; mu, sd = X[tr].mean(0), X[tr].std(0) + 1e-12
            kern = C(1.0) * RBF(np.ones(X.shape[1]), (1e-2, 1e3)) + WhiteKernel(1e-6, (1e-10, 1e-2))
            gp = GaussianProcessRegressor(kern, normalize_y=True, random_state=0).fit((X[tr] - mu) / sd, y[tr])
            e[~tr] = 100 * (np.exp(gp.predict((X[~tr] - mu) / sd)) / yf[~tr] - 1)
        a = np.abs(e); r = dict(inputs=int(X.shape[1]), mean=a.mean(), p95=np.percentile(a, 95), max=a.max(), bias=e.mean(), above5=int((a > 5).sum()))
        out[f"{fn} | {xn}"] = r; print(fn, "|", xn, {k: round(float(v), 3) for k, v in r.items()}, f"{time.time()-t:.0f}s", flush=True)
        json.dump(out, open(ROOT / "results/layup_generalisation.json", "w"), indent=1, default=float)
