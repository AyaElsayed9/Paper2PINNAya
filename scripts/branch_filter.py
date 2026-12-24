"""Comment #37, second version of the branch model of kinks_test.py: only modes that are at least 90 % one harmonic are used
(threshold taken from the training labels: every lowest mode has a share >= 0.95, mixed second/third modes go down to 0.38).
The first version, without this filter, got worse with more labels and is kept in kinks_test.json.  Evaluated on the 32
validation and the 40 test designs separately.  -> results/branch_filter.json"""
import csv, json, sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
src = open(ROOT / "scripts/kinks_test.py").read().split("out = {}")[0]
exec(compile(src.replace("__file__", repr(str(ROOT / "scripts/kinks_test.py"))), "k", "exec"))
tag = "symmetry_crossply_SS_v2"; A = rd(ROOT / f"results/expert_tables/{tag}_train.csv")
tr = [r for r in A if r["role"] == "train"]; sets = {"validation": [r for r in A if r["role"] != "train"], "test": rd(ROOT / f"results/expert_tables/{tag}_test.csv")}
hw = {r["sid"]: int(r["m_gbt1"]) for r in rd(ROOT / f"results/half_waves/{tag}.csv")}
M = {}
for r in rd(ROOT / "results/half_waves/train_modes_symmetry_crossply.csv"): M.setdefault(r["sid"], []).append(r)
c = [float(v[0]["L"]) / (float(next(r for r in tr if r["sid"] == s)["bs"]) * float(next(r for r in tr if r["sid"] == s)["beta"])) for s, v in M.items()]
print("L/(bs*beta):", min(c), max(c)); out = {}
for n in (10, 20, 40, 120):
    P, Y = [], []
    for r in tr[:n]:
        seen = set()
        for q in M[r["sid"]]:
            if float(q["share"]) >= .9 and q["m"] not in seen: seen.add(q["m"]); P.append((float(r["bs"]), np.log(float(q["L"]) / int(q["m"])))); Y.append(np.log(float(q["N"])))
    P, Y = np.array(P), np.array(Y); mu, sd = P.mean(0), P.std(0); lo, hi = P[:, 1].min(), P[:, 1].max()
    for k in ("RBF", "Matern52"):
        g = gp((P - mu) / sd, Y, k)
        for sn, S in sets.items():
            e, ok = [], 0
            for r in S:
                L = float(r["bs"]) * float(r["beta"]) * np.mean(c); ms = np.array([m for m in range(1, 40) if lo - .05 <= np.log(L / m) <= hi + .05])
                if not len(ms): ms = np.array([1])
                p = g.predict((np.c_[np.full(len(ms), float(r["bs"])), np.log(L / ms)] - mu) / sd); j = p.argmin()
                e.append(100 * (np.exp(p[j]) / float(r["N_full"]) - 1)); ok += sn == "test" and ms[j] == hw[r["sid"]]
            out[f"{n}|{k}|{sn}"] = dict(st(np.array(e)), points=len(Y), m_right=int(ok)); print(n, k, sn, out[f"{n}|{k}|{sn}"], flush=True)
            if n == 120: print("   worst", sorted([(round(x, 1), r["bs"], r["beta"]) for x, r in zip(e, S)], key=lambda t: -abs(t[0]))[:4])
    y1 = np.log([float(r["N_ritz1"]) for r in tr[:n]]); X1 = sc(np.array([float(r["bs"]) for r in tr[:n]]), np.array([float(r["beta"]) for r in tr[:n]]))
    for k in ("RBF", "Matern52"):
        S = sets["validation"]; p = gp(X1, y1, k).predict(sc(np.array([float(r["bs"]) for r in S]), np.array([float(r["beta"]) for r in S])))
        out[f"{n}|single {k}|validation"] = st(100 * (np.exp(p) / np.array([float(r["N_full"]) for r in S]) - 1)); print(n, "single", k, "validation", out[f"{n}|single {k}|validation"])
json.dump(out, open(ROOT / "results/branch_filter.json", "w"), indent=1)
