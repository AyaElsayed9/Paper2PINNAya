"""Comment #37: first look at the branch model for lay-ups with bending-twisting coupling.  The label modes of these lay-ups are not
stored any more, so the 40 test designs (load and half-wave number m of the lowest mode, results/half_waves) are used in repeated 4-fold
cross-validation (30 designs train, 10 predict, 5 repeats).  Compared: GP on N(b_s, beta) and GP on N(b_s, log(a/m)), min over m."""
import csv, json, sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
src = open(ROOT / "scripts/kinks_test.py").read().split("out = {}")[0]
exec(compile(src.replace("__file__", repr(str(ROOT / "scripts/kinks_test.py"))), "k", "exec")); out = {}
for lay in ("crossply", "quasiiso", "zerorich", "pm45"):
    tag = f"periodic_{lay}_SS_v2"; N = {r["sid"]: float(r["N_full"]) for r in rd(ROOT / f"results/expert_tables/{tag}_test.csv")}
    H = [r for r in rd(ROOT / f"results/half_waves/{tag}.csv") if r["sid"] in N]
    TT = {r["sid"]: r for r in rd(ROOT / f"results/expert_tables/{tag}_test.csv")}
    b = np.array([float(TT[r["sid"]]["bs"]) for r in H]); be = np.array([float(TT[r["sid"]]["beta"]) for r in H]); m = np.array([int(r["m_gbt1"]) for r in H])
    y = np.log([N[r["sid"]] for r in H]); L = b * be; E = {"single RBF": [], "single Matern52": [], "branch RBF": [], "branch Matern52": []}; ok = {k: 0 for k in E}
    for rep in range(5):
        f = np.random.default_rng(rep).permutation(np.arange(len(H)) % 4)
        for q in range(4):
            tr, te = np.where(f != q)[0], np.where(f == q)[0]; P = np.c_[b, np.log(L / m)]; mu, sd = P[tr].mean(0), P[tr].std(0); lo, hi = P[tr, 1].min(), P[tr, 1].max()
            for k in ("RBF", "Matern52"):
                E["single " + k] += list(100 * (np.exp(gp(sc(b[tr], be[tr]), y[tr], k).predict(sc(b[te], be[te])) - y[te]) - 1))
                g = gp((P[tr] - mu) / sd, y[tr], k)
                for i in te:
                    ms = np.array([j for j in range(1, 40) if lo - .05 <= np.log(L[i] / j) <= hi + .05]); ms = ms if len(ms) else np.array([1])
                    p = g.predict((np.c_[np.full(len(ms), b[i]), np.log(L[i] / ms)] - mu) / sd); j = p.argmin()
                    E["branch " + k].append(100 * (np.exp(p[j] - y[i]) - 1)); ok["branch " + k] += ms[j] == m[i]
    out[lay] = {k: dict(st(np.array(v)), m_right_pct=round(100 * ok[k] / len(v), 1)) for k, v in E.items()}
    print(lay, "share of m in mode 1 >=", min(float(r["share_gbt1"]) for r in H)); [print("   ", k, v) for k, v in out[lay].items()]
json.dump(out, open(ROOT / "results/branch_coupled.json", "w"), indent=1)
