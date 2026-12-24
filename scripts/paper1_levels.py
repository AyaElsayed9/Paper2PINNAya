"""Comment #42: Paper 1 comparison level by level at its 22 Abaqus points (results_p1/pinn_p1.jsonl; Abaqus values unchanged). -> results/paper1_levels.json"""
import csv, json, sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
R = [json.loads(l) for l in open(ROOT / "results_p1/pinn_p1.jsonl")]; f = lambda k: np.array([float(r[k]) for r in R])
A, G, P1, bs, be = f("N_FEA"), f("N_GBT"), f("N_PINN_P1"), f("bs"), f("beta"); hy = next(k for k in R[0] if k.startswith("hybrid"))
g = lambda n, k: np.array([float(r[n][k]) for r in R])
V = {"Paper 1 PINN": P1, "full GBT": G, "network, no labels": g("physics_L0", "head"), "network, 120 labels": g(hy, "head"),
     "check from no-label net": g("physics_L0", "N_eta5"), "check from 120-label net": g(hy, "N_eta5")}
# branch model of comment 37 (all 120 cross-ply labels, share >= 0.9), as a surrogate at the same points
src = open(ROOT / "scripts/kinks_test.py").read().split("out = {}")[0]; exec(compile(src.replace("__file__", repr(str(ROOT / "scripts/kinks_test.py"))), "k", "exec"))
tag = "symmetry_crossply_SS_v2"; T = {r["sid"]: r for r in rd(ROOT / f"results/expert_tables/{tag}_train.csv")}; M = {}
for r in rd(ROOT / "results/half_waves/train_modes_symmetry_crossply.csv"):
    if float(r["share"]) >= .9: M.setdefault((r["sid"], int(r["m"])), r)
P = np.array([(float(T[s]["bs"]), np.log(float(r["L"]) / m)) for (s, m), r in M.items()]); Y = np.log([float(r["N"]) for r in M.values()])
mu, sd = P.mean(0), P.std(0); gg = gp((P - mu) / sd, Y, "RBF"); b = []
for x, q in zip(bs, be):
    ms = np.array([m for m in range(1, 40) if P[:, 1].min() - .05 <= np.log(x * q / m) <= P[:, 1].max() + .05]); b.append(np.exp(gg.predict((np.c_[np.full(len(ms), x), np.log(x * q / ms)] - mu) / sd).min()))
V["branch GP, 120 labels"] = np.array(b)
inr = be >= .75; tight = bs < 125; S = {"all": bs > 0, "in range": inr, "tight in range": tight & inr, "tight": tight, "other": ~tight}; out = {}
for ref, N in (("Abaqus", A), ("full GBT", G)):
    for n, v in V.items():
        e = 100 * (v / N - 1); out[f"{n} vs {ref}"] = {s: dict(n=int(k.sum()), mean=round(float(abs(e[k]).mean()), 2), max=round(float(abs(e[k]).max()), 2), signed=round(float(e[k].mean()), 2)) for s, k in S.items()}
        print(f"{n:26s} vs {ref:8s}", {s: (d["n"], d["mean"], d["max"], d["signed"]) for s, d in out[f"{n} vs {ref}"].items()})
print("beta<0.75:", [(x, q) for x, q in zip(bs, be) if q < .75]); json.dump(out, open(ROOT / "results/paper1_levels.json", "w"), indent=1)
