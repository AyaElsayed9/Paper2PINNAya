"""Comment #47: how eta behaves on the five kept networks (existing traces of results/cost_study, 40 test designs each).
e = N/N_full - 1 (against full GBT, so it includes the fixed error of the reduced space).  -> results/eta_stats.json"""
import csv, json
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; rd = lambda p: list(csv.DictReader(open(p))); out = {}; geo = {}
tags = [f"periodic_{l}_SS_v2" for l in ("crossply", "quasiiso", "zerorich", "pm45")] + ["symmetry_crossply_SS_v2"]
A = []
for t in tags:
    gap = {r["sid"]: r for r in rd(ROOT / f"results/half_waves/{t}.csv")}
    for r in rd(ROOT / f"results/cost_study/{t}.csv"):
        geo.setdefault((r["bs"], r["beta"]), set()).add(t); N, E = np.array(json.loads(r["N"])), np.array(json.loads(r["eta"])); e = N / float(r["N_full"]) - 1
        h = gap[r["sid"]]
        for tol in (.05, .02, .01):
            k = np.where(E <= tol)[0]
            if len(k): A.append((t, r["sid"], r["start"], tol, e[k[0]], E[k[0]], float(h["gap12_pct"]), h["m_gbt1"] != h["m_gbt2"]))
        for x, y in zip(e, E): A.append((t, r["sid"], r["start"], 9, x, y, float(h["gap12_pct"]), True))
print("geometries", len(geo), "runs", len({a[:3] for a in A}), "starts", sorted({a[2] for a in A}))
for tol in (.05, .02, .01, 9):
    for nm, f in (("all", lambda a: True), ("gap<1%", lambda a: a[6] < 1), ("gap 1-5%", lambda a: 1 <= a[6] < 5), ("gap>=5%", lambda a: a[6] >= 5)):
        B = [a for a in A if a[3] == tol and f(a)]
        if not B: continue
        e, E = np.array([b[4] for b in B]), np.array([b[5] for b in B]); ok = e > 0
        r = dict(n=len(B), designs=len({b[:2] for b in B}), e_mean=100 * e.mean(), e_max=100 * e.max(), viol=int((e > E).sum()), ratio_med=np.median(E[ok] / e[ok]), ratio_min=(E[ok] / e[ok]).min())
        out[f"{tol}|{nm}"] = r; print("tol", tol, nm, {k: round(float(v), 2) for k, v in r.items()})
json.dump(out, open(ROOT / "results/eta_stats.json", "w"), indent=1, default=float)
print("half-wave number wrong after 12 steps:")
for t in tags:
    for r in rd(ROOT / f"results/half_waves/{t}.csv"):
        if r["m_check12"] != r["m_gbt1"]: print(t, {k: r[k] for k in ("bs", "beta", "m_gbt1", "m_gbt2", "m_check12", "gap12_pct")})
print("40 geometries, no failure: 95 % bound", round(100 * (1 - .05 ** (1 / 40)), 2), "%")
g = sorted((float(r["gap12_pct"]), r["sid"], r["bs"], r["beta"], r["m_gbt1"], r["m_gbt2"]) for r in rd(ROOT / "results/half_waves/symmetry_crossply_SS_v2.csv")); print(g[:8])
