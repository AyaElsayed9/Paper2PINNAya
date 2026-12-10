"""Convergence study of the number of outer steps (cross-ply, symmetry, SS): validation curves from the training
logs and test results (40 unseen designs) from the evaluation logs, for 15, 30 and 60 outer steps."""
import re, json, sys
from pathlib import Path
import numpy as np
TAG = "symmetry_crossply_SS_v2"
RUNS = {("physics", 30): ("runs/experts", f"{TAG}_physics_L0", "results/experts"),
        ("hybrid", 30): ("runs/experts", f"{TAG}_hybrid_L120", "results/experts")}
for m in ("physics", "hybrid"):
    for o in (15, 60):
        RUNS[(m, o)] = ("runs/conv", f"{TAG}_{m}_O{o}", "results/conv")
VAL = re.compile(r"\[(\d+)\] val (net|ema): Ritz N \(upper bound\) vs full GBT: mean ([\d.]+) %.*head N: mean ([\d.]+) %")
OUT = re.compile(r"^outer\s+(\d+):.*\((\d+) s\)", re.M)
CERT = re.compile(r"head ([+-][\d.]+) % \| network Ritz ([+-][\d.]+) % \| certificate 3 steps ([+-][\d.]+) %\s+5 steps ([+-][\d.]+) %\s+8 steps ([+-][\d.]+) %\s+12 steps ([+-][\d.]+) %")
res = {}
for (m, o), (rd, name, cd) in sorted(RUNS.items()):
    lp, cp = Path(rd) / f"{name}.log", Path(cd) / f"{name}_cert.log"
    if not lp.exists():
        continue
    txt = lp.read_text()
    H, Rz = {}, {}
    for g in VAL.finditer(txt):
        k = int(g.group(1)); H[k] = min(H.get(k, 1e9), float(g.group(4))); Rz[k] = min(Rz.get(k, 1e9), float(g.group(3)))
    v = [int(t) for _, t in OUT.findall(txt)]
    hours = sum(a for a, b in zip(v, v[1:] + [0]) if b < a) / 3600
    ch = re.search(r"chosen on validation: (.*)", txt)
    r = dict(mode=m, outer=o, val_steps=sorted(H), val_head=[H[k] for k in sorted(H)], val_ritz=[Rz[k] for k in sorted(H)],
             train_hours=round(hours, 2), chosen=ch.group(1) if ch else None)
    if cp.exists():
        C = np.array([[abs(float(x)) for x in g.groups()] for g in CERT.finditer(cp.read_text())])
        if len(C):
            r.update(n_test=len(C), head_mean=C[:, 0].mean(), head_max=C[:, 0].max(), ritz_mean=C[:, 1].mean(),
                     chk5_mean=C[:, 3].mean(), chk12_mean=C[:, 5].mean(), chk12_max=C[:, 5].max())
    res[f"{m}_O{o}"] = r
Path("results/conv").mkdir(parents=True, exist_ok=True)
json.dump(res, open("results/conv/summary.json", "w"), indent=1, default=float)
print(f"{'run':12s} {'train h':>7s} {'head mean/max':>15s} {'Ritz':>7s} {'chk5':>6s} {'chk12 mean/max':>15s}  chosen")
for k, r in res.items():
    if "n_test" in r:
        print(f"{k:12s} {r['train_hours']:7.2f} {r['head_mean']:7.2f}/{r['head_max']:6.2f} {r['ritz_mean']:7.2f} {r['chk5_mean']:6.2f} "
              f"{r['chk12_mean']:7.2f}/{r['chk12_max']:6.2f}  {r['chosen']}")
    else:
        print(f"{k:12s} {r['train_hours']:7.2f}  (no test evaluation yet; last validation step {r['val_steps'][-1] if r['val_steps'] else '-'})")
