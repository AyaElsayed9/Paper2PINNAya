"""Signed error of the instant load on the 40 test designs of every network (Navid #30): mean, 5 % and 95 % quantile."""
import csv, glob, json, numpy as np, torch
import torch.nn.functional as F
out = {}
for f in sorted(glob.glob("runs/experts/*_L120.pt") + glob.glob("runs/experts/*_L0.pt")):
    n = f.split("/")[-1][:-3]; side, lay = n.split("_")[:2]
    R = list(csv.DictReader(open(f"results/expert_tables/{side}_{lay}_SS_v2_test.csv")))
    bs = np.array([float(r["bs"]) for r in R]); be = np.array([float(r["beta"]) for r in R]); Nf = np.array([float(r["N_full"]) for r in R])
    x = torch.tensor(np.c_[2 * (bs - 124.25) / (285.5 - 124.25) - 1, 2 * (be - 0.75) / 2.75 - 1], dtype=torch.float32)
    s = torch.load(f, map_location="cpu", weights_only=False)["state"]; h = (x - s["scale.m"]) / s["scale.s"]
    for i in (0, 2, 4, 6): h = F.silu(h @ s[f"body.{i}.weight"].T + s[f"body.{i}.bias"])
    N = torch.exp(h @ s["hN.weight"].T + s["hN.bias"])[:, 0].numpy(); e = 100 * (N / Nf - 1)
    q = np.quantile(e, [0.05, 0.95])
    out[n] = dict(n=len(e), mean_abs=float(abs(e).mean()), max_abs=float(abs(e).max()), mean=float(e.mean()), q05=float(q[0]), q95=float(q[1]), above=int((e > 0).sum()))
    print("%-42s |e| %.2f max %.2f  signed mean %+.2f  5%% %+.2f 95%% %+.2f  above full GBT %d/40" % (n, *[out[n][k] for k in ("mean_abs", "max_abs", "mean", "q05", "q95")], out[n]["above"]))
json.dump(out, open("results/signed_errors.json", "w"), indent=1)
