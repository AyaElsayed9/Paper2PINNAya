"""Figure of the convergence study of the number of outer steps (reads results/conv/summary.json).
2 x 2 small multiples: rows physics-only / hybrid, columns validation head error / validation Ritz error,
one line per number of outer steps (15, 30, 60), one blue hue from light (15) to dark (60).
Usage: python3 scripts/plot_convergence.py [--out reports/gamm2027_report/latex/figs/convergence_outer.pdf]"""
import argparse, json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, LogLocator

ap = argparse.ArgumentParser()
ap.add_argument("--summary", default="results/conv/summary.json")
ap.add_argument("--out", default="results/conv/convergence_outer.pdf")
a = ap.parse_args()
S = json.load(open(a.summary))
col = {15: "#9ecae1", 30: "#4292c6", 60: "#08306b"}          # sequential blue, light -> dark
plt.rcParams.update({"font.family": "serif", "font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
fig, ax = plt.subplots(2, 2, figsize=(7.0, 4.6), sharex=True)
for i, mode in enumerate(("physics", "hybrid")):
    for j, (key, lab) in enumerate((("val_head", "head error of $N$ (%)"), ("val_ritz", "Ritz error of $N$ (%)"))):
        A = ax[i, j]
        for n in (15, 30, 60):
            r = S.get(f"{mode}_O{n}")
            if not r or not r.get(key):
                continue
            A.plot(r["val_steps"], r[key], color=col[n], lw=2, marker="o", ms=3, label=f"{n} outer steps")
        A.set_yscale("log"); A.grid(True, which="major", color="#e0e0e0", lw=0.6); A.set_axisbelow(True)
        fmt = FuncFormatter(lambda v, _: f"{v:g}")
        A.yaxis.set_major_locator(LogLocator(subs=(1, 1.5, 2, 3, 5, 7))); A.yaxis.set_major_formatter(fmt)
        A.yaxis.set_minor_formatter(FuncFormatter(lambda v, _: ""))
        A.set_ylabel(lab)
        A.set_title("(" + "abcd"[2 * i + j] + ") " + ("physics-only" if mode == "physics" else "hybrid (120 labels)"), fontsize=9)
        if i == 1:
            A.set_xlabel("outer step")
ax[0, 0].legend(frameon=False, fontsize=8)
fig.tight_layout()
fig.savefig(a.out); fig.savefig(a.out.replace(".pdf", ".png"), dpi=160)
print("written", a.out)
