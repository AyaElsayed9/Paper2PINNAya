"""Extra figures of the Paper 2 progress report (Aya's comment 8, 4 Dec 2026), from runs that already exist.
Nothing is re-trained or tuned; every value is read from the files named below.

  fig_training.pdf  training history of the cross-ply / symmetry network, physics only and hybrid
                    (runs/experts/symmetry_crossply_SS_v2_{physics_L0,hybrid_L120}.log/.json)
  fig_parity.pdf    instant and checked N_cr against full GBT, 320 unseen designs (results/error_indicator/*.csv),
                    and against Abaqus at the 22 points of Paper 1 (results_p1/pinn_p1.jsonl)
  fig_curves.pdf    N_cr against beta at three pitches (results_p1/curves_p1.jsonl + pinn_p1.jsonl)
  fig_errmap.pdf    error over the design space, 320 designs (error_indicator + cost_study)
  fig_iters.pdf     iterations of the check until eta <= 5 % (results/cost_study/*.csv)
"""
import csv
import json
import re
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("pdf")
import matplotlib.pyplot as plt
import matplotlib.ticker as mt
from matplotlib.colors import LogNorm

H = Path(__file__).parent
R = H.parents[2]
MM = 1 / 25.4; FULL = 160 * MM
plt.rcParams.update({
    "text.usetex": True, "text.latex.preamble": r"\usepackage{mathpazo}\usepackage{amsmath}",
    "font.family": "serif", "font.size": 8, "axes.labelsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
    "legend.fontsize": 6.8, "axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5,
    "xtick.minor.width": 0.4, "ytick.minor.width": 0.4, "xtick.major.size": 3, "ytick.major.size": 3,
    "xtick.minor.size": 1.6, "ytick.minor.size": 1.6, "xtick.direction": "in", "ytick.direction": "in",
    "xtick.top": True, "ytick.right": True, "lines.linewidth": 1.0, "lines.markersize": 4,
    "legend.frameon": False, "legend.handlelength": 1.8, "pdf.fonttype": 42})
INK = "#1b2733"; MUTED = "#8a94a0"; GRID = "#e3e7ec"
NET = "#eb6834"; CHK = "#1baf7a"; GBT = "#2a78d6"; GP = "#8a94a0"; ABQ = "#1b2733"; P1C = "#9b59b6"
pct = mt.FuncFormatter(lambda v, _: f"{v:g}" + r"\,\%")
TAGS = [f"{s}_{l}_SS_v2" for s in ("symmetry", "periodic") for l in ("crossply", "quasiiso", "zerorich", "pm45")]


def grid(ax):
    ax.grid(True, color=GRID, lw=0.4, zorder=0); ax.set_axisbelow(True)


def save(fig, name):
    fig.savefig(H / f"{name}.pdf", bbox_inches="tight", pad_inches=0.02); plt.close(fig)


def lab(ax, s, x=-0.02, y=1.03):
    ax.text(x, y, s, transform=ax.transAxes, fontsize=8, ha="right")


# ---------------------------------------------------------------- (a) training history
pat = re.compile(r"\[(\d+)\] (train|val net|val ema): Ritz N \(upper bound\) vs full GBT: mean ([\d.]+) %.*?head N: mean ([\d.]+) %")
pl = re.compile(r"^outer\s+(\d+):.*fit to the physics step: ([\d.]+) -> ([\d.]+)")
fig, (l, a, b) = plt.subplots(1, 3, figsize=(FULL, 54 * MM), gridspec_kw=dict(wspace=0.42))
for m, ls, name in (("physics_L0", ":", "physics only"), ("hybrid_L120", "-", "hybrid, 120 labels")):
    f = R / f"runs/experts/symmetry_crossply_SS_v2_{m}"
    rows, loss = {}, {}
    for line in open(f"{f}.log"):
        g = pat.search(line)
        if g:
            rows.setdefault(g.group(2), {})[int(g.group(1))] = (float(g.group(3)), float(g.group(4)))
        g = pl.search(line)
        if g:
            loss[int(g.group(1))] = float(g.group(3))            # last entry per step wins (restarts)
    it = sorted(loss)
    l.plot(it, [loss[i] for i in it], ls=ls, color=INK, lw=1.0, label=name)
    ch = json.load(open(f"{f}.json"))["chosen"]
    for key, c, w in (("train", MUTED, 0.8), ("val net", NET, 1.1)):
        it = sorted(rows[key]); hv = [rows[key][i][1] for i in it]; rv = [rows[key][i][0] for i in it]
        nm = f"{name}, {'training' if key == 'train' else 'validation'}"
        a.plot(it, hv, ls=ls, color=c, lw=w, marker="o" if key != "train" else None, ms=2.2, label=nm)
        b.plot(it, rv, ls=ls, color=c, lw=w, marker="o" if key != "train" else None, ms=2.2, label=nm)
    hi = int(ch["it"]); mi = int(ch["modes_it"])
    a.plot(hi, 100 * ch["val_head"], "o", mfc="none", mec=INK, mew=0.9, ms=7, zorder=5)
    b.plot(mi, 100 * ch["val_ritz"], "o", mfc="none", mec=INK, mew=0.9, ms=7, zorder=5)
l.set_yscale("log"); l.set_ylabel("training loss after the fit"); l.yaxis.set_minor_formatter(mt.NullFormatter())
l.yaxis.set_major_formatter(mt.ScalarFormatter()); l.set_yticks([0.2, 0.5, 1, 2, 5]); l.set_ylim(0.15, 9); l.legend(loc="upper right", fontsize=6.2)
for ax in (l, a, b):
    grid(ax); ax.set_xlabel("outer step"); ax.set_xlim(0, 31)
for ax in (a, b):
    ax.set_yscale("log"); ax.yaxis.set_major_formatter(pct); ax.yaxis.set_minor_formatter(mt.NullFormatter())
a.set_ylabel(r"instant $N_{\mathrm{cr}}$, mean error"); b.set_ylabel("Rayleigh quotient of modes, mean error")
a.set_ylim(0.8, 60); b.set_ylim(15, 300); a.set_yticks([1, 2, 5, 10, 20, 50]); b.set_yticks([20, 50, 100, 200])
a.plot([], [], "o", mfc="none", mec=INK, mew=0.9, ms=7, label="weights kept (chosen on validation)")
h_, l_ = a.get_legend_handles_labels()
fig.legend(h_, l_, loc="lower center", bbox_to_anchor=(0.55, -0.24), ncol=3, fontsize=6.3)
lab(l, "(a)"); lab(a, "(b)"); lab(b, "(c)")
save(fig, "fig_training")


# ---------------------------------------------------------------- data of the unseen designs
def rows_of(tag):
    return list(csv.DictReader(open(R / f"results/error_indicator/{tag}.csv")))


E = {}
for tag in TAGS:
    for r in rows_of(tag):
        E.setdefault((tag, r["sid"]), {}).update({"bs": float(r["bs"]), "beta": float(r["beta"])})
        if r["model"] in ("physics_L0", "hybrid_L120"):
            E[(tag, r["sid"])].update({"N_full": float(r["N_full"]), r["model"] + "_head": float(r["N_head"]),
                                       r["model"] + "_N12": float(r["N12"])})
        if r["model"] == "gp_L120":
            E[(tag, r["sid"])]["gp_head"] = float(r["N_head"])
C = {}
for tag in TAGS:
    for r in csv.DictReader(open(R / f"results/cost_study/{tag}.csv")):
        eta = json.loads(r["eta"]); N = json.loads(r["N"])
        k = next((i for i, v in enumerate(eta) if v <= 0.05), None)
        C.setdefault((tag, r["sid"]), {})[r["start"]] = (k, N[k] if k is not None else None, float(r["N_full"]))
keys = [k for k in E if "N_full" in E[k]]
print("designs with network rows:", len(keys), " with cost-study rows:", len(C))
Nf = np.array([E[k]["N_full"] for k in keys])
Nh = np.array([E[k]["hybrid_L120_head"] for k in keys])
N0 = np.array([E[k]["physics_L0_head"] for k in keys])
Nc = np.array([C[k]["net_L120"][1] for k in keys])
err = lambda a: 100 * np.abs(a / Nf - 1)
print("instant hybrid mean/max %.2f/%.2f, physics %.2f/%.2f, checked(eta<=5%%) %.2f/%.2f, checked >= full: %d/%d"
      % (err(Nh).mean(), err(Nh).max(), err(N0).mean(), err(N0).max(), err(Nc).mean(), err(Nc).max(), (Nc >= Nf * (1 - 1e-9)).sum(), len(Nc)))

# ---------------------------------------------------------------- (b) parity
P1 = [json.loads(l) for l in open(R / "results_p1/pinn_p1.jsonl")]
fig, axs = plt.subplots(1, 3, figsize=(FULL, 56 * MM), gridspec_kw=dict(wspace=0.36))
lims = (3, 100)
for ax, (Y, c, mk, t) in zip(axs[:2], [((N0, Nh), NET, "o", "instant answer"), ((Nc,), CHK, "s", r"after the check ($\eta\le5\,\%$)")]):
    if len(Y) == 2:
        ax.plot(Nf, Y[0], "o", mfc="none", mec=NET, mew=0.5, ms=2.6, alpha=0.6, label="0 labels")
        ax.plot(Nf, Y[1], "o", color=NET, ms=2.4, alpha=0.75, mew=0, label="120 labels")
    else:
        ax.plot(Nf, Y[0], "s", color=CHK, ms=2.4, alpha=0.75, mew=0, label="from the 120-label network")
    ax.plot(lims, lims, color=INK, lw=0.6)
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(lims); ax.set_ylim(lims); grid(ax); ax.set_aspect("equal")
    ax.set_xlabel(r"full GBT $N_{\mathrm{cr}}$ [N/mm]"); ax.set_ylabel(r"predicted $N_{\mathrm{cr}}$ [N/mm]")
    ax.set_title(t, fontsize=7.5); ax.legend(loc="upper left", fontsize=6.2, handletextpad=0.2)
ax = axs[2]
fea = np.array([p["N_FEA"] for p in P1]); bsp = np.array([p["bs"] for p in P1])
for j, (v, mk, c, nm) in enumerate([(np.array([p["N_PINN_P1"] for p in P1]), "^", P1C, "Paper 1 PINN"),
                         (np.array([p["hybrid_L120"]["head"] for p in P1]), "o", NET, "new PINN, instant"),
                         (np.array([p["hybrid_L120"]["N_eta5"] for p in P1]), "s", CHK, "new PINN + check")]):
    ax.plot(bsp + (j - 1) * 3.5, 100 * (v / fea - 1), mk, color=c, ms=2.8, mew=0, alpha=0.9, label=nm)
ax.axhline(0, color=INK, lw=0.6)
ax.set_xlabel(r"stringer pitch $b_s$ [mm]"); ax.set_ylabel(r"error vs Abaqus")
ax.yaxis.set_major_formatter(pct); grid(ax); ax.set_xlim(110, 300); ax.set_ylim(-4, 12)
ax.set_title("22 Abaqus points of Paper 1", fontsize=7.5); ax.legend(loc="upper right", fontsize=6.2, handletextpad=0.2)
for ax_ in axs[:2]:
    ax_.xaxis.set_minor_formatter(mt.NullFormatter()); ax_.yaxis.set_minor_formatter(mt.NullFormatter())
    ax_.set_xticks([5, 10, 20, 50, 100]); ax_.set_yticks([5, 10, 20, 50, 100])
    ax_.xaxis.set_major_formatter(mt.ScalarFormatter()); ax_.yaxis.set_major_formatter(mt.ScalarFormatter())
for a_, s in zip(axs, "abc"):
    lab(a_, f"({s})", -0.05, 1.07)
save(fig, "fig_parity")

# ---------------------------------------------------------------- (e) error map
from matplotlib.colors import LinearSegmentedColormap
cm = LinearSegmentedColormap.from_list("w", plt.get_cmap("YlOrRd")(np.linspace(0.1, 1.0, 256)))
geo = {}
for i, k in enumerate(keys):
    geo.setdefault((round(E[k]["bs"], 3), round(E[k]["beta"], 4)), []).append(i)
G = list(geo); gbs = np.array([g[0] for g in G]); gbe = np.array([g[1] for g in G])
print("test geometries:", len(G), "networks per geometry:", sorted({len(v) for v in geo.values()}))
fig, (a, b) = plt.subplots(1, 2, figsize=(FULL, 56 * MM), gridspec_kw=dict(wspace=0.1))
nrm = LogNorm(0.05, 5)
for ax, e_, t in ((a, err(Nh), "instant answer, 120 labels"), (b, err(Nc), r"after the check, $\eta\le5\,\%$")):
    worst = np.array([e_[geo[g]].max() for g in G])
    sc = ax.scatter(gbs, gbe, c=np.clip(worst, 0.05, 5), cmap=cm, norm=nrm, s=22, lw=0.3, edgecolors="#555555")
    ax.set_xlabel(r"stringer pitch $b_s$ [mm]"); ax.set_xlim(118, 292); ax.set_ylim(0.6, 3.65); grid(ax)
    ax.set_title(t, fontsize=7.5)
a.set_ylabel(r"aspect ratio $\beta$"); b.set_yticklabels([])
cb = fig.colorbar(sc, ax=[a, b], fraction=0.035, pad=0.02); cb.set_label("worst error of the 8 networks vs full GBT")
cb.ax.yaxis.set_major_formatter(pct); cb.ax.yaxis.set_minor_formatter(mt.NullFormatter()); cb.set_ticks([0.05, 0.1, 0.5, 1, 5])
lab(a, "(a)"); lab(b, "(b)")
save(fig, "fig_errmap")

# ---------------------------------------------------------------- (f) iterations of the check
fig, ax = plt.subplots(figsize=(0.62 * FULL, 50 * MM))
starts = [("random", GP, "random start"), ("nn120", INK, "nearest of 120 labelled"), ("net_L0", NET, "network, physics only"),
          ("net_L120", CHK, "network, 120 labels")]
binsx = np.arange(0, 21)
w = 0.2
for j, (s, c, nm) in enumerate(starts):
    ks = np.array([C[k][s][0] for k in C if s in C[k] and C[k][s][0] is not None])
    miss = sum(1 for k in C if s in C[k] and C[k][s][0] is None)
    h = np.bincount(ks, minlength=len(binsx))[:len(binsx)]
    ax.bar(binsx + (j - 1.5) * w, h, width=w, color=c, lw=0, label=f"{nm} (mean {ks.mean():.1f}, max {ks.max()})")
    print(s, "steps mean", ks.mean(), "max", ks.max(), "n", len(ks), "never", miss)
ax.set_xlabel(r"iterations of the check until $\eta\le5\,\%$"); ax.set_ylabel("number of designs (of 320)")
ax.set_xlim(-0.6, 17); grid(ax); ax.legend(loc="upper right", fontsize=6.2)
save(fig, "fig_iters")

# ---------------------------------------------------------------- (c) N_cr against beta
fc = R / "results_p1/curves_p1.jsonl"
if fc.exists():
    CU = [json.loads(l) for l in open(fc)]
    pitches = [150.0, 205.0, 124.25]
    fig, axs = plt.subplots(1, 3, figsize=(FULL, 56 * MM), gridspec_kw=dict(wspace=0.32))
    for ax, p in zip(axs, pitches):
        cu = sorted([c for c in CU if abs(c["bs"] - p) < 1e-6], key=lambda c: c["beta"])
        if not cu:
            continue
        x = [c["beta"] for c in cu]
        ax.plot(x, [c["N_GBT"] for c in cu], color=GBT, lw=1.2, label="full GBT")
        ax.plot(x, [c["hybrid_L120"]["head"] for c in cu], "--", color=NET, lw=1.0, label="new PINN, instant")
        ax.plot(x, [c["physics_L0"]["head"] for c in cu], ":", color=NET, lw=1.0, label="new PINN, physics only")
        ax.plot(x, [c["hybrid_L120"]["N_eta5"] for c in cu], "s", color=CHK, ms=2.6, mew=0, label=r"new PINN + check")
        pp = sorted([q for q in P1 if abs(q["bs"] - p) < 1e-6], key=lambda q: q["beta"])
        ax.plot([q["beta"] for q in pp], [q["N_FEA"] for q in pp], "x", color=ABQ, ms=4, mew=0.9, label="Abaqus (Paper 1)")
        ax.plot([q["beta"] for q in pp], [q["N_PINN_P1"] for q in pp], "^", color=P1C, ms=3.2, mew=0, label="Paper 1 PINN")
        ax.set_title(f"$b_s = {p:g}$ mm", fontsize=7.5); ax.set_xlabel(r"aspect ratio $\beta$"); grid(ax)
        ax.set_xlim(0.6, 3.6)
        allv = [c["N_GBT"] for c in cu] + [q["N_PINN_P1"] for q in pp] + [c["hybrid_L120"]["head"] for c in cu]
        ax.set_ylim(0.9 * min(allv), 1.12 * max(allv + [c["physics_L0"]["head"] for c in cu]))
    axs[0].set_ylabel(r"$N_{\mathrm{cr}}$ [N/mm]")
    axs[0].legend(loc="upper right", fontsize=5.8, handlelength=1.6)
    for a_, s in zip(axs, "abc"):
        lab(a_, f"({s})", -0.05, 1.07)
    save(fig, "fig_curves")
    print("curves: points", len(CU))

# ---------------------------------------------------------------- (d) mode shapes
fm = R / "results_p1/mode_fig_150_169.npz"
if fm.exists():
    M = np.load(fm)
    X = M["X"]; conn = M["conn"]; z = M["z"]
    ref = M["gbt"]
    def norm(F):
        s = np.sign((F * ref).sum()) or 1.0
        return s * F / np.abs(F).max()
    F = {"gbt": norm(ref), "net": norm(M["net"]), "chk": norm(M["chk"])}
    iz = int(np.argmax(np.abs(F["gbt"]).max(axis=(1, 2))))
    # nodes on each wall, ordered from i to j
    walls = []
    for i, j in conn:
        p, q = X[i], X[j]; dq = q - p; Lw = np.hypot(*dq)
        t = ((X - p) @ dq) / Lw ** 2
        off = np.abs((X[:, 0] - p[0]) * dq[1] - (X[:, 1] - p[1]) * dq[0]) / Lw
        k = np.nonzero((off < 1e-6) & (t > -1e-9) & (t < 1 + 1e-9))[0]
        walls.append(k[np.argsort(t[k])])
    skin = np.nonzero(np.abs(X[:, 1]) < 1e-9)[0]; skin = skin[np.argsort(X[skin, 0])]
    titles = {"gbt": r"full GBT" "\n" r"%.2f N/mm" % float(M["N_gbt"]),
              "net": r"network mode" "\n" r"%.2f N/mm, MAC %.2f" % (float(M["N_netritz"]), float(M["mac_net"])),
              "chk": r"after %d check iterations" "\n" r"%.2f N/mm, MAC %.3f" % (int(M["steps"]), float(M["N_chk"]), float(M["mac_chk"]))}
    fig, axs = plt.subplots(2, 3, figsize=(FULL, 78 * MM), gridspec_kw=dict(height_ratios=[0.9, 1.2], hspace=0.42, wspace=0.12))
    sc = 25.0
    for c, key in enumerate(("gbt", "net", "chk")):
        a = axs[0, c]; Fz = F[key][iz]
        for k in walls:
            a.plot(X[k, 0], X[k, 1], color=MUTED, lw=0.5)
            a.plot(X[k, 0] + sc * Fz[k, 0], X[k, 1] + sc * Fz[k, 1], color={"gbt": GBT, "net": NET, "chk": CHK}[key], lw=0.9)
        a.set_aspect("equal"); a.axis("off"); a.set_title(titles[key], fontsize=6.8)
        b = axs[1, c]
        W = F[key][:, skin, 1]
        cs = b.contourf(X[skin, 0] - X[:, 0].min(), z, W, levels=np.linspace(-1, 1, 21), cmap="RdBu_r")
        b.set_xlabel(r"position across the cell [mm]")
        if c == 0:
            b.set_ylabel(r"position along the panel [mm]")
        else:
            b.set_yticklabels([])
    cb = fig.colorbar(cs, ax=axs[1, :], fraction=0.025, pad=0.015); cb.set_label("skin out-of-plane displacement (scaled)")
    cb.set_ticks([-1, 0, 1])
    axs[0, 0].text(-0.02, 1.12, "(a)", transform=axs[0, 0].transAxes, fontsize=8, ha="right")
    axs[1, 0].text(-0.02, 1.04, "(b)", transform=axs[1, 0].transAxes, fontsize=8, ha="right")
    save(fig, "fig_modes")
    print("modes: section at z =", round(float(z[iz]), 1), "of L =", float(M["L"]))


# ---------------------------------------------------------------- design space and data split
tr = list(csv.DictReader(open(R / "results/expert_tables/symmetry_crossply_SS_v2_train.csv")))
te = list(csv.DictReader(open(R / "results/expert_tables/symmetry_crossply_SS_v2_test.csv")))
fig, ax = plt.subplots(figsize=(0.62 * FULL, 58 * MM))
for role, mk, c, mf, nm in (("train", "o", GBT, GBT, "training (120, with labels)"), ("validation", "s", NET, "none", "validation (32)")):
    pts = np.array([[float(r["bs"]), float(r["beta"])] for r in tr if r["role"] == role])
    ax.plot(pts[:, 0], pts[:, 1], mk, ms=3.2, mew=0.8, color=c, mfc=mf, label=nm, ls="")
pts = np.array([[float(r["bs"]), float(r["beta"])] for r in te])
ax.plot(pts[:, 0], pts[:, 1], "^", ms=3.6, color=CHK, mew=0, ls="", label="unseen test (40)")
pp = np.array([[q["bs"], q["beta"]] for q in P1])
ax.plot(pp[:, 0], pp[:, 1], "x", ms=4.5, mew=1.0, color=INK, ls="", label="Abaqus points of Paper 1 (22)")
ax.axhline(0.75, color=MUTED, lw=0.6, ls=(0, (3, 2)))
ax.set_xlabel(r"stringer pitch $b_s$ [mm]"); ax.set_ylabel(r"aspect ratio $\beta = a/b_s$"); grid(ax)
ax.set_xlim(115, 295); ax.set_ylim(0.55, 3.75)
ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1.0), fontsize=6.3)
save(fig, "fig_designs")
print("design figure: train", sum(r["role"] == "train" for r in tr), "val", sum(r["role"] == "validation" for r in tr), "test", len(te))
