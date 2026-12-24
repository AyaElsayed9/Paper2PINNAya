"""Comment #38 of Dr. Kharghani (24 Dec 2026): cross-ply, symmetry sides, 32 validation designs (their label modes are stored; they were used
to choose the weights, not to train).  Principal angles (energy metric) between the span of the network's 8 candidates and the label modes 1 and 1-3;
MAC of the lowest Rayleigh-Ritz vector with label mode 1 from (a) in-plane displacements of all nodes, (b) the skin deflection w only.
-> results/principal_angles.json"""
import csv, json, pickle, sys
from pathlib import Path
import numpy as np, torch
ROOT = Path(__file__).resolve().parents[1]; sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
from pinnbuck import epinn, opio
from pinnbuck.designspace import Sample
from pinnbuck.families import family_context
from pinnbuck.ritzspace import ritz_forms, ritz_values
torch.set_num_threads(2); epinn.INPUT_COLS = [0, 1]; tag = "symmetry_crossply_SS_v2"
rows = [r for r in csv.DictReader(open(ROOT / f"results/expert_tables/{tag}_train.csv")) if r["role"] != "train"]
sb = pickle.load(open(ROOT / "data/shared_basis/basis_symmetry.pkl", "rb")); Cn = sb.nodal_C; nN = Cn.shape[0] // 3; nets = {}; skin = None
R = {k: dict(cos2_1=[], ang1=[], ang3=[], mac=[], mac_w=[], best_in_span=[], ritz=[]) for k in ("physics_L0", "hybrid_L120", "random")}
for r in rows:
    op = opio.load(ROOT / f"data/operators/{tag}/train/{r['sid']}.pkl"); d = epinn.prepare(op)
    T = torch.load(ROOT / f"data/exact_targets/{tag}/train/{r['sid']}.pt", weights_only=False)["T"].double()
    if skin is None:
        s = Sample(**{k: v for k, v in op.info["sample"].items() if k != "sid"})
        with family_context(s) as fc: Xn = np.asarray(fc.sec.X if hasattr(fc.sec, "X") else fc.sec.nodes, float)
        Xn = Xn.reshape(nN, -1)[:, :2]; ylev = Xn[np.argmin(abs(Xn[:, 0] - Xn[:, 0].min())), 1]; skin = np.where(abs(Xn[:, 1] - ylev) < 1e-6)[0]
        print("nodes", nN, "skin nodes", len(skin), "x-range", Xn[skin, 0].min(), Xn[skin, 0].max(), "of", Xn[:, 0].min(), Xn[:, 0].max(), flush=True)
    sw = np.sqrt(np.asarray(op.wz))[:, None, None]
    def nod(x): return (d.rs.field(d.rs.unflat(x[None]))[0].detach().numpy()[0][:, :sb.n_conv] @ Cn[:2 * nN].T).reshape(len(op.z), nN, 2) * sw
    mac = lambda a, b: float((a.ravel() @ b.ravel()) ** 2 / ((a.ravel() @ a.ravel()) * (b.ravel() @ b.ravel())))
    XT = d.fm.color(T); g = nod(XT[0])
    QT = torch.linalg.qr(T[:3].T)[0]; t1 = T[0] / T[0].norm()
    for k in R:
        if k == "random": Y = torch.randn(8, T.shape[1], dtype=torch.float64, generator=torch.Generator().manual_seed(0))
        else:
            if k not in nets: nets[k] = epinn.net_from_ckpt(torch.load(ROOT / f"runs/experts/{tag}_{k}.pt", weights_only=False), d)
            with torch.no_grad(): Y = nets[k](torch.as_tensor(d.x[None]))[0][0, :, d.sel].double()
        Q = torch.linalg.qr(Y.T)[0]; c = float((Q.T @ t1).norm()); sv = torch.linalg.svdvals(Q.T @ QT).clamp(max=1)
        X = d.fm.color(Y); Kr, Gr = ritz_forms(d.rs, X); mu, C = ritz_values(Kr, Gr); v = nod(C[:, 0] @ X); b = nod(d.fm.color((Q @ (Q.T @ t1))[None])[0])
        Kx, _ = ritz_forms(d.rs, torch.cat([X, XT[:3]])); Kx = Kx.double(); Li = torch.linalg.inv(torch.linalg.cholesky(Kx[:8, :8])); Lt = torch.linalg.inv(torch.linalg.cholesky(Kx[8:, 8:]))
        S = (Li @ Kx[:8, 8:] @ Lt.T); q = R[k]; q.setdefault("K_cos2_1", []).append(float((S[:, 0] ** 2).sum())); q.setdefault("K_cos_3", []).append(torch.linalg.svdvals(S).clamp(max=1).tolist())
        KT, GT = ritz_forms(d.rs, XT[:3]); q.setdefault("label_ritz", []).append(100 * (1 / float(ritz_values(KT, GT)[0][0]) / float(r["N_full"]) - 1)); q.setdefault("label_vs_gbt_mac", []).append(mac(g, (np.asarray(op.teacher, float)[0][0][:, :sb.n_conv] @ Cn[:2 * nN].T).reshape(len(op.z), nN, 2) * sw))
        q["cos2_1"].append(c * c); q["ang1"].append(np.degrees(np.arccos(min(c, 1)))); q["ang3"].append(np.degrees(np.arccos(sv.numpy())).tolist())
        q["mac"].append(mac(v, g)); q["mac_w"].append(mac(v[:, skin, 1], g[:, skin, 1])); q["best_in_span"].append(mac(b[:, skin, 1], g[:, skin, 1])); q["ritz"].append(100 * (1 / float(mu[0]) / float(r["N_full"]) - 1))
    del op, d
for k, q in R.items():
    print(k, {n: (np.round(np.mean(v, 0), 3).tolist(), "min", round(float(np.min(v)), 3), "max", round(float(np.max(v)), 3)) for n, v in q.items()}, "n", len(q["mac"]))
json.dump(R, open(ROOT / "results/principal_angles.json", "w"), indent=1)
