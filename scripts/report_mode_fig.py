"""Mode-shape data for the report figure (Aya's comment 8d, 4 Dec 2026): full GBT mode 1, the network's mode 1
(lowest Ritz vector of its 8 candidates) and the checked mode 1 (block LOBPCG from the network, stopped at
eta <= 5 %), for one Paper 1 point (cross-ply, symmetry side, SS, b_s = 150 mm, beta = 1.69), with the MAC of the
in-plane nodal displacements (as scripts/mode_quality.py).  Nothing tuned.

    python scripts/report_mode_fig.py   -> results_p1/mode_fig_150_169.npz
"""
import pickle
import sys
from pathlib import Path

import numpy as np
import torch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
from pinnbuck import epinn                                                   # noqa: E402
from pinnbuck.designspace import FAMILIES, LAYUP_CATALOG, Sample             # noqa: E402
from pinnbuck.families import family_context                                 # noqa: E402
from pinnbuck.operators import build_operator                                # noqa: E402
from pinnbuck.ritzspace import ritz_forms, ritz_values                       # noqa: E402
from pinnbuck.spectral import cat, dot, lincomb, rayleigh_ritz               # noqa: E402

TAG = "symmetry_crossply_SS_v2"


def lobpcg(rs, X, T, R=8, tol=0.05, max_steps=40):
    KX, GX = rs.apply_K(X), rs.apply_G(X)
    mu, C = rayleigh_ritz(X, KX, GX, R)
    X, KX, GX = lincomb(X, C), lincomb(KX, C), lincomb(GX, C)
    P = KP = GP = None
    for it in range(max_steps + 1):
        res = [g - mu[:, None, None] * k for g, k in zip(GX, KX)]
        W = T(res)
        eta = float(torch.sqrt(torch.clamp(dot([r[:1] for r in res], [w[:1] for w in W])[0, 0], min=0.0))) / float(mu[0])
        if eta <= tol or it == max_steps:
            return X, 1 / float(mu[0]), eta, it
        KW, GW = rs.apply_K(W), rs.apply_G(W)
        S, KS, GS = (cat(X, W), cat(KX, KW), cat(GX, GW)) if P is None else (cat(X, W, P), cat(KX, KW, KP), cat(GX, GW, GP))
        mu, C = rayleigh_ritz(S, KS, GS, R)
        Xn, KXn, GXn = lincomb(S, C), lincomb(KS, C), lincomb(GS, C)
        Cp = C.clone(); Cp[:R] = 0.0
        P, KP, GP = lincomb(S, Cp), lincomb(KS, Cp), lincomb(GS, Cp)
        X, KX, GX = Xn, KXn, GXn


def main():
    torch.set_num_threads(2)
    sb = pickle.load(open(ROOT / "data/shared_basis/basis_symmetry.pkl", "rb"))
    sk, st = LAYUP_CATALOG["crossply"]
    s = Sample("omega", dict(bs=150.0, beta=1.69, bc="SS", side="symmetry"),
               {"skin": [float(a) for a in sk], "stringer": [float(a) for a in st]}, dict(FAMILIES["omega"]["fixed"]), "v2")
    op = build_operator(s, sb, lam_full=None)
    op.G = op.G.astype(np.float32); op.P = op.P.astype(np.float32); op.info["dictionary"] = "d2"
    with family_context(s) as fc:
        sec = fc.sec
        Xn = np.asarray(sec.X, float)
        W = sec.walls
        print("walls example:", W[:2] if hasattr(W, "__getitem__") else W, "| wpart:", list(sec.wpart)[:4])
        conn = np.array([[int(w[0]), int(w[1])] for w in W])
        wpart = np.array([str(p) for p in sec.wpart])
    epinn.INPUT_COLS = [0, 1]
    d = epinn.prepare(op)
    ck = torch.load(ROOT / f"runs/experts/{TAG}_hybrid_L120.pt", weights_only=False)
    net = epinn.net_from_ckpt(ck, d)
    with torch.no_grad():
        Y, logN = net(torch.as_tensor(d.x[None]))
        Y = Y[0][:, d.sel].double()
    Cn = sb.nodal_C; nN = Cn.shape[0] // 3

    def nodal(Q):                                                            # (3, nz, nm) -> (nz, N, 2) in-plane
        return (Q[0][:, :sb.n_conv] @ Cn[:2 * nN].T).reshape(len(op.z), nN, 2)   # rows interleaved: ux, uy per node

    X = d.fm.color(Y)
    Kr, Gr = ritz_forms(d.rs, X); mu, Cc = ritz_values(Kr, Gr)
    Qn = d.rs.field(d.rs.unflat((Cc[:, 0] @ X)[None]))[0].detach().numpy()
    Xc, Nc, eta, steps = lobpcg(d.rs, d.rs.unflat(X), d.em.solve)
    Qc = d.rs.field([a[:1] for a in Xc])[0].detach().numpy()
    Qg = np.asarray(op.teacher, float)[0]
    sw = np.sqrt(np.asarray(op.wz))[:, None, None]
    F = {k: nodal(Q) for k, Q in (("gbt", Qg), ("net", Qn), ("chk", Qc))}
    mac = {k: float(((F[k] * sw).ravel() @ (F["gbt"] * sw).ravel()) ** 2
                    / (((F[k] * sw).ravel() ** 2).sum() * ((F["gbt"] * sw).ravel() ** 2).sum())) for k in ("net", "chk")}
    out = ROOT / "results_p1/mode_fig_150_169.npz"
    np.savez(out, X=Xn, conn=conn, wpart=wpart, z=np.asarray(op.z), L=op.L,
             gbt=F["gbt"], net=F["net"], chk=F["chk"], N_gbt=float(d.lam_full), N_head=float(torch.exp(logN[0, 0])),
             N_netritz=float(1 / mu[0]), N_chk=Nc, eta=eta, steps=steps, mac_net=mac["net"], mac_chk=mac["chk"])
    print("GBT %.3f | head %.3f | network Ritz %.3f (MAC %.3f) | check %.3f after %d steps, eta %.3f (MAC %.4f)"
          % (d.lam_full, float(torch.exp(logN[0, 0])), float(1 / mu[0]), mac["net"], Nc, steps, eta, mac["chk"]))


if __name__ == "__main__":
    main()
