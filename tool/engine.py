"""Computation side of the buckling tool: instant answers of the trained networks and the GBT check.

Uses the frozen GBT solver and the trained networks of Paper 2 as they are (runs/experts/*_hybrid_L120.pt and
*_physics_L0.pt, data/shared_basis/basis_*.pkl). Nothing here changes a model or a result.
"""
from __future__ import annotations

import math
import os
import pickle
import sys
import threading
import time
from pathlib import Path

import numpy as np
import torch

ROOT = Path(__file__).resolve().parents[1]


def _find_mkl_once():
    """pypardiso searches the whole Python folder for the MKL library every time the GBT solver factorises a
    matrix (about 1 s here, longer on Windows with a large environment). Find it once and tell pypardiso."""
    if os.environ.get("PYPARDISO_MKL_RT"):
        return
    memo = ROOT / "tool" / ".cache" / "mkl_rt_path.txt"
    try:
        if memo.exists() and Path(memo.read_text().strip()).exists():
            os.environ["PYPARDISO_MKL_RT"] = memo.read_text().strip()
            return
        import ctypes, ctypes.util, glob, site
        path = ctypes.util.find_library("mkl_rt") or ctypes.util.find_library("mkl_rt.1")
        if path is None:
            hits = glob.glob(f"{sys.prefix}/[Ll]ib*/**/*mkl_rt*", recursive=True) or \
                glob.glob(f"{site.USER_BASE}/[Ll]ib*/**/*mkl_rt*", recursive=True)
            for h in sorted(hits, key=len):
                try:
                    ctypes.CDLL(h); path = h; break
                except OSError:
                    pass
        if path:
            os.environ["PYPARDISO_MKL_RT"] = path
            memo.parent.mkdir(exist_ok=True); memo.write_text(path)
    except Exception:
        pass


_find_mkl_once()
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

from pinnbuck import epinn                                                  # noqa: E402
from pinnbuck.designspace import FAMILIES, LAYUP_CATALOG, SPACES, Sample    # noqa: E402
from pinnbuck.families import family_context                                # noqa: E402
from pinnbuck.operators import build_operator                               # noqa: E402
from pinnbuck.ritzspace import ritz_forms, ritz_values                      # noqa: E402
from pinnbuck.spectral import cat, dot, lincomb, rayleigh_ritz              # noqa: E402

LAYUPS = {
    "crossply": "Cross-ply [0/90/0/90]s",
    "quasiiso": "Quasi-isotropic [45/-45/0/90]s",
    "zerorich": "0°-rich [45/0/-45/0]s",
    "pm45": "±45° [45/-45/-45/45]s",
}
SIDES = {"symmetry": "Symmetry line (half pitch)", "periodic": "Periodic cell (two pitches)"}
RANGE = SPACES["v2"]                     # bs (124.25, 285.5), beta (0.75, 3.5)
MODELS = {"hybrid_L120": "trained with 120 GBT solutions", "physics_L0": "trained on physics only"}

torch.set_num_threads(max(1, min(4, torch.get_num_threads())))
epinn.INPUT_COLS = [0, 1]
_lock = threading.Lock()
_t0 = time.perf_counter()


def log(msg):
    print(f"[{time.perf_counter() - _t0:7.1f} s] {msg}", flush=True)                 # the GBT solver uses module-level settings: one design at a time


def sample(layup: str, side: str, bs: float, beta: float) -> Sample:
    sk, st = LAYUP_CATALOG[layup]
    return Sample("omega", dict(bs=float(bs), beta=float(beta), bc="SS", side=side),
                  {"skin": [float(a) for a in sk], "stringer": [float(a) for a in st]},
                  dict(FAMILIES["omega"]["fixed"]), "v2")


def scaled(bs: float, beta: float) -> np.ndarray:
    (b0, b1), (r0, r1) = RANGE["bs"], RANGE["beta"]
    return np.array([2 * (bs - b0) / (b1 - b0) - 1, 2 * (beta - r0) / (r1 - r0) - 1], np.float32)


def in_range(bs: float, beta: float) -> bool:
    return RANGE["bs"][0] - 1e-9 <= bs <= RANGE["bs"][1] + 1e-9 and RANGE["beta"][0] - 1e-9 <= beta <= RANGE["beta"][1] + 1e-9


class Engine:
    def __init__(self):
        self.basis = {}
        self.ckpt = {}
        self.nets = {}                    # (side, layup, model) -> network
        self.ship_dir = ROOT / "tool" / "networks"        # rebuilt networks shipped with the repository
        self.cache_dir = ROOT / "tool" / ".cache"
        self.cache_dir.mkdir(exist_ok=True)

    # ------------------------------------------------------------------ loading
    def _basis(self, side):
        if side not in self.basis:
            self.basis[side] = pickle.load(open(ROOT / f"data/shared_basis/basis_{side}.pkl", "rb"))
        return self.basis[side]

    def _ckpt(self, side, layup, model):
        key = (side, layup, model)
        if key not in self.ckpt:
            self.ckpt[key] = torch.load(ROOT / f"runs/experts/{side}_{layup}_SS_v2_{model}.pt", weights_only=False)
        return self.ckpt[key]

    def _operator(self, s, full_gbt=False):
        op = build_operator(s, self._basis(s.params["side"]), lam_full=None if full_gbt else float("nan"),
                            with_shared_reference=False)
        op.G = op.G.astype(np.float32); op.P = op.P.astype(np.float32)
        op.info["dictionary"] = "d2"
        return op

    def network(self, side, layup, model="hybrid_L120"):
        """The network needs one design to rebuild its layout. The first time, a mid-range design is prepared
        (a few seconds); the rebuilt network (a few MB) is then cached in tool/.cache for later sessions."""
        key = (side, layup, model)
        if key in self.nets:
            return self.nets[key]
        net = None
        for f in (self.ship_dir / f"net_{side}_{layup}_{model}.pt", self.cache_dir / f"net_{side}_{layup}_{model}.pt"):
            if f.exists():
                try:
                    net = torch.load(f, weights_only=False); net.eval()
                    break
                except Exception:
                    net = None
        if net is None:
            log(f"rebuilding the {layup} / {side} network from one GBT design (first time only) ...")
        if net is None:
            with _lock:
                d = epinn.prepare(self._operator(sample(layup, side, 200.0, 2.0)))
            for m in MODELS:                                   # build both models of this network at once
                nm = epinn.net_from_ckpt(self._ckpt(side, layup, m), d)
                torch.save(nm, self.cache_dir / f"net_{side}_{layup}_{m}.pt")
                self.nets[(side, layup, m)] = nm
            del d
            net = self.nets[key]
        self.nets[key] = net
        return net

    # ------------------------------------------------------------------ instant answers
    def instant(self, layup, side, points, model="hybrid_L120"):
        """points: list of (bs, beta). Returns N_cr of the load head for each point (N/mm)."""
        net = self.network(side, layup, model)
        x = torch.as_tensor(np.stack([scaled(b, r) for b, r in points]))
        with torch.no_grad():
            h = net.body(net.scale(x))
            logN = net.hN(h)
        return [float(v) for v in torch.exp(logN[:, 0])]

    # ------------------------------------------------------------------ the check
    def check(self, layup, side, bs, beta, tol=0.05, max_steps=40, full_gbt=False, start="network", progress=None):
        say = progress or (lambda **k: None)
        s = sample(layup, side, bs, beta)
        t0 = time.perf_counter()
        say(stage="Building the GBT matrices of the design" + (" and solving full GBT" if full_gbt else ""))
        log(f"check {layup} / {side}, bs = {bs}, beta = {beta}: building the GBT matrices"
            + (" and solving full GBT (slower)" if full_gbt else ""))
        with _lock:
            op = self._operator(s, full_gbt=full_gbt)
            log("  matrices ready, preparing the reduced model")
            d = epinn.prepare(op)
            geo = self._geometry(s)
        t_op = time.perf_counter() - t0
        log(f"  done after {t_op:.1f} s, starting the iteration")
        net = self.network(side, layup)
        with torch.no_grad():
            Y, logN = net(torch.as_tensor(d.x[None]))
        N_head = float(torch.exp(logN[0, 0]))
        if start == "random":
            g = torch.Generator().manual_seed(0)
            X0 = d.rs.random(8, gen=g)
            X0 = [a.double() for a in X0]
        else:
            Xn = d.fm.color(Y[0][:, d.sel].double())
            X0 = d.rs.unflat(Xn)
        # network mode (lowest Rayleigh-Ritz vector of the 8 candidates)
        Xflat = d.rs.flat(X0)
        Kr, Gr = ritz_forms(d.rs, Xflat); mu, Cc = ritz_values(Kr, Gr)
        Q_start = d.rs.field(d.rs.unflat((Cc[:, 0] @ Xflat)[None]))[0].detach().numpy()
        N_start = float(1 / mu[0])
        say(stage="GBT check running", N_head=N_head)
        hist = []
        t1 = time.perf_counter()

        def step(it, N, eta):
            hist.append(dict(it=it, N=N, eta=eta, t=round(time.perf_counter() - t1, 3)))
            say(stage="GBT check running", history=list(hist), N_head=N_head)

        X, N, eta, steps = _lobpcg(d.rs, X0, d.em.solve, tol, max_steps, step)
        log(f"  check finished: N = {N:.3f} N/mm after {steps} iterations, eta = {100 * eta:.2f} %")
        Q_chk = d.rs.field([a[:1] for a in X])[0].detach().numpy()
        out = dict(layup=layup, side=side, bs=bs, beta=beta, length=float(op.L), in_range=in_range(bs, beta),
                   N_head=N_head, N_start=N_start, N_check=N, eta=eta, steps=steps, converged=eta <= tol, tol=tol,
                   history=hist, t_matrices=round(t_op, 2), t_check=round(time.perf_counter() - t1, 2),
                   N_full=float(d.lam_full) if full_gbt and math.isfinite(float(d.lam_full)) else None,
                   start=start)
        out["mode"] = self._mode_views(geo, d, op, Q_start, Q_chk)
        return out

    # ------------------------------------------------------------------ mode pictures
    def _geometry(self, s):
        with family_context(s) as fc:
            sec = fc.sec
            X = np.asarray(sec.X, float)
            conn = np.array([[int(w[0]), int(w[1])] for w in sec.walls])
        return X, conn

    def _mode_views(self, geo, d, op, Q_start, Q_chk):
        X, conn = geo
        sb = self._basis(d.params["side"])
        Cn = sb.nodal_C; nN = Cn.shape[0] // 3
        nodal = lambda Q: (Q[0][:, :sb.n_conv] @ Cn[:2 * nN].T).reshape(len(op.z), nN, 2)   # ux, uy per node
        Fc, Fs = nodal(Q_chk), nodal(Q_start)
        sgn = np.sign((Fs * Fc).sum()) or 1.0
        Fs = sgn * Fs
        Fc = Fc / np.abs(Fc).max(); Fs = Fs / np.abs(Fs).max()
        iz = int(np.argmax(np.abs(Fc).max(axis=(1, 2))))
        walls = []
        for i, j in conn:
            p, q = X[i], X[j]; dq = q - p; Lw = float(np.hypot(*dq))
            t = ((X - p) @ dq) / Lw ** 2
            off = np.abs((X[:, 0] - p[0]) * dq[1] - (X[:, 1] - p[1]) * dq[0]) / Lw
            k = np.nonzero((off < 1e-6) & (t > -1e-9) & (t < 1 + 1e-9))[0]
            walls.append([int(v) for v in k[np.argsort(t[k])]])
        skin = np.nonzero(np.abs(X[:, 1]) < 1e-9)[0]; skin = skin[np.argsort(X[skin, 0])]
        zi = np.linspace(0, len(op.z) - 1, min(len(op.z), 90)).round().astype(int)
        r = lambda a: np.round(a, 4).tolist()
        return dict(nodes=r(X), walls=walls, z_peak=float(op.z[iz]),
                    section_check=r(Fc[iz]), section_start=r(Fs[iz]),
                    skin_x=r(X[skin, 0] - X[:, 0].min()), skin_z=r(np.asarray(op.z)[zi]),
                    skin_check=r(Fc[zi][:, skin, 1]), skin_start=r(Fs[zi][:, skin, 1]))


def _lobpcg(rs, X, T, tol, max_steps, step, R=8):
    """Block LOBPCG as in scripts/cost_study.py; calls step(it, N, eta) after every iteration (0 = start)."""
    KX, GX = rs.apply_K(X), rs.apply_G(X)
    mu, C = rayleigh_ritz(X, KX, GX, R)
    X, KX, GX = lincomb(X, C), lincomb(KX, C), lincomb(GX, C)
    P = KP = GP = None
    for it in range(max_steps + 1):
        res = [g - mu[:, None, None] * k for g, k in zip(GX, KX)]
        W = T(res)
        eta = float(torch.sqrt(torch.clamp(dot([r[:1] for r in res], [w[:1] for w in W])[0, 0], min=0.0))) / float(mu[0])
        N = 1.0 / float(mu[0])
        step(it, N, eta)
        if eta <= tol or it == max_steps:
            return X, N, eta, it
        KW, GW = rs.apply_K(W), rs.apply_G(W)
        S, KS, GS = (cat(X, W), cat(KX, KW), cat(GX, GW)) if P is None else (cat(X, W, P), cat(KX, KW, KP), cat(GX, GW, GP))
        mu, C = rayleigh_ritz(S, KS, GS, R)
        Xn, KXn, GXn = lincomb(S, C), lincomb(KS, C), lincomb(GS, C)
        Cp = C.clone(); Cp[:R] = 0.0
        P, KP, GP = lincomb(S, Cp), lincomb(KS, Cp), lincomb(GS, Cp)
        X, KX, GX = Xn, KXn, GXn
