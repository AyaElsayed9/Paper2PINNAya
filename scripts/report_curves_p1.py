"""N_cr against beta at three stringer pitches of Paper 1 (report figure, Aya 4 Dec 2026: "like Paper 1 Fig. 6").

Same set-up as scripts/pinn_at_paper1_points.py (cross-ply of Paper 1, symmetry side, SS, space v2, dictionary d2),
on a regular beta grid 0.75-3.5 (step 0.25) at b_s = 124.25, 150 and 205 mm: full GBT, the instant answer of the
cross-ply / symmetry network (physics only and hybrid with 120 labels) and its check (stopped at eta <= 5 %).
Nothing tuned; the Abaqus and Paper 1 PINN points are plotted from results_p1/pinn_p1.jsonl.

    THREADS=2 python scripts/report_curves_p1.py   -> results_p1/curves_p1.jsonl (resumable)
"""
import json
import os
import pickle
import sys
from pathlib import Path

import numpy as np
import torch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
from pinnbuck import epinn                                            # noqa: E402
from pinnbuck.designspace import FAMILIES, LAYUP_CATALOG, Sample      # noqa: E402
from pinnbuck.operators import build_operator                         # noqa: E402
import cost_study                                                     # noqa: E402

TAG = "symmetry_crossply_SS_v2"
OUT = ROOT / "results_p1" / "curves_p1.jsonl"


def main():
    torch.set_num_threads(int(os.environ.get("THREADS", "2")))
    cost_study.TOL_STOP, cost_study.MAX_STEPS = 0.05, 40
    done = {(r["bs"], r["beta"]) for r in map(json.loads, open(OUT))} if OUT.exists() else set()
    sb = pickle.load(open(ROOT / "data/shared_basis/basis_symmetry.pkl", "rb"))
    cks = {m: torch.load(ROOT / f"runs/experts/{TAG}_{m}.pt", weights_only=False) for m in ("physics_L0", "hybrid_L120")}
    epinn.INPUT_COLS = [0, 1]
    sk, st = LAYUP_CATALOG["crossply"]
    nets = {}
    for bs in (150.0, 205.0, 124.25):
        for beta in np.round(np.arange(0.75, 3.51, 0.25), 2):
            beta = float(beta)
            if (bs, beta) in done:
                continue
            s = Sample("omega", dict(bs=bs, beta=beta, bc="SS", side="symmetry"),
                       {"skin": [float(a) for a in sk], "stringer": [float(a) for a in st]},
                       dict(FAMILIES["omega"]["fixed"]), "v2")
            op = build_operator(s, sb, lam_full=None)
            op.G = op.G.astype(np.float32); op.P = op.P.astype(np.float32)
            op.info["dictionary"] = "d2"
            d = epinn.prepare(op)
            rec = dict(bs=bs, beta=beta, N_GBT=float(d.lam_full))
            for m, ck in cks.items():
                if m not in nets:
                    nets[m] = epinn.net_from_ckpt(ck, d)
                with torch.no_grad():
                    Y, logN = nets[m](torch.as_tensor(d.x[None]))
                    Y = Y[0][:, d.sel].double()
                Ns, etas, _ = cost_study.trace(d.rs, d.rs.unflat(d.fm.color(Y)), d.em.solve)
                rec[m] = dict(head=float(torch.exp(logN[0, 0])), N_eta5=Ns[-1], steps=len(Ns) - 1, eta=etas[-1])
            OUT.parent.mkdir(exist_ok=True)
            open(OUT, "a").write(json.dumps(rec) + "\n")
            print(bs, beta, round(rec["N_GBT"], 3), {m: round(r["head"], 3) for m, r in rec.items() if isinstance(r, dict)},
                  flush=True)
            del d, op


if __name__ == "__main__":
    main()
