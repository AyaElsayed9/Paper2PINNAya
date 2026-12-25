"""Comment #61: time of the parts of full GBT and of the check, two threads, same machine and run.  Cross-ply, periodic, SS.  -> results/time_parts61.json"""
import json, pickle, sys, time
import numpy as np, torch
sys.path[:0] = ["src", "scripts", "tool"]; torch.set_num_threads(2)
from pinnbuck import epinn
from pinnbuck.designspace import FAMILIES, LAYUP_CATALOG, Sample
from pinnbuck.families import family_context
from pinnbuck.operators import build_operator, shared_section, section_operators
sk, st = LAYUP_CATALOG["crossply"]; sb = pickle.load(open("data/shared_basis/basis_periodic.pkl", "rb")); out = []
for bs, be in ((150., 1.5), (150., 1.5), (285.5, 1.5), (150., 3.), (285.5, 3.), (200., 2.125)):
    s = Sample("omega", dict(bs=bs, beta=be, bc="SS", side="periodic"), {"skin": [float(a) for a in sk], "stringer": [float(a) for a in st]}, dict(FAMILIES["omega"]["fixed"]), "v2"); r = dict(bs=bs, beta=be); T = time.perf_counter
    with family_context(s) as fc:
        t = T(); sec = fc.sec; fc.lb; r["section"] = T() - t
        t = T(); N = fc.solve(nev=1)["N"]; r["full_GBT_1mode"] = T() - t
        t = T(); fc.solve(nev=3, return_mode=True); r["full_GBT_3modes"] = T() - t
        t = T(); pre = fc.pre(); r["pre"] = T() - t; t = T(); fc.pre(coarsen=4); r["pre_x4"] = T() - t
        t = T(); w = shared_section(fc.m, sec, sb); section_operators(w, pre, "T" in sec.families); fc.classes(w); r["operators"] = T() - t
    op = build_operator(s, sb, lam_full=N, with_shared_reference=False); op.G = op.G.astype(np.float32); op.P = op.P.astype(np.float32); op.info["dictionary"] = "d2"
    epinn.INPUT_COLS = [0, 1]; t = T(); epinn.prepare(op); r["space_metric"] = T() - t; r["nm"] = int(sec.nm); r["N"] = N
    out.append(r); print({k: round(float(v), 2) for k, v in r.items()}, flush=True)
json.dump(out[1:], open("results/time_parts61.json", "w"), indent=1, default=float)
