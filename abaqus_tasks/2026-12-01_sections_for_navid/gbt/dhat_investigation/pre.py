import sys, time, numpy as np
sys.path.insert(0, "/home/claude/paper2pinnaya/solver")
import aya_gbt_v32 as m
mat = m._STUDY_MATS["cfrp"]; lay = [45, -45, -45, 45]
_, fam0, meth, seg, hx = m._gbt_opts({})
shape, fam, mode = sys.argv[1], sys.argv[2], sys.argv[3]
nodes, walls, cells, f = m.make_section(shape, dict(a=50.0, b=100.0, a1=20.0, a2=30.0), mat, lay, lay, 0.25, 0.25)
cfg = dict(material=mat, layup=lay, nodes=nodes, walls=walls, cells=cells, family=f, shape=shape, layup_b=lay, layup_s=lay)
sec = m.GBTSection(cfg, seg, fam, m.GBT_NMIN)
t0 = time.time()
if mode == "pre":
    r = m.gbt_fsm_solve(sec, 500.0, "SS", method="spline", hx=min(hx, 25.0), pre_only=True)
    Pxx, Pss, Pxs = r["pre"]
    mid = Pxx.shape[0] // 2
    print(shape, fam, "mid-length: Nxx min/max %.5f %.5f  Nss min/max %.5f %.5f  Nxs maxabs %.5f" % (Pxx[mid].min(), Pxx[mid].max(), Pss[mid].min(), Pss[mid].max(), abs(Pxs[mid]).max()),
          " whole: Nss min/max %.5f %.5f" % (Pss.min(), Pss.max()), flush=True)
else:
    r = m.gbt_fsm_solve(sec, 500.0, "SS", method="spline", hx=min(hx, 25.0), prestress=mode)
    print(shape, fam, mode, round(r["P"], 2), round(time.time() - t0), "s", flush=True)
