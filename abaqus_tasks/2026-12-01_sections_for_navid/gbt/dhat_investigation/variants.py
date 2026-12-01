import sys, time
sys.path.insert(0, "/home/claude/paper2pinnaya/solver")
import aya_gbt_v32 as m
mat = m._STUDY_MATS["cfrp"]; lay = [45, -45, -45, 45]
_, fam, meth, seg, hx = m._gbt_opts({})
W = lambda i, j, pl, part: dict(i=i, j=j, plies=pl, part=part)
pb = [(x, 0.25) for x in lay]; ps = pb; pf = pb + ps
a, b, a1, a2 = 50.0, 100.0, 20.0, 30.0
which = sys.argv[1]
if which == "dhat_merged":      # middle feet as ONE wall (no node at x = 0)
    n = [(-a, 0), (-a/2 - a2/2, 0), (-a/2 - a1/2, b), (-a/2 + a1/2, b), (-a/2 + a2/2, 0),
         (a/2 - a2/2, 0), (a/2 - a1/2, b), (a/2 + a1/2, b), (a/2 + a2/2, 0), (a, 0)]
    w = [W(0,1,pf,"foot"), W(1,2,ps,"leg"), W(2,3,ps,"top"), W(3,4,ps,"leg"), W(1,4,pb,"inner-base"),
         W(4,5,pf,"foot"),
         W(5,6,ps,"leg"), W(6,7,ps,"top"), W(7,8,ps,"leg"), W(5,8,pb,"inner-base"), W(8,9,pf,"foot")]
    cells = [[1,2,3,4],[5,6,7,8]]
elif which == "hat_split":      # single hat with an extra natural node in the right foot
    n = [(-a/2,0),(-a2/2,0),(-a1/2,b),(a1/2,b),(a2/2,0),(a2/2 + 5.0,0),(a/2,0)]
    w = [W(0,1,pf,"foot"), W(1,2,ps,"leg"), W(2,3,ps,"top"), W(3,4,ps,"leg"),
         W(4,5,pf,"foot"), W(5,6,pf,"foot"), W(1,4,pb,"inner-base")]
    cells = [[1,2,3,4]]
else:
    n, w, cells, _ = m.make_section(which, dict(a=a, b=b, a1=a1, a2=a2), mat, lay, lay, 0.25, 0.25)
cfg = dict(material=mat, layup=lay, nodes=n, walls=w, cells=cells, family="D", shape="dhat", layup_b=lay, layup_s=lay)
t0 = time.time()
sec = m.GBTSection(cfg, seg, fam, m.GBT_NMIN)
r = m.gbt_fsm_solve(sec, 500.0, "SS", method="spline", hx=min(hx, 25.0))
print(which, fam, round(r["P"], 2), {k: round(v, 2) for k, v in r["participation"].items()}, round(time.time() - t0), "s", flush=True)
