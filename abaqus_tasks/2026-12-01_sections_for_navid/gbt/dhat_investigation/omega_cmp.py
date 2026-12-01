import sys, json, time, importlib.util
path = sys.argv[1]
sys.argv = [path]
spec = importlib.util.spec_from_file_location("aya_gbt_v32", path); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
LAY = {"Isotropic": ("iso", [], []), "Cross-ply": ("cfrp", [0,90,0,90,90,0,90,0], [0,90,0,90,0,90,0]),
       "Sym1": ("cfrp", [45,-45,-45,45,45,-45,-45,45], [45,-45,45,-45,45,-45,45]),
       "Sym2": ("cfrp", [60,-30,-30,60,60,-30,-30,60], [60,-30,60,-30,60,-30,60]),
       "Unsym": ("cfrp", [0,30,60,90,0,30,60,90], [0,30,60,90,0,30,60])}
pc = [json.loads(l) for l in open("/home/claude/paper2pinnaya/manuscript/results/periodic_curves.jsonl")]
m.OMEGA_SIDE_BC = "periodic"
for lay, bs, beta, bc in [("Sym1",150.0,1.5,"SS"), ("Cross-ply",150.0,1.5,"SS"), ("Unsym",285.5,0.75,"SS"), ("Sym2",150.0,3.0,"SS"), ("Isotropic",285.5,1.5,"SS"), ("Sym1",150.0,1.5,"CC")]:
    mt, sk, st = LAY[lay]
    pan = m.make_omega_panel(bs, mt, sk, st)
    t0 = time.time(); ev, info = m.omega_gbt_buckling(pan, beta * bs, bc=bc, nmodes=2)
    paper = [x["N"] for x in pc if x["layup"] == lay and abs(x["bs"]-bs) < 1e-6 and abs(x["beta"]-beta) < 1e-9 and x["bc"] == bc]
    print(path.split("/")[-2], lay, bs, beta, bc, "N = %.4f" % ev[0][0], "paper %.4f" % paper[-1] if paper else "", "%.0f s" % (time.time()-t0), flush=True)
