import sys, importlib.util
path = sys.argv[1]; sys.argv = [path]
spec = importlib.util.spec_from_file_location("aya_gbt_v32", path); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
m.OMEGA_SIDE_BC = "periodic"
for bs in (150.0, 285.5):
    sec = m.omega_gbt_section(m.make_omega_panel(bs, "cfrp", [0,90,0,90,90,0,90,0], [0,90,0,90,0,90,0]))
    print(path.split("/")[-2], bs, "N", sec.N, "nip", sec.nip, "ns", sec.ns, "nmx", sec.nmx, "nms", sec.nms, "total", sec.nm)
