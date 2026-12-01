import sys, inspect, textwrap
sys.path.insert(0, "src")
from pinnbuck.solver import configure
mat = {"type": "orthotropic", "E1": 180000.0, "E2": 70000.0, "G12": 3500.0, "G13": 3500.0, "G23": 3000.0, "nu12": 0.27}
skin = [10, 70, 70, 10, 10, 70, 70, 10]; stf = [10, 70, 70, 10, 10, 70, 70]
spec = dict(material=mat, pskin=[(a, 0.2) for a in skin], pstiff=[(a, 0.2) for a in stf], b3=30.0, h=35.0, theta=30.0)
for side in ("symmetry", "periodic"):
    with configure(OMEGA_SIDE_BC=side) as m:
        src = textwrap.dedent(inspect.getsource(m.make_omega_panel))
        assert src.count("b1 = 0.1 * (bs - 2.0 * b3)") == 1
        src = src.replace("def make_omega_panel(", "def make_omega_panel_b1(").replace(
            "b1 = 0.1 * (bs - 2.0 * b3)", "b1 = g.get('b1', 0.1 * (bs - 2.0 * b3))")
        ns = m.__dict__; exec(src, ns)
        pan = ns["make_omega_panel_b1"](220.0, None, [], [], spec=dict(spec, b1=6.0))
        ev, info = m.omega_gbt_buckling(pan, 352.0, bc="SS", nmodes=3)
        print(side, "b1 =", pan["info"]["b1"], [(round(e, 3), mm) for e, mm in ev], info["mode_type"])
