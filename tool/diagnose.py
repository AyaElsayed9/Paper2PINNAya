"""Timing test of the tool without the browser. Run from the project folder:

    python tool\\diagnose.py

and send the printed lines if the tool is slow or stops.
"""
import os
os.environ.setdefault("KMP_DUPLICATE_LIB_OK", "TRUE")

import platform
import sys
import time
from pathlib import Path

t = time.perf_counter()
def stamp(msg):
    print(f"[{time.perf_counter() - t:7.1f} s] {msg}", flush=True)

stamp(f"Python {sys.version.split()[0]} on {platform.platform()}, {os.cpu_count()} CPU threads")
import numpy, scipy, torch                                      # noqa: E402
stamp(f"numpy {numpy.__version__}, scipy {scipy.__version__}, torch {torch.__version__} ({torch.get_num_threads()} threads)")
try:
    cfg = numpy.show_config(mode="dicts")["Build Dependencies"]["blas"]
    stamp(f"numpy BLAS: {cfg.get('name')} {cfg.get('version', '')}")
except Exception:
    pass

a = numpy.random.rand(1500, 1500)
t1 = time.perf_counter(); numpy.linalg.eigh(a + a.T); stamp(f"numpy eigh 1500x1500: {time.perf_counter() - t1:.2f} s (about 0.5 s on a normal laptop)")

sys.path.insert(0, str(Path(__file__).resolve().parent))
import engine                                                   # noqa: E402
stamp("tool loaded")
E = engine.Engine()
stamp(f"instant answer: {E.instant('crossply', 'symmetry', [(150, 1.69)])[0]:.3f} N/mm (expected 30.865)")
r = E.check("crossply", "symmetry", 150, 1.69)
stamp(f"check: {r['N_check']:.3f} N/mm after {r['steps']} iterations (expected 30.689); matrices {r['t_matrices']} s, iterations {r['t_check']} s")
r = E.check("crossply", "symmetry", 150, 1.69, full_gbt=True)
stamp(f"with full GBT: {r['N_full']:.3f} N/mm (expected 30.601); matrices + full GBT {r['t_matrices']} s")
stamp("all steps finished")
