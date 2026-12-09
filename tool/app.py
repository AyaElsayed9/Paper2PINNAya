"""Local web interface for the PINN + GBT buckling tool.

    python tool/app.py            then open http://127.0.0.1:8765 in a browser

Only the Python standard library is used for the server; the computations need numpy, scipy and torch, as
for the rest of the repository.
"""
from __future__ import annotations

import os

# Windows with Anaconda: torch and numpy can each bring their own OpenMP library, and the second one stops the
# whole program at the first heavy computation ("OMP: Error #15"). This setting lets both load.
os.environ.setdefault("KMP_DUPLICATE_LIB_OK", "TRUE")

import csv
import io
import json
import sys
import threading
import traceback
import uuid
import webbrowser
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import engine  # noqa: E402



def keep_full_speed():
    """Windows 11 slows down programs whose window is in the background (power throttling), which made the
    check about five times slower while the browser was in front. Opt this process out of it."""
    if sys.platform != "win32":
        return
    try:
        import ctypes
        from ctypes import wintypes

        class State(ctypes.Structure):
            _fields_ = [("Version", wintypes.ULONG), ("ControlMask", wintypes.ULONG), ("StateMask", wintypes.ULONG)]

        k = ctypes.windll.kernel32
        k.GetCurrentProcess.restype = wintypes.HANDLE
        k.SetProcessInformation.argtypes = [wintypes.HANDLE, ctypes.c_int, ctypes.c_void_p, wintypes.DWORD]
        k.SetProcessInformation.restype = wintypes.BOOL
        k.SetPriorityClass.argtypes = [wintypes.HANDLE, wintypes.DWORD]
        k.SetPriorityClass.restype = wintypes.BOOL
        h = k.GetCurrentProcess()
        st = State(1, 0x1, 0x0)              # execution-speed throttling: controlled, switched off
        ok = k.SetProcessInformation(h, 4, ctypes.byref(st), ctypes.sizeof(st))   # 4 = ProcessPowerThrottling
        k.SetPriorityClass(h, 0x00008000)    # above normal priority
        print("Windows power throttling switched off for the tool" if ok else "Could not switch off power throttling")
    except Exception as exc:
        print(f"Could not switch off power throttling ({exc})")


keep_full_speed()
ENGINE = engine.Engine()
JOBS: dict[str, dict] = {}
STATIC = {"/": ("index.html", "text/html"), "/app.js": ("app.js", "text/javascript"),
          "/style.css": ("style.css", "text/css")}


def run_job(jid, args):
    job = JOBS[jid]

    def progress(**k):
        job.update(k)

    try:
        res = ENGINE.check(args["layup"], args["side"], float(args["bs"]), float(args["beta"]),
                           tol=float(args.get("tol", 0.05)), full_gbt=bool(args.get("full_gbt")),
                           start=args.get("start", "network"), progress=progress)
        job.update(state="done", result=res)
    except Exception as exc:                                  # report the error to the page and the console
        tb = traceback.format_exc()
        print(tb, flush=True)
        (HERE / "tool_errors.log").open("a").write(tb + "\n")
        job.update(state="error", error=f"{type(exc).__name__}: {exc}", trace=tb)


class Handler(BaseHTTPRequestHandler):
    def log_message(self, fmt, *a):
        pass

    def _send(self, code, body, ctype="application/json"):
        data = body if isinstance(body, bytes) else json.dumps(body).encode()
        self.send_response(code)
        self.send_header("Content-Type", ctype + ("; charset=utf-8" if ctype.startswith("text") or ctype.endswith("json") else ""))
        self.send_header("Content-Length", str(len(data)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(data)

    def _body(self):
        n = int(self.headers.get("Content-Length", 0))
        return self.rfile.read(n).decode() if n else ""

    def do_GET(self):
        path = self.path.split("?")[0]
        if path in STATIC:
            name, ctype = STATIC[path]
            return self._send(200, (HERE / "static" / name).read_bytes(), ctype)
        if path == "/api/options":
            return self._send(200, dict(layups=engine.LAYUPS, sides=engine.SIDES,
                                        range={k: list(v) for k, v in engine.RANGE.items()}))
        if path.startswith("/api/job/"):
            job = JOBS.get(path.rsplit("/", 1)[1])
            if not job:
                return self._send(404, {"error": "unknown job"})
            return self._send(200, {k: v for k, v in job.items() if k != "trace"})
        return self._send(404, {"error": "not found"})

    def do_POST(self):
        path = self.path.split("?")[0]
        try:
            if path == "/api/instant":
                a = json.loads(self._body())
                pts = [(float(b), float(r)) for b, r in a["points"]]
                out = {m: ENGINE.instant(a["layup"], a["side"], pts, m) for m in a.get("models", ["hybrid_L120"])}
                return self._send(200, out)
            if path == "/api/compare":
                a = json.loads(self._body())
                pt = [(float(a["bs"]), float(a["beta"]))]
                return self._send(200, {l: ENGINE.instant(l, a["side"], pt)[0] for l in engine.LAYUPS})
            if path == "/api/check":
                a = json.loads(self._body())
                jid = uuid.uuid4().hex[:10]
                JOBS[jid] = dict(state="running", stage="Queued")
                threading.Thread(target=run_job, args=(jid, a), daemon=True).start()
                return self._send(200, {"job": jid})
            if path == "/api/batch":
                rows = list(csv.DictReader(io.StringIO(self._body())))
                out = io.StringIO()
                w = csv.writer(out)
                w.writerow(["layup", "side", "bs_mm", "beta", "N_instant_N_per_mm", "inside_trained_range"])
                for r in rows:
                    lay, side = r.get("layup", "crossply").strip(), r.get("side", "symmetry").strip()
                    bs, beta = float(r["bs"]), float(r["beta"])
                    n = ENGINE.instant(lay, side, [(bs, beta)])[0]
                    w.writerow([lay, side, bs, beta, f"{n:.4f}", "yes" if engine.in_range(bs, beta) else "no"])
                return self._send(200, out.getvalue().encode(), "text/csv")
        except Exception as exc:
            return self._send(400, {"error": f"{type(exc).__name__}: {exc}"})
        return self._send(404, {"error": "not found"})


def main(port=8765):
    srv = ThreadingHTTPServer(("127.0.0.1", port), Handler)
    url = f"http://127.0.0.1:{port}"
    print(f"Buckling tool running at {url}  (Ctrl+C to stop)")
    if "--no-browser" not in sys.argv:
        threading.Timer(1.0, lambda: webbrowser.open(url)).start()
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        pass


if __name__ == "__main__":
    main()
