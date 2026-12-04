# Omega-panel buckling tool (Paper 2)

A small local web page for the trained networks and the GBT check of Paper 2.

## Start

From the repository folder (`Paper2PINNAya`):

    python tool/app.py

The browser opens http://127.0.0.1:8765 by itself (use `--no-browser` to stop that). On Windows you can also
double-click `tool/start_tool.bat`. Stop the tool with Ctrl+C in the console window.

Needs the same Python packages as the repository: numpy, scipy, torch (and nothing else; the server is the Python
standard library). The first time a lay-up and side condition is used, its network is rebuilt from one GBT design
(a few seconds) and cached in `tool/.cache/` (about 2 MB per network).

## What it does

* **Instant answer**: N_cr from the network trained with 120 GBT solutions, for every change of the inputs (< 1 ms),
  plus the curve of N_cr against beta at the current pitch (solid: 120 labels, dashed: physics only) and the
  instant answer of all four lay-ups.
* **Run GBT check**: builds the GBT matrices of the design (about 4 s), starts LOBPCG from the network's modes (or
  from random vectors) and stops when eta is below the tolerance. Shows every iteration live, the checked N_cr
  (an upper bound of the reduced model), the deformed cross-section and the skin pattern of the mode, and, if
  ticked, full GBT for comparison.
* **List of designs**: instant answers for a CSV (`layup,side,bs,beta`), downloadable.

## Limits (as in the report)

Simply supported loaded ends, constant cell width, lay-ups crossply / quasiiso / zerorich / pm45, b_s 124.25-285.5 mm,
beta 0.75-3.5. Outside this range the page warns: the instant answer is then an extrapolation, the GBT check is still
valid. The error estimate eta measures the iteration error only (the shared space itself is at most 0.49 % from
full GBT).
