# Solver variants (the frozen solver `solver/aya_gbt_v32.py` is not changed)

## aya_gbt_v32_mfix.py (1 Dec 2026)

Same as `solver/aya_gbt_v32.py` except two lines (GBTSection and OmegaGBTSection, Mindlin M-x vectors):
`sla.orth(ts.T)` -> `sla.orth(ts.T, rcond=1e-8)`.

Why: at an intermediate node of a straight inclined wall the two strip tangents differ only by round-off
(~1e-15). `scipy.linalg.orth` with its default tolerance (about 4e-16 here) then keeps a second direction, i.e. a
Mindlin rotation component normal to the wall that produces no strain: a zero-energy mode.

Effect (Sym1, L = 500 mm, CSTMR):

| section | frozen solver | mfix | Abaqus |
|---|---|---|---|
| double hat SS | 10103.3 N (68 spurious modes) | 12805.5 N | 12840 N |
| single hat SS | 6250.2 N (4 spurious modes) | 6365.5 N | 6346 N |
| C, T, I, Z, RHS, L | unchanged (walls parallel to the axes: no round-off) | unchanged | |
| periodic omega cell (paper), 6 cells checked | 17.3149, 31.2431, 6.8064, 20.1744, 23.7073, CC 15.6059 | identical to 4 decimals | |

The omega cells have 11 (b_s 150) / 8 (b_s 285.5) such spurious vectors in the frozen solver; they do not change
N_cr, but they are counted in the mode numbers: M = 205 / 174 and total 569 / 482 (paper Table 2) become
M = 194 / 166 and total 558 / 474 with the fix.
