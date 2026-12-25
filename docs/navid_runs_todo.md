# Runs and tests to do after the review of Dr. Kharghani's comments (state after 15 of 26 comments, 22 Dec 2026)
Word order so far: 11 13 15 16 17 19 20 21 23 24 25 28 30 33 34. Update after every further comment. Nothing here is started.

## A. No training
A1 (#13) recompute abstract, tables, figures for 5 networks / 200 test designs (existing results)
A2 (#30) signed errors, mean and 5/95 % quantiles, also for the Rayleigh-Ritz load and the check steps
A3 (#28, with #48) direct inertia bound on coupled lay-ups and near a mode transition (operators must be rebuilt)
A4 (#15, optional, untested) project the final vector to the full GBT spline space -> upper bound of full GBT
A5 (#11, #33, #34) no run: mark beta = 0.72; offset diagnosis and few-label numbers already exist

## B. Decide before any new label
B1 (#60) width condition. If it changes, full GBT references, POD, labels and networks all change
B2 (#15) conforming longitudinal space: yes/no (new labels). Current decision: text only, future work
B3 (#16) Gram clean-up in labels and training, not only in the bound
B4 (#17, optional) one fixed whitening

## C. Code changes for the retraining
C1 (#33) bias-corrected load target   C2 (#33) consistency term load <-> Rayleigh-Ritz load
C3 (#33) train both variants to convergence (physics-only still improving at 60 steps)
C4 (#20) one input scaling   C5 (#21) softplus ordering   C6 (#19) smaller encoder, weight decay (test)

## D. Runs
D1 pilot, periodic cross-ply, 1 seed: labels, physics-only, hybrid; compare with the present network; stop if not better
D2 (#19) 5 networks x {physics-only, hybrid} x 3 seeds = 30 trainings
D3 (#34) data-only vs hybrid, 10/40/120 labels, 3 seeds, periodic cross-ply = 18 trainings (3 shared with D2)
D4 repeat: 200 test designs, GP and other starts, Abaqus points of Paper 1, check, bound, cost table, figures
Rough time at 4.6 h labels per network (152 x 108 s) and 2 h per training of 30 steps: D1 ~11 h; all ~130 h (physics-only
at 60 steps). The earlier ~53 h counted only one variant per lay-up and 30 steps.

# REDUCED PLAN (22 Dec, 14:50, proposed after Aya: "is all this important?"; not yet confirmed)
Correction of the ~130 h estimate: (a) uninterrupted 30-step trainings took 0.6-1.1 h (logs), not 2 h; (b) labels stay valid if width and
space stay the same; cross-ply symmetry has operators, loads and modes of all 152 labels and 40 test designs on disk (checked).
For the coupled lay-ups and periodic cross-ply only the loads remain (results/expert_tables); operators must be rebuilt.
Report and replies: NO training. Paper:
P1 pilot, cross-ply symmetry (identical to periodic, 0.00 %), physics-only 60 steps + hybrid 30 steps, C1-C5: ~3 h, no labels
P2 if better: two more seeds of P1: ~6 h
P3 if better: QI, 0-rich, +-45 periodic, physics-only, 60 steps, one seed: ~6 h + rebuilding operators, no new labels
Total ~15 h. Dropped: 18 runs of #34 (state openly that no advantage is shown, as Navid allows), 3 seeds on every lay-up,
smaller encoder, fixed whitening, conforming space. Optional: hybrid for the three coupled lay-ups, +~14 h (mode labels again).
A changed width condition (#60) would require new labels everywhere. Replies #19, #33, #34 must promise only what is confirmed.

After #36 (24 Dec): no new run needed (GP test on unseen skin sequences done, existing labels). Optional, future: one network for all
industrial lay-ups with whole sequences held out.
After #37 (24 Dec):
- No training: replace the GP baseline by Matern 5/2 (Tables, cost study).
- Optional, no training: full GBT modes for the coupled lay-ups (about 10.7 s per design, 120 designs = ~20 min per lay-up) to test the branch model there.
- Before the pilot: decide whether the network predicts N(b_s, a/m) and takes the minimum over m (0-rich needs care, mixed modes).
After #38 (24 Dec): C7 exact K metric in the subspace loss (with #16); C8 ordered term for mode 1. No training: principal angles for the other lay-ups (needs
their GBT modes, same run as after #37); MAC from w in all tables.
After #42 (24 Dec): no run.
After #47 (24 Dec): inertia check at transitions done for cross-ply (4 designs, 5 % and 1 %). Still open: coupled lay-ups (rebuild operators, #48); sparse LDL for long panels (code, no training).
After #48 (25 Dec): A3 DONE (coupled lay-ups and mode transitions, 4 designs). Open, no training: time the extra steps separately when the cost table is redone (#51); sparse LDL for long panels.
After #51 (25 Dec): NEW LABEL METHOD, about 30 s instead of 108 s (projection of the full GBT modes + 1 step). Labels of one network (152): ~1.3 h instead of 4.6 h.
Consequences: optional hybrid for the three coupled lay-ups ~6-7 h (was ~14 h); if #60 changes the width condition, new labels for four lay-ups ~5 h (was ~18 h). Test first on one coupled lay-up.
After #56 (25 Dec): RB baseline done for cross-ply symmetry. Open, no network training: label modes of QI, 0-rich, +-45, cross-ply periodic with the new method (152 x 30 s = ~1.3 h each) -> RB row of Table 8
for all five networks, and at the same time the branch model (#37) and principal angles (#38) for these lay-ups.
After #60 (25 Dec): 20 cells free / constant width and line load / end shortening DONE (strip solver). B1 is the open decision: if B, order = GBT pre-buckling with free width (code + check against
results/free_width.csv and Abaqus) -> full GBT, labels -> pilot -> rest. Do not retrain anything for constant width before this is settled.
After #61 (25 Dec): predicted pre-buckling forces tested (cross-ply). Open, no network training: end-to-end timing; other lay-ups (10-40 pre-buckling solutions each, about 4 s per design = minutes); decision by Aya
whether the check uses them (faster, bound only up to about 0.07 %) or keeps the solver's own state (true bound). Table 8 at eta <= 1 % for the four periodic networks (operators to rebuild).
