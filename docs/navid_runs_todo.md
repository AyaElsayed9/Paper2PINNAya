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
