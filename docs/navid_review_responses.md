# Responses to the review by Dr. Navid Kharghani (Paper2-NK-review.docx)
Runs and tests collected from the comments: see docs/navid_runs_todo.md.
Worked through with Aya one comment at a time (started 22 Dec 2026). Edits are collected here and applied at the end.

## 1. Comment #11 (Minor) - Sec. 2.1, "The 22 points ... except one point at beta = 0.72."
**Comment:** "explain clearly."
**Planned edit:** replace the sentence by:
"The comparison with Paper 1 (Section 5.2) uses the 22 designs at which Paper 1 has Abaqus results (cross-ply skin,
symmetry sides, simply supported ends; Paper 1, Table 2). All of them lie inside the design range of the networks except
one design with beta = 0.72, slightly below the lower limit beta = 0.75, where the networks extrapolate; this design is
marked in Table 5 and Figure 2."
Plus: mark the beta = 0.72 design in Table 5 (see #42 (v)).
**Reply to Dr. Kharghani:**
Thank you, the sentence was too short. It now states which 22 points are meant (the Abaqus points of Paper 1, Table 2:
cross-ply skin, symmetry sides, SS ends), what they are used for (the comparison with Paper 1 in Section 5.2), and that
one of them (beta = 0.72) lies slightly below the lower limit beta = 0.75 of the networks, so that the networks
extrapolate there. This design is now marked in Table 5 and Figure 2 (see also our reply to your comment on Table 5).

## 2. Comment #13 (Major) - symmetry sides for lay-ups with bending-twisting coupling
**Decision (Aya, 22 Dec): option B.** Symmetry sides only for the cross-ply skin (exact there, D16 = D26 = 0, and needed
for the comparison with Paper 1); the three symmetry networks of the coupled lay-ups (QI, 0-rich, +-45) are dropped.
The periodic networks are the model of a wide panel for all four lay-ups. Five networks remain.
**Data used (verified):** full GBT, symmetry vs periodic, all 192 designs per lay-up (results/expert_tables):
cross-ply 0.00 %; QI mean -0.10 %, range -1.01..+0.23 % (sym lower in 111, higher in 73 designs); 0-rich -0.08 %,
-1.79..+0.76 % (122 / 63); +-45 +0.03 %, -0.10..+0.12 % (51 / 121).
**NOT used:** the abq_sym column of manuscript/src/omega_results_V32.csv (coupled lay-ups): no symmetry jobs exist on
Aya's laptop (only _PBC jobs), and two values coincide exactly with other cells (32.275 = Cross-ply CC 150/3,
31.464 = Cross-ply SS 150/1.5). The GBT paper does not use this column (figs_periodic.py; figs.py only in the old
fig3/fig4 functions). The V32 header line "omega (60 cases, symmetry sides) 0.58 %" is therefore unverified.
**Planned edits:**
- Sec. 2.1 / Table 2: networks = periodic sides for all four lay-ups + symmetry sides for cross-ply (5 networks);
  sentence: for lay-ups with D16, D26 != 0 the side line is not a plane of symmetry, so only the periodic cell
  represents the wide panel; symmetry sides are kept for the cross-ply skin, where they are exact and give the same N_cr
  as periodic sides (0.00 % over 192 designs), for the comparison with Paper 1.
- Equations of both side conditions (Sec. 3.2):
  symmetry: U_X(s,x) = 0, theta(s,x) = 0, s in {s_L, s_R} (nodal: e_{X,s}^T U_k = 0, e_{theta,s}^T Theta_k = 0, every
  mode k), as XSYMM (U1 = UR3 = 0) of the Abaqus models; UR2 (drilling) has no GBT counterpart.
  periodic: U_X(s_L) - U_X(s_R) = 0, U_Y(s_L) - U_Y(s_R) = 0, theta(s_L) - theta(s_R) = 0 (GBT paper).
- All results recomputed for 5 networks (200 test designs instead of 320): abstract, Tables 3, 4?, 6, 8, Figs 9-13,
  conclusions. Only existing per-network results are used (no retraining).
**Reply to Dr. Kharghani:**
Thank you, we agree. For lay-ups with D16, D26 != 0 the side line is not a plane of symmetry of the panel, so a cell
with symmetry sides is not a part of the wide panel but a differently supported structure. (i) In GBT the symmetry
sides were imposed as U_X = 0 and theta = 0 at both side nodes for every cross-section mode (the counterpart of
U1 = UR3 = 0 of the Abaqus models), in the same way as the periodic conditions of the GBT paper; the report now gives
both sets of equations. (ii) Over all 192 designs per lay-up, full GBT with symmetry sides differs from periodic sides
by 0.00 % for cross-ply, by -0.10 % on average (-1.01 to +0.23 %) for QI, -0.08 % (-1.79 to +0.76 %) for 0-rich and
+0.03 % (-0.10 to +0.12 %) for +-45; the difference is therefore small and of both signs (the two conditions are not
nested: symmetry fixes U_X and theta, periodic couples U_X, U_Y and theta of the two edges). (iii) Since the difference
is small but the symmetry cell has no physical meaning for coupled lay-ups, we removed the three coupled symmetry
networks. Symmetry sides are kept only for the cross-ply skin, where they are exact (identical to periodic sides) and
needed for the comparison with the Abaqus results of Paper 1. All results are now given for the remaining five networks.

## 3. Comment #15 (Major) - shared space not a subspace of full GBT
**Decision (Aya, 22 Dec): no rebuild, no relabelling, no retraining.** Text corrections only (level 1).
**Data (results/expert_tables, 152 labels per network):** reduced model vs full GBT, five remaining networks (760 labels):
-0.041 to +0.329 %; below full GBT in 149 of 760 (cross-ply periodic 77, cross-ply symmetry 70, +-45 periodic 2, QI and
0-rich 0). The "7 of 1064, at most 0.005 %" of the report is the one-network study only; do not quote it alone.
**Checked in the code (operators.long_classes):** SS = U_Y of all nodes zero at both ends via null space, as full GBT.
**Planned edits:** (a) "upper bound of the reduced model" everywhere + the numbers above; (b) SS equation R a(0) = R a(a) = 0;
(c) own POD basis per side condition; (d) quadrature not exact for sin/cos, included in the difference above; (e) conforming
space named as future work.
**Optional, untested, no retraining:** project the final vector of the check onto the full GBT spline space (end conditions
kept) and evaluate its Rayleigh quotient with the full GBT matrices -> upper bound of full GBT for that answer.
**Reply to Dr. Kharghani:**
Thank you. (i), (ii) You are right: the dictionary is not contained in the spline space of full GBT, and the solver's
Gauss points do not integrate it exactly. The checked load is therefore an upper bound of the reduced model only, and the
report now says so consistently. Both effects together are small: over the 760 labels of the five networks the reduced
model differs from full GBT by -0.04 to +0.33 %, and it lies below full GBT in 149 designs, almost all cross-ply. A
conforming space, as you propose, would need new labels and new training; we name it as the next development step.
(iii) The simply supported ends are imposed as in full GBT: U_Y = 0 at every end node, through the null space of the nodal
deflections, with U_X, warping and rotations free. The description was too short; the equation is now given. (iv) Each side
condition has its own POD basis, computed from full GBT modes with the same side condition; this is now stated.

## 4. Comment #17 (Minor) - whitened coordinates depend on the design (status: proposed, Aya to confirm)
**Verdict:** correct. L comes from the block diagonal of K of each design. No trace of a fixed-whitening test in the log.
**Planned edit (Sec. 3.2, whitening paragraph; no retraining):** "The unknowns q have the same meaning for every design;
the whitened coordinates q~ = L q do not, because L is computed from the matrix K of each design. The network therefore
predicts its output in an energy metric that varies with the design. L is known before the prediction, so q = L^-1 q~ is
recovered exactly. A single whitening for all designs, for example from the mean K of the training designs, was not tested."
**Reply to Dr. Kharghani:**
Thank you, this is correct. The unknowns q have the same meaning for every design, but q~ = Lq does not, since L is computed
from K of each design. The report now states this, and that q is recovered exactly because L is known for the given design.
We have not tested a fixed whitening; we mention it as a possible simplification of the learning target.

## NOTE on order: in Word the 4th comment is #16 (K singular), the 5th is #17 (whitening). Order from here follows Word:
11 13 15 16 17 19 20 21 23 24 25 28 30 33 34 36 37 38 42 47 48 51 56 60 61 63.
#16 refers to a "comment on Eq. 9" that is not in the file Aya received.
## Comment #16 (Major) - facts checked 22 Dec
- Rayleigh-Ritz step (spectral.rayleigh_ritz) uses no Cholesky of V^T K V: eigen-decomposition of the 24x24 matrix,
  directions with eigenvalue < 1e-12 of the largest are dropped.
- N of the check vs N of the same vector after the Gram clean-up: equal within 1e-5 % (6 runs, results/certify/final_*).
- Aya: no retraining -> clean-up not applied to labels/training.

## PLAN (22 Dec, proposed; Aya asked "gather all, then retrain at the end?"): tags TEXT / RETRAIN / ASK. One rebuild at the end,
pilot on periodic cross-ply first; width decision (#60) before any new labels. Tags so far: #11 TEXT, #13 TEXT (option B),
#15 #16 #17 TEXT now + RETRAIN.
## Comment #19 (Moderate) - network size, two checkpoints, seeds. Tag: TEXT + RETRAIN (draft reply, Aya to confirm)
Facts: 522,723 trainable parameters: encoder 198,144 (38 %), decoder 323,808 (62 %), load head 771. Selection every second
outer step, plain and averaged weights: about 30 candidates, 32 validation designs, 2 checkpoints. One seed per network.
#19: Aya confirmed (22 Dec 13:06), incl. at least three seeds for the paper. Reply: 522,723 trainable parameters (38 % encoder,
62 % decoder, 771 load head), no weight decay; two checkpoints chosen among ~30 candidates on 32 validation designs, now
stated; every table now says one training per network and differences such as 0.36 vs 0.38 % are not interpreted; paper:
>= 3 seeds with mean and spread, smaller encoder and weight decay for the load path tested.

## Comment #20 (Minor) - two input scalings in sequence. Tag: TEXT now; one scaling in the code if retrained (draft)
Facts (all 8 networks): standardisation = mean 0.000, std 0.581 (b_s) and 0.577 (beta), i.e. only a factor 1.72 / 1.73 on
xi-hat of Eq. (13). Eq. (13) is also the input of the GP, so it stays.
Edit: delete the standardisation as a separate step; "the network receives 1.72 xi_1 and 1.73 xi_2".
#20: Aya continued after the explanation (22 Dec 13:16) -> accepted.

## Comment #21 (Minor) - ordering N1 <= N2 <= N3. Tag: TEXT now + RETRAIN (softplus) (draft)
Facts: 101 x 101 grid over the design range, networks with 120 labels, five kept networks: N2 < N1 at 0.29 % (periodic QI)
and 0.78 % (periodic 0-rich) of the points, never for the other three; N3 < N2 never; largest violation 0.24 %.
N2, N3 enter only the training loss, no result of the report.
#21: Aya continued (22 Dec 13:22) -> accepted.

## Comment #23 (Moderate) - "natural gradient" is the wrong name. Tag: TEXT (draft)
Verdict: correct (epinn.py: targets from ritz_ng_target, then Adam on the subspace fit loss; no Gram matrix of the network).
Places: report.tex lines 210 (Sec 3.2), 260 (Sec 3.4), 401 (Table 3), 420 (Sec 4). New name: "target fitting with the
eigensolver in the loop". Muller & Zeinhofer [engd]: remove, or keep only to say how it differs.
New references (checked online 22 Dec): Um et al., Solver-in-the-Loop, NeurIPS 33 (2020), arXiv 2007.00016;
NOWS: neural operator warm starts for iterative solvers, Eshaghi et al., arXiv 2511.02481;
Deep Learning for Subspace Regression, arXiv 2509.23249 - IMPORTANT, CLOSE TO OURS: network predicts a subspace that
initialises LOBPCG for parametric elliptic eigenproblems (App. F.6). Not found by the Web of Science search (preprint).
Read it in full before the paper; must be cited in "Relation to other work"; warm-starting LOBPCG is not new in itself.
### Fanaskov, Trifonov, Rudikov, Muravleva, Oseledets, "Deep Learning for Subspace Regression", arXiv 2509.23249 (read 22 Dec,
via page summaries of the whole text, two questions; Aya to read Sec. 3 and App. F.6 herself)
SAME AS OURS: (1) network predicts a subspace, compared through its span only; (2) more vectors than targets (theirs 10->10..40,
ours 3->8); (3) projector loss = our subspace_fit_loss up to weights and metric; (4) warm start of LOBPCG.
DIFFERENT: purely data-driven (4000 labelled samples), no solver or energy in training; standard elliptic / Schroedinger
eigenproblems, finite differences; no error estimate or bound of the final eigenvalue; no structural mechanics or buckling.
Consequence: do NOT claim (1)-(4) as new. Cite at the loss (Sec 3.4), at R = 8 candidates, and in "Relation to other work".

## Comment #24 (Minor) - conditioning of the projector. Tag: TEXT (draft)
Facts: subspace_fit_loss uses torch.linalg.qr of the eight vectors (double precision) and Q Q^T; the inverse in the report's
formula is never formed. No Tikhonov term. Measured conditioning: results/candidate_conditioning.json
(scripts/candidate_conditioning.py, 441 points per network).
#23, #24: Aya continued -> accepted.

## Comment #25 (Minor) - Eqs. (21)-(23) are standard. Tag: TEXT (draft)
Edit: delete Eqs. (21)-(23) (Adam, cosine, weight averaging); one sentence with citations [adam], [sgdr], [polyak, swa] and a
table of hyper-parameters; Sec. 5.3 refers to the table instead of eq:lr. Later equations are renumbered (21 -> ex 24, ...):
use the NEW numbers in all replies to Dr. Kharghani and name the old ones in brackets.
#25: Aya continued -> accepted.

## Comment #28 (Minor) - proof correct; two remarks. Tag: TEXT + NEW RESULT, no retraining (draft)
(i) leads to a much tighter bound: choose sigma = mu (1 + delta) with small delta and count eigenvalues; no residual needed.
Test (scripts/certify_final.py, results/certify_direct, 3 designs x 2 tolerances), proven width delta, old -> new:
tol 0.01: 2.2-2.6 % -> 0.1 / 0.1 / 0.2 %;  tol 0.05: 4.6-6.7 % -> 0.5 / 0.5 / 1.0 %.
Control: at sigma = mu (1 - 1e-4) the count is 1 in all six runs, so the count resolves the critical eigenvalue.
Valid for the cleaned shared space, in floating-point arithmetic. Makes eta_K (and the wrong sentence of #48) unnecessary
for the bound. If adopted: rewrite Sec. 3.6, Table 7, abstract, conclusions ("ten times wider" no longer true). Should be
run on more designs (coupled lay-up, near a mode transition, as asked in #48) before it is claimed generally.
(ii) three models: full GBT -> shared space (difference -0.04..+0.33 %, both signs) -> cleaned shared space (a subspace of
the shared space, so its N_cr is >= that of the shared space, up to rounding). mu > 0 required: state it.
#28: Aya confirmed (22 Dec 13:55): use the direct inertia bound; to be run on other lay-ups at #48.

## Comment #30 (Minor) - signed errors. Tag: TEXT + existing data (draft)
Computed: scripts/signed_errors.py -> results/signed_errors.json (reproduces the reported absolute errors, e.g. 1.14 / 4.92 %).
Five kept networks: with 120 labels signed mean +0.01..+0.14 % (no bias); physics only +5.8..+11.9 %, above full GBT for
199 of 200 designs (pure bias) -> feeds #33.
Edit: Eq. (31) signed; main tables: mean and 5 %/95 % quantiles next to mean |e|; same for Ritz and check when rebuilt.
#30: Aya continued -> accepted.

## Comment #33 (Major) - bias built into the physics-only loss; load head not linked to the modes. Tag: TEXT now + RETRAIN (draft)
Verdict: correct on all three points. Code: ritz_ng_target -> logN target = Rayleigh-Ritz load of one eigen-step (upper bound);
logN and the modes are separate outputs of the same encoder.
Test without retraining: one constant factor per network from the 32 validation labels (already used for selection), physics-only,
five networks, 40 test designs, mean |e|: cross-ply per 11.52 -> 3.38, QI 6.70 -> 2.19, 0-rich 8.57 -> 3.04, +-45 5.80 -> 3.13,
cross-ply sym 11.93 -> 2.98 %; max 8.1..16.7 %. So about 1/2 to 3/4 of the error is a constant offset. Diagnostic only: it uses
labels; not compared with a GP on 32 labels.
Edits now: Sec. 4 (line 426) "a property of physics-only training" -> of this loss; "without labels" -> "without labels in the
loss"; hybrid head = regression on 120 labels. Retraining: bias-corrected target, consistency term, both to convergence.
## Comment #34 (Moderate) text read; next.
#33: Aya continued -> accepted.

## Comment #34 (Moderate) - Table 4 does not support the hybrid loss. Tag: TEXT now + small RETRAIN test (draft)
Verdict: correct. Numbers he quotes are those of Table 4. No data-only run with few labels and no second seed exists.
Edits now: replace "The hybrid loss was therefore retained" by a neutral statement (no measurable advantage at this label count,
one seed); no claim "physics provides the modes" for the check.
Decisive test for the pilot: data-only vs hybrid, 10 / 40 / 120 labels, 3 seeds, periodic cross-ply, same steps, both converged.
Evidence against an advantage with few labels (current loss, symmetry cross-ply, instant load mean error): hybrid 10 labels 10.45 %,
20 labels 9.34 %, 120 labels 1.14 %; physics-only 11.93 %; GP 10 labels 3.32 %, 20 labels 2.29 %. Cause: the biased physics target (#33).
So the few-label test only makes sense after the bias fix. Checked: no data-only network with few labels exists.
Also edit the timeline row (report.tex line 404) "labels correct the predicted load; the physics provides the modes".
#34: Aya continued (24 Dec) -> accepted. Reduced plan of runs: she continued without an explicit yes; ask before any run.

## Comment #36 (Moderate) - lamination parameters instead of 38 ply-angle inputs. Tag: TEXT + NEW RESULT, no retraining (draft)
FACT: the 38 inputs ARE lamination parameters already (designspace.features, epinn.design_inputs): b_s, beta (2), end/side flags (2),
12 lamination parameters for skin and 12 for stringer (24), 4 closed-form loads, 6 wave quantities. The report never says so -> our
omission. So the levelling-off near 5 % is NOT caused by a ply-angle encoding; it comes from the random general lay-ups
(GP at 1000 labels: industrial 0.77 %, general 8.74 %). Thickness is constant (t_ply, ply numbers fixed), so not an input.
NEW TEST (scripts/layup_generalisation.py, results/layup_generalisation.json; existing labels, 598 industrial designs, GP, 6-fold CV),
mean / max |e| %, designs above 5 %:
  random folds:          38 inputs 0.76 / 12.4 (4);  geometry + LP 0.85 / 13.1 (5);  geometry + ply angles 1.51 / 13.1 (44)
  unseen skin sequences: 38 inputs 1.01 / 14.4 (5);  geometry + LP 1.21 / 13.1 (17); geometry + ply angles 11.7 / 188 (188)
Limits: GP, not the network; the stringer sequences were seen; all 24 skin sequences have the same (quasi-isotropic) A matrix, so
only three D parameters vary; the four lay-ups of the report are not all in this set (0-rich has < 10 % 90-degree plies).
Edits: Sec. 4 list the 38 inputs; correct "I did not test any lay-up that none of the networks was trained on" by adding the GP test.
#36: Aya continued (24 Dec) -> accepted.

## Comment #37 (Moderate) - kinks of the load surface; Matern kernel; branch loads. Tag: TEXT + NEW RESULTS, no retraining (draft)
Verdict: correct physically; both suggestions tested on existing labels (scripts/kinks_test.py, branch_filter.py, branch_coupled.py; results/*.json).
(i) Kernel, 120 labels, mean |e| RBF -> Matern 5/2: cross-ply 0.48 -> 0.27, QI 0.47 -> 0.21, 0-rich 0.69 -> 0.14, +-45 0.04 -> 0.04 % (periodic;
cross-ply symmetry as periodic). With Matern the GP is more accurate than the network with 120 labels (about 1.2 / 0.6 / 0.7 / 0.3 / 1.1 %) for all
five networks. 2-sigma coverage with 10 / 20 labels, cross-ply: RBF 62.5 / 60, Matern 5/2 70 / 55, Matern 3/2 72.5 / 60 (periodic) -> mainly few labels.
(ii) Branch model: all branches as ONE smooth function N(b_s, a/m), N_cr = min over m. Cross-ply (symmetry), test designs, mean / max:
  10 labels 3.31 / 18.3 -> 0.12 / 1.1 %;  20: 2.29 / 14.9 -> 0.07 / 0.8;  40: 1.31 / 5.2 -> 0.01 / 0.06;  120: 0.48 / 3.8 -> 0.01 / 0.05 %; m correct in
  40/40. Validation (32 designs): 0.13 / 0.05 / 0.09 / 0.09 % mean, max up to 2.6 % (one design at the edge, b_s 284.8, beta 0.88).
  HONEST: the first version (all three modes) got worse with more labels (bias -22 %): mixed second/third modes. Fixed with share of one harmonic
  >= 0.9; the filter was added after seeing that failure.
  Other lay-ups: label modes no longer stored; 4-fold CV on the 40 test designs, lowest mode only (30 designs train), mean RBF single -> branch: QI 0.79 -> 0.35;
  +-45 0.39 -> 0.33; cross-ply 2.44 -> 0.83 (max 12 -> 30 %, extrapolation); 0-rich 1.05 -> 7.97 % (FAILS: modes mix half-waves, share down to 0.70).
Kinks and errors: +-45 has m = 1 in all 40 test designs (no kinks) and the smallest errors - supports him. Network error is not larger near a tie of two
half-wave numbers (gap < 2 %): cross-ply 0.77 vs 1.24 %, QI 0.50 vs 0.65, 0-rich 0.61 vs 0.70 -> kinks do not explain the network errors alone.
Edits: GP baseline -> Matern 5/2 in all tables; Eq. (36); statement "for six of the eight networks" -> all five; add branch result as cross-ply finding.
CONSEQUENCE: for the instant load of the cross-ply panel, a GP with 10 labels and this physics beats our network with 120 labels by ~10x.
Pilot retraining on cross-ply should be reconsidered: put a/m into the network, or leave the load to this model. Decide after all comments.
## STYLE OF ALL REPLIES (Aya, 24 Dec): shorter, simple wording, first person ("I"), so that they read as written by her. Shorten the earlier ones too when assembling.
#37: Aya continued (24 Dec) -> accepted.

## Comment #38 (Major 2) - the network does not predict the buckling mode. Tag: TEXT + NEW RESULT now, RETRAIN optional (draft)
Verdict: correct; abstract, Sec. 1.3, Fig. 1 caption to be corrected: "a starting subspace". Five kept networks (200 designs): half-wave number correct
34 % (no labels) / 36 % (120 labels), uneven: +-45 36/40, cross-ply periodic 2/40; after 12 check steps 198/200. Mean MAC 0.39 / 0.41.
NEW (scripts/principal_angles.py, results/principal_angles.json; cross-ply symmetry, 32 validation designs), exact energy (K) metric, physics / hybrid:
  part of mode 1 inside the 8-vector span 52 / 51 % (angle 44 / 45 deg); principal angles to modes 1-3: 36, 44, 53 / 37, 45, 54 deg; random 88 deg.
  -> his explanation is only part: Rayleigh-Ritz would pick the mode out of the span, but the span holds only half of it. An ordered term alone is not enough.
  -> the training loss measures the span in the whitened coordinates (block diagonal of K): there only 13 / 24 % instead of 52 / 51 %, i.e. the loss metric differs
     strongly from the true energy. If retrained: use the exact K metric (or clean-up #16 first).
  MAC in-plane, all nodes vs skin deflection w only: identical to 3 decimals on average (0.272 / 0.313). Use w everywhere, as in the GBT paper.
#38: Aya continued (24 Dec) -> accepted.

## Comment #42 (Moderate) - comparison with Paper 1 by levels. Tag: TEXT, numbers ready, no run (draft)
All five points correct. scripts/paper1_levels.py, results/paper1_levels.json. 21 points (without b_s 124.25 / beta 0.72), error vs Abaqus mean / max:
  Physics: Paper 1 PINN (RBS plate) 2.62 / 10.80; full GBT 0.52 / 0.97
  Surrogate: network no labels 13.20 / 22.64; network 120+32 labels 1.82 / 6.44; branch GP (#37) 120 labels 0.52 / 0.95
  Check: from label-free net 0.34 / 0.67; from 120-label net 0.38 / 1.19 (vs full GBT 0.45 / 0.75 and 0.52 / 2.18)
  Tight pitch, 3 points: Paper 1 10.59; GBT 0.93; net 120 1.76.  Other 18: Paper 1 1.29 / 3.54; net 120 1.83 / 6.44.
Nuance: the Paper 1 PINN is trained separately for every panel (3.31 h for 144 panels, about 80 s each), our network answers unseen panels. The Paper 1
counterpart of the instant answer is its MLP surrogate, whose errors against Abaqus at these points we do not have. -> three-level table, not one column.
AYA TO CONFIRM: that none of the 22 Paper 1 values used the Abaqus data term (Navid writes "Paper 1 none").
Edits: Table 5 by level, 21 points + beta 0.72 marked and excluded from the means; text sentence on the 18 points; Conclusion 1 (GBT vs RBS plate model = physics).
#42, Aya's decision (24 Dec, 21:11): build the comparison with Paper 1 on the DIFFERENT PHYSICS of the two models (RBS plate model vs GBT); this is the main message and the
main table (21 points: 2.62 / 10.80 vs 0.52 / 0.97 %; tight pitch, 3 points: 10.59 vs 0.93 %). The instant answer and the check follow as a short second part, with the
sentences Navid asked for (they stay: no labels 13.2 %, 18 points 1.83 vs 1.29 %). Her answer on the data: "only from Abaqus", read as: the only data source of Paper 1 was
Abaqus (flagged panels). So do not write that Paper 1 used no labels at all; write "Abaqus data only for flagged panels".
Revised reply #42: Thank you, I agree with all five points. The comparison is now based on the physics, because this is the real difference between the two papers: the RBS
plate model against GBT. At the 21 points inside the design range the mean error against Abaqus decreases from 2.6 % to 0.5 %, and at the tight pitch from 10.6 % to 0.9 %.
The instant answers and the check are now compared separately. There I say clearly that the network without labels is much worse than Paper 1 (13.2 %), and that away from the
tight pitch the network with labels is also less accurate (1.83 % against 1.29 %). The point beta = 0.72 is marked and not included in the mean values.

## Comment #47 (Major 2) - eta is an indicator, not a guarantee. Tag: TEXT + NEW RESULTS, no training (draft)
All four points correct. (4): 40 geometries -> 1 - 0.05^(1/40) = 7.2 % (rule of three 7.5 %), not 1 %. Five networks = still the same 40 geometries.
scripts/eta_stats.py, results/eta_stats.json (five networks, 5 starts, 1000 runs, vs full GBT): at the stop eta <= 5 %: e mean 0.30, max 2.10 %, no exception; <= 2 %: mean 0.13,
max 0.56 %, none. Smallest eta/e: 2.2 (5 %), 3.1 (2 %). By gap < 1 % / 1-5 % / >= 5 %: smallest 2.7 / 2.2 / 6.3 at 5 % -> margin smaller for close loads, as he says.
EXCEPTIONS EXIST: before the stop, e > eta in 233 of 11467 iterations, all in the first iterations (0-2) from random or copied starts and with eta > 0.6. "never below" is only true
for the network starts / after the stop -> state it. Half-wave number wrong after 12 steps in 2 of 200 (gaps 0.03 and 0.34 %).
Inertia check near half-wave changes, cross-ply symmetry, results/certify_direct (de66f5c6f5ed gap 0.60 %, b64d432bc2a5 0.74 %, 56516139d383 1.85 %, 68b848e527d2 2.44 %): all 4 certified at 5 % and 1 %;
proven width 0.5 % (tol 5 %) and 0.1-0.2 % (tol 1 %); error vs GBT 0.30-0.47 / 0.07-0.10 %; eta_K/eta 1.1-1.5 / 2.6-3.9. With the 3 earlier designs: 7 of 7.
Cost 10-90 s per design with dense matrices, up to 5.4 GB; three long panels (n up to 14367) did not run within the 6.5 GB limit -> sparse LDL needed. NOT cheap yet.
Lehmann-Goerisch / Knyazev not tried.
#47: Aya continued (25 Dec) -> accepted.

## Comment #48 (Major 2) - Table 7 and the ratio eta/eta_K. Tag: TEXT + NEW RESULTS, no training (draft)
He is right: the sentence "eta was 1.6-1.8 times eta_K" is WRONG (our error). The bounds of Table 7 are consistent with Eqs. (28)-(30): e.g. bs 215.8, tol 1 %: eta 0.0099,
eta_K 0.0259, gap 5.5 % -> residual 2.52 %, Temple 2.52 %. scripts/bound_diagnosis.py, results/bound_diagnosis/*.json: 7 designs x 2 tolerances
(cross-ply 3 = Table 7; QI 2ed0686f0e1d gap 1.50 %; 0-rich 29903c38bbaa gap 0.86 % and 5f48228f58ae gap 0.03 %; +-45 13a368181b63 gap 4.05 %; QI/0-rich near a half-wave change).
His three explanations: (a) projection increases the residual: NO, eta of the projected vector is identical to 4 decimals. (b) gap smaller than assumed: NO for Table 7 (gaps 5.5 / 9.0 / 10.3 %,
i.e. larger); (c) implementation: the bound is right, only the sentence was wrong. REAL cause: the norm. eta_K/eta = 0.9-1.5 (tol 5 %), 2.6-5.1 (tol 1 %) -> eta underestimates the K^-1 residual.
FIX = his suggestion of a few LOBPCG steps in the cleaned space, preconditioned with the Cholesky factor of K that the bound needs anyway:
  proven width before (better of residual/Temple): 2.2-4.5 % (tol 1 %), 4.1-6.7 % (tol 5 %); after 2 steps <= 0.071 %; after 4 steps <= 0.0042 %. Count 0 in all cases.
  Independent control by the direct count: width <= 0.02 % certified for all 7. Load then -0.04 ... +0.06 % from full GBT (fixed error of the reduced space).
  -> "ten times wider than the actual error" falls; the band is now narrower than the reduced-space error.
Limits: almost a direct solution of the reduced model, start vectors no longer matter; assembly + factorisation still 10-90 s, i.e. not cheaper than full GBT (about 11 s); memory on long panels.
Extra steps not timed separately. SUPERSEDES the widths planned for #28 (0.1-1.0 %) and quoted in the reply to #47 (0.5 / 0.1-0.2 %): update both when assembling.
Edits: delete the 1.6-1.8 sentence, new Table 7 (7 designs: before / after 2 / after 4 steps), Sec. 3.6 one paragraph, abstract and conclusion 4.
#48: Aya continued (25 Dec) -> accepted.

## Comment #51 (Moderate) - label cost. Tag: TEXT + NEW RESULT, no training (draft)
Correct. scripts/fast_labels.py, results/fast_labels*.json: 5 cross-ply symmetry training designs (10/30/50/70/90 % of the lengths), three lowest modes:
  old label (400 iterations)                                       56-172 s, mean 120 s for these five (108 s over all)
  direct eigensolver (Cholesky of K, block Lanczos, 12 steps)      19.5-74 s, mean 52 s, eta_K <= 1.4e-6
  full GBT modes projected in the K metric + 1 step with K^-1      5.9-31 s, mean 20 s, plus full GBT 10.7 s = about 30 s; loads equal to the direct solution
  projection alone (0 steps): load +0.02 ... +0.24 % above the old label
One thread as for the old labels (3 designs): 6 / 24 / 24 s, i.e. same level. Old labels are 0.003-0.015 % too high (not fully converged) -> negligible for the training.
A first version of the direct solver (scipy LOBPCG from raw random vectors) did not converge.
Break-even, five networks, designs per network, label at 108 -> 30 s: hybrid vs full GBT 6600-9700 -> 3300-4900; vs random start 36,700-50,400 -> 18,400-25,600;
  physics-only (32 validation labels) vs full GBT 3300-5800 -> 2600-4800; vs random 18,000-36,000 -> 13,900-28,000. Conclusion unchanged: the network does not pay off as a start.
Edits: Table 8 with 30 s only, no brackets; one sentence that the labels used here were computed with 400 iterations and that 30 s was measured on five designs; text and Conclusion.
Limit: tested on cross-ply only; not on the coupled lay-ups.
#51: Aya continued (25 Dec) -> accepted.

## Comment #56 (Moderate) - reduced-basis positioning and baseline. Tag: TEXT + NEW RESULT, no training (draft)
All four qualifications correct; the baseline was missing. scripts/rb_baseline.py, results/rb_baseline/: cross-ply symmetry, all 40 unseen designs, global basis = SVD of the
three lowest modes of the labelled designs, Rayleigh-Ritz in it, 8 lowest vectors start the same check (stop eta <= 5 %).
  labels / vectors: load of the span before the check, mean / max %; steps to 5 % (max); time RB + check
  10 / 30: 28.1 / 101; 6.8 (12); 0.7+1.8 s     40 / 120: 6.9 / 18.2; 4.9 (10); 2.8+1.4 s
  120 / 30: 15.3 / 48; 5.9 (10); 0.7+1.7     120 / 60: 8.9 / 21; 5.3 (10); 1.4+1.5     120 / 120: 5.7 / 15; 4.6 (9); 2.8+1.3
  120 / 240: 3.2 / 8.2; 3.7 (8); 5.4+1.1     120 / 360: 2.3 / 7.4; 3.1 (6); 8.3+1.0
  same designs, cost study: random 11.0 steps, 2.6 s; nearest of 10 / 120: 7.7 / 6.2 steps, 1.9 / 2.0 s; network without / with 120 labels 9.0 / 8.8 steps (start load 23.7 / 24.9 % too high), 2.0 s.
-> The RB start is better than the network in modes and steps, also with 10 labels; in time nobody gains (projection of K and G onto many vectors costs what the steps save).
   Times come from two different runs and vary by some 10 %. RB loads never below full GBT (upper bound). Labels on cross-ply only; other lay-ups need their label modes (about 30 s each, #51).
Text: claims reduced to (1) GBT energy trains the modes, the load of the 120-label network is a regression; (2) shared space over geometry is standard in RB (affine / empirical
interpolation) -> ours: mesh-consistent cross-section basis for GBT, no affine decomposition needed; (3), (4) known tools, applied here to GBT. Novelty = combination and application, plus honest comparison.
#56, two references to add in the "Relation to other work" section (publisher pages checked 25 Dec): Rozza, Huynh, Patera, Arch. Comput. Methods Eng. 15 (2008) 229-275,
doi 10.1007/s11831-008-9019-9 (affine geometry); Barrault, Maday, Nguyen, Patera, C. R. Acad. Sci. Paris Ser. I 339 (2004) 667-672, doi 10.1016/j.crma.2004.08.006 (empirical interpolation).
#56: Aya continued (25 Dec) -> accepted.

## Comment #60 (Major 1) - constant cell width. Tag: TEXT + NEW RESULTS now, DECISION with Navid before any training (draft)
He is right on all points. The frozen solver already has the free condition in its STRIP solver (OMEGA_PERIODIC_MACRO: constant jumps of U1 and U3), not in the GBT solver (raises an error).
scripts/free_width.py, results/free_width.csv (solver file unchanged): periodic SS, b_s 150 (beta 0.75, 1.5, 3) and 285.5 (1.5, 3), four lay-ups = 20 cells.
Check against Abaqus (existing jobs): Sym1 (= our +-45), b_s 150, beta 8: free 15.412 vs 15.396 (+0.10 %); constant width 5.2005 vs 5.222 (-0.41 %).
Change of N_cr, free vs constant width:     cross-ply +2.6..+6.3 %; QI +25.9..+36.7; 0-rich +22.7..+35.1; +-45 +116..+224 % (factor up to 3.2, larger than his 2.6)
Uniform end shortening vs equal line loads, constant width: cross-ply -0.1..+0.4; QI -1.3..-3.8; 0-rich -3.4..-7.8; +-45 -8.4..-14.8 % (GBT paper -8.7..-15.8 for the angle-ply cells)
                                            free width:     cross-ply -0.1..+0.4; QI -0.3..-1.4; 0-rich -2.6..-5.4; +-45 -1.2..-4.0 %
S_ss removed (16 Nov, GBT) vs truly free (8 cells, beta 1.5): cross-ply, QI, 0-rich within 1.1 % (lower), +-45 8.1-8.4 % lower -> in our range it was not non-conservative; the +15 % was the global mode at beta 8.
KEY: jumps in the pre-buckling state only, buckling step with constant width: within 0.10 % of the fully free result (19 cells) -> only the pre-buckling forces change, the periodic
buckling basis can stay. Transverse jump alone = both jumps (3 cells, <= 0.01 %). This is shown with the strip solver, NOT yet in GBT.
The critical half-wave number changes as well (+-45: 1 -> 2..7), so networks trained for constant width cannot be reused for free width.
Options: A constant width stays the network condition; both conditions shown in a table (20 cells), title / abstract / conclusions state the condition; no training.
         B networks for free width: pre-buckling state in GBT (new feature, solver is frozen -> Aya must approve), validation, full GBT + labels ~5 h, training. If anything is retrained, do it here.
Recommendation: A for the report now, ask Navid whether Paper 2 needs B; no pilot before the answer.
Aya's standing decision of 10 Dec (keep constant width) is unchanged until she decides.
#60 DECISION (Aya, 25 Dec 13:47): OPTION A. Keep the constant width, because the GBT paper uses the same condition, and state it clearly in Paper 2 (abstract, method, Table 5, conclusions).
Table fixed / free (20 cells, strip solver, named as such) stays as a sensitivity. Free width in GBT = future work. GBT remains the solver of Paper 2; Abaqus comparison unchanged (all constant width).
Revised reply #60: Thank you, I agree that this is the most important limitation. I keep the constant width in Paper 2, because our GBT paper and the Abaqus models use the same condition, and
the abstract, the method section and the conclusions now state it clearly. To show its effect, I computed 20 cells with a truly free width, using our spline strip solver with free transverse and
shear jumps. For the Sym1 cell at beta = 8 it agrees with Abaqus within 0.1 %. Compared with constant width, Ncr increases by 3-6 % for cross-ply, 23-37 % for QI and 0-rich, and 116-224 % for
+-45. The effect of uniform end shortening (up to -15 %) is given as well, and both stand next to the accuracy values. The networks are valid only for constant width. Only the pre-buckling state
matters (the difference is at most 0.1 %), so the extension of the GBT code should be small; I name it as future work.

## Comment #61 (Major 1) - fast or verified, not both. Tag: TEXT + NEW RESULTS, no training; optional code step (draft)
Correct: Goal 5 is not met as written. scripts/time_parts61.py, prebuckling_pod.py, check_cost61.py; results/time_parts61.json, prebuckling_pod.json, check_cost61.csv.
10.7 s vs 4.6 s: no contradiction. 4.6 s = cells with b_s 150, beta 1.5 (GBT paper); re-timed here 4.9-6.3 s for that cell. Panels with beta 3 take 9.7-13.5 s; the 10.7 s are the mean over
beta 0.75-3.5 with three modes. For the short cell the check (about 4.5 s, sum of parts) is hardly faster than full GBT.
Root cause (1), pre-buckling state 2.8-6.1 s: his POD idea works. POD + GP (Matern 5/2) of S_xx, S_ss, S_xs, 40 unseen cross-ply designs, change of N_cr mean / max:
  10 training designs 0.020 / 0.067 %; 40: 0.011 / 0.043 %; 120: 0.008 / 0.032 %; prediction about 4 ms. Limits: cross-ply symmetry only; the upper bound then holds only up to this error.
  Sum of parts (NOT an end-to-end run): check from the network 0.14 + 0.2 + 1.1 + 2.0 = about 3.4 s instead of 7.3; FAIR comparison: full GBT with the same forces would also fall, 10.7 -> about 6.3 s.
Root cause (2), small basis: RB with 360 vectors (#56) needs 3 steps, but projecting K and G takes 8 s; milliseconds need the small matrices themselves interpolated over (b_s, beta): not tested, loses the bound.
Tolerance, 40 designs, network / random start, steps, time of the steps, error mean / max: 5 %: 8.8 / 12.1, 2.0 / 2.8 s, 0.41 / 0.91 (network); 2 %: 14.5 / 17.4, 3.2 / 3.8 s, 0.14 / 0.54;
  1 %: 21.6 / 23.7, 4.6 / 5.1 s, 0.06 / 0.20; 0.5 %: 31 / 33, 6.4 / 6.8 s (39 of 40 reached). -> at 1 % the network saves 2 steps (0.5 s) only; with the present fixed cost the check then costs as much as full GBT.
Edits: Goal 5 and conclusions "partly met: instant answer without estimate, or checked answer at 68-74 % of full GBT"; column eta <= 1 % in Table 8; sentence on 4.6 / 10.7 s; POD forces as a tested improvement.
Note: 10 Nov Aya chose the solver's own fine pre-buckling state (true bound). Using the predicted forces in the check is therefore her decision.
