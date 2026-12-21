# Aya's comments on the Paper 2 progress report (reading 1 Dec 2026)

**STATUS 4 Dec 2026: ALL 11 COMMENTS APPLIED** (report revised 4 Dec, 15 pages; see RESEARCH_LOG 4 Dec).

1. Sec. 1, "(3) a reasonable check instead of the window" and "the window depends on the order in which panels are
   asked": the word "window" is not explained. Name it as Paper 1's logic check, the -15 %/+3 % band around the
   previous panel of the sweep (Paper 1, Eq. 16), and say plainly why the order matters (the same panel can be
   accepted or flagged depending on which panel was computed before it).
2. Sec. 2 (first use, "a POD basis of 241 cross-section modes"): spell out at first use, "a proper orthogonal
   decomposition (POD) basis"; later uses keep "POD". At the end also check every other abbreviation for a
   first-use definition (e.g. LOBPCG, RBS, MLP, GP, SS/CC, CLPT).
3. Sec. 2, Figure 2 (the tool): too simple, does not show the mechanism. Replace by a detailed flowchart in the
   style of Paper 1, Fig. 3: inputs (b_s, beta) -> encoder 4 x 256 (SiLU) -> load head (instant N_cr) and function
   decoder (code of each longitudinal function, 256 + 256 x 256 + linear) -> 8 candidate modes in the shared POD x
   dictionary space; training loop (GBT operators K, G of each design; Rayleigh-quotient physics loss + label term
   on up to 120 GBT solutions; energy-whitened coordinates; natural gradient = one GBT eigen-step per design, then
   fit; number from early weights, modes from final weights); online loop (design -> network -> LOBPCG with K, G ->
   upper bound + residual eta -> eta <= tol? accept : next iteration -> after 40 iterations full GBT).
   Aya: "detailed and organised" (clear blocks, every step shown, tidy layout).
4. Our working names are not clear to a reader who does not know the project. "Expert" (Table 1 "Data per expert",
   Sec. 4.2 "Lay-up experts and an industrial network", Sec. 4.3 "The eight experts", Fig. 6 caption, Table 6
   caption, conclusions): replace by words that say what it is, e.g. "one small network for each lay-up and side
   condition (eight networks)"; Table 1 row "Data per network". At the end go through the whole report for other
   internal names and replace or define them at first use in plain words: "industrial network" (network for the
   industrial lay-ups), "oracle" (reference solver that gives the correct answer), "labels" (GBT solutions used as
   training targets), "dictionary" (fixed set of longitudinal wave shapes), "head"/"instant answer" (the network's
   direct load prediction), "the check" (GBT eigen-iteration started from the network's modes), "window" (comment 1).
5. Sec. 3 (25 Oct attempt), "an ensemble of five networks with split-conformal intervals": not clear. Explain in
   plain words: five networks trained from different random starts; their spread, scaled by a factor fixed on a
   separate set of designs not used for training (the "split"), gives an error band that should contain the true
   value in 90 % (and 95 %) of new designs. Also correct "the intervals were honest": the coverage on the 32 test
   designs was 84-88 %, BELOW the 90 / 95 % targets (scripts/train_net.py), so say "slightly below their target
   and far too wide (+-46-81 %)".
6. Sec. 3.6, Table 3: Aya wants old PINN vs new PINN, not Paper 1 PINN vs GBT. Use the 26 Nov run at the 22 Abaqus
   points of Paper 1 (scripts/pinn_at_paper1_points.py, results_p1/pinn_p1.jsonl; RESEARCH_LOG 26 Nov), error vs
   Abaqus, mean / max (all 22; tight pitch 4; other 18):
     Paper 1 PINN                    2.53 / 10.80   (8.08 / 10.80; 1.29 / 3.54)
     new PINN instant (hybrid, 120)  1.78 / 6.44    (1.56 / 2.27;  1.83 / 6.44)
     new PINN + check (eta <= 5 %)   0.38 / 1.19    (0.62 / 1.19;  0.33 / 0.64)
     [physics-only: instant 14.26 / 36.59, + check 0.33 / 0.67 -> sentence in the text, not a column]
     GBT (reference of the new PINN) 0.53 / 0.97    (0.89 / 0.97;  0.46 / 0.95) -> last column or one sentence
   Keep the two honest notes in the text: the check result lies 0.25-0.9 % above full GBT and GBT 0.1-1.0 % below
   Abaqus, so part of the small check error vs Abaqus is cancellation (vs full GBT: 0.52 / 2.18 %); point
   (124.25, 0.72) is slightly outside the network range beta >= 0.75. The paragraph and caption change accordingly
   (the table is then about the PINNs; GBT vs Abaqus 0.54 % stays as one sentence).
7. Fig. 4a: the thin line joins the open circle (instant answer, physics only, 0 labels) and the filled circle
   (instant answer, 120 labels) of the same network = the gain from the labels; the TWO squares per row are the
   12-step check started from the 0-label and from the 120-label network, but the legend shows only one "check"
   symbol. Fix: two distinct check symbols (or one, if the two values are merged) and say in the caption what the
   line means (make_figs.py lines 105-119).
8. Figures missing compared with Paper 1 (Figs. 3-9, 22-24) and with similar PINN/surrogate buckling papers (loss
   curves, parity plots, mode-shape comparisons with FE, error statistics): to add at the revision stage, from runs
   that already exist where possible:
   a. training convergence history: loss and validation error vs outer step (number and modes), physics-only and
      hybrid, showing the early-stopping point (round 8-10) - like Paper 1 Fig. 4 / Fig. 23;
   b. parity plot: instant N_cr and checked N_cr vs full GBT for the 320 test designs (+ the 22 Abaqus points) -
      like Paper 1 Fig. 24a;
   c. N_cr vs beta curves for a few b_s: full GBT, network, network + check, Paper 1 PINN and Abaqus at the Paper 1
      points - like Paper 1 Fig. 6;
   d. mode shapes: network mode vs checked mode vs GBT (and Abaqus for one cell), with MAC - standard in energy
      PINN buckling papers;
   e. error map over the design space (b_s, beta) for one network, instant and after the check;
   f. histogram of the number of check iterations needed for eta <= 5 % (the counterpart of Paper 1 Fig. 5, the
      decision logs);
   g. network architecture sketch (part of the new flowchart, comment 3) - like Paper 1 Fig. 22.
9. Sec. 3.11, "a Kato-Temple lower bound was still 14 % wide": the name alone is not clear. Add half a sentence:
   "a guaranteed lower bound from the residual and an estimate of the next eigenvalue (Kato-Temple inequality),
   which becomes wide when the lowest eigenvalues are close", or cite it; otherwise drop the name.
10. Sec. 3.12 (cost of a 5 % target), "The check meets the target on every design without any labels": a reader
    who just read about hybrid training (labels) gets confused. Say plainly that the check is a solver of the
    reduced eigenproblem and needs only the matrices of the design, not any full GBT answer; labels only shape the
    starting guess. Name the row: "with a random start (row 'Check, random start': 0 GBT solves, 0 training)".
    Also say that labels (hybrid) are used only by the GP and by the network rows, and that the network start
    saves only about 0.5 s per design. Rename "Check, network, 0 labels" to "Check, network trained on physics
    only" so it is not mixed with the random start.
11. Sec. 4 (scope and limitations):
    a. Constant width: explain in one sentence WHY N_cr is lower with it (the side condition stops the Poisson
       widening of the skin, so a transverse compression ~ (A12/A11) x the axial load appears before buckling;
       small for cross-ply, large for +-45), and say where "this will be stated clearly" (in Paper 2, Sec. ...).
    b. "63-76 %" comes from the level-2 network (6.4 s at 5 steps, 76 % at 12 steps), while Table 5 gives
       7.3-7.9 s of 10.7 s = 68-74 % for the experts. Give one consistent range and say which set it is for.
    c. "industrial set" and "no unseen lay-up": plain words (see comment 4): "the network for many industrial
       lay-ups"; "we did not test a lay-up that none of the networks was trained on".

## New comments (9 Dec 2026)
12. "3800 checks" (abstract, results): say what they are - 760 check runs (8 networks x 40 test designs x 2 networks,
    plus 3 x 40 for the cross-ply label study) compared at 5 iteration counts (0, 1, 3, 5, 12) = 3800 comparisons with
    the full GBT solutions of the 320 test designs. Step 0 is the network's own modes, not the instant answer.
13. Do not use the word "window" anywhere (not professional). Remove "I call this band the window below" and
    call it "the physics check of Paper 1" (the -15 %/+3 % band around the previously computed panel). Replace
    every later "window" (introduction, goals, terms table, lessons table, conclusions, scope table) accordingly,
    e.g. "replaces the physics check of Paper 1".
14. (Aya, 9 Dec) Include every equation used by the engine and the check.
**STATUS 9 Dec: comments 12, 13, 14 APPLIED.** Equations added: GBT energies (3)-(5), POD (6), dictionary (7), mode in
the shared space (8), Kronecker stiffness (9), whitening (10), input scaling (11), encoder (12), load head (13),
decoder (14), Rayleigh-Ritz of the candidates (15), eigen-step residuals (16), training loss (17), LOBPCG (18)-(19),
eta (20), error (21), MAC (22), split conformal (23), Kato-Temple (in 5.3), physics check of Paper 1 (1).
CORRECTION found while writing the equations: the final networks are NOT trained with the Ky Fan sum
(-sum mu_i/mu_bar_i, used only in the early Adam runs) but with the subspace fit to the eigen-step targets plus
the log-load term (train_ritz_ng_full, w = 1 / 0.25); text, terms table and flowchart corrected.
15. (9 Dec) Eq. (6): explain "snapshots" and M-bar in the text: snapshots = cross-section nodal shapes of the three
    lowest full-GBT modes of each of the 64 panels (one column per longitudinal coefficient of a mode, each scaled to
    unit norm); M-bar = average over the 64 panels of the cross-section stiffness of a sine shape at the half-waves
    25, 60 and 150 mm (local, distortional, global; each normalised by its trace), so the POD keeps the shapes that
    matter for the strain energy, not just the largest displacements.
**STATUS 9 Dec evening: comment 15 APPLIED; every symbol of every equation now defined after the equation; POD attribution fixed (Eq. 6 = standard weighted POD [Liang et al.]; Shin & Kim only as related idea); symbol clashes removed (Ritz loads N^RR vs head loads N, k_max, n_x, n_d, n_c, GP y_*/sigma_*, label switch chi).**

## Comments of 9 Dec 2026 (pending, not applied yet)
16. Eq. (7), end splines: the report says "16 cubic B-splines" — WRONG. 16 (e16s15) was replaced on 5 Nov (round 5)
    by e24s15: up to 24 splines per end over 2.5 b_s, spacing never below 1.5 x solver span; fewer on short panels.
    Fix the text and write the whole dictionary as equations (end factor (z/a)^r0 (1-z/a)^ra, end splines with
    knots, spacing, number that fit, dropped first splines), with the reasons for 11 waves / 25-1006 mm / 24 splines.
17-33. Full re-check of the report against RESEARCH_LOG, code and result files (9 Dec, late). Pending, not applied.
    Wrong facts:
    17. Sec 3.2: "critical load of the shared space is an upper bound of full GBT" - wrong. It bounds the reduced model
        only; the shared basis is not exactly a subspace of full GBT (7 of 1064 labels slightly below, min -0.005 %;
        cross-ply: 70 of 152 labels up to 0.04 % below). Mean +0.061 %, max +0.49 % stays.
    18. Table 2 "symmetry line (half pitch)" - wrong: both cells are two pitches wide (W = 2 b_s in the solver); only
        the side-edge condition differs (symmetry U1 = UR2 = UR3 = 0, or periodic tie).
    19. Sec 1: Paper 1 flagged panels did not go straight to Abaqus: flagged -> deep ensemble (E = 10, CoV) -> Abaqus
        only if CoV > 5 % (84 % fast, 10.4 % re-solved PINN, 5.6 % Abaqus).
    20. Terms table / abstract: a "label" is not the full GBT solution but the converged solution in the shared space
        (LOBPCG, 8 vectors, 400 iterations; within 0.04 % of full GBT). The GP uses the full GBT loads.
    21. "within a millisecond ... and eight candidate shapes" / flowchart "<1 ms": the load head takes ~0.05 ms, the
        eight shapes 1.5-2.7 ms (2.7 ms on 9 Nov, 1.55 ms measured today).
    22. Limitations: "it is a guarantee, not a speed-up" - overclaims (reason "certified" was dropped on 26 Nov). Use
        "a check, not a speed-up".
    23. Limitations: not only the periodic condition, also the symmetry condition fixes the width. The +2.8-4.0 % /
        +21-160 % values were computed by removing S_ss from G (approximation of a free panel; periodic, b_s 150 and
        285.5, beta 1.5), not with a truly free panel: say so.
    24. Cost table: weights of every network (also physics only) were chosen on 32 validation designs with full GBT
        values = 256 full GBT solves over the eight networks, not counted ("0 GBT solves"). Add or state.
    25. Eq. (6): only the conventional block (120 modes) is energy-weighted; shear (60) and Mindlin (30 + 30) blocks
        are plain POD, plus 1 axial mode. Metric = SUM of the stiffness at the three half-waves (each / trace).
        Snapshot panels were from the first design space (b_s 150-285.5 mm, random lay-ups).
    26. "K and G have the same size for every design": the layout is fixed, but short panels have fewer end splines
        (only those that fit in half the panel); unused entries are left out per design.
    27. Whitening: one block per wavelength (sin + cos) and ONE block for all splines of each end (not per spline).
    28. Function code v_f also contains the end-condition class (one-hot); add.
    29. "Even on these [random lay-ups] the 12-step check reached 0.21 %": 0.21 % is the mean over the 100 mixed test
        designs (general + industrial) of the 6 Nov pilot.
    30. 25 Oct supervised network: trained on the three loads AND the 3-mode subspace, with the old network (no
        whitening, linear output). Lesson "data alone with 160 designs is not enough" is misleading: the data-only
        network with whitening + decoder later reached 1.21 % (Table 4).
    31. Head: N1 <= N2 <= N3 is not enforced; the head gives three numbers trained on the three lowest loads.
    32. GP: normalize_y (y centred and scaled) missing from Eq. (32).
    33. Notation: the report uses z along the panel and P_zz, P_ss, P_zs; the GBT paper uses x along the member and
        S_xx, S_ss, S_xs (z = wall normal). Align with the GBT paper.
    Checked and correct: all numbers of Tables 3-6 and the abstract, Sec. 4 history numbers, Figs. 5-12 statements,
    training settings (30 outer x 10 epochs, batch 16, lr 1e-3 -> 1e-5 cosine, EMA 0.995, weights 1 / 0.25,
    validation every 2nd step, selection rules), architecture (4 x 256 SiLU, linear head, decoder, 0.5 M parameters),
    eigen-step span, losses, eta, LOBPCG, 40-iteration fallback, GP kernel, Kato-Temple, constant-width table values,
    Paper 1 numbers, GBT-vs-Abaqus numbers, literature descriptions.

**STATUS 9 Dec, 23:00: comments 16-33 APPLIED (report 24 pages).**

## Comments of 10 Dec 2026 (external review pasted by Aya; checked, pending)
Most points of the review (missing beta, eta, lambda, T, "N^KK", "your Rayleigh quotient", "overline N", cropped
figure labels) are text-extraction artefacts: all symbols are in report.tex and in the PDF (pdftotext finds them),
and Figs. 9, 10 and Table 6 render complete. "as do a GP and gradient boosting" is correct (plural subject).
Valid small points:
34. Eq. (14): write the head outputs as N_l, l = 1, 2, 3, so the symbol matches Eqs. (18), (35).
35. Table 3, row 7-9 Nov: "la-bels" is hyphenated over two lines; widen the column or shorten the text.
36. Table 6 says "GP, .. labels per lay-up"; the text now says "per network" (lay-up and side). Use "per network".
37. For the paper (not the report): a structured Scopus / Web of Science search for GBT + machine learning.

## Second external review (10 Dec 2026), checked against log and result files, APPLIED with 34-36
* Table 4 (+4.47 %) vs text (+3.13 %): different networks (3 Nov best physics network; 4 Nov step-A run). Text now says so.
* Label cost: 13 s (3 Nov labels, 3 modes), 108 s (final labels, 400 iterations, mean of 1216), 10.7 s (full GBT,
  accounting). Table 6 now shows offline times with the actual label times (nearest of 10: 2.4 h, nearest of 120:
  28.8 h, network 120 labels: 45.0 h) and the 10.7 s accounting in brackets; break-even of the 120-label network
  4700-8600 designs vs full GBT (2100-3600 with 10.7 s labels), 21,000-45,000 vs random start (9000-19,000).
  The GP rows stay (the GP needs only loads, which full GBT gives in 10.7 s).
* "check, not a speed-up" -> "only modestly faster; main value is the bound and the error estimate".
* "1064 labelled designs": defined (one-network study, wider space, general + industrial lay-ups) and the range
  for the 1216 final labels added.
* Abstract: "120 labels per network"; "observation, not a proof" for eta; same in conclusion 4.
* Head: output l trained on the l-th lowest load, no built-in ordering.
* Wording: "error indicator eta", "there using shell results", "contributes less than I had expected",
  "modes of the nearest labelled design, copied", "design-specific GBT matrices K and G".
* Reviewer point on the SmoothL1 placement: it is inline text, renders correctly; no change.
* 37 (Scopus / WoS search) stays for the paper.

38. (10 Dec, pending) Eq. (7) text: "nothing (0)" is not academic. Replace by: rho = 0 imposes no kinematic condition
    at that end (natural boundary condition, satisfied through the energy); rho = 1 vanishing amplitude (q = 0);
    rho = 2 vanishing amplitude and slope (q = q' = 0, clamped). Example for SS ends from operators.py: restrained
    conventional modes zero/zero, axial mode zero at one end only (removes rigid-body motion), shear and Mindlin
    modes free/free.
    APPLIED 10 Dec together with a full academic-style pass.

## Logic / misleading-sentence check (10 Dec 2026, pending)
39. Sec 3.2 "The critical load of (9) is an upper bound of the lowest load of this reduced model" - circular (it IS
    that load). Write: any vector of the space gives an upper bound of the reduced critical load; the reduced
    critical load itself is 0.061 % above full GBT on average, max 0.49 %, 7 of 1064 slightly below.
40. Eq. (11) text "x^T K x ~ ||x~||^2 for every design" - too strong. Measured today (cross-ply, symmetry, b_s 150,
    beta 1.69, n_x 10419): after whitening the median eigenvalue of the whitened K is 1.0, 95 % are below 6.0, max 9.0,
    but 2933 directions have practically zero energy (< 1e-8), as already in K itself (min eigenvalue ~ 0): the
    dictionary functions are nearly linearly dependent on this panel (likely the long waves on a 253 mm panel and the
    overlap of waves and end splines). Write the exact identity x^T M x = ||x~||^2, say K ~ M for most directions,
    and give the measured effect (eigen-iteration 150 -> 7-13 steps). Also "a block-Jacobi preconditioner" is in
    apposition to "coordinates": rephrase.
41. "an error estimate is called conservative when eta >= e": eta is a fraction, e in % -> "100 eta % >= e".
42. Sec 3.4 "(for the Rayleigh-Ritz load e is a signed excess, which is never negative)" -> "practically never".
43. Sec 3.3 "no fixed output basis can represent them" -> "a fixed output basis built from the training modes".
44. Sec 4 "it must come from the modes and the check" -> "it would have to come from ...; this is examined next".
45. Sec 4 "the network learns smooth shapes ... not the fine detail ... that the iteration needs" is an untested
    explanation -> "a likely reason is ...".
46. Sec 5.2 "practically the same with and without labels, because the check uses the mode shapes, which come from
    the physics" - wrong reason: the check from random vectors reaches the same; after 12 steps it has largely
    converged whatever the start.
47. Sec 5.4 "it needs only K and G of the design, not any GBT solution" - K and G need the GBT pre-buckling
    analysis; write "no GBT buckling (eigenvalue) solution".
48. Sec 6.1 instant answer "matters ... in a design study" - a GP gives the same speed and, with >= 80 labels, the
    same accuracy; say so in the same sentence; the network's additional output is the modes.
49. Conclusion 1 "makes Abaqus unnecessary" -> "within the validated range (82 cases)".
50. Conclusion 3 / Sec 4 "one network per lay-up ... resolves this" -> "for the four lay-ups considered".
51. Sec 4 "+4.47 % ... so the bias is a property of physics-only training" - two networks; add the mechanism and the
    319 of 320 designs of Fig. 5a as the evidence.
    39-51 APPLIED 10 Dec (41 not needed: e is defined with x100 %, i.e. as a fraction like eta, so eta >= e is consistent).

52. (10 Dec, pending) Sec 3.4 "Training runs for 30 outer steps" has no justification. Fact (RESEARCH_LOG 26 Oct,
    4 Nov; runs/experts/*.log): 30 was a time budget (about 1.5-3 h per network) fixed on 26 Oct and kept for
    comparable runs; no convergence study of the number of outer steps was done. With labels the instant load is
    best at evaluation 16-30 (step A: 8-10, then overfits); the modes are chosen at evaluation 28-30 in almost all
    final networks and the physics-only instant load also at 28-30, i.e. both still improving at 30 (step A:
    physics-only validation head 5.2 -> 4.8 % from outer 20 to 30). State this; optionally run 60 outer steps for
    one or two networks.

53. (10 Dec, pending, found while preparing the convergence study) The validation reference is NOT full GBT:
    train_epinn.py sets va.lam_full = N_ritz[0] of the label (400 LOBPCG iterations, 108 s each). So every network,
    also the physics-only one, uses 32 LABELS for weight selection (256 over the eight networks, 7.6 h in total,
    0.95 h per network), not "32 full GBT solutions (about 6 min per network)". Recomputed (cost_study summary +
    expert_tables label times): physics-only network offline 26.1 h (was 18.5 h), break-even vs full GBT
    2800-5800 designs (was 1900-4400), vs random start 13,300-35,900 (was 9000-25,000); 120-label network offline
    52.6 h (was 45.0 h), break-even 5500-10,000 vs full GBT (was 4700-8600), 24,500-52,000 vs random
    (was 21,000-45,000). Fix Sec 3.4, Table 2 "Reference", Sec 5.4 text and Table 6 (and "+256").

## Third external review (10 Dec 2026, 14:40) - checked
Correct: (1) constant width = biaxial load case for 3 of 4 lay-ups; fix = uniform transverse strain unknown with
mean N_y = 0 in the pre-buckling analysis (frozen solver, GBT paper affected -> co-authors); (2) eta with K^-1 is a
rigorous bound to the NEAREST eigenvalue; add inertia (Sturm) check of G - sigma K for a certified two-sided bound;
(3) K numerically singular (cond 1e19, ~2900 near-zero directions) -> remove near-dependent dictionary directions
per design (needed for K^-1 anyway); (4) report 320 designs, 0 failures (95 % upper bound ~1 %), not 3800;
(5) POD range 150-285.5 vs 124.25 to state; 0-label networks use 256 validation labels; no warning for the 8.1 %
edge error; Eq. (11) still "dz" (-> dx). Novelty: reduced-basis literature (Fumagalli et al. M2AN 50 (2016)
1857-1885, doi 10.1051/m2an/2016009; Horger et al. M2AN 51 (2017) 443-465; PMOR for VAT buckling, Sanmugadas et al.
AIAA 2025; Bova et al. Compos Struct 243 (2020) 112219) missing -> position the paper against it.
Wrong: parameter count (stored network 522k trainable parameters; output layer 256 x 736), "label cost due to
conditioning" (mainly the fixed 400 iterations).

## 54 (10 Dec 2026, from the certificate work): add to Section 3.5 when Aya says "do the edits"
Proof of eta_K, inertia check, Temple's inequality and the per-class removal of near-dependent functions (text in
docs/eta_bound_draft.tex), with the measured table: three designs, all certified; at tol 0.01 the reported N is
+0.06 to +0.18 % above full GBT and the proven lower bound is 2.2-2.5 % below N; certificate 11-38 s versus 1-5 s
for the check. State clearly that the bound is for the reduced model only, and that it is much wider than the
actual error.

## 55 (10 Dec 2026, Web of Science search): literature paragraph of the report
Add Lu et al., Structures 76 (2025) 109016 (PINN + Rayleigh-Ritz for local buckling of CFS columns, GBTUL as the
reference, transfer learning) and Ullah & Qabur, MBDSM 54(1) (2026), and state how ours differs: GBT energy in the
loss, one network for a whole design space (shared GBT space), and the GBT eigen-iteration check with a residual
bound. Search details in docs/LITERATURE_RB.md. The "not exhaustive" sentence was removed (Aya); Scopus still to do.

## Applied 10 Dec 2026, 23:00-23:15 (Aya: "once all done combine all things in the report"; no mention of the search)
53 (validation labels; Table 2 Reference, Sec 3.4, Sec 5.4 text and Table 7 recomputed from results/cost_study and
results/expert_tables: 26.1 h (19.3 h), 52.6 h (19.8 h); break-even 2800-5800 / 13,000-36,000 and 5500-10,000 /
24,500-52,000; bracket 2200-3700 / 9400-19,000), 54 (new Sec 3.6 proof, Table 6 certificate), 55 + RB literature
(Relation to other work rewritten without any mention of a literature search; Lu 2025, Ullah & Qabur 2026,
Fumagalli 2016, Horger 2017, Bova 2020, Sanmugadas 2025 added, all verified), third review: dz -> dx, 3800 -> 320
designs with the rule of three (Hanley & Lippman-Hand 1983), POD snapshot range vs design range, warning for the
8.1 % edge error. Width condition unchanged (Aya). 52 applied 11 Dec 03:25 with the convergence study.

## Fourth review (14 Dec 2026) - checked and applied
All listed typos (eq. 2, N_crj, eq. 9, eq. 21 0.99, eq. 23 theta bar, eq. 24 tau, +-2 sigma_2, "The limit of eta",
"swe sweep") are NOT in the source or PDF: artifacts of the reviewer's text extraction. Applied (Aya: "do the edits"):
middle step in eq. (28); note that rho is only a practical choice and Temple is used only when the count confirms
it; mu, r, N of the projected vector; non-independence and the 95 % / 1 % statement in the abstract.

## Review by Dr. Navid Kharghani (Paper2-NK-review.docx, comments dated 15 and 21 Dec 2026) - 26 comments
Checked by Claude on 22 Dec 2026. Full comment texts are in the docx (uploaded by Aya). Verdict per comment:
ERRORS IN OUR REPORT (confirmed):
- #48 Table 7 vs "eta = 1.6-1.8 eta_K": CORRECT. results/certify/final_*.json: eta_K/eta = 1.15-1.47 (tol 0.05) and
  2.6-3.6 (tol 0.01), i.e. eta_K > eta. The 1.6-1.8 came from scripts/certify_bounds.py (unpreconditioned LOBPCG,
  uncleaned space) and was wrongly attributed to these runs. Fix: correct the sentence; run a few LOBPCG steps in the
  cleaned space before the bound; more designs (one coupled lay-up, one near a mode transition).
- #47 statistics: CORRECT that the 8 networks share the same 40 geometries (Fig. 9 caption). Rule of three with 40
  geometries: ~7.5 %, not ~1 %. Present eta as an indicator, not a guarantee (this is the wording Aya removed on 14 Dec).
- #60 S_ss sentence: our Limitations say removing S_ss "approximates a cell that is free to widen"; GBT paper Sec. 3.5:
  omitting S_ss is NOT conservative (+15 % for Sym1). Sentence must be corrected. End-load sensitivity (-8.7..-15.8 %)
  to be stated.
- #38 abstract "predicts ... the buckling mode": correct objection (MAC 0.39-0.40, 39-44 % correct half-waves).
- #23 "natural gradient": correct, rename.
PARTLY RIGHT / TO QUALIFY:
- #13 symmetry sides for coupled lay-ups: physics argument correct; but RESEARCH_LOG (quasi-iso, 192 points):
  symmetry vs periodic differ 0.20 % mean, 1.02 % max. Must be quantified for 0-rich and +-45 and with Abaqus.
- #61 10.7 s vs 4.6 s: GBT paper 4.6 s is for bs=150, beta=1.5 cells; 10.7 s is the mean over the design space
  (up to beta=3.5, bs=285.5). Must be measured on the same cell and stated.
OTHER: #11 (beta=0.72 explain), #15 (non-conforming space), #16 (apply Gram clean-up globally), #17, #19 (seeds),
#20, #21, #24, #25, #28, #30 (signed errors), #33 (bias built into loss; head decoupled; not label-free), #34 (Table 4
does not support hybrid), #36 (lamination parameters), #37 (branch loads), #42 (Paper 1 comparison), #51 (label cost),
#56 (RB/POD-Galerkin baseline), #63. See Claude's reply of 22 Dec for the proposed action per comment.
