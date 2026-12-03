# Aya's comments on the Paper 2 progress report (reading 1 Dec 2026) - to be edited all together at the end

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
