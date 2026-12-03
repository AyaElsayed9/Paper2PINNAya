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
