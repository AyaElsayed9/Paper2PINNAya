# Design loop for Paper 2: network screens, GBT check certifies (plan, 4 Dec 2026)

Aim: show the role the network really has (instant answer for thousands of candidates) and keep the guarantee
(the check runs only on the finalists).

## Example problem
Given the frame pitch a (panel length) and a required line load N_req, choose the stringer pitch b_s and the
skin lay-up so that the panel is as light as possible and does not buckle locally:
    minimise   mass per unit width m(b_s) = rho (t_skin + A_stringer / b_s)
    subject to N_cr(b_s, beta = a / b_s, lay-up) >= N_req,
    b_s in [124.25, 285.5] mm, beta in [0.75, 3.5], lay-up in {4 lay-ups} (later the industrial set, 24 x 12).
All lay-ups have the same number of plies, so the mass depends on b_s only; the lay-up decides how far b_s can grow.

## Procedure
1. Screen: instant answers on a dense grid (4 lay-ups x 2000 b_s, or the industrial network) - well under 1 s.
2. Shortlist: lightest candidates with N_inst >= N_req (1 + 5 %) (5 % = largest instant error seen on test designs),
   plus the ones just below that margin; k = 10.
3. Certify: GBT check on the k candidates with tolerance 1 %. The checked value is an UPPER bound, so feasibility
   uses N_check (1 - eta) >= N_req (eta was always >= the true error in 3800 cases; observed, not proven - say so).
4. Reference: brute force with full GBT on a coarser grid (4 lay-ups x 25 b_s = 100 designs, about 18 min at 10.7 s)
   and, around the optimum found, a fine full-GBT refinement, to know the true optimum.
5. Compare four strategies for several N_req (e.g. 10, 20, 30, 40 N/mm) and two or three frame pitches:
   (a) full GBT brute force, (b) GBT check on every grid point (no network), (c) GP (40 / 120 labels) screen + check,
   (d) network screen + check. Report: optimum found (same as reference?), mass difference, number of GBT
   solutions / checks, wall-clock time.

## In the paper
* Figure: N_cr against b_s for the four lay-ups at one frame pitch, with the N_req line, the screened curve, the
  shortlisted points and the certified optimum (the GUI already draws the N_cr - beta curve).
* Figure or table: cost of each strategy (bars) and whether it found the true optimum, for all N_req.
* Text: the instant answer alone is not safe for a design constraint (no bound); the check makes the final
  answer safe; the network makes the search cheap. This is the honest division of roles.

## Cost estimate of the study
Brute force reference: about 100-300 full GBT solutions (20-60 min on Aya's laptop); checks: 10 per case;
screening: negligible. Can be run with the existing networks, no retraining.
