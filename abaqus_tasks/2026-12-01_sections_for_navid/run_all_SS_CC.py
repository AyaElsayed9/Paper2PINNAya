# -*- coding: utf-8 -*-
"""
Run the 16 SS and CC Abaqus files of the 8 sections, one after the other, and
write all results in ONE file next to the GBT values:  results_SS_CC.csv

Put this file in the folder that contains the 8 section folders (C_section,
T_section, ..., Double_hat) and run, in that folder:

    python run_all_SS_CC.py            (any Python 2.7 / 3.x on the PC)
or  abaqus python run_all_SS_CC.py     (Abaqus' own Python)

Every job runs in its own section folder (its .odb etc. stay there).
A case that already has its <job>_eigenvalues.csv is not run again
(delete that csv to run it again).  Run with  --force  to run everything again.
"""
from __future__ import print_function
import os
import sys
import csv
import subprocess
import time

HERE = os.path.dirname(os.path.abspath(__file__))
FORCE = "--force" in sys.argv

# (folder, file prefix, job prefix, GBT SS [N], GBT CC [N])   -- Sym1, L = 500 mm
# GBT values: GBT code, computed on 1 Dec 2026 (C ... L: frozen solver, before any Abaqus run;
# hats: solver_variants/aya_gbt_v32_mfix.py, which removes spurious zero-energy Mindlin modes;
# C ... L give the same values with both).
CASES = [
    ("C_section",   "C_section",   "C",    2674.849,  6880.819),
    ("T_section",   "T_section",   "T",     385.748,   765.373),
    ("I_section",   "I_section",   "I",    1004.104,  4025.860),
    ("Z_section",   "Z_section",   "Z",    1752.375,  6857.781),
    ("RHS_section", "RHS_section", "RHS",  8552.453, 13124.671),
    ("L_section",   "L_section",   "L",     615.437,   860.940),
    ("Single_hat",  "Single_hat",  "HAT",  6365.479,  7541.813),   # GBT: aya_gbt_v32_mfix.py
    ("Double_hat",  "Double_hat",  "DHAT", 12805.481, 15324.581),  # GBT: aya_gbt_v32_mfix.py
]
BCS = ["SS", "CC"]
JOB = "%s_Sym1_%s_L500"          # job name made by every script (default case)


def read_eig(path):
    eig = []
    with open(path) as f:
        for row in csv.DictReader(f):
            eig.append(float(row["eigenvalue_Pcr_N"]))
    return eig


rows = []
t0 = time.time()
for folder, fpre, jpre, g_ss, g_cc in CASES:
    for bc in BCS:
        d = os.path.join(HERE, folder)
        script = "%s_%s_Abaqus.py" % (fpre, bc)
        job = JOB % (jpre, bc)
        res = os.path.join(d, job + "_eigenvalues.csv")
        gbt = g_ss if bc == "SS" else g_cc
        status = "done before"
        if FORCE or not os.path.exists(res):
            if not os.path.exists(os.path.join(d, script)):
                print("!! missing %s" % os.path.join(folder, script))
                rows.append([folder, bc, "", "%.3f" % gbt, "", "", "script missing"])
                continue
            print(">>> %-12s %s  running %s ..." % (folder, bc, script))
            sys.stdout.flush()
            t1 = time.time()
            rc = subprocess.call("abaqus cae noGUI=%s" % script, cwd=d, shell=True)
            status = "ran %.0f s" % (time.time() - t1) + ("" if rc == 0 else ", exit code %d" % rc)
        if os.path.exists(res):
            eig = read_eig(res)
            p = eig[0] if eig else None
        else:
            p = None
        if p:
            diff = 100.0 * (gbt / p - 1.0)
            rows.append([folder, bc, "%.3f" % p, "%.3f" % gbt, "%+.2f" % diff,
                         " ".join("%.2f" % e for e in eig[:4]), status])
            print("    Abaqus %.3f N   GBT %.3f N   GBT vs Abaqus %+.2f %%" % (p, gbt, diff))
        else:
            rows.append([folder, bc, "", "%.3f" % gbt, "", "", status + ", NO RESULT (see the .msg file)"])
            print("    no result for %s (see %s.msg)" % (job, os.path.join(folder, job)))

out = os.path.join(HERE, "results_SS_CC.csv")
with open(out, "w") as f:
    w = csv.writer(f, lineterminator="\n")
    w.writerow(["section", "BC", "Abaqus_Pcr_N", "GBT_Pcr_N", "GBT_vs_Abaqus_%",
                "Abaqus_first_4_eigenvalues_N", "status"])
    w.writerows(rows)

print("")
print("=" * 74)
print(" %-12s %-3s %14s %14s %10s" % ("section", "BC", "Abaqus [N]", "GBT [N]", "diff [%]"))
print("-" * 74)
for r in rows:
    print(" %-12s %-3s %14s %14s %10s" % (r[0], r[1], r[2] or "-", r[3], r[4] or "-"))
print("=" * 74)
print(" written: %s   (total %.0f min)" % (out, (time.time() - t0) / 60.0))
