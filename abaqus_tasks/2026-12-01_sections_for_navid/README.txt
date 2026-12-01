Eight cross-sections (C, T, I, Z, RHS, L, single hat, double hat). Each folder: one Word file (shape and
parameters, in the format of the omega file) and three Abaqus Python files, one per end condition:
  SS = both ends simply supported, CC = both ends clamped (rigid end plates),
  CS = clamped at Z = 0, simply supported at Z = L.
Run one file:   abaqus cae noGUI=<section>_<SS|CC|CS>_Abaqus.py      (Abaqus 2017 or newer)
Run all SS/CC:  abaqus python run_all_SS_CC.py   (in this folder; writes results_SS_CC.csv with the GBT values)
The first eigenvalue = P_cr in N (total axial load 1 N); written to <job>_eigenvalues.csv in the run folder.

Default case (Word = Python): Sym1 [45/-45/-45/45] x 0.25 mm, L = 500 mm.
Checked against GBT (Sym1, L = 500 mm, SS and CC): all sections within 1.6 %.
