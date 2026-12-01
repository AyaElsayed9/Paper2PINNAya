Eight cross-sections. Each folder: one Word file (shape + parameters, in the format of the omega file)
and three Abaqus Python files, one per end condition:
  SS = both ends simply supported, CC = both ends clamped (rigid end plates), CS = clamped at Z = 0, simply supported at Z = L.
Run:  abaqus cae noGUI=<section>_<SS|CC|CS>_Abaqus.py    (Abaqus 2017 or newer; one job per run)
The first eigenvalue = P_cr in N (total axial load 1 N); written to <job>_eigenvalues.csv in the run folder.
C, T, I, Z, RHS: validated scripts (model code unchanged). L, single hat, double hat: new scripts, check once against GBT.
