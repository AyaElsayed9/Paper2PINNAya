Eight cross-sections; for each, three end conditions SS, CC and CS: a Word file (shape + parameters + prompt)
and an Abaqus Python file.
Run:  abaqus cae noGUI=<section>_<SS|CC|CS>_Abaqus.py    (Abaqus 2017 or newer; one job per run)
SS = both ends simply supported; CC = both ends clamped (rigid end plates); CS = clamped at Z = 0, simply supported at Z = L.
The first eigenvalue = P_cr in N (total axial load 1 N); written to <job>_eigenvalues.csv.

C, T, I, Z, RHS : validated parametric-study scripts; the model code is unchanged, only one case is run.
L, Single hat, Double hat : NEW scripts (same rules as the C-section script), not yet compared with GBT.
Default values (Word = Python): Sym1 lay-up [45/-45/-45/45] x 0.25 mm, CFRP E1 171400, E2 9080, nu12 0.32,
G12 = G13 5290, G23 2645 MPa; isotropic E 200000 MPa, nu 0.3; L = 500 mm.
