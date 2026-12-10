# Reduced-basis / model-order-reduction literature for Paper 2 (web search 10 Dec 2026; Scopus/WoS still to do)

Verified (publisher or repository page seen):
* Fumagalli, Manzoni, Parolini, Verani, Reduced basis approximation and a posteriori error estimates for
  parametrized elliptic eigenvalue problems, ESAIM: M2AN 50 (2016) 1857-1885, doi 10.1051/m2an/2016009.
  RB for the first eigenpair; DWR error estimators certify RB vs high fidelity and drive a greedy basis.
* Horger, Wohlmuth, Dickopf, Simultaneous reduced basis approximation of parameterized elliptic eigenvalue
  problems, ESAIM: M2AN 51 (2017) 443-465, doi 10.1051/m2an/2016025. Several smallest eigenvalues at once,
  a posteriori estimators; notes that eigenvalue problems were "only marginally investigated" with RB and that
  an earlier elastic-buckling RB study used a non-rigorous bound.
* Prud'homme, Rovas, Veroy, Machiels, Maday, Patera, Turinici, Reliable real-time solution of parametrized PDEs:
  reduced-basis output bound methods (J. Fluids Eng. 2002; NASA report 20020034504). Origin of RB output bounds.
* Veroy, Reduced-basis methods applied to problems in elasticity, PhD thesis MIT 2003 (incl. buckling outputs,
  "bound conditioners" = preconditioners with a spectral bound requirement - relevant to our M vs K).
* Sanmugadas, Agarwal, Borwankar, Kapania, Parametric model order reduction for structural optimization of fiber
  composite structures, AIAA Journal (2025), doi 10.2514/1.J063914. PMOR (PCA basis, affine decomposition) for
  buckling optimisation of VAT panels.
* Bova, Lappano, Catera, Mundo, Development of a parametric model order reduction method for laminated composite
  structures, Composite Structures 243 (2020) 112219, doi 10.1016/j.compstruct.2020.112219 (POD/Modal-SVD global
  basis, Galerkin projection, ply angle and thickness as parameters).
* Pichi, Rozza: reduced order models for buckling/bifurcation of von Karman plates (arXiv 1804.02014) and
  hyperelastic beams (arXiv 2305.19764).
* Inertia / Sturm-sequence check: standard in structural FE eigen-solvers (Bathe; Templates for the solution of
  algebraic eigenvalue problems, netlib etemplates node92; Avery, Farhat, Hetmaniuk, IJNME 2009,
  doi 10.1002/nme.2572).
* GBT-type reduced models: Cirrottola, Morandini, Quaranta (GBT-based reduced-order model of morphing wings,
  cross-section SVD modes); Petrolo et al. TWS 2025 doi 10.1016/j.tws.2025.114108 (ML for higher-order beam
  variables, already cited).

Positioning (draft): RB/PMOR for eigenvalue and buckling problems and the inertia check are established; what is
new here is the combination (i) GBT as the high-fidelity model, (ii) one reduced space shared across GEOMETRY
changes (mesh-consistent nodal POD + fixed longitudinal dictionary, no affine parameter dependence required),
(iii) a certified two-sided bound in that space (Rayleigh-Ritz + residual bound + inertia), (iv) learned starting
vectors and an instant estimate, with an honest comparison against GP / nearest-neighbour / random starts.

## Web of Science Core Collection search (10 Dec 2026, TU Darmstadt access via VPN)
Q1 TS=("generalized/generalised beam theory") AND TS=(neural network* OR machine learning OR deep learning OR
physics-informed OR PINN* OR surrogate* OR data-driven OR reduced order OR reduced basis): 13 hits, none uses machine
learning (matches come from "reduced order"/"semi-discretized" in classical GBT papers). Closest: Pires & Goncalves,
Reduced order models for the buckling and vibration analyses of pultruded FRP angle section columns, Eng. Struct. 311
(2024).
Q2 TS=(thin-walled OR stiffened panel* OR stringer* OR cold-formed) AND TS=(buckling) AND TS=(physics-informed OR PINN*
OR physics-guided OR physics-constrained): 91 hits (many only via "pinned"). Relevant:
  * Lu, Ren, Wu, Yang, Li, Deep Rayleigh-Ritz method for elastic local buckling analysis of cold-formed steel columns,
    Structures 76 (2025) 109016, doi 10.1016/j.istruc.2025.109016. PINN builds the Rayleigh-Ritz trial function for
    local buckling of CFS columns; plate-interaction terms in the loss; errors within 2.5 % vs GBTUL (GBT used only as
    the REFERENCE); transfer learning for speed. CLOSEST WORK - must be cited and contrasted.
  * Ullah & Qabur, A Rayleigh-Ritz gradient-enhanced PINN framework for elastic eigenvalue buckling of thin plates,
    Mech. Based Des. Struct. Mach. 54(1) (2026).
  * PIANN for axial buckling of thin-walled cylinders, AIAA J (2020).
  * Elsayed, Kharghani, ..., Mittelstedt, hybrid PINN for local buckling of stiffened composite panels, Compos.
    Struct. 399 (2026) = Paper 1.
Q3 TS=(physics-informed OR neural network* OR deep learning OR machine learning) AND TS=(buckling) AND TS=(eigenvalue*
OR eigenproblem* OR Rayleigh-Ritz OR Ritz method OR energy method): 60 hits; plate deep-energy / PINN methods for
plates (2021-2026), Sajid et al. physics-constrained surrogates for laminated plates, J. Compos. Sci. 10(11) (2026);
no GBT physics, no shared space over designs, no solver check of the network answer.
Q4 TS=(reduced basis OR reduced-order model* OR model order reduction) AND TS=(buckling OR linear stability OR
generalized eigenvalue*) AND TS=(error bound* OR a posteriori OR certif* OR error estimat*): 13 hits, none gives a
certified two-sided bound of a buckling load (Koiter / imperfection reduced models dominate).
Q5 network as starting vector / warm start of an eigensolver in structural mechanics: 4 hits, none in structures.
Conclusion: the claim "no work uses GBT as the physics in the loss, builds a shared GBT space over many designs, or
checks the network answer with a GBT eigen-iteration and residual" holds in WoS; Lu et al. (2025) must be added as
the closest PINN + Rayleigh-Ritz work on thin-walled members (GBT only as reference, one column at a time + transfer
learning). Scopus: TU Darmstadt licence exists, but the personal Elsevier sign-in blocks it; not searched yet.
