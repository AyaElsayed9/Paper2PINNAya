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
