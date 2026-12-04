# Literature research plan for Paper 2 (9 Nov 2026, Aya: "plan these researches")

Done before the introduction is written; every source read (not only the abstract), notes + reference in this
file, and the numbers go into one comparison table. Existing notes: `docs/LITERATURE_AND_PAPER1_IDEAS.md`.

| # | Topic | Question it answers for Paper 2 | What to collect |
|---|---|---|---|
| 1 | Machine learning / PINN for buckling of stiffened composite panels and thin-walled members | Where our accuracy, inputs and speed stand | inputs (number, type), solver for labels (FE / GBT / analytic), number of labels, error (mean / max), speed, answer check yes / no |
| 2 | Checking a fast answer for eigenvalue problems (Rayleigh–Ritz upper bound, Kato–Temple / residual bounds, certified reduced-basis methods) | What our physics check is, what is new and what is known | type of bound, cost of the check, whether it needs the full model |
| 3 | Physics-informed vs plain data surrogates with few labels (incl. Gaussian processes for buckling) | Why a PINN if a GP is as good with 120 labels (our 9 Nov baseline) | label counts where physics helps, reported comparisons |
| 4 | Solver-in-the-loop surrogates: multi-fidelity, active learning, trust / fallback rules | The GBT-call study (network → ensemble trigger → physics check → full GBT), as in Paper 1 | share of solver calls, time saved, miss rate |
| 5 | Neural eigenvalue solvers (Ritz / subspace networks, energy natural gradient, PINNs for eigenproblems) | Method section: what our training builds on | loss, optimizer, problem size |
| 6 | GBT with machine learning; GBT–Ritz works (Kharghani; Silvestre–Camotim notation) | Whether anyone has combined GBT and ML; citations for the GBT part | method, cases, validation |

Linked work item (Aya, 9 Nov): topic 2 feeds the **cheaper physics check** (offline once per expert, cheap online step per design; see `docs/STATUS.md`). Look especially for geometry-parameter cases (empirical interpolation of the matrices) and for eigenvalue error bounds that are cheap online.

## Topic 6 done (4 Dec 2026): GBT with machine learning — what exists

Search: web search (Google-type engine, ScienceDirect, publisher pages, repositories), queries on GBT / generalised
beam theory with machine learning, neural network, surrogate, reduced order model, PINN; thin-walled beam ML;
stiffened-panel buckling surrogates. Scopus / Web of Science were not available, so the search is not exhaustive.

| work | what it does with GBT / beams and ML | relation to Paper 2 |
|---|---|---|
| Mojtabaei, Becque, Hajirasouliha et al., Thin-Walled Struct. 184 (2023) 110518, doi 10.1016/j.tws.2022.110518 | ANNs predict elastic critical load/moment of CFS channels and the modal decomposition (local / distortional / global); training data from FSM + equivalent nodal force method; GBT only as the background of the mode categories | ML on top of a strip solver; no physics in the loss, no check |
| Neural-network closed-form for distortional buckling of elliptical tubes, Eng. Struct. (2011), pii S014102961100109X | GBT formulation for elliptical hollow sections gives the data, an ANN gives a closed-form formula | GBT as data source only |
| Shin & Kim, Comput. Struct. 231 (2020) 106207, doi 10.1016/j.compstruc.2020.106207 | PCA of shell results gives the "core cross-sectional deformations" of a 1D thin-walled beam model | closest to our POD shared cross-section basis -> cite in the method section |
| Petrolo, Carrera et al., Thin-Walled Struct. 218 (2026) 114108, doi 10.1016/j.tws.2025.114108 | CNN / DNN map beam cross-section features to the accuracy of higher-order (CUF) generalized variables | ML to choose a beam theory, not to solve it |
| Engelstad, Burke, Kennedy, AIAA J. (2025), doi 10.2514/1.J065925 | GP surrogates trained on FE buckling data augment closed-form panel buckling inside aircraft structural optimisation | GP baseline + optimisation loop context |
| Bisagni & Lanzi, Compos. Struct. 58 (2002) 237-247 | NN surrogate in post-buckling optimisation of stiffened composite panels | classic surrogate-in-the-loop |
| Dogan, MSc thesis Politecnico di Milano (2024/25) | GPR surrogate for buckling lay-up optimisation, incl. an omega-stringer sub-panel | same panel type, data-driven only |

Conclusion (honest): no work found that (a) uses GBT as the physics in a neural network's loss, (b) builds a
shared GBT reduced space over many designs for learning, or (c) uses a GBT eigen-iteration with a residual
estimate as the check of a network. Existing GBT + ML work uses GBT (or GBT-based mode categories) as a data source
for regression. Our combination therefore appears new, with the caveat that the search was not exhaustive.
