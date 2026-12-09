# Decision log

Each entry: date · decision · who decided · rationale. Entries marked **PROVISIONAL** have not yet been approved by the researcher.

| # | Date | Decision | By | Rationale |
|---|---|---|---|---|
| D1 | 2026-12-09 | Start with **public data only**. | Researcher | No in-house data yet. |
| D2 | 2026-12-09 | Use **two datasets: one amyloid-dominant, one tau-dominant**, to compare BAM signalling between the two pathologies. Claude picks the datasets by quality and ease of mining. | Researcher | Contrast between pathologies; keep the scope tractable. |
| D3 | 2026-12-09 | Focus on **parenchymal perivascular + leptomeningeal macrophages**. Dural and choroid plexus macrophages are context only. | Researcher | Closest to CAA, ARIA and perivascular clearance; captured in brain sections, so they suit spatial methods. |
| D4 | 2026-12-09 | **SPP1 (osteopontin) is a priority axis.** | Researcher | Researcher's stated interest. |
| D5 | 2026-12-09 | The only planned wet-lab follow-up is **multiplex protein imaging**. Phase 6 Perturb-seq would rely on existing public screens only, and Phase 7 designs centre on multiplex imaging. | Researcher | Feasibility. |
| D6 | 2026-12-09 | Project lives in `abdulram/celloduet`, branch `claude/wonderful-gates-v0ay0l`. Heavy compute TBD. The cloud container has 4 CPUs and 15 GB RAM, and GEO, 10x, Zenodo and Single Cell Portal are blocked from it; GitHub and the SEA-AD S3 bucket are reachable. | Claude, **PROVISIONAL** | Researcher did not specify. Data access from this container limits which datasets are "easy to mine". |
| D7 | 2026-12-09 | Use R 4.3.3 (Ubuntu apt) for CytoSignal; Python for scanpy/squidpy/LIANA+. | Claude, **PROVISIONAL** | CytoSignal is an R package; the rest of the ecosystem is in Python. |

## Findings that affect future decisions

- **F1 (2026-12-09) — CytoSignal's bundled LR database drops all integrin pairs, so SPP1→integrin is not scored.** CytoSignal v0.5.1 (commit `b2c1a3c`) ships the CellPhoneDB v2 index (1,396 interactions) but scores only 863. It drops 284 pairs where neither partner is flagged as a receptor (this includes every integrin-complex pair: SPP1–α4β1/α9β1/αvβ3, FN1/collagen–integrins, VCAM1–α4β1), 77 receptor–receptor pairs (e.g. CX3CL1–CX3CR1, CD200–CD200R1, ANGPT2–TEK, SPN–SIGLEC1), and 172 other pairs flagged receptor=1 (reason not yet checked). CellPhoneDB v2 has no APOE, C1Q, HLA-DRA or CD4 pairs at all. The only SPP1 pairs scored by default are SPP1→CD44, SPP1→PTGER4 and SPP1→CCR8. Script: `scripts/phase0/lr_db_coverage.R`; output: `results/phase0/`.
- **F2 — Mouse genes are mapped to human by upper-casing symbols** (`toupper()` in `R/objects.r`, `R/utility.r`). This mis-maps non-1:1 orthologs (e.g. `H2-*` vs `HLA-*`, some chemokines). We need an explicit ortholog table for mouse data.
- **F3 — In CytoSignal's differential test, the NEBULA random effect is `object$dataset`** (`R/nebula.R` lines 653 and 661, `nebula::nebula(lrscore, object$dataset, pred = model, ...)`). Donor-level structure is handled only if `dataset` is the donor/animal. If one animal has several sections, the sections must be merged or `dataset` set to the animal ID; otherwise sections count as independent replicates. In the paper's own differential example, the variable is LRscores rounded down to integers after imputation, with FDR < 0.05 and |log2FC| > 0.1 (Methods, p. 15).
- **F4 — CytoSignal's permutation null shuffles cell locations across the whole tissue** ("we assumed that the locations of cells are independently distributed"; 100,000 permutations; then spatial FDR). For rare cells in thin compartments (perivascular, meningeal), a tissue-wide shuffle ignores tissue architecture and may give too many positives. Phase 1 should add a within-compartment / restricted permutation as a sensitivity check. The default diffusion radius is 200 µm (σ chosen so that the Gaussian mass beyond the radius is below ε).
