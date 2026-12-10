# Phase 5 checkpoint — niche and communication (2026-12-10)

Tools: LIANA+ 2.1.2, consensus resource. The rank_aggregate baseline runs on ≤2000 nuclei per cell type, sampled evenly across donors. The differential step uses `df_to_lr` with both-region AD vs NCI pseudobulk DE for all 9 cell types (myeloid: decontX; others: raw counts). Scripts: 40–46.

## Non-myeloid DE (both regions, donor-blocked; `results/tables/de_global/summary.txt`) [data]
| cell type | genes tested | FDR<0.1 |
|---|---|---|
| endothelial | 15,708 | 911 |
| mural | 9,427 | 840 |
| oligodendrocyte | 14,332 | 708 |
| fibroblast | 9,356 | 546 |
| astrocyte | 15,031 | 470 |
| neuron | 7,720 | 284 |
| OPC | 8,687 | 32 |

## Key result: the stress axis is donor-level [data]
- Hallmark hypoxia, TNFα→NF-κB, IFN-γ, mTORC1, glycolysis and inflammatory response are AD-down in **every** cell type (NES −1.5 to −3.2; most FDR < 1e-4). Source: `05_hallmark_all_celltypes.tsv`, figure `05_stress_programs_all_celltypes`.
- A library-level stress score built from non-myeloid cells only (`05_library_stress_score.tsv`):
  - coherent across astrocytes, oligodendrocytes, endothelium and mural cells (ρ 0.48–0.85);
  - lower in AD (MWU p = 0.0018);
  - unrelated to PMI (ρ −0.12) and age (ρ −0.13).
- **Adjusting the myeloid models for this score** (covset `stress`, `results/tables/de/decontX_stress_min10_mc5`):
  - logFC stays highly correlated with the base models (ρ 0.76 microglia, 0.83 BAM, 0.99 interaction).
  - All Phase 3 class genes keep their sign and approximate size.
  - Myeloid pathway and state results persist (`05_stress_adjusted_gsea.tsv`): hypoxia, TNFα→NF-κB, Sun MG0↑, MG2/5/6/7/10↓, MG4↑ in microglia only.
  - The microglia–BAM logFC correlation is 0.51 after adjustment (0.56 before).
  - Microglial FDR<0.1 counts drop (73 → 4) because the extra covariate is collinear with diagnosis, which inflates the SEs; the effect sizes are stable.
- **Interpretation** [hypothesis]: the AD vs NCI groups differ in a whole-tissue stress/hypoxia/inflammatory state. Candidate sources are agonal conditions, terminal hypoxia and tissue handling. AD-related whole-tissue biology isn't excluded, because the score is not independent of diagnosis. The myeloid shift goes beyond what the measured global axis explains, but residual confounding is possible because the score is an imperfect proxy. SEA-AD pH/RIN can test this (Phase 7).

## Ligand–receptor communication [data; descriptive]
- **Differential screen** (ligand and receptor both P<0.05, same direction; no correction across pairs): 16 of 1,161 myeloid-involving pairs pass (`05_changed_lr_pairs.tsv`, figure `05_changed_lr_pairs`).
  - Up: APOE from microglia and BAM → SORL1 (microglia), LRP4 (OPC), LRP6 (astrocytes); DSCAM→DCC; GNAS→ADCY9.
  - Down: BAM NAMPT → INSR / ITGA5-ITGB1 on vascular cells (NAMPT is ambient-prone, so this is not interpretable); BAM F13A1 → ITGA9 (OPC); ADAM10 → TSPAN14 onto microglia.
- **Receiver comparison** across the 293 routes shared by microglia and BAMs (`05_receiver_comparison.tsv`, figure `05_receiver_comparison`): no receptor reaches interaction FDR<0.1. The two strongest:
  - TGFBR1/TGFBR2: microglia t +0.8, BAM t −0.3; interaction t +3.1, FDR 0.16.
  - ABCA1 (APOE receptor): BAM t −3.6, microglia ≈ 0; interaction FDR 0.16.

  Both are suggestive only.
- **Baseline specificity** (rank_aggregate): perivascular-relevant routes include endothelial VEGFC → LYVE1 on BAMs and BAM MRC1 → PTPRC. Most specific myeloid routes are OPC/fibroblast matrix ligands (VCAN, DCN) → TLR1/2. These describe the expected niche and are not AD-specific.
- **CellChat:** not run, because it's R-only with heavy dependencies and LIANA's consensus covers its database. This is a deviation from the README's "CellChat or LIANA" choice, which allows either.

## Caveats
Communication inference rests on co-expression, not spatial proximity. BAM pseudobulks cover only about 925 genes, so many BAM-side ligands and receptors are untestable. The differential screen is uncorrected and hypothesis-generating.
