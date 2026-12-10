# Phase 6 checkpoint — progression angle (2026-12-10)

The design has 17 donors, sparse Braak staging and 3 amyloid-positive NCI donors, so everything here is descriptive. [data]

## Hippocampus vs cortex
- **logFC correlation**, hippocampus-only vs cortex-only models: microglia ρ = 0.30 (3,638 genes); BAM ρ = 0.47 (885 genes). Source: `06_region_concordance.tsv`.
- **Phase 3 class genes** have the same sign in cortex for 97% (microglia) and 100% (BAM) of the 36 genes.
- **Diagnosis × region interaction** (donor-blocked; `results/tables/region/`): 0 genes at FDR<0.1 in either cell type. There is no evidence of region-specific AD effects, but cortex has only 4 AD + 4 NCI microglia donors and 3 + 4 BAM donors, so power is minimal.

## Amyloid-positive NCI donors (NCI 2, 5, 7) and Braak
Per-sample program scores are in `06_program_scores.tsv` and `06_program_score_tests.tsv`, figure `06_program_scores`.
- **They are not intermediate between amyloid-negative NCI and AD.** On the AD class score (concordant_up minus concordant_down genes), the amyloid-positive NCI donors are the *most* NCI-like:
  - hippocampus microglia: −1.70 vs −0.14 for amyloid-negative NCI;
  - BAM: −1.72 vs −0.27;
  - MWU p = 0.13–0.23.
- The score is circular for AD vs NCI (the genes were selected on these donors) but not for the comparison within NCI.
- **Interpretation** [hypothesis]: the myeloid AD signature in this dataset does not track early amyloid in non-demented donors. It may instead reflect late or clinical disease, or the donor-level state difference in `notes/05`. NCI 4 (amyloid status not reported) sits near the amyloid-positive donors.
- **Braak within AD** (III n=1, IV n=1, VI n=3, unreported n=4): no visible trend. AD 7 (Braak IV) is the AD donor closest to NCI on every score.

## Implication for Phase 7
A continuous pathology axis (ADNC, Braak, Thal), plus pH and RIN to test the agonal hypothesis, can only be assessed in SEA-AD.
