# Phase 7 checkpoint — SEA-AD MTG validation (2026-12-10)

## Data
- **Source:** SEA-AD MTG 2026-06-22 per-donor objects, all 82 streamed (32.7 GB; key, bytes and ETag in `data/raw/seaad/manifest/`). The immune subclass is kept.
- **Cell types:** Micro-PVM_1 = BAM/PVM; Micro-PVM_2/2_1/2_3/3 = microglia (`notes/decisions.md`).
- **Pseudobulk:** per donor, 10x v3.1 and Multiome summed, with multiome fraction as a covariate; ≥10 nuclei; neurotypical-reference donors excluded. This leaves 82 microglia and 56 BAM donor pseudobulks.
- **Contrasts:**
  - binary AD (ADNC Intermediate/High + dementia) vs CTRL (Not AD/Low + no dementia): microglia 36 vs 17, BAM 25 vs 12;
  - continuous ADNC trend 0–3, using all donors.
- **Covariates:** sex, age, PMI, multiome fraction. The `agonal` covset adds brain pH and RIN, which are available for every donor.
- **Scripts:** 30–36. Results: `results/tables/seaad/<covset>/`, `07_*`.

## Gene level [data] (`07_seaad_replication.tsv`, `07_seaad_class_replication.tsv`)
| model | ρ with Yang logFC (binary / ADNC) | sign agreement of Yang FDR<0.1 genes (binary / ADNC) |
|---|---|---|
| microglia | 0.09 / 0.20 | 65% / 75% of 72 genes |
| BAM | 0.25 / 0.40 | 70% / 91% of 53 genes |
| interaction | 0.24 / 0.28 | 5/7 / 7/7 genes |

All correlations p < 1e-5. The pH + RIN covariates change these only slightly.

**Classes vs ADNC (base model):**
- BAM concordant_up 10/10 same sign (binomial p = 0.001); BAM concordant_down 19/20 (p < 0.001).
- Microglia concordant_down 16/20 (p = 0.006); microglia concordant_up 7/10 (n.s.).

**Specific divergent genes:**
- **Replicated** [replicated]:
  - PSD3: BAM down (P 0.016 binary / 0.014 ADNC); interaction ADNC −0.26, P 0.017.
  - RNF149: BAM down with ADNC, P 0.031.
  - ACSL1 interaction: −1.08, P 0.0025 binary; −0.38, P 0.011 ADNC.
  - PPARG: microglia up (P 7.6e-05) with a microglia-biased interaction (−0.74, P 0.024).
  - APOE: up in both cell types (microglia P 0.001; BAM P 0.002).
- **Not replicated:** RAB31, AGFG1, MGAT4A, ZFAND3.
- NAMPT (ambient-prone in Yang) is BAM-down with ADNC (P 0.018).

## Program level [data] (`07_seaad_gsea.tsv`; figure `07_replication_programs`)
- **Replicated** (same sign, FDR<0.1 in SEA-AD):
  - Microglia: Sun MG4 lipid-processing up, MG5 phagocytic up, HAM-up up.
  - BAM: Sun MG0 homeostatic-marker up, MG2 and MG10 inflammatory down, MG7 glycolytic down (ADNC), TNFα→NF-κB down (ADNC, −1.63).
  - **Interaction (BAM minus microglia):**

    | program | Yang | SEA-AD binary / ADNC |
    |---|---|---|
    | MG0 | +2.24 | +2.42 / +2.21 |
    | MG4 | −1.62 | −2.04 / −1.84 |
    | MG5 | −2.48 | −2.28 / −1.87 |
    | MG7 | −2.32 | −1.62 / −1.69 |
    | MG10 | −1.54 | −1.53 / −1.08 |

    **This is the most robust BAM-vs-microglia result in the project.**
- **Not replicated, reversed:** Yang's microglial stress-program *decrease* (hypoxia, TNFα→NF-κB, IFN-γ, MG6, MG7, MG10) and MG0 *increase*. In SEA-AD microglia these go the other way: hypoxia +2.08, IFN-γ +2.04, MG7 +3.20, MG0 −1.77 (binary). The MG0 direction in SEA-AD agrees with Sun et al. 2023 [literature: "the homeostatic genes were significantly down-regulated in AD"].
- **pH / RIN** (`agonal` covset; `07_seaad_agonal_tests.tsv`): program results change little. Donor-level hypoxia/NF-κB scores are not associated with ADNC (microglia p 0.56–0.97) and only weakly with pH or RIN (|ρ| ≤ 0.30).

## BAM identity convergence (`07_seaad_identity.tsv`)
- The within-cohort test (SEA-AD logFC vs SEA-AD control baseline) gives ρ −0.33 (BAM). But the same control donors define both the baseline and the logFC, so regression to the mean inflates it.
- **Independent baseline** (19 donors outside the binary contrast; agrees with the control baseline at ρ 0.76): BAM ρ 0.01 (n.s.), interaction −0.12, microglia +0.20. **The broad BAM→microglia convergence does not replicate** [data].
- In Yang, the convergence survives an independent (SEA-AD) baseline: BAM ρ −0.35, interaction −0.36. So it is real in VINE-seq but cohort- or technology-specific. Ambient microglial RNA in AD VINE-seq libraries is a candidate cause [hypothesis].
- Only the narrower homeostatic MG0 gene set rises in BAMs in both cohorts.

## Interpretation
1. The Yang "AD = less stress, more homeostatic microglia" shift is **not an AD effect**. It reverses in SEA-AD and appears in all 9 Yang cell types, so it is a donor-group difference specific to the Yang cohort [data].
2. **What does hold across cohorts is a relative divergence** [replicated]. With AD, microglia gain lipid-processing and phagocytic programs (MG4, MG5, PPARG, ACSL1, APOE) more than BAMs. BAMs lose inflammatory and glycolytic programs (MG2, MG7, MG10, NF-κB) and gain homeostatic-marker genes relative to microglia.
3. Gene-level replication is modest; BAM effects replicate better than microglial ones (ρ 0.40 vs 0.20 against ADNC).
