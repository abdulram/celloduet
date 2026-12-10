# Phase 3 checkpoint — concordance vs discordance (2026-12-10)

Input: both-region, donor-blocked limma-voom models (decontX counts, filterByExpr min.count 5, ≥10 nuclei), genes tested in both cell types (n = 918). Hippocampus-only and ambient-adjusted fits are used for robustness. Class rules: `notes/decisions.md` (2026-12-10) and `scripts/18_classes.py`.

## Global concordance [data]
| statistic | observed | permutation null mean (sd) | null 95th pct | one-sided perm p (500 draws) |
|---|---|---|---|---|
| Spearman, logFC | 0.557 | 0.408 (0.103) | 0.568 | 0.078 |
| Spearman, moderated t | 0.563 | 0.402 (0.104) | 0.560 | 0.048 |
| Weighted Pearson, logFC | 0.613 | 0.434 (0.112) | 0.607 | 0.050 |

Source: `results/tables/03_global_concordance.tsv`; draws in `03_global_concordance_null_draws.tsv.gz`; figure `03_global_concordance_null`.

**Interpretation.** Both cell types are measured in the same donors, so shuffling diagnosis alone already yields a microglia–BAM correlation of about 0.4. Donor-level variation (age, agonal state, tissue quality, ambient RNA) moves both cell types together. The AD-specific concordance above that baseline is borderline: p ≈ 0.05–0.08. "BAMs and microglia respond alike" should therefore not be read off the raw correlation. Most of the shared signal is shared donor variation.

RRHO2 (descriptive only; its hypergeometric p ignores the shared donors): the up–up overlap is 263 genes, down–down 211, up–down 0, down–up 1. There is no discordant structure anywhere in the ranking (`03_RRHO2`).

## Gene classes [data]
`results/tables/03_gene_classes.tsv`, `03_class_counts.tsv`, `03_class_robustness.tsv`

| class | n | ambient-adjusted still classed | same sign in hippocampus-only |
|---|---|---|---|
| concordant_down | 20 | 95% | 100% |
| concordant_up | 10 | 70% | 100% |
| BAM_specific | 3 | 100% | 100% |
| interaction_other | 3 | 100% | 100% |
| microglia_specific | 0 | – | – |
| discordant | 0 | – | – |
| ambiguous (FDR<0.1 in one cell type, no interaction) | 16 | – | 81% |
| ambient_prone (set aside) | 15 | – | 100% |
| unchanged | 851 | | |

log2FC values below are microglia / BAM:
- **concordant_down:** SLC11A1 (−1.58/−1.95), SRGN (−1.70/−1.89), F13A1 (−1.95/−2.20), HIF1A (−1.29/−1.51), TBC1D14, MAP3K8 (−1.21/−1.53), ACSL1 (−1.03/−2.26), PPARD, TNFRSF1B, HCK, RBPJ, DENND3, RB1, PTK2, SIPA1L2, GOLGA4, MALAT1, PCNX1, FAM49A (CYRIB), VMP1.
- **concordant_up:** HDAC9 (+1.02/+1.76), ZNF804A (+1.53/+0.94), APOE (+0.61/+1.57; BAM ambient-adjusted +1.51, FDR 0.079), ARHGAP15, SFMBT2, OSBPL3, PLXDC2, ARHGAP24, DOCK8, EPB41L2.
- **BAM_specific** (interaction FDR<0.1; microglia ≈ 0): RAB31 (−0.31/−1.41), PSD3 (−0.08/−1.47), AGFG1 (−0.25/−1.63).
- **interaction_other:** RNF149 (−0.58/−2.04), MGAT4A (−0.15/+0.67), ZFAND3 (−0.01/−0.56).
- The interaction gene **NAMPT** (−1.98/−4.30) is flagged ambient-prone and set aside.

## Key observations
1. **No discordant genes and no microglia-specific genes.** Every interaction hit is a *larger-magnitude BAM change in the same direction*, or a BAM-only change. Across the shared-sign genes BAM |logFC| is about 1.5× the microglial value. [data]
2. **Magnitude vs specificity.** A larger BAM effect may be genuine, or it may reflect higher BAM pseudobulk noise plus shrinkage differences. The 3 BAM-specific genes survive ambient adjustment and the hippocampus-only fit, but have only 7–14 donors' worth of BAM nuclei behind them. [data; hypothesis]
3. The concordant_down set is dominated by inflammatory / NF-κB / hypoxia-response genes (HIF1A, MAP3K8, TNFRSF1B, SLC11A1, SRGN, HCK). It matches the Phase 4 GSEA, where every significant term is negative. [data]
4. Technical axes: logFC vs gene span ρ = 0.07 (microglia) and 0.12 (BAM), with interaction ≈ 0. Nucleus-quality metrics do not differ by diagnosis (all p > 0.39). (`03_technical_*`)

## Caveats
- The permutation reuses the observed duplicateCorrelation consensus, which is label-independent, for speed.
- Cortex adds only 8 libraries, all from donors also sampled in hippocampus (AD 4–7; NCI 1, 6, 7, 8), so it adds replicates within donors rather than new donors.
- The class sizes are small; Phase 4 ORA on them is low-powered, so GSEA on the full ranking is the main pathway evidence.
