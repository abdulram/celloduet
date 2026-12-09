# Phase 1 checkpoint: myeloid annotation

Scripts: `04_qc.py` → `05_myeloid.py` (`--review-global`, `--subset`, `--annotate`) → `06_annotation_figs.py`. Calls: `scripts/config/cluster_calls.json`.

## QC (`results/tables/01_qc_counts.tsv`, `01_scrublet_thresholds.tsv`)
- Paper thresholds (200–5000 genes, ≤5% mito): 319,449 → 307,248 nuclei. Scrublet per library: about 10% doublets typical.
- Scrublet's automatic threshold failed for GSM4982088 (NCI 5 Hpc), GSM4982099 (AD 9 Hpc) and GSM4982104 (AD 5 Ctx), so the fallback median threshold of 0.148 was applied (8,668 more removed).
- No SoupX (GEO has no raw droplets).

## Myeloid subset
- Global Leiden clusters 10, 6, 19, 20 (immune signal) → 11,738 nuclei → re-clustered (Harmony on library, 2,000 HVG, Leiden 1.0) → 19 subclusters.
- Annotation from % expressing marker panels (`01_myeloid_subcluster_pct_expressing.tsv`):
  microglia = 2,3,4,5,7,9,15; BAM = 6; monocyte-like = 17; T/NK = 0; doublets (off-target lineage plus high UMI) = 1 (endothelial), 10/18 (oligodendrocyte), 12 (mural), 14 (astrocyte); unclear = 8, 11, 13, 16.
- **Per-nucleus off-target flag** (≥2 genes of one off-target panel; `01_offtarget_flag_rates.tsv`): 10.8% of microglia and 7.5% of BAM removed.
- **Ambient RNA is substantial**: MBP is detected in ~30% and GFAP in ~20% of nuclei in *every* myeloid cluster. It's not cell-type-specific, but donor-level differences in oligodendrocyte/astrocyte ambient load could show up as pseudobulk DE. **Recommendation: DecontX before Phase 2** (or at minimum flag oligodendrocyte/astrocyte genes in DE results).
- Microglia marker detection is low at this depth: P2RY12 22–39%, CX3CR1 ≤17%, TMEM119/SALL1/GPR34 ≤7%. BAM: MRC1 38%, CD163 39%, F13A1 38%, LYVE1 17%.
- **BAM substates**: LYVE1⁺ 164 and HLA-DR⁺ 152 of 962 clean BAMs (29 both); median per sample 3 and 5. **Not split** (too small).

Figures: `results/figures/01_myeloid_umap.{pdf,png}` (data: `results/tables/01_myeloid_umap_coords.tsv.gz`), `01_marker_dotplot.{pdf,png}` (data: `01_marker_dotplot_data.tsv`).

## Nuclei per donor × region × cell type (clean; `results/tables/01_nuclei_per_donor_region_celltype.tsv`)
Totals: microglia 5,856; BAM 962; T/NK 593; monocyte-like 149.

| donor | region | BAM | microglia | T/NK | mono |
|---|---|---|---|---|---|
| AD 1 | Hpc | 92 | 320 | 96 | 5 |
| AD 2 | Hpc | 30 | 249 | 10 | 2 |
| AD 3 | Hpc | 43 | 283 | 16 | 8 |
| AD 4 | Hpc / Ctx | 99 / 43 | 136 / 334 | 61 / 27 | 7 / 3 |
| AD 5 | Hpc / Ctx | **9** / 28 | 144 / 241 | 12 / 19 | 4 / 6 |
| AD 6 | Hpc / Ctx | 19 / 62 | 66 / 343 | 4 / 12 | 0 / 4 |
| AD 7 | Hpc / Ctx | 25 / **9** | 139 / 126 | 17 / 13 | 4 / 4 |
| AD 8 | Hpc | **7** | 31 | 2 | 0 |
| AD 9 | Hpc | 123 | **1842** | 24 | 3 |
| NCI 1 | Hpc / Ctx | 25 / 13 | 157 / 112 | 46 / 33 | 6 / 6 |
| NCI 2 | Hpc | **8** | 30 | 5 | 1 |
| NCI 3 | Hpc | 43 | 68 | 19 | 7 |
| NCI 4 | Hpc | 41 | 153 | 25 | 4 |
| NCI 5 | Hpc | 42 | 134 | 16 | 2 |
| NCI 6 | Hpc / Ctx | 15 / 29 | 65 / 104 | 9 / 13 | 2 / 8 |
| NCI 7 | Hpc / Ctx | 48 / 51 | 115 / 118 | 38 / 58 | 9 / 24 |
| NCI 8 | Hpc / Ctx | 44 / 14 | 370 / 172 | 6 / 12 | 12 / 18 |

## Power decision (N = 10 nuclei per donor × region × cell type; logged in decisions.md)
- **Hippocampus microglia:** 9 AD / 8 NCI (all donors).
- **Hippocampus BAM:** **7 AD / 7 NCI** (drops AD 5, AD 8, NCI 2).
- **Cortex microglia:** 4 / 4. **Cortex BAM:** 3 AD / 4 NCI (drops AD 7).
- The ≥4-per-group criterion is **met** for BAM DE in the hippocampus, so there's no need to pool regions. Power is still modest (7 vs 7).
- AD 9 is an outlier (1,842 microglia; sole library of its prefix): check leverage in leave-one-donor-out.
- Monocyte-like (149) and T/NK are excluded from the comparison; their counts are reported above.
