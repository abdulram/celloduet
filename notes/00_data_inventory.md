# Phase 0 checkpoint: data inventory

## Files (all under `data/raw/`, untouched; MD5s in `data/raw/GSE163577/MD5SUMS.tsv`)
- **GEO GSE163577** (https://ftp.ncbi.nlm.nih.gov/geo/series/GSE163nnn/GSE163577/): 25 per-sample Cell Ranger
  `filtered_feature_bc_matrix` tarballs (matrix.mtx/barcodes/features; 33,538 genes, Gene Expression only; ~973 MB),
  `GSE163577_series_matrix.txt.gz`, `filelist.txt`. GEO says hg38 (one processing line says "mm10": a GEO
  boilerplate inconsistency; the human gene symbols confirm a human reference).
  The tarballs hold **processed counts, so no re-alignment is needed**. **No cell-type annotations, no cell barcodes→cluster map, no age/sex/batch on GEO.**
- **Paper supplementary** (Yang et al. 2022 Nature, doi:10.1038/s41586-021-04369-3; static-content.springer.com, `data/raw/paper_supp/`):
  - MOESM2 = Supp. Table 1: donor age, sex, region, PMI, clinical/histopath AD, Braak, CERAD, APOE, amyloid/tau notes, vascular pathology
  - MOESM3 = cell-type markers (Supp. Table 2); MOESM6 = subtype markers incl. **Microglia vs "Peri./mening. macrophage"** (useful for annotation)
  - MOESM4 = region DEGs; MOESM7/MOESM8 = AD DEGs in vascular cell types (MOESM7 or MOESM8 is Supp. Table 6; to be pinned against the PDF legend MOESM1 before Phase 5)
  - MOESM9 = AD GWAS genes (top 45) and 651 AD-related genes, with proportional expression per cell type
  - Cell annotations are **not** in any supplementary file, so Phase 1 annotates de novo. The Shiny app was not checked (host blocked; not needed).

## Counts (pre-QC; `results/tables/00_sample_inventory.tsv`)
- 319,449 barcodes across 25 libraries (paper: ~144k after QC). Median UMI per library ranges from 321 (NCI 2 Hpc) to 1,857.
- Low-quality libraries to watch: **NCI 2 Hpc** (median 321 UMI / 249 genes), **AD 8 Hpc** (1,899 nuclei).

| Region | AD donors | NCI donors |
|---|---|---|
| Hippocampus | 9 (AD 1–9) | 8 (NCI 1–8) |
| Superior frontal cortex | 4 (AD 4–7) | 4 (NCI 1, 6, 7, 8) |

## Metadata fields available (`data/processed/sample_metadata.tsv`, `donor_metadata.tsv`)
age, sex, PMI, clinical dx, histopath dx, Braak (missing/NR in most; numeric only for AD 1, 4, 5, 6, 7), CERAD (AD only; AD 8 missing),
APOE genotype, amyloid yes/no plus notes, tau notes, vascular pathology notes (NCI only). **Batch is not reported**: inferred from the library-code prefix (01–05, H2004).

## Issues for the user
1. **Batch × diagnosis confounding.** Inferred batches: 01 = NCI 1,2,3 + AD 1; 02 = NCI 4,5 + AD 2; 03 = NCI 6,7 + AD 3; 04 = NCI 8 + AD 4,5,6;
   **05 = AD 7,8 only; H2004 = AD 9 only.** A batch covariate as specified is estimable, but it removes the AD-only batches' contribution to the AD effect.
2. **Amyloid in NCI donors:** ST1 lists amyloid = Yes for **three** NCI donors (NCI 2 "few diffuse plaques in the cortex"; NCI 5 "cortical locations, amygdala";
   NCI 7 "diffuse scattered"), and NCI 4 is blank. The README says two had hippocampal amyloid, and ST1 doesn't give hippocampus-specific amyloid. This affects the Phase 6 "early" group.
3. **Braak/CERAD are too sparse to use as continuous variables** (Braak numeric in 5/17 donors), so Phase 6.1 is mostly infeasible here and SEA-AD is needed.
4. **Rough myeloid preview** (≥2 panel markers, mutually exclusive; *not* an annotation; `results/tables/00_myeloid_preview_counts.tsv`):
   median per hippocampal library is about 13 microglia-like and 19 BAM-like nuclei; NCI 2, AD 6, AD 7, AD 8 Hpc have ≤ ~11 of each. Microglia, not only BAMs, may be
   underpowered in the hippocampus. Real numbers come in Phase 1.
