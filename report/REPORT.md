# Border-associated macrophages vs microglia in Alzheimer's disease: a donor-level comparison in VINE-seq (Yang et al. 2022), with SEA-AD validation

*Draft 2026-12-10. Every number traces to a file under `results/`, named inline. Support labels: **[data]** shown here with statistics; **[replicated]** also holds in SEA-AD MTG; **[literature]** from a cited source that was loaded and quoted; **[hypothesis]** a proposal to test.*

## 1. Summary
<!--SUMMARY-->

## 2. Data and caveats
- **Cohort** [data]: GEO GSE163577 (Yang et al. 2022 *Nature*, VINE-seq), Cell Ranger filtered matrices for 25 libraries.
  - Hippocampus: 9 AD and 8 NCI donors. Superior frontal cortex: 4 AD and 4 NCI, all of them donors also sampled in hippocampus.
  - Donor metadata are joined from paper Supp. Table 1 (`data/processed/donor_metadata.tsv`; `notes/00_data_inventory.md`).
- **QC** [data] (`results/tables/01_qc_counts.tsv`): 319,449 nuclei → 314,176 after the paper's thresholds (200–5,000 genes, ≤5% mitochondrial) → 283,459 after scrublet doublet removal.
- **Myeloid cells** [data]: after sub-clustering and an off-target filter, there are 5,852 microglia, 962 BAMs, 593 T/NK and 149 monocytes (`01_nuclei_per_donor_region_celltype.tsv`).
  - Median per hippocampus donor: microglia 144 (AD) / 125 (NCI); BAM 30 (AD) / 42 (NCI).
  - With a ≥10-nuclei pseudobulk threshold, all 17 hippocampus donors are usable for microglia and 14 for BAMs (7 AD / 7 NCI).
- **Power** [data]: BAM pseudobulks are shallow, so only about 925 genes pass the expression filter (`filterByExpr`, min.count 5, user decision) vs about 3,760 for microglia. The hippocampus-only interaction test finds no gene at FDR<0.1. Both-region models (donor-blocked) are therefore the primary input for the BAM-vs-microglia comparison (user decision; `notes/decisions.md`).
- **Vessel-enrichment bias** [data; hypothesis]: VINE-seq enriches vascular nuclei, so myeloid nuclei are a small, vessel-proximal sample. Ambient vascular and glial RNA is a documented issue.
  - DecontX removes vascular genes but leaves MBP and GFAP mostly in place (`notes/01_annotation.md`).
  - Genes on the paper's non-myeloid marker list (Supp. Table 2) are flagged as ambient-prone and kept out of gene classes.
- **Batch** [data]: library-code prefixes 05 and H2004 are AD-only, which contradicts the paper's statement of balanced batches. Batch is therefore used only as a sensitivity covariate.
- **Software deviation**: the donor random effect is handled with limma `duplicateCorrelation` instead of `dream`, because the lme4 binary was ABI-broken and a source build was blocked (`notes/decisions.md`).

## 3. How similar are the responses?
- **Global correlation** [data] (`03_global_concordance.tsv`; figures `03_quadrant_scatter`, `03_global_concordance_null`): microglia vs BAM AD logFC correlation over 918 genes tested in both.
  - Spearman ρ = 0.557.
  - A permutation null that shuffles diagnosis across donors (500 draws) gives mean ρ 0.408 (sd 0.103), because both cell types come from the same donors.
  - One-sided p: 0.078 (logFC), 0.048 (moderated t), 0.050 (precision-weighted Pearson).
  - **Most of the apparent similarity is shared donor-level variation. The AD-specific excess is borderline.**
- **RRHO2** [data; descriptive, since its p-values ignore shared donors] (`03_RRHO2`): up–up overlap 263 genes, down–down 211, up–down 0, down–up 1.
- **Gene classes** [data] (`03_class_counts.tsv`, `03_class_robustness.tsv`; figures `03_upset`, `03_heatmap_top_genes`). Classes are defined by the both-region models and the interaction test.

  | class | n | still classed after ambient adjustment | same sign in hippocampus-only |
  |---|---|---|---|
  | concordant down | 20 | 95% | 100% |
  | concordant up | 10 | 70% | 100% |
  | BAM-specific | 3 | 100% | 100% |
  | other interaction | 3 | 100% | 100% |
  | microglia-specific | 0 | – | – |
  | discordant | 0 | – | – |
  | ambiguous | 16 | – | – |
  | ambient-prone (set aside) | 15 | – | – |

- **Sensitivity** [data] (`02_method_agreement.tsv`, `notes/02_de.md`): top-200 genes keep the same sign across DESeq2, raw counts, batch / contamination / ambient covariates and leave-one-donor-out in 99.5–100% of cases.

## 4. The concordant (shared) program
<!--SEC4-->

## 5. Divergent programs
<!--SEC5-->

## 6. Perivascular niche
<!--SEC6-->

## 7. Model for disease progression
<!--SEC7-->

## 8. Limitations
<!--SEC8-->

## 9. Methods
Scripts are numbered in `scripts/` (01–54, plus 30–34 for SEA-AD). Environments: `env/requirements.txt` (Python 3.13.18, pip) and `env/environment-r.yml` + `env/environment-r.lock.txt` (R 4.4.3, conda-forge/bioconda via micromamba); RRHO2 from GitHub commit 9d8de398 (`env/r_github_packages.txt`).

1. **Data**: GEO GSE163577 processed matrices (MD5 `data/raw/GSE163577/MD5SUMS.tsv`); paper supplements (MOESM1–3) for metadata, QC thresholds and marker lists.
2. **QC and integration**: scanpy 1.13.0. Paper thresholds (200–5,000 genes, ≤5% mito). Scrublet 0.2.3 per library, with a median-threshold fallback for 3 libraries where the automatic threshold failed. Normalise / log1p, 3,000 batch-aware HVGs, 40 PCs, Harmony (harmonypy 2.1.0) on library, Leiden 1.0 (leidenalg 0.12.0).
3. **Myeloid annotation**: immune clusters re-clustered (2,000 HVG, 30 PCs, Harmony, Leiden). Clusters labelled from marker-panel % expression; doublet or unclear subclusters excluded. Nucleus-level off-target rule: ≥2 genes of one off-target panel.
4. **Ambient correction**: DecontX (celda 1.22.0) per library with global Leiden clusters as z. Ambient-prone gene flag from paper Supp. Table 2.
5. **Pseudobulk DE**: sum of decontX counts per donor × region × cell type (≥10 nuclei). edgeR 4.4.0 `filterByExpr` (min.count 5) and TMM; limma 3.62.1 `voomWithQualityWeights`; `~ diagnosis + sex + age_z` (hippocampus) and `+ region` with donor blocking via `duplicateCorrelation` (both regions). Interaction `~ celltype * diagnosis + covariates`, donor-blocked, on genes kept in both cell types. BH FDR within each model.
   - Sensitivities: DESeq2 1.46.0, MAST 1.32.0 (paper settings, cell-level, pseudoreplicated, shown for comparison only), raw counts, batch / contamination / ambient / global-stress covariates, min.count 10, leave-one-donor-out, and BAM-strict (BAM nuclei with any microglial marker removed).
6. **Concordance**: Spearman and precision-weighted Pearson; permutation null shuffling diagnosis across donors (500 draws; duplicateCorrelation consensus fixed at its observed value); RRHO2 (hypergeometric, step 10, descriptive). Gene-class rules in `notes/decisions.md` (Q = 0.1, nominal 0.05, |log2FC| < 0.5 with the CI covering 0 for "unchanged in the other cell type").
7. **Pathways**:
   - fgsea 1.32.2 (multilevel, eps 0) on moderated t. MSigDB 2026.1.Hs via msigdbr 26.1.1: Hallmark, Reactome, GO:BP, KEGG_MEDICUS, WikiPathways; sizes 15–500; BH within model × collection.
   - ORA with clusterProfiler 4.14.0 against the 918-gene both-tested background; GO terms simplified by Wang similarity at 0.7.
   - decoupler 2.3.1 ULM with CollecTRI and PROGENy top-500 (OmniPath, frozen copies in `resources/networks/`).
   - Curated signatures only from original supplementary files (`resources/signatures/PROVENANCE.md`). Mouse genes mapped with MGI HOM_MouseHumanSequence one-to-one orthologues. fgsea minSize 5; BH within model.
8. **Communication**: LIANA+ 2.1.2 consensus resource. `rank_aggregate` (1,000 permutations; ≤2,000 nuclei per type, balanced across donors) and `df_to_lr` on the both-region pseudobulk DE of all 9 cell types. Non-myeloid cell types are labelled from global clusters (`scripts/config/global_celltype_calls.json`) and get pseudobulk DE with the same design.
9. **Validation**: SEA-AD MTG 2026-06-22 per-donor objects streamed from the public S3 bucket; the immune subclass is kept, with raw UMIs (`data/raw/seaad/manifest/` records key, bytes and ETag). See §4–7 for the SEA-AD analysis design.
10. **Figures**: matplotlib 3.11.2. Every figure is saved as PDF + PNG and has a TSV of the plotted values under the same name in `results/tables/`.

