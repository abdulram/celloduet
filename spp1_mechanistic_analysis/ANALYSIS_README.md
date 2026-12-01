# SPP1 mechanistic analysis: file index, methods and reproduction

Analysis of the CD11b+ sorted-microglia dataset (run 55ZS67) against the brief in `README.md`, using the verified design in `CONTEXT.md`. Everything here was produced by the scripts in `scripts/`; no file outside this directory was modified.

## Read in this order
1. `reports/executive_summary.md` - one page for the PI.
2. `reports/01_initial_dataset_assessment.md` - inputs, design, QC, confounders, limitations (README section 3).
3. `reports/final_interpretation_report.md` - the twelve interpretation questions and the best-supported mechanisms (README section 15).
4. `reports/analyses_not_performed.md` - what could not be done and why (README section 14).
5. `figures/Figure1..8` (PDF + PNG), with plotting tables in `figures/plot_data/`.

## Methods summary
- **Input:** facility gene-level counts (fractional, multimapper-weighted; rounded for modelling) from `sorted_glia_55ZS67/data/55ZS67-expression-matrix.tsv.gz`. 92 ERCC rows dropped. Gene IDs are unversioned Ensembl mouse; the annotation release is not stated by the facility.
- **Samples:** the 6 CD11b+ libraries only (55ZS67_1-3 NTC, 4-6 Spp1-siRNA). No sample excluded.
- **Filter:** >= 10 counts in >= 3 libraries -> 15,493 tested genes; this set is the enrichment background.
- **Differential expression:** DESeq2 1.42.0, `~ treatment`, Wald test, alpha 0.05, MLE log2FC with 95% Wald CI as the primary effect size (normal-prior shrinkage also reported). Concordance checks: edgeR-QL 4.0.16 and limma-voom 3.58.1 (Spearman of signed statistics 0.998 and 0.995). Sensitivity fits: `~ carryover + treatment`, `~ pct_unmapped + treatment`, and all six leave-one-out fits. Positive log2FC = higher in Spp1-siRNA.
- **Carry-over covariate:** mean z-scored log2 CPM of the frozen astrocyte, oligodendrocyte, endothelial and BAM marker panels. It is collinear with treatment (3 residual df), so it is a sensitivity analysis, not a correction.
- **Gene sets:** 181 modules frozen before enrichment (`gene_sets/`, commit 69f706a, SHA256 in `FREEZE_MANIFEST.txt`). Each row carries hypothesis, evidence class A-D, role, rationale, source and the overlap with gene sets tested in earlier sessions (`prior_seen_overlap`, `blind_status`). No module was added after seeing results; had any been, it would be in `scripts/post_hoc_gene_set_definitions.py` and labelled post hoc (that file does not exist: no post hoc modules were added).
- **Global collections:** GO BP/MF/CC from `org.Hs.eg.db` 3.18 + `GO.db` 3.18 (propagated GO2ALLEGS, human -> mouse by case-insensitive symbol; 91% symbol coverage; sets of 15-500 genes); MSigDB Hallmark v7.0 (human symbols, symbol-mapped); WikiPathways mouse from the official GitHub repository, commit a7cf0d7 (2026-11-29), native Ensembl IDs, 156 pathways. Reactome and KEGG were unreachable.
- **Enrichment:** preranked GSEA on the DESeq2 Wald statistic (gseapy 1.3.2, 2,000 gene-set permutations, seed 20261201) in two universes (all tested genes; microglia-intrinsic genes only); ORA (hypergeometric) on up/down lists as a secondary analysis; sample-level limma `camera` with **estimated** inter-gene correlation (the primary competitive test), `fry`, and `roast` (9,999 rotations); GSVA 1.50.0 and mean-z module scores per sample. Multiple testing is corrected within the H1-H9+AMY family and within each other family and collection.
- **TF/pathway activity:** univariate linear model (decoupleR-ULM-style) plus camera/fry on curated literature target footprints frozen in `gene_sets/`, and on Hallmark pathway footprints. CollecTRI/DoRothEA were unreachable, so SPI1, IRF3/7/8, BCL6, CEBP, MITF-specific, EPAS1-specific and individual PPAR-isoform activities were not inferred.
- **Seeds and versions:** `logs/software_versions.txt`; R session info in `logs/sessionInfo_R_03.txt` and `logs/sessionInfo_R_06.txt`; network probe in `logs/network_probe_20261201.log`.

## Required result tables (README section 14)
| Required file | Location here |
|---|---|
| complete_differential_expression.tsv | `results/differential_expression/complete_differential_expression.tsv` |
| global_pathway_enrichment.tsv | `results/global_enrichment/global_pathway_enrichment.tsv` |
| hypothesis_gene_sets.tsv | `gene_sets/hypothesis_gene_sets.tsv` (+ `_long.tsv`, `.gmt`, `FREEZE_MANIFEST.txt`) |
| hypothesis_enrichment.tsv | `results/hypothesis_enrichment/hypothesis_enrichment.tsv` |
| hypothesis_prioritization.tsv | `results/hypothesis_prioritization.tsv` |
| spp1_interaction_evidence.tsv | `results/spp1_interactome/spp1_interaction_evidence.tsv` |
| proximal_spp1_partner_expression.tsv | `results/spp1_interactome/proximal_spp1_partner_expression.tsv` |
| lipid_metabolism_modules.tsv | `results/lipid_metabolism/lipid_metabolism_modules.tsv` (+ `lipid_gene_level_detail.tsv`) |
| amyloid_handling_modules.tsv | `results/amyloid_models/amyloid_handling_modules.tsv` (+ `amyloid_model_summary.tsv`) |
| microglial_state_signatures.tsv | `results/microglial_states/microglial_state_signatures.tsv` (+ DAM component uncoupling tables) |
| transcription_factor_activity.tsv | `results/transcription_factor_activity/transcription_factor_activity.tsv` |
| published_signature_comparison.tsv | `results/literature_signatures/published_signature_comparison.tsv` |
| candidate_validation_targets.tsv | `results/candidate_validation_targets.tsv` |
| contradictory_and_negative_findings.tsv | `results/contradictory_and_negative_findings.tsv` |

Additional tables: `results/differential_expression/` (ranked list, up/down lists, PCA, correlations, QC permutation tests, VST, normalized counts, design covariates), `results/hypothesis_enrichment/camera_fry_roast_hypothesis_modules.tsv`, `results/hypothesis_enrichment/gsva_scores_per_sample.tsv`, `results/microglial_states/purity_marker_panels_*`, `results/network/shared_leading_edge_genes.tsv`, `results/network/module_overlap_jaccard_nominal_modules.tsv`, `results/network/per_animal_module_scores.tsv`, `metadata/`.

## Figures
| Figure | Content |
|---|---|
| 1 | Dataset overview: PCA, sample correlation, Spp1 knockdown, QC-vs-arm separation, carry-over panels, MA and volcano |
| S1 | Top 60 genes by p-value, VST z-scores, carry-over genes flagged |
| 2 | Global pathway landscape: all Hallmark terms plus de-duplicated GO/WikiPathways top terms, both universes |
| 3 | Hypothesis landscape: 181 frozen modules x 5 statistics, family-wise FDR marked |
| 4 | Proximal SPP1 interactome: partner expression and downstream module enrichment, documented vs hypothetical edges |
| 5 | Lipid landscape by metabolic process, plus key genes with 95% CIs |
| 6 | Amyloid-handling Models A-G, kept separate |
| 7 | Published microglial signature comparison (marker reconstructions) |
| 8 | Integrated working model, RNA-supported vs inferred steps distinguished |

## Reproduction
```bash
cd spp1_mechanistic_analysis
python3 scripts/01_freeze_gene_sets.py          # gene_sets/ (frozen; re-running reproduces the same SHA256)
python3 scripts/02_dataset_assessment.py        # metadata/, QC, purity, PCA
Rscript  scripts/03_differential_expression.R   # DESeq2 + edgeR + limma + sensitivity
Rscript  scripts/04a_build_GO_hallmark_sets.R
python3  scripts/04b_build_wikipathways_sets.py <path-to-wikipathways-database-checkout>
python3  scripts/05_preranked_gsea_ora.py       # ~8 min
Rscript  scripts/06_camera_fry_roast_gsva.R
python3  scripts/07_consolidate_enrichment.py
python3  scripts/08_domain_analyses.py
python3  scripts/08b_per_animal_heterogeneity.py
python3  scripts/10_prioritization_tables.py
python3  scripts/09_figures.py                  # Figures 1-8 + S1
```
Requirements: R 4.3 with DESeq2, limma, edgeR, GSVA, GO.db, org.Hs.eg.db (Ubuntu `r-bioc-*` packages); Python 3.13 with pandas, numpy, scipy, statsmodels, matplotlib, gseapy. Exact versions in `logs/software_versions.txt`.

## Interpretation rules applied
Enrichment is not activation; transcript abundance is not protein, phosphorylation, lipid level or flux; co-expression is not physical interaction; bulk expression is not cell-state abundance; reduced plaque staining is not increased clearance. Modules are kept separate rather than collapsed (engulfment vs trafficking vs degradation vs recycling; synthesis vs storage vs mobilisation vs efflux; activating vs inhibitory vs target-footprint components). Negative and contradictory findings are reported in `results/contradictory_and_negative_findings.tsv` and in the final report.
