# 01. Initial dataset assessment (README section 3)

Scripts: `scripts/02_dataset_assessment.py`, `scripts/03_differential_expression.R`. Tables: `metadata/`, `results/differential_expression/`, `results/microglial_states/purity_*`.

## 1. Inputs inspected
| Input | What it is | Used? |
|---|---|---|
| `sorted_glia_55ZS67/data/55ZS67-expression-matrix.tsv.gz` | Facility gene-level counts (fractional, multimapper-weighted) and CPM, 12 libraries, 78,317 genes + 92 ERCC rows | Primary input. ERCC rows dropped (at most 41 reads in any one library, 323 summed across the 12). Counts rounded for DESeq2/edgeR. |
| `sorted_glia_55ZS67/tables/sample_sheet.tsv`, `01_QC/qc_metrics.tsv`, facility mapping stats | Sample → treatment / fraction / replicate; mapping and composition QC | Used |
| Earlier outputs (`sorted_glia_55ZS67/*`, `publication_figures/`, `composition_confounding_analysis/`) | Earlier DE, purity, deconvolution, camera tests | Purity/deconvolution and the microglia-intrinsic flag re-used as context; **all statistics recomputed here** |
| FASTQ / BAM | — | **Not available.** Gene-body coverage, RNA-integrity metrics, re-quantification and human APP/PSEN1 transgene reads cannot be assessed. |
| Matched pathology (diffuse vs compact amyloid per animal) | — | **Not available.** Phenotype–expression relations cannot be tested at the animal level. |

The facility CPM column is not exactly count / column total × 10⁶ (max deviation 0.67 CPM), so CPM was computed on a slightly different denominator; all statistics here use counts.

## 2. Design (verified against files; facts not in files are user-confirmed per CONTEXT.md)
| Item | Value | Evidence |
|---|---|---|
| Species / model | Mouse, 5xFAD, all animals | User-confirmed; mouse-only reference, so genotype cannot be checked from reads |
| Sex | All male | Xist CPM ≤ 0.27 in the six CD11b libraries and ≤ 0.79 in all 12, against Ddx3y ≈ 95–130 CPM in every library |
| Age | 8 months at harvest | User-confirmed |
| Intervention | **Silencing**: Spp1-targeting L2-siRNA vs non-targeting control (NTC) siRNA, 15 nmol, single ICV injection at 6 months; 2 months to harvest | User-confirmed; consistent with a partial (−43%) decrease in Spp1 mRNA. Not a knockout, not recombinant protein. |
| Tissue / prep | Whole brain, warm enzymatic dissociation, CD11b⁺ MACS; ACSA-2⁺ MACS of the CD11b-depleted flow-through | User-confirmed |
| Principal dataset | 6 CD11b⁺ libraries: 55ZS67_1–3 NTC, 55ZS67_4–6 Spp1-siRNA | sample_sheet.tsv |
| Replicates | n = 3 mice per arm; CD11b and ACSA-2 libraries with the same replicate number are from the same mouse | User-confirmed |
| Batch | One facility run, all libraries re-sequenced ("rerun_"). No processing-day, sort-day, RNA-extraction or library-prep batch recorded | Not recorded: cannot be tested |
| Not recorded | RIN/DV200, cells sorted, RNA input, sort day, injection-to-harvest interval per animal, siRNA chemistry, injection site, per-animal plaque data | Listed as missing, not invented |

**Contrast:** Spp1-siRNA vs NTC; positive log2FC = higher in Spp1-siRNA. With 3 vs 3, the smallest exact two-sided permutation p is 0.1.

## 3. Expression data and identifiers
- Raw counts (fractional, from multimapper weighting) plus facility CPM. No normalized-only or DE-only inputs were needed.
- Gene IDs: unversioned Ensembl mouse (ENSMUSG, 11 digits). Symbols include recent MGI renames (e.g. `Gba1`, `Cgas`, `Sting1`, `Nrros`, `H4c4`), which points to Ensembl ≥ ~105 on GRCm39, but **the exact annotation release is not stated by the facility**. 22,536 rows share a symbol with another row (mostly lncRNA/pseudogene names); analysis is by Ensembl ID.
- Biotypes: 21,807 protein-coding, 32,897 lncRNA, 9,317 processed pseudogenes, others.
- 15,493 genes pass the expression filter (≥ 10 counts in ≥ 3 of 6 CD11b libraries) and form the tested universe and enrichment background.

## 4. Sample quality and technical confounding
Exact permutation over the 20 possible 3-vs-3 relabelings (`qc_metric_vs_treatment_CD11b.tsv`):

| Metric | NTC mean | Spp1 mean | Complete separation of arms |
|---|---|---|---|
| Total reads | 19.8 M | 19.6 M | no |
| % unmapped | 2.76 | 4.07 | **yes** |
| % uniquely mapped | 88.4 | 87.0 | **yes** |
| % assigned of unique | 60.0 | 51.4 | **yes** |
| Counted library size | 10.5 M | 8.8 M | **yes** |
| Genes with CPM ≥ 1 | 15,145 | 15,549 | **yes** |
| % top-20 genes | 15.7 | 15.2 | **yes** |
| % mitochondrial | 4.8 | 5.0 | no |

**Treatment is completely confounded with a library-quality axis** (more unmapped and fewer assigned reads in every Spp1 library). Whether this reflects the siRNA itself, sort yield or processing order cannot be determined without batch records. Any covariate for it is collinear with treatment: adjusting DESeq2 for % unmapped leaves 3 genes at FDR < 0.05 and removes the Spp1 result (padj 0.9999). It therefore cannot be "corrected"; it can only be flagged gene by gene.

## 5. Sample relationships
- PCA on the top 1,000 variable genes (log2 CPM): **PC1 explains 48% and separates the arms perfectly** (exact p = 0.1, the minimum possible). PC1 correlates with glial carry-over (astrocyte panel r = 0.88, oligodendrocyte 0.91, endothelial 0.88) and with % unmapped (r = 0.80). PC2 (18%) tracks % assigned (r = −0.82) and the glucocorticoid-stress panel (r = 0.72). PC3 (14%) tracks the ex vivo activation panel (r = 0.82) and BAM content (r = −0.79), not treatment.
- Pairwise Pearson correlations of log2 CPM are ≥ 0.98 for all CD11b pairs; no outlier library.

## 6. Microglial identity and contamination
- All six CD11b libraries are microglia: high P2ry12, Tmem119, Cx3cr1, Sall1, Hexb, Gpr34 and Csf1r. Neuronal (Snap25 ≈ 1 CPM) and astrocyte (Gfap ≈ 30, Aqp4 ≈ 3 CPM) RNA is very low. The earlier Census-reference deconvolution gives 95.2–98.9% microglial RNA, and the three lowest values are the three Spp1 sorts (95.2, 95.7, 95.8% vs 97.1, 98.7, 98.9%).
- **Carry-over is higher in every Spp1 sort**, with complete separation for the astrocyte (1.41×), OPC (1.32×), neuron (1.48×) and pericyte/fibroblast (1.67×) panels. Oligodendrocyte RNA is 1.9× higher on average, driven by mice 4 and 6 (Plp1 231 and 336 vs 67–117 CPM). Neutrophil RNA is high in one library only (55ZS67_6: 446 vs 23–81 CPM). BAM markers are 1.17× higher (not separated).
- Consequence: of 74 genes at FDR < 0.05, 52 are flagged as not microglia-intrinsic by the carry-over model (Gpr37l1, Atp1a2, Slc1a2, Sparcl1, Mobp, Sox10, Plp1-axis…), and 11 of the remaining 22 are pseudogenes or unnamed loci, 10 of them higher, on the library-quality axis.

## 7. Spp1 expression and knockdown
| | NTC (CPM) | Spp1-siRNA (CPM) |
|---|---|---|
| CD11b⁺ | 1,608 / 2,385 / 2,156 | 1,187 / 1,024 / 1,311 |
| ACSA-2⁺ (same mice) | 39 / 32 / 48 | 27 / 35 / 28 |

- CD11b⁺: log2FC −0.81 (−43%), lfcSE 0.12, padj 1.7 × 10⁻⁷, the top gene genome-wide. It holds after carry-over adjustment (padj 6.7 × 10⁻⁷), in leave-one-out (same sign in all six; padj < 0.05 in 4/6) and in edgeR/limma direction (FDR 0.06/0.09; these methods are more conservative at n = 3). No range overlap between arms.
- Knockdown is **partial** and measured only at the mRNA level 2 months after a single injection. SPP1 protein (secreted vs intracellular), cleavage products and the extracellular SPP1 contributed by other cells are unmeasured.
- ACSA-2⁺ Spp1 is at the level expected from microglial carry-over and is not informative about knockdown in other cells.

## 8. Analytical limitations (carried through every later section)
1. **n = 3 vs 3.** Exact permutation tests cannot go below p = 0.1. DESeq2 significance relies heavily on its dispersion prior. Gene-level FDR is a screening tool, and module-level and cross-method consistency matter more.
2. **Treatment is fully confounded with library quality and glial carry-over.** Adjustment is collinear with treatment, so these effects cannot be separated statistically. Mitigations used: a microglia-intrinsic gene flag, carry-over-adjusted DESeq2 as a sensitivity analysis (3 residual df), exclusion of contamination-sensitive genes from module scores, and contamination panels reported alongside every module.
3. **No batch information**; processing batch could coincide with arm.
4. **A glucocorticoid/stress signature is higher in two Spp1 mice (55ZS67_5 strongly, 55ZS67_6 moderately)** and is the largest-effect module in the dataset (mean log2FC +0.80); 55ZS67_6 also has a neutrophil excess (446 vs 23–81 CPM). CONTEXT.md reports the same stress signature in the ACSA-2 fraction, so it is unlikely to be microglia-specific biology.
5. Bulk CD11b⁺ RNA cannot resolve microglial sub-states, BAM vs microglia, or protein activity, phosphorylation, lipid levels or flux.
6. No per-animal pathology, so no animal-level link to the diffuse-amyloid phenotype is possible.
7. Annotation release unstated; human transgene reads not quantifiable.
8. **Database access** (see `reports/analyses_not_performed.md`): GO is from the human `org.Hs.eg.db` 3.18 Debian package, mapped by symbol; Hallmark v7.0 is the repo copy; WikiPathways mouse comes from the official GitHub repository. Reactome, KEGG (current), MSigDB mouse collections and CollecTRI/DoRothEA could not be reached. Published supplementary signature tables could not be downloaded.

**Decision:** proceed with the CD11b⁺ fraction only (n = 3 vs 3). Use DESeq2 (`~ treatment`) as primary, edgeR-QL and limma-voom as concordance checks, and carry-over-adjusted and leave-one-out fits as sensitivity analyses. All samples are retained; none is excluded.
