# Context for the SPP1 mechanistic analysis

Written by the previous Claude Code session that analysed these data, 2026-12-01. It covers facts confirmed by the user, where the data live, what was already found, and environment limits. **Verify everything here against the files; do not take it on trust.**

## The dataset this brief refers to
Sorted-cell bulk RNA-seq, facility run **55ZS67**, in `sorted_glia_55ZS67/` of this repository.

| Item | Value | Source |
|---|---|---|
| Species / model | Mouse, **5xFAD**, all animals | User-confirmed |
| Sex | All male | Xist ≈ 0 and chrY genes expressed in every library |
| Age at harvest | 8 months | User-confirmed |
| Intervention | **L2-siRNA** (Spp1-targeting vs non-targeting control), 15 nmol, single ICV injection at 6 months, so harvest was 2 months post-injection | User-confirmed |
| Tissue / prep | Whole brain, warm enzymatic dissociation; **CD11b+ MACS** (the microglia fraction); then ACSA-2+ MACS from the CD11b-depleted flow-through | User-confirmed |
| Replicates | 3 mice per arm. The CD11b+ and ACSA-2+ libraries with the same replicate number come from the **same mouse** (6 mice, 12 libraries) | User-confirmed |
| Libraries | `rerun_*`: re-sequenced after poor RNA in a first attempt; ~19.9 M reads each | Facility names, mapping stats |
| Batch | No batch information beyond the above | — |

**The principal dataset for this brief is the 6 CD11b+ libraries (samples 55ZS67_1–3 NTC, 4–6 Spp1).** n = 3 vs 3: the smallest exact permutation p is 0.1, and DESeq2 p-values lean heavily on the dispersion prior. The ACSA-2+ fraction (samples 7–12) is about 55% oligodendrocyte, 35% astrocyte and 6% ependymal RNA. It is useful for cross-fraction and paired-animal questions, not as a microglia dataset.

### Files
- `sorted_glia_55ZS67/data/55ZS67-expression-matrix.tsv.gz`: facility counts **and** CPM per gene (gene_id, gene_name, gene_biotype, then `<sample>_count` / `<sample>_cpm`). Counts are fractional for multimappers; round them for DESeq2. Contains 92 ERCC rows with essentially zero reads; drop them.
- `sorted_glia_55ZS67/data/55ZS67-mapping-stats-reads.csv` and the biotype summaries: facility QC.
- `sorted_glia_55ZS67/tables/sample_sheet.tsv`: sample → treatment, fraction, replicate.
- `sorted_glia_55ZS67/data/reference/brain_pseudobulk_cp10k.csv.gz`: brain cell-class reference built from CELLxGENE Census (15 classes, including BAM, monocyte and neutrophil).
- `sorted_glia_55ZS67/data/h.all.v7.0.symbols.gmt` (MSigDB Hallmark, human symbols) and `modules.gmt` (curated microglia/astrocyte state modules).
- Gene IDs are Ensembl mouse (ENSMUSG); the annotation version is not stated by the facility (record this as a limitation).
- **Human APP/PSEN1 transgene reads cannot be counted**: the reference is mouse-only. Genotype comes from lab records.

### Companion dataset (same treatment regimen)
Dura bulk RNA-seq, run **VT3YXB**: `data/VT3YXB-expression-matrix.tsv`; analysis in `composition_confounding_analysis/`. Groups: WT + NTC, 5xFAD + NTC, 5xFAD + Spp1 siRNA; n = 6 each (3F/3M); same 15 nmol ICV at 6 months, harvest at 8 months. In that run, genotype is confounded with library processing. Use it only for cross-tissue context.

## What earlier analyses found (CD11b+), so you can check rather than rediscover
Main outputs: `sorted_glia_55ZS67/EXECUTIVE_SUMMARY.md`, `sorted_glia_55ZS67/14_pathway_links/REPORT.md`, `sorted_glia_55ZS67/15_acsa2_lineage/REPORT.md`, `publication_figures/`.
- **Purity.** 96–99% microglial RNA. SPP1 sorts carry slightly more non-microglial RNA than NTC sorts, with complete separation:
  - astrocyte markers 1.5% vs 0.95%;
  - BAM 1.8% vs 0.35%;
  - endothelial ~1.3% vs 0.7%.
  - About 60% of the 116 CD11b genes at padj < 0.1 are this carry-over (Gpr37l1, Atp1a2, Plp1, Pf4, Mrc1, Col3a1…).
  - `sorted_glia_55ZS67/tables/CD11b_microglia_intrinsic_genes.tsv` flags microglia-intrinsic genes: those whose measured carry-over cannot shift them by more than about 5%.
- **Library quality differs by arm.** SPP1 CD11b libraries have more unmapped reads (4.1% vs 2.8%) and fewer assigned (51% vs 60%). About 20% of DE hits are pseudogenes or unnamed loci that track this axis.
- **Knockdown.** Spp1 −43% (log2FC −0.81, padj 2e-7, the #1 gene genome-wide); robust to leave-one-out and to covariates. Core DAM genes are flat (Cst7, Itgax, Trem2, Tyrobp), as are homeostatic genes (P2ry12, Tmem119, Cx3cr1, Sall1).
- **Lipid-associated arm down.** Gpnmb −40%, Ch25h −29% (padj 0.013), Apoe −22%, Fabp5 −19%, Igf1 −16%. SREBP2 targets lean down (Insig1, Hmgcr, Ldlr, Cyp51); no single one survives correction.
- **Interferon.** No change in microglia.
- **Stress signature.** A glucocorticoid/stress signature (Fkbp5, Tsc22d3, Sgk1) appears in both fractions, driven mostly by SPP1 mouse 2.
- **Dissociation.** Ex vivo immediate-early genes are high in both arms (Fos, Ccl3/4) but not different between them.
- **Prior camera tests.** Earlier tests on the gene sets in `composition_confounding_analysis/tables/spp1_pathway_sets_long.tsv` and `data/modules.gmt` were seen *before* this brief. Any module that overlaps them is therefore not blind. Freeze the H1–H9 sets from the brief and the literature, and label overlaps honestly.

## Environment limits found in this cloud container (re-check; they may have changed)
- **Network.** These hosts were blocked through the session's proxy: Bioconductor, CRAN, NCBI, Ensembl, Enrichr, PANTHER, GO, Reactome, STRING, g:Profiler, QIAGEN, Galaxy mirrors and the anaconda.org API.
- **Reachable:** PyPI, apt (run `apt-get update` first), GitHub raw and `git clone`, `conda.anaconda.org` channel files, and the CELLxGENE S3 bucket.
- **Online databases.** GO/Reactome/KEGG/WikiPathways and CollecTRI/DoRothEA regulons (OmniPath) may need to come from PyPI packages that bundle them, or from GitHub mirrors, or be recorded as "could not be performed". Do not substitute an unverified source silently.
- **Do not load third-party serialized R data files** (e.g. an `.rda` from an arbitrary GitHub repo). An earlier attempt was blocked by the session safety policy.
- **R.** R and DESeq2 were installed with apt in an earlier container but are gone after container resets. Re-install with `apt-get update && apt-get install -y --no-install-recommends r-base r-bioc-deseq2 r-bioc-limma r-bioc-edger` (check package names). Alternatively use PyDESeq2 (`pip install pydeseq2==0.5.4`), which works and supports control-gene size factors.
- **Python packages.** If imports fail, install with `python3 -m pip install matplotlib pandas scipy statsmodels networkx`.
- **Disk.** The container is ephemeral: commit and push results as you go.

## Git
- Work on the branch this session starts on and push there.
- End commit messages with the attribution lines the system provides.
- Write all new outputs under `spp1_mechanistic_analysis/`. Do not modify source files elsewhere in the repo.
