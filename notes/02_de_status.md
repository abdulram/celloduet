# Phase 2 status (in progress; design decision pending)

## Done
- DecontX (celda 1.22.0) on all 25 libraries (`scripts/07–09`, `08_decontx_parallel.sh`). Median contamination over all nuclei is 2–6% per library;
  microglia 5.8%, BAM 6.6% (median). Vascular/glial genes are removed effectively (BAM FLT1 −69%, MOBP −86%) and myeloid markers are untouched,
  **but MBP and GFAP are not removed** (96–97% retained; `results/tables/01_decontX_gene_check.tsv`).
- Ambient diagnostics (`results/tables/01_ambient_gene_diagnostics.tsv`): in BAMs, GFAP/PLP1 detection tracks library astro/oligo abundance
  (ρ = 0.64) and is higher in AD (MWU p = 0.032 / 0.007). Glial genes in BAM DE are therefore suspect. Mitigation: ambient_prone flag (paper Supp. Table 2
  markers) plus glial-ambient covariate sensitivity.
- lme4 is ABI-broken in the conda env, so the donor random effect is handled with limma duplicateCorrelation (see decisions.md).
- Primary model run (`results/tables/de/decontX_base_min10/summary.txt`), default `filterByExpr`:

| model | samples | genes | FDR<0.1 |
|---|---|---|---|
| microglia Hpc | 17 (9 AD/8 NCI) | 2,210 | 0 |
| BAM Hpc | 14 (7/7) | 363 | 5 |
| interaction Hpc | 31 | 358 | 1 |
| microglia Hpc+Ctx | 25 | 2,205 | 69 |
| BAM Hpc+Ctx | 21 | 332 | 37 |
| interaction Hpc+Ctx | 46 | 329 | 12 |

## Why so few genes
Pseudobulk library sizes (decontX): BAM median 22,944 UMI (7,422–96,271); microglia median 98,007 (9,615–1,628,013; max = AD 9).
Genes passing filterByExpr (BAM / microglia, Hpc): default 363 / 2,210; min.count = 5: 973 / 3,752; min.count = 3, min.total.count = 10: 1,872 / 5,121.

## Pending decision (user)
Gene filter / primary scope; see the chat. Sensitivity runs (batch, ambient, raw counts, DESeq2, MAST, LODO) are scripted (`scripts/15_run_de_all.sh`) but not yet run.
