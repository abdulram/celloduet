# Decisions log

- 2026-12-09 | Use GEO processed filtered matrices (no re-alignment) | GEO provides Cell Ranger filtered counts for all 25 libraries.
- 2026-12-09 | Donor IDs = paper ST1 IDs (NCI n / AD n) | GEO hippocampus titles share ST1 numbering; GEO cortex titles are renumbered, so they are linked by library code (e.g. O3_O3C ↔ 03_03_C). This reproduces the ST1 cortex subset exactly.
- 2026-12-09 | Batch = library-code prefix (01–05, H2004), **inferred** | The paper uses a batch covariate but doesn't publish it; 05 and H2004 are AD-only (partial confounding, to be revisited in Phase 2).
- 2026-12-09 | Python env = venv + pip (`env/requirements.txt`) | conda binary install was blocked in this session; R toolchain pending (see notes/00).
- 2026-12-09 | R toolchain via micromamba (conda-forge + bioconda), `env/environment-r.yml` | user chose option A.
- 2026-12-09 | QC = paper thresholds: 200 ≤ genes ≤ 5000, mito ≤ 5% | Paper Reporting Summary (MOESM1, "Data exclusions").
- 2026-12-09 | Doublets: scrublet per library (paper used DoubletFinder) | Same principle (simulated doublets); available in Python.
- 2026-12-09 | No SoupX | Needs raw droplet matrices, which GEO doesn't provide. Ambient RNA handled by off-target scoring in the myeloid subset; DecontX is an option if contamination is substantial.
- 2026-12-09 | **Batch prefix probably ≠ processing batch** | Reporting Summary: "equal representation of control and AD samples were ensured in each batch", which contradicts AD-only prefixes 05/H2004. Batch is used only in sensitivity models, not as a primary covariate.
- 2026-12-09 | Integration: Harmony on library (gsm), 3000 HVG (seurat flavour, batch-aware), 40 PCs, Leiden res 1.0 | standard; library effects are expected to dominate in low-UMI snRNA.
- 2026-12-09 | Scrublet fallback for GSM4982088/099/104 (automatic threshold 0.63, 0.73 and none) | Their auto-threshold failed (0 doublets called vs ~10% elsewhere); median of the other 22 thresholds is applied instead.
- 2026-12-09 | Immune subset = global clusters 10, 6, 19, 20 | See results/tables/01_global_cluster_panel_scores.tsv. 19/20 are carried forward and judged by within-subset off-target scores.
- 2026-12-09 | Subcluster calls per notes/01_annotation.md; off-target rule = ≥2 genes of one off-target panel | Absolute rule (no percentile), so the flag rate is interpretable.
- 2026-12-09 | Pseudobulk inclusion threshold N = 10 nuclei (README default) | Hpc BAM: 7 AD / 7 NCI pass; Hpc microglia: all 17.
- 2026-12-09 | BAM substates (LYVE1⁺ vs MHC-II⁺) not split | Median 3–5 nuclei per sample.
