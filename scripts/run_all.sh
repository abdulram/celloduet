#!/usr/bin/env bash
# End-to-end driver for the whole project, in numbered order. Assumes env/ environments are installed (.venv; micromamba env celloduet-r).
# SEA-AD streaming (30) transfers ~33 GB (user-approved); set SKIP_SEAAD_DOWNLOAD=1 to reuse data/raw/seaad/immune.
set -euo pipefail
cd "$(dirname "$0")/.."
export MAMBA_ROOT_PREFIX=${MAMBA_ROOT_PREFIX:-/opt/mm/root}; MM=${MM:-/opt/mm/micromamba}
PY() { .venv/bin/python -I -W ignore "$@"; }
R() { "$MM" run -n celloduet-r Rscript "$@"; }
# Phase 0-1: data, QC, myeloid annotation, DecontX
PY scripts/01_download.py; PY scripts/02_metadata.py; PY scripts/03_load.py; PY scripts/04_qc.py
PY scripts/05_myeloid.py --review-global; PY scripts/05_myeloid.py --subset; PY scripts/05_myeloid.py --annotate
PY scripts/06_annotation_figs.py; PY scripts/07_decontx_export.py; bash scripts/08_decontx_parallel.sh; PY scripts/09_decontx_import.py
# Phase 2: DE + sensitivities (15 runs 10_pseudobulk, 11, 12-14, LODO)
bash scripts/15_run_de_all.sh; PY scripts/16_de_summary.py
# Phase 3: concordance
NPERM=500 R scripts/17_concordance_null.R; PY scripts/18_classes.py; PY scripts/19_concordance_figs.py
R scripts/20_gene_length.R; PY scripts/21_technical_axes.py
# Phase 4: pathways and signatures
R scripts/22_gsea.R; R scripts/23_ora.R; PY scripts/24_decoupler.py; PY scripts/25_stress_vs_pmi.py; R scripts/26_signatures.R; PY scripts/27_pathway_figs.py
# Phase 5: non-myeloid DE, global stress axis, communication
PY scripts/40_global_pseudobulk.py; R scripts/41_de_global.R; R scripts/42_global_hallmark.R; PY scripts/43_donor_stress_score.py
R scripts/11_de.R decontX stress 10; R scripts/44_stress_adjusted_gsea.R; PY scripts/45_liana.py; PY scripts/46_phase5_figs.py
# Phase 6: region / progression
R scripts/50_region_models.R; PY scripts/51_progression.py
# Phase 7: SEA-AD validation
if [ "${SKIP_SEAAD_DOWNLOAD:-0}" != "1" ]; then xargs -P 2 -I{} .venv/bin/python -I -W ignore scripts/30_seaad_stream.py "{}" < scripts/config/seaad_mtg_donor_files.txt; fi
PY scripts/31_seaad_pseudobulk.py; R scripts/32_seaad_de.R base; R scripts/32_seaad_de.R agonal
PY scripts/33_seaad_replication.py; R scripts/34_seaad_gsea.R; PY scripts/35_seaad_identity.py; PY scripts/36_replication_figs.py
# Phase 8 inputs: axes, divergent genes, BAM identity (+ BAM-strict sensitivity)
PY scripts/52_axes.py; PY scripts/53_divergent_donor_plots.py; PY scripts/54_bam_identity.py
BAM_STRICT=1 PY scripts/10_pseudobulk.py; PB_SUBDIR=pseudobulk_bamstrict R scripts/11_de.R decontX base 10
.venv/bin/python -I scripts/60_summary_figure.py
