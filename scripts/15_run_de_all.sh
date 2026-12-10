#!/usr/bin/env bash
# Phase 2 driver: primary DE, covariate/layer sensitivity, DESeq2, MAST, leave-one-donor-out (hippocampus).
set -euo pipefail
cd "$(dirname "$0")/.."
export MAMBA_ROOT_PREFIX=${MAMBA_ROOT_PREFIX:-/opt/mm/root}; MM=${MM:-/opt/mm/micromamba}
R() { "$MM" run -n celloduet-r Rscript "$@"; }
.venv/bin/python -I -W ignore scripts/10_pseudobulk.py > /dev/null
R scripts/11_de.R decontX base 10                     # PRIMARY
R scripts/11_de.R decontX batch 10 &                  # sensitivity: inferred batch
R scripts/11_de.R decontX contam 10 &                 # sensitivity: DecontX contamination covariate
R scripts/11_de.R decontX ambient 10 &                # sensitivity: glial ambient covariate
R scripts/11_de.R counts base 10 &                    # sensitivity: no DecontX
DE_MIN_COUNT=10 R scripts/11_de.R decontX base 10 &  # sensitivity: edgeR default gene filter
R scripts/14_deseq2.R &                               # sensitivity: DESeq2
wait
.venv/bin/python -I -W ignore scripts/12_mast_export.py
R scripts/13_mast.R &                                 # sensitivity: paper's MAST
# leave-one-donor-out, hippocampus only
.venv/bin/python -I -c "import pandas as pd; print('\n'.join(sorted(pd.read_csv('data/processed/sample_metadata.tsv',sep='\t').donor.unique())))" | \
  xargs -P 3 -I{} "$MM" run -n celloduet-r Rscript scripts/11_de.R decontX base 10 "{}" hpconly > /dev/null
wait
