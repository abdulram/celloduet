#!/bin/bash
# G2 radius tuning on ACCRE (frozen checker v2 §5, decision D16): 2 sections x 5 radii x {real, scrambled} = 20 tasks.
# Before submitting, from the repository root on ACCRE (Python 3 with h5py, numpy, pandas, scipy, pyarrow):
#   download from GEO GSE330686: GSM9730462_WTM_{cell_feature_matrix.h5.gz,cells.parquet.gz}
#                                GSM9730464_WTF_{cell_feature_matrix.h5.gz,cells.parquet.gz}   (~110 MB)
#   for s in GSM9730462_WTM GSM9730464_WTF; do
#     python3 -I scripts/phase2/prep_xenium_for_cytosignal.py <geo_dir>/${s}_cell_feature_matrix.h5.gz \
#       <geo_dir>/${s}_cells.parquet.gz resources/orthologs_mgi/mouse_human_1to1.csv runs/radius_tuning/prep_${s#*_} 1
#   done
#   Check that prep_*/prep.log matches results/phase2/radius_tuning/prep_logs/ in the repository (same cell and gene counts).
# Submit:   sbatch --array=0-19 scripts/phase2/accre/radius_tuning_array.slurm
# Then:     Rscript scripts/phase2/score_radius_tuning.R runs/radius_tuning/out results/phase2/radius_tuning
# Smoke test here (2,000 permutations, 4 cores): 7-8 min and 6.6 GB peak per run; 1e5 permutations will take
# considerably longer, so the time limit is generous. Increase --mem if a task is killed for memory.
#SBATCH --job-name=cs_radius
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=24:00:00
#SBATCH --output=logs/cs_radius_%A_%a.out
set -euo pipefail
# >>> EDIT: load R 4.3.x with cytosignal 0.5.1 (git b2c1a3c), Matrix <<<
# module load ...
SECTIONS=(WTM WTF); RADII=(15 30 50 100 200); COORDS=(real scrambled)
i=$SLURM_ARRAY_TASK_ID
S=${SECTIONS[$(( i / 10 ))]}; R=${RADII[$(( (i % 10) / 2 ))]}; C=${COORDS[$(( i % 2 ))]}
mkdir -p runs/radius_tuning/out logs
Rscript scripts/phase2/cytosignal_radius_run.R runs/radius_tuning/prep_$S resources/lr_db_v1/cytosignal_db.rds \
  "$R" "$C" "runs/radius_tuning/out/${S}_r${R}_${C}.rds" "$SLURM_CPUS_PER_TASK" 1 1e5
