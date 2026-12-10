#!/bin/bash
# SUPERSEDED 2026-12-10 (D15): the null splits use donor-level limma (scripts/phase2/g4_nullsplit_diagnostics.R, method D,
# 200 splits run in the cloud container) and the 1,000 CPS permutations are run in the cloud container. Kept for the record.
# G4 calibration on ACCRE (checker v1 §3 FPR 1 + G4 donor-structure check).
# Submit from the repository root after copying the pseudobulk folder (PB_DIR):
#   sbatch --array=0-19  --export=ALL,MODE=nullsplit,NPER=10 scripts/phase2/accre/g4_calibration_array.slurm   # 200 null splits
#   sbatch --array=0-99  --export=ALL,MODE=cpsperm,NPER=10   scripts/phase2/accre/g4_calibration_array.slurm   # 1,000 CPS permutations
# Then: Rscript scripts/phase2/summarise_g4_calibration.R results/phase2/g4_calibration
#SBATCH --job-name=g4cal
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH --output=logs/g4cal_%A_%a.out
set -euo pipefail
# >>> EDIT: load R 4.3.x with edgeR, limma, variancePartition 1.32.x, BiocParallel <<<
# (ACCRE module names are not known to us; use your module/conda/renv setup here.)
# module load ...
PB_DIR=${PB_DIR:-data/seaad_pvm_pb}
OUT=results/phase2/g4_calibration
mkdir -p "$OUT" logs
FIRST=$(( SLURM_ARRAY_TASK_ID * NPER + 1 ))
Rscript scripts/phase2/g4_calibration.R "$PB_DIR" "$MODE" "$FIRST" "$NPER" \
  "$OUT/${MODE}_$(printf %04d $FIRST).csv" "$SLURM_CPUS_PER_TASK"
