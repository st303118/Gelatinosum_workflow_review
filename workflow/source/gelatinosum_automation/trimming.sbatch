#!/bin/bash
#SBATCH --job-name=gel_trim_qc
#SBATCH --account=grp_atwfv
#SBATCH --partition=htc
#SBATCH --qos=public
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=/scratch/stiwar30/Gelatinosum_RNASeq_fresh_20261028/logs/trim_%j.out
#SBATCH --error=/scratch/stiwar30/Gelatinosum_RNASeq_fresh_20261028/logs/trim_%j.err
set -euo pipefail
TASK_ROOT=/scratch/stiwar30/Gelatinosum_RNASeq_fresh_20261028
TASK_ENV="$TASK_ROOT/envs/qc-20261028"
export PATH="$TASK_ENV/bin:$PATH"
export JAVA_HOME="$TASK_ENV"
unset JAVA_CMD
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
"$TASK_ENV/bin/python" "$TASK_ROOT/scripts/run_trimming.py" \
  --plan "$TASK_ROOT/metadata/trimming_plan.v1.json" \
  --run-dir "$TASK_ROOT/runs/trimming_01"
