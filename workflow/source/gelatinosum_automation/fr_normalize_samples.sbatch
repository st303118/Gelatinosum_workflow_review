#!/bin/bash
#SBATCH --job-name=gel_fr_norm_sample
#SBATCH --account=grp_atwfv
#SBATCH --partition=public
#SBATCH --qos=public
#SBATCH --array=0-11%3
#SBATCH --cpus-per-task=8
#SBATCH --mem=96G
#SBATCH --time=12:00:00
#SBATCH --export=ALL
#SBATCH --output=/scratch/stiwar30/Gelatinosum_RNASeq_fresh_20261028/logs/fr_norm_samples_%A_%a.out
#SBATCH --error=/scratch/stiwar30/Gelatinosum_RNASeq_fresh_20261028/logs/fr_norm_samples_%A_%a.err
set -euo pipefail
TASK_ROOT=/scratch/stiwar30/Gelatinosum_RNASeq_fresh_20261028
TASK_ENV="$TASK_ROOT/envs/trinity-2.15.2"
export PATH="$TASK_ENV/bin/trinity-plugins/BIN:$TASK_ENV/bin:$PATH"
unset JAVA_HOME JAVA_CMD
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK"
export TMPDIR="$TASK_ROOT/work/fr_norm_tmp_${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}"
mkdir -p "$TMPDIR"
"$TASK_ROOT/envs/qc-20261028/bin/python" "$TASK_ROOT/scripts/fr_normalization.py" sample --index "$SLURM_ARRAY_TASK_ID"
