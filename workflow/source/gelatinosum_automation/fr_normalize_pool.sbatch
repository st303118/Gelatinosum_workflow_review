#!/bin/bash
#SBATCH --job-name=gel_fr_norm_pool
#SBATCH --account=grp_atwfv
#SBATCH --partition=public
#SBATCH --qos=public
#SBATCH --cpus-per-task=64
#SBATCH --mem=384G
#SBATCH --time=1-00:00:00
#SBATCH --export=ALL
#SBATCH --output=/scratch/stiwar30/Gelatinosum_RNASeq_fresh_20261028/logs/fr_norm_pool_%j.out
#SBATCH --error=/scratch/stiwar30/Gelatinosum_RNASeq_fresh_20261028/logs/fr_norm_pool_%j.err
set -euo pipefail
TASK_ROOT=/scratch/stiwar30/Gelatinosum_RNASeq_fresh_20261028
TASK_ENV="$TASK_ROOT/envs/trinity-2.15.2"
export PATH="$TASK_ENV/bin/trinity-plugins/BIN:$TASK_ENV/bin:$PATH"
unset JAVA_HOME JAVA_CMD
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK"
export TMPDIR="$TASK_ROOT/work/fr_norm_pool_tmp_${SLURM_JOB_ID}"
mkdir -p "$TMPDIR"
"$TASK_ROOT/envs/qc-20261028/bin/python" "$TASK_ROOT/scripts/fr_normalization.py" pool
