#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=1-00:00:00
#SBATCH --partition=public
#SBATCH --qos=public
#SBATCH --account=grp_atwfv
#SBATCH --no-requeue
set -euo pipefail
export BASH_ENV=/usr/share/lmod/lmod/init/bash
export PYTHONDONTWRITEBYTECODE=1
/scratch/stiwar30/Gelatinosum_RNASeq_fresh_20261028/envs/qc-20261028/bin/python -B /home/stiwar30/Gelatinosum_RNASeq_archive_20261029/history/host_quant_pilot_recovery_v7_20261122/scripts/fragment_quantification_v7_20261122.py "${HOST_QUANT_PLAN:?}" "${HOST_QUANT_PLAN_SHA256:?}" quantify --task "${SLURM_ARRAY_TASK_ID}"
