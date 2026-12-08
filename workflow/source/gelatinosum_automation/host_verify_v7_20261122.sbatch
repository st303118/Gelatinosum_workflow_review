#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --partition=public
#SBATCH --qos=public
#SBATCH --account=grp_atwfv
#SBATCH --no-requeue
set -euo pipefail
export BASH_ENV=/usr/share/lmod/lmod/init/bash
export PYTHONDONTWRITEBYTECODE=1
/scratch/stiwar30/Gelatinosum_RNASeq_fresh_20261028/envs/qc-20261028/bin/python -B /home/stiwar30/Gelatinosum_RNASeq_archive_20261029/history/host_quant_pilot_recovery_v7_20261122/scripts/verify_fragment_pilot_v7_20261122.py "${HOST_QUANT_PLAN:?}" "${HOST_QUANT_PLAN_SHA256:?}"
