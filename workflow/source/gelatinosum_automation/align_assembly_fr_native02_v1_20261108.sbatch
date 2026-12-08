#!/bin/bash
#SBATCH --job-name=gel_FR_align_native02
#SBATCH --account=grp_atwfv
#SBATCH --partition=public
#SBATCH --qos=public
#SBATCH --nodes=1
#SBATCH --cpus-per-task=20
#SBATCH --mem=64G
#SBATCH --time=1-12:00:00
#SBATCH --output=/home/stiwar30/Gelatinosum_RNASeq_archive_20261029/history/native_fr02_completion_20261108/logs/align_assembly_fr_native02_%A_%a.out
#SBATCH --error=/home/stiwar30/Gelatinosum_RNASeq_archive_20261029/history/native_fr02_completion_20261108/logs/align_assembly_fr_native02_%A_%a.err
#SBATCH --array=0-11%3
#SBATCH --no-requeue
set -euo pipefail
: "${NATIVE02_DOWNSTREAM_PLAN:?Exact downstream plan path is required}"
: "${NATIVE02_DOWNSTREAM_PLAN_SHA256:?Exact downstream plan SHA256 is required}"
NATIVE02_EXECUTION_LEDGER=/home/stiwar30/Gelatinosum_RNASeq_archive_20261029/history/native_fr02_completion_20261108/inputs/downstream_execution.v1.json
read -r NATIVE02_EXECUTION_LEDGER_SHA256 < /home/stiwar30/Gelatinosum_RNASeq_archive_20261029/history/native_fr02_completion_20261108/inputs/downstream_execution.v1.json.sha256
[[ "$NATIVE02_EXECUTION_LEDGER_SHA256" =~ ^[0-9a-f]{64}$ ]]
export NATIVE02_EXECUTION_LEDGER NATIVE02_EXECUTION_LEDGER_SHA256
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
/scratch/stiwar30/Gelatinosum_RNASeq_fresh_20261028/envs/qc-20261028/bin/python /home/stiwar30/Gelatinosum_RNASeq_archive_20261029/history/native_fr02_completion_20261108/scripts/postassembly_qc_fr_native02_v1_20261108.py align --task "$SLURM_ARRAY_TASK_ID"
