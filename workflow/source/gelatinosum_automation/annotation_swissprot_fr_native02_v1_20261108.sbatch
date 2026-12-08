#!/bin/bash
#SBATCH --job-name=gel_FR_annotation_swissprot_native02
#SBATCH --account=grp_atwfv
#SBATCH --partition=public
#SBATCH --qos=public
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --time=1-00:00:00
#SBATCH --output=/home/stiwar30/Gelatinosum_RNASeq_archive_20261029/history/native_fr02_completion_20261108/logs/annotation_swissprot_fr_native02_%A_%a.out
#SBATCH --error=/home/stiwar30/Gelatinosum_RNASeq_archive_20261029/history/native_fr02_completion_20261108/logs/annotation_swissprot_fr_native02_%A_%a.err
#SBATCH --array=0-31%2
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
export PATH=/scratch/stiwar30/Gelatinosum_RNASeq_fresh_20261028/envs/assessment-20261029/bin:$PATH
/scratch/stiwar30/Gelatinosum_RNASeq_fresh_20261028/envs/qc-20261028/bin/python /home/stiwar30/Gelatinosum_RNASeq_archive_20261029/history/native_fr02_completion_20261108/scripts/annotation_evidence_fr_native02_v1_20261108.py search swissprot "$SLURM_ARRAY_TASK_ID"
