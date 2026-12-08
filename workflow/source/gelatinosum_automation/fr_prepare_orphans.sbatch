#!/bin/bash
#SBATCH --job-name=gel_FR_orphans
#SBATCH --account=grp_atwfv
#SBATCH --partition=htc
#SBATCH --qos=public
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=/scratch/stiwar30/Gelatinosum_RNASeq_fresh_20261028/logs/fr_orphans_%j.out
#SBATCH --error=/scratch/stiwar30/Gelatinosum_RNASeq_fresh_20261028/logs/fr_orphans_%j.err
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
/scratch/stiwar30/Gelatinosum_RNASeq_fresh_20261028/envs/qc-20261028/bin/python /scratch/stiwar30/Gelatinosum_RNASeq_fresh_20261028/scripts/fr_prepare_orphans.py
