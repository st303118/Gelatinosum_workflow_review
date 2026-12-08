#!/bin/bash
# One native pooled FR invocation after a successful cleanup milestone and
# same-allocation native cleanup/restart smoke. Arguments bind a reviewed
# readiness file; append --resume --previous-job JOBID only after actual TIMEOUT.
# Not submitted by this script and no fallback jobs are created here.
#SBATCH --job-name=gel_FR_native_02
#SBATCH --account=grp_atwfv
#SBATCH --partition=public
#SBATCH --qos=public
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=384G
#SBATCH --time=7-00:00:00
#SBATCH --export=ALL
#SBATCH --no-requeue
#SBATCH --chdir=/home/stiwar30/Gelatinosum_RNASeq_archive_20261029/history/file_quota_cleanup_20261103
#SBATCH --output=/home/stiwar30/Gelatinosum_RNASeq_archive_20261029/history/file_quota_cleanup_20261103/native_standard_fr_v6_%j.out
#SBATCH --error=/home/stiwar30/Gelatinosum_RNASeq_archive_20261029/history/file_quota_cleanup_20261103/native_standard_fr_v6_%j.err
set -euo pipefail
TASK_ROOT=/scratch/stiwar30/Gelatinosum_RNASeq_fresh_20261028
WRAPPER=/home/stiwar30/Gelatinosum_RNASeq_archive_20261029/history/file_quota_cleanup_20261103/scripts/native_standard_fr_v6_20261104.py
"$TASK_ROOT/envs/qc-20261028/bin/python" - "$WRAPPER" <<'PY'
from pathlib import Path
import hashlib, sys
if hashlib.sha256(Path(sys.argv[1]).read_bytes()).hexdigest() != 'f88d6526c0aa46a8ed8fe65ec1b4eb590ab2c911f78cc38680cdde7e465370b2':
    raise SystemExit('Exact reviewed native wrapper source is required')
PY
exec "$TASK_ROOT/envs/qc-20261028/bin/python" "$WRAPPER" "$@"
