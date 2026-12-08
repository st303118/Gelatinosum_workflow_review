#!/bin/bash
#SBATCH --job-name=gel_FR02_recovery_interproscan
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --time=4-00:00:00
#SBATCH --partition=public
#SBATCH --qos=public
#SBATCH --account=grp_atwfv
#SBATCH --no-requeue
#SBATCH --output=/home/stiwar30/Gelatinosum_RNASeq_archive_20261029/history/functional_annotation_fr02_recovery_20261109/logs/interproscan_%A_%a.out
#SBATCH --error=/home/stiwar30/Gelatinosum_RNASeq_archive_20261029/history/functional_annotation_fr02_recovery_20261109/logs/interproscan_%A_%a.err
#SBATCH --array=0-31%2
set -euo pipefail
umask 027
export BASH_ENV=/usr/share/lmod/lmod/init/bash
: "${FUNCTIONAL_ANNOTATION_PLAN:?}"
: "${FUNCTIONAL_ANNOTATION_PLAN_SHA256:?}"
exec /scratch/stiwar30/Gelatinosum_RNASeq_fresh_20261028/envs/qc-20261028/bin/python - <<'BOOTSTRAP_PY'
import hashlib,json,os,re,stat,sys
from pathlib import Path
H=Path('/home/stiwar30/Gelatinosum_RNASeq_archive_20261029/history/functional_annotation_fr02_recovery_20261109');R=Path('/scratch/stiwar30/Gelatinosum_RNASeq_fresh_20261028')
def need(ok,m):
 if not ok:raise RuntimeError(m)
def read(p,limit=16000000):
 p=Path(p);need(p.is_absolute() and '..' not in p.parts,'Canonical absolute path required')
 for q in (p,*p.parents):need(not q.is_symlink(),'Bootstrap symlink refused')
 s=p.stat();need(stat.S_ISREG(s.st_mode) and s.st_size<=limit,'Bounded regular metadata required')
 before=(s.st_ino,s.st_mode,s.st_size,s.st_mtime_ns)
 fd=os.open(p,os.O_RDONLY|os.O_NOFOLLOW)
 with os.fdopen(fd,'rb') as f:
  opened=os.fstat(f.fileno());need((opened.st_ino,opened.st_mode,opened.st_size,opened.st_mtime_ns)==before,'Bootstrap opened identity changed')
  raw=f.read(limit+1);need(len(raw)<=limit,'Bootstrap read bound exceeded')
  opened=os.fstat(f.fileno());need((opened.st_ino,opened.st_mode,opened.st_size,opened.st_mtime_ns)==before,'Bootstrap open file changed')
 for q in (p,*p.parents):need(not q.is_symlink(),'Bootstrap path changed to symlink')
 after=p.stat();need((after.st_ino,after.st_mode,after.st_size,after.st_mtime_ns)==before,'Bootstrap metadata changed');return raw
def hashed(p,expected):
 raw=read(p);need(hashlib.sha256(raw).hexdigest()==expected,'Bootstrap checksum differs: '+str(p));return raw
need(os.getuid()==1907640,'Wrong owner')
p=Path(os.environ['FUNCTIONAL_ANNOTATION_PLAN']);digest=os.environ['FUNCTIONAL_ANNOTATION_PLAN_SHA256']
need(p==H/'inputs/functional_annotation.plan.v1.json' and re.fullmatch('[0-9a-f]{64}',digest),'Wrong plan binding')
plan=json.loads(hashed(p,digest));role='interproscan'
ledger_path=Path('/home/stiwar30/Gelatinosum_RNASeq_archive_20261029/history/functional_annotation_fr02_recovery_20261109/inputs/functional_annotation.execution.v1.json')
sidecar=read(Path('/home/stiwar30/Gelatinosum_RNASeq_archive_20261029/history/functional_annotation_fr02_recovery_20261109/inputs/functional_annotation.execution.v1.json.sha256')).decode()
need(re.fullmatch('[0-9a-f]{64}\n',sidecar),'Invalid ledger checksum')
ledger=json.loads(hashed(ledger_path,sidecar.strip()))
need(ledger.get('schema')=='functional_annotation_fr02_execution_v1' and ledger.get('status')=='registered_held' and ledger.get('plan')=={'path':str(p),'sha256':digest},'Wrong registered graph')
need(ledger.get('sources')==plan.get('sources'),'Runtime source bundle differs')
specs=[s for s in plan['graph'] if s['role']==role];need(len(specs)==1,'Wrong role');s=specs[0]
job=os.environ.get('SLURM_ARRAY_JOB_ID') if s['array'] else os.environ.get('SLURM_JOB_ID')
need(job==ledger['jobs'].get(role),'Wrong actual scheduler allocation')
worker=H/'scripts/functional_annotation_fr02_worker_v2_recovery_20261109.py';matches=[x for x in plan['sources'] if x['path']==str(worker)]
need(len(matches)==1,'Worker not uniquely bound');hashed(worker,matches[0]['sha256'])
wrapper=H/'scripts'/s['script'];matches=[x for x in plan['sources'] if x['path']==str(wrapper)]
need(len(matches)==1,'Wrapper not uniquely bound');hashed(wrapper,matches[0]['sha256'])
need(os.environ.get('BASH_ENV')=='/usr/share/lmod/lmod/init/bash','BASH_ENV differs')
argv=[str(R/'envs/qc-20261028/bin/python'),str(worker),str(p),digest,role]
if s['array'] is not None:
 task=os.environ.get('SLURM_ARRAY_TASK_ID','');need(re.fullmatch('[0-9]+',task),'Missing array task')
 begin,end=s['array'].split('%')[0].split('-');need(int(begin)<=int(task)<=int(end),'Array task outside plan');argv+=['--task',task]
os.execv(argv[0],argv)

BOOTSTRAP_PY
