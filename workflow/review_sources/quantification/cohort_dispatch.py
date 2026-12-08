from pathlib import Path
import json,hashlib,subprocess,sys,os
p=json.load(open(sys.argv[1]));root=Path(p['run_root']);sha=lambda f:hashlib.sha256(Path(f).read_bytes()).hexdigest()
account=subprocess.run(['sacct','-j',','.join(p['prerequisite_jobs'].values()),'-n','-P','--format=JobID%40,State,ExitCode'],capture_output=True,text=True,timeout=25,check=True).stdout
ar={r.split('|')[0]:r.split('|')[1:] for r in account.splitlines() if r.strip()}
need=[p['prerequisite_jobs']['pilot']+suffix for suffix in ['','.batch','.extern']]+[p['prerequisite_jobs']['array']+'_'+str(i)+suffix for i in range(11) for suffix in ['','.batch','.extern']]
assert all(ar.get(n)==['COMPLETED','0:0'] for n in need),account
for s in p['samples']:
 d=root/s['sample_id'];m=json.load(open(d/'artifact_manifest.json'));assert m['status']=='passed' and m['sample_id']==s['sample_id']
 for r in m['files'].values():assert sha(r['path'])==r['sha256'],r['path']
r=subprocess.run(['env','OMP_NUM_THREADS=1','OPENBLAS_NUM_THREADS=1','MKL_NUM_THREADS=1',p['Rscript'],'--vanilla',sys.argv[2],sys.argv[1]])
if r.returncode:raise SystemExit(r.returncode)
d=root/'cohort';files={x.name:dict(path=str(x),bytes=x.stat().st_size,sha256=sha(x)) for x in d.iterdir() if x.is_file()};(d/'artifact_manifest.json').write_text(json.dumps(dict(status='passed',job_id=os.environ['SLURM_JOB_ID'],files=files),indent=2)+'\n')
