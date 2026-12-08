from pathlib import Path
import os,sys,json,hashlib,subprocess
p=json.load(open(sys.argv[1]));mode=sys.argv[2];i=0 if mode=='pilot' else 1+int(os.environ['SLURM_ARRAY_TASK_ID']);s=p['samples'][i];out=Path(p['run_root'])/s['sample_id'];out.mkdir(parents=True,exist_ok=False)
sha=lambda f:hashlib.sha256(Path(f).read_bytes()).hexdigest()
refs={}
for n,r in s['files'].items():
 q=Path(r['path']);st=q.stat();assert st.st_size==r['bytes'] and st.st_mtime_ns==r['mtime_ns'],str(q);refs[n]=dict(path=str(q),sha256=sha(q),bytes=st.st_size,mtime_ns=st.st_mtime_ns)
(out/'input_preflight.json').write_text(json.dumps(dict(sample_id=s['sample_id'],job_id=os.environ['SLURM_JOB_ID'],files=refs),indent=2)+'\n')
cp=subprocess.run(['env','OMP_NUM_THREADS=1','OPENBLAS_NUM_THREADS=1','MKL_NUM_THREADS=1',p['Rscript'],'--vanilla',p['sample_worker'],sys.argv[1],s['sample_id'],str(out)])
if cp.returncode:raise SystemExit(cp.returncode)
for n,r in refs.items():
 st=Path(r['path']).stat();assert st.st_size==r['bytes'] and st.st_mtime_ns==r['mtime_ns'],r['path']
files={q.name:dict(path=str(q),bytes=q.stat().st_size,sha256=sha(q)) for q in out.iterdir() if q.is_file()}
(out/'artifact_manifest.json').write_text(json.dumps(dict(status='passed',job_id=os.environ['SLURM_JOB_ID'],sample_id=s['sample_id'],files=files),indent=2)+'\n')
print(json.dumps(dict(status='passed',sample=s['sample_id'],files=len(files))))
