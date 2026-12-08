"""Bound metadata and durable stages for the approved calibration/quantification pilots."""
import datetime,fcntl,hashlib,importlib.util,json,os,stat,subprocess,sys
from pathlib import Path
sys.dont_write_bytecode=True
ROOT=Path('/scratch/stiwar30/Gelatinosum_RNASeq_fresh_20261028')
HOME=Path('/home/stiwar30/Gelatinosum_RNASeq_archive_20261029/history/host_quant_pilot_recovery_v3_20261122')
RUN=ROOT/'runs/host_quant_pilot_recovery_v3_20261122'
def need(x,message):
    if not x: raise RuntimeError(message)
def now(): return datetime.datetime.now(datetime.timezone.utc).isoformat()
def identity(p):
    s=Path(p).stat();return dict(inode=s.st_ino,size=s.st_size,mtime_ns=s.st_mtime_ns,mode=s.st_mode)
def sha(p):
    before=identity(p);h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(4*1024**2),b''): h.update(b)
    need(identity(p)==before,'Changed while hashing '+str(p));return h.hexdigest()
def ref(p): return dict(path=str(p),sha256=sha(p))
def bound(r):
    p=Path(r['path']);need(p.is_absolute() and '..' not in p.parts,'Noncanonical input')
    need(not any(x.is_symlink() for x in [p,*p.parents]),'Unexpected metadata/source symlink')
    need(sha(p)==r['sha256'],'Checksum mismatch '+str(p));return p
def read(r):
    p=Path(r['path']);need(p.stat().st_size<24*1024**2,'Not bounded JSON');return json.loads(bound(r).read_bytes())
def put(p,value):
    p=Path(p);need(not any(x.is_symlink() for x in [p,*p.parents]),'Symlink output refused')
    with p.open('xb') as f:
        f.write(value if isinstance(value,bytes) else (json.dumps(value,indent=2,sort_keys=True)+'\n').encode());f.flush();os.fsync(f.fileno())
    fd=os.open(p.parent,os.O_RDONLY|os.O_DIRECTORY);os.fsync(fd);os.close(fd)
def load(r,name):
    s=importlib.util.spec_from_file_location(name,bound(r));m=importlib.util.module_from_spec(s);s.loader.exec_module(m);bound(r);return m
def command(a,d,label,allowed=(0,)):
    put(d/(label+'.command.json'),dict(argv=list(map(str,a)),started_utc=now()))
    with (d/(label+'.log')).open('xb') as f:
        p=subprocess.run(list(map(str,a)),stdout=f,stderr=subprocess.STDOUT,cwd=d)
    put(d/(label+'.return.json'),dict(returncode=p.returncode,finished_utc=now()))
    need(p.returncode in allowed,'Native command failed '+label);return p.returncode
def accounting(job):
    p=subprocess.run(['sacct','-n','-P','-j',job,'--format=JobID%64,State%48,ExitCode'],capture_output=True,text=True,timeout=20)
    need(p.returncode==0,'Accounting unavailable');rows={a[0]:a[1:] for l in p.stdout.splitlines() if l.strip() for a in [l.split('|')]}
    need(all(rows.get(job+s)==['COMPLETED','0:0'] for s in ['','.batch','.extern']),'Prerequisite not successful '+job)
    need(all(v==['COMPLETED','0:0'] for v in rows.values()),'Unsuccessful prerequisite step');return p.stdout
def corrected(p):
    old=read(p['original_plan']);q=load(next(x for x in old['sources'] if x['path'].endswith('/postassembly_qc_fr_native02_v1_20261108.py')),'frozen_input_reader')
    rows=q.corrected_rows(old)
    for row in rows:q.verify_read_inputs(old,row['outputs'])
    return rows,q,old
def prep(p,role):
    r=p['preparation'][role];v=read(r);need(v['status']=='passed' and v['role']==role,'Unpassed preparation');accounting(v['job_id']);return v
def index(p):
    v=prep(p,'quant_index');m=read(v['outputs']['index_manifest'])
    need(m['final']==p['final'] and m['index_info']['keep_duplicates'] is True and m['index_info']['k']==25,'Wrong mixed index')
    for item in m['files']:need(identity(item['path'])==item['identity'],'Index identity changed '+item['path'])
    return Path(m['files'][0]['path']).parent
def context(planref,role,task=None):
    p=read(planref);need(p['schema']=='host_calibration_quant_plan_v1' and p['home']==str(HOME) and p['run']==str(RUN),'Wrong plan namespace')
    need(os.getuid()==1907640 and os.environ.get('BASH_ENV')=='/usr/share/lmod/lmod/init/bash','Owner/environment differs')
    for r in p['sources']:bound(r)
    for tool in ['salmon','samtools','blastdbcmd','diamond']:bound(p[tool])
    ledgerref=ref(HOME/'inputs/execution.json');need((HOME/'inputs/execution.sha256').read_text().strip()==ledgerref['sha256'],'Ledger checksum changed');ledger=read(ledgerref)
    need(ledger['plan']==planref,'Ledger detached');job=ledger['jobs'][role]
    if task is None:need(os.environ.get('SLURM_JOB_ID')==job and not os.environ.get('SLURM_ARRAY_TASK_ID'),'Wrong scalar allocation')
    else:need(os.environ.get('SLURM_ARRAY_JOB_ID')==job and os.environ.get('SLURM_ARRAY_TASK_ID')==str(task) and task in range(12),'Wrong library allocation')
    need(os.environ.get('SLURM_CPUS_PER_TASK')==str(p['resources'][role]['cpus']),'CPU request changed')
    return p,ledger,ledgerref,job
def stage(planref,role,fn,task=None):
    p,ledger,ledgerref,job=context(planref,role,task);RUN.mkdir(exist_ok=True);(RUN/'stages').mkdir(exist_ok=True);(RUN/'locks').mkdir(exist_ok=True)
    name=role if task is None else role+'_'+str(task).zfill(2)
    with (RUN/'locks'/name).open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB);d=RUN/'stages'/name;d.mkdir()
        start=dict(schema='host_calibration_quant_stage_v1',role=role,task=task,job_id=job if task is None else job+'_'+str(task),plan=planref,ledger=ledgerref,sources=p['sources'],started_utc=now())
        put(d/'start.json',start)
        try:
            result=fn(p,d,task);bound(planref);bound(ledgerref)
            put(d/'completion.json',dict(**start,status='passed',completed_utc=now(),**result))
        except BaseException as e:
            put(d/'failure.json',dict(**start,status='failed',failed_utc=now(),error_type=type(e).__name__,error=str(e)));raise
