"""Bound metadata and durable stages for the approved calibration/quantification pilots."""
import datetime,fcntl,hashlib,importlib.util,json,os,stat,subprocess,sys
from pathlib import Path
sys.dont_write_bytecode=True
ROOT=Path('/scratch/stiwar30/Gelatinosum_RNASeq_fresh_20261028')
HOME=Path('/home/stiwar30/Gelatinosum_RNASeq_archive_20261029/history/redalgal_nr_calibration_v2_20261122')
RUN=ROOT/'runs/redalgal_nr_calibration_v2_20261122'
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
def config(planref):
    p=read(planref);need(p['schema']=='redalgal_nr_calibration_plan_v2' and p['home']==str(HOME) and p['run']==str(RUN),'Wrong calibration namespace')
    for r in p['sources']:bound(r)
    for r in p['tools'].values():bound(r)
    need(p['target_taxid']==2763 and p['host_selection_performed'] is False,'Target/scope changed')
    return p
def context(planref,role):
    p=config(planref);need(os.getuid()==1907640 and os.environ.get('BASH_ENV')=='/usr/share/lmod/lmod/init/bash','Owner/environment changed')
    er=ref(HOME/'inputs/execution.json');need((HOME/'inputs/execution.sha256').read_text().strip()==er['sha256'],'Ledger checksum changed');e=read(er)
    need(e['plan']==planref and os.environ.get('SLURM_JOB_ID')==e['jobs'][role] and not os.environ.get('SLURM_ARRAY_JOB_ID'),'Wrong allocation/ledger')
    need(os.environ.get('SLURM_CPUS_PER_TASK')==str(p['resources'][role]['cpus']),'CPU request changed');return p,e,er

def stage(planref,role,fn):
    p,e,er=context(planref,role);RUN.mkdir(exist_ok=True);(RUN/'stages').mkdir(exist_ok=True);(RUN/'locks').mkdir(exist_ok=True)
    with (RUN/'locks'/role).open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB);d=RUN/'stages'/role;d.mkdir()
        start=dict(schema='redalgal_nr_calibration_stage_v2',role=role,job_id=e['jobs'][role],plan=planref,ledger=er,sources=p['sources'],started_utc=now());put(d/'start.json',start)
        try:
            result=fn(p,d);bound(planref);bound(er);put(d/'completion.json',dict(**start,status='passed',completed_utc=now(),**result))
        except BaseException as err:
            put(d/'failure.json',dict(**start,status='failed',failed_utc=now(),error_type=type(err).__name__,error=str(err)));raise

def prior(p,role):
    r=ref(RUN/'stages'/role/'completion.json');v=read(r);need(v['status']=='passed' and v['role']==role and v['plan']==ref(HOME/'inputs/plan.json') and v['sources']==p['sources'],'Unbound prerequisite');accounting(v['job_id'])
    for r in v['outputs'].values():bound(r)
    return v
