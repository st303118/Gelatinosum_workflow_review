"""Exactly-once held submission, scheduler/source verification, registration, release."""
import datetime,hashlib,json,os,re,shlex,subprocess,sys
from pathlib import Path

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def put(p,obj):
 p=Path(p)
 with p.open('x') as f:json.dump(obj,f,indent=2);f.write('\n');f.flush();os.fsync(f.fileno())
def fields(line):
 m=list(re.finditer(r'(?:^|\s)([A-Za-z0-9_./:]+)=',line))
 return {x.group(1):line[x.end():m[i+1].start() if i+1<len(m) else len(line)].strip() for i,x in enumerate(m)}
def cmd(a,timeout=25):
 p=subprocess.run(a,capture_output=True,text=True,timeout=timeout)
 if p.returncode:raise RuntimeError(str({'argv':a,'returncode':p.returncode,'stdout':p.stdout,'stderr':p.stderr}))
 return p.stdout
def main():
 pp=Path(sys.argv[1]);p=json.loads(pp.read_text());h=pp.parent.parent;control=h/'control';control.mkdir(exist_ok=True);assert not Path(p['run']).exists()
 for r in p['sources']+list(p['inputs'].values()):assert sha(r['path'])==r['sha256'],r['path']
 quota=cmd(['beegfs-ctl','--getquota','--uid','1907640']);qm=re.search(r'stiwar30\s*\|\s*1907640\s*\|\|.*\|\|\s*(\d+)\s*\|\s*(\d+)',quota);assert qm and int(qm[2])==20000000 and int(qm[2])-int(qm[1])>=500000
 prior=cmd(['sacct','-j','754179','-n','-P','-o','JobIDRaw,State,ExitCode']);assert ['754179','COMPLETED','0:0'] in [line.split('|')[:3] for line in prior.splitlines()]
 fixture=fields('JobId=1 SubmitLine=sbatch --hold --comment=a:b /a/script WorkDir=/a Comment=a:b');assert fixture['SubmitLine']=='sbatch --hold --comment=a:b /a/script'
 comment='inclusive_busco_v1_20261124:'+sha(pp)
 a=['sbatch','--hold','--parsable','--job-name=gel_inclusive_BUSCO','--comment='+comment,'--chdir='+str(h),'--nodes=1','--ntasks=1','--cpus-per-task=16','--mem=64G','--time=04:00:00','--partition=htc','--qos=public','--account=grp_atwfv','--no-requeue','--export=ALL,BASH_ENV=/usr/share/lmod/lmod/init/bash',p['wrapper']]
 put(control/'submit.intent.json',{'argv':a,'plan_sha256':sha(pp),'created_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'uncertain_result_policy':'Reconcile exact comment/source/intent; never repeat sbatch.'})
 reply=cmd(a);job=reply.strip().split(';')[0];assert job.isdigit(),'Uncertain sbatch; reconcile exact scheduler comment'
 put(control/'submitted.json',{'job_id':job,'reply':reply,'argv':a})
 x=fields(cmd(['scontrol','show','job',job,'-o']))
 wanted={'JobId':job,'JobName':'gel_inclusive_BUSCO','UserId':'stiwar30(1907640)','JobState':'PENDING','Reason':'JobHeldUser','NumCPUs':'16','MinMemoryNode':'64G','TimeLimit':'04:00:00','Partition':'htc','Requeue':'0','Dependency':'(null)','Command':p['wrapper'],'WorkDir':str(h),'Comment':comment}
 assert all(x.get(k)==v for k,v in wanted.items()),str(x)
 assert shlex.split(x['SubmitLine'])==a
 batch=cmd(['scontrol','write','batch_script',job,'-']);assert hashlib.sha256(batch.encode()).hexdigest()==sha(p['wrapper'])
 put(p['execution_path'],{'schema':'inclusive_busco_execution_v1','job_id':job,'plan_sha256':sha(pp),'held_readback':x,'stored_batch_source_sha256':hashlib.sha256(batch.encode()).hexdigest(),'registered_utc':datetime.datetime.now(datetime.timezone.utc).isoformat()})
 put(control/'release.intent.json',{'job_id':job,'plan_sha256':sha(pp)})
 cmd(['scontrol','release',job]);x=fields(cmd(['scontrol','show','job',job,'-o']));assert x['Reason']!='JobHeldUser' and x['JobState'] in ['PENDING','RUNNING']
 receipt={'job_id':job,'state':x['JobState'],'reason':x['Reason'],'plan_sha256':sha(pp),'run':p['run'],'execution_path':p['execution_path'],'readback':x,'released_utc':datetime.datetime.now(datetime.timezone.utc).isoformat()}
 put(control/'released.json',receipt);print(json.dumps(receipt))
if __name__=='__main__':main()
