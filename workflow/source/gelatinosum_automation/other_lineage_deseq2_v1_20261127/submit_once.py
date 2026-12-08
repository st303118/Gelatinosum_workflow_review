"""One held three-task array; validate exact sources and resources, then release."""
from pathlib import Path
import datetime,hashlib,json,os,re,subprocess
from zoneinfo import ZoneInfo
HOME=Path('/home/stiwar30/Gelatinosum_RNASeq_archive_20261029/history/other_lineage_deseq2_v1_20261127')
def need(ok,msg):
 if not ok:raise RuntimeError(msg)
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def ref(p):return {'path':str(p),'sha256':sha(p)}
def now():return datetime.datetime.now(ZoneInfo('America/Phoenix')).isoformat()
def put(p,x):
 with p.open('x') as f:json.dump(x,f,indent=2);f.write('\n');f.flush();os.fsync(f.fileno())
def cmd(a,t=20):
 r=subprocess.run(a,text=True,capture_output=True,timeout=t);return {'argv':a,'returncode':r.returncode,'stdout':r.stdout,'stderr':r.stderr}
def main():
 path=HOME/'inputs/plan.json';p=json.loads(path.read_text());binding=ref(path);need(os.getuid()==1907640,'Wrong user')
 for a in p['sources']+[p['metadata'],p['NR_completion'],p['cohort_review']]+[{'path':c['ids_path'],'sha256':c['ids_sha256']} for c in p['cohorts']]:need(sha(a['path'])==a['sha256'],'Source binding differs')
 rtest=cmd([p['Rscript'],'--vanilla','-e','invisible(parse(file="'+p['R_source']+'"));cat("R syntax passed\\n")']);need(rtest['returncode']==0,'R syntax readiness failed')
 py=cmd(['/scratch/stiwar30/Gelatinosum_RNASeq_fresh_20261028/envs/qc-20261028/bin/python','-c','import ast;ast.parse(open("'+str(HOME/'scripts/worker.py')+'").read());print("Python syntax passed")']);need(py['returncode']==0,'Python syntax failed')
 quota=cmd(['beegfs-ctl','--getquota','--uid','1907640'],12);m=re.search(r'stiwar30\s*\|\s*1907640\s*\|\|.*\|\|\s*(\d+)\s*\|\s*(\d+)',quota['stdout']);need(m and int(m[2])==20000000 and int(m[2])-int(m[1])>500000,'Quota check failed')
 wrapper=HOME/'scripts/run.sbatch';comment='gel-other-lineage-DESeq2-v1-'+binding['sha256'][:16]
 args=['sbatch','--account=grp_atwfv','--qos=public','--partition=htc','--nodes=1','--ntasks=1','--cpus-per-task=4','--mem=16G','--time=02:00:00','--no-requeue','--array=0-2%3','--hold','--job-name=gel_other_RNA_DESeq2','--comment='+comment,'--chdir='+str(HOME),'--output='+str(HOME/'DESeq2_%A_%a.out'),'--error='+str(HOME/'DESeq2_%A_%a.err'),str(wrapper)]
 test=cmd([args[0],'--test-only',*[x for x in args[1:] if x!='--hold']]);put(HOME/'scheduler_test_only.json',test);need(test['returncode']==0,'Scheduler test failed')
 put(HOME/'preflight.json',{'observed_Phoenix':now(),'plan':binding,'R_syntax':rtest,'Python_syntax':py,'quota':quota})
 put(HOME/'submission.intent.json',{'observed_Phoenix':now(),'plan':binding,'wrapper':ref(wrapper),'argv':[args[0],'--parsable',*args[1:]],'comment':comment})
 reply=cmd([args[0],'--parsable',*args[1:]]);put(HOME/'submission.reply.json',reply)
 need(reply['returncode']==0 and re.fullmatch(r'\d+(;\S+)?',reply['stdout'].strip()),'Uncertain submission: reconcile exact intent; never repeat sbatch')
 job=reply['stdout'].strip().split(';')[0];r=cmd(['scontrol','show','job',job,'-o']);need(r['returncode']==0,'Held readback failed')
 x=dict(re.findall(r'(\w+)=(\S*)',r['stdout']))
 for k,v in {'JobId':job,'ArrayJobId':job,'JobName':'gel_other_RNA_DESeq2','Account':'grp_atwfv','QOS':'public','Partition':'htc','NumCPUs':'4','NumTasks':'1','TimeLimit':'02:00:00','JobState':'PENDING','Reason':'JobHeldUser','Comment':comment,'MinMemoryNode':'16G','Requeue':'0','Command':str(wrapper)}.items():need(x.get(k)==v,'Held resource/source differs: '+k)
 need(x.get('NumNodes') in ['1','1-1'],'Wrong node bounds')
 need(x.get('ArrayTaskId') in ['0-2%3','0-2'],'Array members differ')
 need(r['stdout'].split('SubmitLine=',1)[1].split(' WorkDir=',1)[0]==' '.join([args[0],'--parsable',*args[1:]]),'SubmitLine differs')
 stored=HOME/'stored_batch_script.sbatch';z=cmd(['scontrol','write','batch_script',job,str(stored)]);need(z['returncode']==0 and sha(stored)==sha(wrapper),'Stored batch source differs')
 put(HOME/'execution.json',{'schema':'other_lineage_DESeq2_execution_v1','array_job_id':job,'task_to_cohort':{str(i):c['name'] for i,c in enumerate(p['cohorts'])},'plan':binding,'wrapper':ref(wrapper),'stored_batch_source':ref(stored),'registered_Phoenix':now(),'held_readback':r,'comment':comment})
 put(HOME/'release.intent.json',{'array_job_id':job,'plan':binding,'observed_Phoenix':now()});release=cmd(['scontrol','release',job]);put(HOME/'release.reply.json',release);need(release['returncode']==0,'Uncertain release; reconcile only')
 final=cmd(['scontrol','show','job',job,'-o']);put(HOME/'released.readback.json',final);need(final['returncode']==0 and 'Reason=JobHeldUser' not in final['stdout'],'Release unconfirmed')
 print(json.dumps({'array_job_id':job,'cohorts':[c['name'] for c in p['cohorts']],'registered_released_Phoenix':now(),'readback':final},indent=2))
if __name__=='__main__':main()
