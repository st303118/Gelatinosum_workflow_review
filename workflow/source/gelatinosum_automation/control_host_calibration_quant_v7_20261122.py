"""One-time Slurm graph; a successful verifier may release only its registered array."""
import argparse,base64,hashlib,json,os,re,shlex,signal,subprocess,sys
from pathlib import Path
from host_quant_common_v7_20261122 import HOME,ROOT,RUN,need,now,put,read,ref,identity,accounting
RES={'pilot':(16,'64G','04:00:00'),'verify':(4,'32G','02:00:00'),'quantify':(16,'64G','1-00:00:00')}
def cmd(a):
    p=subprocess.run(a,capture_output=True,text=True,timeout=30);need(p.returncode==0,repr(a)+': '+p.stderr[-3000:]);return dict(argv=a,stdout=p.stdout,stderr=p.stderr)
def fields(line):
    m=list(re.finditer(r'(?:^|\s)([A-Za-z0-9_./:]+)=',line));return {x.group(1):line[x.end():m[i+1].start() if i+1<len(m) else len(line)].strip() for i,x in enumerate(m)}
def instructions():
    for name,digest in [('AGENTS.md','31a545fd625b3ecd80fc59d2b54816d94f69502e1ec70734f0e6fb2bd9f8688b'),('metadata/active_pipeline_jobs.json','79ab58c2909e60abe23389b7c44d38e6394853e88a6352cb45d362134464e427')]:need(ref(ROOT/name)['sha256']==digest,'Frozen project instruction binding changed')
def config():
    instructions();r=ref(HOME/'inputs/plan.json');p=read(r);need(p['schema']=='host_calibration_quant_plan_v1' and p['home']==str(HOME) and p['run']==str(RUN),'Wrong namespace')
    need(p['scope']==dict(calibration=False,quantification_pilot=True,conditional_full_quantification=True,host_selection=False,expression_testing=False),'Scope changed')
    need(p['authorization']['authorized'] is True,'Missing user authorization')
    for x in p['sources']:need(ref(x['path'])==x,'Source bytes changed')
    need(ref(__file__) in p['sources'],'Unbound controller');return p,r
def jobs():
    out={}
    for role in RES:
        path=HOME/'control'/(role+'.submitted.json')
        if path.exists():
            x=json.loads(path.read_text());need(x['intent']==ref(HOME/'control'/(role+'.submit.intent.json')),'Detached submission');out[role]=x['job_id']
    return out
def argv(role,p,r,ids):
    cpu,mem,time=RES[role];a=['sbatch','--hold','--parsable','--job-name=gel_FR02_'+role+'_v7','--comment=host_quant_pilot_recovery_v7_20261122:'+role+':'+r['sha256'],'--chdir='+str(HOME),'--nodes=1','--ntasks=1','--cpus-per-task='+str(cpu),'--mem='+mem,'--time='+time,'--partition=public','--qos=public','--account=grp_atwfv','--no-requeue','--export=ALL,HOST_QUANT_PLAN='+r['path']+',HOST_QUANT_PLAN_SHA256='+r['sha256']+',BASH_ENV=/usr/share/lmod/lmod/init/bash']
    if role=='pilot':a+=['--dependency=afterok:'+p['export_compatibility_diagnostic']['job_id']]
    if role=='quantify':a+=['--array=0-11%3','--dependency=afterok:'+ids['verify']];log=role+'_%A_%a'
    else:
        if role=='verify':a+=['--dependency=afterok:'+ids['pilot']]
        log=role+'_%j'
    return a+['--output='+str(HOME/'logs'/(log+'.out')),'--error='+str(HOME/'logs'/(log+'.err')),str(HOME/'scripts'/('host_'+role+'_v7_20261122.sbatch'))]
def check(role,job,p,r,ids,held):
    rows=[fields(x) for x in cmd(['scontrol','show','job',job,'-o'])['stdout'].splitlines() if x.strip()];need(len(rows)==1,'Expected one unexpanded registered job');x=rows[0];a=argv(role,p,r,ids);cpu,mem,time=RES[role]
    want=dict(JobId=job,UserId='stiwar30(1907640)',JobName='gel_FR02_'+role+'_v7',Comment='host_quant_pilot_recovery_v7_20261122:'+role+':'+r['sha256'],Command=a[-1],WorkDir=str(HOME),NumCPUs=str(cpu),NumTasks='1',MinMemoryNode=mem,TimeLimit=time,Partition='public',QOS='public',Account='grp_atwfv',Requeue='0')
    need(all(x.get(k)==v for k,v in want.items()),'Job/source/resources differ '+repr({k:(x.get(k),v) for k,v in want.items() if x.get(k)!=v}));need(shlex.split(x['SubmitLine'])==a,'SubmitLine differs');need(x['JobState'] in ['PENDING','RUNNING'],'Unexpected terminal job');need((x['Reason']=='JobHeldUser') is held,'Unexpected actual user hold')
    need(hashlib.sha256(cmd(['scontrol','write','batch_script',job,'-'])['stdout'].encode()).hexdigest()==ref(a[-1])['sha256'],'Stored wrapper differs')
    parent=ids.get('pilot') if role=='verify' else ids.get('verify') if role=='quantify' else p['export_compatibility_diagnostic']['job_id'] if role=='pilot' else None;dep=x.get('Dependency')
    if parent:
        if parent not in dep:accounting(parent)
        else:need(re.fullmatch('afterok:'+parent+r'(?:\((?:unfulfilled|satisfied)\))?',dep) is not None,'Dependency differs')
    else:need(dep=='(null)','Unexpected dependency')
    if role=='quantify':need(x.get('ArrayTaskId') in ['0-11','0-11%3'] and x.get('ArrayTaskThrottle')=='3','Array task set or throttle changed')
    return x
def quota():
    v=cmd(['beegfs-ctl','--getquota','--uid','1907640']);m=re.search(r'stiwar30\s*\|\s*1907640\s*\|\|.*\|\|\s*(\d+)\s*\|\s*(\d+)',v['stdout']);need(m is not None,'Cannot parse enforced UID quota');used,limit=map(int,m.groups());need(limit==20000000 and limit-used>=500000,'Insufficient quota margin');return dict(observed_utc=now(),used=used,limit=limit,free=limit-used,raw=v['stdout'])
def prepare(payload):
    instructions();need(not HOME.exists() and not RUN.exists(),'Namespace exists; reconcile prior intents')
    prior_home=HOME.parent/'host_quant_pilot_recovery_v6_20261122';prior_ref=ref(prior_home/'inputs/plan.json');need(prior_ref['sha256']=='a5a24880722defc28320aa8c520ced54a6199ec1b5d8cbf9fdc479004c9d102c','Prior plan changed');prior=read(prior_ref)
    rows=cmd(['sacct','--array','-n','-P','-j','2269706,2269707,2269709','--format=JobID%40,State%40,ExitCode,ElapsedRaw'])['stdout'];values={f[0]:f[1:] for line in rows.splitlines() if line.strip() for f in [line.split('|')]}
    need(all(values[j]==['CANCELLED','0:0','0'] for j in ['2269706','2269707']+['2269709_'+str(i) for i in range(12)]),'Prior graph not terminal zero-runtime cancellations')
    failure=dict(path=str(ROOT/'runs/host_quant_pilot_recovery_v5_20261122/stages/pilot/failure.json'),sha256='ba72ca0c3e57640861d8b02648f2f0879031ad75d39dacd46b1b4b812f4f9120');read(failure)
    diagnostic_ref=payload['orientation_diagnostic'];need(diagnostic_ref['job_id'].isdigit() and diagnostic_ref['expected_plan']['path']==str(HOME.parent/'current_cds_orientation_v2_20261122/inputs/plan.json'),'Wrong diagnostic predecessor');diagnostic_plan=read(diagnostic_ref['expected_plan']);need(diagnostic_plan['quant_plan']['sha256']=='afdbf531f19fa2b8d90b7462f570aeeda8e63a58e615c5b80b65a6ae095d395d' and diagnostic_plan['final']==prior['final'] and diagnostic_plan['diagnostic_sample']['pairs_per_library']==1000000,'Diagnostic inputs/sample changed')
    diagnostic_ledger=read(ref(Path(diagnostic_ref['expected_plan']['path']).parent/'execution.json'));need(diagnostic_ledger['job_id']==diagnostic_ref['job_id'] and diagnostic_ledger['plan']==diagnostic_ref['expected_plan'],'Diagnostic not registered')
    for source in diagnostic_plan['sources']:need(ref(source['path'])==source,'Diagnostic source changed')
    orientation_proof=read(ref(diagnostic_ref['path']));need(orientation_proof['plan']==diagnostic_ref['expected_plan'] and orientation_proof['job_id']==diagnostic_ref['job_id'] and orientation_proof['status']=='passed','Wrong completed orientation diagnostic');accounting(diagnostic_ref['job_id'])
    export_ref=payload['export_compatibility_diagnostic'];need(export_ref['expected_plan']['path']==str(HOME.parent/'quant_export_compat_diagnostic_v4_20261122/inputs/plan.json') and export_ref['job_id']=='2269758','Wrong repair diagnostic');export_plan=read(export_ref['expected_plan']);need(export_plan['quant_plan']['sha256']=='ebf26e4d8effd10687ad1e7124ea04dfba3b9a87ebbc49e92631250a01805dbb' and export_plan['failure']==failure,'Repair diagnostic detached from latest failure');export_ledger=read(ref(Path(export_ref['expected_plan']['path']).parent/'execution.json'));need(export_ledger['plan']==export_ref['expected_plan'] and export_ledger['job_id']==export_ref['job_id'],'Repair diagnostic not registered')
    for source in export_plan['sources']:need(ref(source['path'])==source,'Repair diagnostic source changed')
    HOME.mkdir();[(HOME/n).mkdir() for n in ['inputs','scripts','logs','control']]
    for name,b64 in payload['sources'].items():need(Path(name).name==name,'Unsafe source name');put(HOME/'scripts'/name,base64.b64decode(b64))
    put(HOME/'inputs/design_supplement.json',payload['design']);put(HOME/'inputs/user_authorization.json',payload['authorization'])
    plan=dict(prior);plan.update(home=str(HOME),run=str(RUN),created_utc=now(),sources=[ref(x) for x in sorted((HOME/'scripts').iterdir())],authorization=payload['authorization'],design=ref(HOME/'inputs/design_supplement.json'),orientation_diagnostic=diagnostic_ref,export_compatibility_diagnostic=payload['export_compatibility_diagnostic'])
    plan['recovery']=dict(previous_plan=prior_ref,previous_execution=ref(prior_home/'inputs/execution.json'),previous_failure=failure,orientation_diagnostic=diagnostic_ref,correction='Repair only mapped native paired-input R2-orphan strand bits from the pinned SAMWriter representation, leaving SEQ/QUAL/alignment coordinates untouched. Preserve raw SAM exports; exclude explicit unmapped records and only library-incompatible placements before provenance tagging/merge. Require per-side retained counts exactly match native accepted mapped counts, merged BAM groups, native fit and fitted-count sums. No relaxed count/orientation/training/accuracy gates; independent record-level verifier audits exact retained raw/filtered/merged record multisets.')
    plan['pilot']=dict(prior['pilot']);plan['pilot'].pop('minimum_ISF_compatible_fraction',None);plan['pilot'].update(minimum_unique_coding_sense_fraction=.9,minimum_unique_coding_reference_forward_fraction=.9,minimum_unique_coding_pairs=500,minimum_anchors=100)
    put(HOME/'inputs/orientation_admission_review.json',dict(status='awaiting_actual_diagnostic',future_completion=diagnostic_ref,policy='No scientific acceptance at submission; pilot independently checks actual successful accounting, exact source/plan/job and all12 prospective coding gates, then re-audits placement evidence; verifier repeats before child release'))
    for module in ['test_host_calibration_quant_v7_20261122.py','test_coding_orientation_review_v4_20261122.py','test_mapping_compatibility_v3_20261122.py']:
        result=cmd([str(ROOT/'envs/qc-20261028/bin/python'),'-B',str(HOME/'scripts'/module)]);put(HOME/'inputs'/(module+'.results.json'),result)
    put(HOME/'inputs/plan.json',plan);put(HOME/'inputs/admission_quota.json',quota());return dict(plan=ref(HOME/'inputs/plan.json'),orientation_admission=ref(HOME/'inputs/orientation_admission_review.json'))
def submit(role):
    p,r=config();ids=jobs();need(role not in ids,'Already submitted; never repeat uncertain sbatch');a=argv(role,p,r,ids);intent=HOME/'control'/(role+'.submit.intent.json');put(intent,dict(argv=a,plan=r,created_utc=now(),source=ref(a[-1])));reply=cmd(a);job=reply['stdout'].strip().split(';')[0];need(re.fullmatch('[1-9][0-9]*',job),'Uncertain submission; reconcile exact intent/comment');v=dict(job_id=job,intent=ref(intent),reply=reply);put(HOME/'control'/(role+'.submitted.json'),v);ids[role]=job;v['readback']=check(role,job,p,r,ids,True);put(HOME/'control'/(role+'.held.json'),v);return v
def register():
    p,r=config();ids=jobs();need(set(ids)==set(RES) and len(set(ids.values()))==3,'Exactly three registered roles required');v=dict(schema='host_calibration_quant_execution_v1',plan=r,jobs=ids,held_readbacks={k:check(k,j,p,r,ids,True) for k,j in ids.items()},registered_utc=now());put(HOME/'inputs/execution.json',v);put(HOME/'inputs/execution.sha256',(ref(HOME/'inputs/execution.json')['sha256']+'\n').encode());return v
def release(role):
    p,r=config();ids=jobs();ledger=read(ref(HOME/'inputs/execution.json'));need(ledger['plan']==r and ledger['jobs']==ids,'Wrong registered graph');job=ids[role];check(role,job,p,r,ids,True)
    if role=='quantify':
        a=read(ref(HOME/'inputs/pilot.acceptance.json'));need(a['status']=='accepted' and a['plan']==r and a['ledger']==ref(HOME/'inputs/execution.json') and a['reviewer_job_id']==ids['verify'],'Missing exact pilot acceptance');review=read(a['review']);need(review['all12_quantification_eligible'] is True,'Failed quantification review');pilot=read(a['pilot_proof']);need(pilot['job_id']==ids['pilot'] and pilot['sources']==p['sources'] and pilot['quantifier_method_passed'] is True,'Wrong pilot proof');accounting(ids['pilot'])
        need(os.environ.get('SLURM_JOB_ID')==ids['verify'],'Only the registered verifier can perform automatic child release')
    put(HOME/'control'/(role+'.release.intent.json'),dict(job_id=job,plan=r,observed_quota=quota(),created_utc=now()));reply=cmd(['scontrol','release',job]);v=dict(job_id=job,reply=reply,observed_utc=now(),readback=check(role,job,p,r,ids,False));put(HOME/'control'/(role+'.released.json'),v);return v
if __name__=='__main__':
    signal.alarm(180);a=argparse.ArgumentParser();a.add_argument('action',choices=['prepare','config','submit','register','release']);a.add_argument('role',nargs='?',choices=RES);x=a.parse_args()
    if x.action=='prepare':v=prepare(json.load(sys.stdin))
    elif x.action=='config':p,r=config();v=dict(plan=r)
    elif x.action=='register':v=register()
    else:v=globals()[x.action](x.role)
    print(json.dumps(v))
