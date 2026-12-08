#!/usr/bin/env python3
"""One fresh NR22 replay, complete homology validation, and additive integration.
No old output is changed. No selection or expression testing is performed.
"""
import argparse,datetime,fcntl,hashlib,importlib.util,json,os,re,stat,subprocess,sys
from pathlib import Path
sys.dont_write_bytecode=True
R=Path('/scratch/stiwar30/Gelatinosum_RNASeq_fresh_20261028')
H=Path('/home/stiwar30/Gelatinosum_RNASeq_archive_20261029/history/nr_recovery_v3_20261116')
RUN=R/'runs/annotation_nr_recovery_v3_20261116'
H0=H.parent/'native_fr02_completion_20261108'
H2=H.parent/'functional_annotation_fr02_recovery_20261109'
H4=H.parent/'rfam_schema_correction_v2_20261112'
A=R/'runs/annotation_evidence_fr_native_02'
F=R/'runs/functional_annotation_fr_native_02_rfam_schema_correction_v2_20261112'
PLAN_SHA='72d15a098d84b03f0ec62f7b2cab72dc6188e811eed39c0addf243256d6c8192'
LEDGER_SHA='d4926987c5fe5a731516fdbd939548824fadc2bdd4968ec7f22783ee88f2c340'
RESOURCES={'retry':(32,'256G','2-00:00:00'),'summary':(4,'32G','04:00:00'),'integrate':(8,'96G','2-00:00:00')}
def need(ok,msg):
 if not ok:raise RuntimeError(msg)
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def enc(v):return (json.dumps(v,indent=2,sort_keys=True)+'\n').encode()
def ident(p):
 s=Path(p).lstat();need(stat.S_ISREG(s.st_mode),'Regular file required');return dict(inode=s.st_ino,size=s.st_size,mtime_ns=s.st_mtime_ns,mode=s.st_mode)
def sha(p):
 p=Path(p);need(not p.is_symlink(),'Symlink refused');before=ident(p);h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(4*1024**2),b''):h.update(b)
 need(ident(p)==before,'File changed while hashing');return h.hexdigest()
def ref(p):return dict(path=str(p),sha256=sha(p))
def bound(r):
 p=Path(r['path']);need(p.is_absolute() and '..' not in p.parts,'Canonical path required')
 for x in [p,*p.parents]:need(not x.is_symlink(),'Symlink refused')
 need(sha(p)==r['sha256'],'Checksum differs: '+str(p));return p
def read(r):
 p=bound(r);need(p.stat().st_size<32*1024**2,'Metadata too large');return json.loads(p.read_bytes())
def put(p,v):
 p=Path(p);need(not p.is_symlink(),'Symlink output refused')
 with p.open('xb') as f:f.write(enc(v));f.flush();os.fsync(f.fileno())
 fd=os.open(p.parent,os.O_RDONLY|os.O_DIRECTORY);os.fsync(fd);os.close(fd)
def load(r,name):
 p=bound(r);s=importlib.util.spec_from_file_location(name,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);bound(r);return m
def command(a,timeout=30):
 p=subprocess.run(a,text=True,capture_output=True,timeout=timeout);need(p.returncode==0,repr(a)+': '+p.stderr[-2000:]);return p.stdout
def accounting(job):
 raw=command(['sacct','--array','-n','-P','-S','2026-11-08','-j',job,'--format=JobIDRaw,JobID%64,State%64,ExitCode']);rows={}
 for line in raw.splitlines():
  if not line.strip():continue
  v=line.split('|');need(len(v)==4 and v[1]not in rows,'Malformed accounting');rows[v[1]]=v
 return rows,raw
def success(rows,logical):
 for suffix in ('','.batch','.extern'):
  need(logical+suffix in rows and rows[logical+suffix][2:]==['COMPLETED','0:0'],'Missing actual successful job/step '+logical+suffix)
def failed22(rows):
 for suffix in ('','.batch','.extern'):
  v=rows.get('754224_22'+suffix);need(v is not None and v[0]=='1683375'+suffix and v[2:]==(['COMPLETED','0:0']if suffix=='.extern'else['FAILED','1:0']),'Exact failed predecessor differs')
def replay_argv(original,folder):
 a=list(original);need(a.count('--out')==1 and a.count('--threads')==1 and '--tmpdir'not in a,'Unexpected original search command')
 a[a.index('--out')+1]=str(folder/'hits.tsv');a[a.index('--threads')+1]='32'
 return a
def bind_original_environment(plan):
 # The frozen archive validator reads both original plan and original ledger.
 # These are reader bindings, never an assertion of the old Slurm allocation.
 for key,record in [('NATIVE02_DOWNSTREAM_PLAN',plan['original_plan']),('NATIVE02_EXECUTION_LEDGER',plan['original_ledger'])]:
  os.environ[key]=record['path'];os.environ[key+'_SHA256']=record['sha256']
def context(planref,role):
 need(os.getuid()==1907640 and role in RESOURCES,'Wrong SOL owner/role')
 p=read(planref);need(p['schema']=='nr_recovery_plan_v1' and p['home']==str(H) and p['run']==str(RUN),'Wrong recovery plan')
 need(p['scope']==dict(task=22,preserve_completed=True,taxonomy_filtering=False,expression_testing=False),'Scope changed')
 for item in p['sources']:bound(item)
 own=next(x for x in p['sources']if x['path']==__file__);bound(own)
 ledgerref=ref(H/'inputs/execution.json');need(ledgerref['sha256']==(H/'inputs/execution.json.sha256').read_text().strip(),'Ledger checksum differs');l=read(ledgerref)
 need(l['plan']==planref and l['schema']=='nr_recovery_execution_v1','Detached execution ledger')
 job=os.environ.get('SLURM_JOB_ID');need(job==l['jobs'][role] and not os.environ.get('SLURM_ARRAY_TASK_ID'),'Unregistered allocation')
 need(os.environ.get('SLURM_CPUS_PER_TASK')==str(RESOURCES[role][0]) and os.environ.get('BASH_ENV')=='/usr/share/lmod/lmod/init/bash','Allocation/init differs')
 oldplan=p['original_plan'];need(oldplan==dict(path=str(H0/'inputs/downstream.plan.v1.json'),sha256=PLAN_SHA),'Wrong original plan')
 need(p['original_ledger']==dict(path=str(H0/'inputs/downstream_execution.v1.json'),sha256=LEDGER_SHA),'Wrong original ledger');read(p['original_ledger'])
 bind_original_environment(p)
 sys.path.insert(0,str(H0/'scripts'))
 original=read(oldplan)
 for item in original['sources']:bound(item)
 a=load(next(x for x in original['sources']if x['path'].endswith('/annotation_evidence_fr_native02_v1_20261108.py')),'original_nr_evidence')
 receipt=a.check_references();a.verified_archive()
 frozen=read(p['failed_command']);expected=a.search_command('nr',A/'chunks/chunk_22.fa',A/'nr/chunk_22')
 # Original search has exactly 16 threads. The replacement only changes thread count/output location.
 expected[expected.index('--threads')+1]='16';need(frozen['argv']==expected,'Failed scientific method changed')
 need(p['failed_error']['sha256']==sha(Path(p['failed_error']['path'])),'Failed evidence changed')
 rows,raw=accounting('754224_22');failed22(rows)
 return dict(plan=p,planref=planref,ledger=l,ledgerref=ledgerref,source=own,role=role,job=job,a=a,assembly=receipt,failed_accounting=raw)
def base(ctx):return dict(schema='nr_recovery_stage_v1',role=ctx['role'],plan=ctx['planref'],ledger=ctx['ledgerref'],worker=ctx['source'],job_id=ctx['job'])
def retry(ctx,stage):
 a=ctx['a'];q,qr,assembly=a.checked_chunk(22,ctx['assembly']);before=ref(q)
 # Same full query batch and database. No query splitting, database rebuilding, block-size, sensitivity or reporting change.
 argv=replay_argv(read(ctx['plan']['failed_command'])['argv'],stage);put(stage/'command.json',dict(argv=argv,changes=['output_path','threads16_to32'],query=before))
 with (stage/'search.log').open('xb')as log:
  result=subprocess.run(argv,stdout=log,stderr=subprocess.STDOUT,cwd=stage,check=False)
 put(stage/'native_return.json',dict(returncode=result.returncode,argv=argv,completed_utc=now()))
 need(result.returncode==0,'Native DIAMOND failed; preserve output and stop, no automatic retry')
 a.check_references(assembly);a.checked_chunk(22,assembly);bound(before)
 hits=stage/'hits.tsv';n=a.validate_hits(hits,q)
 task=dict(status='complete_pending_annotation_review',task=22,database='nr',assembly_sha256=assembly['sha256'],query=qr,verification=assembly['verification'],downstream_plan=assembly['downstream_plan'],hits=dict(path=str(hits),sha256=sha(hits),rows=n),recovery=dict(plan=ctx['planref'],job_id=ctx['job'],failed_job_id='754224_22',failed_history_preserved=True))
 put(stage/'task_completion.json',task);return dict(task_completion=ref(stage/'task_completion.json'),native_return=ref(stage/'native_return.json'),counts=dict(hit_rows=n),rerun_tasks=[22])
def task_receipt(ctx,kind,task,retryproof):
 a=ctx['a'];q,qr,assembly=a.checked_chunk(task,ctx['assembly'])
 if(kind,task)==('nr',22):v=read(retryproof['task_completion'])
 else:v=json.loads((A/kind/f'chunk_{task:02}'/'completion.json').read_text())
 need(v.get('status')=='complete_pending_annotation_review' and v.get('task')==task and v.get('database')==kind,'Wrong task receipt')
 need(v.get('query')==qr and all(v.get(k)==assembly[k]for k in ['verification','downstream_plan'] ) and v.get('assembly_sha256')==assembly['sha256'],'Wrong query/assembly/proof')
 expected=RUN/'stages/retry/hits.tsv'if(kind,task)==('nr',22)else A/kind/f'chunk_{task:02}'/'hits.tsv'
 need(v['hits']['path']==str(expected),'Wrong hit path');need(v['hits']==dict(path=str(expected),sha256=sha(expected),rows=a.validate_hits(expected,q)),'Hit output changed')
 return v
def own(ctx,role):
 value=read(ref(RUN/'stages'/role/'completion.json'))
 need(value.get('status')=='passed' and value.get('role')==role and value.get('plan')==ctx['planref']and value.get('ledger')==ctx['ledgerref']and value.get('worker')==ctx['source'] and value.get('job_id')==ctx['ledger']['jobs'][role],'Recovery producer provenance differs')
 rows,raw=accounting(ctx['ledger']['jobs'][role]);success(rows,ctx['ledger']['jobs'][role]);return value,raw
def summary(ctx,stage):
 retryproof,retryacct=own(ctx,'retry');nr,nracct=accounting('754224');pilot,pilotacct=accounting('754220');sw,swacct=accounting('754228');failed22(nr);success(pilot,'754220_0')
 for t in range(1,32):
  if t!=22:success(nr,'754224_'+str(t))
 for t in range(32):success(sw,'754228_'+str(t))
 results=[task_receipt(ctx,k,t,retryproof)for k in ['nr','swissprot']for t in range(32)];a=ctx['assembly']
 value=dict(status='searches_complete_pending_taxonomic_review',assembly_sha256=a['sha256'],verification=a['verification'],downstream_plan=a['downstream_plan'],tasks=results,full_component_output_audit=False,verification_limitations=a['verification_limitations'],no_hit_policy='Unresolved; never automatically non-target',taxonomy_filtering_performed=False,expression_testing_performed=False,recovery=dict(plan=ctx['planref'],worker=ctx['source'],job_id=ctx['job'],replacement_task=22,original_failure_preserved=True))
 put(stage/'homology_completion.json',value);put(stage/'accounting.json',dict(nr=nracct,pilot=pilotacct,swissprot=swacct,retry=retryacct));return dict(homology=ref(stage/'homology_completion.json'),counts=dict(nr_tasks=32,swissprot_tasks=32))
def integrate(ctx,stage):
 summed,_=own(ctx,'summary');p=ctx['plan'];h4=read(p['rfam_plan']);h4ledger=read(p['rfam_ledger']);proof=read(p['rfam_proof'])
 need(h4ledger['plan']==p['rfam_plan'] and proof['plan']==p['rfam_plan']and proof['ledger']['sha256']==p['rfam_ledger']['sha256']and proof['worker']==p['rfam_worker']and proof['status']=='passed'and proof['role']=='rfam_revalidate'and proof['logical_job_id']=='1210411'and proof['native_searches_rerun']==0,'Wrong Rfam recovery closure')
 rows,_=accounting('1210411');success(rows,'1210411')
 manifest=read(proof['outputs']['manifest']);need(manifest['plan']==proof['plan']and manifest['ledger']==proof['ledger']and manifest['worker']==proof['worker']and manifest['status']=='passed'and manifest['corrected_module']==h4['corrected_integration']and manifest['native_searches_rerun']==0 and[x['task']for x in manifest['tasks']]==list(range(32)),'Incomplete Rfam manifest')
 old=load(h4['original_worker'],'frozen_functional_input_reader');oldplan=read(h4['original_plan']);oldledger=read(h4['original_execution'])
 oldctx=dict(plan=oldplan,planref=h4['original_plan'],ledger=oldledger,ledgerref=old.reference(h4['original_execution']['path']),source=h4['original_worker'],fa=oldplan['functional_annotation'],role='integrate')
 need(oldctx['ledgerref']['sha256']==h4['original_execution']['sha256'],'Functional ledger changed')
 refs,prep,tools=old.prepared(oldctx);pred,pp=old.receipt(oldctx,'orf_predict');evidence={k:[]for k in ['interproscan','eggnog']};inputs=[pp,p['rfam_proof'],summed['homology']];tables=[]
 for item in manifest['tasks']:
  v=read(item['proof']);need(v['status']=='passed'and v['task']==item['task']and v['table']==item['table']and v['corrected_module']==h4['corrected_integration']and v['rfam_format']==h4['rfam_format'],'Rfam table proof changed');bound(item['table']);tables.append(item['table'])
 for role in evidence:
  for t in range(32):
   v,r=old.receipt(oldctx,role,t);evidence[role].append(v['outputs']['result']);inputs.append(r)
 cfg=dict(schema='functional_annotation_integration_v1',assembly=dict(path=h4['final']['path'],sha256=h4['final']['sha256'],expected_transcripts=700854,expected_bases=251431570),transdecoder={k:pred['outputs'][k]for k in ['proteins','cds','gff3']},homology_completion=summed['homology'],homology_task_count=32,interpro=evidence['interproscan'],eggnog=evidence['eggnog'],rfam=tables,rfam_format=h4['rfam_format'])
 if oldctx['fa'].get('native_gene_map'):cfg['native_gene_map']=oldctx['fa']['native_gene_map']
 if refs.get('rfam_metadata'):cfg['rfam_family_metadata']=refs['rfam_metadata']
 put(stage/'integration.config.json',cfg);module=load(h4['corrected_integration'],'frozen_integration');result=module.run(cfg,stage/'evidence');need(result['status']=='integrated_evidence_complete_pending_scientific_review','Incomplete integration')
 old.recheck_references(refs,tools)
 return dict(outputs={k:ref(stage/'evidence'/k)for k in ['completion.json','transcript_annotation.tsv','protein_transcript_map.tsv','homology_subject_evidence.tsv','evidence.sqlite']},inputs=inputs,counts=dict(transcripts=700854,rfam_tables=32),taxonomy_filtering_performed=False,expression_testing_performed=False)
def execute(planref,role):
 ctx=context(planref,role);RUN.mkdir(exist_ok=True);(RUN/'stages').mkdir(exist_ok=True);(RUN/'locks').mkdir(exist_ok=True)
 with (RUN/'locks'/role).open('a')as lock:
  fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB);stage=RUN/'stages'/role;stage.mkdir(exist_ok=False);start=dict(**base(ctx),started_utc=now());put(stage/'start.json',start)
  try:
   result=globals()[role](ctx,stage)
   for x in [planref,ctx['ledgerref'],ctx['source']]:bound(x)
   put(stage/'completion.json',dict(**start,status='passed',completed_utc=now(),**result))
  except BaseException as error:
   put(stage/'failure.json',dict(**start,status='failed',failed_utc=now(),error_type=type(error).__name__,error=str(error)));raise
if __name__=='__main__':
 parser=argparse.ArgumentParser();parser.add_argument('plan');parser.add_argument('sha256');parser.add_argument('role',choices=RESOURCES);x=parser.parse_args();execute(dict(path=x.plan,sha256=x.sha256),x.role)
