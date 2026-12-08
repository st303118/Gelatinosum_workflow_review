#!/usr/bin/env python3
"""Source-bound preparation only: input/reference audit, mixed index, evidence census.
No host classification/selection, real-read quantification or expression testing.
"""
import argparse,collections,csv,datetime,fcntl,hashlib,importlib.util,io,json,math,os,random,stat,subprocess,sys
from pathlib import Path
sys.dont_write_bytecode=True
R=Path('/scratch/stiwar30/Gelatinosum_RNASeq_fresh_20261028')
H=Path('/home/stiwar30/Gelatinosum_RNASeq_archive_20261029/history/host_nextphase_preparation_v1_20261120')
RUN=R/'runs/host_nextphase_preparation_v1_20261120'
RES={'readiness':(2,'8G','01:00:00'),'quant_index':(16,'64G','04:00:00'),'evidence_review':(1,'16G','04:00:00')}
COLS=['transcript_id','assembly_group_id_not_validated_gene','length_nt','function_evidence_class','interpretation_status','taxonomic_bin','ORFs_json','NR_json','SwissProt_json','domains_json','orthology_json','Rfam_json','review_flags_json']
KINDS=['ORF','NR','SwissProt','domain','orthology','Rfam']
def need(v,msg):
 if not v:raise RuntimeError(msg)
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def ident(p):
 s=Path(p).stat();return dict(inode=s.st_ino,size=s.st_size,mtime_ns=s.st_mtime_ns,mode=s.st_mode)
def digest(p):
 p=Path(p);before=ident(p);h=hashlib.sha256()
 with p.open('rb')as f:
  for b in iter(lambda:f.read(4*1024**2),b''):h.update(b)
 need(ident(p)==before,'File changed while hashing');return h.hexdigest()
def ref(p):return dict(path=str(p),sha256=digest(p))
def bound(r):
 p=Path(r['path']);need(p.is_absolute()and '..'not in p.parts,'Noncanonical path')
 need(not any(x.is_symlink()for x in [p,*p.parents]),'Unexpected symlink in bound evidence');need(digest(p)==r['sha256'],'Checksum mismatch '+str(p));return p
def read(r):
 p=bound(r);need(p.stat().st_size<32*1024**2,'Oversized JSON metadata');return json.loads(p.read_bytes())
def put(p,v):
 with Path(p).open('xb')as f:f.write((json.dumps(v,indent=2,sort_keys=True)+'\n').encode());f.flush();os.fsync(f.fileno())
 fd=os.open(Path(p).parent,os.O_RDONLY|os.O_DIRECTORY);os.fsync(fd);os.close(fd)
def load(r,name):
 p=bound(r);s=importlib.util.spec_from_file_location(name,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);bound(r);return m
def accounting(job):
 p=subprocess.run(['sacct','-n','-P','-j',job,'--format=JobID%64,State%64,ExitCode'],text=True,capture_output=True,timeout=20);need(p.returncode==0,'Accounting query failed');v={}
 for line in p.stdout.splitlines():
  if line.strip():
   a=line.split('|');need(len(a)==3 and a[0]not in v,'Malformed accounting');v[a[0]]=a[1:]
 for suffix in ['','.batch','.extern']:need(v.get(job+suffix)==['COMPLETED','0:0'],'Missing actual successful prerequisite '+job+suffix)
 need(all(x==['COMPLETED','0:0']for x in v.values()),'Unsuccessful prerequisite step');return p.stdout
def logrun(argv,folder,label):
 put(folder/(label+'.command.json'),dict(argv=argv,started_utc=now()))
 with(folder/(label+'.log')).open('xb')as f:r=subprocess.run(argv,cwd=folder,stdout=f,stderr=subprocess.STDOUT,check=False)
 put(folder/(label+'.result.json'),dict(argv=argv,returncode=r.returncode,finished_utc=now()));need(r.returncode==0,'Native command failed: '+label)
def fasta_metrics(p,expected_sha):
 before=ident(p);h=hashlib.sha256();lengths={};name=None
 with Path(p).open('rb')as f:
  for line in f:
   h.update(line)
   if line.startswith(b'>'):
    name=line[1:].split()[0].decode();need(name and name not in lengths,'Duplicate/empty FASTA identifier');lengths[name]=0
   else:need(name is not None,'Sequence without header');lengths[name]+=len(line.strip())
 need(h.hexdigest()==expected_sha and ident(p)==before,'Protected FASTA changed');need(all(lengths.values()),'Empty sequence');return lengths
def context(planref,role):
 p=read(planref);need(p['schema']=='host_nextphase_preparation_plan_v1'and p['home']==str(H)and p['run']==str(RUN),'Wrong preparation namespace');need(p['scope']==dict(classification=False,sequence_selection=False,real_read_quantification=False,expression_testing=False),'Preparation scope differs')
 need(os.getuid()==1907640 and role in RES,'Wrong owner/role');need(os.environ.get('BASH_ENV')=='/usr/share/lmod/lmod/init/bash','Module initialization changed')
 for s in p['sources']:bound(s)
 source=next(s for s in p['sources']if s['path']==__file__);ledgerref=ref(H/'inputs/execution.json');need(ledgerref['sha256']==(H/'inputs/execution.json.sha256').read_text().strip(),'Ledger checksum differs');l=read(ledgerref)
 need(l['plan']==planref and l['jobs'][role]==os.environ.get('SLURM_JOB_ID')and not os.environ.get('SLURM_ARRAY_TASK_ID'),'Unregistered allocation');need(os.environ.get('SLURM_CPUS_PER_TASK')==str(RES[role][0]),'CPU allocation differs')
 return dict(plan=p,planref=planref,ledger=l,ledgerref=ledgerref,source=source,role=role,job=l['jobs'][role])
def synthetic_controls(folder):
 rng=random.Random(20261120);a=''.join(rng.choice('ACGT')for _ in range(300));c=''.join(rng.choice('ACGT')for _ in range(300));fa=folder/'synthetic.fa';fa.write_text('>control_A\n'+a+'\n>control_B_identical\n'+a+'\n>control_C\n'+c+'\n');fq=folder/'synthetic.fastq'
 with fq.open('w')as f:
  for i in range(80):
   seq=(a if i<40 else c)[20+i%60:95+i%60];f.write('@synthetic_'+str(i)+'\n'+seq+'\n+\n'+'I'*75+'\n')
 return fa,fq
def validate_toy_quant(path):
 with Path(path).open()as f:rows=list(csv.DictReader(f,delimiter='\t'))
 need({x['Name']for x in rows}=={'control_A','control_B_identical','control_C'}and len(rows)==3,'Duplicate target IDs were dropped')
 counts={x['Name']:float(x['NumReads'])for x in rows};need(all(math.isfinite(x)and x>=0 for x in counts.values()),'Invalid synthetic counts');need(abs(sum(counts.values())-80)<.01,'Synthetic fragment conservation failed');need(abs(counts['control_C']-40)<.5 and abs(counts['control_A']+counts['control_B_identical']-40)<.5,'Synthetic ambiguous/unique fragment accounting failed');return counts
def readiness(ctx,stage):
 p=ctx['plan'];old=read(p['original_plan']);qc=load(next(x for x in old['sources']if x['path'].endswith('/postassembly_qc_fr_native02_v1_20261108.py')),'frozen_qc_input_reader');rows=qc.corrected_rows(old)
 for row in rows:qc.verify_read_inputs(old,row['outputs'])
 need(sum(x['passing_pairs']for x in rows)==296931057 and sum(sum(x['orphan_read_counts'].values())for x in rows)==8120328,'Full corrected library accounting differs')
 with(stage/'sample_design.csv').open('x',newline='')as f:
  w=csv.writer(f);w.writerow(['sample','condition','flask_label','individuals_nested_in_one_flask','corrected_pairs','corrected_orphan_reads'])
  for row in rows:
   s=row['sample'];w.writerow([s,s[0],s[0]+'_shared_flask',True,row['passing_pairs'],sum(row['orphan_read_counts'].values())])
 tax=[];matches=[]
 for rec in p['taxonomy_files']:
  path=Path(rec['path']);need(ident(path)==rec['identity'],'Taxonomy snapshot metadata changed');item=dict(**ref(path),identity=ident(path));tax.append(item)
  if path.name=='names.dmp':
   with path.open()as f:
    for line in f:
     a=[x.strip()for x in line.split('|')]
     if any(q in a[1].casefold()for q in ['batrachosperm','rhodophyta','bacillariophy','chlorophyta','sheathia','kumanoa']):matches.append(dict(taxid=a[0],name=a[1],name_class=a[3]))
     need(len(matches)<=20000,'Taxonomy name inventory exceeded bound')
 salmon=bound(p['salmon']);logrun([str(salmon),'--version'],stage,'salmon_version');need('salmon 1.10.3'in(stage/'salmon_version.log').read_text(),'Different installed Salmon version')
 toy=stage/'controls';toy.mkdir();fa,fq=synthetic_controls(toy);logrun([str(salmon),'index','-t',str(fa),'-i',str(toy/'index'),'-k','25','--keepDuplicates','-p','2'],toy,'index')
 info=json.loads((toy/'index/info.json').read_text());need(info['keep_duplicates']is True and info['k']==25,'Installed index did not honor duplicate/k settings')
 logrun([str(salmon),'quant','-i',str(toy/'index'),'-l','U','-r',str(fq),'-p','2','--fldMean','100','--fldSD','10','-o',str(toy/'quant')],toy,'quant');counts=validate_toy_quant(toy/'quant/quant.sf')
 put(stage/'reference_readiness.json',dict(taxonomy_files=tax,names_of_interest=matches,note='Taxonomy catalog presence does not prove corresponding protein-reference coverage. Existing file timestamps are not verified release dates. No new references downloaded.',quantification_gate='Synthetic duplicate target/count control only; real paired/orphan/strand handling remains unvalidated.'))
 return dict(outputs=dict(reference_readiness=ref(stage/'reference_readiness.json'),sample_design=ref(stage/'sample_design.csv')),counts=dict(libraries=12,corrected_pairs=296931057,corrected_orphan_reads=8120328),toy_counts=counts,quantification_ready=False)
def own(ctx,role):
 v=read(ref(RUN/'stages'/role/'completion.json'));need(v['status']=='passed'and v['role']==role and v['worker']==ctx['source']and v['plan']==ctx['planref']and v['ledger']==ctx['ledgerref']and v['job_id']==ctx['ledger']['jobs'][role],'Detached preparation prerequisite');accounting(ctx['ledger']['jobs'][role]);return v
def quant_index(ctx,stage):
 own(ctx,'readiness');p=ctx['plan'];lengths=fasta_metrics(p['final']['path'],p['final']['sha256']);need(len(lengths)==700854 and sum(lengths.values())==251431570,'Mixed reference record/base count differs');salmon=bound(p['salmon']);index=stage/'index'
 logrun([str(salmon),'index','-t',p['final']['path'],'-i',str(index),'-k','25','--keepDuplicates','-p','16'],stage,'full_mixed_index');info=json.loads((index/'info.json').read_text());version=json.loads((index/'versionInfo.json').read_text());need(info['keep_duplicates']is True and info['k']==25 and version['salmonVersion']=='1.10.3','Unexpected full index settings')
 manifest=[]
 for path in sorted(index.iterdir()):
  need(path.is_file()and not path.is_symlink(),'Unexpected index directory/symlink');manifest.append(dict(**ref(path),identity=ident(path)))
 put(stage/'index_manifest.json',dict(final=p['final'],index_info=info,index_version=version,files=manifest,expected_transcript_ids=700854,production_read_quantification_performed=False,paired_orphan_strand_pilot_still_required=True));return dict(outputs=dict(index_manifest=ref(stage/'index_manifest.json')),counts=dict(transcripts=700854),quantification_ready=False)
def census_row(row):
 need(len(row)==13,'Wrong master-table field count');length=int(row[2]);need(length>0 and row[4]=='not_manually_reviewed'and row[5]=='not_assessed','Unexpected master semantics or pre-existing taxonomic selection')
 orfs,nr,sw,dom,orth,rf,flags=[json.loads(row[i])for i in range(6,13)];need(isinstance(nr,dict)and isinstance(sw,dict)and all(isinstance(x,list)for x in [orfs,dom,orth,rf,flags]),'Wrong evidence field types')
 members=[('ORF',bool(orfs)),('NR',nr['subjects']>0),('SwissProt',sw['subjects']>0),('domain',bool(dom)),('orthology',bool(orth)),('Rfam',any(x['eligible_family_evidence']for x in rf))]
 ids=[]
 for rec in [nr,sw]:
  need(isinstance(rec['taxids'],list),'TaxID list required');s=set(rec['taxids']);need(all(isinstance(x,str)and x.isdigit()and int(x)>0 for x in s),'Invalid reported TaxID');ids.append(s)
 return dict(id=row[0],length=length,classification=row[3],members=members,combination='+'.join(k for k,v in members if v)or'none',nr_taxids=ids[0],sw_taxids=ids[1],flags=flags)
def scan_master(path,expected,expected_sha):
 before=ident(path);h=hashlib.sha256();seen=set();classes=collections.Counter();members=collections.Counter({k:0 for k in KINDS});combinations=collections.Counter();flags=collections.Counter();tax_nr=collections.Counter();tax_sw=collections.Counter();tax_any=collections.Counter();ambiguity=collections.Counter()
 csv.field_size_limit(64*1024**2)
 with Path(path).open('rb')as f:
  def lines():
   for raw in f:h.update(raw);yield raw.decode('utf-8')
  reader=csv.reader(lines(),delimiter='\t');need(next(reader)==COLS,'Master table header differs')
  for row in reader:
   v=census_row(row);tx=v['id'];need(tx in expected and tx not in seen and v['length']==expected[tx],'Missing/duplicate/wrong transcript identity or length');seen.add(tx);classes[v['classification']]+=1;combinations[v['combination']]+=1;flags.update(v['flags'])
   for k,present in v['members']:members[k]+=int(present)
   tax_nr.update(v['nr_taxids']);tax_sw.update(v['sw_taxids']);union=v['nr_taxids']|v['sw_taxids'];tax_any.update(union);n=len(union);ambiguity['0'if n==0 else'1'if n==1 else'2_to_5'if n<=5 else'6_or_more']+=1
 need(seen==set(expected)and ident(path)==before and h.hexdigest()==expected_sha,'Master coverage/identity/checksum differs')
 return dict(transcripts=len(seen),evidence_classes=dict(classes),transcript_evidence_counts=dict(members),evidence_combinations=dict(combinations),review_flags=dict(flags),reported_taxid_count_per_transcript=dict(ambiguity)),tax_nr,tax_sw,tax_any
def evidence_review(ctx,stage):
 p=ctx['plan'];account=accounting('1705349');oldplan=read(p['integration_plan']);oldledger=read(p['integration_execution']);need(oldledger['jobs']['integrate']=='1705349','Wrong integration allocation');root=Path(oldplan['run'])/'stages/integrate';proofref=ref(root/'completion.json');proof=read(proofref)
 worker=next(x for x in oldplan['sources']if x['path'].endswith('/nr_recovery_v3_20261116.py'));bound(worker)
 need(proof['status']=='passed'and proof['schema']=='nr_recovery_stage_v1'and proof['role']=='integrate'and proof['job_id']=='1705349'and proof['worker']==worker and proof['plan']==p['integration_plan']and proof['ledger']==p['integration_execution'],'Wrong integration proof')
 innerref=proof['outputs']['completion.json'];inner=read(innerref);need(inner['status']=='integrated_evidence_complete_pending_scientific_review'and inner['transcripts']==700854 and inner['assembly_sha256']==p['final']['sha256'],'Wrong final integrated report');need(all(inner.get(k)is False for k in ['taxonomy_assignment_performed','taxonomy_filtering_performed','transcript_filtering_performed','expression_testing_performed']),'Scientific scope was changed')
 master=inner['outputs']['transcript_annotation.tsv'];need(proof['outputs']['transcript_annotation.tsv']==dict(path=master['path'],sha256=master['sha256'])and Path(master['path'])==root/'evidence/transcript_annotation.tsv'and Path(master['path']).stat().st_size==master['size'],'Detached master output')
 expected=fasta_metrics(p['final']['path'],p['final']['sha256']);summary,nr,sw,anyids=scan_master(master['path'],expected,master['sha256'])
 for key in ['transcripts','evidence_classes','transcript_evidence_counts','evidence_combinations']:need(summary[key]==inner[key],'Coverage census disagrees with producer '+key)
 put(stage/'annotation_coverage.json',dict(**summary,integration_proof=proofref,master_table=dict(path=master['path'],sha256=master['sha256']),source_final=p['final'],length_stratified_evidence=inner['length_stratified_evidence'],input_rows=inner['input_rows'],assigned_host_tiers=False,note='Reported TaxIDs are candidate homology evidence, not organism assignments, abundance, purity or validated confidence tiers.'))
 with(stage/'reported_taxid_census.tsv').open('x')as f:
  w=csv.writer(f,delimiter='\t');w.writerow(['reported_taxid','transcripts_with_NR_evidence','transcripts_with_SwissProt_evidence','transcripts_with_either_source'])
  for taxid in sorted(anyids,key=int):w.writerow([taxid,nr[taxid],sw[taxid],anyids[taxid]])
 put(stage/'parent_accounting.json',dict(job_id='1705349',accounting=account));return dict(outputs=dict(annotation_coverage=ref(stage/'annotation_coverage.json'),reported_taxid_census=ref(stage/'reported_taxid_census.tsv')),counts=dict(transcripts=700854,reported_taxids=len(anyids)),classification_performed=False)
def execute(planref,role):
 ctx=context(planref,role);RUN.mkdir(exist_ok=True);(RUN/'stages').mkdir(exist_ok=True);(RUN/'locks').mkdir(exist_ok=True)
 with(RUN/'locks'/role).open('a')as f:
  fcntl.flock(f,fcntl.LOCK_EX|fcntl.LOCK_NB);stage=RUN/'stages'/role;stage.mkdir(exist_ok=False);start=dict(schema='host_nextphase_preparation_stage_v1',role=role,job_id=ctx['job'],plan=ctx['planref'],ledger=ctx['ledgerref'],worker=ctx['source'],started_utc=now());put(stage/'start.json',start)
  try:
   result=globals()[role](ctx,stage)
   for r in [planref,ctx['ledgerref'],ctx['source']]:bound(r)
   put(stage/'completion.json',dict(**start,status='passed',completed_utc=now(),**result))
  except BaseException as e:put(stage/'failure.json',dict(**start,status='failed',failed_utc=now(),error_type=type(e).__name__,error=str(e)));raise
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('plan');a.add_argument('sha256');a.add_argument('role',choices=RES);x=a.parse_args();execute(dict(path=x.plan,sha256=x.sha256),x.role)
