"""Parallel existing-evidence audits, followed by reversible all-transcript tiers."""
import collections,concurrent.futures,csv,fcntl,functools,gzip,hashlib,json,math,multiprocessing,os,sqlite3,subprocess,sys,time
from pathlib import Path
csv.field_size_limit(64*1024**2)
from redalgal_calibration_common_v2_20261122 import need,read,ref,put,identity,now,accounting
from redalgal_reference_calibration_v2_20261122 import Taxonomy,GROUPS
from calibration_summary_stream_v1_20261123 import hashed_lines
from host_tiers_rules_v1_20261123 import Query,parse_row,empty,classify_tier,accession,TIERS
ROOT=Path('/scratch/stiwar30/Gelatinosum_RNASeq_fresh_20261028');HOME=Path('/home/stiwar30/Gelatinosum_RNASeq_archive_20261029/history/host_tiers_v1_20261123');RUN=ROOT/'runs/host_tiers_v1_20261123'
def progress(d,**v):
 tmp=d/'progress.tmp';put(tmp,dict(observed_utc=now(),**v));os.replace(tmp,d/'progress.json')
def sources(p):
 for s in p['sources']:need(ref(s['path'])==s,'Source changed')
def context(role):
 pr=ref(HOME/'inputs/plan.json');p=read(pr);er=ref(HOME/'inputs/execution.json');e=read(er);need(p['schema']=='host_tiers_plan_v1' and e['plan']==pr,'Wrong plan/ledger');sources(p)
 task=int(os.environ['SLURM_ARRAY_TASK_ID']) if role=='transfer' else None;job=e['jobs'][role];actual=job+'_'+str(task) if task is not None else job
 need(os.getuid()==1907640 and os.environ.get('BASH_ENV')=='/usr/share/lmod/lmod/init/bash','Wrong owner/environment');need(os.environ.get('SLURM_CPUS_PER_TASK')==str(p['resources'][role]['cpus']),'Wrong CPU allocation')
 need((os.environ.get('SLURM_ARRAY_JOB_ID')==job and task in range(32)) if task is not None else os.environ.get('SLURM_JOB_ID')==job,'Wrong allocation');RUN.mkdir(exist_ok=True);d=RUN/(role+('_'+str(task).zfill(2) if task is not None else ''));d.mkdir()
 put(d/'start.json',dict(role=role,task=task,job_id=actual,plan=pr,ledger=er,started_utc=now(),sources=p['sources']));return p,pr,er,e,d,task,actual

def taxon_classifier(p):
 for item in p['taxonomy_files']:need(identity(item['path'])==item['identity'],'Taxonomy identity changed')
 tax=Taxonomy(Path(p['taxonomy_files'][0]['path']).parent)
 @functools.lru_cache(maxsize=200000)
 def classify(t):
  lin=set(tax.lineage(t));return next((n for n,i in GROUPS if i in lin),None)
 return classify

def fasta_lengths(item):
 need(identity(item['path'])==item['identity'],'Query chunk identity changed');need(ref(item['path'])['sha256']==item['sha256'],'Query chunk checksum changed');out={};key=None
 with Path(item['path']).open() as f:
  for line in f:
   if line.startswith('>'):
    key=line[1:].split()[0];need(key not in out,'Duplicate query ID');out[key]=0
   else:need(key is not None,'FASTA sequence without ID');out[key]+=len(line.strip())
 need(len(out)==item['transcripts'] and sum(out.values())==item['bases'] and all(n>0 for n in out.values()),'Query count/lengths differ');return out

def parse_file(item,lengths,classify,kind,d):
 before=identity(item['path']);need(before==item['identity'],'Hit input changed');out={};current=None;acc=None;rows=0
 with hashed_lines(item['path']) as (lines,digest):
  for line in lines:
   q,h=parse_row(line,lengths,classify)
   if q!=current:
    if current is not None:out[current]=acc.result(kind)
    need(q not in out,'Noncontiguous query group; refuse unsafe streaming');current=q;acc=Query()
   acc.add(h);rows+=1
   if rows%1000000==0:progress(d,phase=kind,rows=rows,bytes_read=digest.bytes_read,source_size=before['size'])
  if current is not None:out[current]=acc.result(kind)
  need(digest.bytes_read==before['size'] and digest.hash.hexdigest()==item['sha256'] and rows==item['rows'],'Completed hit file checksum/row count differs')
 need(identity(item['path'])==before,'Hit file changed during scan');return out,rows

def transfer(p,d,task):
 classify=taxon_classifier(p);pair=p['homology_tasks'][str(task)];lengths=fasta_lengths(pair['nr']['query']);need(pair['nr']['query']==pair['swissprot']['query'],'NR/Swiss query chunks differ');nr,n=parse_file(pair['nr']['hits'],lengths,classify,'nr',d);sw,s=parse_file(pair['swissprot']['hits'],lengths,classify,'swissprot',d);counts=collections.Counter()
 path=d/'query_evidence.jsonl.gz'
 with gzip.open(path,'xt') as f:
  for q,L in lengths.items():
   a=nr.get(q,empty('nr'));b=sw.get(q,empty('swissprot'));v=dict(transcript=q,length=L,nr=a,swissprot=b);f.write(json.dumps(v,separators=(',',':'),sort_keys=True)+'\n');counts['transcripts']+=1;counts['any_red_NR']+=a['any_red_hit'];counts['any_red_Swiss']+=b['any_red_hit'];counts['any_red_union']+=a['any_red_hit'] or b['any_red_hit'];counts['HSP_policy_dependent']+=a['HSP_policy_dependent'] or b['HSP_policy_dependent'];counts['coverage_policy_dependent']+=a['coverage_policy_dependent'] or b['coverage_policy_dependent'];counts['NR_window_insufficient']+=a['rows']>0 and not a['NR_window_sufficient']
 return dict(outputs=dict(query_evidence=ref(path)),counts=dict(counts),input_rows=dict(nr=n,swissprot=s),transfer_scope='Reported-evidence best-HSP/geometry/window audit; not proof of native search-heuristic equivalence or natural-transcript biological accuracy',searches_repeated=False)

def master_rows(p):
 item=p['master'];need(identity(item['path'])==item['identity'],'Master identity changed');before=identity(item['path'])
 with hashed_lines(item['path']) as (lines,digest):
  reader=csv.DictReader(lines,delimiter='\t');need(reader.fieldnames==p['master_header'],'Master schema changed')
  for row in reader:yield row
  need(digest.hash.hexdigest()==item['sha256'] and digest.bytes_read==before['size'],'Master checksum incomplete/mismatch')
 need(identity(item['path'])==before,'Master changed during scan')

def census(p,d,classify):
 counts=collections.Counter();seen=set()
 for row in master_rows(p):
  q=row['transcript_id'];need(q not in seen,'Duplicate master ID');seen.add(q);flags=[]
  for kind,key in [('NR','NR_json'),('Swiss','SwissProt_json')]:
   v=json.loads(row[key]);red=any(classify(int(t))=='Rhodophyta' for t in v['taxids']);flags.append(red);counts['any_'+kind+'_hit']+=v['subjects']>0;counts['any_red_'+kind]+=red
  counts['any_red_union']+=any(flags);counts['red_in_both_sources']+=all(flags);counts['transcripts']+=1
 need(counts['transcripts']==700854,'Master census count differs');put(d/'red_algal_hit_census.json',dict(schema='unique_red_algal_hit_census_v1',counts=dict(counts),source=p['master'],meaning='Unique original assembly transcripts having at least one reported TaxID in Rhodophyta; conflicting/mixed hits included; not host assignments or gene counts',observed_utc=now()));return dict(counts)

def compartment(p,d,task):
 classify=taxon_classifier(p);counts=census(p,d,classify);progress(d,phase='curated_genome_compartment_metadata',census=counts)
 request=dict(base_url='https://rest.uniprot.org',path='uniprotkb/stream',params=dict(query='reviewed:true',format='tsv',fields='accession,organism_id,encoded_in,sequence'),response_format='text',timeout_sec=300,save_raw=True,raw_output_path=str(d/'reviewed_reference_metadata.tsv'))
 put(d/'uniprot.request.json',request)
 proc=subprocess.run([p['python'], '-B',str(HOME/'scripts/uniprot_rest_request_pinned.py')],input=json.dumps(request),text=True,capture_output=True,timeout=900);put(d/'uniprot.return.json',dict(returncode=proc.returncode,stdout=proc.stdout[:8000],stderr=proc.stderr[-4000:]));need(proc.returncode==0 and json.loads(proc.stdout)['ok'] is True,'Curated reference metadata acquisition failed')
 raw=d/'reviewed_reference_metadata.tsv';need(1000<raw.stat().st_size<512*1024**2,'Reference metadata response outside bound');db=sqlite3.connect(d/'compartment.sqlite');db.execute('CREATE TABLE current(acc TEXT PRIMARY KEY,taxid INTEGER,encoding TEXT,seqsha TEXT)');n=0
 with raw.open() as f:
  it=csv.reader(f,delimiter='\t');header=next(it);need(len(header)==4 and header[0]=='Entry' and header[-1]=='Sequence','Unexpected UniProt metadata schema')
  for a in it:
   need(len(a)==4 and a[0] and a[1].isdigit() and a[3],'Malformed reference metadata');db.execute('INSERT INTO current VALUES(?,?,?,?)',(a[0],int(a[1]),a[2],hashlib.sha256(a[3].upper().encode()).hexdigest()));n+=1
 db.commit();need(n>=100000,'Incomplete reviewed-protein metadata');test=db.execute('SELECT encoding FROM current WHERE acc=?',('P28540',)).fetchone();need(test and 'chloroplast' in test[0].lower(),'Known chloroplast control missing')
 for item in p['reference_manifest']['swissprot'].values():need(identity(item['path'])=={k:item[k] for k in ('inode','size','mtime_ns','mode')} if 'mode' in item else all(identity(item['path'])[k]==item[k] for k in ('inode','size','mtime_ns')),'Frozen Swiss reference changed')
 need(ref(p['blastdbcmd']['path'])==p['blastdbcmd'],'Reference extraction binary changed');a=[p['blastdbcmd']['path'],'-db','/data/datasets/community/blast_new/swissprot','-entry','all','-outfmt','%a\t%T\t%s'];put(d/'reference_extract.command.json',dict(argv=a,started_utc=now()));db.execute('CREATE TABLE catalog(acc TEXT PRIMARY KEY,encoding TEXT,matched INTEGER,taxid INTEGER)');native=0;matched=0;explicit=0
 with (d/'reference_extract.stderr').open('xb') as err:
  child=subprocess.Popen(a,stdout=subprocess.PIPE,stderr=err,text=True)
  for line in child.stdout:
   vals=line.rstrip('\n').split('\t');need(len(vals)==3,'Unexpected reference-extraction schema');acc=accession(vals[0]);seqsha=hashlib.sha256(vals[2].upper().encode()).hexdigest();v=db.execute('SELECT encoding,seqsha FROM current WHERE acc=?',(acc,)).fetchone();same=bool(v and v[1]==seqsha);encoding=v[0] if v else None;native+=1;matched+=same;explicit+=same and bool(encoding);tid=int(vals[1].split(';')[0]) if vals[1].split(';')[0].isdigit() else 0
   db.execute('INSERT OR IGNORE INTO catalog VALUES(?,?,?,?)',(acc,encoding,int(same),tid))
  rc=child.wait(timeout=30)
 need(rc==0 and native==p['reference_manifest']['swissprot_metadata']['number-of-sequences'],'Native reference extraction incomplete');put(d/'reference_extract.return.json',dict(returncode=rc,records=native,completed_utc=now()));known=db.execute('SELECT encoding,matched FROM catalog WHERE acc=?',('P28540',)).fetchone();need(known and known[1]==1 and 'chloroplast' in known[0].lower(),'Known chloroplast accession did not match frozen reference sequence');db.commit();db.close()
 for item in p['reference_manifest']['swissprot'].values():need(all(identity(item['path'])[k]==item[k] for k in ('inode','size','mtime_ns')),'Swiss reference changed while auditing')
 return dict(outputs=dict(catalog=ref(d/'compartment.sqlite'),reference_metadata=ref(raw),hit_census=ref(d/'red_algal_hit_census.json')),counts=dict(current_reviewed=n,frozen_reference_records=native,sequence_matched=matched,sequence_matched_nonempty_encoding=explicit),interpretation='Only exact sequence-matched metadata supports positive compartment annotation; blank/absent annotation remains unknown, not nuclear. Current retrieval is a versioned annotation supplement, not a new sequence search.',searches_repeated=False)

_TIER_MAP=None;_LENGTH_MAP=None
def quant_summary(item):
 proof=read(item['receipt']);need(proof['status']=='passed' and proof['sample']==item['sample'] and proof['outputs']['quant']==item['quant'],'Wrong quantification receipt');tot=collections.defaultdict(lambda:[0.,0.,0]);seen=set()
 with hashed_lines(item['quant']['path']) as (lines,digest):
  reader=csv.DictReader(lines,delimiter='\t');need(reader.fieldnames==['Name','Length','EffectiveLength','TPM','NumReads'],'Quantification schema changed')
  for a in reader:
   q=a['Name'];need(q in _TIER_MAP and q not in seen and int(a['Length'])==_LENGTH_MAP[q],'Quantification ID/length differs');seen.add(q);t=_TIER_MAP[q];nr=float(a['NumReads']);tpm=float(a['TPM']);need(math.isfinite(nr) and math.isfinite(tpm) and nr>=0 and tpm>=0,'Invalid abundance');tot[t][0]+=nr;tot[t][1]+=tpm;tot[t][2]+=1
  need(digest.hash.hexdigest()==item['quant']['sha256'],'Quantification checksum changed')
 need(len(seen)==len(_TIER_MAP)==proof['counts']['transcripts'] and abs(sum(v[0] for v in tot.values())-proof['counts']['mapped_fragments'])<1 and abs(sum(v[1] for v in tot.values())-1000000)<1,'Quantification coverage/conservation differs');return dict(sample=item['sample'],tiers=dict(tot),estimated_fragments=sum(v[0] for v in tot.values()),TPM_sum=sum(v[1] for v in tot.values()),source=item['quant'])

def prior(p,pr,er,role,task=None):
 name=role+('_'+str(task).zfill(2) if task is not None else '');r=ref(RUN/name/'completion.json');v=read(r);need(v['status']=='passed' and v['plan']==pr and v['ledger']==er and v['role']==role and v['task']==task,'Unbound stage completion');accounting(v['job_id']);return v

def tiers(p,d,task):
 global _TIER_MAP,_LENGTH_MAP
 pr=ref(HOME/'inputs/plan.json');er=ref(HOME/'inputs/execution.json');c=prior(p,pr,er,'compartment');need(ref(c['outputs']['catalog']['path'])==c['outputs']['catalog'],'Catalog changed');db=sqlite3.connect('file:'+c['outputs']['catalog']['path']+'?mode=ro&immutable=1',uri=True);catalog={a:(enc,match) for a,enc,match in db.execute('SELECT acc,encoding,matched FROM catalog')};db.close();evidence={};audits=collections.Counter()
 for n in range(32):
  v=prior(p,pr,er,'transfer',n);item=v['outputs']['query_evidence'];need(ref(item['path'])==item,'Transfer evidence changed')
  with gzip.open(item['path'],'rt') as f:
   for line in f:
    x=json.loads(line);q=x['transcript'];need(q not in evidence,'Duplicate transfer transcript');evidence[q]=x
  audits.update(v['counts'])
 need(len(evidence)==700854 and audits['transcripts']==700854,'Transfer does not cover entire assembly');counts=collections.Counter();lineages=collections.Counter();raw=collections.Counter();compcounts=collections.Counter();_TIER_MAP={};_LENGTH_MAP={};examples=collections.defaultdict(list);outputs={};fields=['transcript_id','length_nt','tier','supported_lineage','confidence_scope','compartment_status','nuclear_expression_eligible','NR_candidate','SwissProt_candidate','any_red_algal_hit','reason_codes','audit_flags'];files={name:(d/(name+'.tsv')).open('x') for name in ['all_transcript_tiers',*TIERS,'red_algal_hit_transcripts']};writers={name:csv.writer(f,delimiter='\t') for name,f in files.items()}
 for w in writers.values():w.writerow(fields)
 seen=set()
 try:
  for row in master_rows(p):
   q=row['transcript_id'];need(q not in seen and q in evidence,'Missing/duplicate master transcript');seen.add(q);x=evidence.pop(q);need(int(row['length_nt'])==x['length'],'Master/query length differs');nr=x['nr'];sw=x['swissprot'];acs=sw['swiss_accessions'];meta=[catalog.get(a) for a in acs];allmatched=bool(meta) and all(v and v[1] for v in meta);encodings=[v[0].strip() for v in meta if v and v[1] and v[0]];non_nuclear=any(v.lower()!='nuclear' for v in encodings);explicit_nuclear=bool(encodings) and allmatched and len(encodings)==len(meta) and all(v.lower()=='nuclear' for v in encodings);flags=dict(non_nuclear=non_nuclear,explicit_nuclear=explicit_nuclear,all_near_swiss_sequence_matched=allmatched)
   orfs=json.loads(row['ORFs_json']);informative=[a['eligible_best'] for a in (nr,sw) if a['candidate'] not in ('unresolved','unknown_or_mixed') and a['eligible_best']];concordant=False
   if len(orfs)==1 and informative:
    o=orfs[0];concordant=all(('+' if h['qe']>=h['qs'] else '-')==o['strand'] and min(h['qs'],h['qe'])>=o['start_nt']-2 and max(h['qs'],h['qe'])<=o['end_nt']+2 for h in informative)
   flags['orf_concordant']=concordant;flags['orf_geometry_conflict']=len(orfs)==1 and bool(informative) and not concordant
   v=classify_tier(nr,sw,len(orfs),flags);t=v['tier'];isred=nr['any_red_hit'] or sw['any_red_hit'];raw['any_red_NR']+=nr['any_red_hit'];raw['any_red_Swiss']+=sw['any_red_hit'];raw['any_red_union']+=isred;raw['red_in_both_sources']+=nr['any_red_hit'] and sw['any_red_hit'];counts[t]+=1;lineages[v['lineage']]+=1;compcounts[v['compartment']]+=1;counts['nuclear_expression_eligible']+=v['nuclear_expression_eligible'];_TIER_MAP[q]=t;_LENGTH_MAP[q]=x['length'];extra=['draft_evidence_tier_not_calibrated_purity','native_search_equivalence_not_proven']
   if not allmatched:extra.append('Swiss_compartment_evidence_incomplete_or_sequence_mismatch')
   if sw['subject_cap_possible']:extra.append('Swiss_target_cap_possible')
   rec=[q,x['length'],t,v['lineage'],v['confidence_scope'],v['compartment'],str(v['nuclear_expression_eligible']).lower(),nr['candidate'],sw['candidate'],str(isred).lower(),';'.join(v['reason_codes']),';'.join(extra)];writers['all_transcript_tiers'].writerow(rec);writers[t].writerow(rec)
   if isred:writers['red_algal_hit_transcripts'].writerow(rec)
   key=hashlib.sha256(q.encode()).hexdigest();examples[t].append((key,dict(transcript_id=q,nr=nr,swissprot=sw,classification=v,compartment_reference_flags=flags)));examples[t].sort(key=lambda a:a[0]);examples[t]=examples[t][:16]
 finally:
  for f in files.values():f.flush();os.fsync(f.fileno());f.close()
 need(not evidence and len(seen)==sum(counts[t] for t in TIERS)==700854,'Tier coverage is not disjoint/exhaustive');census_value=read(c['outputs']['hit_census']);need(all(raw[k]==census_value['counts'][k] for k in raw),'Master census and raw-hit transfer disagree');put(d/'deterministic_audit_examples.json',dict(selection='16smallestSHA256IDs/tier; notmanualacceptance',examples={t:[v for _,v in vs] for t,vs in examples.items()}));outputs.update({k:ref(d/(k+'.tsv')) for k in files});put(d/'tier_counts.json',dict(transcripts=700854,tiers={t:counts[t] for t in TIERS},raw_red_algal_hit_transcripts=dict(raw),compartments=dict(compcounts),nuclear_expression_eligible=counts['nuclear_expression_eligible'],definition='Counts of transcripts, not genes/species; anyredhit can overlap alternative evidence and is not a host call.',status='draft_tiers_pending_scientific_audit',all_sequences_retained=True,source_assembly=p['final']))
 progress(d,phase='reuse_existing_quantifications',tier_counts=dict(counts));evidence=None;catalog=None
 with concurrent.futures.ProcessPoolExecutor(max_workers=4,mp_context=multiprocessing.get_context('fork')) as pool:qs=list(pool.map(quant_summary,p['quantifications']))
 with (d/'tier_abundance_by_library.tsv').open('x') as f:
  w=csv.writer(f,delimiter='\t');w.writerow(['library','tier','transcripts','estimated_fragments','mixed_reference_TPM_sum','within_library_estimated_fragment_fraction'])
  for q in qs:
   for t in TIERS:
    a=q['tiers'].get(t,[0,0,0]);w.writerow([q['sample'],t,a[2],a[0],a[1],a[0]/q['estimated_fragments']])
 put(d/'quantification_reuse.json',dict(libraries=qs,note='Original common mixed-reference Salmon estimates, potentially fractional; tier sums are RNA representation, not organism/cell abundance or host-normalized expression. No remapping/refitting.'));outputs.update(dict(counts=ref(d/'tier_counts.json'),abundance=ref(d/'tier_abundance_by_library.tsv'),quantification_reuse=ref(d/'quantification_reuse.json'),audit_examples=ref(d/'deterministic_audit_examples.json')))
 return dict(outputs=outputs,counts=dict(counts),raw_red_algal_hits=dict(raw),status_scope='Provisional evidence tiers; core denotes concordant reported Rhodophyta evidence, not species identity or proven nuclear origin. Explicit nuclear eligibility is a separate column; unknown remains false.',all_sequences_retained=True,searches_repeated=False,quantification_repeated=False,expression_testing=False)

def main(role):
 need(role in ('transfer','compartment','tiers'),'Invalid role');p,pr,er,e,d,task,job=context(role)
 with (d/'execution.lock').open('x') as lock:
  fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
  try:
   v=globals()[role](p,d,task);sources(p);put(d/'completion.json',dict(schema='host_tiers_stage_v1',status='passed',role=role,task=task,job_id=job,plan=pr,ledger=er,sources=p['sources'],completed_utc=now(),**v))
  except BaseException as x:put(d/'failure.json',dict(status='failed',role=role,job_id=job,plan=pr,error_type=type(x).__name__,error=str(x),failed_utc=now()));raise
if __name__=='__main__':main(sys.argv[1])
