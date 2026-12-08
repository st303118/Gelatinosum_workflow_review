"""Source-bound reporting of existing annotations and quantifications; no fitting or filtering."""
import array,collections,concurrent.futures,csv,datetime,gzip,hashlib,io,json,math,multiprocessing,os,sys
from pathlib import Path
csv.field_size_limit(64*1024**2)
CLASSES=['red_algal_conservative','red_algal_inclusive_uncertain','other_lineage_supported','taxonomically_unresolved']
FUNCTION={'putative_function_evidence':'functionally_annotated','informative_NR_homology_only':'functionally_annotated','uncharacterized_homology':'partially_characterized','predicted_coding_only':'partially_characterized','domain_only':'partially_characterized','rfam_family_only':'partially_characterized','unresolved_no_evidence':'unannotated'}
SAMPLES=['L2','L3','L7','L8','M2','M6','M7','M8','H1','H2','H7','H8']
CONFLICTS={'additional_red_hit_disagrees_with_NR_or_Swiss_candidate','non_Rhodophyta_eggNOG_seed_also_present'}
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def need(b,s):
 if not b:raise RuntimeError(s)
def put(p,x):p.write_text(json.dumps(x,indent=2)+'\n')
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(1024**2),b''):h.update(b)
 return h.hexdigest()
def ref(p):return dict(path=str(p),sha256=sha(p))
def bound(x):need(sha(x['path'])==x['sha256'],'Source checksum differs: '+x['path']);return Path(x['path'])
def identity(p):
 s=Path(p).stat();return dict(inode=s.st_ino,size=s.st_size,mtime_ns=s.st_mtime_ns)
def lines(x):
 p=Path(x['path']);before=identity(p);h=hashlib.sha256()
 with p.open('rb') as f:
  for b in f:h.update(b);yield b.decode('utf-8')
 need(h.hexdigest()==x['sha256'] and identity(p)==before,'Streaming source changed: '+str(p))
def classify(t,u):
 if u is not None:
  conservative=t['tier'] in ('core','probable') and not (set(u['additional_source_conflict_flags'].split(';'))&CONFLICTS)
  return CLASSES[0 if conservative else 1]
 return CLASSES[2] if t['tier']=='confident_non_target' else CLASSES[3]
def write_table(p,header,rows):
 with p.open('x',newline='') as f:w=csv.writer(f,delimiter='\t');w.writerow(header);w.writerows(rows)
INDEX={};LENGTHS=[];ORIGIN=[];FUNC=[];LINEAGE=[]
def quant(item):
 proof=json.loads(bound(item['receipt']).read_text());need(proof['status']=='passed' and proof['sample']==item['sample'] and proof['outputs']['quant']==item['quant'],'Wrong quantification proof')
 n=len(INDEX);nr=array.array('d',[0.])*n;tpm=array.array('d',[0.])*n;seen=set();sums=collections.defaultdict(lambda:[0.,0.,0]);sets=collections.defaultdict(lambda:[0.,0.,0])
 for a in csv.DictReader(lines(item['quant']),delimiter='\t'):
  q=a['Name'];need(q in INDEX and q not in seen,'Duplicate/unknown quantification ID');seen.add(q);i=INDEX[q];need(int(a['Length'])==LENGTHS[i],'Quantification length differs');x=float(a['NumReads']);y=float(a['TPM']);need(math.isfinite(x) and math.isfinite(y) and x>=0 and y>=0,'Invalid abundance');nr[i]=x;tpm[i]=y
  for dim,key in [('origin',ORIGIN[i]),('function',FUNC[i]),('lineage',LINEAGE[i]),('cross',ORIGIN[i]+'|'+FUNC[i])]:
   z=sums[(dim,key)];z[0]+=x;z[1]+=y;z[2]+=1
  if ORIGIN[i] in CLASSES[:2]:
   z=sets['inclusive'];z[0]+=x;z[1]+=y;z[2]+=1
  if ORIGIN[i]==CLASSES[0]:
   z=sets['conservative'];z[0]+=x;z[1]+=y;z[2]+=1
 total=math.fsum(nr);tp=math.fsum(tpm);need(len(seen)==n==proof['counts']['transcripts'] and abs(total-proof['counts']['mapped_fragments'])<1 and abs(tp-1e6)<1,'Quantification conservation failed')
 return dict(sample=item['sample'],nr=nr,tpm=tpm,sums=dict(sums),sets=dict(sets),assigned_estimated_fragments=total,input_fragments=proof['counts']['input_fragments'],mapped_fragments=proof['counts']['mapped_fragments'],TPM_sum=tp,source=item['quant'],receipt=item['receipt'])
def main(planpath):
 global INDEX,LENGTHS,ORIGIN,FUNC,LINEAGE
 pp=Path(planpath);p=json.loads(pp.read_text());er=json.loads(Path(p['execution_path']).read_text());need(er['plan']==ref(pp) and os.environ.get('SLURM_JOB_ID')==er['job_id'] and os.getuid()==1907640,'Unbound allocation');need(os.environ.get('SLURM_CPUS_PER_TASK')=='4','Wrong CPUs');need(os.environ.get('BASH_ENV')=='/usr/share/lmod/lmod/init/bash','BASH_ENV differs');need(sha(__file__)==p['worker']['sha256'],'Worker changed')
 run=Path(p['run']);run.mkdir();out=run/'results';out.mkdir();(out/'sets').mkdir();put(run/'start.json',dict(job_id=er['job_id'],plan=ref(pp),started_utc=now()))
 try:
  union={a['transcript_id']:a for a in csv.DictReader(bound(p['candidate_evidence']).open(),delimiter='\t')};need(len(union)==35681,'Candidate union count differs');tiers={};counts=collections.Counter();lineages=collections.Counter();cross=collections.Counter();layer=collections.Counter();rawclasses=collections.Counter()
  for a in csv.DictReader(lines(p['tiers']),delimiter='\t'):
   q=a['transcript_id'];need(q not in tiers,'Duplicate tier ID');t=classify(a,union.get(q));tiers[q]=(a,t)
  need(len(tiers)==700854 and set(union)<=set(tiers),'Tier/union coverage differs')
  head=['transcript_id','assembly_group_id_not_validated_gene','length_nt','origin_class','reported_lineage','conservative_red_algal_member','inclusive_red_algal_member','functional_status','integration_evidence_class','compartment_evidence','original_strict_tier','NR_candidate','SwissProt_candidate','any_red_algal_transcript_hit','candidate_sources','original_reason_codes','original_audit_flags','additional_source_conflict_flags','integration_review_flags','ORF_count','NR_subject_count','SwissProt_subject_count','domain_match_count','orthology_record_count','eligible_Rfam_match_count','NR_best_title','SwissProt_best_title','orthology_preferred_names','orthology_descriptions','GO_terms','KEGG_KO','EC_numbers','InterPro_accessions','Pfam_signatures','Rfam_families']
  meta=run/'transcript_metadata.tsv.gz';seen=set();setfiles={k:(out/'sets'/(k+'.ids.txt')).open('x') for k in ['conservative','inclusive']}
  with gzip.open(meta,'xt',compresslevel=3,newline='') as f:
   w=csv.writer(f,delimiter='\t');w.writerow(head)
   for a in csv.DictReader(lines(p['master']),delimiter='\t'):
    q=a['transcript_id'];need(q not in seen and q in tiers,'Master ID differs');seen.add(q);t,oc=tiers.pop(q);L=int(a['length_nt']);need(L==int(t['length_nt']),'Master length differs');u=union.get(q);fc=a['function_evidence_class'];need(fc in FUNCTION,'Unmapped functional class');fs=FUNCTION[fc];lin='Rhodophyta_candidate' if u else t['supported_lineage'] if oc==CLASSES[2] else 'unresolved'
    orfs=json.loads(a['ORFs_json']);nr=json.loads(a['NR_json']);sw=json.loads(a['SwissProt_json']);dom=json.loads(a['domains_json']);orth=json.loads(a['orthology_json']);rf=[x for x in json.loads(a['Rfam_json']) if x['eligible_family_evidence']]
    def joined(vals):return ';'.join(sorted({str(x) for x in vals if x not in ('','-',None)}))
    go=joined([g for x in orth for g in x.get('parsed_GO',[])]+[g for x in dom for g in x.get('go',[])])
    rec=[q,a['assembly_group_id_not_validated_gene'],L,oc,lin,str(oc==CLASSES[0]).lower(),str(bool(u)).lower(),fs,fc,t['compartment_status'],t['tier'],t['NR_candidate'],t['SwissProt_candidate'],t['any_red_algal_hit'],u['candidate_sources'] if u else '',t['reason_codes'],t['audit_flags'],u['additional_source_conflict_flags'] if u else '',a['review_flags_json'],len(orfs),nr['subjects'],sw['subjects'],len(dom),len(orth),len(rf),(nr['best_subject'] or {}).get('title',''),(sw['best_subject'] or {}).get('title',''),joined(x.get('Preferred_name') for x in orth),joined(x.get('Description') for x in orth),go,joined(g for x in orth for g in x.get('parsed_KO',[])),joined(x.get('EC') for x in orth),joined(x.get('interpro_accession') for x in dom),joined(x.get('signature') for x in dom if x['analysis']=='Pfam'),joined(x['accession']+':'+x['model'] for x in rf)]
    INDEX[q]=len(LENGTHS);LENGTHS.append(L);ORIGIN.append(oc);FUNC.append(fs);LINEAGE.append(lin);w.writerow(rec);counts[oc]+=1;counts[fs]+=1;lineages[lin]+=1;cross[(oc,fs)]+=1;rawclasses[fc]+=1
    for name,n in [('ORF',len(orfs)),('NR',nr['subjects']),('SwissProt',sw['subjects']),('domain',len(dom)),('orthology',len(orth)),('Rfam',len(rf))]:layer[name]+=bool(n)
    if u:setfiles['inclusive'].write(q+'\n')
    if oc==CLASSES[0]:setfiles['conservative'].write(q+'\n')
    if len(seen)%100000==0:put(run/'progress.json',dict(phase='annotation_reporting',transcripts=len(seen),observed_utc=now()))
  for f in setfiles.values():f.close()
  need(not tiers and len(seen)==700854 and counts[CLASSES[0]]==1363 and sum(counts[c] for c in CLASSES[:2])==35681,'Reporting identity/class closure failed')
  need(dict(layer)==p['expected_annotation_layers'],'Annotation layer totals differ from completed integration');put(run/'progress.json',dict(phase='reuse_quantifications',observed_utc=now()))
  items={x['sample']:x for x in p['quantifications']};need(set(items)==set(SAMPLES),'Wrong libraries')
  with concurrent.futures.ProcessPoolExecutor(max_workers=4,mp_context=multiprocessing.get_context('fork')) as pool:qs=list(pool.map(quant,[items[s] for s in SAMPLES]))
  quantrows=[];setrows=[];libraryrows=[]
  qc={x['sample']:x for x in csv.DictReader(bound(p['alignment_qc']).open())};need(set(qc)==set(SAMPLES),'QC sample mismatch')
  for q in qs:
   s=q['sample'];den=q['assigned_estimated_fragments'];inp=q['input_fragments'];need(inp>=q['mapped_fragments']>0,'Invalid fragment denominator')
   for (dim,key),(nr,tp,n) in sorted(q['sums'].items()):quantrows.append([s,dim,key,n,nr,tp,nr/den,nr/inp])
   for name in ['conservative','inclusive']:
    nr,tp,n=q['sets'].get(name,[0.,0.,0]);setrows.append([s,name,n,nr,tp,nr/den,nr/inp])
   a=qc[s];primary=int(a['primary_reads']);mapped=int(a['primary_mapped_reads']);need(primary==2*int(a['input_pairs'])+int(a['input_orphan_reads']),'QC read denominator differs');need(inp==int(a['input_pairs'])+int(a['input_orphan_reads']),'Quant/QC fragment inputs differ')
   libraryrows.append([s,s[0]+'_shared_flask',inp,q['mapped_fragments'],den,inp-q['mapped_fragments'],den/inp,primary,mapped,mapped/primary])
  write_table(out/'class_counts.tsv',['dimension','class','transcripts','fraction_of_all_transcripts'],[['origin',c,counts[c],counts[c]/700854] for c in CLASSES]+[['function',c,counts[c],counts[c]/700854] for c in sorted(set(FUNCTION.values()))]+[['lineage',c,n,n/700854] for c,n in sorted(lineages.items())])
  write_table(out/'origin_by_function_counts.tsv',['origin_class','functional_status','transcripts'],[[o,f,cross[(o,f)]] for o in CLASSES for f in sorted(set(FUNCTION.values()))])
  write_table(out/'annotation_evidence_counts.tsv',['evidence','transcripts','fraction_of_all_transcripts'],[[k,n,n/700854] for k,n in sorted(layer.items())])
  write_table(out/'integration_class_counts.tsv',['integration_evidence_class','transcripts'],sorted(rawclasses.items()))
  qheader=['library','dimension','class','transcripts','estimated_fragments','mixed_reference_TPM_sum','fraction_of_assigned_fragments','fraction_of_input_fragments']
  write_table(out/'class_representation_by_library.tsv',qheader,quantrows)
  write_table(out/'red_algal_set_representation.tsv',['library','selection_set',*qheader[3:]],setrows)
  write_table(out/'library_representation.tsv',['library','shared_flask','input_fragments','native_mapped_fragments','estimated_assigned_fragments','native_unassigned_fragments','assigned_fragment_fraction','primary_reads_QC','primary_mapped_reads_QC','primary_read_mapping_fraction_QC'],libraryrows)
  with gzip.open(meta,'rt') as src,gzip.open(out/'all_transcripts_report.tsv.gz','xt',compresslevel=3,newline='') as dst:
   rr=csv.reader(src,delimiter='\t');wh=next(rr);w=csv.writer(dst,delimiter='\t');w.writerow(wh+[s+'_'+k for s in SAMPLES for k in ['estimated_fragments','mixed_reference_TPM']]);n=0
   for row in rr:
    i=INDEX[row[0]];w.writerow(row+[format(q[k][i],'.12g') for q in qs for k in ['nr','tpm']]);n+=1
  need(n==700854,'Final table row closure failed')
  # Extract only an additional conservative FASTA; inclusive FASTA already exists unchanged.
  conservative={q for q,i in INDEX.items() if ORIGIN[i]==CLASSES[0]};got=set();fa=bound(p['final']);q=None;buf=[]
  with (out/'sets/conservative.fasta').open('x') as f:
   def emit():
    if q in conservative:need(q not in got and sum(len(s.strip()) for s in buf[1:])==LENGTHS[INDEX[q]],'FASTA identity differs');got.add(q);f.writelines(buf)
   with fa.open() as ff:
    for line in ff:
     if line.startswith('>'):emit();q=line[1:].split()[0];buf=[line]
     else:buf.append(line)
    emit()
  need(got==conservative,'Conservative FASTA incomplete')
  put(out/'summary.json',dict(transcripts=700854,origin_counts={c:counts[c] for c in CLASSES},functional_counts={c:counts[c] for c in set(FUNCTION.values())},lineage_counts=lineages,conservative=1363,inclusive=35681,libraries=libraryrows,quantification_checks=[{k:v for k,v in q.items() if k not in ['nr','tpm','sums','sets']} for q in qs],definitions=p['definitions'],source_assembly=p['final']))
  files={str(f.relative_to(out)):ref(f) for f in sorted(out.rglob('*')) if f.is_file()};put(run/'completion.json',dict(schema='all_transcript_reporting_v1',status='passed',job_id=er['job_id'],plan=ref(pp),worker=p['worker'],outputs=files,counts=dict(transcripts=700854,conservative=1363,inclusive=35681,libraries=12),all_original_sequences_retained=True,searches_repeated=False,quantifications_refit=False,expression_testing=False,completed_utc=now()))
 except BaseException as e:put(run/'failure.json',dict(error_type=type(e).__name__,error=str(e),failed_utc=now()));raise
if __name__=='__main__':main(sys.argv[1])
