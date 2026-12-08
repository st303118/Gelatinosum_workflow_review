"""Count reported compatible BAM mappings once per fragment and observed read.

The original BAM is streamed through samtools without remapping or modifying it.
Class-ambiguous mappings remain separate. No EM abundance allocation is repeated.
"""
from pathlib import Path
from collections import Counter,defaultdict
import argparse,csv,gzip,hashlib,io,json,os,subprocess,sys,threading,time

LEVELS=['reporting_class','lineage_class','compartment_evidence']
KINDS={'P':'paired','O1':'orphan_R1','O2':'orphan_R2'}
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(1024**2),b''):h.update(b)
 return h.hexdigest()
def ident(p):
 p=Path(p);s=p.stat();return {'path':str(p),'bytes':s.st_size,'inode':s.st_ino,'mtime_ns':s.st_mtime_ns}
def verify_ident(p,expected):
 a=ident(p)
 for k in ['path','bytes','inode','mtime_ns']:assert a[k]==expected[k],(k,a[k],expected[k])
 return a
def save(p,d):
 with Path(p).open('x') as f:json.dump(d,f,indent=2);f.write('\n');f.flush();os.fsync(f.fileno())
def load_map(p):
 result={}
 with gzip.open(p,'rt') as f:
  for r in csv.DictReader(f,delimiter='\t'):
   key=r['transcript_id'];assert key not in result
   result[key]=tuple(r[k] or 'unknown' for k in LEVELS)
 return result

def audit_sam(lines,taxonomy,expected=None):
 """Pure streaming core; full QNAME set detects noncontiguous repeat groups."""
 seen=set();header=set();current=None;targets=set();mates={};counts=Counter();signatures=Counter();typed=Counter();reads_typed=Counter();bounds=Counter();records=0;multiple=Counter()
 def count_unit(unit,ts):
  assert ts
  if len(ts)>1:multiple[unit]+=1
  labels=[taxonomy[t] for t in ts]
  for j,lev in enumerate(LEVELS):
   cats=sorted({x[j] for x in labels});status='single_reported_class' if len(cats)==1 else 'cross_class_ambiguous'
   category=cats[0] if len(cats)==1 else 'ambiguous_across_classes'
   counts[(unit,lev,status,category)]+=1;signatures[(unit,lev,'|'.join(cats))]+=1
  broad={x[0] for x in labels}
  bounds[(unit,'possible_Rhodophyta_hit')]+=int('Rhodophyta_hit' in broad)
  bounds[(unit,'only_Rhodophyta_hit')]+=int(broad=={'Rhodophyta_hit'})
 def finish():
  if current is None:return
  assert current not in seen,('Noncontiguous repeated QNAME',current)
  seen.add(current);kind=KINDS[current.split('|',1)[0]];typed[kind]+=1
  count_unit('fragments',targets)
  for ts in mates.values():count_unit('individual_reads',ts);reads_typed[kind]+=1
  assert len(mates)<= (2 if kind=='paired' else 1)
 for line in lines:
  if line.startswith('@'):
   assert current is None,'Header after alignment records'
   if line.startswith('@SQ\t'):
    tags=dict(x.split(':',1) for x in line.rstrip().split('\t')[1:]);name=tags['SN'];assert name not in header;header.add(name)
   continue
  x=line.rstrip('\r\n').split('\t');assert len(x)>=11,'Invalid SAM fields'
  q,flag,t=x[0],int(x[1]),x[2];assert t in taxonomy,('Reference absent from frozen taxonomy',t)
  assert not flag&4,'Mapped-only source unexpectedly contains an unmapped record'
  prefix,sep,orig=q.partition('|');assert sep and orig and prefix in KINDS,('Missing native provenance prefix',q)
  assert flag&1 and bool(flag&64)!=bool(flag&128),'Native real-mate flags missing'
  if prefix=='O1':assert flag&64 and flag&8,'R1 orphan provenance changed'
  if prefix=='O2':assert flag&128 and flag&8,'R2 orphan provenance changed'
  mate=1 if flag&64 else 2
  if q!=current:
   finish();assert q not in seen,('Noncontiguous repeated QNAME',q)
   current=q;targets=set();mates={}
  targets.add(t);mates.setdefault(mate,set()).add(t);records+=1
 finish()
 assert header==set(taxonomy),'BAM reference dictionary differs from the frozen transcript map'
 if expected:
  assert dict(typed)==expected,('Typed mapped-fragment totals differ',dict(typed),expected)
 assert sum(typed.values())==len(seen)
 return {'counts':counts,'signatures':signatures,'mapped_fragments_by_kind':dict(typed),'mapped_individual_reads_by_kind':dict(reads_typed),'Rhodophyta_mapping_bounds':bounds,'multiple_reported_transcript_mappings':dict(multiple),'mapped_fragments':len(seen),'mapped_individual_reads':sum(reads_typed.values()),'SAM_alignment_records':records,'all_QNAME_groups_unique_and_contiguous':True}

def fixtures():
 tax={'A':('Rhodophyta_hit','Rhodophyta_candidate','unknown'),'B':('other_lineage_supported','animals','unknown'),'C':('taxonomically_unresolved','unresolved','unknown')}
 header=''.join('@SQ\tSN:'+k+'\tLN:200\n' for k in tax)
 def r(q,flag,t):return f'{q}\t{flag}\t{t}\t1\t255\t50M\t*\t0\t0\t'+('A'*50)+'\t'+('I'*50)+'\n'
 # One unique pair, one ambiguous pair, one R1 orphan, one R2 orphan.
 sam=header+r('P|a',65,'A')+r('P|a',129,'A')+r('P|b',65,'A')+r('P|b',129,'A')+r('P|b',321,'B')+r('P|b',385,'B')+r('O1|c',73,'C')+r('O2|d',137,'B')
 z=audit_sam(io.StringIO(sam),tax,{'paired':2,'orphan_R1':1,'orphan_R2':1})
 assert z['mapped_fragments']==4 and z['mapped_individual_reads']==6 and z['SAM_alignment_records']==8
 assert z['counts'][('fragments','reporting_class','single_reported_class','Rhodophyta_hit')]==1
 assert z['counts'][('fragments','reporting_class','cross_class_ambiguous','ambiguous_across_classes')]==1
 assert z['Rhodophyta_mapping_bounds'][('fragments','only_Rhodophyta_hit')]==1
 assert z['Rhodophyta_mapping_bounds'][('fragments','possible_Rhodophyta_hit')]==2
 assert z['Rhodophyta_mapping_bounds'][('individual_reads','possible_Rhodophyta_hit')]==4
 bad=[sam+r('P|a',65,'A'),sam.replace('P|a','bad'),sam.replace('O2|d\t137','O2|d\t73'),sam.replace('\tA\t1','\tMISSING\t1',1),sam.replace('@SQ\tSN:C\tLN:200\n','')]
 for case in bad:
  try:audit_sam(io.StringIO(case),tax)
  except AssertionError:pass
  else:raise AssertionError('Invalid mapping accepted')
 try:audit_sam(io.StringIO(sam),tax,{'paired':3,'orphan_R1':1,'orphan_R2':1})
 except AssertionError:pass
 else:raise AssertionError('Incorrect expected total accepted')
 # A mapped single end from a paired fragment contributes one observed read, not two.
 a=audit_sam(io.StringIO(header+r('P|half',73,'A')),tax)
 assert a['mapped_fragments']==1 and a['mapped_individual_reads']==1
 return {'status':'passed','cases':8,'known_truth_fragments':4,'known_truth_individual_reads':6,'ambiguous_pair_preserved':True,'repeated_qname_wrong_mate_missing_reference_and_bad_totals_rejected':True,'half_mapped_pair_not_counted_as_two_reads':True}

def main(plan_path,expected_sha,task):
 assert sha(plan_path)==expected_sha,'Plan bytes differ'
 p=json.loads(Path(plan_path).read_text());assert sha(__file__)==p['worker_sha256'],'Worker source differs'
 assert sha(p['taxonomy']['path'])==p['taxonomy']['sha256'],'Taxonomy map differs'
 inventory=json.loads(Path(p['inventory']['path']).read_text());assert sha(p['inventory']['path'])==p['inventory']['sha256']
 sample=p['samples'][task];entry=inventory['quantification'][sample];meta=entry['small_metadata'];bam=entry['all_fragments.bam']
 out=Path(p['run'])/sample;out.mkdir(parents=True,exist_ok=False)
 save(out/'start.json',{'sample':sample,'task':task,'plan_sha256':expected_sha,'job_id':os.getenv('SLURM_JOB_ID'),'started_utc':time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime())})
 proc=None
 try:
  fixtures();before=verify_ident(bam['path'],bam)
  for name in ['paired','orphan_R1','orphan_R2']:
   key=name+'_mapping/aux_info/meta_info.json';path=entry[key]['path'];verify_ident(path,entry[key]);assert json.loads(Path(path).read_text())==meta[key]
  qmeta='joint/aux_info/meta_info.json';verify_ident(entry[qmeta]['path'],entry[qmeta]);assert json.loads(Path(entry[qmeta]['path']).read_text())==meta[qmeta]
  assert meta[qmeta]['salmon_version']=='1.10.3' and not meta[qmeta]['quant_errors']
  expected={k:int(meta[k+'_mapping/aux_info/meta_info.json']['num_mapped']) for k in ['paired','orphan_R1','orphan_R2']}
  inputs={k:int(meta[k+'_mapping/aux_info/meta_info.json']['num_processed']) for k in expected}
  assert sum(expected.values())==meta[qmeta]['num_mapped']
  taxonomy=load_map(p['taxonomy']['path']);assert len(taxonomy)==700854
  samtools=p['samtools'];assert sha(samtools['path'])==samtools['sha256'],'Samtools source differs'
  err=(out/'samtools.stderr.txt').open('x');proc=subprocess.Popen([samtools['path'],'view','-h','-@','2','-'],stdin=subprocess.PIPE,stdout=subprocess.PIPE,stderr=err)
  consumed={'error':None};h=hashlib.sha256()
  def feed():
   try:
    with Path(bam['path']).open('rb') as f:
     for chunk in iter(lambda:f.read(4*1024**2),b''):h.update(chunk);proc.stdin.write(chunk)
   except BaseException as e:consumed['error']=repr(e)
   finally:
    try:proc.stdin.close()
    except BrokenPipeError:pass
  thread=threading.Thread(target=feed,daemon=True);thread.start()
  try:answer=audit_sam(io.TextIOWrapper(proc.stdout,encoding='utf-8'),taxonomy,expected)
  except BaseException:
   proc.kill();thread.join(timeout=10);raise
  status=proc.wait();thread.join(timeout=30);err.close()
  assert not thread.is_alive() and status==0 and consumed['error'] is None,('BAM decoding failed',status,consumed)
  after=verify_ident(bam['path'],bam);assert before==after
  assert answer['mapped_fragments']==meta[qmeta]['num_mapped']
  input_units={'fragments':sum(inputs.values()),'individual_reads':2*inputs['paired']+inputs['orphan_R1']+inputs['orphan_R2']}
  mapped_units={'fragments':answer['mapped_fragments'],'individual_reads':answer['mapped_individual_reads']}
  assert all(mapped_units[k]<=input_units[k] for k in input_units)
  records=[]
  for unit in input_units:
   for lev in LEVELS:
    for (u,l,status,category),n in sorted(answer['counts'].items()):
     if u==unit and l==lev:records.append({'sample_id':sample,'unit':unit,'classification_level':lev,'assignment_status':status,'class':category,'count':n,'fraction_of_input_units':n/input_units[unit],'fraction_of_mapped_units':n/mapped_units[unit]})
    n=input_units[unit]-mapped_units[unit]
    records.append({'sample_id':sample,'unit':unit,'classification_level':lev,'assignment_status':'no_compatible_mapping_in_quantification_input','class':'unassigned_to_assembly','count':n,'fraction_of_input_units':n/input_units[unit],'fraction_of_mapped_units':'NA'})
    assert sum(r['count'] for r in records if r['unit']==unit and r['classification_level']==lev)==input_units[unit]
  with (out/'mapped_taxonomy_counts.tsv').open('x',newline='') as f:
   w=csv.DictWriter(f,fieldnames=list(records[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(records)
  sig=[{'sample_id':sample,'unit':u,'classification_level':l,'reported_class_set':s,'count':n} for (u,l,s),n in sorted(answer.pop('signatures').items())]
  with (out/'reported_class_sets.tsv').open('x',newline='') as f:
   w=csv.DictWriter(f,fieldnames=list(sig[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(sig)
  bounds={u:{k:{'count':answer['Rhodophyta_mapping_bounds'][(u,k)],'fraction_of_input':answer['Rhodophyta_mapping_bounds'][(u,k)]/input_units[u],'fraction_of_mapped':answer['Rhodophyta_mapping_bounds'][(u,k)]/mapped_units[u]} for k in ['only_Rhodophyta_hit','possible_Rhodophyta_hit']} for u in input_units}
  answer.pop('counts');answer.pop('Rhodophyta_mapping_bounds')
  save(out/'completion.json',{'schema':'compatible_mapping_taxonomy_audit_v1','status':'passed','sample':sample,'task':task,'job_id':os.getenv('SLURM_JOB_ID'),'plan_sha256':expected_sha,'BAM_identity':before,'consumed_compressed_BAM_sha256':h.hexdigest(),'taxonomy_sha256':p['taxonomy']['sha256'],'input_fragments_by_kind':inputs,'input_unit_totals':input_units,'mapped_unit_totals':mapped_units,'Rhodophyta_compatible_mapping_bounds':bounds,'audit':answer,'interpretation':'Counts of mappings compatible with the saved joint-quantification input. Single reported class is not confirmed biological origin or species identity. Compartment labels are unchanged annotation evidence. Cross-class alternatives remain ambiguous. All class/lineage/compartment totals separately balance inputs.','new_alignment_or_abundance_fit':False,'outputs':{f.name:sha(f) for f in out.glob('*.tsv')}})
 except BaseException as e:
  if proc is not None and proc.poll() is None:proc.kill();proc.wait()
  save(out/'failure.json',{'status':'failed','error':repr(e),'sample':sample,'plan_sha256':expected_sha});raise

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--self-test',action='store_true');ap.add_argument('--plan');ap.add_argument('--plan-sha');ap.add_argument('--task',type=int);args=ap.parse_args()
 if args.self_test:print(json.dumps(fixtures(),indent=2))
 else:main(args.plan,args.plan_sha,args.task)
