"""Current-final, independently anchored coding-orientation diagnostic; no selection or quantification."""
import collections,csv,hashlib,json,os,re,sys
from pathlib import Path
from host_quant_common_v3_20261122 import need,now,put,read,ref,sha,identity,command,corrected
from fragment_quantification_v3_20261122 import write_prefix,records
HOME=Path('/home/stiwar30/Gelatinosum_RNASeq_archive_20261029/history/current_cds_orientation_v2_20261122')
RUN=Path('/scratch/stiwar30/Gelatinosum_RNASeq_fresh_20261028/runs/current_cds_orientation_v2_20261122')
def union(xs):
 out=[]
 for a,b in sorted(xs):
  if out and a<=out[-1][1]:out[-1]=(out[-1][0],max(b,out[-1][1]))
  else:out.append((a,b))
 return out
def overlap(a,b):return sum(max(0,min(y,v)-max(x,u)) for x,y in union(a) for u,v in union(b))
def blocks(pos,cigar):
 x=pos-1;out=[];tokens=re.findall(r'(\d+)([MIDNSHP=X])',cigar)
 need(''.join(n+op for n,op in tokens)==cigar,'Malformed CIGAR')
 for n,op in tokens:
  n=int(n)
  if op in 'M=X':out.append((x,x+n))
  if op in 'MDN=X':x+=n
 return out
def credible(f):return float(f[11])<=1e-10 and float(f[12])>=80 and int(f[4])>=80 and float(f[3])>=25

def anchors(plan,d):
 proof=read(plan['homology']);need(proof['assembly_sha256']==plan['final']['sha256'],'Homology final mismatch')
 hits={};sources=[]
 for task in proof['tasks']:
  if task['database']!='swissprot':continue
  r=task['hits'];need(sha(r['path'])==r['sha256'],'Swiss evidence changed');sources.append(r);n=0
  with open(r['path']) as fh:
   for line in fh:
    f=line.rstrip('\n').split('\t',13);need(len(f)==14,'Invalid Swiss HSP');n+=1
    if credible(f):
     qs,qe=int(f[7]),int(f[8]);sign='+' if qe>=qs else '-';h=hits.setdefault(f[0],{'+':[],'-':[]});h[sign].append((min(qs,qe)-1,max(qs,qe)))
  need(n==r['rows'],'Swiss HSP count changed')
 need(len(sources)==32,'Incomplete Swiss task coverage')
 need(sha(plan['orf_map']['path'])==plan['orf_map']['sha256'],'ORF map changed');orfs=collections.defaultdict(list)
 with open(plan['orf_map']['path']) as f:
  for row in csv.DictReader(f,delimiter='\t'):
   if int(row['length_aa'])>=80:
    a,b=int(row['start_nt']),int(row['end_nt']);orfs[row['transcript_id']].append((min(a,b)-1,max(a,b),row['strand']))
 result={};excluded=collections.Counter()
 for tx,h in hits.items():
  signs=[s for s in ['+','-'] if h[s]]
  if len(signs)!=1:excluded['both_strong_protein_orientations']+=1;continue
  sign=signs[0];iv=union(h[sign]);coding=[]
  for a,b,s in orfs.get(tx,[]):
   if s!=sign:continue
   for x,y in iv:
    if min(b,y)>max(a,x):coding.append((max(a,x),min(b,y)))
  coding=union(coding)
  if sum(b-a for a,b in coding)<240:excluded['insufficient_ORF_homology_agreement']+=1;continue
  result[tx]=dict(strand=sign,intervals=coding)
 put(d/'anchors.json',dict(criteria=dict(evalue_max=1e-10,bitscore_min=80,alignment_aa_min=80,pident_min=25,ORF_aa_min=80,ORF_homology_overlap_min_nt=240,both_homology_signs_excluded=True,read_orientation_used_for_selection=False),anchors=result,exclusions=dict(excluded),sources=sources,orf_map=plan['orf_map']))
 need(len(result)>=1000,'Insufficient independent coding anchors');return result

def tally_sam(path,anchors,d):
 counts=collections.Counter();per=collections.defaultdict(collections.Counter);seen=set();last=None;group=[]
 def flush(g):
  if not g:return
  counts['read_pairs']+=1
  cand={}
  for f in g:
   flag=int(f[1]);mq=int(f[4])
   if not flag&64 or flag&(4|8|2048) or not flag&2:continue
   tags={x[:2]:x[5:] for x in f[11:] if len(x)>5 and x[2:5]==':i:'}
   score=int(tags['AS']);key=(f[2],int(f[3]),bool(flag&16),f[5]);cand[key]=(f,score,mq,int(tags.get('XS',-100000)))
  if not cand:counts['no_concordant_R1_placement']+=1;return
  best=max(x[1] for x in cand.values());top=[x for x in cand.values() if x[1]==best]
  physical={bool(int(x[0][1])&16) for x in top}
  if len(physical)==1:counts['best_R1_reverse' if next(iter(physical)) else 'best_R1_forward']+=1
  else:counts['mixed_best_physical_orientation']+=1
  coding=[]
  for f,score,mq,xs in top:
   a=anchors.get(f[2]);flag=int(f[1])
   if a and overlap(blocks(int(f[3]),f[5]),a['intervals'])>=50:
    sense=bool(flag&16)==(a['strand']=='-');coding.append((f[2],sense,a['strand']))
  if not coding:counts['no_best_coding_overlap']+=1;return
  calls={x[1] for x in coding}
  if len(calls)>1:counts['conflicting_best_coding_orientation']+=1;return
  call='sense' if next(iter(calls)) else 'antisense';counts['coding_best_consistent_'+call]+=1
  if len(top)==1 and top[0][2]>=20 and top[0][2]!=255 and top[0][3]<best:
   tx,sense,strand=coding[0];counts['unique_coding_'+call]+=1;counts['unique_coding_'+strand+'_'+call]+=1;per[tx][call]+=1
  else:counts['coding_mapping_ambiguous']+=1
 with open(path) as f:
  for line in f:
   if line.startswith('@'):continue
   a=line.rstrip('\n').split('\t');need(len(a)>=11,'Malformed SAM')
   if a[0]!=last:
    flush(group);need(a[0] not in seen,'Noncontiguous Bowtie fragment');seen.add(a[0]);last=a[0];group=[]
   group.append(a)
 flush(group)
 def frac(prefix):
  n=counts[prefix+'sense']+counts[prefix+'antisense'];return dict(informative_pairs=n,sense_fraction=counts[prefix+'sense']/n if n else None)
 put(d/'anchor_counts.json',dict(per_anchor=per));return dict(counts=dict(counts),unique_coding=frac('unique_coding_'),all_best_consistent_coding=frac('coding_best_consistent_'),anchors_observed=len(per),per_anchor=ref(d/'anchor_counts.json'))

def prefix_digests(files,npairs=50000,norphans=2000):
 out={}
 for key,path in files.items():
  n=npairs if key in ['R1','R2'] else norphans;it=iter(records(path));h=hashlib.sha256()
  for i in range(n):
   record=next(it,None);need(record is not None,'Expanded diagnostic lacks full bound pilot prefix');h.update(''.join(record).encode())
  out[key]=h.hexdigest()
 return out

def main():
 planref=ref(HOME/'inputs/plan.json');p=read(planref);ledger=read(ref(HOME/'inputs/execution.json'))
 need(ledger['plan']==planref and os.environ.get('SLURM_JOB_ID')==ledger['job_id'] and os.getuid()==1907640,'Unregistered allocation')
 need(os.environ.get('SLURM_CPUS_PER_TASK')=='16' and os.environ.get('BASH_ENV')=='/usr/share/lmod/lmod/init/bash','Allocation/environment changed')
 for x in p['sources']:need(ref(x['path'])==x,'Source changed')
 RUN.mkdir();put(RUN/'start.json',dict(plan=planref,job_id=ledger['job_id'],started_utc=now()))
 try:
  need(sha(p['final']['path'])==p['final']['sha256'],'Final changed');old=read(p['quant_plan']);rows,q,original=corrected(old)
  need(ref(p['bowtie2']['path'])==p['bowtie2'],'Aligner changed');receipt=read(p['index_receipt'])
  # Reuse the QC implementation's exact index and current-final evidence checks.
  q.verified_index(dict(sha256=p['final']['sha256'],verification=original['final_verification'],downstream_plan=old['original_plan']))
  a=anchors(p,RUN);results=[]
  for row in rows:
   sd=RUN/row['sample'];sd.mkdir();files,n=write_prefix(row['outputs'],sd,npairs=1000000)
   command([p['bowtie2']['path'],'--very-sensitive','--reorder','-k','5','-X','1000','-p','16','-x',p['index_prefix'],'-1',files['R1'],'-2',files['R2'],'-S',str(sd/'unrestricted.sam')],sd,'unrestricted_mapping')
   result=tally_sam(sd/'unrestricted.sam',a,sd);need(result['counts']['read_pairs']==1000000,'Mapping input count differs');q.verify_read_inputs(original,row['outputs'])
   result.update(sample=row['sample'],pilot_prefix_sha256=prefix_digests(files),input_files={k:ref(v) for k,v in files.items()});put(sd/'metrics.json',result);results.append(result)
  put(RUN/'completion.json',dict(status='passed',schema='current_cds_orientation_diagnostic_v2',plan=planref,job_id=ledger['job_id'],completed_utc=now(),anchors=ref(RUN/'anchors.json'),libraries=results,quantification_qualified=False,interpretation='Diagnostic evidence only; no automatic gate override, reference modification, or quantification release'))
 except BaseException as e:
  put(RUN/'failure.json',dict(status='failed',error=str(e),plan=planref,job_id=ledger['job_id'],failed_utc=now()));raise
if __name__=='__main__':main()
