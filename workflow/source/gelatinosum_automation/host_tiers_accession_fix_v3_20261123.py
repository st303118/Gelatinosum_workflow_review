"""Table-only recovery with version-exact aliases over verified sequence metadata."""
import collections,csv,itertools,json,os,sqlite3,subprocess,sys
from pathlib import Path
from redalgal_calibration_common_v2_20261122 import need,read,ref,put,identity,now,accounting
import host_tiers_worker_v1_20261123 as w
from accession_alias_guard_v3_20261123 import AliasAudit
H=Path('/home/stiwar30/Gelatinosum_RNASeq_archive_20261029/history/host_tiers_accession_fix_v3_20261123');R=Path('/scratch/stiwar30/Gelatinosum_RNASeq_fresh_20261028/runs/host_tiers_accession_fix_v3_20261123');OLD=R.parent/'host_tiers_v1_20261123'
def aliases(p,d):
 comp=read(p['passed_compartment']);accounting(comp['job_id']);source=comp['outputs']['catalog'];need(ref(source['path'])==source,'Verified sequence catalogue changed');src=sqlite3.connect('file:'+source['path']+'?mode=ro&immutable=1',uri=True);out=d/'version_exact_catalog.sqlite';dst=sqlite3.connect(out);dst.execute('CREATE TABLE catalog(acc TEXT PRIMARY KEY,encoding TEXT,matched INTEGER,taxid INTEGER,oid INTEGER,seqsha TEXT)');original=read(p['original_plan'])
 for item in original['reference_manifest']['swissprot'].values():need(all(identity(item['path'])[k]==item[k]for k in ['inode','size','mtime_ns']),'Frozen database changed')
 need(ref(original['blastdbcmd']['path'])==original['blastdbcmd'],'Extractor changed');a=[original['blastdbcmd']['path'],'-db','/data/datasets/community/blast_new/swissprot','-entry','all','-outfmt','%o\t%a\t%l'];put(d/'alias_metadata.command.json',dict(argv=a,started_utc=now()));audit=AliasAudit()
 with(d/'alias_metadata.stderr').open('xb')as err:
  child=subprocess.Popen(a,stdout=subprocess.PIPE,stderr=err,text=True)
  for line in child.stdout:
   v=line.rstrip('\n').split('\t');need(len(v)==3 and v[0].isdigit() and v[2].isdigit(),'Native alias schema differs');oid=int(v[0]);full=v[1];base=full.rsplit('.',1)[0] if '.'in full and full.rsplit('.',1)[1].isdigit() else full;rec=src.execute('SELECT encoding,matched,taxid,oid,seqsha FROM catalog WHERE acc=?',(base,)).fetchone();row=audit.add(oid,full,int(v[2]),rec);dst.execute('INSERT INTO catalog VALUES(?,?,?,?,?,?)',row)
  rc=child.wait(timeout=30)
 expected=read(p['diagnostic']);report=audit.verify(rc,expected);src.close();known=dst.execute('SELECT encoding,matched,seqsha FROM catalog WHERE acc="P28540.2"').fetchone();need(known and known[1]==1 and 'chloroplast'in known[0].lower(),'Version-exact chloroplast control failed');need(dst.execute('SELECT 1 FROM catalog WHERE acc="P28540.999999"').fetchone()is None,'Unknown version incorrectly accepted');dst.commit();dst.close()
 for item in original['reference_manifest']['swissprot'].values():need(all(identity(item['path'])[k]==item[k]for k in ['inode','size','mtime_ns']),'Reference changed during alias audit')
 put(d/'alias_join_audit.json',dict(status='passed',source_compartment=p['passed_compartment'],source_catalogue=source,exact_version_policy='Only native full accession.version keys; no suffix-stripping lookup fallback. Original matched flag and sequenceSHA preserved.',native=report,P28540_version='P28540.2',P28540_control=list(known),completed_utc=now()));return dict(catalog=ref(out),audit=ref(d/'alias_join_audit.json'),hit_census=comp['outputs']['hit_census'])
def verify_tables(p,d,result):
 old=read(p['prior_tables']);need(ref(old['outputs']['all_transcript_tiers']['path'])==old['outputs']['all_transcript_tiers'],'Prior tables changed');counts=collections.Counter();transitions=collections.Counter();red=0;seen=set()
 with Path(old['outputs']['all_transcript_tiers']['path']).open()as a,Path(result['outputs']['all_transcript_tiers']['path']).open()as b:
  for x,y in itertools.zip_longest(csv.DictReader(a,delimiter='\t'),csv.DictReader(b,delimiter='\t')):
   need(x is not None and y is not None and x['transcript_id']==y['transcript_id'] and x['length_nt']==y['length_nt'],'Rebuild lost/reordered/changed transcript identity');q=y['transcript_id'];need(q not in seen,'Duplicate transcript');seen.add(q);counts[y['tier']]+=1;transitions[x['tier']+'->'+y['tier']]+=1;need(x['any_red_algal_hit']==y['any_red_algal_hit'],'Raw-hit membership changed');red+=y['any_red_algal_hit']=='true'
 need(len(seen)==sum(counts.values())==700854 and red==35567,'Rebuilt coverage/census differs');declared=read(result['outputs']['counts']);need({t:counts[t]for t in w.TIERS}==declared['tiers'],'Independent table counts differ');put(d/'independent_count_audit.json',dict(status='passed',transcripts=len(seen),tiers={t:counts[t]for t in w.TIERS},raw_red_hits=red,transitions=dict(transitions),sequence_deletion=False,scope='Independent row/count/identity comparison, not a biological purity claim.'))
 return ref(d/'independent_count_audit.json')
def main():
 pr=ref(H/'inputs/plan.json');p=read(pr);er=ref(H/'inputs/execution.json');e=read(er);need(e['plan']==pr and e['job_id']==os.environ.get('SLURM_JOB_ID') and os.getuid()==1907640 and os.environ.get('SLURM_CPUS_PER_TASK')=='4' and os.environ.get('BASH_ENV')=='/usr/share/lmod/lmod/init/bash','Wrong allocation/environment');w.sources(p);R.mkdir();d=R/'tiers';d.mkdir();put(d/'start.json',dict(job_id=e['job_id'],plan=pr,ledger=er,started_utc=now()));old=read(p['original_plan'])
 try:
  mapped=aliases(p,d)
  def prior(_p,_pr,_er,role,task=None):
   if role=='transfer':
    v=read(ref(OLD/('transfer_'+str(task).zfill(2))/'completion.json'));need(v['status']=='passed' and v['plan']==p['original_plan'] and v['ledger']==p['original_ledger'] and v['sources']==old['sources'],'Transfer binding changed');accounting(v['job_id']);return v
   need(role=='compartment' and task is None,'Unexpected dependency');need(read(mapped['audit'])['status']=='passed','Alias check not passed');return dict(outputs=dict(catalog=mapped['catalog'],hit_census=mapped['hit_census']),scope='Verified same-allocation alias view derived from passed original compartment receipt')
  w.HOME=H;w.RUN=R;w.prior=prior;result=w.tiers(p,d,None);result['outputs']['version_exact_catalog']=mapped['catalog'];result['outputs']['alias_join_audit']=mapped['audit'];result['outputs']['independent_count_audit']=verify_tables(p,d,result);w.sources(p);put(d/'completion.json',dict(schema='host_tiers_accession_fix_completion_v3',status='passed',job_id=e['job_id'],plan=pr,ledger=er,sources=p['sources'],completed_utc=now(),searches_repeated=False,metadata_downloads_repeated=False,transfer_repeated=False,**{k:v for k,v in result.items()if k!='searches_repeated'}))
 except BaseException as x:put(d/'failure.json',dict(status='failed',job_id=e['job_id'],plan=pr,error_type=type(x).__name__,error=str(x),failed_utc=now()));raise
if __name__=='__main__':main()
