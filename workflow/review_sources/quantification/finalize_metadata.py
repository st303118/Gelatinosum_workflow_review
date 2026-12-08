from pathlib import Path
import json,csv,gzip,hashlib,shutil,subprocess,os,sys
p=json.load(open(sys.argv[1]));proof=p['recovery_proof'];out=Path(p['cohort_output']);sha=lambda f:hashlib.sha256(Path(f).read_bytes()).hexdigest()
def boolean(v):
 if v=='True':return True
 if v=='False':return False
 raise ValueError('Unexpected source Boolean representation: '+repr(v))
assert boolean('True') is True and boolean('False') is False
for bad in ['TRUE','FALSE','1','0','','False ']:
 try:boolean(bad)
 except ValueError:pass
 else:raise AssertionError(bad)
job=str(proof['prior_job']);a=subprocess.run(['sacct','-j',job,'-n','-P','--format=JobID,State,ExitCode'],capture_output=True,text=True,timeout=20,check=True).stdout;ar={s.split('|')[0]:s.split('|')[1:] for s in a.splitlines() if s.strip()};assert ar[job]==['FAILED','1:0'] and ar[job+'.batch']==['FAILED','1:0'] and ar[job+'.extern']==['COMPLETED','0:0']
assert sha(proof['source']['path'])==proof['source']['sha256']
for ref in proof['completed_tables']:assert sha(ref['path'])==ref['sha256'],ref['path']
out.mkdir(parents=True,exist_ok=False)
for ref in proof['completed_tables']:
 target=out/Path(ref['path']).name;shutil.copyfile(ref['path'],target);assert sha(target)==ref['sha256']
def read(path):
 with (gzip.open(path,'rt') if str(path).endswith('.gz') else open(path)) as f:return list(csv.DictReader(f,delimiter='\t'))
mem=read(p['membership']);gr=read(out/'assembly_group_audit.tsv.gz');tx=read(out/'transcript_variance_partition_diagnostic.tsv.gz');sample=read(out/'library_uncertainty_summary.tsv');var=read(out/'variance_ratio_summary.tsv');cov=read(out/'aggregation_covariance_summary.tsv');stable=read(out/'candidate_allocation_stability.tsv.gz')
assert len(mem)==38267 and len(gr)==29542 and len(tx)==35681 and len(sample)==36 and len(var)==3 and len(cov)==12
assert sum(int(r['Rhodophyta_hit']) for r in mem)==35681;assert all(boolean(r['is_validated_gene']) is False for r in gr)
nom=[r for r in mem if r['original_nominal_DE']=='1'];lhc=[r for r in mem if r['nuclear_LHC_panel']=='1'];assert len(nom)==283 and len(lhc)==15
gd={r['assembly_group']:r for r in gr};ng={r['assembly_group'] for r in nom};lg={r['assembly_group'] for r in lhc};assert len(stable)==len({r['transcript_id'] for r in nom+lhc})*3
s=dict(status='passed',job_id=os.environ['SLURM_JOB_ID'],metadata_recovery_v2=True,prior_metadata_failure_job=job,scientific_tables_adopted_byte_exact=len(proof['completed_tables']),strict_boolean_parser_fixtures='passed',libraries=12,bootstrap_replicates_per_library=30,Rhodophyta_hit_transcripts=len(tx),assembly_groups=len(gr),total_native_group_members=len(mem),groups_with_multiple_hit_transcripts=sum(int(r['Rhodophyta_hit_members'])>1 for r in gr),singleton_native_groups=sum(int(r['all_native_members'])==1 for r in gr),partial_native_groups=sum(boolean(r['partial_native_group']) for r in gr),groups_with_supported_alternative_members=sum(int(r['supported_alternative_members'])>0 for r in gr),groups_with_disjoint_KO_flags=sum(r['function_review']=='disjoint_KO_labels_between_members_requires_review' for r in gr),original_fitted_transcripts=sum(r['original_count_filter_pass']=='TRUE' for r in tx),hit_groups_passing_same_count_filter=sum(r['count_filter_pass_after_hit_aggregation']=='TRUE' for r in gr),nominal_DE_transcripts=len(nom),nominal_DE_native_groups=len(ng),nominal_DE_groups_native_singleton=sum(int(gd[g]['all_native_members'])==1 for g in ng),nominal_DE_transcripts_in_native_singletons=sum(int(gd[r['assembly_group']]['all_native_members'])==1 for r in nom),nuclear_LHC_transcripts=len(lhc),nuclear_LHC_groups=len(lg),variance_ratio_summary=var,sample_summary=sample,aggregation_covariance_summary=cov,new_DE_hypothesis_tests_run=False,manuscript_and_current_results_changed=False,limitations=['Bootstrap quantifies conditional read-allocation uncertainty, not biological variation or taxonomic correctness','Variance ratios are descriptive plug-in diagnostics, not biological variance decomposition estimates','Full-group counts are diagnostic; selected membership remains35681','Native groups are not validated genes; partial groups sum only selected members','Technical resample intervals are not biological confidence intervals','No gene effective-length import/normalization or DE tests were run; tximport and fishpond are unavailable'])
assert s['original_fitted_transcripts']==16636 and s['partial_native_groups']==1532
(out/'completion.json').write_text(json.dumps(s,indent=2,allow_nan=False)+'\n');(out/'metadata_recovery_proof.json').write_text(json.dumps(proof,indent=2)+'\n')
files={q.name:dict(path=str(q),bytes=q.stat().st_size,sha256=sha(q)) for q in out.iterdir() if q.is_file()};(out/'artifact_manifest.json').write_text(json.dumps(dict(status='passed',job_id=os.environ['SLURM_JOB_ID'],files=files),indent=2)+'\n');print(json.dumps(dict(status='passed',scientific_tables_adopted_byte_exact=7,new_DE_tests=False)))
