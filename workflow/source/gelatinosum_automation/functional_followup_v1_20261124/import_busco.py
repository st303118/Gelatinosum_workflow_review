"""Read back only completed BUSCO summaries, marker evidence and bounded logs."""
import io,shlex,subprocess,tarfile,shutil
from common import *
def main():
 setup();base=['ssh','-o','BatchMode=yes','-o','ConnectTimeout=8','sol-codex'];root='/scratch/stiwar30/Gelatinosum_RNASeq_fresh_20261028';prefix='runs/inclusive_busco_v1_20261124/';needed=['completion.json','start.json','marker_comparison.tsv','lineage_manifest.json','native_command.json','native_return.json','version.json','busco.stdout.log','busco.stderr.log','busco/inclusive_eukaryota/run_eukaryota_odb12/full_table.tsv','busco/inclusive_eukaryota/short_summary.specific.eukaryota_odb12.inclusive_eukaryota.json'];old='runs/assembly_qc_fr_native_02/busco/mixed_eukaryota/short_summary.specific.eukaryota_odb12.mixed_eukaryota.json'
 r=subprocess.run(base+['timeout 20s sacct -j 2351530 -n -P -o JobIDRaw,State,ExitCode,Elapsed,MaxRSS'],capture_output=True,text=True,timeout=30);assert r.returncode==0;rows={x.split('|')[0]:x.split('|') for x in r.stdout.splitlines() if x};assert all(rows[k][1:3]==['COMPLETED','0:0'] for k in ['2351530','2351530.batch','2351530.extern']);(O/'busco/accounting.txt').write_text(r.stdout)
 argv=['timeout','45s','tar','-czf','-','-C',root]+[prefix+x for x in needed]+[old];r=subprocess.run(base+[shlex.join(argv)],capture_output=True,timeout=55);assert r.returncode==0,r.stderr.decode();assert len(r.stdout)<5*1024*1024
 expected=set(prefix+x for x in needed)|{old}
 with tarfile.open(fileobj=io.BytesIO(r.stdout)) as t:
  assert set(t.getnames())==expected
  for m in t:
   assert m.isfile() and m.size<5*1024*1024;rel='prior_summary.json' if m.name==old else m.name[len(prefix):];p=O/'busco'/rel;p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(t.extractfile(m).read())
 a=json.loads((O/'busco/completion.json').read_text());assert a['status']=='passed' and a['job_id']=='2351530' and a['plan_sha256']==sha(S/'busco.plan.v1.json');assert a['input']['selected_transcripts']==35681
 for rel,bind in a['outputs'].items():
  path=P/'source_data/red_algal_candidate_union_v2_20261123/red_algal_candidates.fasta' if rel=='inclusive_candidates.fasta' else O/'busco'/rel
  assert sha(path)==bind['sha256'] and path.stat().st_size==bind['bytes']
 prior=O/'busco/prior_summary.json';assert sha(prior)=='ba29071440ee6c7e10bc7d28a33652916687d5d9dc4fdb89e3cf48e7e9ba15be'
 before=json.loads(prior.read_text());assert before['versions']==a['versions'] and before['lineage_dataset']==a['lineage_dataset']
 mixed=B/'gelatinosum_automation/qc_review_20261108/BUSCO_full_table.tsv';assert sha(mixed)=='71469e2b2da728e060fdbf86dd72312726b7e51f7f6019fb1a9bf2520c8e854c';shutil.copy2(mixed,O/'busco/mixed_reference_full_table.tsv')
 out=[]
 for resource,d in [('Complete mixed assembly',before['results']),('Inclusive candidates',a['BUSCO_results'])]:
  for status,key in [('Single-copy complete','Single copy BUSCOs'),('Duplicated complete','Multi copy BUSCOs'),('Fragmented','Fragmented BUSCOs'),('Missing','Missing BUSCOs')]:out.append({'resource':resource,'status':status,'markers':d[key],'denominator':129,'percent':100*d[key]/129})
 pd.DataFrame(out).to_csv(O/'busco/BUSCO_mixed_vs_inclusive.csv',index=False)
 put(O/'busco/import_verification.json',{'status':'passed','actual_parent_batch_extern_completed_0_0':True,'candidate_FASTA_matches_existing_exact_sequence_bytes':True,'downloaded_proof_outputs_match_worker_checksums':True,'same_software_versions_and_marker_dataset':True,'no_whole_result_tree_download':True});print(json.dumps({'status':'passed','BUSCO_results':a['BUSCO_results']}))
if __name__=='__main__':main()
