"""Prospective review gates for independently protein/ORF-oriented current-final reads."""
from pathlib import Path
from host_quant_common_v7_20261122 import *
SAMPLES=['H1','H2','H7','H8','L2','L3','L7','L8','M2','M6','M7','M8']
def qualify(r):
 c=r['counts'];sense=c.get('unique_coding_sense',0);anti=c.get('unique_coding_antisense',0);n=sense+anti
 need(n>=500 and r['anchors_observed']>=100,'Insufficient independent coding evidence')
 need(c.get('read_pairs')==1000000,'Wrong diagnostic sample size')
 need(sense/n>=.9,'Coding-sense R1 support below unchanged90percent review gate')
 physical=c.get('unique_coding_+_sense',0)+c.get('unique_coding_-_antisense',0)
 need(physical/n>=.9,'Reference-relative ISF support below90percent within unique coding evidence')
 need(r['unique_coding']==dict(informative_pairs=n,sense_fraction=sense/n),'Coding fraction differs from counts')
 return dict(informative_pairs=n,anchors=r['anchors_observed'],coding_sense_fraction=sense/n,reference_forward_fraction=physical/n)
def diagnostic(p,review_dir=None):
 pending=p['orientation_diagnostic'];pr=ref(pending['path']);proof=read(pr);need(proof['plan']==pending['expected_plan'] and proof['job_id']==pending['job_id'],'Future diagnostic not from registered exact plan/job');need(proof['status']=='passed' and proof['schema']=='current_cds_orientation_diagnostic_v2' and proof['quantification_qualified'] is False,'Missing diagnostic')
 accounting(proof['job_id']);dp=read(proof['plan']);need(dp['final']==p['final'],'Diagnostic final mismatch');need(dp['diagnostic_sample']['pairs_per_library']==1000000 and dp['diagnostic_sample']['pilot_pairs_per_library']==50000,'Changed diagnostic/pilot sample contract')
 for x in dp['sources']:bound(x)
 need([x['sample'] for x in proof['libraries']]==SAMPLES,'Incomplete library diagnosis')
 anchors=read(proof['anchors']);need(anchors['criteria']['read_orientation_used_for_selection'] is False and anchors['criteria']['both_homology_signs_excluded'] is True,'Biased coding anchors')
 results={};module=None
 if review_dir is not None:
  module=load(next(x for x in dp['sources'] if x['path'].endswith('/current_cds_orientation_v2_20261122.py')),'frozen_orientation_diagnostic')
 for record in proof['libraries']:
  s=record['sample'];folder=Path(pr['path']).parent/s
  if module:
   sd=review_dir/s;sd.mkdir();actual=module.tally_sam(folder/'unrestricted.sam',anchors['anchors'],sd)
   for key in ['counts','unique_coding','all_best_consistent_coding','anchors_observed']:need(actual[key]==record[key],'Recomputed coding orientation differs')
   need(read(actual['per_anchor'])==read(record['per_anchor']),'Per-anchor evidence changed');need(module.prefix_digests({k:v['path'] for k,v in record['input_files'].items()})==record['pilot_prefix_sha256'],'Diagnostic pilot-prefix fingerprints changed')
   for key in ['R1','R2','orphan_R1','orphan_R2']:bound(record['input_files'][key])
   native=read(ref(folder/'unrestricted_mapping.command.json'))['argv']
   need(native==[dp['bowtie2']['path'],'--very-sensitive','--reorder','-k','5','-X','1000','-p','16','-x',dp['index_prefix'],'-1',record['input_files']['R1']['path'],'-2',record['input_files']['R2']['path'],'-S',str(folder/'unrestricted.sam')],'Diagnostic alignments restricted or rebound')
   need(read(ref(folder/'unrestricted_mapping.return.json'))['returncode']==0,'Diagnostic native command failed')
  results[s]=dict(metrics=qualify(record),pilot_prefix_sha256=record['pilot_prefix_sha256'])
 return dict(proof=pr,libraries=results,interpretation='Current coding-overlap sensitivity analysis plus documented original SMARTer FR chemistry supports ISF; whole-reference auto IU remains recorded; this does not measure assay purity, validate every transcript orientation, or establish host origin')
def check_inputs(review,sample,files):
 for key,path in files.items():need(ref(path)['sha256']==review['libraries'][sample]['pilot_prefix_sha256'][key],'Pilot and reviewed orientation inputs differ')
