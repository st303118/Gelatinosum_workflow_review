"""Exact native diagnostic acceptance; does not qualify the all-library pilot."""
from host_quant_common_v7_20261122 import *
def repair_admission(p):
 pending=p['export_compatibility_diagnostic'];proofref=ref(pending['path']);proof=read(proofref)
 need(proof['schema']=='quant_export_compat_diagnostic_v1' and proof['status']=='passed' and proof['job_id']==pending['job_id'] and proof['plan']==pending['expected_plan'],'Wrong export diagnostic')
 accounting(proof['job_id']);need(proof['strict_bam_compatibility_repair_supported'] is True and proof['quantification_pilot_passed'] is False,'No native support for narrow compatibility correction')
 plan=read(proof['plan']);old=read(plan['quant_plan']);need(old['final']==p['final'] and old['salmon']==p['salmon'] and old['samtools']==p['samtools'],'Repair diagnostic method/reference changed')
 for s in plan['sources']:bound(s)
 h1=proof['H1_results']['bam'];native={k:read(plan['H1_metadata'][k])['num_mapped'] for k in ['paired','orphan_R1','orphan_R2']}
 need(h1['source_counts']==h1['filter_counts']==native and h1['counts_match'] is True,'H1 native/filter counts not reconciled')
 fit=h1['fit'];n=sum(native.values());need(fit['status']=='passed' and fit['accepted_fragments']==fit['native_mapped']==fit['BAM_audit']['mapped_fragments']==n and abs(fit['estimated_fragments']-n)<1,'H1 fit not conserved');bound(fit['quant'])
 control=read(proof['wrong_strand_control']);need(control['status']=='passed' and control['fit']['accepted_fragments']==control['fit']['native_mapped']==7970 and abs(control['fit']['estimated_fragments']-7970)<1,'Native wrong-strand negative control not conserved')
 for k,r in control['filter_stats'].items():need(r['raw_fragments']-r['retained_fragments']==10 and r['excluded_only_fragments']==10,'Synthetic incompatible fragments not exactly accounted')
 return dict(status='accepted_for_new_pilot_only',diagnostic=proofref,H1_accepted_fragments=n,H1_exported_fragments=sum(h1['raw_counts'].values()),H1_excluded_only_fragments=sum(h1['raw_counts'].values())-n,wrong_strand_control_accepted_fragments=7970,method='Keep only native library-compatible placements before orphan provenance tagging and joint BAM fitting; preserve all original exports and count excluded evidence; native accepted counts/BAM/native fit/fitted counts must still agree exactly')
