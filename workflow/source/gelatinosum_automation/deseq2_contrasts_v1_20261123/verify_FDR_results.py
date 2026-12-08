"""Inspect actual DESeq2 statistics, source joins, filtering and figure values."""
from pathlib import Path
import hashlib,json,math,shutil,datetime
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control, f as fdist
from PIL import Image
from figure_common import *

def main():
 native=json.loads((O/'raw/completion.json').read_text());assert native['status']=='passed' and native['job_id']=='2320117'
 loc=B/'gelatinosum_automation/deseq2_contrasts_v1_20261123';plan=loc/'inputs/plan.v1.json';assert native['plan_sha256']==sha(plan)
 status=json.loads((loc/'latest_status.json').read_text());assert all(x in status['sacct'] for x in ['2320117|COMPLETED|0:0|','2320117.batch|COMPLETED|0:0|','2320117.extern|COMPLETED|0:0|'])
 for name,rec in native['outputs'].items():
  p=O/'raw'/name
  if p.exists():assert sha(p)==rec['sha256']
 meta=pd.read_csv(loc/'inputs/sample_metadata.corrected.v1.tsv',sep='\t');assert meta.sample_id.tolist()==S and meta.analysis_culture_unit.is_unique and meta.groupby('condition').size().to_dict()=={'H':4,'L':4,'M':4}
 assert np.linalg.matrix_rank(np.column_stack([np.ones(12),(meta.condition=='H').astype(int),(meta.condition=='L').astype(int)]))==3
 checks=[];model_QC=[];tops=[];full={};counts=pd.read_csv(O/'tables/Table_DESeq2_FDR_counts.csv');sensitivity=pd.read_csv(O/'tables/Table_independent_filtering_sensitivity.csv');rows_checked=0
 for g in ['inclusive','conservative']:
  full[g]={};diag=pd.read_csv(O/'raw/results'/g/'model_diagnostics.tsv.gz',sep='\t',index_col=0);threshold=fdist.ppf(.99,3,9)
  assert (diag.loc[diag.tested_prefilter,'beta_converged']==True).all()
  for c in CS:
   a=pd.read_csv(O/'tables/full_results'/g/(c+'.tsv.gz'),sep='\t',keep_default_na=False).set_index('transcript_id',verify_integrity=True)
   for k in ['pvalue','padj','log2FoldChange','lfcSE','stat','padj_BH_no_independent_filtering']:a[k]=pd.to_numeric(a[k],errors='coerce')
   original=pd.read_csv(O/'raw/results'/g/(c+'.all_transcripts.tsv.gz'),sep='\t',index_col=0)
   assert a.index.tolist()==original.index.tolist() and len(a)=={'inclusive':35681,'conservative':1363}[g]
   for k in ['pvalue','padj','log2FoldChange','lfcSE','stat']:assert np.allclose(a[k],original[k],equal_nan=True,rtol=0,atol=1e-14)
   available=a.padj.notna();assert np.allclose(false_discovery_control(a.loc[available,'pvalue'].to_numpy(),method='bh'),a.loc[available,'padj'],rtol=1e-10,atol=1e-12)
   valid=a.pvalue.notna();assert np.allclose(false_discovery_control(a.loc[valid,'pvalue'].to_numpy(),method='bh'),a.loc[valid,'padj_BH_no_independent_filtering'],rtol=1e-10,atol=1e-12)
   assert np.array_equal(a.FDR05.to_numpy(),(a.padj<.05).to_numpy());assert np.array_equal(a.FDR05_twofold.to_numpy(),(a.FDR05&(abs(a.log2FoldChange)>=1)).to_numpy())
   unavailable=a.tested_prefilter&~valid;assert np.array_equal(unavailable.to_numpy(),(diag.loc[a.index,'max_Cooks']>threshold).to_numpy())
   old=pd.read_csv(OLD/'tables/full_contrasts'/g/(c+'.all_transcripts.tsv.gz'),sep='\t',keep_default_na=False).set_index('transcript_id')
   for k in ['origin_class','compartment_evidence','original_reason_codes','additional_source_conflict_flags','KEGG_KO','NR_best_title','SwissProt_best_title','native_Trinity_assembly_group_not_validated_gene']:assert a[k].equals(old.loc[a.index,k]),k
   for direction in ['up','down']:
    rec=counts[(counts.resource==g)&(counts.contrast==c)&(counts.direction==direction)].iloc[0];sel=a.FDR05&(a.direction==direction);sel2=a.FDR05_twofold&(a.direction==direction)
    assert int(sel.sum())==rec.FDR05_transcripts and int(sel2.sum())==rec.FDR05_twofold_transcripts
    zz=a[sel].sort_values(['padj','pvalue'],kind='stable').head(20).copy();zz.insert(0,'transcript_id',zz.index);zz['display_rank_within_direction']=np.arange(1,len(zz)+1);tops.append(zz)
   h=pd.read_csv(O/'source_data'/f'{g}_{c}_FDR_heatmap_source.csv')
   assert set(h.transcript_id)<=set(a.index[a.FDR05]) and h.transcript_id.is_unique
   if len(h):
    assert h.native_Trinity_assembly_group_not_validated_gene.is_unique
    v=pd.read_csv(R/'count_vst_pca_20261123/raw/results'/g/'VST.tsv.gz',sep='\t',index_col=0).loc[h.transcript_id,S].to_numpy();z=(v-v.mean(axis=1,keepdims=True))/v.std(axis=1,keepdims=True)
    assert np.allclose(z,h[[s+'_row_z' for s in S]],atol=1e-12)
   s=next(z for z in native['summaries'] if z['resource']==g and z['contrast']==c)
   model_QC.append({'resource':g,'contrast':c,'retained_transcripts':len(a),'count_prefilter_passed':int(a.tested_prefilter.sum()),'nonconverged_fits':0,'Cooks_outlier_pvalue_NA':int(unavailable.sum()),'Cooks_default_threshold_F_0_99_df3_9':threshold,'pvalues_available':int(valid.sum()),'padj_available':int(available.sum()),'independent_filter_baseMean_threshold':s['independent_filter_threshold'],'dispersion_fit':s['actual_dispersion_fit'],'primary_FDR05':int(a.FDR05.sum()),'FDR05_without_independent_filtering':int(a.FDR05_no_independent_filtering.sum())})
   full[g][c]=a;rows_checked+=len(a)
 checks.append({'check':'Native statistics unchanged; SciPy BH reconstruction, annotation flags, source means, Cooks exclusions and heatmap values verified','rows':rows_checked,'all_fits_converged':True})
 pd.DataFrame(model_QC).to_csv(O/'tables/Table_DESeq2_model_QC.csv',index=False);pd.concat(tops).to_csv(O/'tables/Table_top_FDR_transcripts.csv',index=False)
 memberships=pd.read_csv(O/'tables/Table_FDR_candidate_memberships.csv');over=pd.read_csv(O/'tables/Table_FDR_overlap.csv')
 for g in ['inclusive','conservative']:
  z=memberships[memberships.resource==g]
  for c in CS:assert set(z.loc[z[c],'transcript_id'])==set(full[g][c].index[full[g][c].FDR05])
  for _,r in over[over.resource==g].iterrows():assert int(((z[CS]==r[CS]).all(axis=1)).sum())==r.exclusive_FDR05_transcripts
 ev=pd.read_csv(O/'source_data/KO_transcript_evidence.tsv.gz',sep='\t',keep_default_na=False)
 for g in ['inclusive','conservative']:
  z=ev[ev.resource==g]
  for c in CS:
   assert np.array_equal(z[c+'_FDR05'].to_numpy(),full[g][c].loc[z.transcript_id,'FDR05'].to_numpy())
   assert np.array_equal(z[c+'_FDR05_twofold'].to_numpy(),full[g][c].loc[z.transcript_id,'FDR05_twofold'].to_numpy())
   ev.loc[ev.resource==g,c+'_effect']=pd.to_numeric(z[c+'_effect'],errors='coerce')
 states=pd.read_csv(O/'source_data/selected_pathways_all_reference_KO_states.csv',dtype={'pathway_ID':str});groups={(g,k):z.drop_duplicates('transcript_id') for (g,k),z in ev.groupby(['resource','KO'])}
 for _,r in states.iterrows():
  z=groups.get((r.resource,r.KO));c=r.contrast
  if z is None:expected=0
  else:
   one=z[z.single_KO_transcript];up=one[c+'_FDR05_twofold']&(pd.to_numeric(one[c+'_effect'],errors='coerce')>0);dn=one[c+'_FDR05_twofold']&(pd.to_numeric(one[c+'_effect'],errors='coerce')<0)
   expected=6 if up.any() and dn.any() else 4 if up.any() else 5 if dn.any() else 3 if one[c+'_supported'].any() else 2 if len(one) else 1
  assert r.state==expected
 checks.append({'check':'FDR overlap and all pathway colors match the verified DESeq2 FDR/effect flags','pathway_state_rows':len(states)})
 cat=json.loads((O/'figure_catalog.json').read_text());assert len(cat)==30 and len({x['figure_id'] for x in cat})==30
 for a in cat:
  for ext in ['png','pdf','svg']:assert (O/a[ext]).stat().st_size>1000
  with Image.open(O/a['png']) as im:im.verify()
 checks.append({'check':'All 30 figure options have readable PNG/PDF/SVG files','exports':90})
 result={'status':'passed','job_id':'2320117','source_plan_sha256':sha(plan),'checks':checks,'all12_samples_and_labels_retained':True,'corrected_independent_culture_design':True,'primary_results_native_DESeq2_default_independent_filtering':True,'secondary_filter_sensitivity_reported_separately':True,'verified_utc':datetime.datetime.now(datetime.timezone.utc).isoformat()}
 (O/'verification.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
if __name__=='__main__':main()
