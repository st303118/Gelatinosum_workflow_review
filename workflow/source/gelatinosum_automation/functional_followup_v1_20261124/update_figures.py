"""Build a complete revised figure collection, retaining the verified earlier panels."""
import collections,gzip,shutil,textwrap
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from common import *

CAT=[];UP='#bd4d38';DOWN='#356d9d';INK='#263746';GRAY='#89969e';CSLAB=['H/M','L/M','H/L (secondary)'];SAMPLES=['L2','L3','L7','L8','M2','M6','M7','M8','H1','H2','H7','H8']
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'svg.fonttype':'none','savefig.facecolor':'white'})
def save(fig,name,section,title,caption,source):
 for ext in ['png','pdf','svg']:fig.savefig(O/'figures'/section/(name+'.'+ext),dpi=220,bbox_inches='tight',pad_inches=.15)
 plt.close(fig);CAT.append({'figure_id':name,'section':section,'title':title,'caption':caption,'source_data':source,**{ext:str(Path('figures')/section/(name+'.'+ext)) for ext in ['png','pdf','svg']}})
def footer(fig,s):fig.text(.5,.01,s,ha='center',va='bottom',fontsize=8,color=GRAY)
def copy_core():
 manifest={x['path']:x['sha256'] for x in json.loads((OLD/'paper_manifest.json').read_text())['files']}
 for folder in ['figures','tables','source_data']:
  for p in (OLD/folder).rglob('*'):
   if p.is_file():
    rel=p.relative_to(OLD);assert sha(p)==manifest[str(rel)];dest=O/rel;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(p,dest)
 CAT.extend(json.loads((OLD/'figure_catalog.json').read_text()))
 (O/'provenance/previous_package').mkdir(exist_ok=True)
 for name in ['paper_manifest.json','completion.json','verification.json']:shutil.copy2(OLD/name,O/'provenance/previous_package'/name)
def busco():
 a=pd.read_csv(O/'busco/BUSCO_mixed_vs_inclusive.csv');statuses=['Single-copy complete','Duplicated complete','Fragmented','Missing'];cols=['#246b8c','#8fc6d0','#dfa83c','#d3d9de'];fig,axes=plt.subplots(1,2,figsize=(13.8,5.2),gridspec_kw={'width_ratios':[1.1,1]});ax=axes[0]
 for y,g in enumerate(['Complete mixed assembly','Inclusive candidates']):
  left=0
  for status,col in zip(statuses,cols):
   r=a[(a.resource==g)&(a.status==status)].iloc[0];ax.barh(y,r['percent'],left=left,color=col,label=status if y==0 else None,edgecolor='white')
   if r['percent']>5:ax.text(left+r['percent']/2,y,f'{int(r.markers)}\n({r["percent"]:.1f}%)',ha='center',va='center',fontsize=8,color='white' if col==cols[0] else INK)
   left+=r['percent']
 ax.set_yticks([0,1],['Full mixed\n700,854 transcripts','Inclusive\n35,681 candidates']);ax.invert_yaxis();ax.set_xlim(0,100);ax.set_xlabel('Percentage of 129 BUSCO markers');ax.set_title('A  Same software and marker reference',fontweight='bold');ax.legend(frameon=False,loc='upper center',bbox_to_anchor=(.5,-.2),ncol=2,fontsize=9)
 t=pd.read_csv(O/'busco/marker_comparison.tsv',sep='\t');order=['Complete','Duplicated','Fragmented','Missing'];mat=pd.crosstab(t.mixed_assembly,t.inclusive_candidates).reindex(index=order,columns=order,fill_value=0);ax=axes[1];ax.imshow(mat,cmap='Blues',vmin=0,vmax=45)
 for i in range(4):
  for j in range(4):ax.text(j,i,str(mat.iloc[i,j]),ha='center',va='center',color='white' if mat.iloc[i,j]>23 else INK,fontsize=12)
 ax.set_xticks(range(4),['Single','Duplicated','Fragmented','Missing'],rotation=30,ha='right');ax.set_yticks(range(4),['Single','Duplicated','Fragmented','Missing']);ax.set_xlabel('Inclusive candidates');ax.set_ylabel('Full mixed assembly');ax.set_title('B  Marker-status transitions',fontweight='bold');fig.tight_layout(rect=[0,.12,1,1],w_pad=2.5);footer(fig,'BUSCO 6.1.0 | eukaryota_odb12 (2025-07-01), n=129 | Transcriptome mode | Not a purity estimate')
 save(fig,'Fig_08_inclusive_BUSCO','main','Mixed-reference and inclusive-set BUSCO','Exact same BUSCO version and cached 129-marker reference. Complete markers decrease from 85/129 (65.9%) in the mixed reference to 71/129 (55.0%) in the inclusive candidates; duplicated complete markers decrease from 35 to 8. Inclusive fragmented/missing counts are 35/23. Status transitions are observed calls on two sequence resources, not guaranteed monotonic gene recovery. Fewer duplicates can reflect taxonomic restriction or redundant transcript removal; it does not prove purity or full gene recovery. The broad-eukaryotic marker set is not Rhodophyta-specific.','busco/BUSCO_mixed_vs_inclusive.csv; busco/marker_comparison.tsv')
def significant_terms():
 rows=[]
 for c in CS:
  a=pd.read_csv(O/'enrichment/inclusive'/(c+'.primary_with_sensitivities.tsv.gz'),sep='\t');rows.append(a[a.enriched_FDR05])
 return pd.concat(rows,ignore_index=True)
def enrichment():
 a=significant_terms();a.to_csv(O/'enrichment/Primary_enriched_inclusive_terms_with_sensitivity.csv',index=False);fig,axes=plt.subplots(1,2,figsize=(14.2,6.8),gridspec_kw={'width_ratios':[1.4,1]});ax=axes[0];labels=[]
 for i,r in a.iterrows():
  labels.append(r['name']+'\n'+r.contrast.replace('_vs_','/')+'; '+r.direction)
  for shift,field,mark,col,label in [(0,'q_BH_all_collections','o','#246b8c','Primary ORA'),(.13,'representative_q','^','#d29b37','Fixed representative'),(-.13,'no_independent_filtering_q','s','#697d8a','No independent filter')]:
   if pd.notna(r.get(field)):ax.scatter(-np.log10(max(r[field],1e-20)),i+shift,c=col,marker=mark,s=45,label=label if i==0 else None,zorder=4)
   else:ax.text(.03,i+shift,'not tested',fontsize=7,color=col,va='center')
 ax.axvline(-np.log10(.05),ls='--',c=UP,lw=.8);ax.set_yticks(range(len(a)),labels,fontsize=9);ax.invert_yaxis();ax.set_xlabel('-log10(BH q)');ax.set_title('A  GO results and sensitivity',fontweight='bold');ax.legend(loc='upper center',bbox_to_anchor=(.5,-.17),ncol=1,frameon=False,fontsize=9);ax.grid(axis='x',alpha=.15)
 s=pd.read_csv(O/'enrichment/enrichment_summary.csv');s=s[s.resource=='inclusive'];ax=axes[1];labels=[];counts=[];kegg=[]
 for c in CS:
  b=pd.read_csv(O/'enrichment/inclusive'/(c+'.primary.tsv.gz'),sep='\t')
  for dr in ['all','up','down']:
   z=b[(b.direction==dr)&b.enriched_FDR05];counts.append(int(z.collection.str.startswith('GO_').sum()));kegg.append(int((z.collection=='KEGG').sum()));labels.append(c.replace('_vs_','/')+' '+dr)
 y=np.arange(9);ax.barh(y,np.array(counts)-.0,color='#246b8c',label='GO');ax.scatter(kegg,y,c='#d29b37',marker='D',s=25,label='KEGG',zorder=5);ax.set_yticks(y,labels,fontsize=9);ax.invert_yaxis();ax.set_xticks(range(0,4));ax.set_xlabel('Enriched terms at primary q<0.05');ax.set_title('B  All tested comparison/direction families',fontweight='bold');ax.legend(frameon=False);fig.tight_layout(rect=[0,.14,1,1],w_pad=3);footer(fig,'BH across GO BP/MF/CC + prespecified KEGG maps per contrast/direction | No fold-change screen | Sensitivity is material')
 save(fig,'Fig_09_GO_KEGG_enrichment','main','GO/KEGG enrichment and robustness','One-sided Fisher over-representation against the actual adjusted-p-eligible, collection-annotated background for each contrast. All background terms with 5-500 members were tested, including zero-hit terms; BH pooled GO BP/MF/CC and non-overview KEGG maps per resource/contrast/direction. H/M all: calcium-mediated signaling; H/M lower: calcium-mediated signaling and translational elongation; H/L higher: protein folding and maturation. No KEGG pathway passed. None of these GO entries remains q<0.05 under the fixed representative sensitivity, and H/L entries are also independent-filter sensitive. This can reflect redundancy, feature choice and lower power; it does not prove false positives. Calcium-associated membership is largely EF1-alpha-associated annotation and is not evidence of an independent activated calcium pathway.','enrichment/Primary_enriched_inclusive_terms_with_sensitivity.csv; enrichment/enrichment_summary.csv')
def forest():
 selected={'TRINITY_DN10463_c0_g6_i1':'Elongation factor 1-alpha-like','TRINITY_DN301124_c0_g2_i1':'Ribosomal protein S7-like','TRINITY_DN73023_c0_g1_i6':'Ribosomal protein L4-like','TRINITY_DN7279_c0_g2_i1':'Beta-tubulin-like (multi-KO)','TRINITY_DN43919_c0_g1_i1':'Cation-transporting ATPase-like','TRINITY_DN404070_c0_g1_i1':'GAPDH-like (K00134)','TRINITY_DN122253_c0_g1_i1':'DnaJ-like chaperone','TRINITY_DN138351_c0_g1_i1':'HSP40-like (multi-KO)','TRINITY_DN134761_c0_g1_i2':'BiP-like chaperone (multi-KO)','TRINITY_DN229871_c0_g1_i1':'Endoplasmin-like chaperone','TRINITY_DN303232_c0_g1_i1':'Chaperonin 60-like','TRINITY_DN558654_c0_g1_i1':'Calnexin-like (multi-KO)'};fig,axes=plt.subplots(1,3,figsize=(16,8.3),sharey=True);rows=[]
 for j,c in enumerate(CS):
  a=frame('inclusive',c);ax=axes[j]
  for i,(q,label) in enumerate(selected.items()):
   r=a.loc[q];lf=float(r.log2FoldChange);lo=float(r.Wald95_log2FC_low);hi=float(r.Wald95_log2FC_high);color=(UP if lf>0 else DOWN) if r.FDR05 else '#afb8be';ax.errorbar(lf,i,xerr=[[lf-lo],[hi-lf]],fmt='o',color=color,ms=5,capsize=2,lw=1);rows.append({'transcript_id':q,'display_putative_homologue':label,'contrast':c,'log2FoldChange':lf,'Wald95_low':lo,'Wald95_high':hi,'padj':r.padj,'FDR05':r.FDR05,'original_reason_codes':r.original_reason_codes,'additional_source_conflict_flags':r.additional_source_conflict_flags,'KEGG_KO':r.KEGG_KO})
  ax.axvline(0,c=GRAY,lw=.7);ax.set_title(CSLAB[j],fontweight='bold');ax.set_xlabel('DESeq2 log2 fold change (MLE), 95% Wald interval');ax.grid(axis='y',alpha=.12)
 axes[0].set_yticks(range(len(selected)),[label+'\n'+q.replace('TRINITY_','') for q,label in selected.items()],fontsize=8);axes[0].invert_yaxis();fig.suptitle('Selected FDR transcript homologues and effect uncertainty',fontweight='bold');fig.tight_layout(rect=[0,.07,1,.95],w_pad=2);footer(fig,'Illustrative functional review; not a new selection/test | Red/blue: FDR<0.05; gray: not significant | Exact identity/origin remains provisional')
 pd.DataFrame(rows).to_csv(O/'transcript_review/Illustrative_homologue_effect_intervals.csv',index=False)
 save(fig,'Fig_10_functional_homologue_effects','main','Illustrative significant-transcript homologues','Examples span translation, cytoskeleton, central metabolism and protein-folding annotations in the actual inclusive significant lists. All retained rows are significant in at least one comparison; individual gray points are not significant in that contrast. Estimates and approximate unshrunken Wald intervals are reused exactly. Functions are putative homology labels, not validated enzyme substrates, B. gelatinosum genes or compartment assignments. Multi-KO cases and original origin flags remain in the source table. These examples do not replace the complete lists or validate pathway activation.','transcript_review/Illustrative_homologue_effect_intervals.csv')
def review_figures():
 a=pd.read_csv(O/'transcript_review/functional_origin_review_summary.csv');a=a[(a.resource=='inclusive')&(a.direction=='all')].set_index('contrast').loc[CS];fig,axes=plt.subplots(1,2,figsize=(14,5.4));den=a.FDR_transcripts.to_numpy();x=np.arange(3);width=.17
 for j,(col,label) in enumerate([('with_predicted_ORF','Predicted ORF'),('with_complete_predicted_CDS','Complete predicted CDS')]):axes[0].bar(x+(j-.5)*.3,100*a[col]/den,.27,label=label,color=['#2c7f8b','#8dbab7'][j])
 axes[0].set_xticks(x,CSLAB);axes[0].set_ylim(0,105);axes[0].set_ylabel('Percentage of significant transcripts');axes[0].set_title('A  Coding-sequence evidence');axes[0].legend(frameon=False)
 cols=['NR_Swiss_lineage_conflict','non_red_seed_flag','organelle_or_shared_risk','multiple_KO_transcripts','ORF_orientation_interval_conflict'];labels=['NR/Swiss\nlineage conflict','Non-red\neggNOG seed','Organelle/shared\nrisk','Multiple\nKOs','ORF interval/\norientation flag'];values=a[cols].to_numpy()/den[:,None]*100;im=axes[1].imshow(values,cmap='YlOrBr',vmin=0,vmax=100,aspect='auto')
 for i in range(3):
  for j in range(5):axes[1].text(j,i,f'{int(a.iloc[i][cols[j]])}/{den[i]}',ha='center',va='center',fontsize=8,color='white' if values[i,j]>65 else INK)
 axes[1].set_xticks(range(5),labels,fontsize=8);axes[1].set_yticks(range(3),CSLAB);axes[1].set_title('B  Preserved, overlapping review flags');fig.colorbar(im,ax=axes[1],shrink=.55,label='% of significant transcripts');fig.tight_layout(rect=[0,.08,1,1]);footer(fig,'Flags overlap and are not probabilities of contamination | Complete predicted CDS does not validate function or origin')
 save(fig,'Fig_S12_FDR_annotation_review','supplement_inclusive','Functional and origin evidence in significant transcripts','All actual inclusive FDR discoveries are included: 161/37/144 across H/M,L/M,H/L. Coding evidence and original source flags are shown without discarding any transcript. Flags can overlap; absence of a flag is not proof of host/species/nuclear identity. Complete CDS refers to TransDecoder prediction, not a validated full gene or biochemical function.','transcript_review/functional_origin_review_summary.csv')
 fig,axes=plt.subplots(2,3,figsize=(13,7.5))
 for j,c in enumerate(CS):
  b=frame('inclusive',c);b=b[b.padj.notna()]
  for i,col in enumerate(['length_nt','baseMean']):
   ax=axes[i,j]
   for label,z,color in [('Eligible background',b,'#83959e'),('FDR foreground',b[b.FDR05],UP)]:
    vals=np.sort(np.log10(pd.to_numeric(z[col])+1));ax.plot(vals,np.arange(1,len(vals)+1)/len(vals),label=label,c=color)
   ax.set_title(CSLAB[j] if i==0 else '');ax.set_xlabel('log10('+('transcript length (nt)' if col=='length_nt' else 'mean normalized expression')+' +1)');ax.set_ylabel('Empirical cumulative fraction')
 axes[0,0].legend(frameon=False,fontsize=8);fig.tight_layout(rect=[0,.07,1,.95]);fig.suptitle('Length and expression distributions of the discovery universe',fontweight='bold');footer(fig,'Background: all transcripts with an available adjusted p-value in the comparison | No new DE fitting')
 save(fig,'Fig_S13_enrichment_selection_bias','supplement_inclusive','Length and expression selection-bias diagnostics','Foreground and eligible-universe distributions are shown independently of functional-category membership. RNA-seq discovery probability can vary with abundance and sequence length. An efficient-score term-association sensitivity conditions on log length and log mean expression plus quadratic terms; it is secondary, asymptotic and does not make related transcripts independent. The primary enriched entries were independently verified with native R.','tables/main/{contrast}.all_transcripts.tsv.gz')
 terms=significant_terms();members=set().union(*(set(x.split(';')) for x in terms.foreground_transcript_IDs));ann=pd.read_csv(O/'transcript_review/All_FDR_transcript_function_origin_review.tsv.gz',sep='\t',keep_default_na=False).set_index('transcript_id');ids=sorted(members,key=lambda q:ann.loc[q,'display_function_homologue']);v=pd.read_csv(P/'reporting_20261123/count_vst_pca_20261123/raw/results/inclusive/VST.tsv.gz',sep='\t',index_col=0).loc[ids,SAMPLES];z=v.sub(v.mean(1),axis=0).div(v.std(1,ddof=0),axis=0);fig,ax=plt.subplots(figsize=(11,12.5));im=ax.imshow(z,cmap='RdBu_r',vmin=-2.5,vmax=2.5,aspect='auto');labels=[q.replace('TRINITY_','')+' | '+textwrap.shorten(ann.loc[q,'display_function_homologue'],28,placeholder='...') for q in ids];ax.set_yticks(range(len(ids)),labels,fontsize=7.5);ax.set_xticks(range(12),SAMPLES,rotation=45,ha='right');ax.axvline(3.5,c='white',lw=2);ax.axvline(7.5,c='white',lw=2);fig.colorbar(im,ax=ax,shrink=.4,label='Row-standardized original VST');ax.set_title('Transcripts contributing to primary enriched GO entries',fontweight='bold');fig.tight_layout(rect=[0,.06,1,1]);footer(fig,'FDR/enrichment-selected display | All original samples retained | Not independent confirmation of group clustering')
 v.assign(transcript_id=v.index).to_csv(O/'transcript_review/Enriched_GO_member_VST_values.csv',index=False)
 save(fig,'Fig_S14_enriched_GO_member_heatmap','supplement_inclusive','Expression profiles of enriched-term members','The union of unique foreground transcripts contributing to the primary enriched GO entries is shown, retaining all 12 original labels. Original VST values are reused and standardized per transcript for display only. Selection is conditional on DE and enrichment; clustering patterns cannot serve as independent validation. Multiple fragments/isoforms, pleiotropic annotations and origin conflicts remain in the member-review table.','transcript_review/Enriched_GO_member_VST_values.csv; enrichment/Enriched_term_member_function_review.csv')
def manual_term_review():
 ann=pd.read_csv(O/'transcript_review/All_FDR_transcript_function_origin_review.tsv.gz',sep='\t',keep_default_na=False).set_index('transcript_id');terms=significant_terms();members=[];summary=[]
 for _,r in terms.iterrows():
  ids=r.foreground_transcript_IDs.split(';');z=ann.loc[ids];ko=collections.Counter(k for val in z.KEGG_KO for k in set(__import__('re').findall(r'K\d{5}',val)));single=z[z.KO_count==1];flags=z[['NR_Swiss_lineage_conflict_flag','non_red_eggNOG_seed_flag','organelle_or_shared_risk_flag']].sum().to_dict()
  if r.term=='GO:0019722':decision='7 of8 members carry EF1-alpha KO K03231; this pleiotropic transferred annotation is not independent multi-component calcium-pathway evidence. Report cautiously as a transcript-category result.'
  elif r.term=='GO:0006414':decision='10 of13 members carry EF1-alpha KO K03231; repeated family/fragment representation limits an independent-gene or coordinated-pathway claim.'
  else:decision='Chaperone/protein-processing homologues are plausible, but memberships overlap and several are multi-KO or origin-conflicted. Higher H/L is a candidate expression pattern; enrichment is not robust to representative or no-independent-filter sensitivities.'
  summary.append({'contrast':r.contrast,'direction':r.direction,'term':r.term,'name':r['name'],'primary_q':r.q_BH_all_collections,'representative_q':r.representative_q,'no_filter_q':r.no_independent_filtering_q,'foreground_transcripts':len(ids),'native_assembly_groups_not_validated_genes':z[GROUP].nunique(),'single_KO_member_transcripts':len(single),'distinct_single_KO_families':len(set(single.KEGG_KO)),'all_KO_member_counts':json.dumps(dict(ko),sort_keys=True),'functional_review':decision,**flags})
  for q in ids:members.append({'contrast':r.contrast,'direction':r.direction,'term':r.term,'term_name':r['name'],'transcript_id':q,**ann.loc[q].to_dict()})
 pd.DataFrame(summary).to_csv(O/'enrichment/Enriched_term_specificity_review.csv',index=False);pd.DataFrame(members).to_csv(O/'enrichment/Enriched_term_member_function_review.csv',index=False)
def main():
 setup();assert not (O/'figure_catalog.json').exists();copy_core();manual_term_review();busco();enrichment();forest();review_figures()
 for name in ['analysis_plan.json','busco.plan.v1.json','busco_local_validation.json','busco_release_receipt.json','review_preflight_correction.json','review_preflight_count_assumption_failure.txt','review_query_coordinate_failure.txt']:
  p=S/name
  if p.exists():shutil.copy2(p,O/'provenance'/name)
 with (S/'references/go-basic.obo').open('rb') as src,gzip.open(O/'references/go-basic.obo.gz','wb') as dst:shutil.copyfileobj(src,dst)
 for name in ['orf_candidates_completion.json','orf_predict_completion.json']:shutil.copy2(S/'references'/name,O/'provenance'/name)
 (O/'provenance/analysis_sources').mkdir(exist_ok=True)
 for p in S.glob('*.py'):shutil.copy2(p,O/'provenance/analysis_sources'/p.name)
 for p in S.glob('*.R'):shutil.copy2(p,O/'provenance/analysis_sources'/p.name)
 put(O/'figure_catalog.json',CAT);pd.DataFrame(CAT).to_csv(O/'figure_index.csv',index=False);print(json.dumps({'figures':len(CAT),'new_figures':6,'main_options':sum(x['section']=='main' for x in CAT)}))
if __name__=='__main__':main()
