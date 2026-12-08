"""Preserve native statistics; add annotations and a prespecified pooled FDR check."""
from pathlib import Path
import collections,csv,datetime,gzip,hashlib,html,json,math,os,re,shutil,sys
from zoneinfo import ZoneInfo

BASE=Path(__file__).resolve().parents[2]
HERE=Path(__file__).resolve().parent
OUT=BASE/'data_for_gelatinosum_paper/other_lineage_DESeq2_20261127'
GROUPS=['midge','bdelloid','diatom'];CS=['H_vs_M','L_vs_M','H_vs_L']
NAMES={'midge':'Midge-related RNA','bdelloid':'Bdelloid rotifer-related RNA','diatom':'Diatom-related RNA'}
SAMPLES=['L2','L3','L7','L8','M2','M6','M7','M8','H1','H2','H7','H8']
csv.field_size_limit(64*1024**2)
def load(p):
 op=gzip.open if str(p).endswith('.gz') else open
 with op(p,'rt') as f:return list(csv.DictReader(f,delimiter='\t'))
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def put(p,x):p.write_text(json.dumps(x,indent=2)+'\n')
def write(p,rows,fields=None):
 rows=list(rows);fields=fields or list(rows[0]);op=gzip.open if str(p).endswith('.gz') else open
 with op(p,'wt',newline='') as f:
  w=csv.DictWriter(f,fieldnames=fields,delimiter='\t',extrasaction='raise');w.writeheader();w.writerows(rows)
def bh(pairs):
 out={};p=sorted(pairs);n=len(p);q=1.
 for i in range(n-1,-1,-1):
  x,key=p[i];q=min(q,x*n/(i+1));out[key]=q
 return out
def function_label(a):
 x=a['orthology_preferred_names']
 if x and x!='-':return x
 m=re.search(r'Full=([^;]+)',a['SwissProt_best_title'])
 if m:return m.group(1)
 x=a['orthology_descriptions']
 return x if x and x!='-' else 'Uncharacterized / no transferred function'

def main():
 for n in ['tables','figures','scripts']:(OUT/n).mkdir(exist_ok=True)
 annotations={a['transcript_id']:a for a in load(OUT/'source_data/cohort_annotations.tsv.gz')};assert len(annotations)==80269
 plan=json.loads((HERE/'inputs/plan.json').read_text());summaries={};data={};allsets={};checks=[]
 for g in GROUPS:
  d=OUT/'native'/g;comp=json.loads((d/'completion.json').read_text());assert comp['status']=='passed' and comp['reference_bin']==g
  for name,b in comp['outputs'].items():
   f=d/name
   if f.exists():assert f.stat().st_size==b['bytes'] and sha(f)==b['sha256']
  summaries[g]=json.loads((d/'results/R_summary.json').read_text());assert summaries[g]['samples']==SAMPLES
  cfg=next(x for x in plan['cohorts'] if x['name']==g);ids=(BASE/'data_for_gelatinosum_paper/coextracted_lineage_nr_review_20261127/candidate_ID_lists'/Path(cfg['ids_path']).name).read_text().splitlines();allsets[g]=set(ids)
  for c in CS:
   rows=load(d/f'results/{c}.all.tsv.gz');assert len(rows)==cfg['transcripts'] and [r['transcript_id'] for r in rows]==ids
   finite=[]
   for r in rows:
    q=r['transcript_id'];assert annotations[q]['reference_bin']==g
    if r['pvalue']:assert abs(float(r['pvalue'])-math.erfc(abs(float(r['stat']))/math.sqrt(2)))<2e-12
    if r['padj']:finite.append((float(r['pvalue']),q))
   expected=bh(finite)
   for r in rows:
    if r['padj']:assert abs(expected[r['transcript_id']]-float(r['padj']))<2e-12
    assert (r['FDR05']=='TRUE')==(bool(r['padj']) and float(r['padj'])<.05)
   data[g,c]=rows;checks.append({'bin':g,'contrast':c,'rows':len(rows),'native_Wald_BH_reconstructed':True})
 assert len(set.union(*allsets.values()))==sum(map(len,allsets.values()))==80269
 pooled={};family=[]
 for c in CS:
  pairs=[(float(r['pvalue']),(g,r['transcript_id'])) for g in GROUPS for r in data[g,c] if r['pvalue']]
  pooled[c]=bh(pairs);family.append({'contrast':c,'finite_fitted_P_values':len(pairs),'family':'All three co-extracted RNA bins within this contrast; no native independent filtering','alpha':.05})
 write(OUT/'tables/pooled_testing_families.tsv',family)
 counts=[];unions={};toprows=[];sig_data={};native_genes=collections.defaultdict(set);pooled_genes=collections.defaultdict(set)
 for g in GROUPS:
  unions[g]={'native':set(),'pooled':set(),'primary_native':set()}
  for c in CS:
   out=[];sig=[];pool_sig=[];st=collections.Counter()
   for r in data[g,c]:
    q=r['transcript_id'];a=annotations[q];new=dict(r)
    qpool=pooled[c].get((g,q));new['padj_across_bins_same_contrast']='' if qpool is None else qpool
    ps=qpool is not None and qpool<.05;new['FDR05_across_bins_same_contrast']='TRUE' if ps else 'FALSE'
    new['pooled_FDR_family']='All finite fitted P values across three prespecified co-extracted RNA bins in this contrast'
    new['pooled_test_status']='pooled_padj_available' if qpool is not None else 'native_pvalue_unavailable_or_low_count'
    for k,v in a.items():
     if k in new:assert new[k]==v
     else:new[k]=v
    new['putative_function_label']=function_label(a);out.append(new)
    native=r['FDR05']=='TRUE';st['native_up']+=native and r['direction']=='up';st['native_down']+=native and r['direction']=='down'
    st['pooled_up']+=ps and r['direction']=='up';st['pooled_down']+=ps and r['direction']=='down'
    if native:
     sig.append(new);unions[g]['native'].add(q);native_genes[g].add(q)
     if c!='H_vs_L':unions[g]['primary_native'].add(q)
    if ps:pool_sig.append(new);unions[g]['pooled'].add(q);pooled_genes[g].add(q)
   assert st['native_up']==summaries[g]['summaries'][c]['up'] and st['native_down']==summaries[g]['summaries'][c]['down']
   fields=list(out[0]);write(OUT/f'tables/{g}.{c}.all_annotated.tsv.gz',out,fields)
   write(OUT/f'tables/{g}.{c}.native_FDR05_annotated.tsv',sig,fields)
   write(OUT/f'tables/{g}.{c}.pooled_FDR05_annotated.tsv',pool_sig,fields)
   sig_data[g,c]=sig
   s=summaries[g]['summaries'][c];counts.append({'RNA_bin':g,'contrast':c,'priority':'secondary' if c=='H_vs_L' else 'primary','candidate_transcripts':len(out),'count_filter_pass':s['prefilter'],'native_P_available':s['p_available'],'native_padj_available':s['q_available'],**st,'native_total':st['native_up']+st['native_down'],'pooled_total':st['pooled_up']+st['pooled_down'],'FDR':.05,'log2FC_cutoff':'none'})
   ranked=sorted(sig,key=lambda r:(float(r['padj']),-abs(float(r['log2FoldChange']))))[:15]
   for r in ranked:toprows.append({k:r[k] for k in ['reference_bin','contrast','comparison_priority','transcript_id','putative_function_label','baseMean','log2FoldChange','pvalue','padj','padj_across_bins_same_contrast','audited_NR_reference_organism','best_NR_subject','best_NR_identity_percent','best_NR_query_coverage','best_NR_aligned_span_aa','best_NR_title','SwissProt_best_title','KEGG_KO','GO_terms','original_audit_flags','additional_source_conflict_flags','integration_review_flags']})
 write(OUT/'tables/DE_count_summary.tsv',counts)
 write(OUT/'tables/top_native_FDR_transcripts_with_annotations.tsv',toprows)
 unionrows=[{'RNA_bin':g,'unique_native_FDR05_primary_HM_or_LM':len(unions[g]['primary_native']),'unique_native_FDR05_any_three_contrasts':len(unions[g]['native']),'unique_pooled_FDR05_any_three_contrasts':len(unions[g]['pooled']),'scope':'Union counts; no additional union-wide FDR claim'} for g in GROUPS]
 write(OUT/'tables/unique_transcript_discoveries.tsv',unionrows)
 # Reference-organism names describe the matched reference, not sampled organisms.
 refcounts=collections.Counter();refgroups=collections.defaultdict(set);refDE=collections.Counter();functions={}
 for q,a in annotations.items():
  g=a['reference_bin'];refname=a['audited_NR_reference_organism'] or '(unparsed reference label)';refcounts[g,refname]+=1;refgroups[g,refname].add(a['native_assembly_group_not_validated_gene']);refDE[g,refname]+=q in native_genes[g]
 refs=[{'RNA_bin':g,'closest_NR_reference_organism':n,'candidate_transcripts':v,'native_assembly_groups_not_validated_genes':len(refgroups[g,n]),'unique_native_FDR05_transcripts_any_contrast':refDE[g,n],'interpretation':'Closest_reference_label_not_confirmed_species_or_epiphytic_association'} for (g,n),v in sorted(refcounts.items(),key=lambda a:(a[0][0],-a[1]))]
 write(OUT/'tables/ranked_closest_NR_reference_matches.tsv',refs)
 qa=json.loads((OUT/'native/diatom/results/model_review_all_three.json').read_text());qa_rows=[]
 for g in GROUPS:
  m=qa['models'][g];assert m['beta_nonconverged']==0 and m['finite_positive_dispersions']==m['fitted_transcripts']
  na=m['fitted_transcripts']-summaries[g]['summaries']['H_vs_M']['p_available'];assert na==m['transcripts_over_native_Cooks_cutoff']
  qa_rows.append({'RNA_bin':g,'candidate_transcripts':len(allsets[g]),'fitted_transcripts':m['fitted_transcripts'],'beta_converged':m['beta_converged'],'beta_nonconverged':m['beta_nonconverged'],'native_Cooks_filtered_transcripts':m['transcripts_over_native_Cooks_cutoff'],'Cooks_filtered_percent_of_fit':100*na/m['fitted_transcripts'],'all12_positive_count_features_used_for_ratio_scaling':summaries[g]['positive_count_features_all12'],'dispersion_fit':m['dispersion_fit'],'all12_samples_retained':True})
 write(OUT/'tables/model_quality_summary.tsv',qa_rows)
 write(OUT/'tables/sample_influence_diagnostics.tsv',[{'RNA_bin':g,'sample_id':s,'transcripts_over_Cooks_cutoff_in_sample':qa['models'][g]['sample_transcripts_over_Cooks_cutoff'][s],'Cooks_cutoff':qa['models'][g]['native_Cooks_cutoff']} for g in GROUPS for s in SAMPLES])
 proof={'status':'passed','annotated_source_transcripts':len(annotations),'original_statistical_rows_preserved':sum(len(r) for r in data.values()),'native_statistics_checks':checks,'pooled_families':family,'native_counts':counts,'unique_transcripts':unionrows,'model_QA':qa_rows,'no_native_P_or_LFC_changed_by_pooling':True,'main_manuscript_opened_or_modified':False,'Rhodophyta_hit_results_changed':False}
 put(OUT/'provenance/local_numeric_verification.json',proof)
 make_figures(counts,refs,summaries)
 write_report(proof,refs,toprows,summaries)
 print(json.dumps({'counts':counts,'unique':unionrows,'QC':qa_rows,'top_reference_matches':[r for g in GROUPS for r in [x for x in refs if x['RNA_bin']==g][:3]]},indent=2))

def make_figures(counts,refs,summaries):
 os.environ['MPLCONFIGDIR']='/private/tmp/gel_lineage_mplcache';sys.path.insert(0,'/private/tmp/gel_lineage_plotdeps')
 import matplotlib
 matplotlib.use('Agg')
 import matplotlib.pyplot as plt
 import numpy as np
 plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'pdf.fonttype':42,'svg.fonttype':'none','axes.spines.top':False,'axes.spines.right':False})
 def save(fig,name):
  for ext in ['png','pdf','svg']:fig.savefig(OUT/'figures'/(name+'.'+ext),bbox_inches='tight',dpi=220)
  plt.close(fig)
 fig,axes=plt.subplots(1,3,figsize=(11,4.5))
 for ax,g in zip(axes,GROUPS):
  rr=[next(r for r in counts if r['RNA_bin']==g and r['contrast']==c) for c in CS];x=np.arange(3);up=[r['native_up'] for r in rr];down=[r['native_down'] for r in rr]
  ax.bar(x,up,color='#aa544d',label='Higher in first condition');ax.bar(x,[-v for v in down],color='#4c7b9b',label='Lower in first condition');ax.axhline(0,color='#555555',lw=.8)
  for i,(u,d) in enumerate(zip(up,down)):
   if u:ax.annotate(str(u),(i,u),xytext=(0,3),textcoords='offset points',ha='center',va='bottom')
   if d:ax.annotate(str(d),(i,-d),xytext=(0,-3),textcoords='offset points',ha='center',va='top')
  ax.set_xticks(x,['High / medium','Low / medium','High / low*'],rotation=24,ha='right');ax.set_title(NAMES[g]);ax.margins(y=.23)
 axes[0].set_ylabel('DE transcripts (higher / lower)');handles,labels=axes[0].get_legend_handles_labels();fig.legend(handles,labels,loc='upper center',ncol=2,bbox_to_anchor=(.5,1.04),frameon=False)
 fig.text(.01,-.045,'Native BH FDR <0.05 within each RNA bin and contrast; no fold-change cutoff. *High / low is secondary.',fontsize=8);fig.tight_layout();save(fig,'DE_transcript_counts_by_RNA_group')
 fig,axes=plt.subplots(1,3,figsize=(12,4.4));colors={'H':'#a24c46','M':'#6e7f37','L':'#41779d'}
 labels_by_axis=[]
 for ax,g in zip(axes,GROUPS):
  r=load(OUT/'native'/g/'results/PCA_scores.tsv');pct=summaries[g]['PCA_variance_percent']
  for a in r:
   x=float(a['PC1']);y=float(a['PC2']);ax.scatter(x,y,color=colors[a['condition']],s=25)
  ax.set_xlabel(f'PC1 ({pct[0]:.1f}%)');ax.set_ylabel(f'PC2 ({pct[1]:.1f}%)');ax.set_title(NAMES[g]);ax.margins(.2)
  labels_by_axis.append((ax,r))
 from matplotlib.lines import Line2D
 from matplotlib.transforms import Bbox
 from matplotlib.font_manager import FontProperties
 handles=[Line2D([],[],marker='o',linestyle='',color=colors[k],label=n) for k,n in [('H','High light'),('M','Medium light'),('L','Low light')]]
 fig.legend(handles=handles,loc='upper center',ncol=3,bbox_to_anchor=(.5,1.03),frameon=False)
 fig.text(.01,-.02,'Within-bin VST; 500 highest-variance fitted transcripts per panel. Original samples and labels retained.',fontsize=8);fig.tight_layout();fig.canvas.draw()
 # Place labels in display space; the native PCA coordinates never change.
 renderer=fig.canvas.get_renderer();scale=fig.dpi/72.;font=FontProperties(size=7)
 for ax,rr in labels_by_axis:
  pts=[ax.transData.transform((float(a['PC1']),float(a['PC2']))) for a in rr];placed=[]
  order=sorted(range(len(rr)),key=lambda i:sum(np.linalg.norm(pts[i]-p)<40 for p in pts),reverse=True)
  point_boxes=[Bbox.from_bounds(p[0]-4,p[1]-4,8,8) for p in pts]
  for i in order:
   width,height,descent=renderer.get_text_width_height_descent(rr[i]['sample_id'],font,False);height+=descent+3;width+=4;options=[]
   for radius in [9,16,25,36,49,64]:
    for angle in [45,0,90,135,180,225,270,315]:
     dx=radius*math.cos(math.radians(angle));dy=radius*math.sin(math.radians(angle));p=pts[i]+np.array([dx,dy])*scale;box=Bbox.from_bounds(p[0]-width/2,p[1]-height/2,width,height)
     overlaps=sum(box.overlaps(b) for b in placed+point_boxes)
     outside=not (ax.bbox.contains(box.x0,box.y0) and ax.bbox.contains(box.x1,box.y1))
     options.append((overlaps*100000+outside*1000000+radius,dx,dy,box))
   _,dx,dy,box=min(options,key=lambda z:z[0]);placed.append(box)
   ax.annotate(rr[i]['sample_id'],(float(rr[i]['PC1']),float(rr[i]['PC2'])),xytext=(dx,dy),textcoords='offset points',fontsize=7,ha='center',va='center',arrowprops={'arrowstyle':'-','color':'#999999','lw':.45,'shrinkA':2,'shrinkB':4})
 save(fig,'RNA_group_PCA_diagnostics')
 fig,axes=plt.subplots(3,1,figsize=(10,9.5))
 for ax,g in zip(axes,GROUPS):
  rr=[a for a in refs if a['RNA_bin']==g][:6][::-1];labs=[]
  for a in rr:
   name=a['closest_NR_reference_organism']
   if ' sp. ' in name:genus,suffix=name.split(' sp. ',1);name='$\\it{'+genus+'}$ sp. '+suffix
   else:
    words=name.split();name='$\\it{'+'\\ '.join(words[:2])+'}$'+(' '+' '.join(words[2:]) if len(words)>2 else '')
   labs.append(name)
  values=[a['candidate_transcripts'] for a in rr];bars=ax.barh(labs,values,color='#5b8178');ax.bar_label(bars,labels=[f'{v:,}' for v in values],padding=4,fontsize=8);ax.set_xlim(0,max(values)*1.17);ax.set_title(NAMES[g],loc='left');ax.tick_params(axis='y',labelsize=9)
 axes[-1].set_xlabel('Transcripts in analyzed cohort')
 fig.text(.01,.006,'Closest eligible NR reference matches; these labels do not confirm sampled species or epiphytic attachment.',fontsize=8);fig.tight_layout(h_pad=2,rect=(0,.025,1,1));save(fig,'Closest_NR_reference_matches_in_analyzed_cohorts')

def write_report(proof,refs,toprows,summaries):
 counts=proof['native_counts'];rows=['| RNA group | High vs medium | Low vs medium | High vs low (secondary) |','|---|---:|---:|---:|']
 for g in GROUPS:rows.append('| '+NAMES[g]+' | '+' | '.join(str(next(r for r in counts if r['RNA_bin']==g and r['contrast']==c)['native_total']) for c in CS)+' |')
 uniq={r['RNA_bin']:r for r in proof['unique_transcripts']}
 text=f'''Takeaway: Separate DESeq2 fits identify condition-associated transcript differences in all three co-extracted RNA groups.

DESeq2 analyses are complete for the prespecified midge-related, bdelloid-rotifer and diatom-related sets, using the existing joint-reference quantifications. All twelve libraries and their original high-, medium- and low-light labels were retained, with normalization estimated separately within each complete RNA bin. At native within-bin BH FDR <0.05, the primary high-versus-medium contrasts identify 0, 84 and 57 DE transcripts in the three groups, respectively, while low versus medium identifies 21, 2 and 11. The secondary high-versus-low contrast identifies 31, 84 and 32. Every fitted model converged, and original count conversion, count filtering, Wald probabilities and BH adjustment passed independent checks. These are exploratory differences in reference-supported co-extracted RNA groups; the manuscript and Rhodophyta-hit analysis remain unchanged.

## Results

{chr(10).join(rows)}

Counts use native per-bin, per-contrast adjusted P <0.05 without a fold-change cutoff. They count transcripts rather than independent genes. The three contrasts overlap: midge-related, bdelloid and diatom sets have {uniq['midge']['unique_native_FDR05_any_three_contrasts']}, {uniq['bdelloid']['unique_native_FDR05_any_three_contrasts']} and {uniq['diatom']['unique_native_FDR05_any_three_contrasts']} unique significant transcripts across all three comparisons. These union counts are descriptive and do not define a separate union-wide FDR family.

The full count summary includes up/down directions and the prespecified pooled correction across all three bins within each contrast. The pooled calculation uses all finite fitted raw P values before native independent filtering; it changes neither fitted effects nor raw P values. Its testing family differs from the native per-bin families and can change calls in either direction. Native and pooled results remain separately labelled rather than selecting the analysis with more discoveries.

## What can be reported biologically

The data support a secondary description of co-extracted RNA related to Chironomidae, bdelloid rotifers and diatoms, followed by exploratory transcript differences among the original light-condition groups. Report the highest-support database organisms as closest reference matches. Their names do not demonstrate that the named species were sampled. Midge- and rotifer-related RNA may derive from associated fauna, but physical association, grazing and attachment are not established by these matches. Diatom-related RNA is compatible with potential epiphytes or other co-collected diatoms; epiphytic growth is not demonstrated here. “Co-extracted other-lineage RNA” is the defensible common description.

The organism-reference tables count transcripts in the three analyzed sequence-evidence cohorts. They are not a complete environmental-community inventory, organism abundance estimates or estimates of the proportion of the whole assembly belonging to each species. The original all-transcript classification and Rhodophyta-hit resource are retained. The new analyses do not replace the Rhodophyta-focused results.

Within-bin normalization targets relative transcript changes in a selected RNA population. Changes in the mixture of organisms within a bin can also contribute, so the results should not be described as proven within-species light regulation. These distinctions follow the metatranscriptomic normalization problem discussed by [Klingenberg and Meinicke](https://doi.org/10.7717/peerj.3859). A coherent paper can present the reference-supported co-extracted groups descriptively and keep their DE analyses secondary to the Rhodophyta-hit analysis.

## Statistical method and quality checks

Three separate DESeq2 1.50.2 fits used the original common-reference Salmon NumReads and effective lengths, with the native tximport-style integer adapter, effective-length normalization and ratio scaling within each complete bin before count filtering. The design was ~condition with medium as reference, four user-confirmed independent cultures per condition and all twelve original sample labels. Rounded counts ≥10 in at least four libraries retained 8,897 midge-related, 8,988 bdelloid and 1,323 diatom-related transcripts for fitting. Earlier readiness diagnostics used unrounded estimates; this explains their slightly smaller expression-support counts without any change to the original quantifications or threshold.

Wald tests used BH adjustment at alpha 0.05, native independent filtering and Cook's-distance filtering; automatic count replacement was disabled. No fold-change threshold, gene aggregation, sample exclusion or re-labelling was applied. Each bin/contrast is a prespecified native FDR family. H versus M and L versus M are primary, with H versus L secondary. The additional pooled BH check combines the three bins within each contrast, without including Rhodophyta tests. PCA and VST outputs are diagnostics and were not used as the DE response. The [DESeq2 documentation](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html) describes these model and filtering operations; the recorded analysis used version 1.50.2, not a subsequently updated release.

All fitted coefficients converged and all fitted dispersions were finite and positive. Native Cook's filtering withheld P values for 2,066/8,897 midge transcripts (23.2%), 209/8,988 bdelloid transcripts (2.3%) and 81/1,323 diatom transcripts (6.1%). The midge resource therefore has substantial sample influence. L7 has the largest number of midge transcripts individually above the Cook's cutoff, which does not by itself establish a technical sample defect. The filtering was retained; no samples were removed and missing P values were not converted to zero or treated as no change. Full tables retain low-count, independently filtered and outlier-filtered records with status fields. The library and PCA diagnostics should accompany any detailed biological interpretation.

The original array ran all three tasks in parallel. Midge and bdelloid fits completed and passed verification. The initial diatom task stopped while loading MatrixGenerics metadata, before the synthetic controls or any data fitting. The package file existed and loaded elsewhere; its underlying visibility failure was not established. A separate guarded diatom allocation used the identical numerical R script, data, cohort and statistical policy on an already validated node, after an explicit runtime check. Only that pre-fit failure was recovered. The failed evidence is preserved, no packages were installed or modified, and the completed sibling fits were reused unchanged.

## Files

START_HERE.html links the figures, native diagnostics and tables. DE_count_summary.tsv gives all nine comparisons with directions and both FDR scopes. Each bin/contrast has a complete annotated table and separately labelled native-FDR and pooled-FDR significant tables. Ranked closest-reference tables preserve the audited NR subject and source taxonomy labels. Top-significant tables preserve transferred functions, original origin-conflict flags, GO/KO evidence and statistical missingness. Native fitted R objects remain on SOL, with their original output checksums; compact result tables, count adapters, offsets, PCA and dispersion diagnostics are available locally. No new homology search or quantification was run. No GO/KEGG enrichment, per-species DE or attachment analysis is claimed by this package.
'''
 (OUT/'analysis_summary.md').write_text(text)
 body='<h1>DESeq2 results for co-extracted RNA groups</h1><p>All twelve original libraries · FDR &lt;0.05 · No fold-change cutoff · Main manuscript unchanged</p><table><tr><th>RNA group</th><th>High / medium</th><th>Low / medium</th><th>High / low*</th></tr>'
 for g in GROUPS:body+='<tr><td>'+NAMES[g]+'</td>'+''.join('<td>'+str(next(r for r in counts if r['RNA_bin']==g and r['contrast']==c)['native_total'])+'</td>' for c in CS)+'</tr>'
 body+='</table><p class="note">Native within-bin BH-adjusted P &lt;0.05. *Secondary contrast. Counts are transcripts, not independent genes.</p>'
 for stem,title in [('DE_transcript_counts_by_RNA_group','Differentially expressed transcripts'),('Closest_NR_reference_matches_in_analyzed_cohorts','Closest database reference matches'),('RNA_group_PCA_diagnostics','Sample diagnostics')]:body+=f'<h2>{title}</h2><img src="figures/{stem}.png" alt="{title}"><p><a href="figures/{stem}.pdf">PDF</a> · <a href="figures/{stem}.svg">SVG</a></p>'
 body+='<p>Reference names identify the best sequence matches. The data support co-extracted RNA groups; they do not confirm the named organisms, epiphytic attachment or within-species regulation.</p><p><a href="analysis_summary.md">Full interpretation, methods, model quality and recovery record</a></p><h2>Key tables</h2><ul>'
 for name in ['DE_count_summary.tsv','unique_transcript_discoveries.tsv','ranked_closest_NR_reference_matches.tsv','top_native_FDR_transcripts_with_annotations.tsv','model_quality_summary.tsv','sample_influence_diagnostics.tsv','pooled_testing_families.tsv']:body+=f'<li><a href="tables/{name}">{name}</a></li>'
 body+='</ul><h2>Annotated significant tables</h2><ul>'
 for p in sorted((OUT/'tables').glob('*.native_FDR05_annotated.tsv')):body+=f'<li><a href="tables/{p.name}">{p.name}</a></li>'
 body+='</ul><h2>Native diagnostics</h2><ul>'
 for g in GROUPS:
  for n in ['PCA_diagnostic.pdf','dispersion_diagnostic.pdf','library_diagnostics.tsv']:body+=f'<li><a href="native/{g}/results/{n}">{g}: {n}</a></li>'
 body+='</ul><p>Complete annotated tables and additional pooled-FDR tables are in tables/. All source evidence and primary Rhodophyta results remain preserved.</p>'
 page='<!doctype html><html lang="en"><meta charset="utf-8"><title>Co-extracted RNA DESeq2</title><style>body{font:17px/1.55 system-ui,sans-serif;max-width:1150px;margin:40px auto;padding:0 24px;color:#24343b}h1{font-size:30px}h2{font-size:23px;margin-top:36px}table{border-collapse:collapse;width:100%}td,th{padding:12px;border-bottom:1px solid #ccd3d8;text-align:left}img{width:100%;display:block;margin:20px 0}.note{font-size:14px;color:#52616c}a{color:#14617b}</style>'+body+'</html>'
 (OUT/'START_HERE.html').write_text(page)
 for p in HERE.glob('*.py'):shutil.copy2(p,OUT/'scripts'/p.name)
 shutil.copy2(HERE/'run_group.R',OUT/'scripts/run_group.R');shutil.copy2(HERE/'inputs/plan.json',OUT/'provenance/original_plan.json')
 rdir=BASE/'gelatinosum_automation/other_lineage_deseq2_diatom_recovery_v2_20261127'
 shutil.copy2(rdir/'inputs/plan.json',OUT/'provenance/diatom_recovery_plan.json');shutil.copy2(rdir/'provenance/correction_review.json',OUT/'provenance/diatom_recovery_review.json')
 now=datetime.datetime.now(ZoneInfo('America/Phoenix')).isoformat();sources={g:json.loads((OUT/'native'/g/'completion.json').read_text()) for g in GROUPS}
 result={'schema':'other_lineage_DESeq2_results_v1','status':'completed_and_verified','completed_Phoenix':now,'successful_sources':{g:{'array_job_id':sources[g]['array_job_id'],'task':sources[g]['array_task'],'job_id_raw':sources[g]['job_id_raw'],'plan':sources[g]['plan']} for g in GROUPS},'native_DE_counts':{g:{c:next(r for r in counts if r['RNA_bin']==g and r['contrast']==c)['native_total'] for c in CS} for g in GROUPS},'fitted_models':3,'comparisons':9,'main_manuscript_opened_or_modified':False,'Rhodophyta_hit_results_changed':False,'output_directory':str(OUT),'new_searches':0,'new_quantifications':0,'runtime_startup_failure_preserved':'2515491_2 FAILED before fitting; successful diatom recovery 2516637_2'}
 result['cohort_sizes']={'midge':44499,'bdelloid':25477,'diatom':10293}
 put(OUT/'completion.json',result);put(BASE/'gelatinosum_automation/monitoring/other_lineage_DESeq2_current.json',result)
 files=[{'path':str(p.relative_to(OUT)),'bytes':p.stat().st_size,'sha256':sha(p)} for p in sorted(OUT.rglob('*')) if p.is_file() and p.name not in ['manifest.json','completed_siblings.tar','final_diatom_and_provenance.tar']]
 put(OUT/'manifest.json',{'files':files,'excluded':['manifest.json self','transport tar archives']})

if __name__=='__main__':main()
