"""Review all actual inclusive/strict FDR discoveries using existing per-protein evidence."""
import collections,csv,gzip,hashlib,importlib.util,io,re,tarfile
import numpy as np
import pandas as pd
from common import *

def peptide_subset(path,keys):
 out={};key=None;header='';seq=[]
 def emit():
  if key in keys:
   assert key not in out;value=''.join(seq);assert value and '*' not in value and value==value.upper();out[key]=(header,value)
 for line in Path(path).open():
  if line.startswith('>'):emit();header=line[1:].strip();key=header.split()[0];seq=[]
  elif key in keys:seq.append(line.strip())
 emit();assert set(out)==keys;return out

def main():
 setup();assert not (O/'transcript_review/completion.json').exists()
 full={g:{c:frame(g,c) for c in CS} for g in RES};base=full['inclusive']['H_vs_M'];sig=set().union(*(set(a.index[a.FDR05]) for d in full.values() for a in d.values()));assert sig<=set(base.index)
 for g in RES:
  for c in CS:
   z=full[g][c];assert set(z.index[z.FDR05])==set(z.index[z.padj.lt(.05)])
 oldsource=B/'gelatinosum_automation/stable_candidate_functional_review_v1_20261123/review_stable_candidates.py';spec=importlib.util.spec_from_file_location('old_review',oldsource);old=importlib.util.module_from_spec(spec);spec.loader.exec_module(old)
 mpfile=C/'protein_transcript_map.tsv';assert sha(mpfile)=='23a232ae79d0d8424fccd3fe0c505a18fb185e888afa7a0400f640e44b90e2b7';mp={};byq=collections.defaultdict(list)
 for x in csv.DictReader(mpfile.open(),delimiter='\t'):
  assert x['protein_id'] not in mp;mp[x['protein_id']]=x
  if x['transcript_id'] in sig:byq[x['transcript_id']].append(x)
 assert len(mp)==188508
 inventory=(C/'remote_inventory.txt').read_text().splitlines();integ=json.loads(next(l[11:] for l in inventory if l.startswith('completion ')));bindings={a['path']:a['sha256'] for a in integ['inputs']};protein_records=[];rawko=collections.defaultdict(set);sources=[];allprot=set()
 with tarfile.open(C/'eggnog_original_outputs.tar') as t:
  for task in range(32):
   prefix=f'stages/eggnog/task_{task:02d}/';rb=t.extractfile(prefix+'completion.json').read();rc=json.loads(rb);remote='/scratch/stiwar30/Gelatinosum_RNASeq_fresh_20261028/runs/functional_annotation_fr_native_02_recovery_20261109/'+prefix+'completion.json';assert hashlib.sha256(rb).hexdigest()==bindings[remote] and rc['status']=='passed'
   b=t.extractfile(prefix+'eggnog.emapper.annotations').read();assert hashlib.sha256(b).hexdigest()==rc['outputs']['result']['sha256'];sources.append(rc['outputs']['result']);header=None
   for line in io.StringIO(b.decode()):
    if line.startswith('#query\t'):header=line.lstrip('#').rstrip('\n').split('\t')
    if not line or line.startswith('#'):continue
    vals=line.rstrip('\n').split('\t');assert len(vals)==len(header);x=dict(zip(header,vals));pid=x['query'];assert pid not in allprot and pid in mp;allprot.add(pid);q=mp[pid]['transcript_id']
    if q not in sig:continue
    rawko[q].update(re.findall(r'K\d{5}',x['KEGG_ko']));protein_records.append({'transcript_id':q,**mp[pid],**{k:x[k] for k in ['seed_ortholog','evalue','score','Description','Preferred_name','GOs','KEGG_ko','KEGG_Pathway','KEGG_Module','EC']},'original_task':task})
 assert len(allprot)==117204
 pd.DataFrame(protein_records).to_csv(O/'transcript_review/original_eggNOG_protein_evidence.tsv.gz',sep='\t',index=False)
 protann=collections.defaultdict(list)
 for x in protein_records:protann[x['transcript_id']].append(x)
 wanted={x['protein_id'] for q in sig for x in byq[q]};queries=S/'references/candidate_proteins.faa';final=S/'references/final_proteins.faa'
 assert sha(queries)=='bd45dea0c80e9ebde7a335edaaa370c07a5f08f4ced48eb10963ced981a0d797' and sha(final)=='f5ec3b98d8d8ee4818d1b1dccb71b57ce4b1c08f269cb31eaab0f8816be35dfc'
 qseq=peptide_subset(queries,wanted);fseq=peptide_subset(final,wanted);versions=[]
 for pid in sorted(wanted):
  assert len(fseq[pid][1])==int(mp[pid]['length_aa']) and pid.rsplit('.p',1)[0]==mp[pid]['transcript_id']
  versions.append({'protein_id':pid,'transcript_id':mp[pid]['transcript_id'],'pre_Predict_query_aa':len(qseq[pid][1]),'final_predicted_aa':len(fseq[pid][1]),'query_SHA256':hashlib.sha256(qseq[pid][1].encode()).hexdigest(),'final_SHA256':hashlib.sha256(fseq[pid][1].encode()).hexdigest(),'identical_sequence':qseq[pid][1]==fseq[pid][1],'final_is_exact_suffix_of_original_query':qseq[pid][1].endswith(fseq[pid][1]),'query_header':qseq[pid][0],'final_header':fseq[pid][0]})
 pd.DataFrame(versions).to_csv(O/'transcript_review/ORF_query_version_audit.csv',index=False)
 for label,seqs in [('original_Swiss_support_queries',qseq),('final_annotated_proteins',fseq)]:
  with (O/'transcript_review'/(label+'.fasta')).open('w') as f:
   for pid,(h,s) in sorted(seqs.items()):f.write('>'+h+'\n'+'\n'.join(s[i:i+80] for i in range(0,len(s),80))+'\n')
 swiss=[]
 for line in (C/'swissprot.blastp.tsv').open():
  if not line.strip():continue
  v=line.rstrip('\n').split('\t');assert len(v)==12 and v[0] in mp;q=mp[v[0]]['transcript_id']
  if q not in sig:continue
  pid=v[0];qlen=len(qseq[pid][1]);flen=len(fseq[pid][1]);qstart,qend=int(v[6]),int(v[7]);assert 1<=qstart<=qend<=qlen
  suffix=qseq[pid][1].endswith(fseq[pid][1]);offset=qlen-flen if suffix else None;overlap=max(0,min(flen,qend-offset)-max(1,qstart-offset)+1) if suffix else None
  swiss.append({'transcript_id':q,'protein_id':pid,'subject_accession_sequence_version':v[1],'identity_percent':float(v[2]),'aligned_aa':int(v[3]),'query_start_aa':qstart,'query_end_aa':qend,'query_length_aa':qlen,'query_HSP_coverage':(qend-qstart+1)/qlen,'final_predicted_length_aa':flen,'source_query_equals_final_protein':qseq[pid][1]==fseq[pid][1],'exact_suffix_projection_to_final':suffix,'HSP_overlapping_final_aa':overlap,'HSP_final_protein_coverage':overlap/flen if suffix else None,'evalue':float(v[10]),'bitscore':float(v[11]),'scope':'Existing top-target pre-Predict ORF support query; final sequence/coordinates separately verified. Not exhaustive competition or origin confirmation'})
 pd.DataFrame(swiss).to_csv(O/'transcript_review/original_SwissProt_ORF_HSP_evidence.tsv.gz',sep='\t',index=False)
 swissq=collections.defaultdict(list)
 for x in swiss:swissq[x['transcript_id']].append(x)
 ce=P/'source_data/red_algal_candidate_union_v2_20261123/candidate_evidence.tsv';candidates=pd.read_csv(ce,sep='\t',keep_default_na=False).set_index('transcript_id',verify_integrity=True);assert set(base.index)==set(candidates.index)
 annotation=[]
 for q in sorted(sig):
  a=base.loc[q];orig=old.flags(a.original_reason_codes);add=old.flags(a.additional_source_conflict_flags);rows=byq[q];label,labelsource=old.display(a);kos=set(re.findall(r'K\d{5}',a.KEGG_KO));assert kos==rawko[q],q
  text=' | '.join(str(a[k]) for k in ['NR_best_title','SwissProt_best_title','orthology_preferred_names','orthology_descriptions']);themes=[t for t,rx in old.RX.items() if rx.search(text)];types=collections.Counter(x['CDS_type'] for x in rows);maxaa=max((int(x['length_aa']) for x in rows),default=0);cov=max((int(x['CDS_length_nt'])/int(a.length_nt) for x in rows),default=0)
  records=protann[q];single_seeds={x['seed_ortholog'] for x in records};sx=swissq[q];best=max(sx,key=lambda z:z['bitscore']) if sx else {};flags=[]
  if len(kos)>1:flags.append('multiple_KOs_specific_function_requires_review')
  if len(rows)>1:flags.append('multiple_predicted_ORFs_review_intervals_and_functions')
  if not rows:flags.append('no_predicted_ORF_in_current_map')
  elif not any('complete'==x['CDS_type'].lower() for x in rows):flags.append('no_complete_CDS_predicted')
  if maxaa and maxaa<150:flags.append('short_predicted_protein_under150aa')
  if not old.informative(a.NR_best_title) and not old.informative(a.SwissProt_best_title):flags.append('no_specific_NR_or_Swiss_function_label')
  themes=';'.join(themes);r={'transcript_id':q,'display_function_homologue':label,'display_function_source':labelsource,'interpretation':'Putative functional homologue; labels do not establish exact enzyme substrate or species/nuclear origin','predicted_ORF_count':len(rows),'complete_predicted_CDS_count':sum(x['CDS_type'].lower()=='complete' for x in rows),'CDS_types':json.dumps(dict(types)),'longest_ORF_aa':maxaa,'max_CDS_fraction_of_transcript':cov,'eggNOG_annotated_proteins':len(records),'distinct_eggNOG_seed_orthologs':len(single_seeds),'KO_count':len(kos),'Swiss_ORF_HSPs_in_saved_top_target_search':len(sx),'best_Swiss_ORF_subject':best.get('subject_accession_sequence_version',''),'best_Swiss_ORF_identity_percent':best.get('identity_percent',''),'best_Swiss_ORF_HSP_coverage':best.get('query_HSP_coverage',''),'best_Swiss_ORF_evalue':best.get('evalue',''),'best_Swiss_ORF_bitscore':best.get('bitscore',''),'functional_themes_keyword_supported':themes,'new_function_specificity_flags':';'.join(flags),'NR_candidate_lineage':candidates.loc[q,'NR_candidate'],'Swiss_candidate_lineage':candidates.loc[q,'SwissProt_candidate'],'candidate_sources':candidates.loc[q,'candidate_sources'],'NR_Swiss_lineage_conflict_flag':'NR_Swiss_lineage_conflict' in orig,'non_red_eggNOG_seed_flag':'non_Rhodophyta_eggNOG_seed_also_present' in add,'organelle_or_shared_risk_flag':'organellar_or_shared_plastid_risk' in orig,'ORF_orientation_interval_conflict_flag':'homology_ORF_orientation_or_interval_conflict' in orig}
  for k in ['length_nt','origin_class','compartment_evidence','NR_best_title','SwissProt_best_title','orthology_preferred_names','orthology_descriptions','GO_terms','KEGG_KO','InterPro_accessions','Pfam_signatures','original_reason_codes','additional_source_conflict_flags','integration_review_flags','original_audit_flags',GROUP]:r[k]=a[k]
  for c in CS:
   b=full['inclusive'][c].loc[q]
   for k in ['log2FoldChange','lfcSE','Wald95_log2FC_low','Wald95_log2FC_high','pvalue','padj','FDR05','FDR05_no_independent_filtering']:r[c+'__'+k]=b[k]
  annotation.append(r)
 ann=pd.DataFrame(annotation).set_index('transcript_id');ann.to_csv(O/'transcript_review/All_FDR_transcript_function_origin_review.tsv.gz',sep='\t',index=True);summ=[];themes=[];focus=[]
 for g in RES:
  for c in CS:
   a=full[g][c];z=a[a.FDR05].join(ann[['display_function_homologue','new_function_specificity_flags','predicted_ORF_count','complete_predicted_CDS_count','KO_count','functional_themes_keyword_supported','NR_Swiss_lineage_conflict_flag','non_red_eggNOG_seed_flag','organelle_or_shared_risk_flag','ORF_orientation_interval_conflict_flag']],validate='one_to_one');z.to_csv(O/'transcript_review'/(g+'_'+c+'.reviewed_FDR.tsv.gz'),sep='\t',index=True)
   for dr in ['all','up','down']:
    zz=z if dr=='all' else z[z.direction==dr];summ.append({'resource':g,'contrast':c,'direction':dr,'FDR_transcripts':len(zz),'native_groups_not_validated_genes':zz[GROUP].nunique(),'with_predicted_ORF':int(zz.predicted_ORF_count.gt(0).sum()),'with_complete_predicted_CDS':int(zz.complete_predicted_CDS_count.gt(0).sum()),'multiple_KO_transcripts':int(zz.KO_count.gt(1).sum()),'NR_Swiss_lineage_conflict':int(zz.NR_Swiss_lineage_conflict_flag.sum()),'non_red_seed_flag':int(zz.non_red_eggNOG_seed_flag.sum()),'organelle_or_shared_risk':int(zz.organelle_or_shared_risk_flag.sum()),'ORF_orientation_interval_conflict':int(zz.ORF_orientation_interval_conflict_flag.sum()),'survives_no_independent_filtering':int(zz.FDR05_no_independent_filtering.sum())})
    for t in old.THEMES:themes.append({'resource':g,'contrast':c,'direction':dr,'functional_keyword_theme':t,'transcripts':int(zz.functional_themes_keyword_supported.str.split(';').map(lambda x:t in x).sum()),'interpretation':'Overlapping label memberships, not enrichment'})
   if g=='inclusive':
    rank=z.assign(robust=z.FDR05_no_independent_filtering,informative=~z.display_function_homologue.str.startswith('Uncharacterized')).sort_values(['robust','informative','padj'],ascending=[False,False,True],kind='stable')
    selected=rank.drop_duplicates(GROUP).head(16).copy();selected.insert(0,'transcript_id',selected.index);focus.append(selected)
 pd.DataFrame(summ).to_csv(O/'transcript_review/functional_origin_review_summary.csv',index=False);pd.DataFrame(themes).to_csv(O/'transcript_review/functional_keyword_theme_membership_counts.csv',index=False);pd.concat(focus).to_csv(O/'transcript_review/Focused_FDR_homologues_for_interpretation.csv',index=False)
 put(O/'transcript_review/source_receipts.json',{'protein_map_sha256':sha(mpfile),'candidate_evidence_sha256':sha(ce),'original_eggNOG_members':sources,'original_Swiss_ORF_alignment_sha256':sha(C/'swissprot.blastp.tsv'),'prior_review_helpers_sha256':sha(oldsource),'original_Swiss_query_fasta_sha256':sha(queries),'final_annotated_protein_fasta_sha256':sha(final),'ORF_version_handling':'Retained Swiss HSPs were originally searched against LongOrfs candidates. Final Predict can refine starts. HSP geometry is checked against its actual source query; projection to final protein only on an exact suffix identity. No coordinates or annotation inputs are changed.'})
 put(O/'transcript_review/completion.json',{'status':'existing_annotation_evidence_review_complete_pending_interpretation','unique_significant_transcripts_across_both_resources':len(sig),'inclusive_union':len(set().union(*(set(x.index[x.FDR05]) for x in full['inclusive'].values()))),'original_eggNOG_rows_verified':len(allprot),'original_eggNOG_tasks_verified':32,'protein_map_rows_verified':len(mp),'KO_unions_match_original_protein_records':True,'existing_Swiss_ORF_HSP_geometry_checked':len(swiss),'all_original_flags_preserved':True,'no_new_annotation_search_or_reclassification':True,'scope_limit':'Source/geometry/function-specificity audit of existing results; not biochemical validation, sequence reconstruction or a new taxonomic assignment.'});print(json.dumps({'reviewed':len(sig),'ORF_evidence_rows':len(protein_records),'Swiss_HSPs':len(swiss)}))
if __name__=='__main__':main()
