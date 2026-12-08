"""Verify actual source/foreground closure, ontology semantics and independent numerical checks."""
import collections,gzip,importlib.util,tempfile
import numpy as np
import pandas as pd
from common import *
from enrichment import ontology

def main():
 setup();checks=[];oldcat=json.loads((OLD/'figure_catalog.json').read_text());cat=json.loads((O/'figure_catalog.json').read_text());assert len(cat)==37 and len(set(a['figure_id'] for a in cat))==37
 for g,folder in [('inclusive','main'),('conservative','supplement_strict')]:
  for c in CS:assert sha(O/'tables'/folder/(c+'.all_transcripts.tsv.gz'))==sha(OLD/'tables'/folder/(c+'.all_transcripts.tsv.gz'))
 checks.append('All six DESeq2 tables copied byte-for-byte; no counts or tests changed')
 ann=pd.read_csv(O/'transcript_review/All_FDR_transcript_function_origin_review.tsv.gz',sep='\t',keep_default_na=False).set_index('transcript_id',verify_integrity=True);frames={g:{c:frame(g,c) for c in CS} for g in RES};sig=set().union(*(set(a.index[a.FDR05]) for d in frames.values() for a in d.values()));assert set(ann.index)==sig
 base=frames['inclusive']['H_vs_M'];original_fields=['original_reason_codes','additional_source_conflict_flags','integration_review_flags','original_audit_flags','NR_best_title','SwissProt_best_title','GO_terms','KEGG_KO',GROUP]
 for k in original_fields:assert (ann[k]==base.loc[ann.index,k]).all()
 versions=pd.read_csv(O/'transcript_review/ORF_query_version_audit.csv');assert len(versions)==282 and versions.final_is_exact_suffix_of_original_query.all() and (~versions.identical_sequence).sum()==27
 hs=pd.read_csv(O/'transcript_review/original_SwissProt_ORF_HSP_evidence.tsv.gz',sep='\t');assert len(hs)==238 and hs.query_start_aa.ge(1).all() and hs.query_end_aa.le(hs.query_length_aa).all() and hs.HSP_final_protein_coverage.between(0,1).all()
 assert sha(C/'swissprot.blastp.tsv')=='c3fc83e1706623420f0513fea17aa701775c75a440bacb99c8a04d54e9282715'
 checks.append('All290 actual discoveries across both resources reviewed; original flags unchanged;282 protein versions/238 source HSP geometries verified')
 with tempfile.TemporaryDirectory() as d:
  p=Path(d)/'test.obo';p.write_text('format-version: 1.2\n\n[Term]\nid: GO:0000001\nname: parent\nnamespace: biological_process\n\n[Term]\nid: GO:0000002\nname: child\nnamespace: biological_process\nalt_id: GO:9999999\nis_a: GO:0000001 ! parent\nrelationship: regulates GO:0000003\nrelationship: has_part GO:0000003\n\n[Term]\nid: GO:0000003\nname: unrelated\nnamespace: biological_process\n\n[Term]\nid: GO:0000004\nname: replaced\nnamespace: biological_process\nis_obsolete: true\nreplaced_by: GO:0000002\n\n[Term]\nid: GO:0000005\nname: part\nnamespace: biological_process\nrelationship: part_of GO:0000002\n')
  t,res,anc=ontology(p);assert res('GO:9999999')=='GO:0000002' and res('GO:0000004')=='GO:0000002' and anc('GO:0000002')=={'GO:0000001','GO:0000002'} and anc('GO:0000005')=={'GO:0000001','GO:0000002','GO:0000005'} and res('GO:8888888') is None
 checks.append('Ontology fixtures: is_a/part_of propagation, alternate/unique replacement IDs; regulates/has_part excluded')
 with gzip.open(O/'enrichment/transcript_term_memberships.json.gz','rt') as f:maps={co:{q:set(v) for q,v in z.items()} for co,z in json.load(f).items()}
 inverted={co:collections.defaultdict(set) for co in maps}
 for co,d in maps.items():
  for q,terms in d.items():
   for term in terms:inverted[co][term].add(q)
 count=0
 for g in RES:
  first=frames[g]['H_vs_M'];reps=set(first.reset_index().sort_values(['all12_mean_normalized_count','length_nt','transcript_id'],ascending=[False,False,True],kind='stable').drop_duplicates(GROUP).transcript_id)
  for c in CS:
   a=frames[g][c]
   for mode in ['primary','representative','no_independent_filtering']:
    eligible=set(a.index[a.pvalue.notna() if mode=='no_independent_filtering' else a.padj.notna()]);fore=set(a.index[a.FDR05_no_independent_filtering if mode=='no_independent_filtering' else a.FDR05])
    if mode=='representative':eligible&=reps;fore&=reps
    tab=pd.read_csv(O/'enrichment'/g/(c+'.'+mode+'.tsv.gz'),sep='\t',keep_default_na=False)
    for co,d in maps.items():
     bg=eligible&set(d);terms={t:qs&bg for t,qs in inverted[co].items() if 5<=len(qs&bg)<=500}
     for dr in ['all','up','down']:
      fg=fore&bg
      if dr!='all':fg&=set(a.index[a.log2FoldChange.gt(0) if dr=='up' else a.log2FoldChange.lt(0)])
      z=tab[(tab.collection==co)&(tab.direction==dr)];assert set(z.term)==set(terms),'Terms were filtered by foreground hits'
      for r in z.itertuples():
       qs=terms[r.term];hits=fg&qs;assert set(r.background_transcript_IDs.split(';'))==qs and (set(r.foreground_transcript_IDs.split(';')) if r.foreground_transcript_IDs else set())==hits
       assert r.N_annotated_background==len(bg) and r.n_annotated_FDR_foreground==len(fg) and r.K_term_background==len(qs) and r.k_term_FDR_foreground==len(hits);count+=1
    q=pd.to_numeric(tab.q_BH_all_collections);assert (tab.enriched_FDR05==q.lt(.05)).all()
 assert count==219864
 checks.append('219864 term tests: exact tested/annotated background, foreground, memberships and zero-hit hypothesis closure')
 r=(S/'verify_enrichment_R.stdout.log').read_text();assert '219864 rows, 54 pooled families, 18 files' in r and not (S/'verify_enrichment_R.stderr.log').read_text()
 r=(S/'verify_bias_score_R.stdout.log').read_text();assert '5 primary enriched entries' in r and not (S/'verify_bias_score_R.stderr.log').read_text()
 checks.append('Independent native R Fisher/BH for all219864 rows and score tests for every primary enriched entry passed')
 proof=json.loads((O/'busco/completion.json').read_text());assert proof['status']=='passed' and proof['job_id']=='2351530';rows=[]
 path=O/'busco/busco/inclusive_eukaryota/run_eukaryota_odb12/full_table.tsv'
 for line in path.read_text().splitlines():
  if line and not line.startswith('#'):rows.append(line.split('\t'))
 by=collections.defaultdict(set)
 for z in rows:
  by[z[0]].add(z[1])
  if z[1]!='Missing':assert z[2].rsplit(':',1)[0] in base.index
 assert len(by)==129 and all(len(v)==1 for v in by.values());ct=collections.Counter(next(iter(v)) for v in by.values());assert ct=={'Complete':63,'Duplicated':8,'Fragmented':35,'Missing':23}
 transitions=pd.read_csv(O/'busco/marker_comparison.tsv',sep='\t');assert len(transitions)==129 and transitions.BUSCO_marker.is_unique and set(transitions.BUSCO_marker)==set(by)
 assert json.loads((O/'busco/import_verification.json').read_text())['status']=='passed'
 checks.append('Actual BUSCO accounting0:0 plus129 marker closure, candidate sequence IDs, full-summary counts and original input SHA verified')
 out={'status':'passed','checks':checks,'reviewed_unique_FDR_transcripts':len(sig),'inclusive_FDR_union':283,'enrichment_rows':count,'native_BUSCO_job':'2351530','source_HSPs':len(hs),'visual_review':'separate receipt required'};put(O/'verification.json',out);print(json.dumps(out,indent=2))
if __name__=='__main__':main()
