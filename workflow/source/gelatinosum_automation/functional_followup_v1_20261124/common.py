from pathlib import Path
import hashlib,json
import pandas as pd
B=Path(__file__).resolve().parents[2];S=Path(__file__).resolve().parent;P=B/'data_for_gelatinosum_paper';D=P/'deseq2_FDR_results_20261123';OLD=P/'manuscript_results_inclusive_v1_20261123';O=P/'functional_followup_v1_20261124';C=B/'gelatinosum_automation/monitoring/additional_red_candidates_20261123'
CS=['H_vs_M','L_vs_M','H_vs_L'];RES=['inclusive','conservative'];GROUP='native_Trinity_assembly_group_not_validated_gene'
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(2**20),b''):h.update(b)
 return h.hexdigest()
def put(p,a):Path(p).write_text(json.dumps(a,indent=2)+'\n')
def setup():
 assert not (O/'completion.json').exists()
 for d in ['enrichment','transcript_review','figures/main','figures/supplement','provenance','busco','review','references']:(O/d).mkdir(parents=True,exist_ok=True)
def frame(g,c):
 p=D/f'tables/full_results/{g}/{c}.tsv.gz';m={x['path']:x['sha256'] for x in json.loads((D/'paper_manifest.json').read_text())['files']};assert sha(p)==m[str(p.relative_to(D))]
 a=pd.read_csv(p,sep='\t',keep_default_na=False).set_index('transcript_id',verify_integrity=True)
 for k in ['baseMean','log2FoldChange','lfcSE','padj','pvalue','padj_BH_no_independent_filtering','all12_mean_normalized_count']:a[k]=pd.to_numeric(a[k],errors='coerce')
 return a
