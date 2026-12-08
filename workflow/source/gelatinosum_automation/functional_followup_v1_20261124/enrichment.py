"""Source-bound transcript over-representation with independent-group and bias sensitivities."""
import collections,functools,gzip,math,re,shutil,warnings
import numpy as np
import pandas as pd
from scipy import stats,sparse
import statsmodels.api as sm
from common import *

def ontology(path):
 terms={};cur=None
 for line in Path(path).read_text().splitlines():
  if line.startswith('['):
   if cur and 'id' in cur:terms[cur['id']]=cur
   cur={'parents':[],'alt':[],'replaced':[]} if line=='[Term]' else None
  elif cur is not None and ': ' in line:
   k,v=line.split(': ',1)
   if k in ['id','name','namespace','is_obsolete']:cur[k]=v
   elif k=='is_a':cur['parents'].append(v.split()[0])
   elif k=='relationship' and v.startswith('part_of '):cur['parents'].append(v.split()[1])
   elif k=='alt_id':cur['alt'].append(v)
   elif k=='replaced_by':cur['replaced'].append(v)
 if cur and 'id' in cur:terms[cur['id']]=cur
 aliases={a:k for k,v in terms.items() for a in v['alt']};assert len(aliases)==sum(len(v['alt']) for v in terms.values())
 def resolve(x,seen=None):
  seen=set() if seen is None else seen;assert x not in seen,'Replacement cycle';seen.add(x);x=aliases.get(x,x)
  if x not in terms:return None
  a=terms[x]
  if a.get('is_obsolete')=='true':return resolve(a['replaced'][0],seen) if len(a['replaced'])==1 else None
  return x
 active=set()
 @functools.lru_cache(None)
 def ancestors(x):
  assert x not in active,'GO ancestry cycle';active.add(x);out={x}
  for p in terms[x]['parents']:
   p=resolve(p)
   if p and terms[p]['namespace']==terms[x]['namespace']:out.update(ancestors(p))
  active.remove(x);return frozenset(out)
 return terms,resolve,ancestors
def adjust(a):
 a=np.asarray(a,float);order=np.argsort(a,kind='stable');b=np.empty(len(a));b[order]=np.minimum.accumulate((a[order]*len(a)/np.arange(1,len(a)+1))[::-1])[::-1];return np.clip(b,0,1)
def make_annotations(a):
 terms,resolve,anc=ontology(S/'references/go-basic.obo');m={k:{} for k in ['GO_BP','GO_MF','GO_CC','KEGG']};ns={'biological_process':'GO_BP','molecular_function':'GO_MF','cellular_component':'GO_CC'};audit=collections.Counter();changes=[]
 for q,row in a.iterrows():
  for raw in set(re.findall(r'GO:\d{7}',row.GO_terms)):
   x=resolve(raw)
   if not x:audit['unresolved_original_GO_memberships']+=1;changes.append({'transcript_id':q,'original_GO':raw,'resolved_GO':'','action':'unresolved_preserved_not_tested'});continue
   if raw!=x:changes.append({'transcript_id':q,'original_GO':raw,'resolved_GO':x,'action':'alternate_or_unique_replacement'})
   for parent in anc(x):m[ns[terms[parent]['namespace']]].setdefault(q,set()).add(parent)
  audit['transcripts_processed']+=1
 hierarchy={};names={};pr=P/'reporting_20261123/stable_candidate_functional_review_v1_20261123/provenance'
 for v in json.loads((pr/'KEGG_pathway_hierarchy.json').read_text())['children']:
  for sub in v.get('children',[]):
   for z in sub.get('children',[]):
    x=re.match(r'^(\d{5})\s+(.+)$',z['name'])
    if x:hierarchy[x[1]]={'category':v['name'],'subcategory':sub['name'],'name':x[2]}
 links=collections.defaultdict(set)
 for line in (D/'provenance/KEGG_KO_pathway_links.tsv').read_text().splitlines():
  x,y=line.split('\t');k=x.split(':')[-1];code=y[-5:];assert re.fullmatch(r'K\d{5}',k)
  links[k].add(code)
 eligible={'Metabolism','Genetic Information Processing','Environmental Information Processing','Cellular Processes'};excluded=[]
 for q,row in a.iterrows():
  codes=set().union(*(links[k] for k in set(re.findall(r'K\d{5}',row.KEGG_KO))))
  for code in codes:
   h=hierarchy.get(code,{})
   if h.get('category') in eligible and h.get('subcategory')!='Global and overview maps':m['KEGG'].setdefault(q,set()).add(code)
   else:excluded.append({'transcript_id':q,'pathway':code,**h,'reason':'Outside prespecified non-overview main pathway scope'})
 pd.DataFrame(changes,columns=['transcript_id','original_GO','resolved_GO','action']).to_csv(O/'enrichment/GO_ID_resolution_audit.tsv.gz',sep='\t',index=False)
 pd.DataFrame(excluded).to_csv(O/'enrichment/KEGG_memberships_outside_main_scope.tsv.gz',sep='\t',index=False)
 names={k:v['name'] for k,v in terms.items()};names.update({k:v['name'] for k,v in hierarchy.items()})
 with gzip.open(O/'enrichment/transcript_term_memberships.json.gz','wt') as f:json.dump({k:{q:sorted(v) for q,v in x.items()} for k,x in m.items()},f)
 put(O/'enrichment/annotation_preparation.json',{'status':'passed','GO_reference':json.loads((S/'references/go-basic.receipt.json').read_text()),'GO_terms_in_reference':len(terms),'propagation':'is_a and part_of only; same namespace; no regulates/has_part','ID_resolution':dict(audit),'annotation_file_changes':False,'KEGG_main_categories':sorted(eligible),'overview_maps_tested':False})
 return m,names,hierarchy
def bias_score(a,ids,ys,mat):
 y=np.array([q in ys for q in ids],float);n=len(y)
 if y.sum()==0 or y.sum()==n:return np.full(mat.shape[0],np.nan),'No foreground/background contrast'
 z=np.column_stack([np.log1p(a.loc[ids,'length_nt'].astype(float)),np.log1p(a.loc[ids,'baseMean'].astype(float))]);z=(z-z.mean(0))/np.where(z.std(0)>0,z.std(0),1);X=np.column_stack([np.ones(n),z,z*z]);X=X[:,np.r_[True,np.std(X[:,1:],axis=0)>1e-8]]
 try:
  with warnings.catch_warnings(record=True) as w:
   model=sm.GLM(y,X,family=sm.families.Binomial()).fit(maxiter=100,tol=1e-10)
  if not model.converged:return np.full(mat.shape[0],np.nan),'Null logistic model did not converge'
  mu=np.asarray(model.fittedvalues);weight=mu*(1-mu);information=X.T@(weight[:,None]*X)
  if np.linalg.matrix_rank(information)<X.shape[1]:return np.full(mat.shape[0],np.nan),'Rank-deficient null information'
  U=mat@(y-mu);cross=np.asarray(mat@(weight[:,None]*X));variance=np.asarray(mat@weight)-np.einsum('ij,jk,ik->i',cross,np.linalg.inv(information),cross);valid=variance>1e-9;out=np.full(len(variance),np.nan);out[valid]=stats.norm.sf(U[valid]/np.sqrt(variance[valid]));return out,'Converged; asymptotic efficient-score sensitivity with log length/expression and quadratic terms'
 except (ValueError,np.linalg.LinAlgError) as e:return np.full(mat.shape[0],np.nan),type(e).__name__+': '+str(e)
def compute(a,resource,c,mode,maps,names,hierarchy,representatives):
 if mode=='no_independent_filtering':eligible=set(a.index[a.pvalue.notna()]);sig=set(a.index[a.FDR05_no_independent_filtering])
 else:eligible=set(a.index[a.padj.notna()]);sig=set(a.index[a.FDR05])
 if mode=='representative':eligible &= representatives;sig &= representatives
 assert sig<=eligible
 results=[];universes=[];fg=[]
 for direction in ['all','up','down']:
  foreground=sig if direction=='all' else set(a.index[(a.log2FoldChange>0) if direction=='up' else (a.log2FoldChange<0)])&sig
  for collection,m in maps.items():
   ids=sorted(eligible&set(m));N=len(ids);selected=foreground&set(ids);n=len(selected);members=collections.defaultdict(list)
   for q in ids:
    for t in m[q]:members[t].append(q)
   allowed={t:qs for t,qs in members.items() if 5<=len(qs)<=500};keys=sorted(allowed);bgcounts=np.array([len(allowed[t]) for t in keys]);hitlists=[sorted(selected&set(allowed[t])) for t in keys];hits=np.array([len(v) for v in hitlists]);pv=stats.hypergeom.sf(hits-1,N,bgcounts,n) if len(keys) else np.array([])
   scores=np.full(len(keys),np.nan);score_status='Not requested in this sensitivity'
   if mode=='primary' and keys:
    index={q:i for i,q in enumerate(ids)};ii=[];jj=[]
    for i,t in enumerate(keys):ii.extend([i]*len(allowed[t]));jj.extend(index[q] for q in allowed[t])
    mat=sparse.csr_matrix((np.ones(len(ii)),(ii,jj)),shape=(len(keys),N));scores,score_status=bias_score(a,ids,selected,mat)
   for i,t in enumerate(keys):
    k=int(hits[i]);K=int(bgcounts[i]);other=n-k;notfgterm=K-k;rest=N-K-n+k;assert min(k,other,notfgterm,rest)>=0
    odds=(k*rest)/(other*notfgterm) if other*notfgterm else (float('inf') if k*rest else np.nan)
    results.append({'resource':resource,'contrast':c,'analysis':mode,'direction':direction,'collection':collection,'term':t,'name':names[t],'category':hierarchy.get(t,{}).get('category',''),'N_annotated_background':N,'n_annotated_FDR_foreground':n,'K_term_background':K,'k_term_FDR_foreground':k,'expected_hits':n*K/N,'fold_enrichment':(k/n)/(K/N) if n else np.nan,'odds_ratio':odds,'pvalue':float(pv[i]),'bias_adjusted_score_pvalue':scores[i],'bias_score_status':score_status,'foreground_transcript_IDs':';'.join(hitlists[i]),'foreground_native_groups_not_validated_genes':len(set(a.loc[hitlists[i],GROUP])),'background_transcript_IDs':';'.join(sorted(allowed[t]))})
   universes.append({'resource':resource,'contrast':c,'analysis':mode,'direction':direction,'collection':collection,'all_eligible_tested':len(eligible),'all_FDR_foreground':len(foreground),'annotated_background':N,'annotated_foreground':n,'tested_terms_5_to500':len(keys),'bias_score_status':score_status})
   for q in ids:fg.append({'resource':resource,'contrast':c,'analysis':mode,'direction':direction,'collection':collection,'transcript_id':q,'foreground':q in selected})
 out=pd.DataFrame(results)
 if len(out):
  out['q_BH_within_collection']=out.groupby(['direction','collection']).pvalue.transform(lambda x:adjust(x.to_numpy()))
  out['q_BH_all_collections']=out.groupby('direction').pvalue.transform(lambda x:adjust(x.to_numpy()));out['bias_score_q_BH_all_collections']=np.nan
  for dr,sub in out.groupby('direction'):
   ix=sub.index[sub.bias_adjusted_score_pvalue.notna()]
   if len(ix):out.loc[ix,'bias_score_q_BH_all_collections']=adjust(out.loc[ix,'bias_adjusted_score_pvalue'])
  out['enriched_FDR05']=out.q_BH_all_collections.lt(.05)
 dest=O/'enrichment'/resource;dest.mkdir(exist_ok=True)
 out.to_csv(dest/(c+'.'+mode+'.tsv.gz'),sep='\t',index=False)
 pd.DataFrame(fg).to_csv(dest/(c+'.'+mode+'.universe.tsv.gz'),sep='\t',index=False)
 return out,universes
def fixtures():
 for N,K,n,k in [(20,6,5,3),(100,20,10,0),(20,20,4,4),(15,5,4,4),(10,3,6,2)]:
  exact=sum(math.comb(K,j)*math.comb(N-K,n-j) for j in range(k,min(n,K)+1) if 0<=n-j<=N-K)/math.comb(N,n);assert abs(exact-stats.hypergeom.sf(k-1,N,K,n))<1e-12
 x=np.array([.01,.4,0,.03,1,.01]);assert np.allclose(adjust(x),stats.false_discovery_control(x))
 put(O/'enrichment/local_fixtures.json',{'status':'passed','independent_integer_combinatorics_cases':5,'BH_vs_SciPy_independent_implementation':True})
def main():
 setup();assert not (O/'enrichment/completion.json').exists();fixtures();a=frame('inclusive','H_vs_M');maps,names,hier=make_annotations(a);summary=[];alluniverses=[]
 for g in RES:
  first=frame(g,'H_vs_M');reps=set(first.reset_index().sort_values(['all12_mean_normalized_count','length_nt','transcript_id'],ascending=[False,False,True],kind='stable').drop_duplicates(GROUP).transcript_id)
  for c in CS:
   a=frame(g,c);by_mode={}
   for mode in ['primary','representative','no_independent_filtering']:
    result,u=compute(a,g,c,mode,maps,names,hier,reps);by_mode[mode]=result;alluniverses.extend(u)
   primary=by_mode['primary'];keys=['direction','collection','term'];joined=primary.copy()
   for mode in ['representative','no_independent_filtering']:
    if len(by_mode[mode]):joined=joined.merge(by_mode[mode][keys+['q_BH_all_collections','k_term_FDR_foreground']].rename(columns={'q_BH_all_collections':mode+'_q','k_term_FDR_foreground':mode+'_hits'}),on=keys,how='left',validate='one_to_one')
   joined.to_csv(O/'enrichment'/g/(c+'.primary_with_sensitivities.tsv.gz'),sep='\t',index=False)
   for dr in ['all','up','down']:
    z=joined[joined.direction==dr];sig=z[z.enriched_FDR05]
    summary.append({'resource':g,'contrast':c,'direction':dr,'tested_GO_KEGG_hypotheses':len(z),'FDR05_enriched_terms':len(sig),'also_representative_q05':int(sig.get('representative_q',pd.Series(dtype=float)).lt(.05).sum()),'also_bias_score_q05':int(sig.bias_score_q_BH_all_collections.lt(.05).sum()),'also_no_filter_q05':int(sig.get('no_independent_filtering_q',pd.Series(dtype=float)).lt(.05).sum())})
 pd.DataFrame(summary).to_csv(O/'enrichment/enrichment_summary.csv',index=False);pd.DataFrame(alluniverses).to_csv(O/'enrichment/background_and_foreground_counts.csv',index=False)
 for f in ['KEGG_KO_pathway_links.tsv','KO_pathway_links.receipt.json']:shutil.copy2(D/'provenance'/f,O/'references'/f)
 pr=P/'reporting_20261123/stable_candidate_functional_review_v1_20261123/provenance'
 for f in ['KEGG_pathway_names.tsv','KEGG_pathway_hierarchy.json','reference_receipt.json']:shutil.copy2(pr/f,O/'references'/f)
 shutil.copy2(S/'references/go-basic.receipt.json',O/'references/go-basic.receipt.json')
 put(O/'enrichment/completion.json',{'status':'computed_pending_independent_verification','GO_KEGG_summary':summary,'foregound_policy':'Existing FDR<0.05, no effect-size cutoff','term_size':[5,500],'primary_multiple_testing':'BH across all four collections per resource/contrast/direction','new_sequence_searches_or_DE_refits':False});print(json.dumps(summary,indent=2))
if __name__=='__main__':main()
