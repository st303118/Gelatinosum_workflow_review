"""Read verified native Salmon results, run installed DESeq2 VST, verify PCA algebra."""
import csv,hashlib,json,math,os,shutil,subprocess,sys,time,traceback
from pathlib import Path
import numpy as np

def digest(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(1048576),b''):h.update(b)
 return h.hexdigest()
def write_json(p,v):
 p=Path(p);t=p.with_name(p.name+'.tmp')
 with t.open('x') as f:json.dump(v,f,indent=2);f.write('\n');f.flush();os.fsync(f.fileno())
 os.replace(t,p)
def read_matrix(p):
 import gzip
 op=gzip.open if str(p).endswith('.gz') else open
 with op(p,'rt') as f:
  rd=csv.reader(f,delimiter='\t');names=next(rd)[1:];ids=[];arr=[]
  for a in rd:ids.append(a[0]);arr.append([float(x) for x in a[1:]])
 assert len(set(ids))==len(ids)
 return ids,names,np.array(arr)
def main():
 pp=Path(sys.argv[1]);p=json.loads(pp.read_text());job=os.environ['SLURM_JOB_ID'];assert os.getuid()==1907640
 execution=json.loads(Path(p['execution_path']).read_text());assert str(execution['job_id'])==job and execution['plan_sha256']==digest(pp)
 for a in p['sources']+list(p['inputs'].values()):assert digest(a['path'])==a['sha256'],a['path']
 run=Path(p['run']);run.mkdir(exist_ok=False);(run/'inputs').mkdir();(run/'results').mkdir()
 write_json(run/'start.json',{'job_id':job,'plan_sha256':digest(pp),'started_unix':time.time(),'status':'started'})
 try:
  ids,names,old_counts=read_matrix(p['inputs']['old_counts']['path']);ti,tn,old_tpm=read_matrix(p['inputs']['old_TPM']['path']);assert ids==ti and names==tn==p['samples'] and len(ids)==35681
  with Path(p['inputs']['sample_metadata']['path']).open() as f:meta=list(csv.DictReader(f,delimiter='\t'))
  assert [a['sample_id'] for a in meta]==names and all(a['light_condition']=={'L':'low','M':'medium','H':'high'}[a['sample_id'][0]] for a in meta)
  lengths={}
  with Path(p['inputs']['transcript_metadata']['path']).open() as f:
   for a in csv.DictReader(f,delimiter='\t'):lengths[a['transcript_id']]=int(a['length_nt'])
  assert set(ids)==set(lengths)
  selected=set(ids);qn={q['sample']:q for q in p['quantifications']};assert set(qn)==set(names)
  matrix={k:[] for k in ['counts','TPM','effective_lengths']};inspections=[];reference=None
  for si,sample in enumerate(names):
   q=qn[sample];assert digest(q['receipt']['path'])==q['receipt']['sha256'];seen=set();vals={};h=hashlib.sha256();total=0.0
   with Path(q['quant']['path']).open('rb') as f:
    header=next(f);h.update(header);assert header.decode().rstrip('\n').split('\t')==['Name','Length','EffectiveLength','TPM','NumReads']
    for line in f:
     h.update(line);a=line.decode().rstrip('\n').split('\t');assert len(a)==5
     name=a[0];assert name not in seen;seen.add(name)
     ll=int(a[1]);eff,tp,ct=map(float,a[2:]);assert all(math.isfinite(x) and x>=0 for x in [eff,tp,ct]);total+=ct
     if name in selected:
      assert ll==lengths[name] and eff>0
      vals[name]=(a[4],a[3],a[2])
   assert h.hexdigest()==q['quant']['sha256'],sample
   assert len(seen)==700854 and set(vals)==selected
   if reference is None:reference=seen
   else:assert seen==reference
   for ri,name in enumerate(ids):
    assert math.isclose(float(vals[name][0]),old_counts[ri,si],rel_tol=5e-12,abs_tol=5e-6)
    assert math.isclose(float(vals[name][1]),old_tpm[ri,si],rel_tol=5e-12,abs_tol=5e-6)
   for j,key in enumerate(matrix):matrix[key].append([vals[name][j] for name in ids])
   inspections.append({'sample':sample,'unique_transcripts':len(seen),'selected_transcripts':len(vals),'full_quant_sha256':h.hexdigest(),'full_count_sum':total})
   print('IMPORTED',sample,flush=True)
  for key,columns in matrix.items():
   with (run/'inputs'/('inclusive_'+key+'.tsv')).open('w',newline='') as f:
    w=csv.writer(f,delimiter='\t');w.writerow(['transcript_id',*names]);w.writerows([name,*[col[i] for col in columns]] for i,name in enumerate(ids))
  _,_,native_counts=read_matrix(run/'inputs/inclusive_counts.tsv')
  for key,name in [('sample_metadata','sample_metadata.tsv'),('conservative_ids','conservative.ids.txt'),('inclusive_old_features','inclusive_old_features.tsv'),('conservative_old_features','conservative_old_features.tsv')]:shutil.copyfile(p['inputs'][key]['path'],run/'inputs'/name)
  write_json(run/'input_verification.json',{'status':'passed','samples':inspections,'sample_labels_unchanged':True,'original_fractional_counts_preserved':True})
  with (run/'R.stdout.log').open('w') as out,(run/'R.stderr.log').open('w') as err:
   c=subprocess.run([p['Rscript'],'--vanilla',p['R_source'],str(run)],stdout=out,stderr=err,timeout=2400)
  assert c.returncode==0,'DESeq2 R execution failed; see preserved R logs'
  stats=json.loads((run/'results/R_summary.json').read_text());assert stats['status']=='transformation_and_PCA_complete' and stats['DESeq2_version']=='1.50.2'
  confirmations=[];full_nfs=None
  for mode,n in [('inclusive',35681),('conservative',1363)]:
   dest=run/'results'/mode;qs,ns,v=read_matrix(dest/'VST.tsv.gz');cq,cn,norm=read_matrix(dest/'normalized_counts.tsv.gz');fq,fn,nf=read_matrix(dest/'normalization_factors.tsv.gz')
   assert qs==cq==fq and ns==cn==fn==names and v.shape==norm.shape==nf.shape==(n,12)
   assert np.isfinite(v).all() and np.isfinite(norm).all() and (nf>0).all()
   ix=[ids.index(q) for q in qs] if mode=='conservative' else list(range(len(ids)))
   raw=native_counts[ix];assert np.allclose(np.rint(raw)/nf,norm,rtol=1e-10,atol=1e-7)
   if mode=='inclusive':full_nfs=nf;full_qs=qs
   else:assert np.allclose(nf,full_nfs[[full_qs.index(q) for q in qs]],rtol=1e-12,atol=1e-12)
   for view in ['top500','matched500']:
    features,scores_ns,load=read_matrix(dest/(view+'_loadings.tsv'));samples,pcs,scores=read_matrix(dest/(view+'_scores.tsv'))
    assert samples==names and len(features)==500 and load.shape==(500,12) and pcs==scores_ns
    lookup={q:i for i,q in enumerate(qs)};x=v[[lookup[q] for q in features]].T;x-=x.mean(axis=0)
    assert np.allclose(load.T@load,np.eye(12),atol=1e-7)
    assert np.allclose(x@load,scores,rtol=1e-7,atol=1e-6)
    sv=np.linalg.svd(x,compute_uv=False);ev=sv*sv/(sv*sv).sum()
    with (dest/(view+'_variance.tsv')).open() as f:evr=np.array([float(a['variance_explained']) for a in csv.DictReader(f,delimiter='\t')])
    assert np.allclose(ev,evr,atol=1e-8)
    if view=='matched500':
     with Path(p['inputs'][mode+'_old_features']['path']).open() as f:expected={a['transcript_id'] for a in csv.DictReader(f,delimiter='\t') if a['used_in_PCA']=='true'}
     assert set(features)==expected
    confirmations.append({'set':mode,'view':view,'features':len(features),'PCA_algebra_and_variance_independently_reproduced':True})
  write_json(run/'independent_verification.json',{'status':'passed','checks':confirmations,'shared_normalization_factors_verified':True,'all_12_libraries_retained':True,'no_DE_tests':True})
  outputs=[q for q in run.rglob('*') if q.is_file() and q.name!='completion.json']
  write_json(run/'completion.json',{'schema':'count_normalized_VST_PCA_v1','status':'passed','job_id':job,'plan_sha256':digest(pp),'completed_unix':time.time(),'sets':stats['sets'],'DE_tests_performed':False,'outputs':{str(q.relative_to(run)):{'bytes':q.stat().st_size,'sha256':digest(q)} for q in outputs}})
  print('VERIFIED_COMPLETION',str(run/'completion.json'),flush=True)
 except BaseException as e:
  write_json(run/'failure.json',{'status':'failed','job_id':job,'error':str(e),'traceback':traceback.format_exc()});raise
if __name__=='__main__':main()
