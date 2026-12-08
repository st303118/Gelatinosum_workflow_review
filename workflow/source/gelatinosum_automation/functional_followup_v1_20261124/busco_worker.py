"""Fresh inclusive-set BUSCO with source-bound extraction and marker-table verification."""
from pathlib import Path
import collections,csv,datetime,hashlib,json,os,re,subprocess,sys,traceback

def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(2**20),b''):h.update(b)
    return h.hexdigest()
def put(p,a):
    with Path(p).open('x') as f:json.dump(a,f,indent=2);f.write('\n');f.flush();os.fsync(f.fileno())
def stamp(p):
    s=Path(p).stat();return (s.st_ino,s.st_mode,s.st_size,s.st_mtime_ns)
def extract(source,dest,lengths,expected_master_count):
    seen=set();found=set();key=None;record=[]
    with Path(dest).open('x') as out:
        def emit():
            if key is None:return
            assert key not in seen,'Duplicate source transcript';seen.add(key)
            if key in lengths:
                assert sum(len(x.strip()) for x in record[1:])==lengths[key],'Candidate length mismatch'
                assert all(re.fullmatch('[ACGTNacgtn]+',x.strip()) for x in record[1:]),'Invalid sequence alphabet'
                out.writelines(record);found.add(key)
        with Path(source).open() as src:
            for line in src:
                if line.startswith('>'):emit();key=line[1:].split()[0];record=[line]
                else:record.append(line)
            emit()
        out.flush();os.fsync(out.fileno())
    assert len(seen)==expected_master_count and found==set(lengths),'Extraction ID closure failed'
    return {'source_transcripts':len(seen),'selected_transcripts':len(found),'selected_bases':sum(lengths.values())}
def marker_table(path,ids=None):
    rows=collections.defaultdict(list)
    for line in Path(path).read_text().splitlines():
        if not line or line.startswith('#'):continue
        a=line.split('\t');assert len(a)>=2 and a[1] in ['Complete','Duplicated','Fragmented','Missing'];rows[a[0]].append(a)
    result={}
    for k,vals in rows.items():
        st={a[1] for a in vals};assert len(st)==1;state=next(iter(st));assert state=='Duplicated' or len(vals)==1
        if state=='Duplicated':assert len(vals)>=2
        for a in vals:
            if state!='Missing':
                assert len(a)>=5 and float(a[3])>0 and int(a[4])>0
                if ids is not None:assert a[2].rsplit(':',1)[0] in ids,'BUSCO sequence is not in selected input'
        result[k]=state
    return result,dict(collections.Counter(result.values()))
def main():
    pp=Path(sys.argv[1]);p=json.loads(pp.read_text());job=os.environ['SLURM_JOB_ID'];assert os.getuid()==1907640 and int(os.environ['SLURM_CPUS_PER_TASK'])==16
    e=json.loads(Path(p['execution_path']).read_text());assert e['job_id']==job and e['plan_sha256']==sha(pp)
    for a in p['sources']+list(p['inputs'].values()):assert sha(a['path'])==a['sha256'],a['path']
    root=Path(p['run']);root.mkdir(exist_ok=False);put(root/'start.json',{'job_id':job,'plan_sha256':sha(pp),'started_utc':datetime.datetime.now(datetime.timezone.utc).isoformat()})
    try:
        source=Path(p['assembly']['path']);before=stamp(source);assert sha(source)==p['assembly']['sha256']
        lengths=json.loads(Path(p['inputs']['lengths']['path']).read_text());assert len(lengths)==35681 and sum(lengths.values())==25745333
        fa=root/'inclusive_candidates.fasta';counts=extract(source,fa,lengths,700854);assert sha(fa)==p['candidate_fasta_sha256'] and before==stamp(source)
        prior=json.loads(Path(p['prior_summary']).read_text());assert prior['versions']['busco']=='6.1.0' and int(prior['results']['n_markers'])==129
        lineage=Path(p['lineage']);cfg=dict(x.split('=',1) for x in (lineage/'dataset.cfg').read_text().splitlines() if '=' in x);assert cfg['name']=='eukaryota_odb12' and cfg['creation_date']=='2025-07-01' and int(cfg['number_of_BUSCOs'])==129
        lineage_files=[{'path':str(f.relative_to(lineage)),'sha256':sha(f),'bytes':f.stat().st_size} for f in sorted(lineage.rglob('*')) if f.is_file()];put(root/'lineage_manifest.json',lineage_files)
        env=dict(os.environ,PATH=p['assessment_bin']+':'+os.environ['PATH'],OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
        version=subprocess.run([p['assessment_bin']+'/busco','--version'],capture_output=True,text=True,env=env,timeout=180);put(root/'version.json',{'rc':version.returncode,'stdout':version.stdout,'stderr':version.stderr});assert version.returncode==0 and re.search(r'\b6\.1\.0\b',version.stdout+version.stderr)
        argv=[p['assessment_bin']+'/busco','-i',str(fa),'-m','transcriptome','-l',str(lineage),'--offline','-c','16','-o','inclusive_eukaryota','--out_path',str(root/'busco'),'--download_path',str(root/'busco_downloads'),'--opt-out-run-stats']
        put(root/'native_command.json',{'argv':argv,'BASH_ENV':env.get('BASH_ENV'),'job_id':job})
        with (root/'busco.stdout.log').open('w') as out,(root/'busco.stderr.log').open('w') as err:proc=subprocess.run(argv,env=env,stdout=out,stderr=err,timeout=13500)
        put(root/'native_return.json',{'returncode':proc.returncode});assert proc.returncode==0,'BUSCO failed; original logs retained'
        folder=root/'busco/inclusive_eukaryota';summaries=list(folder.glob('short_summary.specific.*.json'));assert len(summaries)==1
        sm=json.loads(summaries[0].read_text());assert sm['versions']['busco']==prior['versions']['busco'] and sm['lineage_dataset']==prior['lineage_dataset']
        assert sm['parameters']['mode']=='euk_tran' and str(sm['parameters']['in'])==str(fa) and str(sm['parameters']['cpu'])=='16' and sm['parameters']['offline']=='True'
        full=folder/'run_eukaryota_odb12/full_table.tsv';states,ct=marker_table(full,set(lengths));oldstates,_=marker_table(p['prior_full_table']);assert len(states)==129 and states.keys()==oldstates.keys()
        rr=sm['results'];expected={'Complete':int(rr['Single copy BUSCOs']),'Duplicated':int(rr['Multi copy BUSCOs']),'Fragmented':int(rr['Fragmented BUSCOs']),'Missing':int(rr['Missing BUSCOs'])};assert all(ct.get(k,0)==v for k,v in expected.items()) and sum(expected.values())==129 and int(rr['Complete BUSCOs'])==expected['Complete']+expected['Duplicated']
        with (root/'marker_comparison.tsv').open('x') as f:
            w=csv.writer(f,delimiter='\t');w.writerow(['BUSCO_marker','mixed_assembly','inclusive_candidates']);w.writerows((k,oldstates[k],states[k]) for k in sorted(states))
        assert before==stamp(source) and sha(source)==p['assembly']['sha256'] and sha(fa)==p['candidate_fasta_sha256']
        for a in lineage_files:assert sha(lineage/a['path'])==a['sha256']
        for a in p['sources']+list(p['inputs'].values()):assert sha(a['path'])==a['sha256']
        artifacts=[fa,full,summaries[0],root/'marker_comparison.tsv',root/'lineage_manifest.json',root/'native_command.json',root/'native_return.json']
        put(root/'completion.json',{'schema':'inclusive_BUSCO_v1','status':'passed','job_id':job,'plan_sha256':sha(pp),'input':counts,'candidate_fasta_sha256':sha(fa),'BUSCO_results':rr,'versions':sm['versions'],'lineage_dataset':sm['lineage_dataset'],'marker_summary_and_sequence_closure_verified':True,'original_sources_unchanged':True,'no_taxonomic_purity_claim':True,'completed_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'outputs':{str(x.relative_to(root)):{'sha256':sha(x),'bytes':x.stat().st_size} for x in artifacts}})
        print(json.dumps({'status':'passed','job_id':job,'results':rr}),flush=True)
    except BaseException as ex:
        put(root/'failure.json',{'status':'failed','job_id':job,'error':str(ex),'traceback':traceback.format_exc()});raise
if __name__=='__main__':main()
