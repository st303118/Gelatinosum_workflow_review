"""Separate typed mapping, then one native joint fragment-level Salmon fit.

Orphan SAM records are marked with their real mate provenance. No artificial
mate sequence is made. Raw/corrected reads and native mapping evidence stay intact.
"""
import argparse,collections,csv,gzip,json,math,os,random
from alignment_order_guard_v7_20261122 import audit_bam
from mapping_compatibility_v3_20261122 import filter_export
from export_repair_admission_v2_20261122 import repair_admission
from pathlib import Path
from host_quant_common_v7_20261122 import *
from coding_orientation_review_v4_20261122 import diagnostic,check_inputs
SAMPLES=['H1','H2','H7','H8','L2','L3','L7','L8','M2','M6','M7','M8']
def records(path):
    op=gzip.open if str(path).endswith('.gz') else open
    with op(path,'rt',newline='') as f:
        while True:
            a=f.readline()
            if not a:return
            b=f.readline();c=f.readline();d=f.readline()
            need(a.startswith('@') and c.startswith('+') and b and d and len(b.rstrip('\r\n'))==len(d.rstrip('\r\n')),'Invalid FASTQ record')
            yield (a,b,c,d)
def key(record):
    n=record[0].split()[0][1:];return n[:-2] if n.endswith(('/1','/2')) else n
def write_prefix(files,folder,npairs=50000,norphans=2000):
    out={};counts={}
    a=iter(records(files['R1']));b=iter(records(files['R2']));paths=[folder/'R1.fastq',folder/'R2.fastq']
    with paths[0].open('x') as l,paths[1].open('x') as r:
        for i in range(npairs):
            x=next(a,None);y=next(b,None);need(x is not None and y is not None and key(x)==key(y),'Pilot paired input incomplete/mismatched');l.writelines(x);r.writelines(y)
    out.update(R1=str(paths[0]),R2=str(paths[1]));counts.update(pairs=npairs)
    for kind in ['orphan_R1','orphan_R2']:
        path=folder/(kind+'.fastq');n=0
        with path.open('x') as f:
            for record in records(files[kind]):
                f.writelines(record);n+=1
                if n==norphans:break
        need(n==norphans,'Too few orphan records for the prespecified pilot');out[kind]=str(path);counts[kind]=n
    return out,counts
def map_args(p,idx,files,d,kind,threads):
    if kind=='paired':args=['-l','ISF','-1',files['R1'],'-2',files['R2']]
    else:args=['-l','SF' if kind=='orphan_R1' else 'SR','-r',files[kind]]
    return [p['salmon']['path'],'quant','-i',str(idx),*args,'-p',str(threads),'--skipQuant','--writeMappings',str(d/(kind+'.sam')),'--writeQualities','--incompatPrior','0','-o',str(d/(kind+'_mapping'))]
def tagged_record(line,kind):
    a=line.rstrip('\r\n').split('\t');need(len(a)>=11,'Invalid SAM record');flag=int(a[1]);need(not flag&4,'Unmapped SAM record passed to mapped fragment merger')
    if kind=='paired':
        need(flag&1 and bool(flag&64)!=bool(flag&128),'Native paired mapping lost mate flags');prefix='P|'
    else:
        need(not flag&1,'Expected native single-end orphan mapping')
        # Actual failed/missing mate is represented as unmapped, with no invented sequence.
        flag=(flag&~(2|32|64|128))|1|8|(64 if kind=='orphan_R1' else 128)
        a[1]=str(flag);a[6:9]=['*','0','0'];prefix='O1|' if kind=='orphan_R1' else 'O2|'
    a[0]=prefix+a[0];need(len(a[0])<=254,'SAM QNAME exceeds standard bound after provenance prefix');return '\t'.join(a)+'\n'
def merge_sam(paths,destination):
    expected_sq=None;counts={}
    with Path(destination).open('x') as out:
        for kind,path in paths.items():
            sq=[];n=0
            with Path(path).open() as f:
                for line in f:
                    if line.startswith('@'):
                        if line.startswith('@SQ\t'):sq.append(line)
                        if expected_sq is None:out.write(line)
                    else:
                        if expected_sq is None:expected_sq=sq;need(expected_sq,'Missing SAM target header')
                        flag=int(line.split('\t',2)[1])
                        if flag&4:continue
                        out.write(tagged_record(line,kind));n+=1
            need(sq==expected_sq,'Typed mapper target headers differ');counts[kind]=n
    need(all(counts.values()),'A mapper emitted no mapped records');return counts
def quant_table(path,expected_ids=None):
    counts={};tpm=0.0
    with Path(path).open() as f:
        r=csv.DictReader(f,delimiter='\t');need(r.fieldnames==['Name','Length','EffectiveLength','TPM','NumReads'],'Unexpected quant.sf schema')
        for row in r:
            n=row['Name'];need(n not in counts and int(row['Length'])>0,'Duplicate/invalid quantified target');x=[float(row[k]) for k in ['EffectiveLength','TPM','NumReads']]
            need(all(math.isfinite(v) and v>=0 for v in x) and x[0]>0,'Invalid abundance values');counts[n]=x[2];tpm+=x[1]
    if expected_ids is not None:need(set(counts)==set(expected_ids),'Quantified target IDs differ from protected final')
    need(abs(tpm-1e6)<2,'TPM normalization differs');return counts
def metadata(path,nprocessed=None,formats=None):
    m=json.loads(Path(path).read_text());need(m['salmon_version']=='1.10.3' and not m['quant_errors'],'Native quantifier errors/version mismatch')
    if nprocessed is not None:need(m['num_processed']==nprocessed,'Fragment processing count mismatch')
    if formats is not None:need(set(m['library_types'])==set(formats),'Unexpected effective library orientation')
    return m
def fit_args(p,bam,out,threads,bootstraps,pilot_mode=False):
    args=[p['salmon']['path'],'quant','-t',p['final']['path'],'-l','ISF','-a',str(bam),'-p',str(threads),'--seqBias','--numBootstraps',str(bootstraps),'--incompatPrior','0','-o',str(out)]
    if pilot_mode:args+=['--numPreAuxModelSamples','1000','--numAuxModelSamples','2000']
    return args
def training_guard(mapped_pairs,threads,pilot_mode):
    minimum=2000*threads if pilot_mode else 5100000
    need(mapped_pairs>=minimum,'Insufficient paired observations before orphan input for the bound auxiliary-training schedule')
    return dict(mode='small_input_pilot' if pilot_mode else 'production_defaults',pre_aux_samples=1000 if pilot_mode else None,aux_samples=2000 if pilot_mode else 5000000,mapped_pairs=mapped_pairs,minimum_mapped_pairs=minimum,threads=threads)
def joint(p,idx,files,counts,d,threads=16,bootstraps=0,expected_ids=None,pilot_mode=False):
    maps={};total_mapped=0;total_input=counts['pairs']+counts['orphan_R1']+counts['orphan_R2']
    for kind,n in [('paired',counts['pairs']),('orphan_R1',counts['orphan_R1']),('orphan_R2',counts['orphan_R2'])]:
        command(map_args(p,idx,files,d,kind,threads),d,kind+'_map')
        m=metadata(d/(kind+'_mapping')/'aux_info/meta_info.json',n,['ISF' if kind=='paired' else 'SF' if kind=='orphan_R1' else 'SR']);maps[kind]=m;total_mapped+=m['num_mapped']
    need(0<total_mapped<=total_input,'Impossible typed mapper fragment total')
    filtered={};compatibility={}
    for kind in maps:
        filtered[kind]=d/(kind+'.compatible.sam');compatibility[kind]=filter_export(d/(kind+'.sam'),filtered[kind],kind,'bam');need(compatibility[kind]['retained_fragments']==maps[kind]['num_mapped'],'Export compatibility does not exactly conserve native accepted fragments')
    put(d/'mapper_compatibility.json',compatibility)
    merged=d/'all_fragments.sam';rows=merge_sam(filtered,merged)
    samtools=p['samtools']['path'];command([samtools,'view','-@','4','-b','-o',str(d/'all_fragments.bam'),str(merged)],d,'sam_to_bam')
    order=audit_bam(samtools,d/'all_fragments.bam',d,'bam_pair_order',put);need(order['mapped_fragments']==total_mapped,'BAM fragment identity count differs')
    training=training_guard(maps['paired']['num_mapped'],threads,pilot_mode);quant=d/'joint';command(fit_args(p,d/'all_fragments.bam',quant,threads,bootstraps,pilot_mode),d,'joint_fit')
    need('number of burn-in fragments was set to' not in (d/'joint_fit.log').read_text(),'Native fit did not complete auxiliary training')
    m=metadata(quant/'aux_info/meta_info.json',formats=['ISF']);c=quant_table(quant/'quant.sf',expected_ids)
    need(m['mapping_type']=='alignment' and m['num_mapped']==total_mapped,'Joint fit lost or duplicated mapped fragments')
    need(abs(sum(c.values())-total_mapped)<1,'Joint fitted fragment counts do not conserve mapper evidence')
    need(m['num_bootstraps']==bootstraps,'Bootstrap request differs from native result')
    return dict(compatibility_audit=ref(d/'mapper_compatibility.json'),training=training,input_fragments=total_input,mapped_fragments=total_mapped,estimated_fragments=sum(c.values()),native_joint=m,typed_mapping={k:{q:x[q] for q in ['num_processed','num_mapped','library_types']} for k,x in maps.items()},sam_rows=rows,order_audit=ref(d/'bam_pair_order.audit.json'),input_bam=dict(path=str(d/'all_fragments.bam'),identity=identity(d/'all_fragments.bam')),quant_sf=ref(quant/'quant.sf'),metadata=ref(quant/'aux_info/meta_info.json'),counts=c)
def revcomp(s):return s.translate(str.maketrans('ACGT','TGCA'))[::-1]
def synthetic(folder,mean,orphan_fraction):
    rng=random.Random(20261120);a=''.join(rng.choice('ACGT') for _ in range(1200));c=''.join(rng.choice('ACGT') for _ in range(650));seqs={'A':a,'B_identical':a,'C':c,'D_nested':a[300:800]}
    fasta=folder/'truth.fa'
    with fasta.open('x') as f:
        for name,s in seqs.items():f.write('>'+name+'\n'+s+'\n')
    paths={k:str(folder/(k+'.fastq')) for k in ['R1','R2','orphan_R1','orphan_R2']};handles={k:Path(v).open('x') for k,v in paths.items()};truth={n:2000 for n in seqs};tot=collections.Counter()
    try:
        for name,s in seqs.items():
            for i in range(2000):
                length=max(125,min(len(s)-1,round(rng.gauss(mean,15))));start=rng.randrange(len(s)-length+1);fragment=s[start:start+length];r1=fragment[:75];r2=revcomp(fragment[-75:]);qid=name+'_'+str(i)
                mode='paired' if i/2000>=orphan_fraction else 'orphan_R1' if i%2 else 'orphan_R2';tot[mode]+=1
                for k,read in ([('R1',r1),('R2',r2)] if mode=='paired' else [(mode,r1 if mode=='orphan_R1' else r2)]):handles[k].write('@'+qid+'\n'+read+'\n+\n'+'I'*len(read)+'\n')
    finally:
        for f in handles.values():f.close()
    return fasta,paths,dict(pairs=tot['paired'],orphan_R1=tot['orphan_R1'],orphan_R2=tot['orphan_R2']),truth
def validate_truth(result,truth,tolerance=.15):
    c=result['counts'];need(set(c)==set(truth),'Synthetic target retention differs');need(result['mapped_fragments']==sum(truth.values()),'Synthetic fragments were lost/double-counted')
    for names in [('A','B_identical'),('C',),('D_nested',)]:
        observed=sum(c[n] for n in names);expected=sum(truth[n] for n in names);need(abs(observed-expected)/expected<=tolerance,'Known-truth abundance error exceeds prespecified15percent '+repr(names))
def final_ids(p):
    need(sha(p['final']['path'])==p['final']['sha256'],'Final assembly changed');ids={}
    with Path(p['final']['path']).open() as f:
        for line in f:
            if line.startswith('>'):name=line[1:].split()[0];need(name not in ids,'Duplicate FASTA ID');ids[name]=0
            else:ids[name]+=len(line.strip())
    need(len(ids)==700854 and sum(ids.values())==251431570,'Final assembly counts differ');return ids
def pilot(p,d,task):
    repair=repair_admission(p);put(d/'export_repair_admission.json',repair);idx=index(p);rows,q,old=corrected(p);native=[]
    audit_dir=d/'orientation_review';audit_dir.mkdir();orientation_review=diagnostic(p,audit_dir);put(d/'coding_orientation_review.json',orientation_review)
    for mean,of in [(160,.1),(280,.6)]:
        td=d/('truth_'+str(mean));td.mkdir();fa,files,counts,truth=synthetic(td,mean,of);tp=dict(p,final=ref(fa));ti=td/'index'
        command([p['salmon']['path'],'index','-t',str(fa),'-i',str(ti),'-k','25','--keepDuplicates','-p','4'],td,'truth_index')
        result=joint(tp,ti,files,counts,td,threads=1,bootstraps=3,expected_ids=truth,pilot_mode=True);validate_truth(result,truth);result.pop('counts');native.append(result)
    ids=final_ids(p);library=[]
    for row in rows:
        s=row['sample'];sd=d/s;sd.mkdir();files,counts=write_prefix(row['outputs'],sd);out=sd/'orientation'
        command([p['salmon']['path'],'quant','-i',str(idx),'-l','A','-1',files['R1'],'-2',files['R2'],'-p','16','--seqBias','-o',str(out)],sd,'paired_orientation')
        m=metadata(out/'aux_info/meta_info.json',counts['pairs']);fmt=json.loads((out/'lib_format_counts.json').read_text());need(m['library_types'] in [['ISF'],['IU']] and fmt['expected_format']==m['library_types'][0],'Unexpected geometry or reverse-stranded autodetection requires review');check_inputs(orientation_review,s,files)
        result=joint(p,idx,files,counts,sd,expected_ids=ids,pilot_mode=True);result.pop('counts');library.append(dict(sample=s,autodetect_compatible_ratio=fmt['compatible_fragment_ratio'],paired_orientation=m,coding_orientation=orientation_review['libraries'][s]['metrics'],**result))
        q.verify_read_inputs(old,row['outputs'])
    put(d/'pilot_metrics.json',dict(orientation_review=ref(d/'coding_orientation_review.json'),native_known_truth=native,libraries=library,all12_samples=[r['sample'] for r in rows],method='Typed selective mapping; actual orphan-mate SAM flags; one native alignment-based fit',prospective_gates=dict(known_truth_max_relative_group_error=.15,unique_coding_R1_sense_fraction=.9,unique_coding_reference_forward_fraction=.9,minimum_coding_pairs=500,minimum_anchors=100),scope='Technical validation; no taxonomic selection or expression testing',small_input_training=dict(pre_aux_samples=1000,aux_samples=2000,synthetic_threads=1),production_training='Default5million auxiliary observations; requires >=5.1million mapped paired fragments before orphans; no pilot override in full quantification'))
    index(p);return dict(outputs=dict(metrics=ref(d/'pilot_metrics.json')),counts=dict(libraries=12,synthetic_scenarios=2),quantifier_method_passed=True,host_selection_performed=False)
def quantify(p,d,task):
    acceptance=read(ref(HOME/'inputs/pilot.acceptance.json'));need(acceptance['status']=='accepted' and acceptance['plan']==ref(HOME/'inputs/plan.json'),'Pilot review not accepted')
    proof=read(acceptance['pilot_proof']);need(proof['status']=='passed' and proof['quantifier_method_passed'] is True,'Pilot not passed');accounting(proof['job_id']);read(proof['outputs']['metrics'])
    rows,q,old=corrected(p);row=rows[task];need(row['sample']==SAMPLES[task],'Library order mismatch');idx=index(p);ids=final_ids(p)
    counts=dict(pairs=row['passing_pairs'],orphan_R1=row['orphan_read_counts']['orphan_R1'],orphan_R2=row['orphan_read_counts']['orphan_R2'])
    result=joint(p,idx,row['outputs'],counts,d,bootstraps=30,expected_ids=ids);result.pop('counts');q.verify_read_inputs(old,row['outputs']);index(p)
    put(d/'fragment_accounting.json',dict(sample=row['sample'],**result));return dict(sample=row['sample'],outputs=dict(quant=ref(d/'joint/quant.sf'),accounting=ref(d/'fragment_accounting.json'),metadata=ref(d/'joint/aux_info/meta_info.json')),counts=dict(transcripts=len(ids),input_fragments=result['input_fragments'],mapped_fragments=result['mapped_fragments']),host_selection_performed=False,expression_testing_performed=False)
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('plan');a.add_argument('sha256');a.add_argument('role',choices=['pilot','quantify']);a.add_argument('--task',type=int);x=a.parse_args();stage(dict(path=x.plan,sha256=x.sha256),x.role,globals()[x.role],x.task)
