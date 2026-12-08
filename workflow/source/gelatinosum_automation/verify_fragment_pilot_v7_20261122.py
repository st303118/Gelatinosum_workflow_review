"""Independent artifact/fragment audit, followed by narrowly authorized child release."""
import argparse,collections,csv,hashlib,json,math,os
from alignment_order_guard_v7_20261122 import audit_bam
from pathlib import Path
from host_quant_common_v7_20261122 import *
from coding_orientation_review_v4_20261122 import diagnostic,check_inputs
from export_repair_admission_v2_20261122 import repair_admission
SAMPLES=['H1','H2','H7','H8','L2','L3','L7','L8','M2','M6','M7','M8']
def audit_quant(r,expected):
    path=bound(r);found={};tpm=0.0;count=0.0
    with path.open() as f:
        reader=csv.DictReader(f,delimiter='\t');need(reader.fieldnames==['Name','Length','EffectiveLength','TPM','NumReads'],'Unrecognized native abundance schema')
        for row in reader:
            name=row['Name'];need(name in expected and name not in found and int(row['Length'])==expected[name],'Abundance ID/length inconsistency')
            values=[float(row[k]) for k in ['EffectiveLength','TPM','NumReads']];need(all(math.isfinite(x) and x>=0 for x in values) and values[0]>0,'Invalid abundance')
            found[name]=values[2];tpm+=values[1];count+=values[2]
    need(set(found)==set(expected) and abs(tpm-1e6)<2,'Missing targets or invalid TPM sum');return found,count
def audit_sam(folder,typed_counts):
    native={};merged={};expected_records=collections.Counter();actual_records=collections.Counter()
    for kind,prefix in [('paired','P|'),('orphan_R1','O1|'),('orphan_R2','O2|')]:
        ids=set();accepted_native=collections.Counter();filtered_native=collections.Counter()
        with (folder/(kind+'.sam')).open() as f:
            for line in f:
                if line.startswith('@'):continue
                a=line.split('\t');flag=int(a[1])
                if flag&4:continue
                a=line.rstrip('\n').split('\t')
                # Native RIGHT-only export stores the actual mapped direction
                # in mate-reverse, while SEQ/QUAL already follow that direction.
                if kind=='paired' and flag&1 and flag&8 and flag&128:
                    flag=(flag&~48)|(16 if flag&32 else 0);a[1]=str(flag)
                # Independent record-level derivation from explicit SAM flags,
                # reciprocal-mate positions and expected real input side.
                if kind=='paired':
                    need(flag&1 and bool(flag&64)!=bool(flag&128),'Missing native mate role')
                    if flag&8:keep=(bool(flag&64) and not bool(flag&16)) or (bool(flag&128) and bool(flag&16))
                    else:
                        need(flag&2,'Nonconcordant source mapping')
                        keep=((bool(flag&64) and not bool(flag&16) and bool(flag&32) and int(a[3])<=int(a[7])) or (bool(flag&128) and bool(flag&16) and not bool(flag&32) and int(a[7])<=int(a[3])))
                else:keep=(not bool(flag&16)) if kind=='orphan_R1' else bool(flag&16)
                if not keep:continue
                accepted_native[hashlib.sha256(('\t'.join(a)+'\n').encode()).digest()]+=1
                a[0]=prefix+a[0];ids.add(a[0])
                if kind!='paired':
                    need(not flag&1,'Expected original single-end orphan record');a[1]=str((flag&~(2|32|64|128))|1|8|(64 if kind=='orphan_R1' else 128));a[6:9]=['*','0','0']
                expected_records[hashlib.sha256(('\t'.join(a)+'\n').encode()).digest()]+=1
        with (folder/(kind+'.compatible.sam')).open() as filtered:
            for line in filtered:
                if not line.startswith('@'):filtered_native[hashlib.sha256(line.encode()).digest()]+=1
        need(filtered_native==accepted_native,'Compatible SAM changed or lost retained native records');need(len(ids)==typed_counts[kind]['num_mapped'],'Native mapper QNAME/fragment count mismatch');native[kind]=ids
    with (folder/'all_fragments.sam').open() as f:
        for line in f:
            if line.startswith('@'):continue
            a=line.rstrip('\n').split('\t');flag=int(a[1]);name=a[0]
            need(flag&1 and not flag&4 and bool(flag&64)!=bool(flag&128),'Invalid joint paired/orphan flag')
            if name.startswith('O1|'):need(flag&8 and flag&64 and not flag&128 and a[6:9]==['*','0','0'],'R1 orphan provenance lost')
            elif name.startswith('O2|'):need(flag&8 and flag&128 and not flag&64 and a[6:9]==['*','0','0'],'R2 orphan provenance lost')
            else:need(name.startswith('P|'),'Unexpected fragment provenance')
            merged[name]=True;actual_records[hashlib.sha256(line.encode()).digest()]+=1
    need(set(merged)==set().union(*native.values()),'Joint mapped-fragment identity conservation failed')
    need(actual_records==expected_records,'Joint SAM changed mapping/sequence/quality evidence')
    return {k:len(v) for k,v in native.items()}
def verify(p,d,task):
    repair_admission(p);ledger=read(ref(HOME/'inputs/execution.json'));job=ledger['jobs']['pilot'];accounting(job);root=RUN/'stages/pilot';proofref=ref(root/'completion.json');proof=read(proofref)
    need(proof['status']=='passed' and proof['role']=='pilot' and proof['job_id']==job and proof['plan']==ref(HOME/'inputs/plan.json') and proof['ledger']==ref(HOME/'inputs/execution.json') and proof['sources']==p['sources'] and proof['quantifier_method_passed'] is True,'Pilot source/proof binding failed')
    v=read(proof['outputs']['metrics']);need(v['all12_samples']==SAMPLES and len(v['libraries'])==12 and len(v['native_known_truth'])==2,'Incomplete pilot scope')
    expected={}
    need(sha(p['final']['path'])==p['final']['sha256'],'Protected FASTA changed')
    with Path(p['final']['path']).open() as f:
        for line in f:
            if line.startswith('>'):name=line[1:].split()[0];need(name not in expected,'Duplicate final FASTA ID');expected[name]=0
            else:expected[name]+=len(line.strip())
    need(len(expected)==700854 and sum(expected.values())==251431570,'Wrong final reference')
    review_dir=d/'orientation_reaudit';review_dir.mkdir();orientation_review=diagnostic(p,review_dir);need(orientation_review==read(v['orientation_review']),'Pilot orientation review differs');rows=[]
    def training_audit(record):
        tr=record['training'];need(tr['mode']=='small_input_pilot' and tr['pre_aux_samples']==1000 and tr['aux_samples']==2000 and tr['mapped_pairs']>=2000*tr['threads'],'Wrong or untrained pilot schedule')
        folder=Path(record['quant_sf']['path']).parent.parent;args=read(ref(folder/'joint_fit.command.json'))['argv']
        need(args.count('--numPreAuxModelSamples')==1 and args[args.index('--numPreAuxModelSamples')+1]=='1000' and args.count('--numAuxModelSamples')==1 and args[args.index('--numAuxModelSamples')+1]=='2000' and '--seqBias' in args,'Actual native pilot training flags differ')
        need('number of burn-in fragments was set to' not in (folder/'joint_fit.log').read_text(),'Untrained native pilot')
    for i,r in enumerate(v['native_known_truth']):
        training_audit(r)
        counts,total=audit_quant(r['quant_sf'],{'A':1200,'B_identical':1200,'C':650,'D_nested':500});need(r['input_fragments']==8000 and r['mapped_fragments']==8000 and abs(total-8000)<1,'Synthetic joint conservation failed')
        need(abs(counts['A']+counts['B_identical']-4000)<=600 and abs(counts['C']-2000)<=300 and abs(counts['D_nested']-2000)<=300,'Known-truth group error failed independent audit')
        folder=Path(r['quant_sf']['path']).parent.parent;audit_sam(folder,r['typed_mapping']);bam=r['input_bam'];need(identity(bam['path'])==bam['identity'],'Pilot BAM changed');order=audit_bam(p['samtools']['path'],bam['path'],d,'control_'+str(i)+'_order',put);need(order==read(r['order_audit']) and order['mapped_fragments']==8000,'Independent BAM order audit failed');rows.append(dict(control=i,counts=counts,total=total))
    for r,sample in zip(v['libraries'],SAMPLES):
        training_audit(r)
        need(r['sample']==sample and r['coding_orientation']==orientation_review['libraries'][sample]['metrics'] and r['paired_orientation']['library_types'] in [['ISF'],['IU']],'Unresolved library orientation');check_inputs(orientation_review,sample,{k:str(root/sample/(k+'.fastq')) for k in ['R1','R2','orphan_R1','orphan_R2']})
        meta=read(r['metadata']);need(meta['quant_errors']==[] and meta['library_types']==['ISF'] and meta['mapping_type']=='alignment','Joint fit error')
        counts,total=audit_quant(r['quant_sf'],expected);need(r['input_fragments']==54000 and meta['num_mapped']==r['mapped_fragments'] and abs(total-r['mapped_fragments'])<1,'Real-input pilot conservation failed')
        need(sum(x['num_processed'] for x in r['typed_mapping'].values())==54000 and sum(x['num_mapped'] for x in r['typed_mapping'].values())==r['mapped_fragments'],'Typed input accounting failed')
        for kind,fmt in [('paired','ISF'),('orphan_R1','SF'),('orphan_R2','SR')]:need(r['typed_mapping'][kind]['library_types']==[fmt],'Native mate orientation mismatch')
        folder=root/sample;record_counts=audit_sam(folder,r['typed_mapping']);bam=r['input_bam'];need(identity(bam['path'])==bam['identity'],'Pilot BAM changed');order=audit_bam(p['samtools']['path'],bam['path'],d,sample+'_order',put);need(order==read(r['order_audit']) and order['mapped_fragments']==r['mapped_fragments'],'Independent BAM order audit failed');rows.append(dict(sample=sample,transcripts=len(counts),assigned_fragments=total,mapped_fragments_by_input=record_counts,autodetect_compatible_ratio=r['autodetect_compatible_ratio']))
    # Every actual native return receipt in the pilot must be successful.
    returns=sorted(root.rglob('*.return.json'));need(len(returns)==98,'Unexpected native command coverage')
    for path in returns:need(json.loads(path.read_text())['returncode']==0,'Unsuccessful pilot native command')
    put(d/'independent_review.json',dict(status='accepted',pilot_proof=proofref,checks=rows,native_commands=len(returns),all12_quantification_eligible=True,host_selection_accepted=False))
    acceptance=dict(schema='fragment_pilot_acceptance_v1',status='accepted',plan=ref(HOME/'inputs/plan.json'),ledger=ref(HOME/'inputs/execution.json'),pilot_proof=proofref,review=ref(d/'independent_review.json'),reviewer_job_id=ledger['jobs']['verify'],reviewed_utc=now(),scientific_boundary='Technical quantifier validation only; no biological selection or expression significance accepted.')
    put(HOME/'inputs/pilot.acceptance.json',acceptance)
    # The full array still has afterok:this-verifier, so it cannot run until this stage returns0.
    controller=load(next(x for x in p['sources'] if x['path'].endswith('/control_host_calibration_quant_v7_20261122.py')),'bound_release_controller')
    released=controller.release('quantify');put(d/'full_quantification_release.json',released)
    return dict(outputs=dict(review=ref(d/'independent_review.json'),acceptance=ref(HOME/'inputs/pilot.acceptance.json'),release=ref(d/'full_quantification_release.json')),counts=dict(libraries=12,synthetic_scenarios=2),full_array_released=ledger['jobs']['quantify'])
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('plan');a.add_argument('sha256');x=a.parse_args();stage(dict(path=x.plan,sha256=x.sha256),'verify',verify)
