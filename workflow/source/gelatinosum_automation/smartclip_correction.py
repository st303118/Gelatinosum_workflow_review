"""Exact, lossless-in-read-count 3-nt R1 correction; no other processing."""
import argparse
import gzip
import json
import os
import subprocess
import tempfile
from concurrent.futures import ProcessPoolExecutor, as_completed
from itertools import zip_longest
from pathlib import Path

from Bio.SeqIO.QualityIO import FastqGeneralIterator

ROOT=Path('/scratch/stiwar30/Gelatinosum_RNASeq_fresh_20261028')
ENV=ROOT/'envs/qc-20261028'
RUN=ROOT/'runs/smartclip_01'


def clip_and_verify(source,destination):
    """Write R1, then independently compare every output record with its source."""
    source,destination=Path(source),Path(destination)
    if destination.exists():raise FileExistsError(destination)
    temporary=destination.with_name(destination.name+'.partial')
    count=0
    with gzip.open(source,'rt',encoding='ascii') as src,gzip.open(temporary,'wt',encoding='ascii',compresslevel=3) as dst:
        for count,(title,sequence,quality) in enumerate(FastqGeneralIterator(src),start=1):
            if len(sequence)<=3:raise ValueError('R1 read too short to preserve after 3-nt correction')
            dst.write('@'+title+'\n'+sequence[3:]+'\n+\n'+quality[3:]+'\n')
    verified=0
    shortest=None
    with gzip.open(source,'rt',encoding='ascii') as src,gzip.open(temporary,'rt',encoding='ascii') as dst:
        for verified,pair in enumerate(zip_longest(FastqGeneralIterator(src),FastqGeneralIterator(dst)),start=1):
            before,after=pair
            if before is None or after is None:raise ValueError('Read count changed')
            if before[0]!=after[0] or before[1][3:]!=after[1] or before[2][3:]!=after[2]:
                raise ValueError(f'Exact R1 transformation check failed at record {verified}')
            shortest=len(after[1]) if shortest is None else min(shortest,len(after[1]))
    if verified!=count:raise ValueError('Verification count differs')
    temporary.replace(destination)
    return dict(reads=count,verified_records=verified,min_length=shortest,
                operation='Exactly 3 bases from sequence and quality; title/order preserved; no discarded reads')


def self_test():
    """Check variable lengths, qualities, identifiers and mate preservation."""
    with tempfile.TemporaryDirectory() as temp:
        p=Path(temp)
        original=[('clusterA/1 comment','GGGACGTACGT','!"#$%&\'()*+'),
                  ('clusterB/1','CCG'+'A'*32,'I'*35)]
        source=p/'source.gz'
        with gzip.open(source,'wt') as f:
            for title,seq,qual in original:f.write(f'@{title}\n{seq}\n+\n{qual}\n')
        result=clip_and_verify(source,p/'corrected.gz')
        with gzip.open(p/'corrected.gz','rt') as f:observed=list(FastqGeneralIterator(f))
        assert observed==[(r[0],r[1][3:],r[2][3:]) for r in original]
        assert result['reads']==2 and result['min_length']==8
        # Empty orphan file remains empty; a <=3 nt record must stop, not disappear.
        with gzip.open(p/'empty.gz','wt'):pass
        assert clip_and_verify(p/'empty.gz',p/'empty_corrected.gz')['reads']==0
        with gzip.open(p/'short.gz','wt') as f:f.write('@short/1\nGGG\n+\nIII\n')
        try:clip_and_verify(p/'short.gz',p/'short_corrected.gz')
        except ValueError:pass
        else:raise AssertionError('Too-short input did not stop')
        r2=p/'reverse.gz'
        r2.write_bytes(b'unchanged reverse-mate sentinel')
        link=p/'reverse_link.gz';link.symlink_to(r2)
        assert link.resolve()==r2 and link.read_bytes()==r2.read_bytes()
    print('SELF_TEST_PASSED',flush=True)


def process_sample(row):
    name=row['sample']
    if not name or any(c not in 'abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_-' for c in name):
        raise ValueError('Invalid sample identifier')
    folder=RUN/'results/samples'/name
    folder.mkdir(parents=True,exist_ok=False)
    outputs={k:str(folder/f'{name}.{k}.fastq.gz') for k in ['R1','R2','orphan_R1','orphan_R2']}
    first=clip_and_verify(row['outputs']['R1'],outputs['R1'])
    orphan=clip_and_verify(row['outputs']['orphan_R1'],outputs['orphan_R1'])
    if first['reads']!=row['passing_pairs'] or orphan['reads']!=row['orphan_read_counts']['orphan_R1']:
        raise ValueError(name+': corrected read count differs from source accounting')
    unchanged={}
    for key in ['R2','orphan_R2']:
        source=Path(row['outputs'][key]).resolve(strict=True)
        Path(outputs[key]).symlink_to(source)
        if Path(outputs[key]).resolve()!=source:raise ValueError('Reverse-file link mismatch')
        unchanged[key]=dict(source=str(source),output=outputs[key],method='same source file via symlink; no bytes rewritten')
    qc=folder/'post_fastqc';qc.mkdir()
    with (folder/'processing.log').open('w') as log:
        subprocess.run([str(ENV/'bin/python'),str(ROOT/'scripts/validate_fastq_pair.py'),
            '--sample',name,'--r1',outputs['R1'],'--r2',outputs['R2'],
            '--output',str(folder/f'{name}.corrected.validation.json')],
            check=True,stdout=log,stderr=subprocess.STDOUT)
        subprocess.run([str(ENV/'bin/fastqc'),'--threads','2','--outdir',str(qc),outputs['R1'],outputs['R2']],
            check=True,stdout=log,stderr=subprocess.STDOUT)
        # Orphan profiles are supplemental; do not run FastQC on an empty partition.
        for key in ['orphan_R1','orphan_R2']:
            if row['orphan_read_counts'][key]:
                subprocess.run([str(ENV/'bin/fastqc'),'--threads','1','--outdir',str(qc),outputs[key]],
                    check=True,stdout=log,stderr=subprocess.STDOUT)
    validation=json.loads((folder/f'{name}.corrected.validation.json').read_text())
    if validation['pairs']!=row['passing_pairs']:raise ValueError('Pair count changed')
    result=dict(sample=name,passing_pairs=row['passing_pairs'],orphan_read_counts=row['orphan_read_counts'],
        outputs=outputs,r1_exact_verification=first,orphan_r1_exact_verification=orphan,
        unchanged_reverse_files=unchanged,pair_validation=validation,
        additional_filtering=False,reverse_complement=False,read_renaming=False)
    (folder/'correction_receipt.json').write_text(json.dumps(result,indent=2)+'\n')
    return result


def main():
    p=argparse.ArgumentParser();p.add_argument('--self-test',action='store_true');args=p.parse_args()
    self_test()
    if args.self_test:return
    if int(os.environ.get('SLURM_CPUS_PER_TASK','0'))<8:raise RuntimeError('Requires 8-CPU compute allocation')
    source=ROOT/'runs/trimming_01/results/read_accounting.json'
    data=json.loads(source.read_text())
    if data['errors'] or len(data['samples'])!=12 or len({r['sample'] for r in data['samples']})!=12:
        raise RuntimeError('Source processing cohort incomplete')
    for row in data['samples']:
        for key in ['R1','R2','orphan_R1','orphan_R2']:
            expected=ROOT/'runs/trimming_01/results/samples'/row['sample']/f'{row["sample"]}.{key}.fastq.gz'
            if Path(row['outputs'][key])!=expected:raise ValueError('Unexpected source path')
    RUN.mkdir(parents=True,exist_ok=False)
    (RUN/'results/samples').mkdir(parents=True)
    (RUN/'source_read_accounting.json').write_text(source.read_text())
    results,errors=[],[]
    with ProcessPoolExecutor(max_workers=4) as pool:
        jobs={pool.submit(process_sample,row):row['sample'] for row in data['samples']}
        for job in as_completed(jobs):
            try:
                results.append(job.result());print('EXACT_CORRECTION_AND_QC',jobs[job],flush=True)
            except Exception as e:
                errors.append(dict(sample=jobs[job],error=str(e)));print('FAILED',jobs[job],str(e),flush=True)
    (RUN/'results/correction_accounting.json').write_text(json.dumps(dict(samples=results,errors=errors),indent=2)+'\n')
    if errors:raise RuntimeError('Correction incomplete; assembly must remain held')
    with (RUN/'multiqc.log').open('w') as log:
        subprocess.run([str(ENV/'bin/multiqc'),'--force','--cl-config','no_version_check: true',
            '--no-megaqc-upload',str(RUN/'results/samples'),'--outdir',str(RUN/'results/summary')],
            check=True,stdout=log,stderr=subprocess.STDOUT)
    (RUN/'completion.json').write_text(json.dumps(dict(status='complete_pending_manual_review',
        samples=12,paired_fragments=sum(r['passing_pairs'] for r in results),
        orphan_reads=sum(sum(r['orphan_read_counts'].values()) for r in results),
        job_id=os.environ['SLURM_JOB_ID'],assembly_release_authorized=False,
        operation='R1 and R1-derived orphans clipped 3 nt; reverse outputs point to unchanged original files'),indent=2)+'\n')
    print('CORRECTION_COMPLETE_REQUIRES_REVIEW',flush=True)


if __name__=='__main__':main()
