"""Execute a reviewed trimming plan under Slurm; retain pairs, orphans and rejects."""
import argparse
import gzip
import json
import os
import subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

from Bio.SeqIO.QualityIO import FastqGeneralIterator

from build_trimming_plan import fastqc_metrics

ROOT = Path('/scratch/stiwar30/Gelatinosum_RNASeq_fresh_20261028')
ENV = ROOT / 'envs/qc-20261028'


def process_sample(row, plan, run):
    name = row['sample']
    if not name or any(c not in 'abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_-' for c in name):
        raise ValueError('Invalid sample identifier')
    dest = run / 'results/samples' / name
    dest.mkdir(parents=True, exist_ok=False)
    outputs = {key:dest / f'{name}.{key}.fastq.gz' for key in ('R1','R2','orphan_R1','orphan_R2','failed')}
    command = [str(ENV/'bin/fastp'), '--in1', row['read1'], '--in2', row['read2'],
               '--out1', str(outputs['R1']), '--out2', str(outputs['R2']),
               '--unpaired1', str(outputs['orphan_R1']), '--unpaired2', str(outputs['orphan_R2']),
               '--failed_out', str(outputs['failed']), '--html', str(dest/f'{name}.fastp.html'),
               '--json', str(dest/f'{name}.fastp.json'), '--thread', '4',
               '--dont_overwrite', '--detect_adapter_for_pe', '--disable_trim_poly_g',
               '--trim_front1', str(plan['fastp']['front_clip_r1']), '--trim_front2','0',
               '--length_required','35', '--qualified_quality_phred','15',
               '--unqualified_percent_limit','40', '--n_base_limit','5']
    if plan['quality_tail_enabled']:
        command += ['--cut_tail','--cut_tail_window_size','4','--cut_tail_mean_quality','20']
    (dest/'fastp_command.json').write_text(json.dumps(command,indent=2)+'\n')
    qc = dest/'post_fastqc'
    qc.mkdir()
    with (dest/'processing.log').open('w') as log:
        subprocess.run(command,check=True,stdout=log,stderr=subprocess.STDOUT)
        subprocess.run([str(ENV/'bin/python'),str(ROOT/'scripts/validate_fastq_pair.py'),
                        '--sample',name,'--r1',str(outputs['R1']),'--r2',str(outputs['R2']),
                        '--output',str(dest/f'{name}.processed.validation.json')],
                       check=True,stdout=log,stderr=subprocess.STDOUT)
        subprocess.run([str(ENV/'bin/fastqc'),'--threads','2','--outdir',str(qc),
                        str(outputs['R1']),str(outputs['R2'])],check=True,stdout=log,stderr=subprocess.STDOUT)
    validation=json.loads((dest/f'{name}.processed.validation.json').read_text())
    orphan_counts={}
    for key in ('orphan_R1','orphan_R2'):
        path=outputs[key]
        if path.exists() and path.stat().st_size:
            with gzip.open(path,'rt',encoding='ascii') as handle:
                orphan_counts[key]=sum(1 for _ in FastqGeneralIterator(handle))
        else:
            orphan_counts[key]=0
    report=json.loads((dest/f'{name}.fastp.json').read_text())
    input_reads=report['summary']['before_filtering']['total_reads']
    if input_reads != 2*row['raw_pairs']:
        raise ValueError(f'{name}: fastp input count differs from raw validation')
    retained=validation['pairs']/row['raw_pairs']
    flags=[]
    if retained < plan['review_triggers']['paired_fragment_retention_below']:
        flags.append('Paired-fragment retention below 90%; review, do not automatically exclude sample.')
    metrics=[fastqc_metrics(p) for p in qc.glob('*_fastqc.zip')]
    if len(metrics)!=2 or any(m['reads']!=validation['pairs'] for m in metrics):
        raise ValueError(f'{name}: incomplete or inconsistent post-FastQC')
    if any(m['tested_adapter_max_percent']>plan['review_triggers']['post_fastqc_tested_adapter_percent_above'] for m in metrics):
        flags.append('Residual tested adapter signal exceeds 1%; review before assembly.')
    return dict(sample=name,raw_pairs=row['raw_pairs'],passing_pairs=validation['pairs'],
                paired_fragment_retention=retained,orphan_read_counts=orphan_counts,flags=flags,post_qc=metrics,
                fastp_summary=report['summary'],fastp_filtering=report['filtering_result'],
                outputs={k:str(v) for k,v in outputs.items()})


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--plan',required=True)
    parser.add_argument('--run-dir',required=True)
    args=parser.parse_args()
    if int(os.environ.get('SLURM_CPUS_PER_TASK','0'))<8:
        raise RuntimeError('Requires an 8-CPU Slurm allocation')
    plan_path=Path(args.plan)
    plan=json.loads(plan_path.read_text())
    if plan['status']!='ready' or len(plan['decisions'])!=12:
        raise RuntimeError('Trimming plan is blocked or incomplete')
    run=Path(args.run_dir)
    if run.parent != ROOT/'runs':
        raise ValueError('Run must be a new directory under project runs')
    run.mkdir(parents=True,exist_ok=False)
    (run/'results/samples').mkdir(parents=True)
    (run/'trimming_plan.json').write_text(plan_path.read_text())
    results,errors=[],[]
    with ThreadPoolExecutor(max_workers=2) as pool:
        jobs={pool.submit(process_sample,row,plan,run):row['sample'] for row in plan['decisions']}
        for job in as_completed(jobs):
            try:
                results.append(job.result())
                print('TRIMMED_AND_QC',jobs[job],flush=True)
            except Exception as error:
                errors.append(dict(sample=jobs[job],error=str(error)))
    (run/'results/read_accounting.json').write_text(json.dumps(dict(samples=results,errors=errors),indent=2)+'\n')
    if errors:
        raise RuntimeError('Some samples failed; no successful cohort completion claimed')
    with (run/'multiqc.log').open('w') as log:
        subprocess.run([str(ENV/'bin/multiqc'),'--force','--cl-config','no_version_check: true',
                        '--no-megaqc-upload',str(run/'results/samples'),'--outdir',str(run/'results/summary')],
                       check=True,stdout=log,stderr=subprocess.STDOUT)
    status='needs_review' if any(r['flags'] for r in results) else 'complete_pending_cohort_review'
    (run/'completion.json').write_text(json.dumps(dict(status=status,samples=12,
        slurm_job_id=os.environ['SLURM_JOB_ID'],assembly_authorized=False),indent=2)+'\n')
    print(status,flush=True)


if __name__=='__main__':
    main()
