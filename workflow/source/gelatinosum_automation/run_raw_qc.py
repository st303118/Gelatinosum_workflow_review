"""One-allocation Slurm implementation of full-pair validation and raw QC."""
import csv
import json
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

root = Path('/scratch/stiwar30/Gelatinosum_RNASeq_fresh_20261028')
run = root / 'runs/raw_qc_slurm_01'
prefix = root / 'envs/qc-20261028'
validator = root / 'scripts/validate_fastq_pair.py'


def process_sample(row):
    name = row['sample_id']
    if not name or any(c not in 'abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_-' for c in name):
        raise ValueError('Invalid sample identifier')
    dest = run / 'results/samples' / name
    dest.mkdir(parents=True, exist_ok=False)
    receipt = dest / f'{name}.validation.json'
    with (dest / 'processing.log').open('w') as log:
        subprocess.run([str(prefix / 'bin/python'), str(validator), '--sample', name,
                        '--r1', row['read1'], '--r2', row['read2'],
                        '--output', str(receipt)], check=True, stdout=log, stderr=subprocess.STDOUT)
        subprocess.run([str(prefix / 'bin/fastqc'), '--threads', '2', '--outdir', str(dest),
                        row['read1'], row['read2']], check=True, stdout=log, stderr=subprocess.STDOUT)
    return json.loads(receipt.read_text())


def main():
    if int(os.environ.get('SLURM_CPUS_PER_TASK', '0')) < 8:
        raise RuntimeError('Requires a Slurm allocation of at least 8 CPUs')
    staging = json.loads((root / 'metadata/staging_receipt.json').read_text())
    if staging['status'] != 'complete' or staging['file_count'] != 24:
        raise RuntimeError('Raw staging receipt is incomplete')
    with (root / 'metadata/samples_fresh.csv').open() as handle:
        samples = list(csv.DictReader(handle))
    if len(samples) != 12 or len({row['sample_id'] for row in samples}) != 12:
        raise RuntimeError('Expected 12 unique paired samples')
    for row in samples:
        for column in ('read1', 'read2'):
            path = Path(row[column])
            if path.parent != root / '00_raw' or not path.is_file():
                raise RuntimeError(f'Unexpected raw input: {path}')
    run.mkdir(parents=True, exist_ok=False)
    (run / 'results/samples').mkdir(parents=True)
    (run / 'samples_fresh.csv').write_text((root / 'metadata/samples_fresh.csv').read_text())
    results, errors = [], []
    with ThreadPoolExecutor(max_workers=4) as pool:
        jobs = {pool.submit(process_sample, row): row['sample_id'] for row in samples}
        for job in as_completed(jobs):
            name = jobs[job]
            try:
                results.append(job.result())
                print(f'VALIDATED_AND_QC {name}', flush=True)
            except Exception as error:
                errors.append({'sample': name, 'error': str(error)})
                print(f'FAILED {name}: {error}', file=sys.stderr, flush=True)
    (run / 'validation_summary.json').write_text(json.dumps(dict(samples=results, errors=errors), indent=2)+'\n')
    if errors:
        raise RuntimeError('Incomplete QC; inspect sample logs. No combined success report produced.')
    summary = run / 'results/summary'
    with (run / 'multiqc.log').open('w') as log:
        subprocess.run([str(prefix / 'bin/multiqc'), '--force', '--cl-config',
                        'no_version_check: true', '--no-megaqc-upload',
                        str(run / 'results/samples'), '--outdir', str(summary)],
                       check=True, stdout=log, stderr=subprocess.STDOUT)
    (run / 'completion.json').write_text(json.dumps(dict(status='complete', samples=12,
        pairs=sum(r['pairs'] for r in results), slurm_job_id=os.environ['SLURM_JOB_ID']), indent=2)+'\n')
    print('RAW_QC_COMPLETE', flush=True)


if __name__ == '__main__':
    main()
