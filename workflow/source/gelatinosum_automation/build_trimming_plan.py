"""Summarize completed raw QC and produce a gated trimming decision record."""
import argparse
import csv
import json
import zipfile
from pathlib import Path


def fastqc_metrics(path):
    with zipfile.ZipFile(path) as archive:
        content = archive.read(next(n for n in archive.namelist() if n.endswith('/fastqc_data.txt'))).decode()
    modules = {}
    for block in content.split('>>')[1:]:
        if block.startswith('END_MODULE'):
            continue
        lines = block.strip().splitlines()
        if lines:
            name, status = lines[0].split('\t')
            modules[name] = dict(status=status, rows=[r.split('\t') for r in lines[1:] if not r.startswith('#')])
    basic = dict(modules['Basic Statistics']['rows'])
    quality = modules['Per base sequence quality']['rows']
    adapters = modules.get('Adapter Content', {}).get('rows', [])
    over = modules.get('Overrepresented sequences', {}).get('rows', [])
    return dict(filename=basic['Filename'], reads=int(basic['Total Sequences']),
                lengths=basic['Sequence length'], gc_percent=float(basic['%GC']),
                terminal_quality=quality[-3:],
                terminal_quality_signal=any(float(r[1]) < 25 or float(r[3]) < 20 for r in quality[-3:]),
                tested_adapter_max_percent=max([float(x) for r in adapters for x in r[1:]] or [0]),
                overrepresented=over,
                module_status={k:v['status'] for k,v in modules.items()})


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--root', required=True)
    parser.add_argument('--settings', required=True)
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    root, output = Path(args.root), Path(args.output)
    if output.exists():
        raise FileExistsError(output)
    settings = json.loads(Path(args.settings).read_text())
    raw = root / 'runs/raw_qc_slurm_01'
    blockers, decisions = [], []
    complete = raw / 'completion.json'
    if not complete.exists() or json.loads(complete.read_text()).get('status') != 'complete':
        blockers.append('Raw QC is not complete; do not trim from partial QC evidence.')
    if not (settings.get('delivery_processing_resolved') or settings.get('preprocessing_uncertainty_accepted')):
        blockers.append('Require confirmed preprocessing or an explicitly documented uncertainty decision.')
    clip = settings.get('front_clip_r1')
    if clip not in (0, 3) or not settings.get('clipping_rationale'):
        blockers.append('Require documented once-only R1 clipping decision: 0 or 3 bases.')
    if not settings.get('raw_qc_reviewed'):
        blockers.append('Combined raw QC review has not been recorded.')
    with (root / 'metadata/samples_fresh.csv').open() as handle:
        samples = list(csv.DictReader(handle))
    if len(samples) != 12 or len({r['sample_id'] for r in samples}) != 12:
        raise ValueError('Expected 12 unique samples')
    for sample in samples:
        name = sample['sample_id']
        folder = raw / 'results/samples' / name
        receipt = folder / f'{name}.validation.json'
        zips = list(folder.glob('*_fastqc.zip'))
        if not receipt.exists() or len(zips) != 2:
            blockers.append(f'{name}: missing validation or two FastQC archives')
            continue
        validation = json.loads(receipt.read_text())
        if validation.get('status') != 'valid':
            blockers.append(f'{name}: pair validation not valid')
        metrics = [fastqc_metrics(p) for p in sorted(zips)]
        for metric in metrics:
            if metric['reads'] != validation['pairs']:
                blockers.append(f'{name}: FastQC read count differs from validation')
        if {m['filename'] for m in metrics} != {Path(sample[c]).name for c in ('read1','read2')}:
            blockers.append(f'{name}: FastQC filenames do not match original inputs')
        decisions.append(dict(sample=name, read1=sample['read1'], read2=sample['read2'],
                              raw_pairs=validation['pairs'], metrics=metrics))
    # Cohort-wide rule avoids giving conditions different processing policies.
    quality_trim = any(m['terminal_quality_signal'] for d in decisions for m in d['metrics'])
    plan = dict(status='blocked' if blockers else 'ready', blockers=blockers,
                settings=settings, policy_version='0.3.0',
                quality_tail_enabled=quality_trim,
                quality_rule='If any sample has mean Q<25 or lower-quartile Q<20 in any of the last three FastQC bins, enable four-base-window Q20 terminal trimming for all samples; otherwise no quality-tail trimming.',
                fastp=dict(front_clip_r1=clip, front_clip_r2=0, detect_adapter_for_pe=True,
                           length_required=35, qualified_quality_phred=15,
                           unqualified_percent_limit=40, n_base_limit=5,
                           disable_trim_poly_g=True, cut_tail_window_size=4, cut_tail_mean_quality=20),
                review_triggers=dict(paired_fragment_retention_below=0.90,
                                     post_fastqc_tested_adapter_percent_above=1.0),
                decisions=decisions)
    output.write_text(json.dumps(plan, indent=2)+'\n')
    print(json.dumps(dict(status=plan['status'], samples=len(decisions), blockers=blockers), indent=2))


if __name__ == '__main__':
    main()
