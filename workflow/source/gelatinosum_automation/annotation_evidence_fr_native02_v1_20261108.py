"""Native FR02 raw competitive homology evidence; no taxonomic selection or DEG."""
import argparse
import json
import math
import os
from pathlib import Path
import subprocess

from postassembly_qc_fr_native02_v1_20261108 import (
    ROOT, HISTORY, ANNOTATION_RUN as RUN, ASSESSMENT_BIN as BIN,
    digest, identity, read_bound, write, load_plan, verified_fasta, verified_archive, authorize_stage,
)

FORMAT_VALIDATION = ROOT / 'runs/annotation_evidence_01'
NR = Path('/data/datasets/community/diamond/nr.dmnd')
SWISS = Path('/data/datasets/community/blast_new/swissprot')
FORMAT_NAMES = ['reference_manifest.json', 'preflight_complete.json', 'nr_dbinfo.txt',
                'smoke_query.fa', 'nr_smoke.tsv']
COLUMNS = ['qseqid', 'sseqid', 'staxids', 'pident', 'length', 'qlen', 'slen',
           'qstart', 'qend', 'sstart', 'send', 'evalue', 'bitscore', 'stitle']


def reference_identity(path):
    value = identity(path)
    return dict(path=str(path), size=value['size'], mtime_ns=value['mtime_ns'], inode=value['inode'])


def reference_snapshot():
    snapshot = dict(nr=reference_identity(NR), swissprot={})
    for path in sorted(SWISS.parent.glob(SWISS.name + '.*')):
        suffix = path.name[len(SWISS.name):]
        if path.is_file() and suffix.startswith('.p'):
            snapshot['swissprot'][suffix] = reference_identity(path)
    if not {'.pin', '.phr', '.psq'}.issubset(snapshot['swissprot']):
        raise RuntimeError('Shared Swiss-Prot reference components are incomplete')
    snapshot['swissprot_metadata'] = json.loads(Path(str(SWISS) + '.pjs').read_text())
    return snapshot


def preflight():
    plan, plan_record = load_plan()
    fasta, assembly_receipt = verified_fasta(); verified_archive(plan)
    records = plan.get('reference_format_validation', {})
    if set(records) != set(FORMAT_NAMES):
        raise RuntimeError('Technical reference format evidence bindings are incomplete')
    validation = {}
    for name in FORMAT_NAMES:
        record = records[name]
        if record.get('path') != str(FORMAT_VALIDATION / name):
            raise RuntimeError('Technical reference format evidence path differs')
        read_bound(record); validation[name] = record
    previous = json.loads(read_bound(records['reference_manifest.json']))
    gate = json.loads(read_bound(records['preflight_complete.json']))
    if gate.get('status') != 'runtime_and_reference_format_validated_not_taxonomic_accuracy':
        raise RuntimeError('Prior technical reference format validation did not pass')
    expected_query = '>format_smoke\n' + 'ATGGCTGGTAAACTGGTT' * 20 + '\n'
    if read_bound(records['smoke_query.fa']).decode() != expected_query:
        raise RuntimeError('Format test does not use the fixed non-biological query')
    for line in read_bound(records['nr_smoke.tsv']).decode().splitlines():
        fields = line.split('\t')
        if len(fields) != 4 or fields[0] != 'format_smoke' or not math.isfinite(float(fields[3])):
            raise RuntimeError('Prior technical NR format-test output is malformed')
    evidence = reference_snapshot()
    if any(evidence[key] != previous[key] for key in ['nr', 'swissprot', 'swissprot_metadata']):
        raise RuntimeError('Shared references changed; separate format validation required')
    if reference_snapshot() != evidence:
        raise RuntimeError('Shared references changed during verification')
    evidence['database_warning'] = 'Shared NR build date is not a verified source release; databases overlap and are not independent confirmation. No project self-match exclusion yet.'
    RUN.mkdir(exist_ok=False)
    write(RUN / 'reference_manifest.json', evidence)
    write(RUN / 'reference_validation_reuse.json', dict(
        status='unchanged_shared_reference_format_validation_reused', sources=validation,
        scope='Technical reference format only; no biological analysis outputs reused',
        repeated_NR_smoke_search=False, reference_identity_fields=['path', 'size', 'mtime_ns', 'inode']))
    write(RUN / 'preflight_complete.json', dict(status='runtime_and_reference_format_validated_not_taxonomic_accuracy',
        validation_method='Complete identity match to source-bound prior technical reference-format validation',
        reference_manifest_sha256=digest(RUN / 'reference_manifest.json'),
        assembly_sha256=assembly_receipt['sha256'], verification=assembly_receipt['verification'], downstream_plan=plan_record))


def check_references(assembly_receipt=None):
    if assembly_receipt is None:
        _, assembly_receipt = verified_fasta()
    gate = json.loads((RUN / 'preflight_complete.json').read_text())
    if (gate.get('status') != 'runtime_and_reference_format_validated_not_taxonomic_accuracy'
            or gate.get('reference_manifest_sha256') != digest(RUN / 'reference_manifest.json')
            or gate.get('assembly_sha256') != assembly_receipt['sha256']
            or gate.get('verification') != assembly_receipt['verification']
            or gate.get('downstream_plan') != assembly_receipt['downstream_plan']):
        raise RuntimeError('Annotation preflight does not belong to this exact plan/assembly')
    reference = json.loads((RUN / 'reference_manifest.json').read_text())
    current = reference_snapshot()
    if any(reference[key] != current[key] for key in ['nr', 'swissprot', 'swissprot_metadata']):
        raise RuntimeError('Shared references changed; review before restarting')
    return assembly_receipt


def split():
    check_references(); verified_archive()
    fasta, assembly_receipt = verified_fasta()
    folder = RUN / 'chunks'; folder.mkdir(exist_ok=False)
    handles = [(folder / f'chunk_{index:02}.fa').open('w') for index in range(32)]
    totals = [0] * 32; counts = [0] * 32; current = -1
    try:
        with fasta.open() as handle:
            for line in handle:
                if line.startswith('>'):
                    current = min(range(32), key=lambda index: totals[index]); counts[current] += 1
                if current < 0:
                    raise RuntimeError('Invalid FASTA')
                handles[current].write(line)
                if not line.startswith('>'):
                    totals[current] += len(line.strip())
    finally:
        for handle in handles:
            handle.close()
    if any(value < 1 for value in counts) or sum(counts) != assembly_receipt['transcripts'] or sum(totals) != assembly_receipt['total_bases']:
        raise RuntimeError('Annotation chunk accounting does not reconstruct the verified FASTA')
    records = [dict(task=index, path=str(folder / f'chunk_{index:02}.fa'),
                    sha256=digest(folder / f'chunk_{index:02}.fa'), transcripts=counts[index], bases=totals[index])
               for index in range(32)]
    write(RUN / 'chunks.json', dict(assembly_sha256=assembly_receipt['sha256'], fasta=str(fasta),
        resolved_library_type='FR', bases=totals, chunks=32, records=records,
        verification=assembly_receipt['verification'], downstream_plan=assembly_receipt['downstream_plan']))


def checked_chunk(task, receipt=None):
    if type(task) is not int or not 0 <= task < 32:
        raise RuntimeError('Annotation task must identify one of32 chunks')
    if receipt is None:
        _, receipt = verified_fasta()
    chunks = json.loads((RUN / 'chunks.json').read_text())
    if (chunks.get('assembly_sha256') != receipt['sha256'] or chunks.get('chunks') != 32
            or chunks.get('resolved_library_type') != 'FR'
            or chunks.get('verification') != receipt['verification']
            or chunks.get('downstream_plan') != receipt['downstream_plan']):
        raise RuntimeError('Annotation chunks target a different assembly or plan')
    records = chunks.get('records', [])
    if len(records) != 32 or [item.get('task') for item in records] != list(range(32)):
        raise RuntimeError('Chunk manifest incomplete or duplicate')
    record = records[task]; query = RUN / 'chunks' / f'chunk_{task:02}.fa'
    if record.get('path') != str(query) or not query.stat().st_size or digest(query) != record.get('sha256'):
        raise RuntimeError('Annotation query chunk identity differs')
    return query, record, receipt


def search_command(kind, query, folder):
    if kind == 'nr':
        return [str(BIN / 'diamond'), 'blastx', '--query', str(query), '--db', str(NR),
          '--out', str(folder / 'hits.tsv'), '--very-sensitive', '--threads', os.environ['SLURM_CPUS_PER_TASK'],
          '--block-size', '0.5', '--index-chunks', '8', '--top', '10', '--max-hsps', '3',
          '--evalue', '1e-5', '--outfmt', '6', *COLUMNS]
    if kind == 'swissprot':
        return [str(BIN / 'blastx'), '-query', str(query), '-db', str(SWISS), '-out', str(folder / 'hits.tsv'),
          '-num_threads', os.environ['SLURM_CPUS_PER_TASK'], '-evalue', '1e-5', '-max_target_seqs', '50',
          '-max_hsps', '3', '-outfmt', '6 ' + ' '.join(COLUMNS)]
    raise ValueError(kind)


def validate_hits(path, query):
    names = set()
    with query.open() as handle:
        for line in handle:
            if line.startswith('>'):
                fields = line[1:].split()
                if not fields or fields[0] in names:
                    raise RuntimeError('Malformed or duplicate query ID')
                names.add(fields[0])
    count = 0
    with path.open() as handle:
        for line in handle:
            fields = line.rstrip('\n').split('\t')
            if len(fields) != len(COLUMNS) or fields[0] not in names or not fields[1]:
                raise RuntimeError('Annotation hit fields/query identity malformed')
            values = [float(fields[index]) for index in range(3, 13)]
            if any(not math.isfinite(value) or value < 0 for value in values) or values[0] > 100:
                raise RuntimeError('Annotation hit numeric values malformed')
            count += 1
    return count


def search(kind, task):
    if kind not in ['nr', 'swissprot']:
        raise ValueError(kind)
    receipt = check_references(); verified_archive()
    query, query_record, receipt = checked_chunk(task, receipt)
    folder = RUN / kind / f'chunk_{task:02}'; folder.mkdir(parents=True, exist_ok=False)
    command = search_command(kind, query, folder)
    write(folder / 'command.json', dict(argv=command, columns=COLUMNS,
        purpose='Homology evidence only; no final origin assignment or filtering',
        limitation='NR: near-best score window 10%; Swiss-Prot: capped50 subjects; search reporting is not exhaustive'))
    with (folder / 'search.log').open('w') as log:
        subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
    check_references(receipt); checked_chunk(task, receipt)
    hits = folder / 'hits.tsv'; count = validate_hits(hits, query)
    write(folder / 'completion.json', dict(status='complete_pending_annotation_review', task=task, database=kind,
        assembly_sha256=receipt['sha256'], query=query_record, verification=receipt['verification'],
        downstream_plan=receipt['downstream_plan'], hits=dict(path=str(hits), sha256=digest(hits), rows=count)))


def summarize():
    assembly_receipt = check_references(); verified_archive(); results = []
    for kind in ['nr', 'swissprot']:
        for task in range(32):
            query, query_record, receipt = checked_chunk(task, assembly_receipt)
            folder = RUN / kind / f'chunk_{task:02}'
            completed = json.loads((folder / 'completion.json').read_text())
            if (completed.get('status') != 'complete_pending_annotation_review'
                    or completed.get('task') != task or completed.get('database') != kind
                    or completed.get('assembly_sha256') != receipt['sha256']
                    or completed.get('query') != query_record
                    or completed.get('verification') != receipt['verification']
                    or completed.get('downstream_plan') != receipt['downstream_plan']):
                raise RuntimeError('Annotation task completion targets another chunk, assembly or plan')
            hits = folder / 'hits.tsv'
            if completed.get('hits') != dict(path=str(hits), sha256=digest(hits), rows=validate_hits(hits, query)):
                raise RuntimeError('Annotation hit output changed')
            results.append(completed)
    write(RUN / 'completion.json', dict(status='searches_complete_pending_taxonomic_review',
        assembly_sha256=assembly_receipt['sha256'], verification=assembly_receipt['verification'],
        downstream_plan=assembly_receipt['downstream_plan'], tasks=results,
        full_component_output_audit=False, verification_limitations=assembly_receipt['verification_limitations'],
        no_hit_policy='Unresolved; never automatically non-target',
        next='Inspect database coverage and self matches; calibrate competitive taxonomic rules; targeted nucleotide follow-up',
        taxonomy_filtering_performed=False, expression_testing_performed=False))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('stage', choices=['preflight', 'split', 'search', 'summarize'])
    parser.add_argument('kind', nargs='?', choices=['nr', 'swissprot'])
    parser.add_argument('task', nargs='?', type=int)
    args = parser.parse_args()
    if args.stage == 'search':
        if os.environ.get('SLURM_ARRAY_TASK_ID') != str(args.task):
            raise RuntimeError('Annotation task differs from actual array allocation')
        authorize_stage('nr_pilot' if args.kind == 'nr' and args.task == 0
                        else 'nr_array' if args.kind == 'nr' else 'swissprot_array')
        search(args.kind, args.task)
    else:
        if args.kind is not None or args.task is not None:
            raise RuntimeError('Unexpected search arguments')
        authorize_stage(dict(preflight='annotation_preflight', split='annotation_split',
                             summarize='annotation_summary')[args.stage])
        globals()[args.stage]()


if __name__ == '__main__':
    main()
