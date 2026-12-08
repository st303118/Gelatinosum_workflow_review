"""Source-bound native FR02 diagnostic QC; no expression or taxonomic selection.

The final verification and compact archive are prerequisites. Native post-ST
transcripts need positive lengths; the unchanged RAW harvest minimum was 200.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import stat
import subprocess

ROOT = Path('/scratch/stiwar30/Gelatinosum_RNASeq_fresh_20261028')
HISTORY = Path('/home/stiwar30/Gelatinosum_RNASeq_archive_20261029/history/native_fr02_completion_20261108')
ASSEMBLY = ROOT / 'runs/trinity_fr_native_02'
RUN = ROOT / 'runs/assembly_qc_fr_native_02'
ANNOTATION_RUN = ROOT / 'runs/annotation_evidence_fr_native_02'
ARCHIVE = HISTORY / 'archive'
SOURCE_DIR = HISTORY / 'scripts'
BIN = ROOT / 'envs/trinity-2.15.2/bin'
ASSESSMENT_BIN = ROOT / 'envs/assessment-20261029/bin'
CORRECTION = ROOT / 'runs/smartclip_01/results/correction_accounting.json'
CORRECTION_SHA256 = '89dc7b331c756ff1a3bfdf2b3f5fe73b3ff613f4be4a57c9dd24ba15f6371463'
METHOD_SOURCES = {
    'postassembly_qc_fr.py': 'd999748d563f60d3c6e8d1017ef86d618efc7360bbb1803a31017bb7f0ce2572',
    'annotation_evidence_fr.py': '8317a7de497463156a0032660ede54cf9f430493fe86ef69bf501afd27ed5cde',
}
SAMPLES = ['H1', 'H2', 'H7', 'H8', 'L2', 'L3', 'L7', 'L8', 'M2', 'M6', 'M7', 'M8']
PROOF_CHECKS = ['exact_unique_command_coverage', 'sampled_component_aggregate',
                'aggregate_component_ids_requested',
                'exact_native_salmon_selection', 'source_launch_input_smoke_cleanup_bundle',
                'terminal_native_zero']
SOURCE_NAMES = ['postassembly_qc_fr_native02_v1_20261108.py',
                'annotation_evidence_fr_native02_v1_20261108.py'] + [
    name + '_native02_v1_20261108.sbatch' for name in [
        'index_assembly_fr', 'align_assembly_fr', 'busco_assembly_fr',
        'summarize_assembly_fr', 'annotation_preflight_fr', 'annotation_split_fr',
        'annotation_nr_fr', 'annotation_swissprot_fr', 'annotation_summary_fr']]


def identity(path):
    value = Path(path).stat()
    return dict(inode=value.st_ino, size=value.st_size,
                mtime_ns=value.st_mtime_ns, mode=value.st_mode)


def canonical(path, regular=True):
    path = Path(path)
    if not path.is_absolute() or '..' in path.parts:
        raise RuntimeError('Noncanonical evidence path')
    for part in (path, *path.parents):
        if part.is_symlink():
            raise RuntimeError('Symlink evidence path')
    if regular and not stat.S_ISREG(path.lstat().st_mode):
        raise RuntimeError('Evidence is not a regular file')
    return path


def digest(path):
    path = canonical(path)
    before = identity(path)
    value = hashlib.sha256()
    descriptor = os.open(path, os.O_RDONLY | os.O_NOFOLLOW)
    with os.fdopen(descriptor, 'rb') as handle:
        opened = os.fstat(handle.fileno())
        if dict(inode=opened.st_ino, size=opened.st_size,
                mtime_ns=opened.st_mtime_ns, mode=opened.st_mode) != before:
            raise RuntimeError('Evidence changed while opening')
        for block in iter(lambda: handle.read(8 * 1024**2), b''):
            value.update(block)
        after = os.fstat(handle.fileno())
    if before != identity(path) or before != dict(inode=after.st_ino, size=after.st_size,
                                                mtime_ns=after.st_mtime_ns, mode=after.st_mode):
        raise RuntimeError('Evidence changed while hashing')
    return value.hexdigest()


def read_bound(record):
    if (not isinstance(record, dict) or not isinstance(record.get('path'), str)
            or not re.fullmatch(r'[0-9a-f]{64}', record.get('sha256', ''))):
        raise RuntimeError('Missing exact evidence path/checksum')
    path = canonical(record['path'])
    before = identity(path)
    if before['size'] > 64 * 1024**2:
        raise RuntimeError('Oversized metadata evidence')
    descriptor = os.open(path, os.O_RDONLY | os.O_NOFOLLOW)
    with os.fdopen(descriptor, 'rb') as handle:
        opened = os.fstat(handle.fileno())
        raw = handle.read(64 * 1024**2 + 1)
        closed = os.fstat(handle.fileno())
    observed = [dict(inode=item.st_ino, size=item.st_size, mtime_ns=item.st_mtime_ns,
                     mode=item.st_mode) for item in [opened, closed]]
    if (any(value != before for value in observed) or before != identity(path) or len(raw) != before['size']
            or hashlib.sha256(raw).hexdigest() != record['sha256']):
        raise RuntimeError('Metadata identity/checksum differs')
    return raw


def write(path, value):
    path = Path(path)
    canonical(path.parent, regular=False)
    raw = (json.dumps(value, indent=2) + '\n').encode()
    descriptor = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NOFOLLOW, 0o600)
    with os.fdopen(descriptor, 'wb') as handle:
        handle.write(raw)
        handle.flush()
        os.fsync(handle.fileno())


def load_plan():
    record = dict(path=os.environ.get('NATIVE02_DOWNSTREAM_PLAN', ''),
                  sha256=os.environ.get('NATIVE02_DOWNSTREAM_PLAN_SHA256', ''))
    plan = json.loads(read_bound(record))
    expected = dict(schema='native_fr02_downstream_plan_v1', project_root=str(ROOT),
                    assembly_run=str(ASSEMBLY), qc_run=str(RUN),
                    annotation_run=str(ANNOTATION_RUN),
                    source_dir=str(SOURCE_DIR), expected_initial_job='488491')
    if any(plan.get(key) != value for key, value in expected.items()):
        raise RuntimeError('Downstream plan targets another run, method or namespace')
    archive = plan.get('archive', {})
    if (not isinstance(archive, dict) or archive.get('path') != str(ARCHIVE)
            or archive.get('bundle_name') != 'native_fr02_preserved_bundle.tar.gz'):
        raise RuntimeError('Downstream archive namespace differs')
    if not Path(record['path']).is_relative_to(HISTORY):
        raise RuntimeError('Downstream plan is outside new native02 history')
    source_records = plan.get('sources')
    if not isinstance(source_records, list) or not source_records:
        raise RuntimeError('Downstream plan has no source bindings')
    paths = [item.get('path') for item in source_records]
    if (len(paths) != len(set(paths)) or str(Path(__file__).resolve()) not in paths
            or not {str(SOURCE_DIR / name) for name in SOURCE_NAMES}.issubset(paths)):
        raise RuntimeError('Source bindings are duplicate or omit the loaded QC module')
    for item in source_records:
        if not Path(item.get('path', '')).is_relative_to(SOURCE_DIR):
            raise RuntimeError('New source escapes its frozen namespace')
        read_bound(item)
    originals = plan.get('original_method_sources', {})
    if set(originals) != set(METHOD_SOURCES):
        raise RuntimeError('Original scientific method source bindings are incomplete')
    for name, expected_sha in METHOD_SOURCES.items():
        if originals[name].get('sha256') != expected_sha:
            raise RuntimeError('Original scientific method source hash differs')
        read_bound(originals[name])
    correction = plan.get('correction_accounting', {})
    if correction != dict(path=str(CORRECTION), sha256=CORRECTION_SHA256):
        raise RuntimeError('Corrected full-library accounting differs')
    read_bound(correction)
    runtime = plan.get('runtime_validation', {})
    if runtime.get('path') != str(ROOT / 'metadata/assessment_runtime_validated.txt'):
        raise RuntimeError('Assessment runtime validation path differs')
    read_bound(runtime)
    required_tools = {str(BIN / name) for name in ['bowtie2-build', 'bowtie2', 'samtools']}
    required_tools.update(str(ASSESSMENT_BIN / name) for name in ['busco', 'diamond', 'blastx'])
    tools = plan.get('runtime_tools', [])
    if {item.get('path') for item in tools} != required_tools or len(tools) != len(required_tools):
        raise RuntimeError('Runtime tool identity set differs')
    for item in tools:
        path = Path(item['path']); resolved = path.resolve(strict=True)
        if (item.get('resolved', str(path)) != str(resolved)
                or digest(resolved) != item.get('sha256')):
            raise RuntimeError('Runtime executable checksum differs')
    return plan, record


def checked_fasta_record(value, expected_path):
    if not isinstance(value, dict) or value.get('path') != str(expected_path):
        raise RuntimeError('Unexpected verified FASTA path')
    if (type(value.get('transcripts')) is not int or value['transcripts'] < 1
            or type(value.get('total_bases')) is not int or value['total_bases'] < 1
            or type(value.get('min_length')) is not int or value['min_length'] < 1
            or type(value.get('max_length')) is not int or value['max_length'] < value['min_length']):
        raise RuntimeError('Missing positive native FASTA accounting')
    path = canonical(expected_path)
    expected_identity = value.get('identity', {})
    current_identity = identity(path)
    if (any(expected_identity.get(key) != observed for key, observed in current_identity.items())
            or ('path' in expected_identity and expected_identity['path'] != str(path))
            or digest(path) != value.get('sha256')
            or not value['min_length'] * value['transcripts'] <= value['total_bases']
                   <= value['max_length'] * value['transcripts']):
        raise RuntimeError('Verified FASTA identity/checksum differs')
    return path


def verification(plan):
    record = plan.get('final_verification', {})
    proof = json.loads(read_bound(record))
    method = dict(library_type='FR', native_default_salmon=True,
                  native_component_cleanup=True, raw_harvest_minimum=200,
                  positive_post_ST_minimum=1)
    if (proof.get('schema') != 'native_fr02_final_verification_v1'
            or proof.get('status') != 'passed' or proof.get('job_id') != '488491'
            or proof.get('run') != str(ASSEMBLY) or proof.get('output') != str(ASSEMBLY / 'trinity_out')
            or any((proof.get('method', {}).get(key) is not value if type(value) is bool
                    else proof.get('method', {}).get(key) != value) for key, value in method.items())
            or any(proof.get('checks', {}).get(key) is not True for key in PROOF_CHECKS)
            or proof.get('full_component_output_audit') is not False
            or proof.get('checks', {}).get('exact_component_aggregate') is True
            or not isinstance(proof.get('limitations'), list) or not proof['limitations']
            or not all(isinstance(item, str) and item for item in proof['limitations'])):
        raise RuntimeError('Native02 final verification is absent, failed or incomplete')
    for name in ['plan', 'verifier']:
        read_bound(proof.get(name, {}))
    if plan.get('final') != proof.get('final') or plan.get('unfiltered') != proof.get('unfiltered'):
        raise RuntimeError('Downstream plan does not bind exact verified FASTA records')
    checked_fasta_record(proof['final'], ASSEMBLY / 'trinity_out.Trinity.fasta')
    checked_fasta_record(proof['unfiltered'], ASSEMBLY / 'trinity_out/Trinity.tmp.fasta')
    return proof


def verified_fasta():
    plan, plan_record = load_plan()
    proof = verification(plan)
    value = dict(proof['final'], resolved_library_type='FR',
                 verification=plan['final_verification'], downstream_plan=plan_record,
                 full_component_output_audit=False, verification_limitations=proof['limitations'])
    return Path(value['path']), value


def verified_archive(plan=None):
    current_plan, plan_record = load_plan()
    if plan is not None and plan != current_plan:
        raise RuntimeError('Caller supplied an unbound downstream plan')
    plan = current_plan
    proof = verification(plan)
    path = ARCHIVE / 'completion.json'
    raw = read_bound(dict(path=str(path), sha256=digest(path)))
    receipt = json.loads(raw)
    if (receipt.get('schema') != 'native_fr02_archive_v1' or receipt.get('status') != 'passed'
            or receipt.get('source_version') != 2
            or receipt.get('verification') != plan['final_verification']
            or receipt.get('downstream_plan') != plan_record
            or receipt.get('final') != proof['final'] or receipt.get('unfiltered') != proof['unfiltered']):
        raise RuntimeError('New archive does not bind the verified native02 outputs')
    ledger, ledger_record = execution_ledger(plan_record)
    if receipt.get('execution') != dict(job_id=ledger.get('jobs', {}).get('archive'), ledger=ledger_record):
        raise RuntimeError('Archive was not produced by the exact registered allocation/ledger')
    bundle = receipt.get('archive_bundle', {})
    bundle_path = ARCHIVE / plan['archive']['bundle_name']
    manifest_path = ARCHIVE / 'members_manifest.json'
    if (bundle.get('path') != str(bundle_path) or bundle.get('size') != bundle_path.stat().st_size
            or bundle.get('sha256') != digest(bundle_path)
            or bundle.get('members_manifest_path') != str(manifest_path)
            or bundle.get('members_manifest_sha256') != digest(manifest_path)):
        raise RuntimeError('Preserved archive bundle or member manifest changed')
    return receipt


def execution_ledger(plan_record):
    record = dict(path=os.environ.get('NATIVE02_EXECUTION_LEDGER', ''),
                  sha256=os.environ.get('NATIVE02_EXECUTION_LEDGER_SHA256', ''))
    ledger = json.loads(read_bound(record))
    path = Path(record['path'])
    if (not path.is_relative_to(HISTORY) or ledger.get('schema') != 'native_fr02_downstream_execution_v1'
            or ledger.get('status') != 'registered_held'
            or ledger.get('plan') != plan_record):
        raise RuntimeError('Execution ledger does not bind the current downstream plan')
    if not re.fullmatch(r'[1-9][0-9]*', ledger.get('jobs', {}).get('archive', '')):
        raise RuntimeError('Execution ledger omits the exact new archive allocation')
    return ledger, record


def authorize_stage(role):
    """Only the exact registered allocation can write its own stage."""
    plan, plan_record = load_plan()
    ledger, _ = execution_ledger(plan_record)
    expected_cpus = dict(archive=2, index=16, alignment_array=20, busco=16, assessment_summary=2,
        annotation_preflight=2, annotation_split=2, nr_pilot=16, nr_array=16,
        swissprot_array=8, annotation_summary=2)
    actual = os.environ.get('SLURM_ARRAY_JOB_ID', os.environ.get('SLURM_JOB_ID', ''))
    if (role not in expected_cpus or not re.fullmatch(r'[1-9][0-9]*', actual)
            or ledger.get('jobs', {}).get(role) != actual
            or os.environ.get('SLURM_CPUS_PER_TASK') != str(expected_cpus[role])):
        raise RuntimeError('Stage role, actual allocation or CPU request differs')
    return plan


def ensure_run():
    canonical(RUN.parent, regular=False)
    RUN.mkdir(exist_ok=True)
    canonical(RUN, regular=False)


def fasta_statistics(fasta):
    allowed = set(b'ACGTNRYKMSWBDHVacgtnrykmswbdhv')
    lengths, ids, current = [], set(), None
    with fasta.open('rb') as handle:
        for line in handle:
            if line.startswith(b'>'):
                if current is not None:
                    if current < 1:
                        raise RuntimeError('Empty transcript')
                    lengths.append(current)
                fields = line[1:].split()
                if not fields or fields[0] in ids:
                    raise RuntimeError('Empty or duplicate transcript identifier')
                ids.add(fields[0]); current = 0
            else:
                seq = line.strip()
                if current is None or not seq or not set(seq) <= allowed:
                    raise RuntimeError('Malformed FASTA or unsupported alphabet')
                current += len(seq)
    if current is None or current < 1:
        raise RuntimeError('Missing positive final sequence')
    lengths.append(current)
    total = sum(lengths); accumulated = 0
    for n50 in sorted(lengths, reverse=True):
        accumulated += n50
        if accumulated >= total / 2:
            break
    return dict(transcripts=len(lengths), bases=total, min_length=min(lengths),
                max_length=max(lengths), mean_length=total / len(lengths), N50=n50,
                sha256=digest(fasta), status='integrity_passed_not_biological_validation')


def index():
    fasta, receipt = verified_fasta()
    verified_archive()
    stats = fasta_statistics(fasta)
    if stats['transcripts'] != receipt['transcripts'] or stats['bases'] != receipt['total_bases']:
        raise RuntimeError('FASTA accounting differs from verified native output')
    ensure_run()
    folder = RUN / 'index'
    folder.mkdir(exist_ok=False)
    write(RUN / 'assembly_integrity.json', stats)
    subprocess.run([str(BIN / 'bowtie2-build'), '--threads', os.environ['SLURM_CPUS_PER_TASK'],
                    str(fasta), str(folder / 'trinity')], check=True)
    write(RUN / 'index_complete.json', dict(status='complete', sha256=receipt['sha256'],
          fasta=str(fasta), resolved_library_type='FR', verification=receipt['verification'],
          downstream_plan=receipt['downstream_plan'], index_files=index_records(folder),
          integrity_sha256=digest(RUN / 'assembly_integrity.json')))


def index_records(folder):
    groups = [[folder / ('trinity.' + suffix + extension)
               for suffix in ['1', '2', '3', '4', 'rev.1', 'rev.2']]
              for extension in ['.bt2', '.bt2l']]
    existing = [group for group in groups if all(path.is_file() for path in group)]
    if len(existing) != 1 or any(path.exists() for group in groups for path in group
                                 if path not in existing[0]):
        raise RuntimeError('Bowtie2 index parts are missing, duplicated or ambiguous')
    if any(path.stat().st_size < 1 for path in existing[0]):
        raise RuntimeError('Bowtie2 index has an empty part')
    return [dict(path=str(path), identity=identity(path), sha256=digest(path)) for path in existing[0]]


def verified_index(assembly_receipt):
    index_receipt = json.loads((RUN / 'index_complete.json').read_text())
    if (index_receipt.get('status') != 'complete'
            or index_receipt.get('sha256') != assembly_receipt['sha256']
            or index_receipt.get('resolved_library_type') != 'FR'
            or index_receipt.get('verification') != assembly_receipt['verification']
            or index_receipt.get('downstream_plan') != assembly_receipt['downstream_plan']
            or index_receipt.get('index_files') != index_records(RUN / 'index')
            or index_receipt.get('integrity_sha256') != digest(RUN / 'assembly_integrity.json')):
        raise RuntimeError('Alignment index does not match the verified native02 assembly')
    return index_receipt


def corrected_rows(plan):
    data = json.loads(read_bound(plan['correction_accounting']))
    rows = sorted(data['samples'], key=lambda item: item['sample'])
    if data.get('errors') or [item.get('sample') for item in rows] != SAMPLES:
        raise RuntimeError('Corrected library accounting is incomplete')
    return rows


def read_identity(path):
    path = Path(path)
    return dict(path=str(path), resolved=str(path.resolve(strict=True)), **identity(path))


def verify_read_inputs(plan, files):
    records = plan.get('corrected_read_identities', [])
    mapping = {item.get('path'): item for item in records}
    if len(records) != 48 or len(mapping) != 48:
        raise RuntimeError('Expected identities for all48 corrected mate/orphan inputs')
    expected_paths = {row['outputs'][key] for row in corrected_rows(plan)
                      for key in ['R1', 'R2', 'orphan_R1', 'orphan_R2']}
    if set(mapping) != expected_paths:
        raise RuntimeError('Corrected input identity path set differs')
    for key in ['R1', 'R2', 'orphan_R1', 'orphan_R2']:
        if read_identity(files[key]) != mapping[files[key]]:
            raise RuntimeError('Full corrected read identity or resolved link differs')


def align(task):
    if type(task) is not int or not 0 <= task < 12:
        raise RuntimeError('Alignment task must identify one of twelve libraries')
    plan, _ = load_plan()
    fasta, assembly_receipt = verified_fasta()
    verified_archive(plan)
    verified_index(assembly_receipt)
    row = corrected_rows(plan)[task]
    files = row['outputs']; verify_read_inputs(plan, files)
    out = RUN / 'samples' / row['sample']
    out.mkdir(parents=True, exist_ok=False)
    command = [str(BIN / 'bowtie2'), '--very-sensitive', '-k', '2', '-X', '1000', '-p', '12',
               '-x', str(RUN / 'index/trinity'), '-1', files['R1'], '-2', files['R2']]
    singles = [files[key] for key in ['orphan_R1', 'orphan_R2'] if row['orphan_read_counts'].get(key, 0)]
    if singles:
        command += ['-U', ','.join(singles)]
    write(out / 'command.json', command)
    bam = out / 'reads.sorted.bam'
    with (out / 'bowtie2.log').open('w') as log, (out / 'samtools_pipeline.log').open('w') as slog:
        p1 = subprocess.Popen(command, stdout=subprocess.PIPE, stderr=log)
        p2 = subprocess.Popen([str(BIN / 'samtools'), 'view', '-u', '-'], stdin=p1.stdout, stdout=subprocess.PIPE, stderr=slog)
        p1.stdout.close()
        p3 = subprocess.Popen([str(BIN / 'samtools'), 'sort', '-@', '3', '-m', '2G', '-T', str(out / 'sorttmp'), '-o', str(bam), '-'], stdin=p2.stdout, stderr=slog)
        p2.stdout.close()
        results = [p3.wait(), p2.wait(), p1.wait()]
    if any(results):
        raise RuntimeError(f'Alignment pipeline failed: {results}')
    verify_read_inputs(plan, files)
    subprocess.run([str(BIN / 'samtools'), 'quickcheck', '-v', str(bam)], check=True)
    subprocess.run([str(BIN / 'samtools'), 'index', '-@', '3', str(bam)], check=True)
    for args, name in [(['flagstat', '-O', 'json'], 'flagstat.json'), (['stats'], 'samtools.stats.txt'),
                       (['idxstats'], 'idxstats.tsv'), (['coverage'], 'coverage.tsv')]:
        with (out / name).open('w') as handle:
            subprocess.run([str(BIN / 'samtools'), *args, str(bam)], stdout=handle, check=True)
    expected_reads = 2 * row['passing_pairs'] + sum(row['orphan_read_counts'].values())
    observed_reads = None
    for line in (out / 'samtools.stats.txt').read_text().splitlines():
        fields = line.split('\t')
        if len(fields) > 2 and fields[:2] == ['SN', 'raw total sequences:']:
            observed_reads = int(fields[2])
    if observed_reads != expected_reads:
        raise RuntimeError(f'Primary read accounting mismatch: {observed_reads} != {expected_reads}')
    write(out / 'completion.json', dict(status='complete_pending_review', sample=row['sample'],
        assembly_sha256=assembly_receipt['sha256'], assembly_library_type='FR',
        verification=assembly_receipt['verification'], downstream_plan=assembly_receipt['downstream_plan'],
        input_pairs=row['passing_pairs'], input_orphans=sum(row['orphan_read_counts'].values()),
        expected_primary_reads=expected_reads, observed_primary_reads=observed_reads,
        alignment='Unrestricted Bowtie2 very-sensitive k=2 for representation QC; paired and orphan flags distinct',
        caveat='Diagnostic representation only, not stranded expression quantification; at most two reported alignments, not exhaustive ambiguity or taxonomy classification'))


def busco():
    fasta, receipt = verified_fasta(); verified_archive(); ensure_run()
    folder = RUN / 'busco'; folder.mkdir(exist_ok=False)
    subprocess.run([str(ASSESSMENT_BIN / 'busco'), '-i', str(fasta), '-m', 'transcriptome',
                    '-l', '/data/datasets/community/busco/lineages/eukaryota_odb12', '--offline',
                    '-c', '16', '-o', 'mixed_eukaryota', '--out_path', str(folder)], check=True)
    files = sorted(path for path in folder.rglob('short_summary*') if path.is_file())
    if not files:
        raise RuntimeError('BUSCO summaries missing')
    target = ARCHIVE / 'busco_summaries'; target.mkdir(exist_ok=False)
    if len({path.name for path in files}) != len(files):
        raise RuntimeError('Ambiguous duplicate BUSCO summary names')
    for path in files:
        shutil.copy2(path, target / path.name)
    write(RUN / 'busco_complete.json', dict(status='complete_pending_manual_assembly_assessment',
          assembly_sha256=receipt['sha256'], verification=receipt['verification'],
          downstream_plan=receipt['downstream_plan'],
          summaries=[dict(path=str(path), sha256=digest(path)) for path in files]))


def summarize():
    _, assembly_receipt = verified_fasta(); verified_archive()
    verified_index(assembly_receipt)
    rows = []
    for sample in SAMPLES:
        folder = RUN / 'samples' / sample
        receipt = json.loads((folder / 'completion.json').read_text())
        if (receipt.get('status') != 'complete_pending_review' or receipt.get('sample') != sample
                or receipt.get('assembly_sha256') != assembly_receipt['sha256']
                or receipt.get('assembly_library_type') != 'FR'
                or receipt.get('verification') != assembly_receipt['verification']
                or receipt.get('downstream_plan') != assembly_receipt['downstream_plan']
                or receipt.get('expected_primary_reads') != receipt.get('observed_primary_reads')):
            raise RuntimeError('Sample QC does not match verified native02 assembly and full reads')
        flags = json.loads((folder / 'flagstat.json').read_text())
        rows.append(dict(receipt=receipt, flagstat=flags))
    busco_receipt = json.loads((RUN / 'busco_complete.json').read_text())
    if (busco_receipt.get('status') != 'complete_pending_manual_assembly_assessment'
            or busco_receipt.get('assembly_sha256') != assembly_receipt['sha256']
            or busco_receipt.get('verification') != assembly_receipt['verification']
            or busco_receipt.get('downstream_plan') != assembly_receipt['downstream_plan']):
        raise RuntimeError('BUSCO identity differs')
    busco_files = sorted((RUN / 'busco').rglob('short_summary*.json'))
    if not busco_files:
        raise RuntimeError('BUSCO completeness summaries missing')
    summary_files = sorted(path for path in (RUN / 'busco').rglob('short_summary*') if path.is_file())
    if busco_receipt.get('summaries') != [dict(path=str(path), sha256=digest(path)) for path in summary_files]:
        raise RuntimeError('BUSCO summaries changed after completed assessment')
    busco_values = [dict(path=str(path), summary=json.loads(path.read_text())) for path in busco_files]
    write(RUN / 'alignment_summary.json', dict(status='complete_pending_manual_assembly_assessment', samples=rows,
        assembly_sha256=assembly_receipt['sha256'], verification=assembly_receipt['verification'],
        downstream_plan=assembly_receipt['downstream_plan'], busco=busco_values,
        full_component_output_audit=False, verification_limitations=assembly_receipt['verification_limitations'],
        caveats=['Mapping is not host purity', 'Mixed assembly completeness may include non-target homologs',
                 'No automatic transcript removal or downstream DEG', 'Flask and light condition confounded']))
    target = ARCHIVE / 'assessment'; target.mkdir(exist_ok=False)
    for name in ['alignment_summary.json', 'assembly_integrity.json']:
        shutil.copy2(RUN / name, target / name)
    for row in rows:
        sample = row['receipt']['sample']; (target / sample).mkdir()
        for name in ['bowtie2.log', 'flagstat.json', 'completion.json', 'command.json', 'samtools.stats.txt']:
            shutil.copy2(RUN / 'samples' / sample / name, target / sample / name)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('stage', choices=['index', 'align', 'busco', 'summarize', 'verify'])
    parser.add_argument('--task', type=int)
    args = parser.parse_args()
    if args.stage == 'verify':
        fasta, receipt = verified_fasta(); verified_archive()
        print(json.dumps(dict(status='verified', fasta=str(fasta), resolved_library_type='FR', sha256=receipt['sha256'])))
    elif args.stage == 'align':
        if os.environ.get('SLURM_ARRAY_TASK_ID') != str(args.task):
            raise RuntimeError('Alignment task differs from actual array allocation')
        authorize_stage('alignment_array')
        align(args.task)
    else:
        authorize_stage(dict(index='index', busco='busco', summarize='assessment_summary')[args.stage])
        globals()[args.stage]()


if __name__ == '__main__':
    main()
