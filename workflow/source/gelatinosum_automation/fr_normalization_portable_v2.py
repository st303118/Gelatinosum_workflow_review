"""Strand-aware assembly-read normalization; original QC reads remain untouched.

Candidate for direct Slurm execution. This does not launch the full assembly.
The paired input cohort is fixed to the freshly corrected 12 libraries. Orphans
are deliberately excluded here and must be included, on their native sides,
when preparing the later --SS_lib_type FR --no_normalize_reads assembly.
"""
from __future__ import annotations

import argparse
import contextlib
import fcntl
import gc
import gzip
import hashlib
import itertools
import json
import os
import re
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

from Bio.SeqIO.QualityIO import FastqGeneralIterator

ROOT = Path('/scratch/stiwar30/Gelatinosum_RNASeq_fresh_20261028')
RUN = ROOT / 'runs/trinity_fr_01'
ENV = ROOT / 'envs/trinity-2.15.2'
NORMALIZATION = RUN / 'normalization'
SAMPLES = ('H1', 'H2', 'H7', 'H8', 'L2', 'L3', 'L7', 'L8', 'M2', 'M6', 'M7', 'M8')
ACCOUNTING_SHA256 = '89dc7b331c756ff1a3bfdf2b3f5fe73b3ff613f4be4a57c9dd24ba15f6371463'
SOURCE_PAIRS = 296931057
NAMESPACE = re.compile(r'^GELFR_([HLM][0-9]+)_P_([1-9][0-9]*)$')
ASSEMBLY_SCOPE = ('Normalization selects paired reads for assembly only. All original '
                  'QC-passed paired and orphan reads remain unchanged for quantification. '
                  'No taxonomic filtering is performed.')


def now():
    return datetime.now(timezone.utc).isoformat()


def sha256(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def read_json(path):
    return json.loads(Path(path).read_text(encoding='utf-8'))


def atomic_json(path, value):
    path = Path(path)
    temp = path.with_name(path.name + '.tmp.' + str(os.getpid()))
    with temp.open('x', encoding='utf-8') as handle:
        json.dump(value, handle, indent=2, sort_keys=True)
        handle.write('\n')
        handle.flush()
        os.fsync(handle.fileno())
    os.replace(temp, path)


def file_identity(path):
    """Cheap immutable-input check; do not repeatedly hash huge corrected FASTQ."""
    path = Path(path)
    resolved = path.resolve(strict=True)
    stat = resolved.stat()
    if not resolved.is_file() or stat.st_size == 0:
        raise RuntimeError(f'Missing or empty required input: {path}')
    return dict(path=str(path), resolved_path=str(resolved), size_bytes=stat.st_size,
                mtime_ns=stat.st_mtime_ns, device=stat.st_dev, inode=stat.st_ino)


def shared_identity_equal(current, recorded):
    """Compare exact persistent shared-file metadata; st_dev is node-local.

    Preserve device values in receipts for diagnostics. Ignore that field only
    for a complete, recognized identity shape, retaining every other value.
    Missing/extra fields or invalid device types fail closed.
    """
    shapes = (
        {'path', 'resolved_path', 'size_bytes', 'mtime_ns', 'device', 'inode'},
        {'path', 'resolved', 'size', 'mtime_ns', 'device', 'inode'},
        {'resolved', 'size', 'mtime_ns', 'device', 'inode'},
    )
    if (not isinstance(current, dict) or not isinstance(recorded, dict)
            or set(current) != set(recorded) or set(current) not in shapes
            or type(current.get('device')) is not int or type(recorded.get('device')) is not int):
        return False
    return all(type(current[key]) is type(recorded[key]) and current[key] == recorded[key]
               for key in current if key != 'device')


def shared_metadata_equal(current, recorded):
    """Exact nested metadata equality with only recognized identity portability."""
    if type(current) is not type(recorded):
        return False
    if isinstance(current, dict):
        if set(current) != set(recorded):
            return False
        identity_shapes = (
            {'path', 'resolved_path', 'size_bytes', 'mtime_ns', 'device', 'inode'},
            {'path', 'resolved', 'size', 'mtime_ns', 'device', 'inode'},
            {'resolved', 'size', 'mtime_ns', 'device', 'inode'},
        )
        if set(current) in identity_shapes:
            return shared_identity_equal(current, recorded)
        return all(shared_metadata_equal(current[key], recorded[key]) for key in current)
    if isinstance(current, list):
        return len(current) == len(recorded) and all(
            shared_metadata_equal(a, b) for a, b in zip(current, recorded))
    return current == recorded


def ensure_identity(identity):
    current = file_identity(identity['path'])
    if not shared_identity_equal(current, identity):
        raise RuntimeError(f'Input/output identity changed: {identity["path"]}')


def immutable_json(path, value):
    if path.exists():
        if not shared_metadata_equal(read_json(path), value):
            raise RuntimeError(f'Resume specification differs; use a new run directory: {path}')
    else:
        atomic_json(path, value)


@contextlib.contextmanager
def exclusive_lock(directory):
    directory.mkdir(parents=True, exist_ok=True)
    with (directory / '.execution.lock').open('a') as handle:
        try:
            fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as error:
            raise RuntimeError(f'Another process owns this stage: {directory}') from error
        yield


def execution_environment():
    env = os.environ.copy()
    env['PATH'] = ':'.join((str(ENV / 'bin/trinity-plugins/BIN'), str(ENV / 'bin'),
                            os.environ.get('PATH', '/usr/local/bin:/usr/bin:/bin')))
    # Preserve the validated inherited shell/Perl environment. Earlier execution
    # tests did not establish sequence equivalence after stripping BASH_ENV.
    for key in ('JAVA_HOME', 'JAVA_CMD'):
        env.pop(key, None)
    env['OMP_NUM_THREADS'] = os.environ['SLURM_CPUS_PER_TASK']
    env['OPENBLAS_NUM_THREADS'] = '1'
    return env


def validate_resources(stage):
    cpus = int(os.environ.get('SLURM_CPUS_PER_TASK', '0'))
    memory_mib = int(os.environ.get('SLURM_MEM_PER_NODE', '0'))
    required_cpus, required_gib = (8, 96) if stage == 'sample' else (64, 384)
    if cpus != required_cpus or memory_mib < required_gib * 1024:
        raise RuntimeError(f'{stage} requires {required_cpus} CPUs and at least '
                           f'{required_gib} GiB in its Slurm allocation')
    return cpus


def gates_and_cohort():
    gate_path = ROOT / 'runs/fr_validation_02/completion.json'
    gate = read_json(gate_path)
    if gate.get('status') != 'passed' or gate.get('expected_library_orientation') != 'FR':
        raise RuntimeError('FR synthetic validation has not passed')
    orientation_path = ROOT / 'metadata/fr_orientation_release_review.v1.json'
    orientation = read_json(orientation_path)
    if orientation.get('status') != 'passed' or orientation.get('resolved_library_type') != 'FR':
        raise RuntimeError('Separate evidence-based FR orientation review has not passed')
    raw_orientation = ROOT / 'runs/fr_orientation_validation_01/completion.json'
    if orientation.get('source_empirical_report') != dict(path=str(raw_orientation), sha256=sha256(raw_orientation)):
        raise RuntimeError('FR release review is not bound to the unchanged empirical report')
    if gate.get('resolved_library_type', 'FR') != 'FR':
        raise RuntimeError('Synthetic validation reports an incompatible library type')
    implementation_gates = {}
    for name in ('fr_real_input_pilot_01', 'fr_validation_05'):
        path = ROOT / 'runs' / name / 'completion.json'
        evidence = read_json(path)
        if evidence.get('status') != 'passed' or evidence.get('resolved_library_type') != 'FR':
            raise RuntimeError('Required FR implementation pilot has not passed: ' + name)
        implementation_gates[name] = dict(path=str(path), sha256=sha256(path))
    accounting_path = ROOT / 'runs/smartclip_01/results/correction_accounting.json'
    if sha256(accounting_path) != ACCOUNTING_SHA256:
        raise RuntimeError('Corrected-read cohort accounting has changed')
    accounting = read_json(accounting_path)
    if accounting.get('errors') or len(accounting.get('samples', [])) != 12:
        raise RuntimeError('Corrected-read cohort is incomplete or contains validation errors')
    rows = {row['sample']: row for row in accounting['samples']}
    if set(rows) != set(SAMPLES) or sum(row['passing_pairs'] for row in rows.values()) != SOURCE_PAIRS:
        raise RuntimeError('Corrected paired-read cohort differs from the reviewed 12 libraries')
    qc_path = ROOT / 'metadata/assembly_input_review.smartclip.v1.json'
    qc = read_json(qc_path)
    if qc.get('status') != 'approved_for_assembly' or qc.get('correction_run') != str(ROOT / 'runs/smartclip_01'):
        raise RuntimeError('Corrected-read QC review is unavailable')
    for sample, row in rows.items():
        validation = row.get('pair_validation', {})
        if validation.get('status') != 'valid' or validation.get('pairs') != row['passing_pairs']:
            raise RuntimeError(f'{sample}: corrected source pair validation is inconsistent')
        for mate in (1, 2):
            expected = ROOT / f'runs/smartclip_01/results/samples/{sample}/{sample}.R{mate}.fastq.gz'
            if Path(row['outputs'][f'R{mate}']) != expected:
                raise RuntimeError(f'{sample}: input is outside the reviewed corrected-read cohort')
            file_identity(expected)
    provenance = dict(fr_validation=dict(path=str(gate_path), sha256=sha256(gate_path)),
                      fr_empirical_orientation=dict(path=str(orientation_path), sha256=sha256(orientation_path)),
                      implementation_gates=implementation_gates,
                      corrected_accounting=dict(path=str(accounting_path), sha256=ACCOUNTING_SHA256),
                      source_qc_review=dict(path=str(qc_path), sha256=sha256(qc_path),
                                           scope='QC evidence only; its unstranded assembly policy is superseded by the FR gate'))
    return rows, provenance


def software_provenance():
    utility = ENV / 'bin/util/insilico_read_normalization.pl'
    trinity = ENV / 'bin/Trinity'
    text = trinity.read_text(encoding='utf-8')
    if not re.search(r'my\s+\$VERSION\s*=\s*["\']Trinity-v2\.15\.2["\']', text):
        raise RuntimeError('Installed Trinity source version is not 2.15.2')
    binaries = {}
    for name in ('perl', 'jellyfish', 'seqtk-trinity'):
        path = ENV / 'bin' / name
        binaries[name] = dict(path=str(path), sha256=sha256(path))
    return dict(trinity_version='2.15.2', trinity_source_sha256=sha256(trinity),
                normalization_utility=dict(path=str(utility), sha256=sha256(utility)),
                binaries=binaries)


@contextlib.contextmanager
def fastq_handle(path):
    path = Path(path)
    # Temporary files have .partial.PID after .gz; compression is a property of
    # their bytes, not their final suffix. Native .fq outputs are plain FASTQ.
    with path.open('rb') as probe:
        is_gzip = probe.read(2) == b'\x1f\x8b'
    opener = gzip.open if is_gzip else open
    with opener(path, 'rt', encoding='ascii', newline=None) as handle:
        yield handle


def mate_core(title, expected_mate):
    fields = title.split()
    if not fields:
        raise RuntimeError('FASTQ record has an empty title')
    token = fields[0]
    match = re.search(r'/([12])$', token)
    if match:
        if int(match.group(1)) != expected_mate:
            raise RuntimeError(f'Unexpected mate suffix: {title}')
        token = token[:-2]
    if len(fields) > 1 and re.match(r'^[12]:', fields[1]):
        if int(fields[1][0]) != expected_mate:
            raise RuntimeError(f'Unexpected Illumina mate annotation: {title}')
    return token


def paired_records(left, right):
    with fastq_handle(left) as lhs, fastq_handle(right) as rhs:
        for ordinal, pair in enumerate(itertools.zip_longest(FastqGeneralIterator(lhs),
                                                             FastqGeneralIterator(rhs)), start=1):
            a, b = pair
            if a is None or b is None:
                raise RuntimeError(f'Unequal mate counts at pair {ordinal}')
            if mate_core(a[0], 1) != mate_core(b[0], 2):
                raise RuntimeError(f'Pair identifier mismatch at pair {ordinal}: {a[0]} / {b[0]}')
            yield ordinal, a, b


def validate_source_identifiers(path, expected_pairs, directory):
    """Native selection is keyed by core read ID: verify R1 uniqueness first.

    Corrected cohort receipts already certify full mate matching. Scanning only
    R1 therefore establishes fragment-ID uniqueness without reading R2 twice.
    The set is released before the normalization subprocess starts.
    """
    identity = file_identity(path)
    receipt_path = directory / 'source_identifier_validation.json'
    if receipt_path.exists():
        receipt = read_json(receipt_path)
        if (receipt.get('status') != 'passed' or not shared_identity_equal(receipt.get('source_identity'), identity) or
                receipt.get('expected_pairs') != expected_pairs or
                receipt.get('unique_source_IDs_verified') != expected_pairs):
            raise RuntimeError(f'Existing source-ID validation is incompatible: {receipt_path}')
        return receipt
    started = time.perf_counter()
    seen = set()
    count = 0
    try:
        with fastq_handle(path) as handle:
            for count, (title, sequence, quality) in enumerate(FastqGeneralIterator(handle), start=1):
                core = mate_core(title, 1)
                if core in seen:
                    raise RuntimeError(f'Duplicate source fragment core ID at R1 record {count}: {core}')
                seen.add(core)
                if count > expected_pairs:
                    raise RuntimeError('R1 source has more records than its validated paired-read count')
        if count != expected_pairs or len(seen) != expected_pairs:
            raise RuntimeError(f'R1 source count differs from the validated cohort: {count} != {expected_pairs}')
    finally:
        seen.clear()
        del seen
        gc.collect()
    ensure_identity(identity)
    receipt = dict(status='passed', source_identity=identity, expected_pairs=expected_pairs,
                   unique_source_IDs_verified=count, elapsed_seconds=time.perf_counter() - started,
                   completed_utc=now(), job_id=os.environ.get('SLURM_JOB_ID'),
                   method='Full R1 FASTQ parse; exact core-ID set; mate identity already certified in corrected cohort',
                   source_files_changed=False, read_filtering=False, read_renaming=False,
                   ID_set_released_before_normalization=True)
    atomic_json(receipt_path, receipt)
    return receipt


def add_record_hash(h, title, sequence, quality):
    for field in (title, sequence, quality):
        data = field.encode('ascii')
        h.update(len(data).to_bytes(8, 'big'))
        h.update(data)


def namespace_pairs(sample, native_left, native_right, directory, max_pairs):
    """Only IDs change; verify every sequence and quality again after writing."""
    final = [directory / f'{sample}.P.R{mate}.fastq.gz' for mate in (1, 2)]
    if any(path.exists() for path in final):
        raise RuntimeError('Namespaced output exists without a passed stage receipt; inspect partial stage before recovery')
    temp = [path.with_name(path.name + f'.partial.{os.getpid()}') for path in final]
    before = [hashlib.sha256(), hashlib.sha256()]
    count = 0
    with gzip.open(temp[0], 'wt', encoding='ascii', compresslevel=3, newline='\n') as left, \
            gzip.open(temp[1], 'wt', encoding='ascii', compresslevel=3, newline='\n') as right:
        for count, a, b in paired_records(native_left, native_right):
            for mate, record, dest, digest in ((1, a, left, before[0]), (2, b, right, before[1])):
                title, sequence, quality = record
                new_title = f'GELFR_{sample}_P_{count}/{mate} {title}'
                dest.write(f'@{new_title}\n{sequence}\n+\n{quality}\n')
                add_record_hash(digest, new_title, sequence, quality)
    if not 0 < count <= max_pairs:
        raise RuntimeError(f'{sample}: native normalization pair count {count} is invalid')
    after = [hashlib.sha256(), hashlib.sha256()]
    verified = 0
    for native_pair, written_pair in itertools.zip_longest(paired_records(native_left, native_right),
                                                           paired_records(temp[0], temp[1])):
        if native_pair is None or written_pair is None:
            raise RuntimeError('Namespacing changed paired record count')
        ordinal, a, b = native_pair
        index, c, d = written_pair
        if ordinal != index:
            raise RuntimeError('Namespacing changed record order')
        for mate, original, written, digest in ((1, a, c, after[0]), (2, b, d, after[1])):
            title, sequence, quality = original
            if written != (f'GELFR_{sample}_P_{ordinal}/{mate} {title}', sequence, quality):
                raise RuntimeError(f'{sample}: namespacing changed a sequence, quality, original title or order')
            add_record_hash(digest, *written)
        verified += 1
    if verified != count or [h.hexdigest() for h in before] != [h.hexdigest() for h in after]:
        raise RuntimeError('Independent post-write payload verification failed')
    for part, dest in zip(temp, final):
        if dest.exists():
            raise RuntimeError(f'Refusing to replace existing output: {dest}')
        os.replace(part, dest)
    return dict(normalized_pairs=count, verified_pairs=verified, left=str(final[0]), right=str(final[1]),
                record_sha256=[h.hexdigest() for h in after],
                output_identities=[file_identity(path) for path in final],
                rename_rule='GELFR_SAMPLE_P_ordinal/1 or /2; exact original full title retained after one space',
                sequence_quality_verification='Every record re-read and compared to the native normalized FASTQ')


def normalized_paths(native_directory):
    paths = [native_directory / f'{side}.norm.fq' for side in ('left', 'right')]
    resolved = [path.resolve(strict=True) for path in paths]
    for path in resolved:
        if not path.is_relative_to(native_directory.resolve()) or not path.is_file() or path.stat().st_size == 0:
            raise RuntimeError(f'Invalid native normalization output: {path}')
    return resolved


def normalization_command(native_directory, cpus, jellyfish_gib, inputs, list_mode=False):
    flag_left, flag_right = ('--left_list', '--right_list') if list_mode else ('--left', '--right')
    return [str(ENV / 'bin/util/insilico_read_normalization.pl'), '--seqType', 'fq',
            '--JM', f'{jellyfish_gib}G', '--max_cov', '200', '--min_cov', '1',
            '--KMER_SIZE', '25', '--max_CV', '10000', '--CPU', str(cpus),
            '--SS_lib_type', 'FR', '--pairs_together', '--PARALLEL_STATS',
            '--output', str(native_directory), flag_left, str(inputs[0]), flag_right, str(inputs[1])]


def run_native(command, directory):
    log_path = directory / ('normalization.' + os.environ.get('SLURM_JOB_ID', 'unknown') + '.log')
    with log_path.open('a', encoding='utf-8') as log:
        log.write(f'\nInvocation {now()}\n' + json.dumps(command) + '\n')
        log.flush()
        subprocess.run(command, check=True, stdout=log, stderr=subprocess.STDOUT,
                       cwd=directory, env=execution_environment())
    return str(log_path)


def finished_receipt(directory, spec):
    path = directory / 'completion.json'
    if not path.exists():
        return None
    receipt = read_json(path)
    if receipt.get('status') != 'passed' or receipt.get('spec_sha256') != sha256(directory / 'specification.json'):
        raise RuntimeError(f'Finished-stage receipt is invalid: {path}')
    if not shared_metadata_equal(read_json(directory / 'specification.json'), spec):
        raise RuntimeError('Finished stage has a different specification')
    for identity in receipt['output_identities']:
        ensure_identity(identity)
    return receipt


def run_sample(index):
    cpus = validate_resources('sample')
    rows, provenance = gates_and_cohort()
    sample = SAMPLES[index]
    row = rows[sample]
    directory = NORMALIZATION / 'per_sample' / sample
    with exclusive_lock(directory):
        native_directory = directory / 'native'
        inputs = [row['outputs']['R1'], row['outputs']['R2']]
        command = normalization_command(native_directory, cpus, 64, inputs)
        spec = dict(stage='FR_per_library_paired_normalization', sample=sample,
                    source_pairs=row['passing_pairs'], source_identities=[file_identity(path) for path in inputs],
                    provenance=provenance, software=software_provenance(), command=command,
                    includes_orphans=False, source_identifier_uniqueness_required=True, scope=ASSEMBLY_SCOPE)
        immutable_json(directory / 'specification.json', spec)
        done = finished_receipt(directory, spec)
        if done:
            print(json.dumps(dict(stage='sample', sample=sample, status='already_passed', pairs=done['normalized_pairs'])), flush=True)
            return done
        source_id_validation = validate_source_identifiers(inputs[0], row['passing_pairs'], directory)
        log_path = run_native(command, directory)
        native_left, native_right = normalized_paths(native_directory)
        prepared = namespace_pairs(sample, native_left, native_right, directory, row['passing_pairs'])
        for identity in spec['source_identities']:
            ensure_identity(identity)
        receipt = dict(status='passed', stage='sample', sample=sample, strand_mode='FR',
                       source_pairs=row['passing_pairs'], native_left=str(native_left), native_right=str(native_right),
                       completed_utc=now(), job_id=os.environ.get('SLURM_JOB_ID'), command=command,
                       spec_sha256=sha256(directory / 'specification.json'), provenance=provenance,
                       software=spec['software'], log=log_path, includes_orphans=False,
                       unique_source_IDs_verified=source_id_validation['unique_source_IDs_verified'],
                       source_identifier_validation=source_id_validation,
                       normalization_scope=ASSEMBLY_SCOPE, **prepared)
        atomic_json(directory / 'completion.json', receipt)
        print(json.dumps(dict(stage='sample', sample=sample, status='passed', pairs=prepared['normalized_pairs'])), flush=True)
        return receipt


def verify_pool(left, right, bounds):
    previous = dict.fromkeys(SAMPLES, 0)
    counts = dict.fromkeys(SAMPLES, 0)
    digest = [hashlib.sha256(), hashlib.sha256()]
    count = 0
    bases = [0, 0]
    for count, a, b in paired_records(left, right):
        core = mate_core(a[0], 1)
        match = NAMESPACE.fullmatch(core)
        if not match:
            raise RuntimeError(f'Unexpected pooled identifier: {core}')
        sample, ordinal_text = match.groups()
        ordinal = int(ordinal_text)
        if sample not in bounds or not previous[sample] < ordinal <= bounds[sample]:
            raise RuntimeError('Pooled normalization repeated/reordered a pair or introduced an unrecognized identifier')
        previous[sample] = ordinal
        counts[sample] += 1
        for mate, record in enumerate((a, b)):
            add_record_hash(digest[mate], *record)
            bases[mate] += len(record[1])
    if not 0 < count <= sum(bounds.values()):
        raise RuntimeError(f'Invalid pooled paired-read count: {count}')
    return dict(normalized_pairs=count, selected_pairs_by_sample=counts, bases=bases,
                record_sha256=[h.hexdigest() for h in digest])


def run_pool():
    cpus = validate_resources('pool')
    _, provenance = gates_and_cohort()
    directory = NORMALIZATION / 'pooled'
    with exclusive_lock(directory):
        sample_receipts = []
        for sample in SAMPLES:
            stage_dir = NORMALIZATION / 'per_sample' / sample
            receipt = read_json(stage_dir / 'completion.json')
            spec = read_json(stage_dir / 'specification.json')
            if (receipt.get('status') != 'passed' or receipt.get('sample') != sample or
                    receipt.get('strand_mode') != 'FR' or receipt.get('includes_orphans') is not False or
                    receipt.get('unique_source_IDs_verified') != receipt.get('source_pairs') or
                    spec.get('source_identifier_uniqueness_required') is not True or
                    receipt.get('provenance') != provenance or
                    receipt.get('spec_sha256') != sha256(stage_dir / 'specification.json')):
                raise RuntimeError(f'{sample}: a compatible passed per-library stage is required')
            for identity in receipt['output_identities'] + spec['source_identities']:
                ensure_identity(identity)
            if not 0 < receipt['normalized_pairs'] <= receipt['source_pairs']:
                raise RuntimeError(f'{sample}: invalid per-library pair accounting')
            sample_receipts.append(receipt)
        list_paths = [directory / f'{side}_inputs.list' for side in ('left', 'right')]
        for side, path in zip(('left', 'right'), list_paths):
            value = ''.join(receipt[side] + '\n' for receipt in sample_receipts)
            if path.exists():
                if path.read_text(encoding='utf-8') != value:
                    raise RuntimeError(f'Pooled input list changed: {path}')
            else:
                with path.open('x', encoding='utf-8') as handle:
                    handle.write(value)
        native_directory = directory / 'native'
        command = normalization_command(native_directory, cpus, 200, list_paths, list_mode=True)
        bounds = {receipt['sample']: receipt['normalized_pairs'] for receipt in sample_receipts}
        spec = dict(stage='FR_pooled_paired_normalization', input_pairs=sum(bounds.values()),
                    input_pairs_by_sample=bounds, command=command, provenance=provenance,
                    software=software_provenance(), includes_orphans=False,
                    per_library_receipts=[dict(path=str(NORMALIZATION / 'per_sample' / sample / 'completion.json'),
                                               sha256=sha256(NORMALIZATION / 'per_sample' / sample / 'completion.json'))
                                          for sample in SAMPLES], scope=ASSEMBLY_SCOPE)
        immutable_json(directory / 'specification.json', spec)
        done = finished_receipt(directory, spec)
        if done:
            print(json.dumps(dict(stage='pool', status='already_passed', pairs=done['normalized_pairs'])), flush=True)
            return done
        log_path = run_native(command, directory)
        left, right = normalized_paths(native_directory)
        verified = verify_pool(left, right, bounds)
        for receipt in sample_receipts:
            for identity in receipt['output_identities']:
                ensure_identity(identity)
        receipt = dict(status='passed', stage='pool', strand_mode='FR', input_pairs=sum(bounds.values()),
                       left=str(left), right=str(right), completed_utc=now(),
                       job_id=os.environ.get('SLURM_JOB_ID'), command=command, software=spec['software'],
                       spec_sha256=sha256(directory / 'specification.json'), provenance=provenance,
                       output_identities=[file_identity(left), file_identity(right)], log=log_path,
                       includes_orphans=False, normalization_scope=ASSEMBLY_SCOPE, **verified)
        atomic_json(directory / 'completion.json', receipt)
        print(json.dumps(dict(stage='pool', status='passed', pairs=verified['normalized_pairs'])), flush=True)
        return receipt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest='stage', required=True)
    sample_parser = commands.add_parser('sample')
    sample_parser.add_argument('--index', type=int, choices=range(len(SAMPLES)), required=True)
    commands.add_parser('pool')
    args = parser.parse_args()
    try:
        if args.stage == 'sample':
            run_sample(args.index)
        else:
            run_pool()
    except Exception as error:
        failure_directory = (NORMALIZATION / 'per_sample' / SAMPLES[args.index]
                             if args.stage == 'sample' else NORMALIZATION / 'pooled')
        failure_directory.mkdir(parents=True, exist_ok=True)
        atomic_json(failure_directory / f'failure.{os.environ.get("SLURM_JOB_ID", "unknown")}.{os.getpid()}.json',
                    dict(status='failed', stage=args.stage, error=str(error), utc=now(),
                         job_id=os.environ.get('SLURM_JOB_ID')))
        raise


if __name__ == '__main__':
    main()
