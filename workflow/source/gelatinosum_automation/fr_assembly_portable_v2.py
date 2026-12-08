"""Two-stage, fail-closed FR assembly of the newly normalized current cohort.

Phase one intentionally stops after creating strand-aware partition commands.
Phase two resumes those same checkpoints with a separately validated dispatcher.
This driver neither submits jobs nor cancels jobs nor releases downstream work.
Interrupted stages remain on disk. Phase two permits explicit same-method
resumption only after a verified TIMEOUT; other restarts require inspection.
"""
from __future__ import annotations

import argparse
import contextlib
import fcntl
import gzip
import hashlib
import itertools
import json
import os
import re
import shlex
import shutil
import signal
import subprocess
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path('/scratch/stiwar30/Gelatinosum_RNASeq_fresh_20261028')
RUN = ROOT / 'runs/trinity_fr_01'
OUT = RUN / 'trinity_out'
ENV = ROOT / 'envs/trinity-2.15.2'
TRINITY = ENV / 'bin/Trinity'
FIXED = ROOT / 'runs/parafly_repair_01/ParaFly.openmp'
FIXED_SHA = '8564ecd7796ae97106061f9fd792bb01f61fee96a4983967cb6a3afaeb1da272'
SALMON_PREFIX = ROOT / 'envs/salmon-1.10.3-compat'
SALMON_COMPAT = ROOT / 'runs/salmon_compat_01'
SALMON_OVERLAY = SALMON_COMPAT / 'bin'
SALMON_VERSION = 'salmon 1.10.3'
ACCOUNTING_SHA = '89dc7b331c756ff1a3bfdf2b3f5fe73b3ff613f4be4a57c9dd24ba15f6371463'
SAMPLES = ('H1', 'H2', 'H7', 'H8', 'L2', 'L3', 'L7', 'L8', 'M2', 'M6', 'M7', 'M8')
SOURCE_PAIRS = 296931057
SOURCE_ORPHANS = 8120328
STOP = '--no_distributed_trinity_exec'
COMPLEMENT = str.maketrans('ACGTRYMKBDHVNacgtrymkbdhvn',
                          'TGCAYRKMVHDBNtgcayrkmvhdbn')


ORIGINAL_DRIVER_SHA256 = '325f71e8e6e618478f7f26d1023b6c71af251acbbec8b846d76e8a3b801eb737'
ORIGINAL_NORMALIZER_SHA256 = '82f307efb002726cdaa6dad56a0215a99d4d0ab4fb1584ea2ac9998db701a88e'
PORTABLE_REVIEW = ROOT / 'metadata/fr_portable_identity_compatibility.v2.json'


def now():
    return datetime.now(timezone.utc).isoformat()


def sha(path):
    result = hashlib.sha256()
    with Path(path).open('rb') as handle:
        for block in iter(lambda: handle.read(8 * 1024 ** 2), b''):
            result.update(block)
    return result.hexdigest()


def read_json(path):
    return json.loads(Path(path).read_text())


def save(path, value):
    temp = path.with_name(path.name + '.tmp.' + str(os.getpid()))
    with temp.open('x') as handle:
        json.dump(value, handle, indent=2)
        handle.write('\n')
        handle.flush()
        os.fsync(handle.fileno())
    temp.replace(path)


def identity(path):
    path = Path(path)
    resolved = path.resolve(strict=True)
    stat = resolved.stat()
    if not resolved.is_file() or not stat.st_size:
        raise RuntimeError('Required file is missing or empty: ' + str(path))
    return dict(path=str(path), resolved=str(resolved), size=stat.st_size,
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


def portable_identity(path):
    """Canonical cross-node manifest identity; raw local observations stay separate."""
    value = identity(path)
    del value['device']
    return value


def orphan_identity(path):
    value = identity(path)
    del value['path']
    return value


def normalizer_identity(path):
    value = identity(path)
    value['resolved_path'] = value.pop('resolved')
    value['size_bytes'] = value.pop('size')
    return value


def under(path, directory):
    value = Path(path).resolve(strict=True)
    if not value.is_relative_to(directory.resolve()):
        raise RuntimeError('Input is outside the new FR run: ' + str(path))
    return value


def gate(path, library_field=None):
    value = read_json(path)
    if value.get('status') != 'passed' or (library_field and value.get(library_field) != 'FR'):
        raise RuntimeError('Required FR gate has not passed: ' + str(path))
    return dict(path=str(path), sha256=sha(path))


def validate_portable_identity_compatibility(staged, real_pilot):
    """Bind prior native evidence through a separately reviewed metadata-only delta.

    The original reports and drivers remain immutable. This gate never relabels
    an old native test as having executed the new source. Cross-node tests,
    scientific-function AST equality and an independent review establish only
    the explicitly bounded metadata-comparison correction.
    """
    sources = dict(
        original_driver=dict(path=str(ROOT / 'scripts/fr_assembly.pre_portable_identity_20261031.py'), sha256=ORIGINAL_DRIVER_SHA256),
        original_normalizer=dict(path=str(ROOT / 'scripts/fr_normalization.pre_portable_identity_20261031.py'), sha256=ORIGINAL_NORMALIZER_SHA256),
        portable_driver=dict(path=str(ROOT / 'scripts/fr_assembly.py'),
                             sha256=sha(ROOT / 'scripts/fr_assembly.py')),
        portable_normalizer=dict(path=str(ROOT / 'scripts/fr_normalization.py'),
                                 sha256=sha(ROOT / 'scripts/fr_normalization.py')),
    )
    if sha(Path(__file__)) != sources['portable_driver']['sha256']:
        raise RuntimeError('Executing driver differs from the reviewed portable version')
    for record in sources.values():
        if sha(record['path']) != record['sha256']:
            raise RuntimeError('Portable-identity review source changed')
    review = read_json(PORTABLE_REVIEW)
    if (review.get('status') != 'passed'
            or review.get('scope') != 'metadata_identity_comparison_only'
            or review.get('device_policy') != 'ignore_node_local_device_only'
            or review.get('scientific_method_unchanged') is not True
            or review.get('sources') != sources
            or review.get('native_validation_evidence') != dict(native_staged=staged, real_input_pilot=real_pilot)):
        raise RuntimeError('Portable-identity compatibility review is absent or unbound')
    source_hashes = {name: record['sha256'] for name, record in sources.items()}
    requirements = {
        'tests': ('scientific_ast_invariance_passed', 'portable_identity_tests_passed'),
        'independent_review': ('scientific_method_unchanged', 'cross_node_boundaries_covered'),
        'cross_node_validation': ('unchanged_identity_accepted', 'changed_identity_rejected'),
    }
    for name, fields in requirements.items():
        record = review.get(name, {})
        if set(record) != {'path', 'sha256'}:
            raise RuntimeError('Portable-identity review lacks exact evidence reference: ' + name)
        path = Path(record['path'])
        under(path, ROOT / 'metadata')
        if sha(path) != record['sha256']:
            raise RuntimeError('Portable-identity evidence changed: ' + name)
        evidence = read_json(path)
        if (evidence.get('status') != 'passed' or evidence.get('sources_sha256') != source_hashes
                or any(evidence.get(field) is not True for field in fields)):
            raise RuntimeError('Portable-identity evidence is unbound or failed: ' + name)
    return dict(path=str(PORTABLE_REVIEW), sha256=sha(PORTABLE_REVIEW))


def validate_salmon_compatibility():
    """Require the tested native C++ Salmon helper path, without replacing Trinity."""
    receipt_path = SALMON_COMPAT / 'completion.json'
    receipt = read_json(receipt_path)
    binary = SALMON_PREFIX / 'bin/salmon'
    overlay = SALMON_OVERLAY / 'salmon'
    if (receipt.get('status') != 'passed'
            or receipt.get('salmon_version') != SALMON_VERSION
            or receipt.get('overlay_bin') != str(SALMON_OVERLAY)
            or not overlay.is_symlink()
            or sorted(path.name for path in SALMON_OVERLAY.iterdir()) != ['salmon']
            or overlay.resolve(strict=True) != binary.resolve(strict=True)):
        raise RuntimeError('Compatible native Salmon validation or isolated overlay is unavailable')
    binary_sha = sha(binary)
    for key, path in (('salmon_binary', binary), ('overlay_salmon', overlay)):
        binary_stat = path.resolve(strict=True).stat()
        if receipt.get(key) != dict(path=str(path), realpath=str(path.resolve(strict=True)),
                                    sha256=binary_sha, size=binary_stat.st_size,
                                    mtime_ns=binary_stat.st_mtime_ns):
            raise RuntimeError('Compatible Salmon binary differs from its native-helper smoke receipt')
    helper = ENV / 'bin/util/support_scripts/salmon_runner.pl'
    helper_record = receipt.get('helper', {})
    if (helper_record.get('path') != str(helper)
            or helper_record.get('realpath') != str(helper.resolve(strict=True))
            or sha(helper) != helper_record.get('sha256')
            or helper.stat().st_size != helper_record.get('size')
            or helper.stat().st_mtime_ns != helper_record.get('mtime_ns')):
        raise RuntimeError('Validated native Salmon helper source changed')
    env = environment(1)
    if shutil.which('salmon', path=env['PATH']) != str(overlay):
        raise RuntimeError('Compatible Salmon does not take precedence in the native runtime')
    version = subprocess.check_output([str(overlay), '--version'], env=env,
                                      text=True, stderr=subprocess.STDOUT, timeout=20).strip()
    if version != SALMON_VERSION:
        raise RuntimeError('Actual Salmon version differs from the validated C++ release')
    quant = SALMON_COMPAT / 'native_helper_smoke/salmon_outdir/quant.sf'
    quant_record = receipt.get('quant_sf', {})
    if (receipt.get('command') != [str(helper), 'Trinity.tmp.fasta', 'both.fa', '2']
            or quant_record.get('path') != str(quant)
            or quant_record.get('sha256') != sha(quant)
            or quant_record.get('rows') != 3
            or quant_record.get('assigned_reads', 0) <= 0):
        raise RuntimeError('Compatible Salmon lacks its completed native helper smoke evidence')
    return dict(receipt_path=str(receipt_path), receipt_sha256=sha(receipt_path),
                overlay_bin=str(SALMON_OVERLAY), binary_path=str(binary),
                binary_sha256=binary_sha, version=version,
                native_helper_path=str(helper), native_helper_sha256=sha(helper),
                native_smoke_quant_sha256=sha(quant))


def validate_software():
    text = TRINITY.read_text()
    if (not re.search(r'my\s+\$VERSION\s*=\s*[\"\']Trinity-v2\.15\.2[\"\']', text)
            or 'no_distributed_trinity_exec' not in text):
        raise RuntimeError('Expected staged Trinity 2.15.2 source is unavailable')
    repair = read_json(ROOT / 'runs/parafly_repair_01/validation.json')
    probe = repair.get('corrected_probe', {})
    if (repair.get('status') != 'validated' or repair.get('fixed_sha256') != FIXED_SHA
            or sha(FIXED) != FIXED_SHA or probe.get('peak_simultaneous_tasks') != 4
            or probe.get('completed_tasks') != 8 or probe.get('restart_skipped_completed') is not True):
        raise RuntimeError('Dispatcher identity, concurrency or restart validation failed')
    salmon = validate_salmon_compatibility()
    return dict(trinity_version='2.15.2', trinity_source_sha256=sha(TRINITY),
                fixed_dispatcher=str(FIXED), fixed_dispatcher_sha256=FIXED_SHA,
                dispatcher_validation_sha256=sha(ROOT / 'runs/parafly_repair_01/validation.json'),
                salmon_compatibility=salmon)


def collect_inputs():
    synthetic = gate(ROOT / 'runs/fr_validation_02/completion.json', 'expected_library_orientation')
    orientation_review_path = ROOT / 'metadata/fr_orientation_release_review.v1.json'
    empirical = gate(orientation_review_path, 'resolved_library_type')
    orientation_review = read_json(orientation_review_path)
    raw_empirical = ROOT / 'runs/fr_orientation_validation_01/completion.json'
    if orientation_review.get('source_empirical_report') != dict(path=str(raw_empirical), sha256=sha(raw_empirical)):
        raise RuntimeError('FR orientation review is not bound to the unchanged original diagnostic report')
    real_pilot = gate(ROOT / 'runs/fr_real_input_pilot_01/completion.json', 'resolved_library_type')
    staged = gate(ROOT / 'runs/fr_validation_05/completion.json', 'resolved_library_type')
    portable_review = validate_portable_identity_compatibility(staged, real_pilot)
    software = validate_software()
    staged_result = read_json(staged['path'])
    if (staged_result.get('trinity_source_sha256') != software['trinity_source_sha256']
            or staged_result.get('driver_sha256') != ORIGINAL_DRIVER_SHA256
            or staged_result.get('phase1_exitcode') != 0
            or staged_result.get('phase2_exitcode') != 0
            or staged_result.get('phase1_checkpoints_reused') is not True
            or staged_result.get('propagated_stop_flag_inactive_in_complete_mode') is not True
            or staged_result.get('sequence_outputs_equal_to_matched_native_default') is not True):
        raise RuntimeError('Native staged-run validation lacks compatible checkpoint evidence')
    if staged_result.get('salmon_compatibility') != software['salmon_compatibility']:
        raise RuntimeError('Native staged-run validation used a different Salmon runtime')
    qc_path = ROOT / 'metadata/assembly_input_review.smartclip.v1.json'
    qc = read_json(qc_path)
    if qc.get('status') != 'approved_for_assembly' or qc.get('correction_run') != str(ROOT / 'runs/smartclip_01'):
        raise RuntimeError('Corrected-read QC review is unavailable')
    accounting = ROOT / 'runs/smartclip_01/results/correction_accounting.json'
    if sha(accounting) != ACCOUNTING_SHA:
        raise RuntimeError('Corrected source accounting differs from the reviewed cohort')
    data = read_json(accounting)
    rows = {row['sample']: row for row in data['samples']}
    if (data.get('errors') or len(data['samples']) != 12 or set(rows) != set(SAMPLES)
            or sum(row['passing_pairs'] for row in rows.values()) != SOURCE_PAIRS):
        raise RuntimeError('Corrected source cohort or paired-read accounting changed')
    normal = RUN / 'normalization/pooled'
    pool_path = normal / 'completion.json'
    pool_spec_path = normal / 'specification.json'
    pool, spec = read_json(pool_path), read_json(pool_spec_path)
    if (pool.get('status') != 'passed' or pool.get('stage') != 'pool'
            or pool.get('strand_mode') != 'FR' or pool.get('includes_orphans') is not False
            or pool.get('spec_sha256') != sha(pool_spec_path)
            or pool.get('software', {}).get('trinity_source_sha256') != software['trinity_source_sha256']
            or not 0 < pool.get('normalized_pairs', 0) <= SOURCE_PAIRS):
        raise RuntimeError('A compatible passed pooled FR normalization is required')
    if (pool['provenance'].get('fr_validation') != synthetic
            or pool['provenance'].get('fr_empirical_orientation') != empirical
            or pool['provenance'].get('corrected_accounting', {}).get('sha256') != ACCOUNTING_SHA):
        raise RuntimeError('Pooled normalization gates or source cohort changed')
    implementation_gates = dict(
        fr_real_input_pilot_01=real_pilot, fr_validation_05=staged,
    )
    if pool['provenance'].get('implementation_gates') != implementation_gates:
        raise RuntimeError('Normalization implementation-gate identities changed')
    expected_per_library = {str(RUN / 'normalization/per_sample' / sample / 'completion.json') for sample in SAMPLES}
    if (len(spec['per_library_receipts']) != 12
            or {value['path'] for value in spec['per_library_receipts']} != expected_per_library):
        raise RuntimeError('Pooled specification must bind all twelve per-library receipts')
    for record in spec['per_library_receipts']:
        under(record['path'], RUN / 'normalization/per_sample')
        if sha(record['path']) != record['sha256']:
            raise RuntimeError('A per-library normalization receipt changed')
    paired = [pool['left'], pool['right']]
    if len(pool['output_identities']) != 2:
        raise RuntimeError('Expected exactly two pooled mate identities')
    for path, expected in zip(paired, pool['output_identities']):
        under(path, normal)
        if not shared_identity_equal(normalizer_identity(path), expected):
            raise RuntimeError('Pooled FASTQ identity changed')
    orphan_path = RUN / 'assembly_inputs/orphans/completion.json'
    orphans = read_json(orphan_path)
    if (orphans.get('status') != 'passed' or orphans.get('orphan_reads') != SOURCE_ORPHANS
            or orphans.get('source_accounting_sha256') != ACCOUNTING_SHA
            or orphans.get('manual_reverse_complement') is not False
            or orphans.get('normalization_applied') is not False
            or orphans.get('additional_filtering') is not False):
        raise RuntimeError('All native-side corrected orphans must be verified')
    by_mate = {value['mate']: value for value in orphans['results']}
    if len(orphans['results']) != 2 or set(by_mate) != {1, 2}:
        raise RuntimeError('Expected exactly one orphan file for each mate side')
    orphan_files, counts = [], []
    for mate in (1, 2):
        value = by_mate[mate]
        path = RUN / f'assembly_inputs/orphans/all.orphan_R{mate}.fastq.gz'
        per_sample = {name: rows[name]['orphan_read_counts'][f'orphan_R{mate}'] for name in SAMPLES}
        if (value.get('path') != str(path) or value.get('per_sample') != per_sample
                or value.get('reads') != sum(per_sample.values())
                or value.get('strand') != ('F' if mate == 1 else 'R')
                or value.get('reverse_complemented') is not False
                or value.get('sequence_quality_order_and_original_title_verified') is not True
                or not shared_identity_equal(orphan_identity(path), value.get('output_identity')) or sha(path) != value.get('sha256')):
            raise RuntimeError('Orphan identity, native orientation or accounting mismatch')
        if len(value['sources']) != 12 or {s['sample'] for s in value['sources']} != set(SAMPLES):
            raise RuntimeError('Orphan source cohort is incomplete')
        for source in value['sources']:
            expected = rows[source['sample']]['outputs'][f'orphan_R{mate}']
            if source['path'] != expected or not shared_identity_equal(orphan_identity(expected), source['identity']):
                raise RuntimeError('Corrected orphan source identity changed')
        orphan_files.append(str(path))
        counts.append(value['reads'])
    return dict(
        strand_mode='FR', left=[paired[0], orphan_files[0]], right=[paired[1], orphan_files[1]],
        normalized_pairs=pool['normalized_pairs'], orphan_reads_by_mate=counts,
        orphan_reads=sum(counts), expected_assembly_reads=2 * pool['normalized_pairs'] + sum(counts),
        input_identities=[portable_identity(path) for path in [*paired, *orphan_files]],
        receipts={str(path): sha(path) for path in [pool_path, pool_spec_path, orphan_path, qc_path]},
        gates=dict(synthetic=synthetic, empirical_orientation=empirical,
                   real_input_pilot=real_pilot, native_staged=staged, portable_identity_review=portable_review),
        source_accounting_sha256=ACCOUNTING_SHA, software=software,
        normalization='Paired reads only: per-library then pooled FR 200x; every corrected orphan added on its native mate side without normalization',
        salmon_expression_filtering='Native default retained; preserve and separately describe the pre-filter aggregate',
        no_artificial_mates='GELFR_SAMPLE_P, O1 and O2 core namespaces are disjoint',
        quantification='Use the original corrected per-sample paired and orphan reads, never assembly-normalized reads',
    )


def build_command(left, right, output, cpus, memory_gib=200, stage='phase1', dispatcher=None):
    if stage not in {'phase1', 'phase2'} or (stage == 'phase2' and dispatcher is None):
        raise RuntimeError('Invalid stage or missing phase-two dispatcher')
    result = [str(TRINITY), '--seqType', 'fq', '--left', ','.join(map(str, left)),
              '--right', ','.join(map(str, right)), '--SS_lib_type', 'FR',
              '--no_normalize_reads', '--CPU', str(cpus), '--max_memory', f'{memory_gib}G',
              '--min_contig_length', '200', '--no_version_check',
              '--no_cleanup', '--output', str(output)]
    return result + ([STOP] if stage == 'phase1' else ['--grid_exec', str(dispatcher)])


def scientific_command(command):
    result = list(command)
    for option, takes_value in ((STOP, False), ('--grid_exec', True), ('--CPU', True)):
        if option in result:
            index = result.index(option)
            del result[index:index + (2 if takes_value else 1)]
    return result


def dispatcher(path, cpus):
    if sha(FIXED) != FIXED_SHA:
        raise RuntimeError('Validated dispatcher binary changed')
    text = ('#!/bin/bash\nset -euo pipefail\ntest "$#" -eq 1\n'
            f'test "${{SLURM_CPUS_PER_TASK:-0}}" -eq {cpus}\n'
            f'exec {shlex.quote(str(FIXED))} -c "$1" -CPU {cpus} -v -shuffle\n')
    with path.open('x') as handle:
        handle.write(text)
    path.chmod(0o550)
    return path


def environment(cpus):
    value = os.environ.copy()
    value['PATH'] = os.pathsep.join((str(SALMON_OVERLAY), str(ENV / 'bin/trinity-plugins/BIN'),
                                    str(ENV / 'bin'), value.get('PATH', '')))
    value.pop('JAVA_HOME', None)
    value.pop('JAVA_CMD', None)
    value['OMP_NUM_THREADS'] = str(cpus)
    value['OPENBLAS_NUM_THREADS'] = '1'
    # Preserve BASH_ENV and other inherited settings: the native tests validate
    # this environment. Do not add untested shell-startup changes here.
    return value


def fastq_records(path):
    path = Path(path)
    with path.open('rb') as probe:
        zipped = probe.read(2) == b'\x1f\x8b'
    opener = gzip.open if zipped else open
    # These derived files are emitted in the standard four-line format by the
    # pinned native normalizer or the fully verified orphan writer.
    with opener(path, 'rt', encoding='ascii') as handle:
        while True:
            title = handle.readline()
            if not title:
                return
            sequence, plus, quality = [handle.readline().rstrip('\r\n') for _ in range(3)]
            if (not title.startswith('@') or not plus.startswith('+') or not sequence
                    or len(sequence) != len(quality)):
                raise RuntimeError('Malformed derived FASTQ: ' + str(path))
            yield title[1:].rstrip('\r\n'), sequence, quality


def fasta_records(path):
    title, parts = None, []
    with Path(path).open(encoding='ascii') as handle:
        for line in handle:
            if line.startswith('>'):
                if title is not None:
                    yield title, ''.join(parts)
                title, parts = line[1:].split()[0], []
            else:
                sequence = line.strip()
                if title is None and sequence:
                    raise RuntimeError('FASTA sequence precedes its header')
                parts.append(sequence)
        if title is not None:
            yield title, ''.join(parts)


def prepared_read_check(output, inputs):
    """Compare every prepared read to its native FASTQ, reversing R2 once."""
    def expected():
        for mate, paths in ((1, inputs['left']), (2, inputs['right'])):
            for path in paths:
                for title, sequence, _quality in fastq_records(path):
                    oriented = sequence if mate == 1 else sequence.translate(COMPLEMENT)[::-1]
                    yield title.split()[0], oriented.upper()
    count = 0
    digest = hashlib.sha256()
    for count, (observed, original) in enumerate(itertools.zip_longest(fasta_records(output / 'both.fa'), expected()), 1):
        if observed is None or original is None or (observed[0], observed[1].upper()) != original:
            raise RuntimeError('FR prepared-read identity/orientation mismatch at record ' + str(count))
        for field in original:
            data = field.encode('ascii')
            digest.update(len(data).to_bytes(8, 'big'))
            digest.update(data)
    if count != inputs['expected_assembly_reads']:
        raise RuntimeError('Prepared-read count differs from the complete paired-plus-orphan manifest')
    return dict(reads=count, logical_record_sha256=digest.hexdigest(),
                every_native_sequence_and_identifier_verified=True, R2_reverse_complemented_exactly_once=True)


def partition_checkpoints(output):
    required = ['recursive_trinity.cmds', 'recursive_trinity.cmds.ok',
                'partitioned_reads.files.list', 'partitioned_reads.files.list.ok',
                'both.fa', 'both.fa.ok', 'left.fa.ok', 'right.fa.ok']
    if not all((output / name).is_file() for name in required):
        raise RuntimeError('Required native phase-one checkpoints are missing')
    commands = output / 'recursive_trinity.cmds'
    count = 0
    inherited_outer_stop = 0
    with commands.open() as handle:
        for count, line in enumerate(handle, 1):
            args = shlex.split(line)
            if (args.count('--SS_lib_type') != 1
                    or args[args.index('--SS_lib_type') + 1] != 'F'
                    or '--run_as_paired' not in args or args.count('--trinity_complete') != 1
                    or args.count(STOP) > 1):
                raise RuntimeError('Partition is not explicitly forward-oriented and paired-aware')
            # Native write_trinity_partitioned_cmds propagates the outer stop
            # option. Complete mini-assemblies bypass run_recursive_trinity,
            # where that option is checked. Native validation05 tests this
            # exact inherited option against a matched copy without it.
            inherited_outer_stop += int(STOP in args)
            if args.count('--single') != 1 or args.count('--output') != 1:
                raise RuntimeError('Malformed native recursive command')
            single = Path(args[args.index('--single') + 1])
            if (not single.is_relative_to(output / 'read_partitions')
                    or args[args.index('--output') + 1] != str(single) + '.out'):
                raise RuntimeError('Partition command escapes the new FR output')
    if not count:
        raise RuntimeError('Native phase one produced an empty command list')
    return dict(partitions=count, commands_sha256=sha(commands),
                partition_list_sha256=sha(output / 'partitioned_reads.files.list'),
                prepared_fasta_identity=portable_identity(output / 'both.fa'),
                inherited_outer_stop_flags=inherited_outer_stop,
                phase2_library_orientation='F', every_partition_command_verified=True)


def run_native(command, logfile, cpus):
    with logfile.open('x') as log:
        result = subprocess.run(command, cwd=RUN, env=environment(cpus),
                                stdout=log, stderr=subprocess.STDOUT)
    return result.returncode


def final_fasta_stats(path):
    seen, total, minimum, maximum = set(), 0, None, 0
    allowed = set('ACGTNRYKMSWBDHV')
    for name, sequence in fasta_records(path):
        if name in seen or len(sequence) < 200 or not set(sequence.upper()) <= allowed:
            raise RuntimeError('Malformed, duplicate or unexpectedly short final transcript')
        seen.add(name)
        length = len(sequence)
        total += length
        minimum = length if minimum is None else min(minimum, length)
        maximum = max(maximum, length)
    if not seen:
        raise RuntimeError('Final assembly contains no transcripts')
    return dict(transcripts=len(seen), total_bases=total, min_length=minimum,
                max_length=maximum, fasta=str(path), sha256=sha(path))


def interrupted(signum, _frame):
    raise RuntimeError('Stage interrupted by signal ' + str(signum) + '; checkpoints preserved')


def verified_prior_timeout(job):
    if not job.isdigit():
        raise RuntimeError('A numeric prior phase-two job ID is required')
    queued = subprocess.check_output(['squeue', '-h', '-j', job, '-o', '%T'], text=True, timeout=20)
    if queued.strip():
        raise RuntimeError('Prior allocation is still active or completing')
    output = subprocess.check_output(
        ['sacct', '-j', job, '-X', '-n', '-P', '--format=JobIDRaw,State'], text=True, timeout=20)
    states = [row.split('|')[1].split()[0].rstrip('+') for row in output.splitlines()
              if row.strip() and row.split('|')[0] == job]
    if states != ['TIMEOUT']:
        raise RuntimeError('Automatic inspected-method resumption permits TIMEOUT only; got ' + repr(states))
    return 'TIMEOUT'


def completed_snapshot():
    path = OUT / 'recursive_trinity.cmds.completed'
    if not path.exists():
        return dict(exists=False, size=0, records=0, sha256=None)
    with path.open('rb') as handle:
        records = sum(1 for _line in handle)
    return dict(exists=True, size=path.stat().st_size, records=records, sha256=sha(path))


def check_completed_prefix(before):
    after = completed_snapshot()
    if after['records'] < before['records'] or after['size'] < before['size']:
        raise RuntimeError('Phase-two completion history shrank')
    if before['exists']:
        digest = hashlib.sha256()
        remaining = before['size']
        with (OUT / 'recursive_trinity.cmds.completed').open('rb') as handle:
            while remaining:
                block = handle.read(min(8 * 1024 ** 2, remaining))
                if not block:
                    raise RuntimeError('Incomplete historical command prefix')
                digest.update(block)
                remaining -= len(block)
        if digest.hexdigest() != before['sha256']:
            raise RuntimeError('Existing completed-command history was rewritten')
    return after


def verified_existing_completion(inputs):
    receipt = RUN / 'completion.json'
    fasta = Path(str(OUT) + '.Trinity.fasta')
    if not receipt.exists():
        if fasta.exists():
            raise RuntimeError('A final FASTA exists without a verified completion receipt; inspect before resuming')
        return None
    value = read_json(receipt)
    if (value.get('status') != 'complete_pending_assembly_qc'
            or value.get('resolved_library_type') != 'FR' or value.get('SS_lib_type') != 'FR'
            or value.get('fasta') != str(fasta)
            or read_json(RUN / 'assembly_inputs.json') != inputs):
        raise RuntimeError('Existing completion is incompatible with this FR run')
    stats = final_fasta_stats(fasta)
    if any(value.get(key) != observed for key, observed in stats.items()):
        raise RuntimeError('Existing final FASTA disagrees with its completion receipt')
    unfiltered = OUT / 'Trinity.tmp.fasta'
    expected_unfiltered = value.get('unfiltered_reconstruction', {})
    if expected_unfiltered.get('fasta') != str(unfiltered):
        raise RuntimeError('Existing completion lacks its retained unfiltered aggregate')
    unfiltered_stats = final_fasta_stats(unfiltered)
    if any(expected_unfiltered.get(key) != observed for key, observed in unfiltered_stats.items()):
        raise RuntimeError('Existing unfiltered aggregate disagrees with its receipt')
    return value


def execute_main(exit_stack):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=('phase1', 'phase2'))
    parser.add_argument('--resume', action='store_true', help='Resume an identical phase-two run after a verified TIMEOUT')
    parser.add_argument('--previous-job', help='Terminal TIMEOUT job whose immutable phase-two receipt is being continued')
    args = parser.parse_args()
    stage = args.stage
    if args.resume != bool(args.previous_job) or (args.resume and stage != 'phase2'):
        parser.error('--resume and --previous-job must be supplied together for phase2 only')
    cpus = 64 if stage == 'phase1' else 32
    job = os.environ.get('SLURM_JOB_ID', '')
    if (not job.isdigit() or int(os.environ.get('SLURM_CPUS_PER_TASK', '0')) != cpus
            or int(os.environ.get('SLURM_MEM_PER_NODE', '0')) < 384 * 1024
            or int(os.environ.get('SLURM_JOB_NUM_NODES', '1')) != 1):
        raise RuntimeError('Expected a single-node Slurm allocation with prescribed CPU/RAM resources')
    RUN.mkdir(exist_ok=True)
    lock = exit_stack.enter_context((RUN / '.assembly.execution.lock').open('a'))
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    inputs = collect_inputs()
    if stage == 'phase2' and verified_existing_completion(inputs):
        print(json.dumps(dict(status='already_verified_complete', stage=stage, job_id=job)), flush=True)
        lock.close()
        return
    prior, previous_attempt = None, None
    if stage == 'phase1':
        directory = RUN / 'assembly_phase1'
    else:
        prior = read_json(RUN / 'assembly_phase1/completion.json')
        if (prior.get('status') != 'passed_phase1_pending_phase2'
                or prior.get('strand_mode') != 'FR' or prior.get('returncode') != 0
                or prior.get('driver_sha256') != sha(Path(__file__))
                or read_json(RUN / 'assembly_inputs.json') != inputs):
            raise RuntimeError('A passed, compatible FR phase-one receipt and immutable inputs are required')
        if partition_checkpoints(OUT) != prior['checkpoints']:
            raise RuntimeError('Native phase-one checkpoint identities changed')
        attempts = RUN / 'assembly_phase2/attempts'
        existing = sorted(attempts.iterdir()) if attempts.exists() else []
        if args.resume:
            if args.previous_job == job:
                raise RuntimeError('Current and prior allocation IDs must differ')
            verified_prior_timeout(args.previous_job)
            previous_path = attempts / args.previous_job / 'completion.json'
            previous_attempt = read_json(previous_path)
            if (previous_attempt.get('job_id') != args.previous_job
                    or previous_attempt.get('stage') != 'phase2'
                    or previous_attempt.get('driver_sha256') != sha(Path(__file__))
                    or previous_attempt.get('input_manifest') != inputs
                    or previous_attempt.get('status') not in {'running', 'failed_or_interrupted_checkpoints_preserved'}):
                raise RuntimeError('Prior TIMEOUT receipt is not a compatible attempted FR phase-two run')
            pointer = read_json(RUN / 'assembly_phase2/completion.json')
            if not existing or pointer.get('job_id') != args.previous_job:
                raise RuntimeError('Requested timeout is not the latest recorded phase-two attempt')
        elif existing:
            raise RuntimeError('A phase-two attempt already exists; explicit verified TIMEOUT resumption is required')
        elif completed_snapshot()['records']:
            raise RuntimeError('Unregistered completed partitions exist before the first recorded phase-two attempt')
        attempts.mkdir(parents=True, exist_ok=True)
        directory = attempts / job
    directory.mkdir(exist_ok=False)
    receipt_path = directory / 'completion.json'
    receipt = dict(status='preflight', stage=stage, job_id=job, started_at=now(),
                   cpus=cpus, scheduler_memory_gib=384, component_memory_hint_gib=200,
                   driver_sha256=sha(Path(__file__)), BASH_ENV=os.environ.get('BASH_ENV'),
                   local_input_identity_observations=[identity(path) for path in inputs['left'] + inputs['right']],
                   automatic_job_submission=False, automatic_downstream_release=False)
    def persist():
        save(receipt_path, receipt)
        if stage == 'phase2':
            # This pointer may advance; every full historical attempt remains
            # immutable under attempts/JOB_ID, including its command and log.
            save(RUN / 'assembly_phase2/completion.json', dict(receipt, attempt_receipt=str(receipt_path)))
    persist()
    signal.signal(signal.SIGTERM, interrupted)
    signal.signal(signal.SIGINT, interrupted)
    try:
        if stage == 'phase1':
            if OUT.exists() or Path(str(OUT) + '.Trinity.fasta').exists():
                raise RuntimeError('Fresh FR phase one refuses pre-existing assembly outputs')
            if (RUN / 'assembly_inputs.json').exists():
                raise RuntimeError('Refusing to overwrite an existing assembly-input manifest')
            save(RUN / 'assembly_inputs.json', inputs)
            command = build_command(inputs['left'], inputs['right'], OUT, cpus, stage=stage)
        else:
            wrapper = dispatcher(directory / 'dispatch.sh', cpus)
            command = build_command(inputs['left'], inputs['right'], OUT, cpus,
                                    stage=stage, dispatcher=wrapper)
            if scientific_command(command) != scientific_command(prior['command']):
                raise RuntimeError('Phase-two invocation changes the recorded scientific method')
            receipt['phase1_receipt_sha256'] = sha(RUN / 'assembly_phase1/completion.json')
            receipt['dispatcher_wrapper_sha256'] = sha(wrapper)
            receipt['completed_commands_before'] = completed_snapshot()
            if previous_attempt:
                if (scientific_command(previous_attempt['command']) != scientific_command(command)
                        or sha(Path(previous_attempt['command'][previous_attempt['command'].index('--grid_exec') + 1]))
                        != previous_attempt['dispatcher_wrapper_sha256']):
                    raise RuntimeError('Prior method or dispatcher wrapper changed')
                receipt['resumed_after_job'] = args.previous_job
                receipt['resumed_after_state'] = 'TIMEOUT'
                receipt['prior_attempt_receipt_sha256'] = sha(
                    RUN / 'assembly_phase2/attempts' / args.previous_job / 'completion.json')
        receipt.update(status='running', command=command, strand_mode='FR', input_manifest=inputs)
        save(directory / 'command.json', command)
        if stage == 'phase2':
            if (RUN / 'command.json').exists():
                if (not args.resume or scientific_command(read_json(RUN / 'command.json'))
                        != scientific_command(command)):
                    raise RuntimeError('Existing final-stage command differs or resumption was not explicit')
            save(RUN / 'command.json', command)
        persist()
        receipt['returncode'] = run_native(command, directory / 'trinity.log', cpus)
        if receipt['returncode'] != 0:
            raise RuntimeError('Native Trinity exited nonzero; inspect the retained log and checkpoints')
        if collect_inputs() != inputs:
            raise RuntimeError('Input identities changed during assembly')
        checkpoints = partition_checkpoints(OUT)
        if stage == 'phase1':
            with (directory / 'trinity.log').open() as log:
                if not any('Stopping here due to --no_distributed_trinity_exec' in line for line in log):
                    raise RuntimeError('Phase-one log lacks the intentional native stop marker')
            if Path(str(OUT) + '.Trinity.fasta').exists():
                raise RuntimeError('Phase one unexpectedly produced a final assembly')
            receipt['prepared_read_validation'] = prepared_read_check(OUT, inputs)
            receipt.update(status='passed_phase1_pending_phase2', checkpoints=checkpoints,
                           finished_at=now(), final_assembly_created=False)
        else:
            if checkpoints != prior['checkpoints']:
                raise RuntimeError('Phase-two continuation changed phase-one checkpoints')
            receipt['completed_commands_after'] = check_completed_prefix(receipt['completed_commands_before'])
            stats = final_fasta_stats(Path(str(OUT) + '.Trinity.fasta'))
            unfiltered = OUT / 'Trinity.tmp.fasta'
            if not unfiltered.is_file() or not unfiltered.stat().st_size:
                raise RuntimeError('The expected pre-Salmon aggregate is missing; preserve outputs for inspection')
            unfiltered_stats = final_fasta_stats(unfiltered)
            completion = dict(status='complete_pending_assembly_qc', job_id=job, strand_mode='FR',
                              resolved_library_type='FR', SS_lib_type='FR',
                              fasta_path=stats['fasta'],
                              output_directory=str(OUT), checkpoints_retained=True,
                              input_manifest=str(RUN / 'assembly_inputs.json'),
                              phase1_receipt=str(RUN / 'assembly_phase1/completion.json'),
                              phase2_receipt=str(receipt_path), scientific_command=scientific_command(command),
                              salmon_expression_filtering='Native default; final FASTA is coverage-filtered',
                              unfiltered_reconstruction=unfiltered_stats,
                              normalization=inputs['normalization'], taxonomic_filtering=False,
                              quantification_reads=inputs['quantification'], **stats)
            if (RUN / 'completion.json').exists():
                raise RuntimeError('Refusing to overwrite an existing final completion receipt')
            save(RUN / 'completion.json', completion)
            receipt.update(status='complete_pending_assembly_qc', checkpoints=checkpoints,
                           finished_at=now(), final_fasta=stats)
        persist()
        print(json.dumps(dict(status=receipt['status'], stage=stage, job_id=job,
                              output_directory=str(OUT), completion_receipt=str(receipt_path))), flush=True)
    except BaseException as error:
        receipt.update(status='failed_or_interrupted_checkpoints_preserved', error=str(error),
                       error_type=type(error).__name__, finished_at=now())
        persist()
        raise
    finally:
        lock.close()


def main():
    with contextlib.ExitStack() as stack:
        execute_main(stack)


if __name__ == '__main__':
    main()
