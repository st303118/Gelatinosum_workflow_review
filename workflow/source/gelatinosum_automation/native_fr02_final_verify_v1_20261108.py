#!/usr/bin/env python3
"""Read-only, restartable integrity inspection of the native FR02 output.

Nothing here executes Trinity, changes scientific files, or controls Slurm.
Only the explicitly supplied, fresh receipt directory is written. The caller
must bind this source and its immutable JSON plan by SHA256. Required plan:
  schema: native_fr02_final_verification_plan_v1
  verifier_sha256, job_id, run, output, expected_commands, expected_reads
  component_audit_scope: deterministic_bounded_sample; component_sample_size:64
  bindings: {registered_plan, launch, latest_attempt, start, result, accounting,
             inputs, readiness, smoke, cleanup, correction, failed_proof}
    Each binding is {path, sha256}. Accounting is a captured JSON record with
    schema native_fr02_terminal_scheduler_evidence_v1, job_id, observed_utc,
    sacct:{rc,out,fields:[JobIDRaw,State,ExitCode,...]}, squeue:{rc,out}.
  sources: {worker, driver, trinity, dispatcher, smoke, salmon_binary,
            fixed_dispatcher, aggregator, filter, salmon_runner, bash_env}
    Each source is {path, sha256}; native helper pins below are mandatory.

Progress is committed in bounded record batches, with SQLite-backed exact
membership and sequence hashes. Component filesystem checks cover only the
explicit deterministic sample; every aggregate DN token must still belong to
the full requested command set. A checkpoint binds the complete database and
an immutable batch receipt. Interrupted/unconfirmed database writes fail closed;
they are never silently adopted. Use a new receipt directory if that occurs.
No cross-node st_dev comparison is made. Absent component FASTAs are explicitly
native-reported no-final outcomes, not independently reconstructed zero proofs.
"""
from __future__ import annotations

import argparse
import contextlib
import datetime
import fcntl
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shlex
import sqlite3
import stat
import time

SCHEMA = 'native_fr02_final_verification_v1'
PLAN_SCHEMA = 'native_fr02_final_verification_plan_v1'
PINNED = {
    'worker': 'f88d6526c0aa46a8ed8fe65ec1b4eb590ab2c911f78cc38680cdde7e465370b2',
    'driver': 'd3063a79b822a3f2981ae4b74fe93759a71262090549907cf7361320534f1605',
    'trinity': 'e5de51804ee71d937f5384810b7baf97431079af8df00c6d31e43f49f3109bee',
    'smoke': 'a709cb91b0f1e4c131fa6c92651dd0781c4952903a9cd0ef78ea0af174511056',
    'salmon_binary': '44d2b1d166be1b9bdd4effd7bc9a205f99ce93c13587bc606597877414df9235',
    'fixed_dispatcher': '8564ecd7796ae97106061f9fd792bb01f61fee96a4983967cb6a3afaeb1da272',
    'aggregator': 'c9b9a73b8267b9898a1fb50b838d6d188e08c7b4d25af9ed61b59c51799277e6',
    'filter': '8c4eefaf19130e5d9235844a64b714275af0e117318f60bd0d38125ca651dd87',
    'salmon_runner': 'ffd7483c769e7f4eaed2f778f64834ae47bd3f341eeb1250ed594b8e37edfb5b',
}
BINDINGS = ('registered_plan', 'launch', 'latest_attempt', 'start', 'result',
            'accounting', 'inputs', 'readiness', 'smoke', 'cleanup', 'correction', 'failed_proof')
SOURCES = (*PINNED, 'dispatcher', 'bash_env')
DNA = frozenset(b'ACGTRYKMSWBDHVNacgtrykmswbdhvn')
MAX_LINE = 8 * 1024**2
MAX_SEQUENCE = 64 * 1024**2


def require(ok, message):
    if not ok:
        raise RuntimeError(message)


def now():
    return datetime.datetime.now(datetime.timezone.utc).isoformat()


def encode(value):
    return (json.dumps(value, sort_keys=True, separators=(',', ':'), allow_nan=False) + '\n').encode()


def canonical(path):
    path = Path(path)
    require(path.is_absolute() and '..' not in path.parts and str(path) == os.fspath(path),
            'Noncanonical absolute path')
    return path


def no_links(path, absent=False):
    path = canonical(path)
    for item in reversed((path, *path.parents)):
        try:
            mode = item.lstat().st_mode
        except FileNotFoundError:
            require(absent, 'Missing path: ' + str(item))
            continue
        require(not stat.S_ISLNK(mode), 'Symlink evidence path: ' + str(item))
    return path


def identity(path):
    path = no_links(path)
    value = path.lstat()
    require(stat.S_ISREG(value.st_mode), 'Expected regular file: ' + str(path))
    return dict(path=str(path), inode=value.st_ino, size=value.st_size,
                mtime_ns=value.st_mtime_ns, mode=value.st_mode)


@contextlib.contextmanager
def opened(path):
    before = identity(path)
    fd = os.open(path, os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK)
    with os.fdopen(fd, 'rb') as handle:
        value = os.fstat(handle.fileno())
        observed = dict(path=str(path), inode=value.st_ino, size=value.st_size,
                        mtime_ns=value.st_mtime_ns, mode=value.st_mode)
        require(observed == before, 'Path changed before open: ' + str(path))
        yield handle
        value = os.fstat(handle.fileno())
        after = dict(path=str(path), inode=value.st_ino, size=value.st_size,
                     mtime_ns=value.st_mtime_ns, mode=value.st_mode)
    require(before == after == identity(path), 'File changed during inspection: ' + str(path))


def digest(path):
    h = hashlib.sha256()
    with opened(path) as handle:
        for block in iter(lambda: handle.read(1024**2), b''):
            h.update(block)
    return h.hexdigest()


def bound(record, json_value=False):
    require(isinstance(record, dict) and set(record) >= {'path', 'sha256'}
            and re.fullmatch('[0-9a-f]{64}', record['sha256']), 'Malformed SHA-bound evidence')
    require(digest(record['path']) == record['sha256'], 'Evidence SHA differs: ' + record['path'])
    if json_value:
        require(identity(record['path'])['size'] <= 64 * 1024**2, 'Oversized JSON evidence')
        with opened(record['path']) as handle:
            return json.load(handle)
    return record


def runtime_links(path):
    """Observed lexical links for an explicitly pinned runtime-only source."""
    path = canonical(path)
    links = [dict(path=str(item), target=os.readlink(item))
             for item in reversed((path, *path.parents)) if item.is_symlink()]
    return dict(resolved_path=str(path.resolve(strict=True)), links=links)


def bound_source(record):
    if 'link_binding' not in record:
        return bound(record)
    before = runtime_links(record['path'])
    require(before == record['link_binding'] and before['links'], 'Runtime link binding differs or is unnecessary')
    require(digest(before['resolved_path']) == record['sha256'], 'Resolved runtime source SHA differs')
    require(runtime_links(record['path']) == before, 'Runtime source links changed during read')
    return record


def write_new(path, value):
    no_links(path.parent)
    with path.open('xb') as handle:
        handle.write(encode(value))
        handle.flush()
        os.fsync(handle.fileno())
    fd = os.open(path.parent, os.O_RDONLY | os.O_DIRECTORY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


def atomic_checkpoint(folder, value):
    temporary = folder / ('checkpoint.pending.' + str(os.getpid()) + '.json')
    write_new(temporary, value)
    require(not (folder / 'checkpoint.json').is_symlink(), 'Symlink checkpoint')
    os.replace(temporary, folder / 'checkpoint.json')
    fd = os.open(folder, os.O_RDONLY | os.O_DIRECTORY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


def terminal_accounting(value, job):
    require(value.get('schema') == 'native_fr02_terminal_scheduler_evidence_v1'
            and value.get('job_id') == job and value.get('observed_utc'), 'Unbound terminal accounting capture')
    sq, sa = value.get('squeue', {}), value.get('sacct', {})
    require(sq.get('rc') == sa.get('rc') == 0 and sq.get('out') == '',
            'Native allocation is active or scheduler observation failed')
    fields = sa.get('fields', [])
    require(len(fields) == len(set(fields)) and {'JobIDRaw', 'State', 'ExitCode'} <= set(fields),
            'Accounting capture lacks explicit required columns')
    rows = {}
    for line in sa.get('out', '').splitlines():
        parts = line.split('|')
        if parts and (parts[0] == job or parts[0].startswith(job + '.')):
            require(len(parts) >= len(fields) and parts[0] not in rows, 'Malformed/duplicate exact accounting row')
            row = dict(zip(fields, parts))
            require(row['State'] == 'COMPLETED' and row['ExitCode'] == '0:0',
                    'Native allocation or step did not complete successfully')
            rows[parts[0]] = row
    require({job, job + '.batch', job + '.extern'} <= set(rows), 'Missing exact terminal native allocation/steps')
    return rows


def validate_bundle(plan):
    """Re-observe the exact frozen native launch and prerequisite evidence."""
    require(plan.get('schema') == PLAN_SCHEMA and str(plan.get('job_id', '')).isdigit(), 'Wrong verification plan schema/job')
    run, out, job = canonical(plan['run']), canonical(plan['output']), plan['job_id']
    require(run.name == 'trinity_fr_native_02' and out == run / 'trinity_out', 'Wrong native02 output namespace')
    require(type(plan.get('expected_commands')) is int and plan['expected_commands'] > 0
            and type(plan.get('expected_reads')) is int and plan['expected_reads'] > 0, 'Missing exact count contracts')
    require(plan.get('component_audit_scope') == 'deterministic_bounded_sample'
            and type(plan.get('component_sample_size')) is int and plan['component_sample_size'] == 64,
            'Only the explicitly reviewed deterministic 64-command sample is supported')
    require(plan.get('verifier_sha256') == digest(Path(__file__).absolute()), 'Verifier source differs from plan')
    refs = plan.get('bindings', {})
    require(set(refs) == set(BINDINGS), 'Exact prerequisite bindings are required')
    values = {name: bound(refs[name], True) for name in BINDINGS}
    sources = plan.get('sources', {})
    require(set(sources) == set(SOURCES), 'Missing or extra native source roles')
    for name, record in sources.items():
        bound_source(record)
        if name in PINNED:
            require(record['sha256'] == PINNED[name], 'Unreviewed native source: ' + name)
    launch, inputs, smoke, cleanup = (values[k] for k in ('launch', 'inputs', 'smoke', 'cleanup'))
    require(launch.get('run') == str(run) and launch.get('output') == str(out)
            and launch.get('first_job_id') == job and launch.get('inputs') == inputs
            and launch.get('native_component_cleanup') is True and launch.get('outer_full_cleanup') is False,
            'Launch/input/run identity differs')
    for role, key in (('worker', 'wrapper_sha256'), ('driver', 'driver_sha256'),
                      ('trinity', 'trinity_sha256'), ('dispatcher', 'dispatcher_sha256')):
        require(launch.get('sources', {}).get(key) == sources[role]['sha256'], 'Launch native source differs')
    require(launch.get('dispatcher_sha256') == sources['dispatcher']['sha256']
            and launch.get('environment', {}).get('BASH_ENV_sha256') == sources['bash_env']['sha256']
            and launch['environment'].get('BASH_ENV') == sources['bash_env']['path'], 'Dispatcher/shell environment differs')
    args = launch.get('command', [])
    require(isinstance(args, list) and args and args[0] == sources['trinity']['path'], 'Wrong native command executable')
    for option, value in (('--seqType', 'fq'), ('--SS_lib_type', 'FR'), ('--CPU', '32'),
                          ('--max_memory', '200G'), ('--min_contig_length', '200'),
                          ('--output', str(out)), ('--grid_exec', sources['dispatcher']['path']),
                          ('--left', ','.join(inputs['left'])), ('--right', ','.join(inputs['right']))):
        require(args.count(option) == 1 and args[args.index(option) + 1] == value, 'Native scientific command differs: ' + option)
    require('--no_normalize_reads' in args and not {'--no_cleanup', '--full_cleanup', '--no_salmon'} & set(args),
            'Native default method/cleanup changed')
    expected_command = [sources['trinity']['path'], '--seqType', 'fq', '--left', ','.join(inputs['left']),
                        '--right', ','.join(inputs['right']), '--SS_lib_type', 'FR', '--no_normalize_reads',
                        '--CPU', '32', '--max_memory', '200G', '--min_contig_length', '200',
                        '--no_version_check', '--output', str(out), '--grid_exec', sources['dispatcher']['path']]
    require(args == expected_command, 'Native launch contains additional or reordered scientific options')
    require(inputs.get('strand_mode') == 'FR' and inputs.get('expected_assembly_reads') == plan['expected_reads']
            and 2 * inputs.get('normalized_pairs', -1) + inputs.get('orphan_reads', -1) == plan['expected_reads'],
            'Prepared source accounting differs')
    for item in inputs.get('input_identities', []):
        current = identity(item['path'])
        require(all(current[key] == item[key] for key in ('inode', 'mtime_ns', 'size'))
                and item.get('resolved', item['path']) == item['path'], 'Prepared read identity changed')
    require(set(inputs['left'] + inputs['right']) == {x['path'] for x in inputs['input_identities']}, 'Prepared read identities incomplete')
    for path, sha in inputs.get('receipts', {}).items():
        bound(dict(path=path, sha256=sha))
    for record in inputs.get('gates', {}).values():
        bound(record)
    software = inputs.get('software', {})
    require(software.get('trinity_source_sha256') == sources['trinity']['sha256']
            and software.get('fixed_dispatcher_sha256') == sources['fixed_dispatcher']['sha256']
            and software.get('fixed_dispatcher') == sources['fixed_dispatcher']['path'], 'Prepared software binding differs')
    compat = software.get('salmon_compatibility', {})
    require(compat.get('version') == 'salmon 1.10.3' and compat.get('binary_sha256') == sources['salmon_binary']['sha256']
            and compat.get('native_helper_sha256') == sources['salmon_runner']['sha256']
            and compat.get('binary_path') == sources['salmon_binary']['path']
            and compat.get('native_helper_path') == sources['salmon_runner']['path'], 'Compatible default Salmon differs')
    bound(dict(path=compat['receipt_path'], sha256=compat['receipt_sha256']))
    for key, ref_name in (('prelaunch_smoke', 'smoke'), ('cleanup_milestone', 'cleanup'), ('readiness', 'readiness')):
        ref = launch.get(key, {})
        require(all(ref.get(k) == refs[ref_name][k] for k in ('path', 'sha256')), 'Launch prerequisite binding differs: ' + key)
    require(smoke.get('schema') == 'fr_native_default_cleanup_restart_smoke_v3' and smoke.get('status') == 'passed'
            and smoke.get('job_id') == job and smoke.get('source_sha256') == sources['smoke']['sha256']
            and smoke.get('source_path') == sources['smoke']['path']
            and launch['prelaunch_smoke'].get('source_path') == sources['smoke']['path']
            and launch['prelaunch_smoke'].get('source_sha256') == sources['smoke']['sha256']
            and launch['prelaunch_smoke'].get('job_id') == job, 'Actual passed v3 smoke absent')
    for key in ('successful_child_workdirs_removed', 'default_salmon_completed', 'identical_second_invocation_scientific_evidence_unchanged',
                'inputs_unchanged', 'prepared_fasta_matches_validated_input', 'native_filter_selection_verified',
                'dispatcher_invoked_on_restart', 'aggregate_mtime_refresh_permitted'):
        require(smoke.get(key) is True, 'Actual native v3 smoke gate failed: ' + key)
    require(type(smoke.get('second_invocation_child_commands_executed')) is int
            and smoke['second_invocation_child_commands_executed'] == 0, 'Smoke restart executed child commands')
    require(cleanup.get('schema') == 'fr_closed_wave_cleanup_milestone_v2'
            and cleanup.get('status') == 'quota_headroom_milestone_reached'
            and cleanup.get('job_id') == launch['cleanup_milestone'].get('job_id')
            and cleanup.get('remaining_scope_deferred') is True and cleanup.get('full_original_sweep_complete') is False,
            'Cleanup milestone identity/scope differs')
    for key in ('quota', 'quota_confirmation'):
        q = cleanup.get(key, {})
        require(q.get('hard') == 20000000 and type(q.get('used')) is int
                and q.get('free') == 20000000 - q['used'] and q['free'] >= 4000000, 'Cleanup lacks both launch headroom readings')
    correction, failed = values['correction'], values['failed_proof']
    require(correction.get('status') == 'reviewed_validation_contract_correction'
            and correction.get('decision') == 'native_restart_semantics_v3'
            and correction.get('native_scientific_method_unchanged') is True
            and correction.get('new_smoke_source_sha256') == sources['smoke']['sha256']
            and launch.get('validation_correction', {}).get('review_sha256') == refs['correction']['sha256']
            and launch['validation_correction'].get('failed_proof_sha256') == refs['failed_proof']['sha256']
            and failed.get('status') == 'failed' and failed.get('job_id') == correction.get('failed_job'),
            'Preserved validation correction/failure binding differs')
    latest, start, result = (values[k] for k in ('latest_attempt', 'start', 'result'))
    require(latest.get('job_id') == start.get('job_id') == result.get('job_id') == job
            and latest.get('start_sha256') == refs['start']['sha256'] and start.get('launch_sha256') == refs['launch']['sha256']
            and start.get('previous_job') is None and type(result.get('returncode')) is int and result['returncode'] == 0
            and result.get('native_exit_zero_requires_output_review') is True, 'Latest attempt lacks exact native zero return')
    registered = values['registered_plan']
    require(registered.get('jobs', {}).get('native') == job and registered.get('native_output') == str(out) + '.Trinity.fasta',
            'Registered native02 job/output differs')
    ready = values['readiness']
    require(ready.get('status') == 'approved_native_launch' and ready.get('wrapper_sha256') == sources['worker']['sha256']
            and ready.get('run') == str(run) and ready.get('output') == str(out), 'Readiness identity differs')
    cm = ready.get('cleanup_milestone', {})
    require(cm.get('receipt_path') == refs['cleanup']['path'] and cm.get('receipt_sha256') == refs['cleanup']['sha256']
            and cm.get('worker_sha256') == cleanup.get('worker_sha256')
            and cm.get('readiness_sha256') == cleanup.get('readiness_sha256'), 'Readiness/cleanup source contract differs')
    terminal_accounting(values['accounting'], job)
    return values


def artifact_paths(plan):
    out = Path(plan['output'])
    return dict(commands=out / 'recursive_trinity.cmds', completed=out / 'recursive_trinity.cmds.completed',
                partitions=out / 'partitioned_reads.files.list', unfiltered=out / 'Trinity.tmp.fasta',
                final=Path(str(out) + '.Trinity.fasta'), quant=out / 'salmon_outdir/quant.sf',
                salmon_meta=out / 'salmon_outdir/aux_info/meta_info.json',
                salmon_command=out / 'salmon_outdir/cmd_info.json',
                prepared=out / 'both.fa', read_count=out / 'both.fa.read_count',
                salmon_marker=out / '__salmon_filt.chkpts/salmon.ok', filter_marker=out / '__salmon_filt.chkpts/salmon.filt.ok')


def readline(handle):
    line = handle.readline(MAX_LINE + 1)
    require(len(line) <= MAX_LINE, 'Oversized native evidence line')
    return line


def fasta_record(handle):
    """At most one FASTA record in memory, preserving native accession/sequence."""
    line = readline(handle)
    while line and not line.strip():
        line = readline(handle)
    if not line:
        return None
    require(line.startswith(b'>'), 'FASTA record lacks a header')
    words = line[1:].split()
    require(words and all(32 < c < 127 for c in words[0]), 'Malformed native FASTA accession')
    name, sequence = words[0].decode('ascii'), bytearray()
    while True:
        position = handle.tell()
        line = readline(handle)
        if not line:
            break
        if line.startswith(b'>'):
            handle.seek(position)
            break
        seq = line.strip()
        require(set(seq) <= DNA, 'Invalid native DNA alphabet')
        sequence.extend(seq)
        require(len(sequence) <= MAX_SEQUENCE, 'Oversized individual transcript')
    require(sequence, 'Empty native FASTA record')
    return name, bytes(sequence)


def first_read_lengths(path):
    lengths = []
    with opened(path) as handle:
        for _ in range(100):
            record = fasta_record(handle)
            if record is None:
                break
            lengths.append(len(record[1]))
    require(lengths, 'Prepared FASTA has no reads')
    return sum(lengths) / len(lengths), lengths


def child_command(line, output):
    require(line.endswith(b'\n') and line.strip(), 'Incomplete/empty native command line')
    args = shlex.split(line.decode('ascii'))
    for option in ('--single', '--output', '--SS_lib_type'):
        require(args.count(option) == 1 and args.index(option) + 1 < len(args), 'Malformed generated native child command')
    require('--full_cleanup' in args and '--no_cleanup' not in args and '--trinity_complete' in args
            and '--run_as_paired' in args and args[args.index('--SS_lib_type') + 1] == 'F', 'Native child method/cleanup differs')
    source = canonical(args[args.index('--single') + 1])
    work = canonical(args[args.index('--output') + 1])
    require(source.is_relative_to(output / 'read_partitions') and work == Path(str(source) + '.out'), 'Child escaped native02 partitions')
    match = re.search(r'c(\d+)\.trinity\.reads\.fa$', source.name)
    require(match is not None, 'Unrecognized native component harvest name')
    return str(source), str(work), str(work) + '.Trinity.fasta', 'TRINITY_DN' + match.group(1) + '_'


def stats_add(stats, sequence):
    n = len(sequence)
    stats['transcripts'] += 1
    stats['total_bases'] += n
    stats['min_length'] = n if stats['min_length'] is None else min(stats['min_length'], n)
    stats['max_length'] = max(stats['max_length'], n)


def empty_stats():
    return dict(transcripts=0, total_bases=0, min_length=None, max_length=0)


def sample_indexes(total, count=64):
    count = min(total, count)
    return [1] if count == 1 else [i * (total - 1) // (count - 1) + 1 for i in range(count)]


class Inspector:
    def __init__(self, plan_path, plan_sha, folder):
        self.plan_path, self.plan_sha, self.folder = canonical(plan_path), plan_sha, canonical(folder)
        self.plan = bound(dict(path=str(self.plan_path), sha256=plan_sha), True)
        self.values = validate_bundle(self.plan)
        self.paths = artifact_paths(self.plan)
        self.binding = dict(plan_path=str(self.plan_path), plan_sha256=plan_sha,
                            verifier_sha256=digest(Path(__file__).absolute()))
        protected = [Path(self.plan['run']), self.plan_path, *(Path(x['path']) for x in self.plan['bindings'].values()),
                     *(Path(x['path']) for x in self.plan['sources'].values()),
                     *(Path(x['path']) for x in self.values['inputs']['input_identities'])]
        require(not any(self.folder == p or self.folder.is_relative_to(p) or p.is_relative_to(self.folder) for p in protected),
                'Receipt directory overlaps protected scientific/source/evidence paths')

    def initialize(self):
        no_links(self.folder, absent=True)
        self.folder.mkdir(exist_ok=False)
        artifacts = {name: identity(path) for name, path in self.paths.items()}
        require(self.paths['read_count'].read_text().strip() == str(self.plan['expected_reads']), 'Prepared native read count differs')
        for key in ('commands', 'completed', 'partitions', 'unfiltered', 'final', 'quant', 'prepared'):
            require(artifacts[key]['size'] > 0, 'Required completed native artifact is empty: ' + key)
        mean, lengths = first_read_lengths(self.paths['prepared'])
        with opened(self.paths['salmon_meta']) as handle:
            salmon_meta = json.load(handle)
        with opened(self.paths['salmon_command']) as handle:
            salmon_command = json.load(handle)
        require(salmon_meta.get('salmon_version') == '1.10.3' and salmon_meta.get('quant_errors') == []
                and salmon_meta.get('num_processed') == self.plan['expected_reads']
                and type(salmon_meta.get('num_mapped')) is int
                and 0 < salmon_meta['num_mapped'] <= self.plan['expected_reads']
                and salmon_meta.get('library_types') == ['U'], 'Default Salmon processing/version/error evidence differs')
        require(salmon_command.get('salmon_version') == '1.10.3'
                and salmon_command.get('index') == 'Trinity.tmp.fasta.salmon.idx'
                and salmon_command.get('libType') == 'U'
                and salmon_command.get('unmatedReads') == str(self.paths['prepared'])
                and salmon_command.get('output') == 'salmon_outdir' and salmon_command.get('threads') == '32'
                and salmon_command.get('minAssignedFrags') == '1' and salmon_command.get('validateMappings') == [],
                'Actual native default Salmon command differs')
        self.manifest = dict(schema='native_fr02_verification_input_manifest_v1', binding=self.binding,
                             artifacts=artifacts, mean_first100_read_length=mean, first_read_lengths=lengths,
                             salmon_meta=salmon_meta, salmon_command=salmon_command,
                             component_sample_indexes=sample_indexes(self.plan['expected_commands']))
        write_new(self.folder / 'manifest.json', self.manifest)
        db = sqlite3.connect(self.folder / 'audit.sqlite')
        db.executescript('''
          PRAGMA journal_mode=DELETE; PRAGMA synchronous=FULL;
          CREATE TABLE commands (idx INTEGER PRIMARY KEY, hash TEXT UNIQUE NOT NULL, raw BLOB NOT NULL,
            source TEXT UNIQUE NOT NULL, work TEXT UNIQUE NOT NULL, final TEXT UNIQUE NOT NULL, prefix TEXT UNIQUE NOT NULL,
            completed INTEGER NOT NULL DEFAULT 0, partitioned INTEGER NOT NULL DEFAULT 0, audit TEXT);
          CREATE TABLE records (name TEXT PRIMARY KEY, length INTEGER NOT NULL, hash TEXT NOT NULL,
            aggregate_seen INTEGER NOT NULL DEFAULT 0, quant_seen INTEGER NOT NULL DEFAULT 0,
            selected INTEGER NOT NULL DEFAULT 0, final_seen INTEGER NOT NULL DEFAULT 0,
            sample_expected INTEGER NOT NULL DEFAULT 0);
        ''')
        db.commit(); db.close()
        self.state = dict(schema='native_fr02_verification_checkpoint_v1', binding=self.binding, batch=0,
                          phase='commands', offset=0, cursor=0, commands=0, completed=0, partitions=0,
                          positive_component_fastas=0, native_reported_no_final_components=0,
                          aggregate_stats=empty_stats(), final_stats=empty_stats(), quant_rows=0,
                          selected_rows=0, assigned_reads=0.0)
        self.checkpoint('initialized')

    def load(self):
        no_links(self.folder)
        require(not any(os.path.lexists(self.folder / ('audit.sqlite' + suffix)) for suffix in ('-journal', '-wal', '-shm')),
                'Unconfirmed SQLite journal; refusing implicit checkpoint recovery')
        checkpoint = self.folder / 'checkpoint.json'
        require(checkpoint.exists(), 'Unconfirmed/interrupted receipt namespace; use a new directory after inspection')
        identity(checkpoint)
        self.state = json.loads(checkpoint.read_text())
        require(self.state.get('binding') == self.binding, 'Checkpoint belongs to a different plan/source')
        self.manifest = bound(self.state['manifest'], True)
        require(self.manifest.get('binding') == self.binding, 'Input manifest binding differs')
        require(digest(self.folder / 'audit.sqlite') == self.state.get('database_sha256'), 'Unconfirmed or tampered audit database')
        receipt = bound(self.state['batch_receipt'], True)
        require(receipt.get('state') == {k: v for k, v in self.state.items() if k not in ('batch_receipt',)},
                'Checkpoint cursor/state differs from immutable batch receipt')
        self.check_artifacts()

    def check_artifacts(self):
        require({k: identity(p) for k, p in self.paths.items()} == self.manifest['artifacts'], 'Completed native artifacts changed since verification began')

    def checkpoint(self, action):
        self.state['database_sha256'] = digest(self.folder / 'audit.sqlite')
        self.state['manifest'] = dict(path=str(self.folder / 'manifest.json'), sha256=digest(self.folder / 'manifest.json'))
        self.state.pop('batch_receipt', None)
        target = self.folder / ('batch_%07d.json' % self.state['batch'])
        write_new(target, dict(schema='native_fr02_verification_batch_v1', recorded_utc=now(), action=action,
                              state=self.state.copy()))
        self.state['batch_receipt'] = dict(path=str(target), sha256=digest(target))
        atomic_checkpoint(self.folder, self.state)

    def step(self, limit, seconds):
        self.check_artifacts()
        deadline, count = time.monotonic() + seconds, 0
        db = sqlite3.connect(self.folder / 'audit.sqlite')
        db.execute('PRAGMA synchronous=FULL')
        db.execute('PRAGMA temp_store=FILE')
        db.execute('PRAGMA cache_size=-262144')
        db.execute('BEGIN IMMEDIATE')
        phase = self.state['phase']
        try:
            if phase in ('commands', 'completed', 'partitions', 'aggregate', 'quant', 'filtered'):
                path_key = dict(aggregate='unfiltered', filtered='final').get(phase, phase)
                with opened(self.paths[path_key]) as handle:
                    handle.seek(self.state['offset'])
                    if phase == 'quant' and self.state['offset'] == 0:
                        columns = readline(handle).decode('ascii').rstrip('\r\n').split('\t')
                        require(len(columns) == len(set(columns)) and {'Name', 'Length', 'EffectiveLength', 'TPM', 'NumReads'} <= set(columns), 'Invalid native Salmon header')
                        self.state['quant_columns'] = columns
                    eof = False
                    while count < limit and time.monotonic() < deadline:
                        record = fasta_record(handle) if phase in ('aggregate', 'filtered') else readline(handle)
                        if not record:
                            eof = True
                            break
                        self.consume(db, phase, record)
                        self.state['offset'] = handle.tell()
                        count += 1
                    if eof:
                        self.end_phase(db, phase)
            elif phase in ('components', 'recheck'):
                indexes = self.manifest['component_sample_indexes']
                require(indexes == sample_indexes(self.plan['expected_commands']), 'Altered deterministic sample')
                for index in indexes[self.state['cursor']:self.state['cursor'] + limit]:
                    if count and time.monotonic() >= deadline:
                        break
                    row = db.execute('SELECT idx,source,work,final,prefix,audit FROM commands WHERE idx=?', (index,)).fetchone()
                    require(row is not None, 'Missing deterministic sample command')
                    self.component(db, row, recheck=phase == 'recheck')
                    self.state['cursor'] += 1
                    count += 1
                if self.state['cursor'] == len(indexes):
                    self.end_phase(db, phase)
            else:
                require(phase == 'finish', 'Unexpected checkpoint phase')
            db.commit()
        except BaseException:
            db.rollback()
            raise
        finally:
            db.close()
        self.check_artifacts()
        self.state['batch'] += 1
        self.checkpoint(phase)
        if self.state['phase'] == 'finish':
            return self.finish()
        return dict(status='in_progress', phase=self.state['phase'], records_this_batch=count,
                    component_cursor=self.state['cursor'], expected_components=self.plan['expected_commands'])

    def consume(self, db, phase, record):
        if phase == 'commands':
            source, work, final, prefix = child_command(record, Path(self.plan['output']))
            self.state['commands'] += 1
            require(self.state['commands'] <= self.plan['expected_commands'], 'Too many native commands')
            db.execute('INSERT INTO commands(idx,hash,raw,source,work,final,prefix) VALUES(?,?,?,?,?,?,?)',
                       (self.state['commands'], hashlib.sha256(record).hexdigest(), record, source, work, final, prefix))
        elif phase == 'completed':
            require(record.endswith(b'\n'), 'Incomplete native completed command')
            row = db.execute('SELECT idx,raw,completed FROM commands WHERE hash=?', (hashlib.sha256(record).hexdigest(),)).fetchone()
            require(row and row[1] == record and row[2] == 0, 'Extra/duplicate/changed native completed command')
            db.execute('UPDATE commands SET completed=1 WHERE idx=?', (row[0],)); self.state['completed'] += 1
        elif phase == 'partitions':
            require(record.endswith(b'\n') and record.strip(), 'Malformed native partition line')
            source = record.decode('ascii').rstrip('\n')
            row = db.execute('SELECT idx,partitioned FROM commands WHERE source=?', (source,)).fetchone()
            require(row and row[1] == 0, 'Extra/duplicate/unrequested native partition')
            db.execute('UPDATE commands SET partitioned=1 WHERE idx=?', (row[0],)); self.state['partitions'] += 1
        elif phase == 'aggregate':
            name, sequence = record
            match = re.match(r'^(TRINITY_DN[0-9]+_).+', name)
            command = db.execute('SELECT audit FROM commands WHERE prefix=?', (match.group(1),)).fetchone() if match else None
            require(command,
                    'Aggregate DN token does not belong to any requested native component')
            row = db.execute('SELECT length,hash,aggregate_seen FROM records WHERE name=?', (name,)).fetchone()
            if command[0] is not None:
                sampled = json.loads(command[0])
                require(sampled['outcome'] == 'positive_final' and row is not None,
                        'Aggregate contains a transcript absent from the sampled native component final')
            if row:
                require(row[0] == len(sequence) and row[1] == hashlib.sha256(sequence).hexdigest() and row[2] == 0,
                        'Native aggregate contains duplicate/changed sampled component transcript')
                db.execute('UPDATE records SET aggregate_seen=1 WHERE name=?', (name,))
            else:
                db.execute('INSERT INTO records(name,length,hash,aggregate_seen) VALUES(?,?,?,1)',
                           (name, len(sequence), hashlib.sha256(sequence).hexdigest()))
            stats_add(self.state['aggregate_stats'], sequence)
        elif phase == 'quant':
            values = record.decode('ascii').rstrip('\r\n').split('\t')
            columns = self.state['quant_columns']
            require(len(values) == len(columns), 'Malformed native Salmon quant row')
            q = dict(zip(columns, values)); name = q['Name']
            require(re.fullmatch(r'[1-9][0-9]*', q['Length']), 'Invalid Salmon transcript Length')
            length = int(q['Length'])
            numeric = {key: float(q[key]) for key in ('EffectiveLength', 'TPM', 'NumReads')}
            require(all(math.isfinite(v) and v >= 0 for v in numeric.values()), 'Nonfinite/negative native Salmon number')
            row = db.execute('SELECT length,aggregate_seen,quant_seen FROM records WHERE name=?', (name,)).fetchone()
            require(row and row[0] == length and row[1] == 1 and row[2] == 0, 'Unknown/duplicate/length-mismatched Salmon transcript')
            coverage = numeric['NumReads'] * self.manifest['mean_first100_read_length'] / length
            require(math.isfinite(coverage), 'Nonfinite native effective coverage')
            selected = int(coverage >= 2.0)
            db.execute('UPDATE records SET quant_seen=1,selected=? WHERE name=?', (selected, name))
            self.state['quant_rows'] += 1; self.state['selected_rows'] += selected
            self.state['assigned_reads'] += numeric['NumReads']
            require(math.isfinite(self.state['assigned_reads']), 'Nonfinite Salmon assigned-read sum')
        elif phase == 'filtered':
            name, sequence = record
            row = db.execute('SELECT length,hash,selected,final_seen FROM records WHERE name=?', (name,)).fetchone()
            require(row and row[0] == len(sequence) and row[1] == hashlib.sha256(sequence).hexdigest()
                    and row[2] == 1 and row[3] == 0, 'Filtered final differs from exact native Salmon selection')
            db.execute('UPDATE records SET final_seen=1 WHERE name=?', (name,)); stats_add(self.state['final_stats'], sequence)

    def component(self, db, row, recheck=False):
        idx, source, work, final, prefix, prior = row
        source_id = identity(source)
        require(source_id['size'] > 0, 'Empty native partition input')
        no_links(work, absent=True)
        require(not os.path.lexists(work), 'Completed native child workdir remains')
        no_links(final, absent=True)
        if recheck:
            evidence = json.loads(prior)
            require(source_id == evidence['input'], 'Audited component input changed')
            if evidence['outcome'] == 'positive_final':
                require(identity(final) == evidence['final'], 'Audited positive component changed or disappeared')
            else:
                require(not os.path.lexists(final), 'Audited native no-final outcome changed')
            return
        require(prior is None, 'Duplicate component audit')
        if not os.path.lexists(final):
            evidence = dict(input=source_id, outcome='native_reported_no_final', independent_zero_proof=False)
            self.state['native_reported_no_final_components'] += 1
        else:
            final_id, h = identity(final), hashlib.sha256()
            n = 0
            with opened(final) as handle:
                while (record := fasta_record(handle)) is not None:
                    name, sequence = record
                    # Exact installed aggregator: prefix its c(\d+) filename token
                    # to the existing accession; never strip/replace child aliases.
                    db.execute('INSERT INTO records(name,length,hash,sample_expected) VALUES(?,?,?,1)',
                               (prefix + name, len(sequence), hashlib.sha256(sequence).hexdigest()))
                    n += 1
            require(n > 0 and identity(final) == final_id, 'Empty/changed retained native component FASTA')
            final_sha = digest(final)
            require(identity(final) == final_id, 'Component changed between parsing and hashing')
            evidence = dict(input=source_id, final=final_id, final_sha256=final_sha,
                            outcome='positive_final', transcripts=n)
            self.state['positive_component_fastas'] += 1
        db.execute('UPDATE commands SET audit=? WHERE idx=?', (encode(evidence).decode(), idx))

    def end_phase(self, db, phase):
        total = self.plan['expected_commands']
        if phase == 'commands':
            require(self.state['commands'] == total, 'Native command total differs')
            next_phase = 'completed'
        elif phase == 'completed':
            require(self.state['completed'] == total and db.execute('SELECT COUNT(*) FROM commands WHERE completed=0').fetchone()[0] == 0,
                    'Completed list omits requested commands')
            next_phase = 'partitions'
        elif phase == 'partitions':
            require(self.state['partitions'] == total and db.execute('SELECT COUNT(*) FROM commands WHERE partitioned=0').fetchone()[0] == 0,
                    'Partition list omits requested commands')
            next_phase = 'components'
        elif phase == 'components':
            indexes = self.manifest['component_sample_indexes']
            audited = [row[0] for row in db.execute('SELECT idx FROM commands WHERE audit IS NOT NULL ORDER BY idx')]
            require(audited == indexes, 'Deterministic component sample is incomplete or contains extra commands')
            next_phase = 'aggregate'
        elif phase == 'aggregate':
            require(self.state['aggregate_stats']['transcripts'] > 0 and db.execute('SELECT COUNT(*) FROM records WHERE aggregate_seen=0').fetchone()[0] == 0,
                    'Aggregate omits preserved component transcript(s)')
            next_phase = 'quant'
        elif phase == 'quant':
            require(self.state['assigned_reads'] > 0 and self.state['selected_rows'] > 0
                    and self.state['assigned_reads'] <= self.plan['expected_reads'] * (1 + 1e-9)
                    and db.execute('SELECT COUNT(*) FROM records WHERE quant_seen=0').fetchone()[0] == 0,
                    'Salmon omitted aggregate transcripts or has no positive selection')
            next_phase = 'filtered'
        elif phase == 'filtered':
            require(self.state['final_stats']['transcripts'] == self.state['selected_rows']
                    and db.execute('SELECT COUNT(*) FROM records WHERE selected!=final_seen').fetchone()[0] == 0,
                    'Filtered final omits native-selected transcript(s)')
            next_phase = 'recheck'
        else:
            require(phase == 'recheck', 'Unknown audit transition'); next_phase = 'finish'
        self.state.update(phase=next_phase, offset=0, cursor=0)

    def finish(self):
        require(self.state.get('phase') == 'finish', 'Incomplete verifier phases cannot produce a final receipt')
        validate_bundle(self.plan)
        self.check_artifacts()
        hashes = {name: digest(path) for name, path in self.paths.items() if name != 'prepared'}
        self.check_artifacts()
        receipt = dict(schema=SCHEMA, status='passed', verified_utc=now(), job_id=self.plan['job_id'],
                       run=self.plan['run'], output=self.plan['output'],
                       plan=dict(path=str(self.plan_path), sha256=self.plan_sha),
                       verifier=dict(path=str(Path(__file__).absolute()), sha256=self.binding['verifier_sha256']),
                       method=dict(library_type='FR', native_default_salmon=True, native_component_cleanup=True,
                                   raw_harvest_minimum=200, positive_post_ST_minimum=1),
                       checks=dict(exact_unique_command_coverage=True, sampled_component_aggregate=True,
                                   aggregate_component_ids_requested=True,
                                   exact_native_salmon_selection=True, source_launch_input_smoke_cleanup_bundle=True,
                                   terminal_native_zero=True),
                       full_component_output_audit=False,
                       component_audit=dict(scope='deterministic_bounded_sample',
                                            sampled_indexes=self.manifest['component_sample_indexes'],
                                            sampled_commands=len(self.manifest['component_sample_indexes']),
                                            positive_component_fastas=self.state['positive_component_fastas'],
                                            native_reported_no_final_components=self.state['native_reported_no_final_components'],
                                            independent_zero_proofs=False),
                       counts={k: self.state[k] for k in ('commands', 'completed', 'partitions')},
                       final=dict(path=str(self.paths['final']), identity=self.manifest['artifacts']['final'],
                                  sha256=hashes['final'], **self.state['final_stats']),
                       unfiltered=dict(path=str(self.paths['unfiltered']), identity=self.manifest['artifacts']['unfiltered'],
                                       sha256=hashes['unfiltered'], **self.state['aggregate_stats']),
                       quant=dict(path=str(self.paths['quant']), identity=self.manifest['artifacts']['quant'], sha256=hashes['quant']),
                       native_filter=dict(minimum_effective_coverage=2.0, mean_first100_read_length=self.manifest['mean_first100_read_length'],
                                          quantified_transcripts=self.state['quant_rows'], selected_transcripts=self.state['selected_rows'],
                                          processed_reads=self.manifest['salmon_meta']['num_processed'],
                                          mapped_reads=self.manifest['salmon_meta']['num_mapped']),
                       artifact_sha256=hashes, bindings=self.plan['bindings'], sources=self.plan['sources'],
                       checkpoint=dict(path=str(self.folder / 'checkpoint.json'), sha256=digest(self.folder / 'checkpoint.json')),
                       no_final_scope='Sampled native-reported successful no-final components; no independent zero reconstruction or exhaustive component integrity claimed',
                       limitations=['Component filesystem inspection is a deterministic sample, not an exhaustive audit; absent finals are not independent zero proofs.',
                                    'Output/accounting integrity does not establish host identity, biological completeness or quality; QC and initial annotation remain.'],
                       scope='Native output/accounting integrity only; host identity, biological completeness and QC remain unestablished')
        target = self.folder / 'completion.json'
        if target.exists():
            old = json.loads(target.read_text())
            require({k: v for k, v in old.items() if k != 'verified_utc'} ==
                    {k: v for k, v in receipt.items() if k != 'verified_utc'}, 'Existing completion differs')
            return old
        write_new(target, receipt)
        return receipt


def execute(plan_path, plan_sha, receipts, component_limit=10000, seconds=300):
    require(type(component_limit) is int and component_limit > 0 and seconds > 0, 'Positive batch/time bounds required')
    inspector = Inspector(plan_path, plan_sha, receipts)
    if not inspector.folder.exists():
        inspector.initialize()
    no_links(inspector.folder)
    lock_path = inspector.folder / 'verification.lock'
    require(not lock_path.is_symlink(), 'Symlink verifier lock')
    with lock_path.open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        inspector.load()
        if (inspector.folder / 'completion.json').exists():
            return inspector.finish()
        return inspector.step(component_limit, seconds)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--plan', required=True, type=Path)
    parser.add_argument('--plan-sha256', required=True)
    parser.add_argument('--receipts', required=True, type=Path)
    parser.add_argument('--component-limit', type=int, default=10000)
    parser.add_argument('--seconds', type=float, default=300)
    args = parser.parse_args(argv)
    result = execute(args.plan, args.plan_sha256, args.receipts, args.component_limit, args.seconds)
    print(json.dumps({k: result[k] for k in ('status', 'phase', 'component_cursor', 'expected_components') if k in result}, sort_keys=True))


if __name__ == '__main__':
    main()
