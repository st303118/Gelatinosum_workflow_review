"""Bounded native cleanup/restart check using already-validated FR pilot inputs.

Run inside the production allocation before its fresh output is created. This
does not repeat input preparation, estimate production runtime, or touch FR01.
Independent parallel phase-one assemblies need not have identical sequences.
The historical comparison is a recorded diagnostic, never a cleanup-equivalence
claim. Acceptance requires identical validated prepared reads, native cleanup,
native Salmon filtering, and strict scientific evidence stability on an own-output
restart. Native restarts invoke the dispatcher to skip completed children and
rewrite the outer aggregate; only its mtime may change, never scientific bytes.
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import re
import shlex
import stat
import subprocess
from collections import Counter
from pathlib import Path

ROOT = Path('/scratch/stiwar30/Gelatinosum_RNASeq_fresh_20261028')
PILOT = ROOT / 'runs/fr_real_input_pilot_01'
REPORT = PILOT / 'completion.json'
REPORT_SHA = '56e1295e5b6ee1e20c359552d9ea635c77c9cf455750dece2327c9c0d155fe09'
DRIVER_SHA = 'd3063a79b822a3f2981ae4b74fe93759a71262090549907cf7361320534f1605'
TRINITY_SHA = 'e5de51804ee71d937f5384810b7baf97431079af8df00c6d31e43f49f3109bee'
SALMON_SHA = '44d2b1d166be1b9bdd4effd7bc9a205f99ce93c13587bc606597877414df9235'
BASELINE = PILOT / 'trinity_fr_real_input_out.Trinity.fasta'
BASELINE_SHA = '4a26b785cccc6f133dc2970c901a0b6c0f61afe8e9aa5578adb5064c7096b6e9'
PREPARED_BASELINE = PILOT / 'trinity_fr_real_input_out/both.fa'
PREPARED_BASELINE_SHA = '5645b352571b3f681691349ff60b74330b3680fed98df5027abe9cfbfe11f86f'
SCHEMA = 'fr_native_default_cleanup_restart_smoke_v3'
DISPATCH_LINE = b'native-dispatch\n'


def sha(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as handle:
        before = os.fstat(handle.fileno())
        for chunk in iter(lambda: handle.read(1024 * 1024), b''):
            digest.update(chunk)
        after = os.fstat(handle.fileno())
    fields = ('st_ino', 'st_size', 'st_mtime_ns')
    if any(getattr(before, key) != getattr(after, key) for key in fields):
        raise RuntimeError(f'File changed during hashing: {path}')
    return digest.hexdigest()


def regular_identity(path, boundary):
    """Bind a stable regular file and reject symlink ancestors in its output tree."""
    path, boundary = Path(path), Path(boundary)
    if (not path.is_relative_to(boundary)
            or '..' in path.relative_to(boundary).parts):
        raise RuntimeError('Checkpoint artifact escapes its fresh output namespace')
    current = path
    while True:
        observed = current.lstat()
        if stat.S_ISLNK(observed.st_mode):
            raise RuntimeError(f'Symlink checkpoint artifact or ancestor: {current}')
        if current == boundary:
            if not stat.S_ISDIR(observed.st_mode):
                raise RuntimeError('Fresh checkpoint boundary is not a directory')
            break
        current = current.parent
    descriptor = os.open(path, os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK)
    with os.fdopen(descriptor, 'rb') as handle:
        before = os.fstat(handle.fileno())
        if not stat.S_ISREG(before.st_mode):
            raise RuntimeError(f'Checkpoint artifact is not a regular file: {path}')
        digest = hashlib.sha256()
        for block in iter(lambda: handle.read(1024 * 1024), b''):
            digest.update(block)
        after = os.fstat(handle.fileno())
    final = path.lstat()
    fields = ('st_ino', 'st_size', 'st_mtime_ns', 'st_mode')
    if (any(getattr(before, field) != getattr(after, field) for field in fields)
            or any(getattr(before, field) != getattr(final, field) for field in fields)):
        raise RuntimeError(f'Checkpoint artifact changed during identity read: {path}')
    return dict(path=str(path), inode=before.st_ino, size_bytes=before.st_size,
                mtime_ns=before.st_mtime_ns, mode=before.st_mode, sha256=digest.hexdigest())


def named_fasta(path):
    """Read valid native DNA records without losing duplicate sequences or names."""
    fasta_count(path)
    records, accession, parts = {}, None, []
    with Path(path).open(encoding='ascii') as handle:
        for raw in handle:
            line = raw.strip()
            if line.startswith('>'):
                if accession is not None:
                    records[accession] = ''.join(parts).upper()
                names = line[1:].split()
                if not names or names[0] in records or names[0] == accession:
                    raise RuntimeError(f'Empty or duplicate native FASTA name: {path}')
                accession, parts = names[0], []
            elif line:
                parts.append(line)
    records[accession] = ''.join(parts).upper()
    return records


def verify_native_filter(output):
    """Independently reproduce the installed native effective-coverage selection."""
    raw = named_fasta(output / 'Trinity.tmp.fasta')
    final = named_fasta(Path(str(output) + '.Trinity.fasta'))
    reads = named_fasta(output / 'both.fa')
    first_lengths = [len(sequence) for sequence in list(reads.values())[:100]]
    mean_read_length = sum(first_lengths) / len(first_lengths)
    seen, selected = set(), {}
    with (output / 'salmon_outdir/quant.sf').open(encoding='ascii') as handle:
        columns = handle.readline().rstrip('\n').split('\t')
        if (len(columns) != len(set(columns))
                or not {'Name', 'Length', 'NumReads'} <= set(columns)):
            raise RuntimeError('Native Salmon quantification lacks required columns')
        for line in handle:
            values = line.rstrip('\n').split('\t')
            if len(values) != len(columns):
                raise RuntimeError('Malformed native Salmon quantification row')
            row = dict(zip(columns, values))
            name = row['Name']
            try:
                length, count = int(row['Length']), float(row['NumReads'])
            except ValueError as error:
                raise RuntimeError('Invalid native Salmon length/count') from error
            if (name in seen or name not in raw or length != len(raw[name])
                    or not math.isfinite(count) or count < 0 or length < 1):
                raise RuntimeError('Native Salmon transcript identity or count is invalid')
            seen.add(name)
            if count * mean_read_length / length >= 2.0:
                selected[name] = raw[name]
    if not seen or final != selected:
        raise RuntimeError('Final FASTA does not match native Salmon effective-coverage selection')
    return dict(minimum_effective_coverage=2.0, mean_first_100_read_length=mean_read_length,
                quantified_transcripts=len(seen), selected_transcripts=len(selected),
                raw_transcripts=len(raw),
                exact_native_selection_verified=True)


def audited_dispatcher(assembly, directory, cpus):
    """Record calls before the unchanged fixed native dispatcher executes."""
    native = assembly.dispatcher(directory / 'parafly32.native.sh', cpus)
    calls = directory / 'dispatcher.calls'
    with calls.open('x') as handle:
        handle.flush()
        os.fsync(handle.fileno())
    wrapper = directory / 'parafly32.sh'
    text = ('#!/bin/bash\nset -euo pipefail\ntest "$#" -eq 1\n'
            f"printf '%s\\n' native-dispatch >> {shlex.quote(str(calls))}\n"
            f'exec {shlex.quote(str(native))} "$1"\n')
    with wrapper.open('x') as handle:
        handle.write(text)
        handle.flush()
        os.fsync(handle.fileno())
    wrapper.chmod(0o550)
    return wrapper


def dispatcher_snapshot(directory):
    evidence = {name: regular_identity(directory / name, directory)
                for name in ('parafly32.sh', 'parafly32.native.sh', 'dispatcher.calls')}
    data = (directory / 'dispatcher.calls').read_bytes()
    if not data or data.replace(b'native-dispatch\n', b''):
        raise RuntimeError('Native dispatcher call evidence is empty or malformed')
    for identity in evidence.values():
        if regular_identity(identity['path'], directory) != identity:
            raise RuntimeError('Native dispatcher evidence changed during inspection')
    return dict(identities=evidence, invocations=len(data.splitlines()))


def write_evidence(path, value):
    """Durably preserve full observations before deciding whether a gate passed."""
    path = Path(path)
    with path.open('x') as handle:
        json.dump(value, handle, indent=2, sort_keys=True)
        handle.write('\n')
        handle.flush()
        os.fsync(handle.fileno())
    descriptor = os.open(path.parent, os.O_RDONLY | os.O_DIRECTORY)
    try:
        os.fsync(descriptor)
    finally:
        os.close(descriptor)
    return dict(path=str(path), sha256=sha(path))


def zero_child_execution(log, output):
    """Read the pinned ParaFly post-skip command count, not dispatcher-call count."""
    text = Path(log).read_text()
    counts = [int(value) for value in re.findall(r'(?m)^Number of Commands:\s*(\d+)\s*$', text)]
    success = text.count('All commands completed successfully. :-)')
    finishes = re.findall(r'Finished\.\s+Final Trinity assemblies are written to ([^\r\n]+)', text)
    execution_progress = re.search(
        r'succeeded\s*\(|failed\s*\(|CMD\[|SUCCESS:\[|FAILURE:\[|going to retry\.', text)
    if (counts != [0] or success != 1
            or finishes != [str(output) + '.Trinity.fasta'] or execution_progress):
        raise RuntimeError('Restart log does not prove zero newly executed native child commands')
    return dict(log_sha256=sha(log), post_skip_command_counts=counts,
                dispatcher_invoked=True, child_commands_executed=0,
                successful_dispatcher_exit_and_native_finish=True)


def differences(before, after, prefix=()):
    result = []
    if isinstance(before, dict) and isinstance(after, dict):
        for key in sorted(set(before) | set(after)):
            if key not in before or key not in after:
                result.append(dict(path=list(prefix + (key,)), before=before.get(key), after=after.get(key)))
            else:
                result.extend(differences(before[key], after[key], prefix + (key,)))
    elif isinstance(before, (list, tuple)) and isinstance(after, (list, tuple)) and len(before) == len(after):
        for index, (left, right) in enumerate(zip(before, after)):
            result.extend(differences(left, right, prefix + (index,)))
    elif before != after:
        result.append(dict(path=list(prefix), before=before, after=after))
    return result


def restart_comparison(before, after, log, output):
    """Allow only native aggregate mtime refresh and one audited dispatcher call."""
    changes = differences(before, after)
    allowed = []
    raw_mtime = ['checkpoint_identities', 'unfiltered', 'mtime_ns']
    dispatch_prefix = ['dispatcher_evidence', 'identities', 'dispatcher.calls']
    permitted_paths = [raw_mtime, ['dispatcher_evidence', 'invocations']]
    permitted_paths.extend(dispatch_prefix + [field] for field in ('mtime_ns', 'size_bytes', 'sha256'))
    forbidden = [row for row in changes if row['path'] not in permitted_paths]
    dispatch_before = before['dispatcher_evidence']
    dispatch_after = after['dispatcher_evidence']
    first_calls = dispatch_before['identities']['dispatcher.calls']
    second_calls = dispatch_after['identities']['dispatcher.calls']
    calls_valid = (dispatch_before['invocations'] == 1 and dispatch_after['invocations'] == 2
                   and first_calls['size_bytes'] == len(DISPATCH_LINE)
                   and second_calls['size_bytes'] == 2 * len(DISPATCH_LINE)
                   and first_calls['sha256'] == hashlib.sha256(DISPATCH_LINE).hexdigest()
                   and second_calls['sha256'] == hashlib.sha256(DISPATCH_LINE * 2).hexdigest())
    # Keep the report complete even when log interpretation itself refuses.
    try:
        log_evidence = zero_child_execution(log, output)
        log_error = None
    except Exception as error:
        log_evidence, log_error = None, f'{type(error).__name__}: {error}'
    for change in changes:
        if change['path'] in permitted_paths:
            allowed.append(change)
    return dict(schema='fr_native_same_run_restart_comparison_v3',
                passed=not forbidden and calls_valid and log_error is None,
                all_observed_differences=changes, allowed_expected_differences=allowed,
                forbidden_differences=forbidden, dispatcher_one_to_two_calls=calls_valid,
                aggregate_mtime_refresh_permitted=True,
                exact_aggregate_bytes_size_inode_mode_and_scientific_counts_required=True,
                zero_child_log_evidence=log_evidence, zero_child_log_error=log_error)


def pilot_inputs(assembly):
    if sha(REPORT) != REPORT_SHA:
        raise RuntimeError('Validated FR pilot report changed')
    report = json.loads(REPORT.read_text())
    if (report.get('status') != 'passed' or report.get('resolved_library_type') != 'FR'
            or report.get('prepared_records') != 50378):
        raise RuntimeError('Expected passed all-library FR pilot is unavailable')
    pool = report['pooled_normalization']
    pair_paths = [Path(pool[side]) for side in ('left', 'right')]
    bindings = []
    for mate, path in enumerate(pair_paths):
        if path.parent != PILOT / 'pooled/native':
            raise RuntimeError('Pilot normalized input escapes its frozen namespace')
        byte_sha = sha(path)
        digest, count = hashlib.sha256(), 0
        for count, record in enumerate(assembly.fastq_records(path), 1):
            for field in record:
                value = field.encode('ascii')
                digest.update(len(value).to_bytes(8, 'big'))
                digest.update(value)
        if count != 23989 or digest.hexdigest() != pool['record_sha256'][mate]:
            raise RuntimeError('Existing normalized pilot input differs from its record digest')
        if sha(path) != byte_sha:
            raise RuntimeError('Normalized pilot input changed during record-digest verification')
        bindings.append(dict(path=str(path), reads=count, sha256=byte_sha))
    orphan_paths = []
    for mate, receipt in enumerate(report['sampled_orphans'], 1):
        path = Path(receipt['path'])
        if (path != PILOT / f'orphans.R{mate}.fastq.gz' or receipt['reads'] != 1200
                or sha(path) != receipt['sha256']):
            raise RuntimeError('Existing pilot orphan input differs from its frozen binding')
        orphan_paths.append(path)
        bindings.append(dict(path=str(path), reads=1200, sha256=receipt['sha256']))
    return ([pair_paths[0], orphan_paths[0]],
            [pair_paths[1], orphan_paths[1]], bindings)


def fasta_count(path):
    count, length = 0, None
    with Path(path).open(encoding='ascii') as handle:
        for raw in handle:
            line = raw.strip()
            if line.startswith('>'):
                if length == 0:
                    raise RuntimeError(f'Empty native FASTA record: {path}')
                count += 1
                length = 0
            elif line:
                if length is None or set(line.upper()) - set('ACGTRYKMSWBDHVN'):
                    raise RuntimeError(f'Malformed native FASTA: {path}')
                length += len(line)
    if not count or not length:
        raise RuntimeError(f'Empty native FASTA: {path}')
    # Native post-ST transcripts may be shorter than the RAW harvest threshold.
    return count


def sequence_multiset_digest(path):
    """Ignore native identifiers/order, retain exact sequence multiplicities."""
    fasta_count(path)
    counts, parts = Counter(), []
    with Path(path).open(encoding='ascii') as handle:
        for line in handle:
            if line.startswith('>'):
                if parts:
                    counts[''.join(parts).upper()] += 1
                    parts = []
            elif line.strip():
                parts.append(line.strip())
    if parts:
        counts[''.join(parts).upper()] += 1
    digest = hashlib.sha256()
    for sequence, copies in sorted(counts.items()):
        data = sequence.encode('ascii')
        digest.update(len(data).to_bytes(8, 'big'))
        digest.update(data)
        digest.update(copies.to_bytes(8, 'big'))
    return digest.hexdigest()


def checkpoint_snapshot(output):
    output = Path(output)
    if output.is_symlink() or not output.is_dir():
        raise RuntimeError('Fresh native output must be a real directory')
    command_file = output / 'recursive_trinity.cmds'
    completed_file = output / 'recursive_trinity.cmds.completed'
    identities = {'commands': regular_identity(command_file, output),
                  'completed': regular_identity(completed_file, output)}
    commands = command_file.read_text().splitlines()
    completed = completed_file.read_text().splitlines()
    if not commands or len(commands) != len(set(commands)) or set(commands) != set(completed) or len(completed) != len(commands):
        raise RuntimeError('Native completed list does not exactly cover unique requested commands')
    finals, inputs = [], []
    for command in commands:
        args = shlex.split(command)
        if ('--no_cleanup' in args or '--full_cleanup' not in args
                or '--trinity_complete' not in args or '--run_as_paired' not in args
                or args.count('--single') != 1 or args.count('--output') != 1
                or args.count('--SS_lib_type') != 1
                or args[args.index('--SS_lib_type') + 1] != 'F'):
            raise RuntimeError('A generated native child lost default cleanup or FR/pair semantics')
        source = Path(args[args.index('--single') + 1])
        work = Path(args[args.index('--output') + 1])
        if not source.is_relative_to(output / 'read_partitions') or work != Path(str(source) + '.out'):
            raise RuntimeError('Native child escapes the fresh smoke namespace')
        if work.exists() or work.is_symlink():
            raise RuntimeError(f'Successful native child workdir was retained: {work}')
        source_identity = regular_identity(source, output)
        identities['source:' + str(source)] = source_identity
        inputs.append((str(source), source_identity['sha256'], source_identity['inode'],
                       source_identity['mtime_ns']))
        final = Path(str(work) + '.Trinity.fasta')
        if final.is_symlink():
            raise RuntimeError(f'Symlink native component FASTA: {final}')
        if final.exists():
            final_identity = regular_identity(final, output)
            identities['component:' + str(final)] = final_identity
            finals.append((str(final), final_identity['sha256'], final_identity['inode'],
                           final_identity['mtime_ns'], fasta_count(final)))
    if not finals:
        raise RuntimeError('Smoke produced no retained native component FASTAs')
    final = Path(str(output) + '.Trinity.fasta')
    quant = output / 'salmon_outdir/quant.sf'
    for marker in ('salmon.ok', 'salmon.filt.ok'):
        checkpoint = output / '__salmon_filt.chkpts' / marker
        if not checkpoint.is_file():
            raise RuntimeError('Native default Salmon filtering did not complete')
        identities['marker:' + marker] = regular_identity(checkpoint, output)
    if not quant.is_file() or quant.stat().st_size == 0:
        raise RuntimeError('Native Salmon quantification evidence is missing')
    for name, path in (('final', final), ('quant', quant),
                       ('unfiltered', output / 'Trinity.tmp.fasta'),
                       ('prepared', output / 'both.fa'), ('inchworm', output / 'inchworm.fa')):
        identities[name] = regular_identity(path, output.parent if name == 'final' else output)
    filter_evidence = verify_native_filter(output)
    for identity in identities.values():
        path = Path(identity['path'])
        boundary = output if path.is_relative_to(output) else output.parent
        if regular_identity(path, boundary) != identity:
            raise RuntimeError('Native checkpoint evidence changed during inspection')
    return dict(commands=len(commands), command_sha256=sha(command_file),
                completed_sha256=sha(completed_file), component_inputs=inputs,
                component_finals=finals, final_contigs=fasta_count(final),
                final_sha256=sha(final), unfiltered_sha256=sha(output / 'Trinity.tmp.fasta'),
                prepared_fasta_sha256=sha(output / 'both.fa'),
                inchworm_sha256=sha(output / 'inchworm.fa'), salmon_quant_sha256=sha(quant),
                checkpoint_identities=identities, native_filter_evidence=filter_evidence)


def run_smoke(assembly, directory, cpus=32, memory_gib=16):
    directory = Path(directory)
    if (cpus != 32 or int(os.environ.get('SLURM_CPUS_PER_TASK', '0')) != cpus
            or not os.environ.get('SLURM_JOB_ID')
            or directory.parent != ROOT / 'runs'
            or not directory.name.startswith('trinity_fr_native_02_smoke_v3_')):
        raise RuntimeError('Cleanup smoke requires its own fresh sibling namespace in the 32-CPU allocation')
    if (sha(assembly.__file__) != DRIVER_SHA or sha(assembly.TRINITY) != TRINITY_SHA
            or sha(assembly.SALMON_PREFIX / 'bin/salmon') != SALMON_SHA):
        raise RuntimeError('Smoke runtime differs from the pinned validated native environment')
    left, right, bindings = pilot_inputs(assembly)
    if sha(BASELINE) != BASELINE_SHA:
        raise RuntimeError('Previously validated native pilot final changed')
    baseline_sequences = sequence_multiset_digest(BASELINE)
    if sha(PREPARED_BASELINE) != PREPARED_BASELINE_SHA:
        raise RuntimeError('Previously validated prepared FR FASTA changed')
    directory.mkdir(exist_ok=False)
    dispatcher = audited_dispatcher(assembly, directory, cpus)
    output = directory / 'trinity_out'
    command = [str(assembly.TRINITY), '--seqType', 'fq', '--left', ','.join(map(str, left)),
               '--right', ','.join(map(str, right)), '--SS_lib_type', 'FR', '--no_normalize_reads',
               '--CPU', str(cpus), '--max_memory', f'{memory_gib}G', '--min_contig_length', '200',
               '--no_version_check', '--output', str(output), '--grid_exec', str(dispatcher)]
    receipt = dict(schema=SCHEMA, status='running', job_id=os.environ['SLURM_JOB_ID'], command=command,
                   source_path=str(Path(__file__).resolve()), source_sha256=sha(__file__),
                   smoke_directory=str(directory), output_directory=str(output),
                   started_utc=assembly.now(),
                   native_sources=dict(driver_sha256=DRIVER_SHA, trinity_sha256=TRINITY_SHA,
                                       salmon_sha256=SALMON_SHA, parafly_sha256=assembly.FIXED_SHA),
                   method=dict(library_type='FR', no_normalize_reads=True, cpu=cpus,
                               default_component_cleanup=True, native_default_salmon=True),
                   validated_pilot_report=dict(path=str(REPORT), sha256=REPORT_SHA), inputs=bindings,
                   native_baseline=dict(path=str(BASELINE), sha256=BASELINE_SHA,
                                        sequence_multiset_sha256=baseline_sequences),
                   prepared_baseline=dict(path=str(PREPARED_BASELINE), sha256=PREPARED_BASELINE_SHA),
                   scope='Native default component cleanup and same-command checkpoint skipping; '
                         'independent parallel-run sequence comparison is diagnostic only')
    assembly.save(directory / 'completion.json', receipt)
    try:
        for ordinal in (1, 2):
            log_path = directory / f'native_{ordinal}.log'
            with log_path.open('x') as log:
                subprocess.run(command, check=True, cwd=directory, env=assembly.environment(cpus),
                               stdout=log, stderr=subprocess.STDOUT)
            current = checkpoint_snapshot(output)
            current['dispatcher_evidence'] = dispatcher_snapshot(directory)
            snapshot = write_evidence(directory / f'native_{ordinal}.snapshot.json', current)
            receipt[f'invocation_{ordinal}_snapshot'] = snapshot
            # Persist the first full observation before a second command starts;
            # persist the second before any comparison can refuse its changes.
            assembly.save(directory / 'completion.json', receipt)
            if current['prepared_fasta_sha256'] != PREPARED_BASELINE_SHA:
                raise RuntimeError('Native prepared FASTA differs from the frozen validated input')
            observed_sequences = sequence_multiset_digest(Path(str(output) + '.Trinity.fasta'))
            if ordinal == 1:
                first = current
                receipt['historical_comparison'] = dict(
                    criterion='diagnostic_only_independent_parallel_run',
                    equal=observed_sequences == baseline_sequences,
                    baseline_sequence_multiset_sha256=baseline_sequences,
                    observed_sequence_multiset_sha256=observed_sequences)
            else:
                comparison = restart_comparison(first, current, log_path, output)
                receipt['restart_comparison'] = write_evidence(
                    directory / 'restart_comparison.json', comparison)
                assembly.save(directory / 'completion.json', receipt)
                if not comparison['passed']:
                    raise RuntimeError('Identical second invocation violated the source-bound native restart contract')
        if (any(sha(row['path']) != row['sha256'] for row in bindings)
                or sha(REPORT) != REPORT_SHA or sha(BASELINE) != BASELINE_SHA
                or sha(PREPARED_BASELINE) != PREPARED_BASELINE_SHA):
            raise RuntimeError('Validated pilot inputs changed during native cleanup smoke')
        receipt.update(status='passed', completed_utc=assembly.now(), child_commands=current['commands'],
                       retained_positive_component_finals=len(current['component_finals']),
                       final_contigs=current['final_contigs'], final_sha256=current['final_sha256'],
                       completed_sha256=current['completed_sha256'],
                       successful_child_workdirs_removed=True, default_salmon_completed=True,
                       identical_second_invocation_scientific_evidence_unchanged=True,
                       inputs_unchanged=True,
                       prepared_fasta_matches_validated_input=True,
                       native_filter_selection_verified=True,
                       dispatcher_invoked_on_restart=True,
                       aggregate_mtime_refresh_permitted=True,
                       second_invocation_child_commands_executed=0,
                       evidence=current)
    except Exception as error:
        receipt.update(status='failed', error=f'{type(error).__name__}: {error}')
        assembly.save(directory / 'completion.json', receipt)
        raise
    assembly.save(directory / 'completion.json', receipt)
    return receipt
