#!/usr/bin/env python3
"""Ordinary native FR run with native-aware same-output restart validation."""
from pathlib import Path
import argparse
import datetime
import fcntl
import hashlib
import importlib.util
import json
import os
import re
import subprocess
import sys
import time

ROOT = Path('/scratch/stiwar30/Gelatinosum_RNASeq_fresh_20261028')
RUN = ROOT / 'runs/trinity_fr_native_02'
OUTPUT = RUN / 'trinity_out'
DRIVER = ROOT / 'scripts/fr_assembly.py'
TRINITY = ROOT / 'envs/trinity-2.15.2/bin/Trinity'
DRIVER_SHA = 'd3063a79b822a3f2981ae4b74fe93759a71262090549907cf7361320534f1605'
TRINITY_SHA = 'e5de51804ee71d937f5384810b7baf97431079af8df00c6d31e43f49f3109bee'
TERMINAL = {'COMPLETED', 'FAILED', 'TIMEOUT', 'CANCELLED', 'OUT_OF_MEMORY',
            'NODE_FAIL', 'PREEMPTED', 'BOOT_FAIL', 'DEADLINE', 'REVOKED'}
FAILED_VALIDATION_PROOF_SHA = '7b1c00d152beea3c1821607804e13e1cf15e3ed71c0a326fa5db9e6233d46ace'
ENV_KEYS = ('PATH', 'BASH_ENV', 'LD_LIBRARY_PATH', 'LD_PRELOAD', 'PERL5LIB',
            'PERL_LOCAL_LIB_ROOT', 'PYTHONPATH', 'PYTHONHOME', 'JAVA_HOME',
            'JAVA_CMD', 'OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'OMP_STACKSIZE',
            'KMP_AFFINITY', 'LANG', 'LC_ALL', 'LC_CTYPE')


def sha(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as handle:
        for block in iter(lambda: handle.read(8 * 1024 ** 2), b''):
            digest.update(block)
    return digest.hexdigest()


def now():
    return datetime.datetime.now(datetime.timezone.utc).isoformat()


def sync_directory(path):
    fd = os.open(str(path), os.O_RDONLY | os.O_DIRECTORY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


def write_new(path, value):
    with Path(path).open('x') as handle:
        json.dump(value, handle, indent=2, sort_keys=True)
        handle.write('\n')
        handle.flush()
        os.fsync(handle.fileno())
    sync_directory(Path(path).parent)


def read_json(path):
    return json.loads(Path(path).read_text())


def stable_json(path, expected_sha=None):
    with Path(path).open('rb') as handle:
        before = os.fstat(handle.fileno())
        data = handle.read()
        after = os.fstat(handle.fileno())
    fields = ('st_ino', 'st_size', 'st_mtime_ns')
    if any(getattr(before, key) != getattr(after, key) for key in fields):
        raise RuntimeError('Prerequisite receipt changed while being read')
    digest = hashlib.sha256(data).hexdigest()
    if expected_sha is not None and digest != expected_sha:
        raise RuntimeError('Prerequisite receipt digest changed')
    return json.loads(data), digest



# Re-observe transient failures of read-only Slurm queries. An actual response
# is validated by the unchanged callers; no state is synthesized or inferred.
SCHEDULER_QUERY_TIMEOUT = 60
SCHEDULER_QUERY_ATTEMPTS = 3
SCHEDULER_QUERY_BUDGET = 180
SCHEDULER_QUERY_BACKOFFS = (2, 4)
SCHEDULER_TRANSIENT_ERRORS = (
    'socket timed out on send/recv operation',
    'unable to contact slurm controller',
    'unable to contact slurmdbd',
    'unable to connect to slurmdbd',
    'connection refused',
    'connection reset by peer',
    'temporarily unavailable',
)


def scheduler_readonly(argv):
    if not (isinstance(argv, (list, tuple)) and argv
            and all(isinstance(value, str) for value in argv)):
        raise RuntimeError('Scheduler retry requires an explicit read-only argument vector')
    if not (argv[0] in {'sacct', 'squeue'}
            or list(argv[:3]) == ['scontrol', 'show', 'job']):
        raise RuntimeError('Scheduler retry refuses a non-read-only command')
    deadline = time.monotonic() + SCHEDULER_QUERY_BUDGET
    for attempt in range(1, SCHEDULER_QUERY_ATTEMPTS + 1):
        remaining = deadline - time.monotonic()
        if remaining <= 0:
            raise RuntimeError('Bounded scheduler re-observation budget exhausted: ' + repr(argv[:2]))
        timeout = min(SCHEDULER_QUERY_TIMEOUT, remaining)
        result = None
        try:
            result = subprocess.run(argv, check=False, stdout=subprocess.PIPE,
                stderr=subprocess.PIPE, text=True, timeout=timeout,
                env={**os.environ, 'TZ': 'America/Phoenix'})
        except subprocess.TimeoutExpired:
            reason = 'query_timeout'
        else:
            # Successful, malformed or unsafe state observations are never retried
            # in search of a more favourable answer. Existing guards decide them.
            if result.returncode == 0:
                return result
            observed_error = (result.stderr + '\n' + result.stdout).lower()
            if not any(token in observed_error for token in SCHEDULER_TRANSIENT_ERRORS):
                return result
            reason = 'transient_scheduler_error'
        remaining = deadline - time.monotonic()
        if attempt == SCHEDULER_QUERY_ATTEMPTS or remaining <= 0:
            if result is not None:
                return result
            raise RuntimeError('Bounded scheduler query timeouts exhausted after %d attempts: %s'
                               % (attempt, repr(argv[:2])))
        delay = min(SCHEDULER_QUERY_BACKOFFS[attempt - 1], remaining)
        print(json.dumps(dict(status='read_only_scheduler_query_retry', at=now(),
            command=argv[0], attempt=attempt, maximum_attempts=SCHEDULER_QUERY_ATTEMPTS,
            reason=reason, returncode=None if result is None else result.returncode,
            timeout_seconds=timeout, backoff_seconds=delay,
            budget_seconds=SCHEDULER_QUERY_BUDGET), separators=(',', ':')),
            file=sys.stderr, flush=True)
        time.sleep(delay)
    raise RuntimeError('Scheduler re-observation did not return an actual response')


def run_readonly(command):
    if command and command[0] in {'sacct', 'squeue', 'scontrol'}:
        result = scheduler_readonly(command)
        if result.returncode:
            raise subprocess.CalledProcessError(result.returncode, command,
                output=result.stdout, stderr=result.stderr)
        # V3 check_output accepted successful stdout; existing semantic checks
        # remain below. Preserve that contract rather than accepting new states.
        return result.stdout
    return subprocess.check_output(command, text=True, timeout=20)


def queue_ids(run_command):
    text = run_command(['squeue', '-h', '-u', 'stiwar30', '-o', '%i'])
    return {re.split(r'[_.]', row.strip())[0] for row in text.splitlines() if row.strip()}


def accounting(job, run_command):
    text = run_command(['sacct', '-n', '-P', '-j', job,
                        '--format=JobIDRaw,State,ExitCode,NodeList,Submit,Start,End'])
    rows = {}
    for line in text.splitlines():
        fields = line.split('|')
        if len(fields) >= 7 and (fields[0] == job or fields[0].startswith(job + '.')):
            if fields[0] in rows:
                raise RuntimeError('Ambiguous scheduler accounting for ' + job)
            rows[fields[0]] = dict(zip(('job_id', 'state', 'exit_code', 'nodes',
                                      'submitted', 'started', 'ended'), fields[:7]))
    if job not in rows:
        raise RuntimeError('Missing exact scheduler accounting for ' + job)
    for row in rows.values():
        row['state'] = row['state'].split()[0].rstrip('+')
    return rows


def verify_timeout(job, queued, run_command):
    if not job.isdigit() or job in queued:
        raise RuntimeError('Prior allocation must be an inactive numeric job')
    rows = accounting(job, run_command)
    if rows[job]['state'] != 'TIMEOUT':
        raise RuntimeError('Own-output continuation permits actual TIMEOUT only')
    if not {job + '.batch', job + '.extern'} <= set(rows):
        raise RuntimeError('Prior batch/extern terminal evidence is incomplete')
    if any(row['state'] not in TERMINAL for row in rows.values()):
        raise RuntimeError('Prior allocation still has nonterminal steps')
    return rows


def validate_readiness(path, expected_sha):
    if sha(path) != expected_sha:
        raise RuntimeError('Readiness source binding changed')
    value = read_json(path)
    floor = value.get('minimum_free_chunk_files')
    if (value.get('status') != 'approved_native_launch'
            or value.get('wrapper_sha256') != sha(__file__)
            or value.get('run') != str(RUN) or value.get('output') != str(OUTPUT)
            or type(floor) is not int or not 1 <= floor <= 20000000):
        raise RuntimeError('Readiness must bind this exact source, output and quota floor')
    cleanup, smoke = value.get('cleanup_milestone', {}), value.get('prelaunch_smoke', {})
    cleanup_job = cleanup.get('job_id', '')
    if (not isinstance(cleanup_job, str) or not cleanup_job.isdigit()
            or cleanup_job in {'133050', '403247'}
            or not all(isinstance(cleanup.get(key), str) and cleanup[key]
                       for key in ('receipt_path', 'worker_sha256', 'readiness_sha256'))
            or not all(isinstance(smoke.get(key), str) and smoke[key]
                       for key in ('source_path', 'source_sha256', 'directory', 'proof_path'))
            or Path(smoke['proof_path']) != Path(smoke['directory']) / 'completion.json'):
        raise RuntimeError('Readiness lacks the exact cleanup and native-smoke contracts')
    return value


def verify_cleanup_milestone(contract, queued, run_command):
    job = contract['job_id']
    if job in queued:
        raise RuntimeError('Cleanup milestone allocation remains active')
    rows = accounting(job, run_command)
    if (rows[job]['state'] != 'COMPLETED' or rows[job]['exit_code'] != '0:0'
            or not {job + '.batch', job + '.extern'} <= set(rows)
            or any(row['state'] not in TERMINAL for row in rows.values())):
        raise RuntimeError('Cleanup milestone lacks actual successful parent/terminal steps')
    receipt, digest = stable_json(contract['receipt_path'], contract.get('receipt_sha256'))
    if (receipt.get('schema') != 'fr_closed_wave_cleanup_milestone_v2'
            or receipt.get('status') != 'quota_headroom_milestone_reached'
            or receipt.get('job_id') != job
            or receipt.get('worker_sha256') != contract['worker_sha256']
            or receipt.get('readiness_sha256') != contract['readiness_sha256']
            or receipt.get('minimum_free_chunks') != 4000000
            or receipt.get('remaining_scope_deferred') is not True
            or receipt.get('full_original_sweep_complete') is not False
            or receipt.get('scientific_execution') is not False):
        raise RuntimeError('Cleanup milestone receipt is unbound or misstates its scope')
    for key in ('quota', 'quota_confirmation'):
        observation = receipt.get(key, {})
        if (observation.get('hard') != 20000000 or type(observation.get('used')) is not int
                or observation.get('free') != 20000000 - observation['used']
                or observation['free'] < 4000000):
            raise RuntimeError('Cleanup milestone lacks both recorded headroom observations')
    return dict(path=contract['receipt_path'], sha256=digest, job_id=job,
                actual_accounting=rows, full_original_sweep_complete=False)


def verify_validation_correction(contract, smoke, queued, run_command):
    """Accept only the exact prior validation failure, never a scientific resume."""
    job = contract.get('failed_job')
    if job != '487292' or job in queued:
        raise RuntimeError('Validation replacement requires the exact inactive failed allocation')
    rows = accounting(job, run_command)
    if (rows[job]['state'] != 'FAILED' or rows[job]['exit_code'] != '1:0'
            or not {job + '.batch', job + '.extern'} <= set(rows)
            or any(row['state'] not in TERMINAL for row in rows.values())):
        raise RuntimeError('Failed validation predecessor lacks exact terminal accounting')
    review, review_sha = stable_json(contract['review_path'], contract['review_sha256'])
    if (review.get('status') != 'reviewed_validation_contract_correction'
            or review.get('decision') != 'native_restart_semantics_v3'
            or review.get('cross_run_equality') != 'diagnostic_only'
            or review.get('native_scientific_method_unchanged') is not True
            or review.get('failed_job') != job
            or review.get('new_smoke_source_sha256') != smoke['source_sha256']):
        raise RuntimeError('Validation correction is not bound to the reviewed new helper')
    if contract.get('failed_proof_sha256') != FAILED_VALIDATION_PROOF_SHA:
        raise RuntimeError('Failed validation proof is not the frozen original v2 receipt')
    failure, failure_sha = stable_json(contract['failed_proof_path'], FAILED_VALIDATION_PROOF_SHA)
    if (failure.get('status') != 'failed' or failure.get('job_id') != job
            or failure.get('source_sha256') != 'bfa1406b3420d5c2cb653aed5c1239122636586c557c32925fd3cceb81cbfb41'
            or failure.get('error') != 'RuntimeError: Identical second invocation changed source/component/ledger/output evidence'):
        raise RuntimeError('Preserved prior failure is not the reviewed native-restart metadata stop')
    return dict(failed_job=job, actual_accounting=rows, review_sha256=review_sha,
                failed_proof_sha256=failure_sha, scientific_resume=False)


def verify_smoke_proof(contract, original, expected_job, expected_proof_sha=None):
    source = Path(contract['source_path'])
    if sha(source) != contract['source_sha256']:
        raise RuntimeError('Pinned native smoke helper changed')
    proof, digest = stable_json(contract['proof_path'], expected_proof_sha)
    method = dict(library_type='FR', no_normalize_reads=True, cpu=32,
                  default_component_cleanup=True, native_default_salmon=True)
    sources = dict(driver_sha256=DRIVER_SHA, trinity_sha256=TRINITY_SHA,
                   salmon_sha256=sha(original.SALMON_PREFIX / 'bin/salmon'),
                   parafly_sha256=original.FIXED_SHA)
    if (proof.get('status') != 'passed' or proof.get('schema') != 'fr_native_default_cleanup_restart_smoke_v3'
            or proof.get('job_id') != expected_job
            or proof.get('source_path') != str(source.resolve())
            or proof.get('source_sha256') != contract['source_sha256']
            or proof.get('smoke_directory') != contract['directory']
            or proof.get('output_directory') != str(Path(contract['directory']) / 'trinity_out')
            or proof.get('method') != method or proof.get('native_sources') != sources
            or not all(proof.get(key) is True for key in (
                'successful_child_workdirs_removed', 'default_salmon_completed',
                'identical_second_invocation_scientific_evidence_unchanged', 'inputs_unchanged',
                'prepared_fasta_matches_validated_input', 'native_filter_selection_verified',
                'dispatcher_invoked_on_restart', 'aggregate_mtime_refresh_permitted'))
            or type(proof.get('second_invocation_child_commands_executed')) is not int
            or proof['second_invocation_child_commands_executed'] != 0
            or proof.get('historical_comparison', {}).get('criterion') != 'diagnostic_only_independent_parallel_run'
            or type(proof.get('historical_comparison', {}).get('equal')) is not bool
            or proof.get('child_commands', 0) < 1
            or proof.get('retained_positive_component_finals', 0) < 1
            or proof.get('final_contigs', 0) < 1):
        raise RuntimeError('Native default-cleanup/restart proof is unbound or failed')
    return dict(path=contract['proof_path'], sha256=digest,
                source_path=str(source), source_sha256=contract['source_sha256'],
                job_id=expected_job)


def compare_resume(launch, latest, previous_job, inputs, command, environment, sources):
    if (launch.get('run') != str(RUN) or launch.get('output') != str(OUTPUT)
            or launch.get('inputs') != inputs or launch.get('command') != command
            or launch.get('environment') != environment or launch.get('sources') != sources):
        raise RuntimeError('Resume changes this run\'s inputs, command, environment or sources')
    if latest.get('job_id') != previous_job:
        raise RuntimeError('Resume must name this run\'s latest recorded allocation')


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--readiness', required=True, type=Path)
    parser.add_argument('--readiness-sha256', required=True)
    parser.add_argument('--resume', action='store_true')
    parser.add_argument('--previous-job')
    args = parser.parse_args(argv)
    if args.resume != bool(args.previous_job):
        parser.error('--resume and --previous-job must be supplied together')
    readiness = validate_readiness(args.readiness, args.readiness_sha256)
    job = os.environ.get('SLURM_JOB_ID', '')
    if (not job.isdigit() or job == args.previous_job
            or os.environ.get('SLURM_CPUS_PER_TASK') != '32'
            or int(os.environ.get('SLURM_MEM_PER_NODE', '0')) < 384 * 1024
            or int(os.environ.get('SLURM_JOB_NUM_NODES', '0')) != 1):
        raise RuntimeError('Expected one node, 32 allocated CPUs and at least 384 GiB')
    run_command = run_readonly
    queued = queue_ids(run_command)
    if {'133050', '403247'} & queued:
        raise RuntimeError('Old assembly or cleanup remains active; do not overlap')
    old_cleanup = accounting('403247', run_command)
    if (not {'403247.batch', '403247.extern'} <= set(old_cleanup)
            or any(row['state'] not in TERMINAL for row in old_cleanup.values())):
        raise RuntimeError('Old cleanup lacks terminal allocation/step accounting')
    milestone = verify_cleanup_milestone(readiness['cleanup_milestone'], queued, run_command)
    for protected_job in ('133051', '133052', '133053'):
        fields = dict(re.findall(r'(\S+?)=(\S+)', run_command(
            ['scontrol', 'show', 'job', protected_job, '-o'])))
        if fields.get('JobState') != 'PENDING' or fields.get('Reason') != 'JobHeldUser':
            raise RuntimeError('Old continuation/archive protection changed')
    correction = verify_validation_correction(readiness['validation_correction'], readiness['prelaunch_smoke'], queued, run_command)
    quota_text = run_command(['beegfs-ctl', '--getquota', '--uid', '1907640'])
    rows = re.findall(r'^\s*stiwar30\|1907640\|\|[^|]+\|[^|]+\|\|\s*(\d+)\|\s*(\d+)\s*$',
                      quota_text, re.M)
    floor = readiness['minimum_free_chunk_files']
    if (len(rows) != 1 or int(rows[0][1]) != 20000000
            or int(rows[0][1]) - int(rows[0][0]) < floor):
        raise RuntimeError('Actual quota does not meet the explicitly reviewed launch floor')
    if sha(DRIVER) != DRIVER_SHA or sha(TRINITY) != TRINITY_SHA:
        raise RuntimeError('Validated input reader or installed Trinity changed')
    if os.environ.get('BASH_ENV') != '/usr/share/lmod/lmod/init/bash':
        raise RuntimeError('Preserve the tested inherited BASH_ENV')
    spec = importlib.util.spec_from_file_location('validated_FR_input_reader', DRIVER)
    original = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(original)
    inputs = original.collect_inputs()
    if inputs['strand_mode'] != 'FR':
        raise RuntimeError('Expected approved FR inputs')
    launch_path = RUN / 'native_launch.json'
    if args.resume:
        if RUN.is_symlink() or not RUN.is_dir():
            raise RuntimeError('Resume requires this run\'s existing real directory')
        launch = read_json(launch_path)
        smoke = verify_smoke_proof(readiness['prelaunch_smoke'], original,
            launch['first_job_id'], launch['prelaunch_smoke']['sha256'])
    else:
        if RUN.exists() or RUN.is_symlink():
            raise FileExistsError('Fresh run refuses existing production output')
        smoke_contract = readiness['prelaunch_smoke']
        if sha(smoke_contract['source_path']) != smoke_contract['source_sha256']:
            raise RuntimeError('Pinned native smoke helper changed before execution')
        smoke_spec = importlib.util.spec_from_file_location('native_default_cleanup_smoke',
                                                          smoke_contract['source_path'])
        smoke_helper = importlib.util.module_from_spec(smoke_spec)
        smoke_spec.loader.exec_module(smoke_helper)
        smoke_helper.run_smoke(original, Path(smoke_contract['directory']), 32, 16)
        smoke = verify_smoke_proof(smoke_contract, original, job)
        # The smoke itself writes to scratch; admit production only on a fresh quota read.
        quota_text = run_command(['beegfs-ctl', '--getquota', '--uid', '1907640'])
        rows = re.findall(r'^\s*stiwar30\|1907640\|\|[^|]+\|[^|]+\|\|\s*(\d+)\|\s*(\d+)\s*$',
                          quota_text, re.M)
        if (len(rows) != 1 or int(rows[0][1]) != 20000000
                or int(rows[0][1]) - int(rows[0][0]) < floor):
            raise RuntimeError('Post-smoke quota does not meet the reviewed production floor')
        RUN.mkdir(exist_ok=False)
        sync_directory(RUN.parent)
    with (RUN / 'native.execution.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        dispatcher = RUN / 'parafly32.sh'
        if args.resume:
            launch = read_json(launch_path)
            if dispatcher.is_symlink() or sha(dispatcher) != launch.get('dispatcher_sha256'):
                raise RuntimeError('Original native dispatcher changed')
        else:
            original.dispatcher(dispatcher, 32)
            with dispatcher.open('rb') as handle:
                os.fsync(handle.fileno())
            sync_directory(RUN)
        command = [str(original.TRINITY), '--seqType', 'fq',
            '--left', ','.join(inputs['left']), '--right', ','.join(inputs['right']),
            '--SS_lib_type', 'FR', '--no_normalize_reads', '--CPU', '32',
            '--max_memory', '200G', '--min_contig_length', '200', '--no_version_check',
            '--output', str(OUTPUT), '--grid_exec', str(dispatcher)]
        native_environment = original.environment(32)
        environment = {key: native_environment.get(key) for key in ENV_KEYS}
        environment['BASH_ENV_sha256'] = sha(environment['BASH_ENV'])
        sources = dict(wrapper_sha256=sha(__file__), driver_sha256=sha(DRIVER),
                       trinity_sha256=sha(TRINITY), dispatcher_sha256=sha(dispatcher))
        prior = None
        if args.resume:
            latest = read_json(RUN / 'latest_attempt.json')
            compare_resume(launch, latest, args.previous_job, inputs, command, environment, sources)
            if launch.get('prelaunch_smoke') != smoke or launch.get('cleanup_milestone') != milestone:
                raise RuntimeError('Resume changes the original smoke or cleanup prerequisite evidence')
            prior_start = RUN / 'attempts' / args.previous_job / 'start.json'
            if latest.get('start_sha256') != sha(prior_start):
                raise RuntimeError('Latest attempt receipt changed')
            start = read_json(prior_start)
            if start.get('job_id') != args.previous_job or start.get('launch_sha256') != sha(launch_path):
                raise RuntimeError('Prior allocation is not bound to this exact launch')
            prior_result = prior_start.parent / 'result.json'
            if prior_result.exists() and read_json(prior_result).get('returncode') == 0:
                raise RuntimeError('Native process already returned zero; inspect its outputs')
            prior = verify_timeout(args.previous_job, queued, run_command)
        else:
            write_new(launch_path, dict(created_at=now(), first_job_id=job, run=str(RUN),
                output=str(OUTPUT), inputs=inputs, command=command, environment=environment,
                sources=sources, dispatcher_sha256=sha(dispatcher),
                prelaunch_smoke=smoke, cleanup_milestone=milestone, validation_correction=correction,
                readiness=dict(path=str(args.readiness), sha256=args.readiness_sha256),
                native_component_cleanup=True, outer_full_cleanup=False))
        attempts = RUN / 'attempts'
        attempts.mkdir(exist_ok=True)
        attempt = attempts / job
        attempt.mkdir(exist_ok=False)
        sync_directory(attempts)
        write_new(attempt / 'start.json', dict(job_id=job, started_at=now(),
            launch_sha256=sha(launch_path), previous_job=args.previous_job,
            actual_previous_accounting=prior, actual_cleanup_accounting=old_cleanup,
            validation_correction=correction,
            readiness=dict(path=str(args.readiness), sha256=args.readiness_sha256),
            quota_observation=quota_text, minimum_free_chunk_files=floor))
        pointer = RUN / ('latest_attempt.' + job + '.json')
        write_new(pointer, dict(job_id=job, start_sha256=sha(attempt / 'start.json')))
        os.replace(pointer, RUN / 'latest_attempt.json')
        sync_directory(RUN)
        print(json.dumps(dict(job_id=job, command=command, output=str(OUTPUT),
                             resumed_after_actual_timeout=args.previous_job)), flush=True)
        result = subprocess.run(command, cwd=RUN, env=native_environment, check=False)
        write_new(attempt / 'result.json', dict(job_id=job, ended_at=now(),
            returncode=result.returncode, native_exit_zero_requires_output_review=True))
        return result.returncode if result.returncode >= 0 else 128 - result.returncode


if __name__ == '__main__':
    raise SystemExit(main())
