#!/usr/bin/env python3
"""Fresh, source-bound functional annotation stages; importing performs no work.

Every execution needs its registered Slurm role, an exact immutable plan/ledger,
and a new stage directory. Failures and partial outputs stay in place. Nothing
here submits jobs, resumes scientific work, changes input reads, filters source
transcripts, assigns host identity, or runs expression testing.
"""
import argparse
import contextlib
import datetime
import fcntl
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path
import re
import shutil
import stat
import subprocess
import sys
from urllib.parse import unquote

R = Path('/scratch/stiwar30/Gelatinosum_RNASeq_fresh_20261028')
H = Path('/home/stiwar30/Gelatinosum_RNASeq_archive_20261029/history/functional_annotation_fr02_recovery_20261109')
RUN = R / 'runs/functional_annotation_fr_native_02_recovery_20261109'
ENV = R / 'envs/functional-annotation-20261109'
FINAL = R / 'runs/trinity_fr_native_02/trinity_out.Trinity.fasta'
FINAL_SHA = '4c69af6c69ce89786cd9aac19c0caaccbd4250b3da97067b072243579518d548'
PROOF = Path('/home/stiwar30/Gelatinosum_RNASeq_archive_20261029/history/native_fr02_completion_20261108/verification/completion.json')
PROOF_SHA = 'd35e0e4524446a8753a2de4dcdff688c00e948b26afe1d6e48a1f79653ef2002'
IPR = Path('/packages/apps/interproscan/5.76-107.0/interproscan.sh')
APPS = ['AntiFam', 'CDD', 'Coils', 'FunFam', 'Gene3D', 'Hamap', 'MobiDBLite', 'NCBIfam', 'PANTHER', 'Pfam', 'PIRSF', 'PIRSR', 'PRINTS', 'ProSitePatterns', 'ProSiteProfiles', 'SFLD', 'SMART', 'SUPERFAMILY']
ROLES = {'env_setup','reference_setup','runtime_validate','orf_candidates','orf_support','orf_predict','protein_split','interproscan','eggnog','rfam','integrate'}
ARRAYS = {'orf_support','interproscan','eggnog','rfam'}
SCHEMA = 'functional_annotation_stage_v1'
HASH = re.compile(r'[0-9a-f]{64}')
AA = set('ACDEFGHIKLMNPQRSTVWYBXZJUO')
DNA = set('ACGTNRYKMSWBDHV')
BASH_ENV = '/usr/share/lmod/lmod/init/bash'
TABLE = dict(zip((a+b+c for a in 'TCAG' for b in 'TCAG' for c in 'TCAG'),
                 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))
REV = str.maketrans('ACGTNRYKMSWBDHV', 'TGCANYRMKSWVHDB')


def need(ok, message):
    if not ok:
        raise RuntimeError(message)


def now():
    return datetime.datetime.now(datetime.timezone.utc).isoformat()


def encoded(obj):
    return (json.dumps(obj, sort_keys=True, indent=2) + '\n').encode()


def identity(path):
    s = Path(path).lstat()
    return dict(inode=s.st_ino, mode=s.st_mode, size=s.st_size, mtime_ns=s.st_mtime_ns)


def canonical(path):
    p = Path(path)
    need(p.is_absolute() and '..' not in p.parts, 'Absolute canonical path required')
    for q in [*reversed(p.parents), p]:
        if q.exists() or q.is_symlink():
            need(not q.is_symlink(), 'Symlink refused: ' + str(q))
    return p


def mkdir(path):
    p = canonical(path)
    p.mkdir(parents=True, exist_ok=True, mode=0o750)
    need(p.is_dir(), 'Directory required')
    return p


def syncdir(path):
    fd = os.open(path, os.O_RDONLY | os.O_DIRECTORY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


def exclusive(path, data):
    path = canonical(path)
    fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NOFOLLOW, 0o440)
    with os.fdopen(fd, 'wb') as f:
        f.write(data)
        f.flush()
        os.fsync(f.fileno())
    syncdir(path.parent)


def digest(path):
    p = canonical(path)
    before = identity(p)
    need(stat.S_ISREG(before['mode']), 'Regular file required: ' + str(p))
    h = hashlib.sha256()
    fd = os.open(p, os.O_RDONLY | os.O_NOFOLLOW)
    with os.fdopen(fd, 'rb') as f:
        s = os.fstat(f.fileno())
        need((s.st_ino, s.st_mode, s.st_size, s.st_mtime_ns) == tuple(before[k] for k in ('inode','mode','size','mtime_ns')), 'Input replaced before open')
        for block in iter(lambda: f.read(4 * 1024**2), b''):
            h.update(block)
    need(identity(p) == before, 'Input changed while hashing')
    return h.hexdigest()


def reference(path):
    p = canonical(path)
    return dict(path=str(p), sha256=digest(p), identity=identity(p))


def bound(ref, check_sha=True):
    need(isinstance(ref, dict) and HASH.fullmatch(ref.get('sha256','')), 'Exact SHA256 binding required')
    p = canonical(ref.get('path',''))
    observed = identity(p)
    need(stat.S_ISREG(observed['mode']), 'Bound input is not a regular file')
    if ref.get('identity'):
        # Historical records sometimes include extra reported fields; scientific
        # portable identity uses inode/mode/size/mtime, never cross-node st_dev.
        need(all(observed[k] == ref['identity'][k] for k in observed), 'Bound input identity changed: ' + str(p))
    if check_sha:
        need(digest(p) == ref['sha256'], 'Bound input SHA changed: ' + str(p))
    return p


def bound_json(ref):
    p = bound(ref)
    need(identity(p)['size'] <= 20 * 1024**2, 'Oversized metadata')
    return json.loads(p.read_bytes())


def fasta(path, alphabet=None, allow_empty=False):
    """Strict unique IDs, original descriptions, no quiet sequence changes."""
    p = canonical(path)
    before = identity(p)
    out = {}
    header = None
    pieces = []
    def flush():
        if header is None:
            return
        key = header.split()[0]
        seq = ''.join(pieces)
        need(key and key not in out and seq, 'Empty/duplicate FASTA record')
        need(seq == seq.upper(), 'Lowercase sequence is not silently changed')
        if alphabet is not None:
            need(set(seq) <= alphabet, 'Invalid FASTA alphabet for ' + key)
        out[key] = (header, seq)
    with p.open() as f:
        for line in f:
            line = line.rstrip('\r\n')
            if line.startswith('>'):
                flush()
                header = line[1:]
                need(header and not any(c in header for c in '\t\r\n'), 'Invalid FASTA header')
                pieces = []
            else:
                need(header is not None and line and not any(c.isspace() for c in line), 'Malformed FASTA sequence')
                pieces.append(line)
    flush()
    need(out or allow_empty, 'Empty FASTA input')
    need(identity(p) == before, 'FASTA changed during parse')
    return out


def write_fasta(path, records):
    raw = bytearray()
    for header, sequence in records:
        raw.extend(('>' + header + '\n').encode())
        for pos in range(0, len(sequence), 80):
            raw.extend((sequence[pos:pos+80] + '\n').encode())
    exclusive(path, raw)
    return reference(path)


def canonical_peptides(source, target, proof_path):
    original = fasta(source, AA | {'*'}, allow_empty=True)
    output = []
    changes = []
    for key, (header, sequence) in original.items():
        terminal = sequence.endswith('*')
        seq = sequence[:-1] if terminal else sequence
        need(seq and '*' not in seq, 'Internal/repeated stop codon in ' + key)
        output.append((header, seq))
        if terminal:
            changes.append(key)
    result = write_fasta(target, output)
    proof = dict(schema='terminal_stop_only_peptide_transform_v1', source=reference(source), output=result,
                 records=len(original), terminal_stop_removed_count=len(changes), changed_ids=changes,
                 ids_descriptions_order_unchanged=True, only_one_terminal_asterisk_removed=True,
                 no_internal_sequence_change=True)
    exclusive(proof_path, encoded(proof))
    return result, proof


def split_fasta(source, directory, name='chunk', count=32):
    need(type(count) is int and count == 32, 'Exactly 32 chunks required')
    records = fasta(source, AA, allow_empty=True)
    folder = canonical(directory)
    folder.mkdir(exist_ok=False, mode=0o750)
    # Longest-first greedy assignment balances amino acid workload. ID tie break
    # and deterministic bucket tie break make assignments reproducible.
    buckets = [[] for _ in range(count)]
    totals = [0] * count
    for key, record in sorted(records.items(), key=lambda item: (-len(item[1][1]), item[0])):
        target = min(range(count), key=lambda n: (totals[n], n))
        buckets[target].append(record)
        totals[target] += len(record[1])
    chunks = []
    for task in range(count):
        ref = write_fasta(folder / f'{name}_{task:02d}.faa', buckets[task])
        chunks.append(dict(task=task, records=len(buckets[task]), residues=totals[task], **ref))
    need(sum(x['records'] for x in chunks) == len(records), 'Split record closure failed')
    manifest = dict(schema='balanced_protein_chunks_v1', source=reference(source), chunks=chunks,
                    chunk_count=count, records=len(records), residues=sum(totals), algorithm='length_desc_id_then_least_residues_task')
    exclusive(folder / 'chunks.json', encoded(manifest))
    return manifest


def translated(cds):
    need(set(cds) <= DNA, 'Invalid CDS alphabet')
    return ''.join(TABLE.get(cds[i:i+3], 'X') for i in range(0, len(cds)-2, 3))


def reverse_complement(seq):
    need(set(seq) <= DNA, 'Invalid nucleotide alphabet')
    return seq.translate(REV)[::-1]


def parse_gff(path):
    out = {}
    before = identity(path)
    with Path(path).open() as f:
        for line in f:
            if line.startswith('#') or not line.strip():
                continue
            v = line.rstrip('\r\n').split('\t')
            need(len(v) == 9, 'GFF3 must have nine columns')
            if v[2] != 'CDS':
                continue
            attrs = {}
            for pair in v[8].split(';'):
                if pair:
                    key, value = pair.split('=', 1)
                    need(key not in attrs, 'Duplicate GFF3 attribute')
                    attrs[key] = unquote(value)
            key = attrs.get('Parent','')
            need(key and ',' not in key and key not in out, 'One complete transcript-coordinate CDS per ORF required')
            start, end = int(v[3]), int(v[4])
            need(1 <= start <= end and v[6] in ('+','-') and v[7] == '0', 'Invalid transcript-coordinate CDS/phase')
            out[key] = dict(transcript=v[0], start=start, end=end, strand=v[6], phase=0)
    need(identity(path) == before, 'GFF changed during parse')
    return out


def validate_orfs(transcripts, proteins, cds, gff3, allow_empty=False):
    tx = fasta(transcripts, DNA)
    aa = fasta(proteins, AA | {'*'}, allow_empty=allow_empty)
    nt = fasta(cds, DNA, allow_empty=allow_empty)
    coords = parse_gff(gff3)
    need(set(aa) == set(nt) == set(coords), 'Peptide/CDS/GFF3 ID sets differ')
    counts = dict(orfs=len(aa), plus=0, minus=0, terminal_stop=0, ambiguous_codon=0, trailing_partial_bases=0)
    for key in aa:
        header, peptide = aa[key]
        c = coords[key]
        need(c['transcript'] in tx, 'Unknown transcript in ORF GFF3')
        seq = tx[c['transcript']][1]
        need(c['end'] <= len(seq), 'CDS coordinate exceeds transcript')
        extracted = seq[c['start']-1:c['end']]
        if c['strand'] == '-':
            extracted = reverse_complement(extracted)
        need(extracted == nt[key][1], 'GFF3 extraction does not equal native CDS: ' + key)
        actual = translated(extracted)
        canonical = peptide[:-1] if peptide.endswith('*') else peptide
        coding = actual[:-1] if actual.endswith('*') else actual
        need(canonical and '*' not in canonical and '*' not in coding, 'Internal stop in translated ORF')
        need(canonical == coding, 'Native peptide does not equal standard-code CDS translation: ' + key)
        remainder = len(extracted) % 3
        if remainder:
            kind = re.search(r'\btype:([A-Za-z0-9_]+)', header)
            need(kind and kind.group(1) in ('3prime_partial','internal'), 'Trailing incomplete codon without explicit native 3-prime partial annotation')
        counts['trailing_partial_bases'] += remainder
        counts['terminal_stop'] += int(peptide.endswith('*'))
        counts['ambiguous_codon'] += actual.count('X')
        counts['plus' if c['strand'] == '+' else 'minus'] += 1
    return dict(schema='transdecoder_exact_coordinate_translation_validation_v1', **counts,
                code='NCBI_standard_1', both_strands=True, min_candidate_aa=100,
                peptide_ids_equal_cds_equal_gff=True, exact_transcript_coordinate_extraction=True,
                actual_translation_verified=True, source_transcripts=reference(transcripts),
                proteins=reference(proteins), cds=reference(cds), gff3=reference(gff3))


def validate_blast(path, queries):
    rows = 0
    hits = set()
    subjects = {}
    with Path(path).open() as f:
        for line in f:
            if not line.strip() or line.startswith('#'):
                continue
            v = line.rstrip('\r\n').split('\t')
            need(len(v) == 12 and v[0] in queries, 'Malformed/foreign BLASTP query')
            length = len(queries[v[0]][1])
            qstart, qend = int(v[6]), int(v[7])
            need(1 <= qstart <= qend <= length and 0 <= float(v[2]) <= 100 and int(v[3]) > 0,
                 'BLASTP amino-acid coordinates/identity invalid')
            need(math.isfinite(float(v[10])) and 0 <= float(v[10]) <= 1e-5 and math.isfinite(float(v[11])) and float(v[11]) >= 0,
                 'BLASTP e-value/score invalid')
            need(v[0] not in subjects or subjects[v[0]] == v[1], 'BLASTP max_target_seqs 1 emitted multiple subjects')
            subjects[v[0]] = v[1]
            hits.add(v[0]); rows += 1
    return dict(rows=rows, queries_with_hits=sorted(hits))


def validate_pfam(path, queries):
    rows = 0
    models = set()
    hits = set()
    with Path(path).open() as f:
        for line in f:
            if not line.strip() or line.startswith('#'):
                continue
            v = line.split(maxsplit=22)
            need(len(v) >= 22 and v[3] in queries, 'Malformed/foreign Pfam query')
            need(int(v[5]) == len(queries[v[3]][1]), 'Pfam query length differs')
            need(1 <= int(v[17]) <= int(v[18]) <= int(v[5]), 'Pfam amino-acid coordinates invalid')
            for col in (6, 11, 12):
                need(math.isfinite(float(v[col])) and float(v[col]) >= 0, 'Invalid Pfam e-value')
            models.add(v[1].split('.')[0]); hits.add(v[3]); rows += 1
    return dict(rows=rows, models=sorted(models), queries_with_hits=sorted(hits))


def validate_interpro(path, queries):
    rows = 0; models = set(); applications = set(); entries = set()
    with Path(path).open() as f:
        for line in f:
            if not line.strip() or line.startswith('#'):
                continue
            v = line.rstrip('\r\n').split('\t')
            need(11 <= len(v) <= 15 and v[0] in queries, 'Malformed/foreign InterPro query')
            seq = queries[v[0]][1]
            need(v[1].lower() == hashlib.md5(seq.encode()).hexdigest() and int(v[2]) == len(seq), 'InterPro sequence MD5/length differs')
            need(1 <= int(v[6]) <= int(v[7]) <= len(seq) and v[9] == 'T', 'Invalid InterPro coordinates/status')
            need(v[3] in APPS, 'Unexpected InterPro application')
            models.add(v[4].split('.')[0]); applications.add(v[3]); rows += 1
            if len(v) >= 12 and v[11] != '-':
                need(re.fullmatch(r'IPR[0-9]{6}',v[11]), 'Malformed InterPro entry accession')
                entries.add(v[11])
    return dict(rows=rows, signatures=sorted(models), interpro_entries=sorted(entries), applications_with_hits=sorted(applications))


def validate_eggnog(path, queries):
    header = None; seen = set(); hits = set(); rows = 0
    with Path(path).open() as f:
        for line in f:
            if not line.strip():
                continue
            if line.startswith('#query\t'):
                need(header is None, 'Duplicate eggNOG semantic header')
                header = line.lstrip('#').rstrip('\r\n').split('\t')
                need(len(header) == len(set(header)) and {'query','seed_ortholog','evalue','score','GOs','EC','KEGG_ko'} <= set(header), 'Unsupported eggNOG semantic columns')
                continue
            if line.startswith('#'):
                continue
            need(header is not None, 'eggNOG table missing semantic header')
            fields = line.rstrip('\r\n').split('\t')
            need(len(fields) == len(header), 'eggNOG field count differs')
            v = dict(zip(header, fields)); q = v['query']
            need(q in queries and q not in seen, 'Foreign/duplicate eggNOG query')
            seen.add(q); rows += 1
            if v['seed_ortholog'] not in ('','-'):
                hits.add(q)
                need(math.isfinite(float(v['evalue'])) and float(v['evalue']) >= 0 and math.isfinite(float(v['score'])), 'Invalid eggNOG e-value/score')
    need(header is not None, 'eggNOG table missing semantic header')
    return dict(rows=rows, queries_with_seed=sorted(hits))


def load_module(ref, label):
    p = bound(ref)
    spec = importlib.util.spec_from_file_location(label, p)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    need(digest(p) == ref['sha256'], 'Loaded worker source changed')
    return module


def validate_rfam(path, queries, module):
    rows = 0; families = set(); included = set()
    with Path(path).open() as f:
        for line in f:
            if not line.strip() or line.startswith('#'):
                continue
            rec = module.rfam_row(line.rstrip('\r\n'), dict(program='cmscan',format=2))
            need(rec['transcript'] in queries, 'Foreign Rfam transcript')
            seq = queries[rec['transcript']][1]
            need(1 <= min(rec['start'],rec['end']) <= max(rec['start'],rec['end']) <= len(seq), 'Rfam nucleotide coordinates invalid')
            rows += 1
            if rec['eligible_family_evidence']:
                families.add(rec['accession'].split('.')[0]); included.add(rec['transcript'])
    return dict(rows=rows, eligible_families=sorted(families), eligible_transcripts=sorted(included), program='cmscan', format=2)


def copy_tree(source, destination, expected=None):
    source = canonical(source); destination = canonical(destination)
    need(source.is_dir() and not destination.exists(), 'Fresh copy destination required')
    files = []
    for root, dirs, names in os.walk(source, followlinks=False):
        for name in dirs:
            need(not (Path(root)/name).is_symlink(), 'Symlink directory in TransDecoder work')
        for name in names:
            p = canonical(Path(root)/name)
            need(stat.S_ISREG(p.lstat().st_mode), 'Non-regular TransDecoder work file')
            files.append(reference(p))
            need(len(files) <= 4096, 'Unexpected TransDecoder file count')
    files.sort(key=lambda x:x['path'])
    if expected is not None:
        need(files == sorted(expected,key=lambda x:x['path']), 'Completed candidate work tree changed')
    destination.mkdir(mode=0o750)
    for ref in files:
        rel = Path(ref['path']).relative_to(source)
        mkdir((destination/rel).parent)
        with Path(ref['path']).open('rb') as src:
            exclusive(destination/rel, src.read())
        need(digest(destination/rel) == ref['sha256'], 'TransDecoder copy digest differs')
        bound(ref)
        os.chmod(destination/rel, 0o640)
    return files


def tree_refs(path):
    output = []
    p = canonical(path)
    for root, dirs, names in os.walk(p, followlinks=False):
        for n in dirs:
            need(not (Path(root)/n).is_symlink(), 'Symlink directory in work tree')
        for n in sorted(names):
            output.append(reference(Path(root)/n))
    return sorted(output, key=lambda x:x['path'])


def command(argv, stage, label, cwd=None, env=None, timeout=None):
    need(isinstance(argv,list) and argv and all(isinstance(x,str) and '\x00' not in x for x in argv), 'Exact command argv required')
    logs = mkdir(stage/'logs')
    record = dict(argv=argv, cwd=str(cwd or stage), started_utc=now(), label=label)
    exclusive(logs/(label+'.command.json'), encoded(record))
    with (logs/(label+'.stdout')).open('xb') as out, (logs/(label+'.stderr')).open('xb') as err:
        result = subprocess.run(argv, cwd=cwd or stage, env=env, stdin=subprocess.DEVNULL, stdout=out, stderr=err, timeout=timeout, check=False)
    record.update(returncode=result.returncode, finished_utc=now(), stdout=reference(logs/(label+'.stdout')), stderr=reference(logs/(label+'.stderr')))
    exclusive(logs/(label+'.result.json'), encoded(record))
    need(result.returncode == 0, 'Native command failed: ' + label + ' exit ' + str(result.returncode))
    return record


def cpu_count(spec, environ):
    raw = environ.get('SLURM_CPUS_PER_TASK','')
    need(raw.isdecimal() and int(raw) == spec['cpus'], 'Allocated CPUs differ from source-bound role')
    return int(raw)


def read_ledger(planref):
    path = H/'inputs/functional_annotation.execution.v1.json'
    side = canonical(Path(str(path)+'.sha256'))
    raw = side.read_text().strip()
    sha = raw.split()[0]
    ledger = bound_json(dict(path=str(path),sha256=sha))
    need(ledger.get('schema') == 'functional_annotation_fr02_execution_v1' and ledger.get('plan') == planref, 'Execution ledger belongs to another plan')
    return ledger, reference(path)


def recovery_context(plan):
    prior = Path('/home/stiwar30/Gelatinosum_RNASeq_archive_20261029/history/functional_annotation_fr02_20261109')
    oldrun = R/'runs/functional_annotation_fr_native_02'
    expected_plan = dict(path=str(prior/'inputs/functional_annotation.plan.v2.json'),sha256='8d138aa5656da8e631560c366ab5f74aac2adf1fd22116619da7e123ad55e10a')
    expected_ledger = dict(path=str(prior/'inputs/functional_annotation.execution.v1.json'),sha256='d9c26b6959010f715e4ce53eb9b66db1e25b742e60d3227d0d58fd01c583cb09')
    item = plan.get('recovery')
    need(isinstance(item,dict) and set(item) == {'previous_plan','previous_execution','admission'} and item['previous_plan'] == expected_plan and item['previous_execution'] == expected_ledger, 'Exact failed graph recovery bindings required')
    admission = bound_json(item['admission'])
    need(admission.get('schema') == 'functional_annotation_fr02_recovery_admission_v1' and admission.get('status') == 'passed_for_fresh_recovery' and admission.get('previous_plan') == expected_plan and admission.get('previous_execution') == expected_ledger, 'Wrong immutable recovery admission')
    need(admission.get('failed_job_id') == '786976' and admission.get('failed_role') == 'env_setup' and type(admission.get('allocation_count')) is int and admission['allocation_count'] == 135 and admission.get('scientific_stage_outputs_absent') is True and admission.get('original_failed_history_preserved') is True and admission.get('scientific_work_reused') is False, 'Recovery cannot adopt prior scientific work')
    oldplan = bound_json(expected_plan);ledger = bound_json(expected_ledger)
    need(ledger.get('schema') == 'functional_annotation_fr02_execution_v1' and ledger.get('status') == 'registered_held' and ledger.get('plan') == expected_plan and ledger.get('jobs',{}).get('env_setup') == '786976', 'Original failed graph ledger differs')
    failure_ref = dict(path=str(oldrun/'stages/env_setup/failure.json'),sha256='a9ff08c9f931e4b9ea65131da34c47c91e23b928cdcbc97f556fb0ed27233a53')
    failure = bound_json(failure_ref)
    need(failure.get('status') == 'failed' and failure.get('role') == 'env_setup' and failure.get('plan') == expected_plan and failure.get('logical_job_id') == '786976' and failure.get('actual_slurm_job_id') == '786976' and failure.get('ledger',{}).get('sha256') == expected_ledger['sha256'] and failure.get('worker') == dict(path=str(prior/'scripts/functional_annotation_fr02_worker_v1_20261109.py'),sha256='cb3b3d572116c5c7f14d201275524c1cf569c8a9348bd02c2071443f69fc4ca4') and failure.get('error') == 'Oversized package metadata', 'Original failed receipt changed')
    for spec in oldplan['graph']:
        stage = canonical(oldrun/'stages'/spec['role'])
        if spec['role'] == 'env_setup':
            canonical(stage/'completion.json')
            need(not (stage/'completion.json').exists(), 'Original failed setup must remain failed')
        else:
            need(not stage.exists(), 'Prior scientific stage exists; reviewed fresh-only recovery refused')
    need(oldrun != RUN, 'Fresh recovery scientific namespace required')
    return dict(admission=item['admission'],previous_plan=expected_plan,previous_execution=expected_ledger,original_failure=failure_ref,scientific_work_reused=False)

def validate_context(planref, role, task, environ=None):
    environ = os.environ if environ is None else environ
    need(role in ROLES and os.getuid() == 1907640, 'Approved role and SOL owner required')
    need(environ.get('SLURM_JOB_ID','').isdecimal(), 'Slurm compute allocation required')
    need(environ.get('BASH_ENV') == BASH_ENV, 'Preserved module initialization required')
    p = bound_json(planref)
    need(p.get('schema') == 'functional_annotation_fr02_plan_v1' and p.get('project_root') == str(R) and p.get('home_root') == str(H) and p.get('run_dir') == str(RUN), 'Plan namespace/schema differs')
    need(p.get('scope') == dict(preserve_all_transcripts=True,taxonomy_filtering=False,expression_testing=False), 'Scientific scope changed')
    recovery = recovery_context(p)
    sources = p.get('sources',[])
    own = next((x for x in sources if Path(x['path']).name == Path(__file__).name), None)
    need(own and Path(own['path']) == Path(__file__) and digest(__file__) == own['sha256'], 'Worker source is not the pinned deployed source')
    specs = [x for x in p['graph'] if x['role'] == role]
    need(len(specs) == 1, 'Unique role required')
    spec = specs[0]
    ledger, ledgerref = read_ledger(planref)
    jobs = ledger.get('jobs',{})
    need(role in jobs, 'Role not registered')
    record = jobs[role]
    job = str(record.get('job_id', record)) if isinstance(record,dict) else str(record)
    if role in ARRAYS:
        need(type(task) is int and 0 <= task < 32 and environ.get('SLURM_ARRAY_TASK_ID') == str(task), 'Exact array task required')
        need(environ.get('SLURM_ARRAY_JOB_ID') == job and spec.get('array') == '0-31%2', 'Exact registered array required')
    else:
        need(task is None and not environ.get('SLURM_ARRAY_TASK_ID') and environ['SLURM_JOB_ID'] == job and not spec.get('array'), 'Exact registered scalar job required')
    cpus = cpu_count(spec,environ)
    need(p['final_verification'] == dict(path=str(PROOF),sha256=PROOF_SHA), 'Native final proof binding differs')
    proof = bound_json(p['final_verification'])
    need(proof.get('status') == 'passed' and p['final'] == proof['final'], 'Native final proof not passed or final differs')
    need(p['final']['path'] == str(FINAL) and p['final']['sha256'] == FINAL_SHA, 'Native final identity differs')
    bound(p['final'])
    fa = p.get('functional_annotation')
    need(isinstance(fa,dict) and fa.get('environment') == str(ENV) and fa.get('interproscan') == str(IPR), 'Exact annotation runtime required')
    need(len(fa.get('runtime_files',[])) == 3 and {Path(x['path']).name for x in fa['runtime_files']} == {'interproscan.sh','interproscan.properties','5.76-107.0.lua'}, 'Three exact installed InterPro runtime source bindings required')
    for ref in fa['runtime_files']:
        bound(ref)
    return dict(plan=p,planref=planref,ledger=ledger,ledgerref=ledgerref,role=role,task=task,job=job,actual_job=environ['SLURM_JOB_ID'],cpus=cpus,fa=fa,source=own,recovery=recovery)


def stage_path(role, task=None):
    p = RUN/'stages'/role
    return p/f'task_{task:02d}' if task is not None else p


def receipt(ctx, role, task=None):
    p = stage_path(role,task)/'completion.json'
    ref = reference(p); value = bound_json(ref)
    need(value.get('schema') == SCHEMA and value.get('status') == 'passed' and value.get('role') == role and value.get('task') == task
         and value.get('plan') == ctx['planref'] and value.get('worker') == ctx['source'] and value.get('ledger') == ctx['ledgerref'], 'Prerequisite receipt binding differs')
    job = ctx['ledger']['jobs'][role]
    logical = str(job['job_id']) if isinstance(job,dict) else str(job)
    need(value.get('logical_job_id') == logical, 'Prerequisite job differs')
    for refout in value.get('outputs',{}).values():
        if isinstance(refout,dict) and 'sha256' in refout and 'path' in refout:
            bound(refout)
    return value,ref


def static_binding(ref, freeze):
    """Freeze hashes once on compute; later verify immutable file identities."""
    need(isinstance(ref,dict), 'Reference record required')
    p = canonical(ref.get('path',''))
    observed = identity(p)
    expected = ref.get('identity',ref)
    keys = ('inode','size','mtime_ns')
    need(all(k in expected and observed[k] == expected[k] for k in keys), 'Declared static reference identity changed: '+str(p))
    if 'mode' in expected:
        need(observed['mode'] == expected['mode'], 'Declared static reference mode changed')
    need(stat.S_ISREG(observed['mode']), 'Static reference must be regular')
    if freeze:
        out = reference(p)
        if ref.get('sha256'):
            need(out['sha256'] == ref['sha256'], 'Declared reference checksum differs')
        return out
    need(HASH.fullmatch(ref.get('sha256','')), 'Frozen reference checksum missing')
    return ref


def prepared(ctx):
    fa = ctx['fa']; config = bound_json(fa['setup_config'])
    need(config.get('schema') == 'functional_annotation_additive_setup_v1' and config.get('environment_prefix') == str(ENV), 'Wrong setup config')
    setup_outputs = {}; receipts = []
    for phase in ('install','references'):
        path = canonical(Path(config['receipt_root'])/(phase+'.complete.json'))
        ref = reference(path); value = bound_json(ref)
        need(value.get('schema') == 'functional_annotation_additive_setup_v1' and value.get('status') == 'complete'
             and value.get('binding') == dict(config=fa['setup_config'],worker_sha256=fa['setup_worker']['sha256'],phase=phase), 'Prepared setup receipt differs')
        expected_role = 'env_setup' if phase == 'install' else 'reference_setup'
        registered_job = ctx['ledger']['jobs'][expected_role]
        registered_job = str(registered_job.get('job_id')) if isinstance(registered_job,dict) else str(registered_job)
        need(value.get('actual_slurm_job_id') == registered_job, 'Setup receipt belongs to another registered job')
        receipts.append(ref)
        for output in value['result'].get('outputs',[]):
            need(identity(output['path']) == output['identity'], 'Prepared setup output identity changed')
            if 'sha256' in output:
                setup_outputs[output['path']] = output
    freeze = ctx['role'] == 'runtime_validate'
    frozen = None
    if not freeze:
        validation, vr = receipt(ctx,'runtime_validate')
        need(validation.get('runtime_known_positives_passed') is True, 'Actual known-positive runtime validation did not pass')
        frozen = validation.get('reference_bindings')
        need(isinstance(frozen,dict), 'Runtime reference digest freeze missing')
        receipts.append(vr)
    def resolve(ref):
        if ref.get('setup_output') is True:
            need(set(ref) == {'path','setup_output'} and ref['path'] in setup_outputs, 'Reference not present in prepared receipt')
            current = setup_outputs[ref['path']]
            static_binding(current,False)
            return current
        if frozen is not None:
            flat = [v for v in frozen.values() if isinstance(v,dict) and 'sha256' in v]
            for v in frozen.values():
                if isinstance(v,dict):
                    flat.extend(v.get('files',[]));flat.extend(v.get('indexes',[]))
            candidates = [x for x in flat if x['path'] == ref['path']]
            need(len(candidates) == 1, 'Installed reference missing/duplicated in validated digest freeze')
            current = candidates[0]
            static_binding(ref,False) if ref.get('sha256') else static_binding(dict(ref,sha256=current['sha256']),False)
            static_binding(current,False)
            return current
        return static_binding(ref,True)
    bindings = {}
    for name, ref in fa['references'].items():
        if name in ('swissprot_db','eggnog_data'):
            base = canonical(ref.get('prefix',ref.get('path','')))
            members = ref.get('files',ref.get('artifacts',[]))
            need(members, 'Database member bindings required')
            if ref.get('manifest'):
                bound_json(ref['manifest'])
            bindings[name] = dict(path=str(base),files=[resolve(x) for x in members])
        else:
            core = {k:v for k,v in ref.items() if k != 'indexes'}
            bindings[name] = dict(resolve(core))
            if ref.get('indexes'):
                bindings[name]['indexes'] = [resolve(x) for x in ref['indexes']]
    need({'pfam_hmm','swissprot_db','eggnog_data','rfam_cm','rfam_clans'} <= set(bindings), 'Missing scientific reference')
    pfam = bindings['pfam_hmm']
    indexes = pfam.get('indexes',[])
    need({x['path'] for x in indexes} == {pfam['path']+x for x in ('.h3f','.h3i','.h3m','.h3p')}, 'Exact four Pfam pressed index bindings required')
    bindings['rfam_cm']['indexes'] = []
    for suffix in ('.i1f','.i1i','.i1m','.i1p'):
        key = bindings['rfam_cm']['path']+suffix
        need(key in setup_outputs, 'Prepared Rfam pressed index binding missing')
        bindings['rfam_cm']['indexes'].append(setup_outputs[key])
    tools = {}
    for name in ('TransDecoder.LongOrfs','TransDecoder.Predict','hmmscan','blastp','cmscan','emapper.py','diamond'):
        p = Path(tool(name)).resolve(strict=True)
        need(p.is_relative_to(ENV), 'Tool resolves outside isolated annotation environment')
        if freeze:
            tools[name] = reference(p)
        else:
            record = validation.get('tool_bindings',{}).get(name)
            need(record and record['path'] == str(p), 'Validated tool binding missing or replaced')
            static_binding(record,False); tools[name] = record
    return bindings,receipts,tools


def private_env(ctx):
    env = dict(os.environ)
    overrides = {k:env[k] for k in ('PYTHONPATH','PYTHONHOME','PERL5LIB','PERLLIB','PERL5OPT') if env.get(k)}
    need(overrides == ctx['fa'].get('expected_runtime_overrides',{}), 'Python/Perl library environment differs from reviewed baseline')
    env['PATH'] = str(ENV/'bin') + ':' + env.get('PATH','')
    env['BASH_ENV'] = BASH_ENV
    env['PYTHONDONTWRITEBYTECODE'] = '1'
    env['OMP_NUM_THREADS'] = str(ctx['cpus'])
    env['OPENBLAS_NUM_THREADS'] = '1'
    env['MKL_NUM_THREADS'] = '1'
    return env


def tool(name):
    need(name in {'TransDecoder.LongOrfs','TransDecoder.Predict','hmmscan','blastp','cmscan','emapper.py','diamond'}, 'Unknown runtime tool')
    p = ENV/'bin'/name
    need(p.is_file() and os.access(p,os.X_OK), 'Required tool unavailable: ' + name)
    return str(p)


def runtime_versions(ctx, stage, refs):
    expected = {'TransDecoder.LongOrfs':'5.7.1','TransDecoder.Predict':'5.7.1','hmmscan':'3.4','cmscan':'1.1.5','emapper.py':'2.1.15','diamond':'2.0.15','blastp':'2.16.0'}
    outputs = {}
    commands = []
    for name,version in expected.items():
        flag = '-h' if name in ('hmmscan','cmscan') else ('-version' if name == 'blastp' else ('version' if name == 'diamond' else '--version'))
        argv = [tool(name),flag]
        if name == 'emapper.py':
            argv += ['--data_dir',refs['eggnog_data']['path']]
        result = command(argv,stage,'version_'+name.replace('.','_'),env=private_env(ctx),timeout=60)
        text = Path(result['stdout']['path']).read_text() + Path(result['stderr']['path']).read_text()
        need(re.search(r'(?<![0-9.])'+re.escape(version)+r'(?![0-9.])',text), 'Scientific tool version differs: '+name)
        if name == 'emapper.py':
            need(re.search(r'Installed eggNOG DB version:\s*5\.0\.2(?![0-9.])',text) and re.search(r'Expected eggNOG DB version:\s*5\.0\.2(?![0-9.])',text), 'Installed/expected eggNOG database version is not 5.0.2')
        outputs[name] = version;commands.append(result)
    return outputs,commands


def recheck_references(refs, tools):
    for record in refs.values():
        if 'sha256' in record:
            static_binding(record,False)
        for entry in record.get('files',[]) + record.get('indexes',[]):
            static_binding(entry,False)
    for entry in tools.values():
        static_binding(entry,False)


def run_ipr(ctx, query, stage, prefix='interpro'):
    module = ctx['fa'].get('java_module','')
    need(isinstance(module,str) and re.fullmatch(r'[A-Za-z0-9_./+-]+',module) and '12' in module, 'Exact Java12 module required')
    tmp = mkdir(stage/'tmp')
    argv = [str(IPR),'-i',str(query),'-appl',','.join(APPS),'-dp','-f','TSV','-goterms','-pa','-iprlookup','-T',str(tmp),'-b',str(stage/prefix),'-cpu',str(ctx['cpus'])]
    # Only fixed, quoted positional arguments enter the shell. Module name has
    # a strict character allow-list; scientific arguments are never shell text.
    shell = ['bash','-c','set -euo pipefail; source "$BASH_ENV"; module load "$1"; shift; exec "$@"','functional_annotation_java',module,*argv]
    result = command(shell,stage,prefix,env=private_env(ctx))
    output = stage/(prefix+'.tsv')
    need(output.is_file(), 'InterPro did not create native TSV')
    return reference(output),result


def run_support(ctx, query, stage, refs, label='support'):
    env = private_env(ctx)
    blast = stage/'swissprot.blastp.tsv'
    pfam = stage/'pfam.domtblout'
    commands = []
    commands.append(command([tool('blastp'),'-query',str(query),'-db',refs['swissprot_db']['path'],'-max_target_seqs','1','-evalue','1e-5','-num_threads',str(ctx['cpus']),'-outfmt','6','-out',str(blast)],stage,label+'_swissprot',env=env))
    commands.append(command([tool('hmmscan'),'--cut_ga','--cpu',str(ctx['cpus']),'--domtblout',str(pfam),refs['pfam_hmm']['path'],str(query)],stage,label+'_pfam',env=env))
    queries = fasta(query,AA)
    return dict(blastp=reference(blast),pfam=reference(pfam)),dict(blastp=validate_blast(blast,queries),pfam=validate_pfam(pfam,queries)),commands


def run_eggnog(ctx,query,stage,refs):
    output = stage/'eggnog.emapper.annotations'
    argv = [tool('emapper.py'),'-i',str(query),'--itype','proteins','--data_dir',refs['eggnog_data']['path'],'-m','diamond','--cpu',str(ctx['cpus']),'--output','eggnog','--output_dir',str(stage),'--temp_dir',str(mkdir(stage/'tmp'))]
    result = command(argv,stage,'eggnog',env=private_env(ctx))
    need(output.is_file(), 'eggNOG native annotation table missing')
    return reference(output),result


def run_rfam(ctx,query,stage,refs):
    output = stage/'rfam.tblout'
    argv = [tool('cmscan'),'--cut_ga','--rfam','--nohmmonly','--fmt','2','--clanin',refs['rfam_clans']['path'],'--oskip','-Z','502.86314','--cpu',str(ctx['cpus']),'--tblout',str(output),refs['rfam_cm']['path'],str(query)]
    result = command(argv,stage,'rfam',env=private_env(ctx))
    need(output.is_file(), 'Rfam native table missing')
    return reference(output),result


def candidate_stage(ctx, stage):
    refs,prep,tools = prepared(ctx)
    prior,pr = receipt(ctx,'runtime_validate')
    work = mkdir(stage/'work'); os.symlink(FINAL,work/'transcripts.fasta')
    cmd = command([tool('TransDecoder.LongOrfs'),'-t','transcripts.fasta','-m','100'],stage,'longorfs',cwd=work,env=private_env(ctx))
    td = work/'transcripts.fasta.transdecoder_dir'
    pep, cds, gff = td/'longest_orfs.pep',td/'longest_orfs.cds',td/'longest_orfs.gff3'
    validation = validate_orfs(FINAL,pep,cds,gff)
    canon,transform = canonical_peptides(pep,stage/'candidate_proteins.faa',stage/'peptide_transform.json')
    chunks = split_fasta(canon['path'],stage/'chunks')
    exclusive(stage/'orf_validation.json',encoded(validation))
    manifest = dict(schema='transdecoder_candidate_tree_v1',root=str(td),files=tree_refs(td))
    exclusive(stage/'candidate_tree.json',encoded(manifest))
    recheck_references(refs,tools)
    return dict(outputs=dict(proteins=canon,cds=reference(cds),gff3=reference(gff),native_peptides=reference(pep),chunks=reference(stage/'chunks/chunks.json'),tree=reference(stage/'candidate_tree.json'),validation=reference(stage/'orf_validation.json'),transform=reference(stage/'peptide_transform.json')),inputs=[pr],counts=dict(orfs=validation['orfs']),commands=[cmd],parameters=dict(min_aa=100,both_strands=True,genetic_code=1,relative_transcript_basename=True))


def chunk_from_receipt(ctx, role, key, task):
    prior,pr = receipt(ctx,role)
    manifest = bound_json(prior['outputs'][key])
    need(manifest.get('schema') == 'balanced_protein_chunks_v1' and manifest.get('chunk_count') == 32 and len(manifest['chunks']) == 32, 'Protein chunk manifest differs')
    chunks = manifest['chunks']
    need([x['task'] for x in chunks] == list(range(32)), 'Chunk task closure differs')
    ref = chunks[task]; path = bound(ref); queries = fasta(path,AA,allow_empty=True)
    need(len(queries) == ref['records'] and sum(len(x[1]) for x in queries.values()) == ref['residues'], 'Chunk counts differ')
    return path,queries,ref,pr


def support_stage(ctx,stage):
    query,queries,qr,pr = chunk_from_receipt(ctx,'orf_candidates','chunks',ctx['task'])
    refs,prep,tools = prepared(ctx)
    if not queries:
        exclusive(stage/'swissprot.blastp.tsv',b'')
        exclusive(stage/'pfam.domtblout',b'# No queries: tool was not executed.\n')
        return dict(outputs=dict(blastp=reference(stage/'swissprot.blastp.tsv'),pfam=reference(stage/'pfam.domtblout')),inputs=[pr,qr,*prep],counts=dict(queries=0),commands=[],skipped=dict(reason='zero_queries',native_tools_executed=False))
    outputs,counts,commands = run_support(ctx,query,stage,refs)
    recheck_references(refs,tools)
    return dict(outputs=outputs,inputs=[pr,qr,*prep],counts=dict(queries=len(queries),**counts),commands=commands)


def merge_support(ctx,stage):
    blast = bytearray(); pfam = bytearray(); inputs = []
    for task in range(32):
        prior,pr = receipt(ctx,'orf_support',task)
        inputs.append(pr)
        blast.extend(bound(prior['outputs']['blastp']).read_bytes())
        pfam.extend(bound(prior['outputs']['pfam']).read_bytes())
    exclusive(stage/'swissprot.blastp.tsv',blast)
    exclusive(stage/'pfam.domtblout',pfam)
    return dict(blastp=reference(stage/'swissprot.blastp.tsv'),pfam=reference(stage/'pfam.domtblout')),inputs


def predict_stage(ctx,stage):
    refs,prep,tools = prepared(ctx)
    prior,pr = receipt(ctx,'orf_candidates')
    merged,inputs = merge_support(ctx,stage)
    work = mkdir(stage/'work'); os.symlink(FINAL,work/'transcripts.fasta')
    manifest = bound_json(prior['outputs']['tree'])
    source = canonical(manifest['root'])
    actual = tree_refs(source)
    need(actual == manifest['files'], 'Completed candidate tree changed')
    copy_tree(source,work/'transcripts.fasta.transdecoder_dir')
    for original in actual:
        need(digest(work/'transcripts.fasta.transdecoder_dir'/Path(original['path']).relative_to(source)) == original['sha256'], 'Predict copy differs')
    commandline = [tool('TransDecoder.Predict'),'-t','transcripts.fasta','--retain_pfam_hits',merged['pfam']['path'],'--retain_blastp_hits',merged['blastp']['path'],'--cpu',str(ctx['cpus'])]
    cmd = command(commandline,stage,'predict',cwd=work,env=private_env(ctx))
    pep = work/'transcripts.fasta.transdecoder.pep'; cds = work/'transcripts.fasta.transdecoder.cds'; gff = work/'transcripts.fasta.transdecoder.gff3'
    validation = validate_orfs(FINAL,pep,cds,gff,allow_empty=True)
    canon,transform = canonical_peptides(pep,stage/'proteins.faa',stage/'peptide_transform.json')
    exclusive(stage/'orf_validation.json',encoded(validation))
    need(tree_refs(source) == actual, 'Predict modified immutable candidate stage')
    recheck_references(refs,tools)
    return dict(outputs=dict(proteins=canon,cds=reference(cds),gff3=reference(gff),native_peptides=reference(pep),validation=reference(stage/'orf_validation.json'),transform=reference(stage/'peptide_transform.json'),**{'retained_'+k:v for k,v in merged.items()}),inputs=[pr,*inputs],counts=dict(orfs=validation['orfs']),commands=[cmd],parameters=dict(both_strands=True,min_candidate_aa=100,genetic_code=1,single_best_only=False))


def protein_split_stage(ctx,stage):
    prior,pr = receipt(ctx,'orf_predict')
    manifest = split_fasta(bound(prior['outputs']['proteins']),stage/'chunks')
    return dict(outputs=dict(chunks=reference(stage/'chunks/chunks.json')),inputs=[pr],counts=dict(records=manifest['records'],residues=manifest['residues'],chunks=32),commands=[])


def nucleotide_chunk(ctx):
    ref = ctx['fa']['nucleotide_chunks']; manifest = bound_json(ref)
    raw = manifest.get('records')
    need(manifest.get('chunks') == 32 and manifest.get('assembly_sha256') == FINAL_SHA and isinstance(raw,list) and len(raw) == 32, 'Exactly 32 original nucleotide chunks required')
    task = ctx['task']
    # Root binds the original manifest exactly. Support its native index/task
    # field only; do not silently infer a different scientific partition.
    for n,c in enumerate(raw):
        need(c.get('task',c.get('index',n)) == n, 'Nucleotide chunk task order differs')
    item = raw[task]
    p = bound(item)
    need(p.is_relative_to(R/'runs/annotation_evidence_fr_native_02'), 'Nucleotide query escaped original native02 annotation')
    q = fasta(p,DNA,allow_empty=True)
    expected = item.get('records',item.get('count',item.get('transcripts')))
    if expected is not None:
        need(type(expected) is int and len(q) == expected, 'Original nucleotide chunk count differs')
    return p,q,item,ref


def search_stage(ctx,stage):
    role = ctx['role']
    if role == 'rfam':
        val,vr = receipt(ctx,'runtime_validate')
        query,queries,qr,pr = nucleotide_chunk(ctx)
    else:
        query,queries,qr,pr = chunk_from_receipt(ctx,'protein_split','chunks',ctx['task'])
    refs,prep,tools = prepared(ctx)
    if not queries:
        filename = dict(interproscan='interpro.tsv',eggnog='eggnog.emapper.annotations',rfam='rfam.tblout')[role]
        raw = b'' if role == 'interproscan' else (b'#query\tseed_ortholog\tevalue\tscore\tGOs\tEC\tKEGG_ko\n' if role == 'eggnog' else b'# No queries: tool was not executed.\n')
        exclusive(stage/filename,raw)
        return dict(outputs=dict(result=reference(stage/filename)),inputs=[pr,qr,*prep],counts=dict(queries=0,rows=0),commands=[],skipped=dict(reason='zero_queries',native_tools_executed=False))
    if role == 'interproscan':
        output,cmd = run_ipr(ctx,query,stage)
        counts = validate_interpro(output['path'],queries)
    elif role == 'eggnog':
        output,cmd = run_eggnog(ctx,query,stage,refs)
        counts = validate_eggnog(output['path'],queries)
    else:
        output,cmd = run_rfam(ctx,query,stage,refs)
        module = load_module(ctx['fa']['integration_worker'],'functional_annotation_evidence')
        counts = validate_rfam(output['path'],queries,module)
    recheck_references(refs,tools)
    return dict(outputs=dict(result=output),inputs=[pr,qr,*prep],counts=dict(queries=len(queries),**counts),commands=[cmd])


def synthetic_transcripts(public_protein, output, training_proteins=None):
    aa = fasta(public_protein,AA)
    need(len(aa) == 1 and len(next(iter(aa.values()))[1]) >= 100, 'One known public protein >=100aa required')
    sequence = next(iter(aa.values()))[1]
    codons = {}
    for codon, amino in TABLE.items():
        if amino != '*':
            codons.setdefault(amino,[]).append(codon)
    need(set(sequence) <= set(codons) and sequence.startswith('M'), 'Synthetic positive control needs standard amino acids and initial Met')
    flank = 'TAATAGTGA' * 24
    need(len(flank) == 216 and 'ATG' not in flank, 'ATG-free control flanks required')
    rows = []; expected = {}; records = []
    def encode(seq,n,key,strand,source_id,kind):
        need(set(seq) <= set(codons) and seq.startswith('M'), 'Public training sequence needs standard amino acids and initial Met')
        coding = ''.join(codons[a][(i+n)%len(codons[a])] for i,a in enumerate(seq)) + 'TAA'
        prefix = flank + 'A'*(n%3) + 'TAA' + 'GCCACC'
        need('ATG' not in prefix and len(prefix) >= 200 and prefix[-9:-6] == 'TAA', 'Control start context/stop frame differs')
        nt = prefix + coding + flank
        start = len(prefix)
        need(start % 3 == n % 3 and translated(nt[start:start+len(coding)]) == seq+'*', 'Synthetic coding translation differs')
        if strand == '-':
            nt = reverse_complement(nt)
        rows.append((key,nt))
        records.append(dict(id=key,kind=kind,source_id=source_id,strand=strand,oriented_frame=n%3,
                            oriented_start_zero=start,upstream_nt=len(prefix),downstream_nt=len(flank),
                            peptide_sha256=hashlib.sha256(seq.encode()).hexdigest(),peptide_aa=len(seq),
                            native_expected_protein=seq))
    for n in range(6):
        strand = '+' if n < 3 else '-'
        key = 'synthetic_'+str(n)
        encode(sequence,n,key,strand,next(iter(aa)), 'expected_frame_positive')
        expected[key] = dict(strand=strand,peptide=sequence)
    excluded = []; training_count = 0
    if training_proteins is not None:
        training = fasta(training_proteins,AA)
        seen = {sequence}
        for source_id,(_,seq) in training.items():
            if len(seq) < 100:
                excluded.append(dict(source_id=source_id,reason='below_native_100aa_minimum',length=len(seq)))
                continue
            need(seq not in seen, 'Duplicate public training protein is not independent training variety')
            seen.add(seq)
            n = training_count
            encode(seq,n,'training_'+str(n),'+' if n%2==0 else '-',source_id,'distinct_public_training')
            training_count += 1
        need(training_count >= 4, 'At least four genuinely distinct public training proteins required for nonempty native PWM train/test sets')
    rows.append(('synthetic_negative_short','ACGT'*15))
    result = write_fasta(output,rows)
    proof = dict(schema='transdecoder_public_synthetic_runtime_controls_v1',source_public_protein=reference(public_protein),
                 source_training_proteins=reference(training_proteins) if training_proteins is not None else None,
                 output=result,expected_frame_positive_count=6,distinct_public_training_count=training_count,
                 excluded_training_records=excluded,controls=records,negative_short_nt=60,
                 upstream_flank_sequence=flank,downstream_flank_sequence=flank,kozak_context='GCCACC',
                 coding_context='aligned TAA, six-base GCCACC, exact public coding, TAA',
                 generated_flanks_have_no_ATG=True,production_flags_changed=False,
                 purpose='Technical native runtime/frame/translation/PWM compatibility, not biological validation')
    exclusive(Path(str(output)+'.controls.json'),encoded(proof))
    return result,expected


def runtime_stage(ctx,stage):
    refs,prep,tools = prepared(ctx)
    versions,version_commands = runtime_versions(ctx,stage,refs)
    controls = ctx['fa'].get('controls')
    need(isinstance(controls,dict), 'Known public control bindings required')
    protein = bound(controls['protein']); original_rna = bound(controls['rna'])
    original_rqueries = fasta(original_rna,DNA|{'U'})
    need(not any('U' in x[1] and 'T' in x[1] for x in original_rqueries.values()), 'Mixed U/T public RNA control refused')
    rna = stage/'public_rna_dna.fasta'
    rna_transform = write_fasta(rna,[(h,seq.replace('U','T')) for h,seq in original_rqueries.values()])
    exclusive(stage/'public_rna_transform.json',encoded(dict(schema='public_control_U_to_T_only_v1',source=controls['rna'],output=rna_transform,changed_bases=sum(x[1].count('U') for x in original_rqueries.values()),ids_descriptions_unchanged=True)))
    pqueries = fasta(protein,AA); rqueries = fasta(rna,DNA)
    # Controls are strictly external public data. No real assembly sequence is
    # uploaded or used as a public runtime control.
    need(protein != FINAL and rna != FINAL and len(pqueries) <= 32 and len(rqueries) <= 32, 'Compact public controls required')
    supportdir = stage/'public_support'; supportdir.mkdir()
    support,scounts,scommands = run_support(ctx,protein,supportdir,refs,'control')
    expected = controls['protein_expected']
    need(expected.get('pfam') and set(expected['pfam']) <= set(scounts['pfam']['models']), 'Known public Pfam positive missing')
    need(scounts['blastp']['queries_with_hits'], 'Known public Swiss-Prot positive missing')
    iprdir = stage/'public_interpro'; iprdir.mkdir()
    ipr,icmd = run_ipr(ctx,protein,iprdir)
    icounts = validate_interpro(ipr['path'],pqueries)
    need(expected.get('interpro') and set(expected['interpro']) <= set(icounts['interpro_entries']), 'Known public InterPro positive missing')
    eggdir = stage/'public_eggnog'; eggdir.mkdir()
    egg,ecmd = run_eggnog(ctx,protein,eggdir,refs)
    ecounts = validate_eggnog(egg['path'],pqueries)
    need(expected.get('eggnog_seed_nonempty') is True and ecounts['queries_with_seed'], 'Known public eggNOG positive missing')
    rfdir = stage/'public_rfam'; rfdir.mkdir()
    rf,rcmd = run_rfam(ctx,rna,rfdir,refs)
    module = load_module(ctx['fa']['integration_worker'],'functional_annotation_evidence')
    rcounts = validate_rfam(rf['path'],rqueries,module)
    need(controls['rna_expected'].get('rfam') and set(controls['rna_expected']['rfam']) <= set(rcounts['eligible_families']), 'Known public Rfam positive missing')
    work = mkdir(stage/'transdecoder')
    training = bound(controls['training_proteins'])
    synthetic,sexpected = synthetic_transcripts(protein,work/'transcripts.fasta',training)
    cmd = command([tool('TransDecoder.LongOrfs'),'-t','transcripts.fasta','-m','100'],stage,'control_longorfs',cwd=work,env=private_env(ctx))
    td = work/'transcripts.fasta.transdecoder_dir'
    validation = validate_orfs(work/'transcripts.fasta',td/'longest_orfs.pep',td/'longest_orfs.cds',td/'longest_orfs.gff3')
    canon,transform = canonical_peptides(td/'longest_orfs.pep',work/'candidates.faa',work/'transform.json')
    control_queries = fasta(work/'candidates.faa',AA)
    coords = parse_gff(td/'longest_orfs.gff3')
    observed = set()
    for key,record in control_queries.items():
        c = coords[key]; exp = sexpected.get(c['transcript'])
        if exp and c['strand'] == exp['strand'] and record[1] == exp['peptide']:
            observed.add(c['transcript'])
    need(observed == set(sexpected), 'TransDecoder synthetic frame/strand positive missing')
    need('synthetic_negative_short' not in {x['transcript'] for x in coords.values()}, 'Sub-100aa negative unexpectedly predicted')
    tdsupport = mkdir(stage/'synthetic_support')
    tout,tcounts,tcommands = run_support(ctx,work/'candidates.faa',tdsupport,refs,'synthetic')
    pcmd = command([tool('TransDecoder.Predict'),'-t','transcripts.fasta','--retain_pfam_hits',tout['pfam']['path'],'--retain_blastp_hits',tout['blastp']['path'],'--cpu',str(ctx['cpus'])],stage,'control_predict',cwd=work,env=private_env(ctx))
    predicted = validate_orfs(work/'transcripts.fasta',work/'transcripts.fasta.transdecoder.pep',work/'transcripts.fasta.transdecoder.cds',work/'transcripts.fasta.transdecoder.gff3')
    predseq = fasta(work/'transcripts.fasta.transdecoder.pep',AA|{'*'})
    predcoord = parse_gff(work/'transcripts.fasta.transdecoder.gff3')
    predobserved = set()
    for key,record in predseq.items():
        c = predcoord[key]; exp = sexpected.get(c['transcript'])
        if exp and c['strand'] == exp['strand'] and record[1].removesuffix('*') == exp['peptide']:
            predobserved.add(c['transcript'])
    need(predobserved == set(sexpected), 'TransDecoder supported synthetic prediction positive missing')
    recheck_references(refs,tools)
    native = dict(versions=versions,longorfs=validation,predict=predicted,synthetic_frames_verified=sorted(observed),synthetic_prediction_verified=sorted(predobserved),public_support=scounts,interpro=icounts,eggnog=ecounts,rfam=rcounts)
    exclusive(stage/'runtime_validation.json',encoded(native))
    return dict(outputs=dict(validation=reference(stage/'runtime_validation.json'),synthetic_controls=reference(work/'transcripts.fasta.controls.json'),public_rna_dna=rna_transform,public_rna_transform=reference(stage/'public_rna_transform.json'),public_interpro=ipr,public_eggnog=egg,public_rfam=rf,**{'public_'+k:v for k,v in support.items()}),inputs=[*prep,controls['protein'],controls['rna'],controls['training_proteins']],counts=dict(public_proteins=len(pqueries),public_rnas=len(rqueries),synthetic_frames=len(observed)),commands=[*version_commands,*scommands,icmd,ecmd,rcmd,cmd,*tcommands,pcmd],runtime_known_positives_passed=True,reference_bindings=refs,tool_bindings=tools)


def integration_stage(ctx,stage):
    pred,pr = receipt(ctx,'orf_predict')
    outputs = {role:[] for role in ('interproscan','eggnog','rfam')}
    inputs = [pr]
    for role in outputs:
        for task in range(32):
            prior,rr = receipt(ctx,role,task)
            outputs[role].append(prior['outputs']['result']); inputs.append(rr)
    homology = R/'runs/annotation_evidence_fr_native_02/completion.json'
    href = reference(homology); h = bound_json(href)
    need(h.get('status') == 'searches_complete_pending_taxonomic_review' and h.get('final',{}).get('sha256',h.get('assembly_sha256')) == FINAL_SHA, 'Original complete native02 homology evidence required')
    external = ctx['plan'].get('external_dependencies',{}).get('existing_annotation_summary',{})
    need(str(external.get('job_id')) == '754236', 'Exact external homology summary gate required')
    # The controller source-bound afterok754236 gate is required in the role
    # graph; integration also inspects the actual completed evidence contract.
    spec = next(x for x in ctx['plan']['graph'] if x['role'] == 'integrate')
    need('existing_annotation_summary' in spec.get('external_parents',[]), 'External homology summary dependency missing')
    config = dict(schema='functional_annotation_integration_v1',assembly=dict(path=str(FINAL),sha256=FINAL_SHA,expected_transcripts=700854,expected_bases=251431570),transdecoder={k:pred['outputs'][k] for k in ('proteins','cds','gff3')},homology_completion=href,homology_task_count=32,interpro=outputs['interproscan'],eggnog=outputs['eggnog'],rfam=outputs['rfam'],rfam_format=dict(program='cmscan',format=2))
    if ctx['fa'].get('native_gene_map'):
        config['native_gene_map'] = ctx['fa']['native_gene_map']
    refs,prep,tools = prepared(ctx)
    if refs.get('rfam_metadata'):
        config['rfam_family_metadata'] = refs['rfam_metadata']
    exclusive(stage/'integration.config.json',encoded(config))
    module = load_module(ctx['fa']['integration_worker'],'functional_annotation_evidence')
    result = module.run(config,stage/'evidence')
    need(result.get('status') == 'integrated_evidence_complete_pending_scientific_review', 'Integration did not complete its scientific evidence contract')
    return dict(outputs=dict(integration=reference(stage/'evidence/completion.json'),config=reference(stage/'integration.config.json'),**{key:reference(stage/'evidence'/key) for key in ('transcript_annotation.tsv','protein_transcript_map.tsv','homology_subject_evidence.tsv','evidence.sqlite')}),inputs=[*inputs,href,*prep],counts=dict(transcripts=700854,predicted_orfs=pred['counts']['orfs']),commands=[],interpretation='Putative functional evidence; taxonomic identity not assessed; every original transcript retained.')


def setup_stage(ctx,stage):
    module = load_module(ctx['fa']['setup_worker'],'functional_annotation_setup')
    phase = 'install' if ctx['role'] == 'env_setup' else 'references'
    # Setup phase has its own immutable intent and exclusive lock; the stage
    # receipt binds the actual result without inventing a separate installation.
    result = module.execute(ctx['fa']['setup_config'],phase)
    config = bound_json(ctx['fa']['setup_config'])
    path = Path(config['receipt_root'])/(phase+'.complete.json')
    return dict(outputs=dict(setup_completion=reference(path)),inputs=[ctx['fa']['setup_config'],ctx['fa']['setup_worker']],counts={},commands=[],setup_actual_job_id=result.get('actual_slurm_job_id'))


def execute(planref,role,task=None):
    ctx = validate_context(planref,role,task)
    mkdir(RUN); mkdir(RUN/'stages'); locks = mkdir(RUN/'locks')
    lock = locks/(role+(f'_{task:02d}' if task is not None else '')+'.lock')
    fd = os.open(lock,os.O_RDWR|os.O_CREAT|os.O_NOFOLLOW,0o640)
    with os.fdopen(fd,'r+') as handle:
        fcntl.flock(handle,fcntl.LOCK_EX|fcntl.LOCK_NB)
        stage = stage_path(role,task)
        mkdir(stage.parent)
        need(not stage.exists() and not stage.is_symlink(), 'Stage already exists; partial/successful outputs cannot be overwritten or resumed')
        stage.mkdir(mode=0o750)
        start = dict(schema=SCHEMA,role=role,task=task,plan=planref,worker=ctx['source'],ledger=ctx['ledgerref'],logical_job_id=ctx['job'],actual_slurm_job_id=ctx['actual_job'],started_utc=now(),final=ctx['plan']['final'],recovery=ctx['recovery'])
        exclusive(stage/'start.json',encoded(start))
        try:
            if role in ('env_setup','reference_setup'):
                result = setup_stage(ctx,stage)
            elif role == 'runtime_validate':
                result = runtime_stage(ctx,stage)
            elif role == 'orf_candidates':
                result = candidate_stage(ctx,stage)
            elif role == 'orf_support':
                result = support_stage(ctx,stage)
            elif role == 'orf_predict':
                result = predict_stage(ctx,stage)
            elif role == 'protein_split':
                result = protein_split_stage(ctx,stage)
            elif role in ('interproscan','eggnog','rfam'):
                result = search_stage(ctx,stage)
            else:
                result = integration_stage(ctx,stage)
            # All principal scientific evidence stays byte-identical during
            # every phase. A driver exit is never sufficient for completion.
            bound(ctx['plan']['final']); bound(planref); bound(ctx['ledgerref']); bound(ctx['source'])
            for ref in ctx['fa']['runtime_files']:
                bound(ref)
            complete = dict(**start,status='passed',completed_utc=now(),**result)
            exclusive(stage/'completion.json',encoded(complete))
            return complete
        except BaseException as exc:
            exclusive(stage/'failure.json',encoded(dict(**start,status='failed',failed_utc=now(),error_type=type(exc).__name__,error=str(exc))))
            raise


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('plan'); parser.add_argument('sha256'); parser.add_argument('role',choices=sorted(ROLES)); parser.add_argument('--task',type=int)
    args = parser.parse_args()
    result = execute(dict(path=args.plan,sha256=args.sha256),args.role,args.task)
    print(json.dumps(dict(status=result['status'],role=result['role'],task=result['task'])))


if __name__ == '__main__':
    main()
