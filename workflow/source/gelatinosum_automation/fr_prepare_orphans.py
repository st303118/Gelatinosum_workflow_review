"""Preserve all corrected orphans on native mate sides for FR assembly.

Only identifiers change in derived copies. Bases, qualities, ordering within
each source, and original titles are independently checked on every record.
"""
import gzip
import hashlib
import json
import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from Bio.SeqIO.QualityIO import FastqGeneralIterator

ROOT = Path('/scratch/stiwar30/Gelatinosum_RNASeq_fresh_20261028')
RUN = ROOT / 'runs/trinity_fr_01'
FOLDER = RUN / 'assembly_inputs/orphans'
ACCOUNTING = ROOT / 'runs/smartclip_01/results/correction_accounting.json'
ACCOUNTING_SHA = '89dc7b331c756ff1a3bfdf2b3f5fe73b3ff613f4be4a57c9dd24ba15f6371463'
SAMPLES = ['H1','H2','H7','H8','L2','L3','L7','L8','M2','M6','M7','M8']


def save(path, data):
    temp = path.with_name(path.name + '.tmp.' + os.environ['SLURM_JOB_ID'])
    temp.write_text(json.dumps(data, indent=2) + '\n')
    temp.replace(path)


def digest(path):
    result = hashlib.sha256()
    with path.open('rb') as handle:
        for block in iter(lambda: handle.read(8 * 1024**2), b''):
            result.update(block)
    return result.hexdigest()


def identity(path):
    stat = path.stat()
    return dict(resolved=str(path.resolve(strict=True)), size=stat.st_size,
                mtime_ns=stat.st_mtime_ns, device=stat.st_dev, inode=stat.st_ino)


def validated_rows():
    raw = ACCOUNTING.read_bytes()
    if hashlib.sha256(raw).hexdigest() != ACCOUNTING_SHA:
        raise RuntimeError('Corrected source accounting identity changed')
    data = json.loads(raw)
    rows = sorted(data['samples'], key=lambda x: x['sample'])
    if data.get('errors') or [r['sample'] for r in rows] != SAMPLES:
        raise RuntimeError('Corrected cohort is incomplete')
    return rows


def validated_gates():
    receipts = []
    for run in ['fr_validation_02', 'fr_real_input_pilot_01', 'fr_validation_05']:
        path = ROOT / 'runs' / run / 'completion.json'
        gate = json.loads(path.read_text())
        if gate.get('status') != 'passed':
            raise RuntimeError('FR correctness/orientation gate has not passed: ' + run)
        if run != 'fr_validation_02' and gate.get('resolved_library_type') != 'FR':
            raise RuntimeError('Required validation gate has not explicitly resolved FR: ' + run)
        receipts.append(dict(path=str(path), sha256=digest(path)))
    path = ROOT / 'metadata/fr_orientation_release_review.v1.json'
    review = json.loads(path.read_text())
    raw_path = ROOT / 'runs/fr_orientation_validation_01/completion.json'
    if (review.get('status') != 'passed' or review.get('resolved_library_type') != 'FR'
            or review.get('source_empirical_report') != dict(path=str(raw_path), sha256=digest(raw_path))):
        raise RuntimeError('Separate FR orientation review is missing, incompatible or detached from its original diagnostic')
    receipts.append(dict(path=str(path), sha256=digest(path)))
    return receipts


def prepare(mate):
    if mate not in (1, 2):
        raise RuntimeError('Orphan source mate must be 1 or 2')
    rows = validated_rows()
    key = 'orphan_R' + str(mate)
    output = FOLDER / ('all.orphan_R' + str(mate) + '.fastq.gz')
    temporary = output.with_name(output.name + '.partial')
    if any(path.exists() or path.is_symlink() for path in (output, temporary)):
        raise RuntimeError('Refusing to overwrite an existing orphan output')
    counts, sources = {}, []
    with gzip.open(temporary, 'wt', encoding='ascii', compresslevel=3) as dst:
        for row in rows:
            name = row['sample']
            source = Path(row['outputs'][key])
            expected_path = ROOT / 'runs/smartclip_01/results/samples' / name / (name + '.' + key + '.fastq.gz')
            if source != expected_path:
                raise RuntimeError('Unexpected corrected orphan source')
            before = identity(source)
            count = 0
            with gzip.open(source, 'rt', encoding='ascii') as handle:
                for count, (title, sequence, quality) in enumerate(FastqGeneralIterator(handle), 1):
                    if not sequence or any(ord(c) < 33 or ord(c) > 126 for c in quality):
                        raise RuntimeError('Invalid corrected orphan sequence/quality')
                    new = f'GELFR_{name}_O{mate}_{count:012d}/{mate}'
                    dst.write(f'@{new} {title}\n{sequence}\n+\n{quality}\n')
            if count != row['orphan_read_counts'][key]:
                raise RuntimeError(name + ': orphan count differs from source receipt')
            after = identity(source)
            if before != after:
                raise RuntimeError('Source orphan file changed during copying')
            counts[name] = count
            sources.append(dict(sample=name, path=str(source), reads=count, identity=after))
    # A separate complete pass checks the output against the original sources.
    verified = 0
    with gzip.open(temporary, 'rt', encoding='ascii') as dst:
        observed = iter(FastqGeneralIterator(dst))
        for row in rows:
            name = row['sample']
            count = 0
            with gzip.open(row['outputs'][key], 'rt', encoding='ascii') as src:
                for count, original in enumerate(FastqGeneralIterator(src), 1):
                    actual = next(observed, None)
                    expected_title = f'GELFR_{name}_O{mate}_{count:012d}/{mate} ' + original[0]
                    if actual is None or actual != (expected_title, original[1], original[2]):
                        raise RuntimeError('Independent orphan record comparison failed')
                    verified += 1
            if count != counts[name]:
                raise RuntimeError('Source count changed during verification')
            expected_identity = next(x['identity'] for x in sources if x['sample'] == name)
            if identity(Path(row['outputs'][key])) != expected_identity:
                raise RuntimeError('Source identity changed after independent verification')
        if next(observed, None) is not None:
            raise RuntimeError('Unexpected additional orphan record')
    if verified != sum(counts.values()) or verified == 0:
        raise RuntimeError('Invalid total orphan count')
    temporary.replace(output)
    return dict(mate=mate, path=str(output), reads=verified, per_sample=counts,
                sha256=digest(output), output_identity=identity(output),
                sources=sources, sequence_quality_order_and_original_title_verified=True,
                reverse_complemented=False, strand='F' if mate == 1 else 'R',
                names=f'GELFR_sample_O{mate}_ordinal/{mate}')


def main():
    if int(os.environ.get('SLURM_CPUS_PER_TASK', '0')) < 2:
        raise RuntimeError('Requires an allocated compute job')
    gates = validated_gates()
    RUN.mkdir(exist_ok=True)
    FOLDER.mkdir(parents=True, exist_ok=False)
    record = dict(status='running', job_id=os.environ['SLURM_JOB_ID'],
                  source_accounting_sha256=ACCOUNTING_SHA, correctness_gates=gates)
    save(FOLDER / 'completion.json', record)
    try:
        with ProcessPoolExecutor(max_workers=2) as executor:
            results = list(executor.map(prepare, [1, 2]))
        if sum(x['reads'] for x in results) != 8120328:
            raise RuntimeError('Total retained orphan count differs from validated cohort')
        validated_rows()
        if validated_gates() != gates:
            raise RuntimeError('FR correctness/orientation receipt changed during preparation')
        record.update(status='passed', results=results, orphan_reads=8120328,
                      original_files_unchanged=True, manual_reverse_complement=False,
                      additional_filtering=False, normalization_applied=False,
                      no_artificial_mates='O1/O2/P namespaces are disjoint by construction and fully checked during write/readback',
                      downstream='Use R1 file only on left and R2 only on right; FR Trinity orients R2 internally; no further normalization')
        save(FOLDER / 'completion.json', record)
    except BaseException as error:
        record.update(status='failed', error=str(error))
        save(FOLDER / 'completion.json', record)
        raise


if __name__ == '__main__':
    main()
