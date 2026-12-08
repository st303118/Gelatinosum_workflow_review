"""FR assembly archival, integrity checks and diagnostic read representation.

Unrestricted Bowtie2 alignment measures representation in the mixed assembly.
These alignments do not estimate stranded expression or establish host purity.
"""
import argparse
import hashlib
import json
import os
import shutil
import subprocess
from pathlib import Path

ROOT = Path('/scratch/stiwar30/Gelatinosum_RNASeq_fresh_20261028')
ASSEMBLY = ROOT / 'runs/trinity_fr_01'
RUN = ROOT / 'runs/assembly_qc_fr_01'
ARCHIVE = Path('/home/stiwar30/Gelatinosum_RNASeq_archive_20261029')
BIN = ROOT / 'envs/trinity-2.15.2/bin'

def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(8 * 1024**2), b''):
            h.update(block)
    return h.hexdigest()

def write(path, obj):
    path.write_text(json.dumps(obj, indent=2) + '\n')

def verified_fasta():
    receipt = json.loads((ASSEMBLY / 'completion.json').read_text())
    if receipt.get('status') != 'complete_pending_assembly_qc':
        raise RuntimeError('Assembly completion receipt not acceptable')
    if receipt.get('resolved_library_type') != 'FR':
        raise RuntimeError('Assembly receipt does not explicitly establish FR')
    fasta = ASSEMBLY / 'trinity_out.Trinity.fasta'
    if receipt.get('fasta') != str(fasta):
        raise RuntimeError('Assembly receipt has an unexpected final FASTA path')
    if not fasta.is_file() or not fasta.stat().st_size:
        raise RuntimeError('FR final FASTA is missing or empty')
    if receipt['sha256'] != digest(fasta):
        raise RuntimeError('Assembly checksum does not match completion receipt')
    return fasta, receipt

def verified_unfiltered(receipt):
    value = receipt.get('unfiltered_reconstruction')
    if value is None:
        return None
    if not isinstance(value, dict):
        raise RuntimeError('Malformed optional unfiltered reconstruction receipt')
    path = ASSEMBLY / 'trinity_out/Trinity.tmp.fasta'
    if value.get('fasta') != str(path):
        raise RuntimeError('Unexpected unfiltered reconstruction path')
    if not path.is_file() or not path.stat().st_size or value.get('sha256') != digest(path):
        raise RuntimeError('Unfiltered reconstruction does not match its receipt')
    if not isinstance(value.get('transcripts'), int) or value['transcripts'] < 1:
        raise RuntimeError('Unfiltered reconstruction lacks transcript accounting')
    if not isinstance(value.get('total_bases'), int) or value['total_bases'] < 1:
        raise RuntimeError('Unfiltered reconstruction lacks base accounting')
    return path, value

def archive():
    fasta, receipt = verified_fasta()
    unfiltered = verified_unfiltered(receipt)
    RUN.mkdir(exist_ok=False)
    lengths, ids, current = [], set(), None
    allowed = set(b'ACGTNRYKMSWBDHVacgtnrykmswbdhv')
    with fasta.open('rb') as f:
        for line in f:
            if line.startswith(b'>'):
                if current is not None:
                    if not current: raise RuntimeError('Empty transcript')
                    lengths.append(current)
                key = line[1:].split()[0]
                if not key or key in ids: raise RuntimeError('Empty or duplicate ID')
                ids.add(key)
                current = 0
            else:
                seq = line.strip()
                if current is None or not set(seq) <= allowed:
                    raise RuntimeError('Malformed FASTA or unsupported alphabet')
                current += len(seq)
    if not current: raise RuntimeError('Missing final sequence')
    lengths.append(current)
    if len(lengths) != receipt['transcripts'] or sum(lengths) != receipt['total_bases']:
        raise RuntimeError('Sequence accounting disagrees with receipt')
    if min(lengths) < 200: raise RuntimeError('Unexpected sub-200 nt final transcript')
    ordered = sorted(lengths, reverse=True)
    cumulative, n50, total_bases = 0, None, sum(lengths)
    for length in ordered:
        cumulative += length
        if cumulative >= total_bases / 2:
            n50 = length
            break
    stats = dict(transcripts=len(lengths), bases=sum(lengths), min_length=min(lengths),
                 max_length=max(lengths), mean_length=sum(lengths)/len(lengths), N50=n50,
                 sha256=receipt['sha256'], status='integrity_passed_not_biological_validation')
    write(RUN / 'assembly_integrity.json', stats)
    # Reserve 5 GiB for home operations; never fill home with a partial archive.
    archive_bytes = fasta.stat().st_size + (unfiltered[0].stat().st_size if unfiltered else 0)
    if shutil.disk_usage(ARCHIVE.parent).free < archive_bytes + 5 * 1024**3:
        raise RuntimeError('Insufficient home space with 5 GiB reserve')
    destination = ARCHIVE / 'trinity_fr_01'
    destination.mkdir(exist_ok=False)
    temporary = destination / 'Trinity.fasta.partial'
    shutil.copyfile(fasta, temporary)
    if digest(temporary) != receipt['sha256']: raise RuntimeError('Archive checksum failed')
    temporary.rename(destination / 'Trinity.fasta')
    (destination / 'Trinity.fasta').chmod(0o444)
    (destination / 'SHA256SUMS').write_text(receipt['sha256'] + '  Trinity.fasta\n')
    unfiltered_archive = None
    if unfiltered:
        source, provenance = unfiltered
        derived = destination / 'unfiltered_reconstruction.fasta.partial'
        shutil.copyfile(source, derived)
        if digest(derived) != provenance['sha256']:
            raise RuntimeError('Unfiltered reconstruction archive checksum failed')
        archived = destination / 'unfiltered_reconstruction.fasta'
        derived.rename(archived)
        archived.chmod(0o444)
        unfiltered_archive = dict(**provenance, archive=str(archived),
            stage='Reconstruction before the existing default Salmon expression filter',
            purpose='Preserved for manual review; primary final assembly and filter policy unchanged')
        write(destination / 'unfiltered_reconstruction.provenance.json', unfiltered_archive)
        with (destination / 'SHA256SUMS').open('a') as handle:
            handle.write(provenance['sha256'] + '  unfiltered_reconstruction.fasta\n')
    for name in ['completion.json', 'command.json', 'assembly_inputs.json']:
        shutil.copy2(ASSEMBLY / name, destination / name)
    shutil.copy2(RUN / 'assembly_integrity.json', destination / 'assembly_integrity.json')
    for name in ['metadata', 'scripts']:
        shutil.copytree(ROOT / name, destination / name)
    shutil.copy2(ROOT / 'AGENTS.md', destination / 'AGENTS.md')
    write(RUN / 'archive_receipt.json', dict(status='verified', archive=str(destination),
          sha256=receipt['sha256'], fasta=str(fasta), resolved_library_type='FR',
          unfiltered_reconstruction=unfiltered_archive,
          original_reads='/home/stiwar30/Gelatinosum_RNASeq',
          trimmed_reads_archived=False, reason='Original available reads retained; derived reads reproducible from archived scripts and settings'))

def index():
    fasta, receipt = verified_fasta()
    if json.loads((RUN / 'archive_receipt.json').read_text())['sha256'] != receipt['sha256']:
        raise RuntimeError('Archive identity mismatch')
    folder = RUN / 'index'
    folder.mkdir(exist_ok=False)
    subprocess.run([str(BIN/'bowtie2-build'), '--threads', os.environ['SLURM_CPUS_PER_TASK'],
                    str(fasta), str(folder/'trinity')], check=True)
    write(RUN/'index_complete.json', dict(status='complete', sha256=receipt['sha256'],
          fasta=str(fasta), resolved_library_type='FR'))

def align(task):
    fasta, assembly_receipt = verified_fasta()
    index_receipt = json.loads((RUN/'index_complete.json').read_text())
    if index_receipt.get('status') != 'complete':
        raise RuntimeError('Missing completed index')
    if index_receipt.get('sha256') != assembly_receipt['sha256'] or index_receipt.get('resolved_library_type') != 'FR':
        raise RuntimeError('FR assembly and alignment index identities differ')
    rows = sorted(json.loads((ROOT/'runs/smartclip_01/results/correction_accounting.json').read_text())['samples'], key=lambda r:r['sample'])
    row = rows[task]
    out = RUN/'samples'/row['sample']
    out.mkdir(parents=True, exist_ok=False)
    files = row['outputs']
    command = [str(BIN/'bowtie2'), '--very-sensitive', '-k', '2', '-X', '1000', '-p', '12',
               '-x', str(RUN/'index/trinity'), '-1', files['R1'], '-2', files['R2']]
    singles = [files[k] for k in ['orphan_R1','orphan_R2'] if row['orphan_read_counts'].get(k,0)]
    if singles: command += ['-U', ','.join(singles)]
    write(out/'command.json', command)
    bam = out/'reads.sorted.bam'
    # 12 Bowtie2 threads + one view process + sort main/three workers: 20 CPU allocation.
    with (out/'bowtie2.log').open('w') as log, (out/'samtools_pipeline.log').open('w') as slog:
        p1 = subprocess.Popen(command, stdout=subprocess.PIPE, stderr=log)
        p2 = subprocess.Popen([str(BIN/'samtools'),'view','-u','-'], stdin=p1.stdout, stdout=subprocess.PIPE, stderr=slog)
        p1.stdout.close()
        p3 = subprocess.Popen([str(BIN/'samtools'),'sort','-@','3','-m','2G','-T',str(out/'sorttmp'),'-o',str(bam),'-'], stdin=p2.stdout, stderr=slog)
        p2.stdout.close()
        results = [p3.wait(), p2.wait(), p1.wait()]
    if any(results): raise RuntimeError(f'Alignment pipeline failed: {results}')
    subprocess.run([str(BIN/'samtools'),'quickcheck','-v',str(bam)], check=True)
    subprocess.run([str(BIN/'samtools'),'index','-@','3',str(bam)], check=True)
    for args, name in [(['flagstat','-O','json'],'flagstat.json'), (['stats'],'samtools.stats.txt'),
                       (['idxstats'],'idxstats.tsv'), (['coverage'],'coverage.tsv')]:
        with (out/name).open('w') as f:
            subprocess.run([str(BIN/'samtools'),*args,str(bam)], stdout=f, check=True)
    expected_reads = 2*row['passing_pairs']+sum(row['orphan_read_counts'].values())
    observed_reads = None
    for line in (out/'samtools.stats.txt').read_text().splitlines():
        fields=line.split('\t')
        if len(fields)>2 and fields[:2]==['SN','raw total sequences:']:
            observed_reads=int(fields[2])
    if observed_reads != expected_reads:
        raise RuntimeError(f'Primary read accounting mismatch: {observed_reads} != {expected_reads}')
    write(out/'completion.json',dict(status='complete_pending_review', sample=row['sample'],
        assembly_sha256=assembly_receipt['sha256'], assembly_library_type='FR',
        input_pairs=row['passing_pairs'],input_orphans=sum(row['orphan_read_counts'].values()),
        expected_primary_reads=expected_reads, observed_primary_reads=observed_reads,
        alignment='Unrestricted Bowtie2 very-sensitive k=2 for representation QC; paired and orphan flags distinct',
        caveat='Diagnostic representation only, not stranded expression quantification; at most two reported alignments, not exhaustive ambiguity or taxonomy classification'))

def summarize():
    _, assembly_receipt = verified_fasta()
    rows=[]
    for sample in ['H1','H2','H7','H8','L2','L3','L7','L8','M2','M6','M7','M8']:
        folder=RUN/'samples'/sample
        receipt=json.loads((folder/'completion.json').read_text())
        if receipt.get('assembly_sha256') != assembly_receipt['sha256'] or receipt.get('assembly_library_type') != 'FR':
            raise RuntimeError('Sample QC does not match the final FR assembly')
        flags=json.loads((folder/'flagstat.json').read_text())
        rows.append(dict(receipt=receipt,flagstat=flags))
    busco_files=sorted((RUN/'busco').rglob('short_summary*.json'))
    if not busco_files:raise RuntimeError('BUSCO completeness summaries missing')
    busco=[dict(path=str(f),summary=json.loads(f.read_text())) for f in busco_files]
    write(RUN/'alignment_summary.json',dict(status='complete_pending_manual_assembly_assessment', samples=rows,
        busco=busco,
        caveats=['Mapping is not host purity','Mixed assembly completeness may include non-target homologs',
                 'No automatic transcript removal or downstream DEG','Flask and light condition confounded']))
    target=ARCHIVE/'trinity_fr_01/assessment'
    target.mkdir(exist_ok=False)
    for name in ['alignment_summary.json','assembly_integrity.json']:
        shutil.copy2(RUN/name,target/name)
    for row in rows:
        sample=row['receipt']['sample']
        (target/sample).mkdir()
        for name in ['bowtie2.log','flagstat.json','completion.json','command.json','samtools.stats.txt']:
            shutil.copy2(RUN/'samples'/sample/name,target/sample/name)

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('stage',choices=['archive','index','align','summarize','verify'])
    parser.add_argument('--task',type=int)
    args=parser.parse_args()
    if args.stage=='verify':
        fasta, receipt = verified_fasta()
        print(json.dumps(dict(status='verified', fasta=str(fasta),
                              resolved_library_type='FR', sha256=receipt['sha256'])))
    elif args.stage=='align':
        if args.task is None or not 0 <= args.task < 12:
            raise RuntimeError('Alignment task must identify one of the 12 libraries')
        align(args.task)
    else:
        globals()[args.stage]()


if __name__ == '__main__':
    main()
