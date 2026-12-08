"""Versioned shared-reference checks and raw competitive annotation evidence.

No taxonomic binning, sequence exclusion, or expression testing is performed.
"""
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

from postassembly_qc_fr import verified_fasta

ROOT=Path('/scratch/stiwar30/Gelatinosum_RNASeq_fresh_20261028')
BIN=ROOT/'envs/assessment-20261029/bin'
RUN=ROOT/'runs/annotation_evidence_fr_01'
FORMAT_VALIDATION=ROOT/'runs/annotation_evidence_01'
NR=Path('/data/datasets/community/diamond/nr.dmnd')
SWISS=Path('/data/datasets/community/blast_new/swissprot')

def write(path,obj):path.write_text(json.dumps(obj,indent=2)+'\n')
def identity(path):
    st=path.stat()
    return dict(path=str(path),size=st.st_size,mtime_ns=st.st_mtime_ns,inode=st.st_ino)

def digest(path):
    value=hashlib.sha256()
    with path.open('rb') as handle:
        for block in iter(lambda:handle.read(8*1024**2),b''):
            value.update(block)
    return value.hexdigest()

def reference_snapshot():
    snapshot=dict(nr=identity(NR),swissprot={})
    for path in sorted(SWISS.parent.glob(SWISS.name+'.*')):
        suffix=path.name[len(SWISS.name):]
        if path.is_file() and suffix.startswith('.p'):
            snapshot['swissprot'][suffix]=identity(path)
    if not {'.pin','.phr','.psq'}.issubset(snapshot['swissprot']):
        raise RuntimeError('Shared Swiss-Prot reference components are incomplete')
    snapshot['swissprot_metadata']=json.loads(Path(str(SWISS)+'.pjs').read_text())
    return snapshot

def preflight():
    # Reuse only the completed technical format test of the SAME shared files.
    # No earlier transcript sequences, annotation hits or classifications are
    # reused. A changed reference must undergo a separate explicit validation.
    paths={name:FORMAT_VALIDATION/name for name in
           ['reference_manifest.json','preflight_complete.json','nr_dbinfo.txt',
            'smoke_query.fa','nr_smoke.tsv']}
    if any(not path.is_file() for path in paths.values()):
        raise RuntimeError('Prior technical reference-format validation is incomplete')
    validation={name:dict(path=str(path),sha256=digest(path))
                for name,path in paths.items()}
    previous=json.loads(paths['reference_manifest.json'].read_text())
    gate=json.loads(paths['preflight_complete.json'].read_text())
    if gate.get('status')!='runtime_and_reference_format_validated_not_taxonomic_accuracy':
        raise RuntimeError('Prior reference-format validation did not complete')
    expected_query='>format_smoke\n'+'ATGGCTGGTAAACTGGTT'*20+'\n'
    if paths['smoke_query.fa'].read_text()!=expected_query:
        raise RuntimeError('Prior format test is not the fixed non-biological smoke query')
    for line in paths['nr_smoke.tsv'].read_text().splitlines():
        fields=line.split('\t')
        if len(fields)!=4 or fields[0]!='format_smoke':
            raise RuntimeError('Prior technical NR format-test output is malformed')
        float(fields[3])
    evidence=reference_snapshot()
    if any(evidence[key]!=previous[key] for key in ['nr','swissprot','swissprot_metadata']):
        raise RuntimeError('Shared references changed; separate format validation is required')
    if any(digest(paths[name])!=record['sha256'] for name,record in validation.items()):
        raise RuntimeError('Prior reference-format validation changed during verification')
    if reference_snapshot()!=evidence:
        raise RuntimeError('Shared references changed during identity verification')
    evidence['database_warning']='Shared NR build date is not a verified source release; databases overlap and are not independent confirmation. No project self-match exclusion yet.'
    RUN.mkdir(exist_ok=False)
    write(RUN/'reference_manifest.json',evidence)
    write(RUN/'reference_validation_reuse.json',dict(
        status='unchanged_shared_reference_format_validation_reused',
        sources=validation,scope='Technical reference format only; no biological analysis outputs reused',
        repeated_NR_smoke_search=False,reference_identity_fields=['path','size','mtime_ns','inode']))
    write(RUN/'preflight_complete.json',dict(status='runtime_and_reference_format_validated_not_taxonomic_accuracy',
        validation_method='Complete identity match to prior technical reference-format validation',
        reference_manifest_sha256=digest(RUN/'reference_manifest.json')))

def check_references():
    reference=json.loads((RUN/'reference_manifest.json').read_text())
    current=reference_snapshot()
    if any(reference[key]!=current[key] for key in ['nr','swissprot','swissprot_metadata']):
        raise RuntimeError('Shared reference identities changed; review references before restarting')

def split():
    check_references()
    qc=ROOT/'runs/assembly_qc_fr_01/archive_receipt.json'
    receipt=json.loads(qc.read_text())
    fasta,assembly_receipt=verified_fasta()
    if receipt.get('status')!='verified' or receipt.get('resolved_library_type')!='FR':
        raise RuntimeError('Fresh FR assembly archive has not been verified')
    if receipt.get('fasta')!=str(fasta) or receipt.get('sha256')!=assembly_receipt['sha256']:
        raise RuntimeError('Archive and completed FR assembly identities differ')
    h=hashlib.sha256()
    with fasta.open('rb') as f:
        for b in iter(lambda:f.read(8*1024**2),b''):h.update(b)
    if h.hexdigest()!=receipt['sha256']:raise RuntimeError('Assembly identity changed')
    folder=RUN/'chunks'
    folder.mkdir(exist_ok=False)
    handles=[(folder/f'chunk_{i:02}.fa').open('w') for i in range(32)]
    totals=[0]*32
    current=-1
    try:
        with fasta.open() as f:
            for line in f:
                if line.startswith('>'):
                    current=min(range(32),key=lambda i:totals[i])
                if current<0:raise RuntimeError('Invalid FASTA')
                handles[current].write(line)
                if not line.startswith('>'):totals[current]+=len(line.strip())
    finally:
        for f in handles:f.close()
    write(RUN/'chunks.json',dict(assembly_sha256=h.hexdigest(),fasta=str(fasta),
        resolved_library_type='FR',bases=totals,chunks=32))

def search(kind,task):
    check_references()
    query=RUN/'chunks'/f'chunk_{task:02}.fa'
    if not query.stat().st_size:raise RuntimeError('Empty query chunk')
    folder=RUN/kind/f'chunk_{task:02}'
    folder.mkdir(parents=True,exist_ok=False)
    columns=['qseqid','sseqid','staxids','pident','length','qlen','slen','qstart','qend','sstart','send','evalue','bitscore','stitle']
    if kind=='nr':
        command=[str(BIN/'diamond'),'blastx','--query',str(query),'--db',str(NR),
          '--out',str(folder/'hits.tsv'),'--very-sensitive','--threads',os.environ['SLURM_CPUS_PER_TASK'],
          '--block-size','0.5','--index-chunks','8','--top','10','--max-hsps','3',
          '--evalue','1e-5','--outfmt','6',*columns]
    elif kind=='swissprot':
        command=[str(BIN/'blastx'),'-query',str(query),'-db',str(SWISS),'-out',str(folder/'hits.tsv'),
          '-num_threads',os.environ['SLURM_CPUS_PER_TASK'],'-evalue','1e-5','-max_target_seqs','50',
          '-max_hsps','3','-outfmt','6 '+' '.join(columns)]
    else:raise ValueError(kind)
    write(folder/'command.json',dict(argv=command,columns=columns,
        purpose='Homology evidence only; no final origin assignment or filtering',
        limitation='NR: near-best score window 10%; Swiss-Prot: capped 50 subjects; search reporting is not exhaustive'))
    with (folder/'search.log').open('w') as log:
        subprocess.run(command,stdout=log,stderr=subprocess.STDOUT,check=True)
    check_references()
    write(folder/'completion.json',dict(status='complete_pending_annotation_review',task=task,database=kind))

def summarize():
    check_references()
    for kind in ['nr','swissprot']:
        for task in range(32):
            json.loads((RUN/kind/f'chunk_{task:02}/completion.json').read_text())
    write(RUN/'completion.json',dict(status='searches_complete_pending_taxonomic_review',
        no_hit_policy='Unresolved; never automatically non-target',
        next='Inspect database coverage and self matches; calibrate competitive taxonomic rules; targeted nucleotide follow-up',
        taxonomy_filtering_performed=False))

def main():
    mode=sys.argv[1]
    if mode=='search':search(sys.argv[2],int(sys.argv[3]))
    elif mode in ['preflight','split','summarize']:
        globals()[mode]()
    else:
        raise ValueError(mode)


if __name__=='__main__':
    main()
