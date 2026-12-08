#!/usr/bin/env python3
"""Streaming, source-bound functional evidence integration for native FR02.

This module assigns evidence classes, never experimental function or host origin.
The caller supplies successful stage receipts and exact input SHA256 bindings.
Importing this module has no side effects. Scientific execution belongs on Slurm.
"""
import argparse
import collections
import contextlib
import csv
import datetime
import hashlib
import json
import math
import os
from pathlib import Path
import re
import sqlite3
import stat
from urllib.parse import unquote

SCHEMA = 'functional_annotation_integration_v1'
BLAST_COLUMNS = ['qseqid', 'sseqid', 'staxids', 'pident', 'length', 'qlen',
                 'slen', 'qstart', 'qend', 'sstart', 'send', 'evalue', 'bitscore', 'stitle']
GENERIC = re.compile(r'\b(hypothetical|uncharacteri[sz]ed|unknown|predicted protein|'
                     r'unnamed protein|putative uncharacteri[sz]ed)\b', re.I)
GO = re.compile(r'GO:\d{7}')
KO = re.compile(r'(?<![A-Za-z0-9])(?:ko:)?(K\d{5})(?!\d)')
IDENTITY_KEYS = ('st_ino', 'st_mode', 'st_size', 'st_mtime_ns')


def require(condition, message):
    if not condition:
        raise ValueError(message)


def compact(value):
    return json.dumps(value, sort_keys=True, separators=(',', ':'), ensure_ascii=False)


def identity(s):
    return tuple(getattr(s, key) for key in IDENTITY_KEYS)


@contextlib.contextmanager
def bound_lines(ref, sources):
    """Read one immutable regular input; hashing is combined with parsing."""
    require(isinstance(ref, dict) and re.fullmatch('[0-9a-f]{64}', ref.get('sha256', '')),
            'Every input needs an exact SHA256 binding')
    p = Path(ref.get('path', ''))
    require(p.is_absolute() and '..' not in p.parts and p.resolve(strict=True) == p,
            'Input path must be absolute, canonical and without symlinks')
    require(not any(x['path'] == str(p) for x in sources), 'Duplicate source file supplied')
    before = p.stat()
    require(stat.S_ISREG(before.st_mode), 'Input is not regular: ' + str(p))
    digest = hashlib.sha256()
    with p.open('rb') as handle:
        require(identity(os.fstat(handle.fileno())) == identity(before), 'Opened input differs')

        def lines():
            for raw in handle:
                digest.update(raw)
                yield raw.decode('utf-8').rstrip('\r\n')

        iterator = lines()
        yield iterator
        for _ in iterator:
            pass
        require(identity(os.fstat(handle.fileno())) == identity(before), 'Input changed while reading')
    require(identity(p.stat()) == identity(before), 'Input path changed while reading')
    require(digest.hexdigest() == ref['sha256'], 'Input SHA differs: ' + str(p))
    sources.append(dict(path=str(p), sha256=ref['sha256'], bytes=before.st_size,
                        identity=dict(inode=before.st_ino, mode=before.st_mode,
                                      size=before.st_size, mtime_ns=before.st_mtime_ns)))


def bound_json(ref, sources):
    with bound_lines(ref, sources) as lines:
        return json.loads('\n'.join(lines))


def fasta(ref, sources, alphabet):
    name = None
    description = None
    parts = []
    with bound_lines(ref, sources) as lines:
        for line in lines:
            if line.startswith('>'):
                if name is not None:
                    sequence = ''.join(parts).upper()
                    require(sequence and set(sequence) <= alphabet, 'Invalid FASTA sequence')
                    yield name, description, sequence
                fields = line[1:].split(None, 1)
                require(fields and not any(c in fields[0] for c in '\t\r\n'), 'Invalid FASTA identifier')
                name, description, parts = fields[0], line[1:], []
            else:
                require(name is not None and line and not any(c.isspace() for c in line), 'Malformed FASTA')
                parts.append(line)
        if name is not None:
            sequence = ''.join(parts).upper()
            require(sequence and set(sequence) <= alphabet, 'Invalid FASTA sequence')
            yield name, description, sequence


def interval_union(intervals):
    """Half-open intervals; coordinates are not converted between NT and AA."""
    merged = []
    for start, end in sorted(intervals):
        require(type(start) is int and type(end) is int and 0 <= start < end, 'Invalid interval')
        if merged and start <= merged[-1][1]:
            merged[-1][1] = max(end, merged[-1][1])
        else:
            merged.append([start, end])
    return merged


def interval_size(intervals):
    return sum(end - start for start, end in interval_union(intervals))


def coordinate(start, end, length):
    require(1 <= start <= length and 1 <= end <= length, 'Alignment coordinate exceeds sequence')
    return [min(start, end) - 1, max(start, end)]


def number(value, name, integer=False, allow_negative=False):
    try:
        parsed = int(value) if integer else float(value)
    except (ValueError, TypeError):
        raise ValueError('Invalid numeric ' + name)
    require(math.isfinite(parsed) and (allow_negative or parsed >= 0), 'Invalid numeric ' + name)
    return parsed


def informative(text):
    return bool(text and text not in ('-', '.', 'NA') and not GENERIC.search(text))


def setup(connection):
    connection.executescript('''
      PRAGMA foreign_keys=ON;
      PRAGMA journal_mode=DELETE;
      PRAGMA synchronous=FULL;
      CREATE TABLE transcript(id TEXT PRIMARY KEY, ordinal INTEGER UNIQUE,
        length INTEGER NOT NULL, sequence TEXT NOT NULL, assembly_group TEXT);
      CREATE TABLE orf(id TEXT PRIMARY KEY, transcript TEXT NOT NULL REFERENCES transcript(id),
        length INTEGER NOT NULL, peptide_md5 TEXT NOT NULL, description TEXT,
        cds_length INTEGER, cds_sha256 TEXT, start INTEGER, end INTEGER, strand TEXT, type TEXT);
      CREATE INDEX orf_transcript ON orf(transcript);
      CREATE TABLE homology(kind TEXT, transcript TEXT REFERENCES transcript(id), subject TEXT,
        evidence TEXT NOT NULL, PRIMARY KEY(kind,transcript,subject));
      CREATE INDEX homology_transcript ON homology(transcript);
      CREATE TABLE domain(protein TEXT REFERENCES orf(id), evidence TEXT NOT NULL);
      CREATE INDEX domain_protein ON domain(protein);
      CREATE TABLE eggnog(protein TEXT PRIMARY KEY REFERENCES orf(id), evidence TEXT NOT NULL);
      CREATE TABLE rfam(transcript TEXT REFERENCES transcript(id), evidence TEXT NOT NULL);
      CREATE INDEX rfam_transcript ON rfam(transcript);
    ''')


def load_assembly(db, ref, sources):
    count = bases = 0
    for name, _, seq in fasta(ref, sources, set('ACGTN')):
        try:
            db.execute('INSERT INTO transcript VALUES(?,?,?,?,NULL)', (name, count, len(seq), seq))
        except sqlite3.IntegrityError:
            raise ValueError('Duplicate assembly transcript: ' + name)
        count += 1
        bases += len(seq)
        if count % 10000 == 0:
            db.commit()
    require(count == ref.get('expected_transcripts') and bases == ref.get('expected_bases'),
            'Assembly transcript/base closure differs')
    db.commit()
    return dict(transcripts=count, bases=bases)


def load_groups(db, ref, sources):
    if ref is None:
        return
    seen = 0
    with bound_lines(ref, sources) as lines:
        for line in lines:
            fields = line.split('\t')
            require(len(fields) == 2 and all(fields), 'Malformed native gene/transcript map')
            found = db.execute('SELECT assembly_group FROM transcript WHERE id=?', (fields[1],)).fetchone()
            require(found is not None and found[0] is None, 'Unknown/duplicate transcript in group map')
            db.execute('UPDATE transcript SET assembly_group=? WHERE id=?', (fields[0], fields[1]))
            seen += 1
    require(seen == db.execute('SELECT COUNT(*) FROM transcript').fetchone()[0], 'Group map is incomplete')
    db.commit()


def attributes(text):
    values = {}
    for item in text.split(';'):
        if not item:
            continue
        key, separator, value = item.partition('=')
        require(separator and key not in values, 'Malformed/duplicate GFF3 attribute')
        values[key] = unquote(value)
    return values


def reverse_complement(sequence):
    return sequence.translate(str.maketrans('ACGTN', 'TGCAN'))[::-1]


def load_orfs(db, config, sources):
    """Require transcript-coordinate TransDecoder GFF3 and exact CDS extraction.

    A CDS can use multiple intervals, but phase must be zero for this transcript
    coordinate contract. Whole-genome splice-aware GFF3 is deliberately rejected.
    """
    refs = config.get('transdecoder')
    if refs is None:
        return dict(proteins=0, method='not_supplied')
    require(set(refs) >= {'proteins', 'cds', 'gff3'}, 'Incomplete TransDecoder output binding')
    peptide_count = 0
    peptides = {}
    # Protein sequences are small relative to raw hit tables. Keep hashes only;
    # the reference transcript sequence is stored in SQLite, never in RAM globally.
    for name, desc, seq in fasta(refs['proteins'], sources, set('ACDEFGHIKLMNPQRSTVWYBXZJUO*')):
        require(name not in peptides and '*' not in seq[:-1], 'Duplicate protein or internal stop')
        kind = re.search(r'(?:^|\s)type:([^\s]+)', desc)
        peptides[name] = dict(length=len(seq.rstrip('*')), md5=hashlib.md5(seq.encode()).hexdigest(),
                              description=desc, type=kind.group(1) if kind else 'unspecified')
    cds = {}
    for name, _, seq in fasta(refs['cds'], sources, set('ACGTN')):
        require(name not in cds and name in peptides, 'Unknown/duplicate CDS identifier')
        cds[name] = dict(length=len(seq), sha256=hashlib.sha256(seq.encode()).hexdigest())
    require(set(cds) == set(peptides), 'CDS and peptide identifier sets differ')
    segments = collections.defaultdict(list)
    with bound_lines(refs['gff3'], sources) as lines:
        for line in lines:
            if not line or line.startswith('#'):
                continue
            f = line.split('\t')
            require(len(f) == 9, 'GFF3 needs nine columns')
            if f[2] != 'CDS':
                continue
            a = attributes(f[8])
            require(a.get('Parent') and f[6] in ('+', '-') and f[7] == '0',
                    'Unsupported transcript CDS parent/strand/phase')
            tx = db.execute('SELECT length FROM transcript WHERE id=?', (f[0],)).fetchone()
            require(tx is not None, 'GFF3 transcript is not in assembly')
            start, end = int(f[3]), int(f[4])
            coordinate(start, end, tx[0]); require(start <= end, 'Reversed GFF3 coordinates')
            for parent in a['Parent'].split(','):
                require(parent in peptides, 'GFF3 CDS parent is not a predicted peptide')
                segments[parent].append((f[0], start, end, f[6]))
    require(set(segments) == set(peptides), 'GFF3 and predicted peptide sets differ')
    for protein in sorted(peptides):
        parts = segments[protein]
        require(len({x[0] for x in parts}) == len({x[3] for x in parts}) == 1,
                'ORF spans transcripts or strands')
        tx, strand = parts[0][0], parts[0][3]
        ordered = sorted(parts, key=lambda x: x[1])
        require(all(a[2] < b[1] for a, b in zip(ordered, ordered[1:])), 'Overlapping CDS intervals')
        sequence = db.execute('SELECT sequence FROM transcript WHERE id=?', (tx,)).fetchone()[0]
        extracted = ''.join(sequence[start - 1:end] for _, start, end, _ in ordered)
        if strand == '-':
            extracted = reverse_complement(extracted)
        require(len(extracted) == cds[protein]['length'] and
                hashlib.sha256(extracted.encode()).hexdigest() == cds[protein]['sha256'],
                'CDS bytes do not equal GFF3 extraction from the immutable transcript')
        require(len(extracted) // 3 in (peptides[protein]['length'], peptides[protein]['length'] + 1),
                'CDS length is incompatible with predicted peptide')
        p = peptides[protein]
        db.execute('INSERT INTO orf VALUES(?,?,?,?,?,?,?,?,?,?,?)',
                   (protein, tx, p['length'], p['md5'], p['description'], cds[protein]['length'],
                    cds[protein]['sha256'], ordered[0][1], ordered[-1][2], strand, p['type']))
        peptide_count += 1
    db.commit()
    return dict(proteins=peptide_count, method='TransDecoder transcript-coordinate CDS/peptide/GFF3 closure',
                protein_translation_check='length_and_exact_CDS_extraction; translation validation belongs to upstream stage')


def merge_subject(left, right):
    require(all(left[k] == right[k] for k in ('kind', 'transcript', 'subject', 'query_length_nt', 'subject_length_aa')),
            'Subject or sequence length changed between HSPs')
    winner = min((left, right), key=lambda x: (-x['best_bitscore'], x['minimum_evalue'], x['title']))
    result = dict(winner)
    result.update(query_intervals_nt=interval_union(left['query_intervals_nt'] + right['query_intervals_nt']),
                  subject_intervals_aa=interval_union(left['subject_intervals_aa'] + right['subject_intervals_aa']),
                  hsp_rows=left['hsp_rows'] + right['hsp_rows'],
                  minimum_evalue=min(left['minimum_evalue'], right['minimum_evalue']),
                  taxids=sorted(set(left['taxids']) | set(right['taxids'])))
    return result


def load_homology(db, kind, refs, sources, cache_limit=10000):
    require(kind in ('nr', 'swissprot') and type(cache_limit) is int and cache_limit > 0, 'Invalid homology loader')
    cache = {}
    total_rows = 0

    def flush():
        for (query, subject), record in cache.items():
            old = db.execute('SELECT evidence FROM homology WHERE kind=? AND transcript=? AND subject=?',
                             (kind, query, subject)).fetchone()
            if old:
                record = merge_subject(json.loads(old[0]), record)
            db.execute('INSERT OR REPLACE INTO homology VALUES(?,?,?,?)', (kind, query, subject, compact(record)))
        db.commit(); cache.clear()

    for ref in refs:
        observed = 0
        with bound_lines(ref, sources) as lines:
            for line in lines:
                f = line.split('\t', 13)
                require(len(f) == 14 and f[0] and f[1], 'Malformed fourteen-column BLASTX row')
                query, subject = f[:2]
                tx = db.execute('SELECT length FROM transcript WHERE id=?', (query,)).fetchone()
                require(tx is not None, 'Homology query is not an assembly transcript')
                pident = number(f[3], 'pident'); require(pident <= 100, 'Percent identity exceeds 100')
                aln_len, qlen, slen, qs, qe, ss, se = [number(f[i], BLAST_COLUMNS[i], True) for i in range(4, 11)]
                require(aln_len > 0 and qlen == tx[0] and slen > 0, 'Homology sequence length differs')
                taxids = []
                for taxid in re.split('[;,]', f[2]):
                    if taxid in ('', '-', 'N/A', '0'):
                        continue
                    require(taxid.isdigit() and int(taxid) > 0, 'Malformed subject taxid')
                    taxids.append(taxid)
                rec = dict(kind=kind, transcript=query, subject=subject, query_length_nt=qlen,
                           subject_length_aa=slen, query_intervals_nt=[coordinate(qs, qe, qlen)],
                           subject_intervals_aa=[coordinate(ss, se, slen)], pident_at_best_hsp=pident,
                           best_bitscore=number(f[12], 'bitscore'), minimum_evalue=number(f[11], 'evalue'),
                           taxids=sorted(set(taxids)), title=f[13], hsp_rows=1)
                key = (query, subject)
                cache[key] = merge_subject(cache[key], rec) if key in cache else rec
                observed += 1; total_rows += 1
                if len(cache) >= cache_limit:
                    flush()
        if 'rows' in ref:
            require(observed == ref['rows'], 'Homology row count differs from successful receipt')
        flush()
    return total_rows


def homology_inputs(config, sources):
    if config.get('homology_completion') is None:
        return config.get('homology', {'nr': [], 'swissprot': []})
    completion = bound_json(config['homology_completion'], sources)
    require(completion.get('status') == 'searches_complete_pending_taxonomic_review' and
            completion.get('assembly_sha256') == config['assembly']['sha256'] and
            completion.get('taxonomy_filtering_performed') is False and
            completion.get('expression_testing_performed') is False, 'Current homology completion is not valid')
    records = completion.get('tasks', [])
    expected = {(kind, n) for kind in ('nr', 'swissprot') for n in range(config.get('homology_task_count', 32))}
    seen = set(); result = {'nr': [], 'swissprot': []}
    for item in records:
        key = (item.get('database'), item.get('task'))
        require(key in expected and key not in seen and item.get('status') == 'complete_pending_annotation_review'
                and item.get('assembly_sha256') == config['assembly']['sha256'], 'Homology task identity/coverage differs')
        require(all(item.get(k) == completion.get(k) for k in ('verification', 'downstream_plan')),
                'Homology task provenance differs from aggregate completion')
        require(type(item.get('hits', {}).get('rows')) is int and item['hits']['rows'] >= 0,
                'Homology task lacks exact nonnegative row accounting')
        seen.add(key); result[key[0]].append(item['hits'])
    require(seen == expected, 'Full NR/Swiss task coverage required')
    return result


def load_interpro(db, refs, sources):
    count = 0
    for ref in refs:
        with bound_lines(ref, sources) as lines:
            for line in lines:
                if not line or line.startswith('#'):
                    continue
                f = line.split('\t')
                require(11 <= len(f) <= 15, 'Unsupported InterProScan TSV width')
                protein = db.execute('SELECT length,peptide_md5 FROM orf WHERE id=?', (f[0],)).fetchone()
                require(protein is not None and int(f[2]) == protein[0] and f[1].lower() == protein[1],
                        'InterPro protein identity/length differs')
                start, end = int(f[6]), int(f[7]); coordinate(start, end, protein[0])
                require(start <= end, 'Reversed protein domain coordinates')
                require(f[9] == 'T', 'InterProScan TSV must contain positive reported matches')
                if f[8] != '-':
                    number(f[8], 'domain score', allow_negative=True)
                rec = dict(protein=f[0], analysis=f[3], signature=f[4], description=f[5], start=start, end=end,
                           score=f[8], status=f[9], date=f[10], interpro_accession=f[11] if len(f) > 11 else '-',
                           interpro_description=f[12] if len(f) > 12 else '-',
                           go=sorted(set(GO.findall(f[13]))) if len(f) > 13 else [],
                           pathways=f[14] if len(f) > 14 else '-')
                db.execute('INSERT INTO domain VALUES(?,?)', (f[0], compact(rec))); count += 1
        db.commit()
    return count


def load_eggnog(db, refs, sources):
    count = 0
    for ref in refs:
        header = None
        with bound_lines(ref, sources) as lines:
            for line in lines:
                if not line:
                    continue
                if line.startswith('#'):
                    candidate = line.lstrip('#').split('\t')
                    if candidate[0] == 'query':
                        require(header is None and len(set(candidate)) == len(candidate), 'Duplicate eggNOG header')
                        require({'query', 'seed_ortholog', 'evalue', 'score', 'GOs', 'EC', 'KEGG_ko'} <= set(candidate),
                                'eggNOG header misses required semantic columns')
                        header = candidate
                    continue
                require(header is not None, 'eggNOG requires a semantic header, not positional guesses')
                values = line.split('\t'); require(len(values) == len(header), 'eggNOG row/header width differs')
                rec = dict(zip(header, values)); protein = rec['query']
                require(db.execute('SELECT 1 FROM orf WHERE id=?', (protein,)).fetchone(), 'Unknown eggNOG peptide')
                number(rec['evalue'], 'ortholog evalue'); number(rec['score'], 'ortholog score')
                require(rec['seed_ortholog'] not in ('', '-'), 'Completed eggNOG row lacks seed ortholog')
                rec['parsed_GO'] = sorted(set(GO.findall(rec['GOs'])))
                rec['parsed_KO'] = sorted(set(KO.findall(rec['KEGG_ko'])))
                try:
                    db.execute('INSERT INTO eggnog VALUES(?,?)', (protein, compact(rec)))
                except sqlite3.IntegrityError:
                    raise ValueError('Duplicate eggNOG peptide row')
                count += 1
        require(header is not None, 'Empty/unidentified eggNOG output')
        db.commit()
    return count


def validate_rfam_format(declared_format):
    """Require the caller's exact table layout, including for empty files."""
    require(isinstance(declared_format, dict)
            and type(declared_format.get('format')) is int,
            'Rfam needs an explicit program and table format')
    program, fmt = declared_format.get('program'), declared_format['format']
    require((program, fmt) in (('cmscan', 2), ('cmsearch', 1)),
            'Unsupported explicitly declared Infernal program/table format')
    layout = declared_format.get('layout')
    if program == 'cmscan':
        require(layout in ('native_29', 'legacy_27'),
                'cmscan format 2 needs an explicit table layout')
        if layout == 'native_29':
            require(declared_format.get('infernal_version') == '1.1.5',
                    'Native29 requires exact Infernal version 1.1.5')
        else:
            require(declared_format.get('infernal_version') in (None, '1.1.2', '1.1.3', '1.1.4'),
                    'Legacy27 conflicts with declared Infernal version')
    return program, fmt, layout


def rfam_row(line, declared_format):
    """Parse an explicitly declared Infernal table, never guess model/query roles.

    Native29 follows Infernal 1.1.5 cm_tophits_TabularTargets2(). The earlier
    27-field layout is available only by an explicit legacy declaration.
    Quotes in winidx/wfrct1/wfrct2 are ditto marks. Exact -1 denotes an overlap
    whose referenced hit has no printed output index, as can occur with oskip.
    Lower-ranked overlapping hits remain evidence rows, not accepted families.
    """
    program, fmt, layout = validate_rfam_format(declared_format)
    if program == 'cmscan':
        fields = 29 if layout == 'native_29' else 27
        f = line.split(None, fields - 1)
        require(len(f) == fields, 'Malformed Infernal cmscan format 2 ' + layout + ' tblout')
        idx = number(f[0], 'Rfam hit index', integer=True)
        require(idx > 0 and f[19] in ('*', '^', '=', '$'), 'Invalid Infernal index/overlap marker')

        def overlap_index(value, ditto=None):
            if value == '"':
                require(ditto is not None, 'Invalid Infernal overlap ditto mark')
                return ditto
            if value == '-':
                return None
            if value == '-1' and layout == 'native_29':
                return -1
            n = number(value, 'overlap index', integer=True)
            require(n > 0, 'Invalid Infernal overlap index')
            return n

        def fraction(value, ditto=None):
            if value == '"':
                require(ditto is not None, 'Invalid Infernal overlap ditto mark')
                return ditto
            if value == '-':
                return None
            n = number(value, 'overlap fraction')
            require(n <= 1, 'Invalid Infernal overlap fraction')
            return n

        anyidx = overlap_index(f[20]); afrct1 = fraction(f[21]); afrct2 = fraction(f[22])
        winidx = overlap_index(f[23], anyidx)
        overlap = dict(marker=f[19], better_hit_overlap=f[19] in ('=', '$'),
                       any_hit_index=anyidx, any_fraction_hit=afrct1, any_fraction_other=afrct2,
                       winning_hit_index=winidx,
                       winning_fraction_hit=fraction(f[24], afrct1),
                       winning_fraction_other=fraction(f[25], afrct2),
                       any_hit_unprinted=anyidx == -1, winning_hit_unprinted=winidx == -1,
                       raw_fields=f[19:26])
        if layout == 'native_29':
            for index_value, fractions in ((anyidx, (afrct1, afrct2)),
                                           (winidx, (overlap['winning_fraction_hit'], overlap['winning_fraction_other']))):
                require(all(x is None for x in fractions) if index_value is None
                        else all(x is not None for x in fractions),
                        'Inconsistent native overlap index/fractions')
            require(all(x == '"' for x in f[23:26]) or all(x != '"' for x in f[23:26]),
                    'Inconsistent native winning-overlap ditto triplet')
        rec = dict(transcript=f[3], sequence_accession=f[4], model=f[1], accession=f[2], clan=f[5],
                   model_kind=f[6], model_start=int(f[7]), model_end=int(f[8]), start=int(f[9]), end=int(f[10]),
                   strand=f[11], truncation=f[12], pipeline_pass=int(f[13]), gc=number(f[14], 'Rfam GC'),
                   bias=number(f[15], 'Rfam bias'), bitscore=number(f[16], 'Rfam score', allow_negative=True),
                   evalue=number(f[17], 'Rfam evalue'), inclusion_marker=f[18], description=f[-1],
                   hit_index=idx, overlap=overlap)
        if layout == 'native_29':
            rec.update(model_length=number(f[26], 'Rfam model length', integer=True),
                       sequence_length=number(f[27], 'Rfam sequence length', integer=True))
            require(0 < rec['model_start'] <= rec['model_end'] <= rec['model_length']
                    and 0 < min(rec['start'], rec['end']) <= max(rec['start'], rec['end']) <= rec['sequence_length'],
                    'Native Infernal model/sequence length bounds differ')
        require(rec['gc'] <= 1 and (rec['clan'] == '-' or re.fullmatch(r'CL\d{5}', rec['clan'])),
                'Invalid Infernal GC/clan')
    else:
        f = line.split(None, 17)
        require(len(f) >= 17, 'Malformed Infernal cmsearch format 1 tblout')
        rec = dict(transcript=f[0], sequence_accession=f[1], model=f[2], accession=f[3], clan=None,
                   model_kind=f[4], model_start=int(f[5]), model_end=int(f[6]), start=int(f[7]), end=int(f[8]),
                   strand=f[9], truncation=f[10], pipeline_pass=int(f[11]), gc=number(f[12], 'Rfam GC'),
                   bias=number(f[13], 'Rfam bias'), bitscore=number(f[14], 'Rfam score', allow_negative=True),
                   evalue=number(f[15], 'Rfam evalue'), inclusion_marker=f[16],
                   description=f[17] if len(f) > 17 else '', hit_index=None, overlap=None)
        require(rec['gc'] <= 1, 'Invalid Infernal GC')
    require(rec['strand'] in ('+', '-') and rec['inclusion_marker'] in ('!', '?')
            and rec['model_kind'] in ('cm', 'hmm') and rec['pipeline_pass'] > 0
            and 0 < rec['model_start'] <= rec['model_end']
            and re.fullmatch(r'RF\d{5}(?:\.\d+)?', rec['accession']), 'Invalid Infernal model/marker/coordinates')
    require((rec['strand'] == '+' and rec['start'] <= rec['end'])
            or (rec['strand'] == '-' and rec['start'] >= rec['end']), 'Infernal coordinate/strand mismatch')
    rec.update(program=program, table_format=fmt, included=rec['inclusion_marker'] == '!')
    if program == 'cmscan':
        rec.update(table_layout=layout, infernal_version=declared_format.get('infernal_version'))
    rec['eligible_family_evidence'] = rec['included'] and not (rec['overlap'] or {}).get('better_hit_overlap', False)
    return rec


def load_rfam(db, refs, sources, family_metadata=None, declared_format=None):
    count = 0
    for ref in refs:
        validate_rfam_format(declared_format)
        with bound_lines(ref, sources) as lines:
            for line_number, line in enumerate(lines, 1):
                if not line or line.startswith('#'):
                    continue
                rec = rfam_row(line, declared_format)
                tx = db.execute('SELECT length FROM transcript WHERE id=?', (rec['transcript'],)).fetchone()
                require(tx is not None, 'Unknown Rfam transcript')
                coordinate(rec['start'], rec['end'], tx[0])
                if rec.get('table_layout') == 'native_29':
                    require(rec['sequence_length'] == tx[0], 'Native Rfam sequence length differs from bound transcript')
                rec.update(family_metadata=(family_metadata or {}).get(rec['accession'].split('.')[0], {}),
                           source=dict(path=ref['path'], sha256=ref['sha256'], line=line_number))
                db.execute('INSERT INTO rfam VALUES(?,?)', (rec['transcript'], compact(rec))); count += 1
        db.commit()
    return count


def finalized_subject(record):
    rec = dict(record)
    rec['query_covered_nt'] = interval_size(rec['query_intervals_nt'])
    rec['subject_covered_aa'] = interval_size(rec['subject_intervals_aa'])
    rec['query_coverage'] = rec['query_covered_nt'] / rec['query_length_nt']
    rec['subject_coverage'] = rec['subject_covered_aa'] / rec['subject_length_aa']
    rec['coverage_units'] = {'query': 'nucleotides', 'subject': 'amino_acids'}
    rec['informative_title'] = informative(rec['title'])
    return rec


def evidence_class(homology, domains, orthology, rfam, orfs):
    swiss = any(x['informative_title'] for x in homology['swissprot'])
    named_orthology = any(informative(x.get('Preferred_name', '')) or informative(x.get('Description', ''))
                          or x.get('parsed_GO') or x.get('parsed_KO') or x.get('EC') not in ('', '-', None)
                          for x in orthology)
    if swiss or named_orthology:
        return 'putative_function_evidence'
    if any(x['informative_title'] for x in homology['nr']):
        return 'informative_NR_homology_only'
    if domains:
        return 'domain_only'
    if homology['nr'] or homology['swissprot'] or orthology:
        return 'uncharacterized_homology'
    if any(x['eligible_family_evidence'] for x in rfam):
        return 'rfam_family_only'
    return 'predicted_coding_only' if orfs else 'unresolved_no_evidence'


def output_catalogue(db, folder):
    classes = collections.Counter(); evidence_counts = collections.Counter(); row_count = 0
    combinations = collections.Counter()
    strata = {key: dict(transcripts=0, evidence_classes=collections.Counter(),
                       transcript_evidence_counts=collections.Counter())
              for key in ('lt300nt', '300to999nt', 'ge1000nt')}
    master = folder / 'transcript_annotation.tsv'; subjects = folder / 'homology_subject_evidence.tsv'
    mapping = folder / 'protein_transcript_map.tsv'
    mapping_count = 0
    with mapping.open('x', newline='') as mh:
        mw = csv.writer(mh, delimiter='\t')
        mw.writerow(['protein_id', 'transcript_id', 'assembly_group_id_not_validated_gene',
                     'start_nt', 'end_nt', 'strand', 'CDS_type', 'length_aa', 'CDS_length_nt', 'CDS_sha256'])
        for row in db.execute('''SELECT o.id,o.transcript,t.assembly_group,o.start,o.end,o.strand,o.type,
                                o.length,o.cds_length,o.cds_sha256
                                FROM orf o JOIN transcript t ON t.id=o.transcript ORDER BY t.ordinal,o.id'''):
            mw.writerow(row); mapping_count += 1
        mh.flush(); os.fsync(mh.fileno())
    require(mapping_count == db.execute('SELECT COUNT(*) FROM orf').fetchone()[0], 'ORF map closure differs')
    columns = ['transcript_id', 'assembly_group_id_not_validated_gene', 'length_nt', 'function_evidence_class',
               'interpretation_status', 'taxonomic_bin', 'ORFs_json', 'NR_json', 'SwissProt_json', 'domains_json',
               'orthology_json', 'Rfam_json', 'review_flags_json']
    with master.open('x', newline='') as output, subjects.open('x', newline='') as sh:
        writer = csv.writer(output, delimiter='\t'); writer.writerow(columns)
        sw = csv.writer(sh, delimiter='\t'); sw.writerow(['transcript_id', 'database', 'subject_id', 'evidence_json'])
        for tx, group, length in db.execute('SELECT id,assembly_group,length FROM transcript ORDER BY ordinal'):
            orfs = [dict(zip(['protein_id', 'length_aa', 'start_nt', 'end_nt', 'strand', 'CDS_type'], row))
                    for row in db.execute('SELECT id,length,start,end,strand,type FROM orf WHERE transcript=? ORDER BY id', (tx,))]
            proteins = [x['protein_id'] for x in orfs]
            homology = {'nr': [], 'swissprot': []}
            for kind, subject, raw in db.execute('SELECT kind,subject,evidence FROM homology WHERE transcript=? ORDER BY kind,subject', (tx,)):
                rec = finalized_subject(json.loads(raw)); homology[kind].append(rec)
                sw.writerow([tx, kind, subject, compact(rec)])
            domains, orthology = [], []
            for protein in proteins:
                domains += [json.loads(row[0]) for row in db.execute('SELECT evidence FROM domain WHERE protein=?', (protein,))]
                orthology += [json.loads(row[0]) for row in db.execute('SELECT evidence FROM eggnog WHERE protein=?', (protein,))]
            rfam = [json.loads(row[0]) for row in db.execute('SELECT evidence FROM rfam WHERE transcript=?', (tx,))]
            flags = []
            if any((x['overlap'] or {}).get('better_hit_overlap') for x in rfam):
                flags.append('Rfam_better_overlapping_hit_evidence_retained')
            if len(orfs) > 1:
                flags.append('multiple_predicted_ORFs')
            titles = {x['title'] for x in homology['swissprot'] if x['informative_title']}
            if len(titles) > 1:
                flags.append('multiple_SwissProt_labels_require_review_not_automatically_conflicting')
            taxids = sorted({t for h in homology.values() for x in h for t in x['taxids']})
            if len(taxids) > 1:
                flags.append('multiple_reported_taxids_no_host_assignment')
            if domains and any(x['eligible_family_evidence'] for x in rfam):
                flags.append('protein_and_Rfam_evidence_coexist_review_model_type')
            classification = evidence_class(homology, domains, orthology, rfam, orfs)
            classes[classification] += 1
            memberships = [('ORF', orfs), ('NR', homology['nr']), ('SwissProt', homology['swissprot']),
                           ('domain', domains), ('orthology', orthology), ('Rfam', [x for x in rfam if x['eligible_family_evidence']])]
            stratum = strata['lt300nt' if length < 300 else '300to999nt' if length < 1000 else 'ge1000nt']
            stratum['transcripts'] += 1; stratum['evidence_classes'][classification] += 1
            combinations['+'.join(name for name, values in memberships if values) or 'none'] += 1
            for name, values in memberships:
                evidence_counts[name] += bool(values)
                stratum['transcript_evidence_counts'][name] += bool(values)
            compact_h = {}
            for kind, records in homology.items():
                records.sort(key=lambda x: (-x['best_bitscore'], x['minimum_evalue'], x['subject']))
                compact_h[kind] = dict(subjects=len(records), taxids=sorted({t for x in records for t in x['taxids']}),
                                       best_subject=records[0] if records else None,
                                       all_subjects_file=subjects.name)
            writer.writerow([tx, group or '', length, classification, 'not_manually_reviewed', 'not_assessed', compact(orfs),
                             compact(compact_h['nr']), compact(compact_h['swissprot']), compact(domains),
                             compact(orthology), compact(rfam), compact(flags)])
            row_count += 1
        output.flush(); os.fsync(output.fileno()); sh.flush(); os.fsync(sh.fileno())
    expected = db.execute('SELECT COUNT(*) FROM transcript').fetchone()[0]
    require(row_count == expected == sum(classes.values()), 'Output loses or duplicates transcripts')
    return dict(transcripts=row_count, evidence_classes=dict(classes), transcript_evidence_counts=dict(evidence_counts),
                evidence_combinations=dict(combinations), length_stratified_evidence=strata,
                mapped_ORF_records=mapping_count,
                ORF_type_counts=dict(db.execute('SELECT type,COUNT(*) FROM orf GROUP BY type').fetchall()),
                representation_weighted_annotation_coverage='not_generated_requires_declared_read_assignment_policy',
                denominator='all original final transcript records; evidence categories can overlap',
                master_columns=columns)


def file_digest(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as f:
        for b in iter(lambda: f.read(1024 * 1024), b''):
            digest.update(b)
    return digest.hexdigest()


def run(config, output_dir):
    """Integrate already successful source-bound stages in one fresh directory."""
    require(config.get('schema') == SCHEMA and isinstance(config.get('assembly'), dict), 'Wrong integration config')
    folder = Path(output_dir)
    require(folder.is_absolute() and '..' not in folder.parts and folder.parent.resolve(strict=True) == folder.parent,
            'Output parent must be canonical')
    folder.mkdir(exist_ok=False)
    sources = []
    db = sqlite3.connect(folder / 'evidence.sqlite')
    try:
        setup(db)
        assembly = load_assembly(db, config['assembly'], sources)
        load_groups(db, config.get('native_gene_map'), sources)
        orfs = load_orfs(db, config, sources)
        homology = homology_inputs(config, sources)
        counts = {kind: load_homology(db, kind, homology.get(kind, []), sources,
                                     config.get('subject_cache_limit', 10000)) for kind in ('nr', 'swissprot')}
        counts['InterPro_rows'] = load_interpro(db, config.get('interpro', []), sources)
        counts['eggNOG_rows'] = load_eggnog(db, config.get('eggnog', []), sources)
        family_metadata = bound_json(config['rfam_family_metadata'], sources) if config.get('rfam_family_metadata') else {}
        counts['Rfam_rows'] = load_rfam(db, config.get('rfam', []), sources, family_metadata, config.get('rfam_format'))
        result = output_catalogue(db, folder)
        # Original sequences remain in the immutable input FASTA; avoid carrying
        # a second biological payload copy in the final evidence SQLite file.
        db.execute("UPDATE transcript SET sequence=''"); db.commit(); db.execute('VACUUM'); db.close(); db = None
        source_paths = [x['path'] for x in sources]
        require(len(source_paths) == len(set(source_paths)), 'Duplicate source file was supplied')
        for source in sources:
            p = Path(source['path'])
            require(p.resolve(strict=True) == p, 'Source path became a symlink')
            s = p.stat()
            require(source['identity'] == dict(inode=s.st_ino, mode=s.st_mode, size=s.st_size,
                                                mtime_ns=s.st_mtime_ns),
                    'A verified source changed before integration completion')
        summary = dict(schema=SCHEMA, status='integrated_evidence_complete_pending_scientific_review',
                       created_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(), assembly=assembly,
                       assembly_sha256=config['assembly']['sha256'], predicted_ORFs=orfs, input_rows=counts,
                       rfam_format=config.get('rfam_format') if config.get('rfam') else None,
                       **result, source_files=sources,
                       interpretation='Evidence classes are putative support types, not experimentally confirmed functions.',
                       taxonomy_assignment_performed=False, taxonomy_filtering_performed=False,
                       transcript_filtering_performed=False, expression_testing_performed=False,
                       no_hit_policy='Retained as unresolved; no ORF does not establish noncoding or non-target origin.',
                       limitations=['NR and Swiss-Prot overlap; agreement is not independent confirmation.',
                                    'Domain and orthology labels are inferred; pathway labels do not prove activity.',
                                    'Reported near-best hits and subject caps do not give exhaustive ambiguity.',
                                    'Rfam family evidence does not alone establish transcript biotype or host origin.',
                                    'Assembly group IDs are not validated biological genes.',
                                    'ORF translation is validated by upstream stage; integration checks exact CDS extraction and lengths.'])
        summary['outputs'] = {p.name: dict(path=str(p), size=p.stat().st_size, sha256=file_digest(p))
                              for p in [folder / 'transcript_annotation.tsv', folder / 'protein_transcript_map.tsv',
                                        folder / 'homology_subject_evidence.tsv', folder / 'evidence.sqlite']}
        with (folder / 'completion.json').open('x') as f:
            json.dump(summary, f, indent=2); f.write('\n'); f.flush(); os.fsync(f.fileno())
        return summary
    except BaseException as error:
        with (folder / 'failure.json').open('x') as f:
            json.dump(dict(schema=SCHEMA, status='failed_preserve_partial_outputs', error_type=type(error).__name__,
                           error=str(error), sources_verified_before_failure=sources), f, indent=2)
            f.write('\n'); f.flush(); os.fsync(f.fileno())
        raise
    finally:
        if db is not None:
            db.close()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('config', type=Path)
    parser.add_argument('output_dir', type=Path)
    args = parser.parse_args()
    result = run(json.loads(args.config.read_text()), args.output_dir)
    print(compact(dict(status=result['status'], transcripts=result['transcripts'], output=str(args.output_dir))))


if __name__ == '__main__':
    main()
