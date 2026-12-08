"""Reuse frozen assembly-wide annotations, transfer witnesses and joint quantifications.

Creates a separate audit database; never edits scientific inputs or manuscripts.
"""
import collections
import csv
import gzip
import hashlib
import json
import math
import re
import sqlite3
import tarfile
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]
OUT = BASE / 'data_for_gelatinosum_paper/coextracted_lineage_audit_20261127'
REPORT = BASE / 'data_for_gelatinosum_paper/reporting_20261123'
TRANSFER = BASE / 'gelatinosum_automation/monitoring/host_core_criteria_review_20261123'
SAMPLES = ['L2', 'L3', 'L7', 'L8', 'M2', 'M6', 'M7', 'M8', 'H1', 'H2', 'H7', 'H8']
csv.field_size_limit(64 * 1024**2)


def sha(p):
    h = hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda: f.read(1024**2), b''):
            h.update(b)
    return h.hexdigest()


def put(p, x):
    p.write_text(json.dumps(x, indent=2) + '\n')


def organism(title, kind):
    if kind == 'nr':
        m = re.search(r'\[([^\[\]]+)\]\s*$', title)
    else:
        m = re.search(r'\bOS=(.+?)(?:\s+OX=|\s+GN=|\s+PE=|\s+SV=|$)', title)
    return m.group(1).strip() if m else ''


def main():
    for d in ['provenance', 'tables', 'figures', 'work']:
        (OUT / d).mkdir(parents=True, exist_ok=True)
    dbpath = OUT / 'work/audit.sqlite'
    if dbpath.exists():
        raise RuntimeError('Audit already exists; preserve it and use a new version')
    completion = json.loads((REPORT / 'provenance/completion.json').read_text())
    summary = json.loads((REPORT / 'results/summary.json').read_text())
    assert completion['status'] == 'passed'
    sources = {}
    for name in ['all_transcripts_report.tsv.gz', 'summary.json', 'class_counts.tsv',
                 'library_representation.tsv', 'class_representation_by_library.tsv']:
        p = REPORT / 'results' / name
        h = sha(p)
        assert h == completion['outputs'][name]['sha256'], name
        sources[name] = {'path': str(p), 'sha256': h}
    mp = REPORT / 'provenance/trinity_out.Trinity.fasta.gene_trans_map'
    sources['native_group_map'] = {'path': str(mp), 'sha256': sha(mp)}
    plan = {
        'scope': 'Other-lineage reference-hit audit and descriptive twelve-library profiles only',
        'manuscript_access': False, 'new_DE_models': False, 'repeat_searches': False,
        'repeat_quantification': False, 'preserve_existing_classifications': True,
        'reporting_denominator': 'All 700854 assembly transcripts; existing other-lineage-supported class separately',
        'abundance_denominator': 'All estimated assigned fragments in the existing full-reference joint fit',
        'detection_diagnostic': 'Estimated fragments >=10; transcript expression support >=10 in >=4/12 libraries',
        'group_replication_diagnostic': 'Report detections in each of four original samples per H/M/L, without changing labels',
        'species_claim': 'Best-reference species names are reference matches, not organism identification',
        'candidate_bins': 'Use taxonomic ancestry of eligible NR reference taxids, plus source agreement and conflict diagnostics',
        'DE_readiness': 'Descriptive prioritization only; no selection by smallest p-value or largest DEG count',
        'source_reporting_group_field': 'Audit completeness; use supplied native group map when source field is blank',
        'sources': sources,
    }
    put(OUT / 'provenance/analysis_plan.json', plan)
    groupmap = {}
    with mp.open() as f:
        for line in f:
            a = line.rstrip().split('\t')
            assert len(a) == 2 and a[1] not in groupmap
            assert a[1].rsplit('_i', 1)[0] == a[0]
            groupmap[a[1]] = a[0]
    assert len(groupmap) == 700854
    conn = sqlite3.connect(dbpath)
    conn.execute('CREATE TABLE transcript(q TEXT PRIMARY KEY, grp TEXT, original TEXT, transfer TEXT, eggnog TEXT)')
    counts = collections.Counter()
    lineages = collections.Counter()
    metadata_group = collections.Counter()
    totals = [0.] * 12
    tpms = [0.] * 12
    ids = set()
    other_ids = set()
    with gzip.open(REPORT / 'results/all_transcripts_report.tsv.gz', 'rt') as f:
        rr = csv.DictReader(f, delimiter='\t')
        assert len(rr.fieldnames) == 59
        for a in rr:
            q = a['transcript_id']
            assert q in groupmap and q not in ids
            ids.add(q)
            grp = groupmap.pop(q)
            counts[a['origin_class']] += 1
            lineages[a['reported_lineage']] += 1
            supplied = a['assembly_group_id_not_validated_gene']
            metadata_group['blank' if not supplied else 'populated'] += 1
            assert not supplied or supplied == grp
            for j, s in enumerate(SAMPLES):
                v = float(a[s + '_estimated_fragments'])
                t = float(a[s + '_mixed_reference_TPM'])
                assert math.isfinite(v) and math.isfinite(t) and v >= 0 and t >= 0
                totals[j] += v
                tpms[j] += t
            if a['origin_class'] == 'other_lineage_supported':
                a['native_assembly_group_not_validated_gene'] = grp
                a['NR_reference_organism'] = organism(a['NR_best_title'], 'nr')
                a['SwissProt_reference_organism'] = organism(a['SwissProt_best_title'], 'swiss')
                conn.execute('INSERT INTO transcript VALUES (?,?,?,NULL,NULL)', (q, grp, json.dumps(a)))
                other_ids.add(q)
    assert not groupmap and len(ids) == 700854
    assert dict(lineages) == summary['lineage_counts']
    assert len(other_ids) == 138837
    checks = {a['sample']: a for a in summary['quantification_checks']}
    for j, s in enumerate(SAMPLES):
        assert abs(totals[j] - checks[s]['assigned_estimated_fragments']) < .02
        assert abs(tpms[j] - checks[s]['TPM_sum']) < .02
    conn.commit()
    del ids
    sources_file = TRANSFER / 'existing_transfer_sources.json'
    source_members = json.loads(sources_file.read_text())
    expected = {f"transfer_{a['task']:02d}/query_evidence.jsonl.gz": a['query_evidence']['sha256'] for a in source_members}
    all_transfer = set()
    taxids = collections.Counter()
    witnesses = 0
    with tarfile.open(TRANSFER / 'transfer_evidence.tar') as tar:
        members = {m.name: m for m in tar.getmembers()}
        assert set(members) == set(expected) and len(members) == 32
        for name, h in sorted(expected.items()):
            raw = tar.extractfile(members[name]).read()
            assert hashlib.sha256(raw).hexdigest() == h, name
            for b in gzip.decompress(raw).splitlines():
                x = json.loads(b)
                q = x['transcript']
                assert q not in all_transfer
                all_transfer.add(q)
                if q in other_ids:
                    for kind in ['nr', 'swissprot']:
                        best = x[kind]['eligible_best']
                        if best:
                            assert best['span'] >= 30 and best['coverage'] >= .5
                            for tid in best['taxids']:
                                taxids[tid] += 1
                    conn.execute('UPDATE transcript SET transfer=? WHERE q=?', (json.dumps(x), q))
                    witnesses += 1
    assert len(all_transfer) == 700854 and witnesses == len(other_ids)
    assert conn.execute('SELECT count(*) FROM transcript WHERE transfer IS NULL').fetchone()[0] == 0
    conn.commit()
    cache = BASE / 'gelatinosum_automation/monitoring/additional_red_candidates_20261123/existing_eggnog_taxonomy.jsonl'
    egg = collections.defaultdict(list)
    with cache.open() as f:
        for line in f:
            x = json.loads(line)
            if isinstance(x, list) and x[1] in other_ids:
                egg[x[1]].append(x)
    for q, x in egg.items():
        conn.execute('UPDATE transcript SET eggnog=? WHERE q=?', (json.dumps(x), q))
    conn.commit()
    conn.close()
    for name, p in [('transfer_sources', sources_file), ('transfer_archive', TRANSFER / 'transfer_evidence.tar'), ('eggnog_taxonomy_cache', cache)]:
        sources[name] = {'path': str(p), 'sha256': sha(p)}
    checks = {
        'status': 'passed', 'source_bindings': sources, 'report_rows': 700854,
        'other_lineage_rows': witnesses, 'all_transfer_rows': len(all_transfer),
        'transfer_members_sha_verified': 32, 'native_map_rows': 700854,
        'report_native_group_field': dict(metadata_group),
        'group_mapping_action': 'Separate derived native-map join; source report unchanged',
        'fragment_and_TPM_totals_conserved_all_12': True,
        'original_origin_counts': dict(counts), 'original_lineage_counts': dict(lineages),
        'eligible_reference_taxids': len(taxids), 'other_lineage_with_cached_eggNOG_taxonomy': len(egg),
    }
    put(OUT / 'provenance/input_validation.json', checks)
    put(OUT / 'work/taxid_request_counts.json', dict(taxids.most_common()))
    print(json.dumps({k: v for k, v in checks.items() if k != 'source_bindings'}, indent=2))


if __name__ == '__main__':
    main()
