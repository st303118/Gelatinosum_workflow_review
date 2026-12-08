"""Use all original eggNOG batches, not the earlier partial export cache."""
import collections
import csv
import hashlib
import io
import json
import sqlite3
import tarfile
from pathlib import Path
from audit_coextracted_lineages_20261127 import BASE, OUT, sha, put

csv.field_size_limit(64 * 1024**2)
CACHE = BASE / 'gelatinosum_automation/monitoring/additional_red_candidates_20261123'


def main():
    conn = sqlite3.connect(OUT / 'work/audit.sqlite')
    expected_count = {q: int(json.loads(a)['orthology_record_count']) for q, a in conn.execute('select q,original from transcript')}
    protein_map = CACHE / 'protein_transcript_map.tsv'
    assert sha(protein_map) == '23a232ae79d0d8424fccd3fe0c505a18fb185e888afa7a0400f640e44b90e2b7'
    with protein_map.open() as f:
        pairs = list(csv.DictReader(f, delimiter='\t'))
    mp = {r['protein_id']: r['transcript_id'] for r in pairs}
    assert len(pairs) == len(mp) == 188508
    inventory = (CACHE / 'remote_inventory.txt').read_text().splitlines()
    integration = json.loads(next(line[11:] for line in inventory if line.startswith('completion ')))
    receipt_bindings = {r['path']: r['sha256'] for r in integration['inputs']}
    all_proteins = set(); evidence = collections.defaultdict(list); members = []
    with tarfile.open(CACHE / 'eggnog_original_outputs.tar') as tar:
        for task in range(32):
            prefix = f'stages/eggnog/task_{task:02d}/'
            raw = tar.extractfile(prefix + 'completion.json').read(); rc = json.loads(raw)
            remote = '/scratch/stiwar30/Gelatinosum_RNASeq_fresh_20261028/runs/functional_annotation_fr_native_02_recovery_20261109/' + prefix + 'completion.json'
            assert hashlib.sha256(raw).hexdigest() == receipt_bindings[remote] and rc['status'] == 'passed'
            raw = tar.extractfile(prefix + 'eggnog.emapper.annotations').read()
            assert hashlib.sha256(raw).hexdigest() == rc['outputs']['result']['sha256']
            members.append(rc['outputs']['result'])
            header = None
            for line in io.StringIO(raw.decode()):
                if line.startswith('#query\t'):header = line.lstrip('#').rstrip('\n').split('\t')
                if not line.strip() or line.startswith('#'):continue
                fields = line.rstrip('\n').split('\t')
                assert header and len(header) == len(fields)
                r = dict(zip(header, fields)); pid = r['query']
                assert pid in mp and pid not in all_proteins
                all_proteins.add(pid); q = mp[pid]
                if q in expected_count:
                    evidence[q].append([pid, q, r['seed_ortholog'], r['eggNOG_OGs'], r['max_annot_lvl'], r['evalue'], r['score']])
    assert len(all_proteins) == 117204
    assert all(len(evidence[q]) == n for q, n in expected_count.items())
    conn.execute('UPDATE transcript SET eggnog=NULL')
    for q, records in evidence.items():
        if records:conn.execute('UPDATE transcript SET eggnog=? WHERE q=?', (json.dumps(records), q))
    conn.commit(); conn.close()
    taxonomy = {}
    for name in ['reference_taxonomy', 'eggnog_seed_taxonomy']:
        taxonomy.update(json.loads((OUT / 'provenance' / name / 'taxonomy.json').read_text()))
    taxids = collections.Counter(r[2].split('.')[0] for rr in evidence.values() for r in rr)
    missing = {tid: n for tid, n in taxids.items() if tid.isdigit() and tid not in taxonomy}
    put(OUT / 'work/complete_egg_seed_taxids_missing.json', missing)
    proof = {'status': 'passed', 'all_32_annotation_members_sha_verified': True, 'original_protein_map_rows': 188508,
             'all_original_eggNOG_protein_rows': 117204, 'other_lineage_transcripts_with_eggNOG': sum(bool(v) for v in evidence.values()),
             'other_lineage_eggNOG_protein_rows': sum(map(len, evidence.values())),
             'every_other_lineage_orthology_record_count_matches_frozen_report': True,
             'previous_cache_scope': '58000-record partial export; replaced for this audit by complete original batches',
             'source_members': members, 'protein_map': {'path': str(protein_map), 'sha256': sha(protein_map)},
             'source_archive': {'path': str(CACHE / 'eggnog_original_outputs.tar'), 'sha256': sha(CACHE / 'eggnog_original_outputs.tar')},
             'additional_seed_taxids_needed': len(missing)}
    put(OUT / 'provenance/complete_eggNOG_evidence_validation.json', proof)
    print(json.dumps({k:v for k,v in proof.items() if k not in ['source_members','protein_map','source_archive']}, indent=2))


if __name__ == '__main__':main()
