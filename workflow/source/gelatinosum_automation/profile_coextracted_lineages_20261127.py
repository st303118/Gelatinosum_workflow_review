"""Descriptive profiles and taxonomic cross-checks; no new DE or source changes."""
import collections
import csv
import gzip
import html
import json
import math
import os
import re
import sqlite3
import sys
from pathlib import Path

os.environ['MPLCONFIGDIR'] = '/private/tmp/gel_lineage_mplcache'
sys.path.insert(0, '/private/tmp/gel_lineage_plotdeps')
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from audit_coextracted_lineages_20261127 import BASE, OUT, REPORT, SAMPLES, sha, put, organism

plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 9, 'pdf.fonttype': 42, 'svg.fonttype': 'none', 'axes.spines.top': False, 'axes.spines.right': False})
csv.field_size_limit(64 * 1024**2)


def write_table(name, rows, cols=None):
    rows = list(rows)
    if cols is None:
        assert rows
        cols = list(rows[0])
    path = OUT / 'tables' / name
    op = gzip.open if name.endswith('.gz') else open
    with op(path, 'wt', newline='') as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter='\t', extrasaction='raise')
        w.writeheader()
        w.writerows(rows)


def broad(nodes):
    names = {n['name'] for n in nodes}
    for token, label in [('Rhodophyta', 'Rhodophyta'), ('Metazoa', 'animals'), ('Bacteria', 'bacteria'), ('Archaea', 'archaea'), ('Fungi', 'fungi'), ('Viridiplantae', 'green_plants'), ('Stramenopiles', 'stramenopiles'), ('Heterokonta', 'stramenopiles')]:
        if token in names:
            return label
    return 'other_eukaryotes' if 'Eukaryota' in names else 'unresolved'


def finer(nodes):
    names = {n['name'] for n in nodes}
    for token in ['Chironomidae', 'Diptera', 'Insecta', 'Arthropoda', 'Rotifera', 'Nematoda', 'Tardigrada', 'Platyhelminthes', 'Gastrotricha', 'Mollusca', 'Annelida', 'Cnidaria', 'Chordata',
                  'Bacillariophyta', 'Diatomea', 'Oomycota', 'Chrysophyceae', 'Phaeophyceae', 'Ciliophora', 'Amoebozoa', 'Kinetoplastea', 'Euglenida', 'Cercozoa',
                  'Ascomycota', 'Basidiomycota', 'Chytridiomycota', 'Mucoromycota', 'Chlorophyta', 'Streptophyta', 'Rhodophyta']:
        if token in names:
            return 'Bacillariophyta' if token == 'Diatomea' else token
    b = broad(nodes)
    return b + '_other_or_unresolved_reference'


def classify_taxids(tids, taxonomy):
    if not tids or any(str(t) not in taxonomy for t in tids):
        return 'reference_taxonomy_unavailable', 'unresolved', ''
    entries = [taxonomy[str(t)] for t in tids]
    fs = {finer(a['nodes']) for a in entries}
    bs = {broad(a['nodes']) for a in entries}
    return (next(iter(fs)) if len(fs) == 1 else 'mixed_reference_taxids',
            next(iter(bs)) if len(bs) == 1 else 'mixed', ';'.join(sorted({a['name'] for a in entries})))


def relation(target_ids, other_ids, taxonomy):
    """Compare reference ancestry without treating an ancestor as a conflict."""
    tf, tb, _ = classify_taxids(target_ids, taxonomy)
    of, ob, _ = classify_taxids(other_ids, taxonomy)
    if 'unavailable' in of or 'unavailable' in tf:
        return 'reference_taxonomy_unavailable'
    if tf == of:
        return 'same_reporting_group'
    target_names = set.intersection(*[{n['name'] for n in taxonomy[str(t)]['nodes']} for t in target_ids])
    other_names = set.intersection(*[{n['name'] for n in taxonomy[str(t)]['nodes']} for t in other_ids])
    if of in target_names:
        return 'other_reporting_group_is_ancestor'
    if tf in other_names:
        return 'other_reporting_group_is_descendant'
    if tb == ob and ('_other_or_unresolved_reference' in tf or '_other_or_unresolved_reference' in of):
        return 'only_broad_group_information'
    return 'different_reference_branch_not_proof_of_origin_conflict'


def fresh_stats():
    return {'n': 0, 'groups': set(), 'fragments': np.zeros(12), 'supported': 0,
            'support_groups': set(), 'sw_broad': 0, 'sw_fine': 0, 'egg_fine': 0,
            'egg_conflict': 0, 'sw_compatible': 0, 'egg_compatible': 0,
            'one_NR': 0, 'multiple_ORFs': 0, 'cap': 0, 'revision': 0,
            'global_eligible_mismatch': 0, 'coverage': [], 'span': [], 'length': [],
            'functions': set(), 'refs': collections.Counter(), 'DE': 0,
            'max_transcript': np.zeros(12), 'group_counts': {}, 'ref_mass': collections.Counter()}


def function_label(a):
    x = a['orthology_preferred_names'].split(';')[0]
    if not x:
        t = a['SwissProt_best_title']
        m = re.search(r'Full=([^;]+)', t)
        x = m.group(1) if m else ''
    if not x:
        x = a['orthology_descriptions'].split(';')[0]
    if re.search(r'hypothetical|uncharacterized|unknown|^-$', x, re.I):
        return ''
    return x


def add(st, a, d, values, supported, ref, q):
    g = a['native_assembly_group_not_validated_gene']
    st['n'] += 1; st['groups'].add(g); st['fragments'] += values
    if supported:
        st['supported'] += 1; st['support_groups'].add(g)
    for k in ['sw_broad', 'sw_fine', 'egg_fine', 'egg_conflict', 'sw_compatible', 'egg_compatible', 'one_NR', 'multiple_ORFs', 'cap', 'revision', 'global_eligible_mismatch']:
        st[k] += int(d[k])
    st['coverage'].append(d['nr_coverage']); st['span'].append(d['nr_span']); st['length'].append(int(a['length_nt']))
    fn = function_label(a)
    if fn:
        st['functions'].add(fn)
    st['refs'][ref] += 1
    st['ref_mass'][ref] += float(values.sum())
    st['DE'] += bool(d['existing_mixed_DE_contrasts'])
    st['max_transcript'] = np.maximum(st['max_transcript'], values)
    if g not in st['group_counts']:
        st['group_counts'][g] = values.copy()
    else:
        st['group_counts'][g] += values


def stats_row(name, st):
    vals = st['fragments']
    top = st['refs'].most_common(1)[0]
    mass = st['ref_mass'].most_common(1)[0]
    row = {'group': name, 'transcripts': st['n'], 'native_assembly_groups_not_validated_genes': len(st['groups']),
           'transcripts_count_ge10_in_ge4_libraries': st['supported'], 'native_groups_with_supported_transcript': len(st['support_groups']),
           'SwissProt_same_broad_lineage': st['sw_broad'], 'SwissProt_same_finer_reference_group': st['sw_fine'],
           'eggNOG_seed_same_finer_reference_group': st['egg_fine'], 'eggNOG_seed_best_reference_group_differs': st['egg_conflict'],
           'SwissProt_reference_group_compatible_at_same_or_broader_rank': st['sw_compatible'],
           'eggNOG_reference_group_compatible_at_same_or_broader_rank': st['egg_compatible'],
           'single_retained_NR_subject': st['one_NR'], 'NR_coverage_median': float(np.median(st['coverage'])),
           'NR_aligned_span_aa_median': float(np.median(st['span'])), 'transcript_length_nt_median': float(np.median(st['length'])),
           'multiple_ORFs': st['multiple_ORFs'], 'SwissProt_subject_cap_possible': st['cap'],
           'current_taxonomy_broad_revision_flags': st['revision'], 'global_vs_eligible_NR_accession_mismatch': st['global_eligible_mismatch'],
           'distinct_transferred_function_labels_not_validated_genes': len(st['functions']),
           'existing_full_assembly_DE_unique': st['DE'], 'most_frequent_NR_reference_label': top[0],
           'most_frequent_label_transcripts': top[1], 'top_label_by_pooled_estimated_fragments': mass[0],
           'reference_labels': len(st['refs'])}
    for i, s in enumerate(SAMPLES):
        row[s + '_estimated_fragments'] = float(vals[i])
    return row


def save_fig(fig, stem):
    for ext in ['pdf', 'svg', 'png']:
        fig.savefig(OUT / 'figures' / f'{stem}.{ext}', bbox_inches='tight', dpi=220)
    plt.close(fig)


def main():
    taxonomy = {}
    for name in ['reference_taxonomy', 'eggnog_seed_taxonomy', 'complete_eggnog_seed_taxonomy']:
        taxonomy.update(json.loads((OUT / 'provenance' / name / 'taxonomy.json').read_text()))
    oldde = BASE / 'data_for_gelatinosum_paper/manuscript_phycology_revision_v7_20261126/supplementary/Table_S20_other_lineage_reference_organisms.csv'
    with oldde.open() as f:
        previous_de = {r['transcript_id']: r['significant_contrasts'] for r in csv.DictReader(f)}
    assert len(previous_de) == 265
    total_source = json.loads((REPORT / 'results/summary.json').read_text())
    den = {x['sample']: x['assigned_estimated_fragments'] for x in total_source['quantification_checks']}
    conn = sqlite3.connect(OUT / 'work/audit.sqlite')
    bins = collections.defaultdict(fresh_stats); refs = collections.defaultdict(fresh_stats); broadst = collections.defaultdict(fresh_stats)
    rank_counts = collections.Counter()
    expression_by_condition = collections.defaultdict(collections.Counter)
    mapped = {}; audit_counts = collections.Counter(); sample_rows = []
    de_rows = []; top_functions = collections.defaultdict(list)
    target_foci = {'Clunio marinus', 'Polypedilum vanderplanki', 'Adineta steineri', 'Fragilaria crotonensis'}
    focus_rows = []
    outpath = OUT / 'tables/other_lineage_transcript_evidence_and_profiles.tsv.gz'
    with gzip.open(outpath, 'wt', newline='') as f:
        writer = None
        for q, g, raw, traw, eraw in conn.execute('SELECT q,grp,original,transfer,eggnog FROM transcript ORDER BY q'):
            a = json.loads(raw); tr = json.loads(traw); nr = tr['nr']; sw = tr['swissprot']; eb = nr['eligible_best']
            assert eb and nr['candidate'] == a['reported_lineage'] and nr['near_groups'] == [nr['candidate']] and nr['NR_window_sufficient']
            assert not nr['any_red_hit'] and not sw['any_red_hit']
            assert a['native_assembly_group_not_validated_gene'] == g and tr['length'] == int(a['length_nt'])
            fn, bn, eligible_name = classify_taxids(eb['taxids'], taxonomy)
            sb = sw['eligible_best']; sf, _, swiss_name = classify_taxids(sb['taxids'], taxonomy) if sb else ('', '', '')
            eggs = json.loads(eraw) if eraw else []
            eggbins = set()
            eggrelations = set()
            for r in eggs:
                tid = r[2].split('.')[0]
                if tid.isdigit():
                    efn, _, _ = classify_taxids([tid], taxonomy); eggbins.add(efn)
                    eggrelations.add(relation(eb['taxids'], [tid], taxonomy))
            swrelation = relation(eb['taxids'], sb['taxids'], taxonomy) if sb else 'no_eligible_SwissProt_reference'
            compatible = {'same_reporting_group', 'other_reporting_group_is_ancestor', 'other_reporting_group_is_descendant'}
            globalacc = a['NR_best_title'].split(' ', 1)[0]
            comparable = globalacc == eb['subject'] or globalacc.split('|')[-1] == eb['subject']
            vals = np.array([float(a[s + '_estimated_fragments']) for s in SAMPLES])
            supported = int(np.sum(vals >= 10)) >= 4
            for prefix, idx in [('L', slice(0, 4)), ('M', slice(4, 8)), ('H', slice(8, 12))]:
                if np.sum(vals[idx] >= 10) >= 3:expression_by_condition[fn][prefix + '_count_ge10_in_ge3_replicates'] += 1
            for rank in ['class', 'subclass', 'order', 'family', 'subfamily', 'genus']:
                names_per_id = [{node['name'] for node in taxonomy[str(t)]['nodes'] if node['rank'] == rank} for t in eb['taxids']]
                common = set.intersection(*names_per_id)
                name = next(iter(common)) if len(common) == 1 else '(rank unavailable or mixed reference taxids)'
                rank_counts[(fn, rank, name)] += 1
            ref = a['NR_reference_organism'] or '(unparsed reference title)'
            d = {'sw_broad': sw['candidate'] == a['reported_lineage'],
                 'sw_fine': sw['candidate'] == a['reported_lineage'] and sf == fn,
                 'egg_fine': fn in eggbins, 'egg_conflict': any(e != fn for e in eggbins),
                 'sw_compatible': sw['candidate'] == a['reported_lineage'] and swrelation in compatible,
                 'egg_compatible': bool(compatible & eggrelations),
                 'one_NR': nr['subjects'] == 1, 'multiple_ORFs': int(a['ORF_count']) > 1,
                 'cap': sw['subject_cap_possible'], 'revision': bn != a['reported_lineage'],
                 'global_eligible_mismatch': not comparable, 'nr_coverage': eb['coverage'], 'nr_span': eb['span'],
                 'existing_mixed_DE_contrasts': previous_de.get(q, '')}
            audit_counts['total'] += 1
            for key in ['sw_broad', 'sw_fine', 'egg_fine', 'egg_conflict', 'sw_compatible', 'egg_compatible', 'one_NR', 'revision', 'global_eligible_mismatch']:
                audit_counts[key] += int(d[key])
            mapped[q] = (fn, ref)
            extras = {
                'audit_reference_group': fn, 'eligible_NR_reference_organism': eligible_name,
                'eligible_NR_subject': eb['subject'], 'eligible_NR_taxids': ';'.join(map(str, eb['taxids'])),
                'eligible_NR_query_coverage': eb['coverage'], 'eligible_NR_aligned_span_aa': eb['span'],
                'eligible_NR_bits': eb['bits'], 'eligible_NR_evalue': eb['evalue'],
                'NR_near_best_broad_groups': ';'.join(nr['near_groups']), 'NR_retained_subjects': nr['subjects'],
                'NR_window_sufficient': nr['NR_window_sufficient'],
                'NR_percent_identity': '', 'NR_percent_identity_status': 'not_retained_in_local_transfer_summary',
                'global_title_matches_eligible_NR_subject': comparable,
                'SwissProt_eligible_reference_organism': swiss_name, 'SwissProt_eligible_reference_group': sf,
                'SwissProt_near_best_broad_groups': ';'.join(sw['near_groups']),
                'SwissProt_broad_agreement': d['sw_broad'], 'SwissProt_finer_group_agreement': d['sw_fine'],
                'SwissProt_reference_ancestry_relation': swrelation,
                'SwissProt_compatible_reference_group': d['sw_compatible'],
                'SwissProt_subject_cap_possible': d['cap'], 'eggNOG_seed_reference_groups': ';'.join(sorted(eggbins)),
                'eggNOG_same_finer_group': d['egg_fine'], 'eggNOG_best_reference_group_differs': d['egg_conflict'],
                'eggNOG_reference_ancestry_relations': ';'.join(sorted(eggrelations)),
                'eggNOG_compatible_reference_group': d['egg_compatible'],
                'current_taxonomy_broad_revision_flag': d['revision'],
                'diagnostic_expression_support_ge10_in_ge4': supported,
                'existing_full_assembly_DE_contrasts': d['existing_mixed_DE_contrasts'],
                'reference_assignment_scope': 'putative_reference_group_not_confirmed_species_or_physical_association',
            }
            row = dict(a, **extras)
            if writer is None:
                writer = csv.DictWriter(f, fieldnames=list(row), delimiter='\t'); writer.writeheader()
            writer.writerow(row)
            for st in [bins[fn], refs[ref], broadst[a['reported_lineage']]]:
                add(st, a, d, vals, supported, ref, q)
            if ref in target_foci or d['existing_mixed_DE_contrasts']:
                compact = {k: row[k] for k in ['transcript_id', 'native_assembly_group_not_validated_gene', 'reported_lineage', 'audit_reference_group', 'NR_reference_organism', 'SwissProt_reference_organism', 'orthology_preferred_names', 'NR_best_title', 'original_audit_flags', 'additional_source_conflict_flags', 'integration_review_flags', 'existing_full_assembly_DE_contrasts']}
                compact.update({s + '_estimated_fragments': float(vals[i]) for i, s in enumerate(SAMPLES)})
                if d['existing_mixed_DE_contrasts']: de_rows.append(compact)
                if ref in target_foci: focus_rows.append(compact)
            if function_label(a):
                top_functions[fn].append({'transcript_id': q, 'native_group_not_validated_gene': g,
                    'reference_group': fn, 'NR_reference_organism': ref, 'function_label': function_label(a),
                    'NR_best_title': a['NR_best_title'], 'SwissProt_best_title': a['SwissProt_best_title'],
                    'GO_terms': a['GO_terms'], 'KEGG_KO': a['KEGG_KO'],
                    'original_audit_flags': a['original_audit_flags'], 'integration_review_flags': a['integration_review_flags'],
                    'pooled_estimated_fragments': float(vals.sum()), 'existing_DE_contrasts': previous_de.get(q, '')})
    assert set(previous_de) <= set(mapped) and len(de_rows) == 265
    assert sum(st['n'] for st in bins.values()) == 138837
    # Check descriptive group membership redundancy without merging or refitting transcripts.
    groupbins = collections.defaultdict(set)
    for b, st in bins.items():
        for g in st['groups']: groupbins[g].add(b)
    crossgroups = {g: sorted(v) for g, v in groupbins.items() if len(v) > 1}
    put(OUT / 'provenance/native_groups_spanning_reference_bins.json', crossgroups)
    for b, st in bins.items():
        st['cross_groups'] = len(st['groups'] & set(crossgroups))
    binrows = [stats_row(b, st) for b, st in sorted(bins.items(), key=lambda kv: -kv[1]['n'])]
    for r in binrows:
        st = bins[r['group']]
        r['native_groups_spanning_reference_bins'] = st['cross_groups']
        for prefix in ['H', 'M', 'L']:
            k = prefix + '_count_ge10_in_ge3_replicates'
            r[k] = expression_by_condition[r['group']][k]
        r['readiness'] = 'descriptive_profile_only_pending_finer_taxonomic_review'
        if r['group'] in ['Chironomidae', 'Rotifera', 'Bacillariophyta']:
            r['readiness'] = 'priority_candidate_for_secondary_DE_after_finer_assignment_audit'
        elif r['group'].startswith(('bacteria', 'archaea')):
            r['readiness'] = 'defer_DE_reference_specificity_and_polyA_capture_limitations'
    write_table('candidate_reference_group_summary.tsv', binrows)
    write_table('hierarchical_reference_rank_breakdown.tsv', [
        {'audit_reference_group': key[0], 'reference_taxonomic_rank': key[1], 'reference_taxon': key[2], 'transcripts': n,
         'scope': 'Eligible_NR_best_reference_ancestry_not_near_best_LCA_or_confirmed_sample_taxon'}
        for key, n in sorted(rank_counts.items(), key=lambda kv: (kv[0][0], kv[0][1], -kv[1]))])
    refrows = [stats_row(b, st) for b, st in sorted(refs.items(), key=lambda kv: -kv[1]['n'])]
    for i, r in enumerate(refrows, 1):r['rank_by_transcripts'] = i
    write_table('ranked_NR_reference_matches_all_other_lineage.tsv', refrows)
    write_table('broad_lineage_summary.tsv', [stats_row(b, st) for b, st in sorted(broadst.items(), key=lambda kv: -kv[1]['n'])])
    write_table('existing_other_lineage_DE_taxonomic_audit.tsv', de_rows)
    write_table('four_requested_reference_match_transcripts.tsv.gz', focus_rows)
    write_table('representative_function_annotations_by_reference_group.tsv', [r for b, rr in top_functions.items() for r in sorted(rr, key=lambda a: -a['pooled_estimated_fragments'])[:30]])
    for dimension, sts in [('reference_group', bins), ('broad_lineage', broadst), ('NR_reference_label', refs)]:
        for key, st in sts.items():
            maxgroup = np.max(np.array(list(st['group_counts'].values())), axis=0)
            for j, s in enumerate(SAMPLES):
                val = float(st['fragments'][j])
                sample_rows.append({'dimension': dimension, 'reference_group_or_label': key, 'library': s,
                    'condition': {'H': 'high', 'M': 'medium', 'L': 'low'}[s[0]],
                    'estimated_fragments': val, 'all_reference_assigned_estimated_fragments': den[s],
                    'fraction_of_all_assigned_estimated_fragments': val / den[s],
                    'fragments_per_million_all_assigned': val / den[s] * 1e6,
                    'largest_transcript_fraction_within_group': float(st['max_transcript'][j]) / val if val else '',
                    'largest_native_assembly_group_fraction_within_group': float(maxgroup[j]) / val if val else '',
                    'group_fragment_ge100_diagnostic': val >= 100,
                    'interpretation': 'Relative_RNA_signal_not_organism_abundance_or_cell_count'})
    write_table('all_library_reference_profiles.tsv.gz', sample_rows)
    write_table('candidate_group_library_profiles.tsv', [r for r in sample_rows if r['dimension'] == 'reference_group'])
    # Retain an assembly-wide overview including unresolved and Rhodophyta-hit records.
    # No additional origin assignments or changes to the focal resource are made.
    overview = collections.Counter(); overviewgrp = collections.defaultdict(set)
    with gzip.open(REPORT / 'results/all_transcripts_report.tsv.gz', 'rt') as f:
        for a in csv.DictReader(f, delimiter='\t'):
            ref = organism(a['NR_best_title'], 'nr') if a['NR_best_title'] else '(no NR best title)'
            if not ref:ref = '(unparsed reference title)'
            oc = 'Rhodophyta_hit' if a['origin_class'].startswith('red_algal_') else a['origin_class']
            key = oc, ref
            overview[key] += 1
            overviewgrp[key].add(a['transcript_id'].rsplit('_i', 1)[0])
    write_table('reference_hit_overview_all_original_origin_classes.tsv', [
        {'original_origin_class': k[0], 'NR_reference_organism': k[1], 'transcripts': n,
         'native_assembly_groups_not_validated_genes': len(overviewgrp[k]),
         'interpretation': 'Reference_match_only_original_origin_class_unchanged'}
        for k, n in sorted(overview.items(), key=lambda kv: (kv[0][0], -kv[1]))])
    assert sum(overview.values()) == 700854
    # Numerical conservation against the independently compiled historical reporting totals.
    oldcounts = list(csv.DictReader((REPORT / 'results/class_representation_by_library.tsv').open(), delimiter='\t'))
    old = {(r['library'], r['class']): float(r['estimated_fragments']) for r in oldcounts if r['dimension'] == 'lineage'}
    maxdiff = 0.
    for b, st in broadst.items():
        for j, s in enumerate(SAMPLES):
            diff = abs(float(st['fragments'][j]) - old[s, b]); maxdiff = max(maxdiff, diff)
            assert diff < .02
    summary = {'status': 'passed', 'other_lineage_transcripts': 138837,
        'distinct_native_groups_not_validated_genes': len(groupbins), 'finer_reference_groups': len(bins),
        'all_assembly_reference_overview_rows': sum(overview.values()), 'existing_other_lineage_DE_reused': 265,
        'source_agreement_diagnostics': dict(audit_counts), 'native_groups_spanning_reference_bins': len(crossgroups),
        'max_fragment_conservation_error': maxdiff, 'libraries': SAMPLES,
        'top_reference_matches': [{k: r[k] for k in ['group', 'transcripts', 'native_assembly_groups_not_validated_genes', 'existing_full_assembly_DE_unique']} for r in refrows[:15]],
        'candidate_groups': [{k: r[k] for k in ['group', 'transcripts', 'native_assembly_groups_not_validated_genes', 'transcripts_count_ge10_in_ge4_libraries', 'SwissProt_same_finer_reference_group', 'eggNOG_seed_same_finer_reference_group', 'existing_full_assembly_DE_unique', 'readiness']} for r in binrows],
        'new_DE_tests': 0, 'new_sequence_searches': 0, 'new_quantifications': 0,
        'complete_original_eggNOG_evidence_used': True,
        'original_manuscript_or_Rhodophyta_analysis_opened_or_modified': False,
        'limitations': ['Identity values and fine-rank near-best hit membership are not retained in the local transfer summary.',
            'Current taxonomy annotates reference ancestry, not sample organism identity.',
            'Fine reference bins may contain multiple organisms; fragment mass is relative RNA signal.',
            'Homology databases share underlying evidence; agreement is not independent validation.',
            'Poly(A) enrichment prevents quantitative reconstruction of the complete environmental community.']}
    put(OUT / 'provenance/profile_validation.json', summary)
    make_figures(bins, broadst, refrows, den)
    print(json.dumps({'top_reference_matches': summary['top_reference_matches'][:8], 'candidate_groups': [r for r in summary['candidate_groups'] if r['transcripts'] >= 1000], 'audit': dict(audit_counts)}, indent=2))


def make_figures(bins, broadst, refrows, den):
    colors = {'animals': '#3974a8', 'bacteria': '#d18b36', 'other_eukaryotes': '#8672aa', 'stramenopiles': '#59a085', 'fungi': '#af6d8c', 'archaea': '#8c8c8c', 'green_plants': '#879b40'}
    fig, ax = plt.subplots(1, 2, figsize=(12.4, 6), gridspec_kw={'width_ratios': [1, 1.4]})
    items = sorted(broadst, key=lambda b: broadst[b]['n'])
    ax[0].barh([b.replace('_', ' ') for b in items], [broadst[b]['n'] for b in items], color=[colors[b] for b in items])
    ax[0].set_xlabel('Assembled transcripts'); ax[0].set_title('A  Existing other-lineage support', loc='left')
    for i, b in enumerate(items):ax[0].text(broadst[b]['n'] + 700, i, f"{broadst[b]['n']:,}", va='center', fontsize=8)
    ax[0].set_xlim(0, 102000)
    top = refrows[:12][::-1]
    labels = []
    for r in top:
        name = r['group']
        if ' sp. ' in name:
            genus, suffix = name.split(' sp. ', 1)
            name = '$\\it{' + genus + '}$ sp. ' + suffix
        elif len(name.split()) == 2:
            name = '$\\it{' + name.replace(' ', '\\ ') + '}$'
        labels.append(name)
    ax[1].barh(labels, [r['transcripts'] for r in top], color='#597c9c', label='Transcripts')
    ax[1].scatter([r['native_assembly_groups_not_validated_genes'] for r in top], range(len(top)), color='#2c343b', s=17, label='Native assembly groups')
    ax[1].set_xlabel('Reference-matched transcripts / assembly groups')
    ax[1].set_title('B  Most frequent best NR reference labels', loc='left')
    ax[1].legend(frameon=False, loc='lower right', fontsize=8)
    fig.suptitle('Co-extracted other-lineage RNA: reference support across the assembly', fontsize=12, y=1.01)
    fig.text(.01, -.03, 'Reference names indicate sequence similarity, not verified species presence. Assembly groups are not validated genes.', fontsize=8)
    fig.tight_layout(w_pad=3.5)
    save_fig(fig, 'Figure_A1_other_lineage_reference_support')
    topbins = sorted(bins, key=lambda b: -bins[b]['n'])[:16]
    mat = np.array([[bins[b]['fragments'][j] / den[s] * 1e6 for j, s in enumerate(SAMPLES)] for b in topbins])
    fig, ax = plt.subplots(figsize=(10.5, 7.3))
    image = ax.imshow(np.log10(mat + 1), aspect='auto', cmap='viridis', vmin=0)
    ax.set_yticks(range(len(topbins)), [b.replace('_other_or_unresolved_reference', ' (other/unresolved reference)').replace('_', ' ') for b in topbins])
    ax.set_xticks(range(12), SAMPLES); ax.set_xlabel('Original library labels')
    for x in [3.5, 7.5]:ax.axvline(x, color='white', lw=1.5)
    fig.colorbar(image, ax=ax, label='log10(estimated fragments per million assigned + 1)', shrink=.75)
    ax.set_title('Descriptive RNA profiles of putative reference groups', pad=12)
    fig.text(.01, .01, 'Joint full-reference quantifications reused. Values describe relative RNA signal; they are not organism abundance or DE tests.', fontsize=8)
    fig.tight_layout(rect=[0, .035, 1, 1])
    save_fig(fig, 'Figure_A2_twelve_library_reference_profiles')
    wanted = ['Chironomidae', 'Rotifera', 'Bacillariophyta']
    fig, ax = plt.subplots(1, 2, figsize=(11.5, 4.8), gridspec_kw={'width_ratios': [1, 1.4]})
    x = np.arange(len(wanted)); width = .25
    for j, (key, label, color) in enumerate([('n', 'All transcripts', '#597c9c'), ('supported', 'Count ≥10 in ≥4 libraries', '#639b7c'), ('sw_compatible', 'Swiss-Prot compatible reference group', '#d29a4b')]):
        ax[0].bar(x + (j - 1)*width, [bins[b][key] for b in wanted], width, label=label, color=color)
    ax[0].set_xticks(x, wanted, rotation=15);ax[0].set_ylabel('Transcripts');ax[0].legend(frameon=False, fontsize=7)
    ax[0].set_title('A  Support and expression diagnostics', loc='left')
    for b, color in zip(wanted, ['#597c9c', '#a16d9b', '#4f9b7f']):
        y = [bins[b]['fragments'][j] / den[s] * 100 for j, s in enumerate(SAMPLES)]
        ax[1].plot(range(12), y, 'o', color=color, label=b, ms=4)
    for x in [3.5, 7.5]:ax[1].axvline(x, color='#cccccc', lw=.8, ls=':')
    ax[1].set_xticks(range(12), SAMPLES);ax[1].set_ylabel('Percentage of all assigned estimated fragments')
    ax[1].legend(frameon=False, fontsize=8);ax[1].set_title('B  Relative RNA signal per library', loc='left')
    fig.text(.01, -.02, 'Finer near-best taxonomic ambiguity must be checked before within-group DE. Database agreement is not independent species validation.', fontsize=8)
    fig.tight_layout(w_pad=2.5)
    save_fig(fig, 'Figure_A3_candidate_group_diagnostics')


if __name__ == '__main__':
    main()
