"""Deterministic re-tabulation of existing annotations, DE and expression profiles.

Rules select review candidates, not validated molecular functions or genes.
No source output is changed and no scientific model is fitted.
"""
from pathlib import Path
import collections, csv, functools, gzip, hashlib, io, json, math, re, tarfile

O = Path(__file__).resolve().parents[1]
P = O.parents[1]
ROOT = P.parent
F = P / 'functional_followup_v1_20261124'
C = ROOT / 'gelatinosum_automation/monitoring/additional_red_candidates_20261123'
REPORT = P / 'reporting_20261123/results/all_transcripts_report.tsv.gz'
MATRIX = P / 'reporting_20261123/count_vst_pca_20261123/raw/results'
CONTRASTS = ['H_vs_M', 'L_vs_M', 'H_vs_L']
SAMPLES = ['L2', 'L3', 'L7', 'L8', 'M2', 'M6', 'M7', 'M8', 'H1', 'H2', 'H7', 'H8']
SOURCES = {}


def sha(p):
    h = hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda: f.read(2**20), b''): h.update(b)
    return h.hexdigest()


def bind(p):
    p = Path(p); SOURCES[str(p.relative_to(ROOT))] = sha(p)
    return p


def rows(p):
    with (gzip.open(p, 'rt') if str(p).endswith('.gz') else open(p)) as f:
        yield from csv.DictReader(f, delimiter='\t')


def write(p, data, fields=None):
    data = iter(data)
    first = next(data, None)
    if fields is None:
        assert first is not None, p
        fields = list(first)
    with (gzip.open(O / p, 'wt') if str(p).endswith('.gz') else (O / p).open('w', newline='')) as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter='\t' if '.tsv' in str(p) else ',')
        w.writeheader()
        if first is not None: w.writerow(first)
        w.writerows(data)


def ontology():
    terms = {}; cur = None
    for line in gzip.open(bind(F / 'references/go-basic.obo.gz'), 'rt'):
        if line.startswith('['):
            if cur and 'id' in cur: terms[cur['id']] = cur
            cur = {'parents': [], 'alt': [], 'replaced': []} if line.strip() == '[Term]' else None
        elif cur is not None and ': ' in line:
            k, v = line.rstrip().split(': ', 1)
            if k in ['id', 'name', 'namespace', 'is_obsolete']: cur[k] = v
            elif k == 'is_a': cur['parents'].append(v.split()[0])
            elif k == 'relationship' and v.startswith('part_of '): cur['parents'].append(v.split()[1])
            elif k == 'alt_id': cur['alt'].append(v)
            elif k == 'replaced_by': cur['replaced'].append(v)
    if cur and 'id' in cur: terms[cur['id']] = cur
    aliases = {a: k for k, v in terms.items() for a in v['alt']}

    @functools.lru_cache(None)
    def resolve(x):
        x = aliases.get(x, x)
        if x not in terms: return None
        t = terms[x]
        if t.get('is_obsolete') == 'true':
            return resolve(t['replaced'][0]) if len(t['replaced']) == 1 else None
        return x

    @functools.lru_cache(None)
    def ancestors(x):
        out = {x}
        for p in terms[x]['parents']:
            p = resolve(p)
            if p and terms[p]['namespace'] == terms[x]['namespace']: out.update(ancestors(p))
        return frozenset(out)
    return terms, resolve, ancestors


# GO roots below are checked against the names in the frozen source, not recalled
# accessions. Membership in descendants is supplied by the existing same-namespace
# is_a/part_of closure. Broad roots remain descriptive functional categories.
THEMES = {
 'photosystems_electron_transport': {
  'go_names': ['photosynthesis', 'photosystem I', 'photosystem II', 'photosynthetic electron transport chain'],
  'paths': ['00195'],
  'pattern': r'\b(?:photosystem(?:\s+[12iv]+)?|photosynthetic reaction cent(?:er|re)|oxygen[- ]evolving (?:enhancer|complex)|cytochrome b6[- /]f|plastocyanin)\b|\b(?:psa[abcdefghijklmnpox]|psb[abcdefghijklmnopqrstuvwyz])\b',
  'caution': 'Photosynthesis GO/map membership may include shared electron-transfer proteins and regulators; it does not identify a specific photosystem subunit.'},
 'antenna_light_harvesting': {
  'go_names': ['photosynthesis, light harvesting', 'chlorophyll binding'], 'paths': ['00196'],
  'pattern': r'\b(?:light[- ]harvesting|chlorophyll[- ](?:a[- /]b|binding)|chlorophyll a[- ]b binding|high[- ]light[- ]inducible|early light[- ]inducible|light[- ]harvesting chlorophyll)\b|\b(?:hli[abcd]|lhc[abcfprx][a-z0-9]*|scp[abcd])\b',
  'caution': 'A chlorophyll-binding/high-light family label does not by itself establish a canonical antenna subunit or its physiological role.'},
 'phycobiliproteins_phycobilisome': {
  'go_names': ['phycobilisome'], 'paths': [],
  'pattern': r'\b(?:phycobil(?:i(?:protein|some|n)|iprotein)|phycoerythrin|phycocyanin|allophycocyanin|phycoerythrocyanin)\b|\b(?:cpc[abcefg]|apc[abcdef]|cpe[abcefrstyz]|rpc[ab]|rpe[ab])\b',
  'caution': 'Includes assembly/linker/bilin-related annotations; homologous labels are not an old-to-new cpcB sequence crosswalk.'},
 'chlorophyll_tetrapyrrole_pigments': {
  'go_names': ['chlorophyll metabolic process', 'tetrapyrrole biosynthetic process', 'porphyrin-containing compound metabolic process'], 'paths': ['00860'],
  'pattern': r'\b(?:chlorophyll(?:ide)?|protochlorophyllide|protoporphyrin|magnesium[- ]chelatase|magnesium chelatase|Mg[- ]chelatase|tetrapyrrole|porphobilinogen|uroporphyrinogen|coproporphyrinogen|biliverdin|phytochromobilin|phycocyanobilin|phycoerythrobilin|heme oxygenase|haem oxygenase|aminolevulin(?:ate|ic))\b|\bchl[abdefghilmnp]\b',
  'caution': 'Porphyrin/tetrapyrrole map memberships include heme and other functions; a shared map is not specific evidence of chlorophyll synthesis.'},
 'carotenoid_pigments': {
  'go_names': ['carotenoid metabolic process'], 'paths': ['00906'],
  'pattern': r'\b(?:carotenoid|carotene|phytoene|phytofluene|lycopene|zeaxanthin|violaxanthin|xanthophyll|lutein|beta[- ]carotene|epsilon[- ]carotene)\b|\bcrt[abehilopqruwyz]\b',
  'caution': 'Biosynthesis and cleavage/catabolism annotations are retained together; multi-KO transfers can be ambiguous.'},
 'carbon_fixation_photorespiration': {
  'go_names': ['carbon fixation', 'photorespiration', 'oxidative photosynthetic carbon pathway'], 'paths': ['00710', '00720'],
  'pattern': r'\b(?:ribulose[- ,0-9]*bisphosphate carboxylase|RuBisCO|RuBisCo|rubisco|ribulose[- ]bisphosphate|phosphoribulokinase|Calvin(?:[- ]Benson)?|photorespirat\w*|carbon fixation|phosphoglycolate phosphatase)\b|\b(?:rbc[ls]|prk)\b',
  'caution': 'Carbon-fixation maps contain central-carbon enzymes shared with other pathways; GO/KO evidence does not establish plastid localization or flux.'},
 'carbohydrate_central_carbon': {
  'go_names': ['carbohydrate metabolic process', 'glycolytic process', 'gluconeogenesis', 'pentose-phosphate shunt'],
  'paths': ['00010', '00030', '00040', '00051', '00052', '00500', '00520', '00620', '00630', '00640', '00650', '00660'],
  'pattern': r'\b(?:glycoly\w*|gluconeogen\w*|pentose[- ]phosphate|starch|sucrose|trehalose|floridean|glyceraldehyde[- ]3[- ]phosphate dehydrogenase|GAPDH|aldolase|enolase|phosphoglycerate|phosphofructokinase|pyruvate kinase|transketolase|transaldolase|glucose[- ]6[- ]phosphate|fructose[- ](?:1,6[- ])?bisphosphatase|glycosyltransferase|glucan|galactan|galactosyltransferase)\b',
  'caution': 'Broad central-carbon/carbohydrate category includes biosynthesis and degradation; direction does not imply net carbon flux.'},
 'respiration_energy_ATP': {
  'go_names': ['oxidative phosphorylation', 'cellular respiration', 'aerobic respiration', 'ATP synthesis coupled proton transport', 'tricarboxylic acid cycle'],
  'paths': ['00190', '00020'],
  'pattern': r'\b(?:ATP synthase|ATP[- ]synthetase|NADH[- ](?:ubiquinone|dehydrogenase)|NADH ubiquinone|cytochrome[- ]c oxidase|cytochrome c oxidase|cytochrome[- ]bc1|cytochrome b[- ]c1|succinate dehydrogenase|ubiquinol[- ]cytochrome|respiratory (?:chain|complex)|mitochondrial (?:complex|electron transport)|citrate synthase|aconitase|isocitrate dehydrogenase|oxoglutarate dehydrogenase|fumarase|fumarate hydratase|malate dehydrogenase)\b|\b(?:NDUF[A-Z0-9]*|COX[123456789][A-Z0-9]*)\b',
  'caution': 'ATP synthase and respiratory-map annotations can be shared with photosynthetic or other ATPase functions; organelle location is not inferred.'},
 'redox_oxidative_stress': {
  'go_names': ['cell redox homeostasis', 'response to oxidative stress', 'glutathione metabolic process', 'antioxidant activity'],
  'paths': ['00480'],
  'pattern': r'\b(?:thioredoxin|glutaredoxin|peroxiredoxin|peroxidase|catalase|superoxide dismutase|glutathione|ascorbate|ferredoxin|flavodoxin|oxidative stress|redox|methionine sulfoxide reductase)\b',
  'caution': 'Redox proteins have diverse substrates and compartments; presence or differential abundance is not evidence of oxidative damage.'},
 'protein_maintenance': {
  'go_names': ['protein folding', 'protein maturation', 'protein ubiquitination', 'proteasome-mediated ubiquitin-dependent protein catabolic process', 'endoplasmic reticulum unfolded protein response'],
  'paths': ['04141', '03050', '04120', '04122'],
  'pattern': r'\b(?:heat[- ]shock|heatshock|HSP\d+[A-Z0-9]*|chaperon(?:e|in)|Dna[JK]|GroE[LS]|calnexin|calreticulin|protein disulfide[- ]isomerase|peptidyl[- ]prolyl|cyclophilin|FKBP\d*|ubiquitin|proteasom\w*|unfolded protein|protein folding|protein maturation|ER[- ]associated degradation|endoplasmic reticulum)\b',
  'caution': 'Protein folding, turnover and ER categories overlap; these are conserved-function assignments and do not establish a heat-stress mechanism.'},
 'translation_ribosome': {
  'go_names': ['translation', 'ribosome biogenesis', 'ribosome'], 'paths': ['03010', '03008', '00970'],
  'pattern': r'\b(?:ribosom(?:al|e)|translation(?:al)? (?:initiation|elongation|termination)|elongation factor|initiation factor|aminoacyl[- ]tRNA|tRNA synthetase|peptide release factor)\b|\b(?:eIF[0-9][A-Z0-9]*|EF[- ]?[12][A-Z0-9]*)\b',
  'caution': 'Ribosomal and elongation-factor families may have repeated transcript fragments and pleiotropic GO transfers; counts are transcripts, not independent genes.'},
 'RNA_processing_turnover': {
  'go_names': ['RNA processing', 'RNA splicing', 'RNA catabolic process', 'RNA transport', 'RNA modification'],
  'paths': ['03040', '03018', '03013', '03015'],
  'pattern': r'\b(?:spliceosom\w*|splicing|RNA helicase|RNA[- ]binding|ribonucleoprotein|ribonuclease|exosome (?:complex|component)|RNA (?:processing|modification|methyl|transport|degrad|decay)|mRNA (?:processing|surveillance|export|decay)|polyadenylat\w*|deadenylat\w*|pseudourid(?:ine|ylat)\w*)\b|\b(?:EXOSC\d+|RRP\d+|LSM\d+|SMN\d*)\b',
  'caution': 'RNA-associated labels span synthesis, processing, transport and turnover; broad membership does not identify which process changed.'},
 'light_sensing_photoprotection': {
  'go_names': ['response to light stimulus', 'photoprotection', 'photoreceptor activity'], 'paths': [],
  'pattern': r'\b(?:phytochrome|cryptochrome|phototropin|rhodopsin|photolyase|photoreceptor|photoprotection|photoprotective|photoinhibition|non[- ]photochemical quenching|orange carotenoid protein|high[- ]light[- ]inducible|early light[- ]inducible)\b|\b(?:hli[abcd]|UVR8|PsbS|ELIP[0-9]*)\b',
  'caution': 'Candidate sensing/protection families require function-specific review; light-dependent expression does not establish their physiological role.'},
}

META = ['transcript_id', 'length_nt', 'origin_class', 'reported_lineage', 'conservative_red_algal_member', 'inclusive_red_algal_member', 'functional_status', 'integration_evidence_class', 'compartment_evidence', 'original_strict_tier', 'NR_candidate', 'SwissProt_candidate', 'candidate_sources', 'original_reason_codes', 'original_audit_flags', 'additional_source_conflict_flags', 'integration_review_flags', 'ORF_count', 'NR_subject_count', 'SwissProt_subject_count', 'domain_match_count', 'orthology_record_count', 'NR_best_title', 'SwissProt_best_title', 'orthology_preferred_names', 'orthology_descriptions', 'GO_terms', 'KEGG_KO', 'EC_numbers', 'InterPro_accessions', 'Pfam_signatures', 'Rfam_families']
DE_FIELDS = ['tested_prefilter', 'count_filter_samples_ge10', 'all12_mean_normalized_count', 'dispersion', 'beta_converged', 'max_Cooks', 'baseMean', 'log2FoldChange', 'lfcSE', 'stat', 'pvalue', 'padj', 'mean_normalized_A', 'mean_normalized_B', 'Wald95_log2FC_low', 'Wald95_log2FC_high', 'FDR05', 'FDR05_twofold', 'direction', 'test_status', 'padj_BH_no_independent_filtering', 'FDR05_no_independent_filtering']
TEXT_FIELDS = ['NR_best_title', 'SwissProt_best_title', 'orthology_preferred_names', 'orthology_descriptions']


def main():
    assert not (O / 'completion.json').exists(), 'Completed output is immutable; choose a new version.'
    terms, resolve, ancestors = ontology()
    active_by_name = {v['name']: k for k, v in terms.items() if v.get('is_obsolete') != 'true'}
    # No silent rule omission when a requested frozen GO name is absent.
    rule_rows = []
    for theme, rule in THEMES.items():
        rule['go'] = []
        for name in rule['go_names']:
            term = active_by_name.get(name)
            rule_rows.append({'theme': theme, 'source': 'frozen_GO_anchor', 'rule': term or '', 'name_or_pattern': name, 'status': 'present' if term else 'absent_in_frozen_GO_not_used', 'interpretation_caution': rule['caution']})
            if term: rule['go'].append(term)
        rule['compiled'] = re.compile(rule['pattern'], re.I)
        rule_rows.append({'theme': theme, 'source': 'retained_annotation_text', 'rule': theme + '_lexical_v1', 'name_or_pattern': rule['pattern'], 'status': 'review_candidate_only', 'interpretation_caution': rule['caution']})
        for code in rule['paths']: rule_rows.append({'theme': theme, 'source': 'KEGG_pathway', 'rule': code, 'name_or_pattern': '', 'status': 'broad_membership_not_enzyme_identity', 'interpretation_caution': rule['caution']})
    write('theme_rules.tsv', rule_rows)
    anchor_themes = collections.defaultdict(set)
    for theme, rule in THEMES.items():
        for term in rule['go']: anchor_themes[term].add(theme)
    links = collections.defaultdict(set)
    for a, b in csv.reader(bind(F / 'references/KEGG_KO_pathway_links.tsv').open(), delimiter='\t'):
        links[a.replace('ko:', '')].add(b[-5:])
    hierarchy = {}
    for a in json.loads(bind(F / 'references/KEGG_pathway_hierarchy.json').read_text())['children']:
        for b in a.get('children', []):
            for c in b.get('children', []):
                m = re.match(r'^(\d{5})\s+(.+)$', c['name'])
                if m: hierarchy[m[1]] = {'name': m[2], 'category': a['name'], 'subcategory': b['name']}
    path_themes = collections.defaultdict(set)
    for theme, rule in THEMES.items():
        for code in rule['paths']: path_themes[code].add(theme)

    # Recover transcript-unioned original eggNOG fields, checking every original
    # member against both its native completion receipt and the previous binding.
    protein_map = {}
    for r in rows(bind(C / 'protein_transcript_map.tsv')):
        assert r['protein_id'] not in protein_map
        protein_map[r['protein_id']] = r['transcript_id']
    assert len(protein_map) == 188508
    expected = {Path(r['path']).parent.name: r['sha256'] for r in json.loads(bind(F / 'transcript_review/source_receipts.json').read_text())['original_eggNOG_members']}
    cog = collections.defaultdict(set); raw_paths = collections.defaultdict(set); seen_proteins = set(); egg_members = {}
    with tarfile.open(bind(C / 'eggnog_original_outputs.tar')) as tf:
        for task in range(32):
            prefix = f'stages/eggnog/task_{task:02d}/'
            b = tf.extractfile(prefix + 'eggnog.emapper.annotations').read()
            receipt = json.loads(tf.extractfile(prefix + 'completion.json').read())
            digest = hashlib.sha256(b).hexdigest()
            assert receipt['status'] == 'passed' and digest == receipt['outputs']['result']['sha256'] == expected[f'task_{task:02d}']
            egg_members[f'task_{task:02d}'] = digest
            for line in io.StringIO(b.decode()):
                if line.startswith('#query\t'): header = line[1:].rstrip().split('\t')
                if not line.strip() or line.startswith('#'): continue
                vals = line.rstrip('\n').split('\t'); assert len(vals) == len(header)
                r = dict(zip(header, vals)); pid = r['query']
                assert pid not in seen_proteins and pid in protein_map; seen_proteins.add(pid)
                q = protein_map[pid]
                cog[q].update(re.findall('[A-Z]', r['COG_category']))
                raw_paths[q].update(re.findall(r'(?:ko|map)(\d{5})', r['KEGG_Pathway']))
    assert len(seen_proteins) == 117204

    with gzip.open(bind(F / 'enrichment/transcript_term_memberships.json.gz'), 'rt') as f: frozen = json.load(f)
    ns = {'biological_process': 'GO_BP', 'molecular_function': 'GO_MF', 'cellular_component': 'GO_CC'}
    counters = collections.defaultdict(collections.Counter)
    coverage = collections.defaultdict(collections.Counter)
    inclusive = {}; strict = set(); all_ids = set(); excluded_rows = []; edges = []; detail_rows = []
    frozen_closure = collections.Counter(); unresolved_go = collections.Counter()

    def add_evidence(ev, theme, tier, kind, evidence):
        ev[theme][tier].add(kind + ':' + evidence)

    for r in rows(bind(REPORT)):
        q = r['transcript_id']; assert q not in all_ids; all_ids.add(q)
        is_inc = r['inclusive_red_algal_member'].lower() == 'true'; is_strict = r['conservative_red_algal_member'].lower() == 'true'
        assert not is_strict or is_inc
        if is_strict: strict.add(q)
        resources = ['mixed_assembly'] + (['inclusive'] if is_inc else ['excluded_from_inclusive']) + (['strict'] if is_strict else [])
        raw_go = set(re.findall(r'GO:\d{7}', r['GO_terms'])); resolved = {resolve(x) for x in raw_go} - {None}
        propagated = set().union(*(ancestors(x) for x in resolved)) if resolved else set()
        for x in raw_go:
            if not resolve(x): unresolved_go[x] += 1
        kos = set(re.findall(r'K\d{5}', r['KEGG_KO']))
        kp = set().union(*(links[k] for k in kos)) if kos else set()
        if is_inc:
            for collection in ['GO_BP', 'GO_MF', 'GO_CC']:
                got = {t for t in propagated if ns[terms[t]['namespace']] == collection}
                assert got == set(frozen[collection].get(q, [])), (q, collection)
                frozen_closure[collection] += 1
            eligible_paths = {t for t in kp if hierarchy.get(t, {}).get('category') in {'Metabolism', 'Genetic Information Processing', 'Environmental Information Processing', 'Cellular Processes'} and hierarchy.get(t, {}).get('subcategory') != 'Global and overview maps'}
            assert eligible_paths == set(frozen['KEGG'].get(q, [])), q
            frozen_closure['KEGG'] += 1
        for resource in resources:
            cv = coverage[resource]; cv['transcripts'] += 1
            for key, values in [('raw_GO_accession', raw_go), ('resolved_GO', resolved), ('propagated_GO', propagated), ('KEGG_KO', kos), ('KEGG_KO_linked_pathway', kp), ('original_eggNOG_pathway', raw_paths[q]), ('eggNOG_COG_category', cog[q])]:
                cv[key] += bool(values)
                counters[(resource, key)].update(values)
        ev = collections.defaultdict(lambda: collections.defaultdict(set))
        for term in propagated & anchor_themes.keys():
            for theme in anchor_themes[term]: add_evidence(ev, theme, 'A_GO', 'GO', term)
        for code in kp & path_themes.keys():
            for theme in path_themes[code]: add_evidence(ev, theme, 'A_KEGG_KO_link', 'pathway', code)
        for code in raw_paths[q] & path_themes.keys():
            for theme in path_themes[code]: add_evidence(ev, theme, 'A_original_eggNOG_pathway', 'pathway', code)
        for field in TEXT_FIELDS:
            text = re.sub(r'\[[^\]]*\]', '', r[field])
            for theme, rule in THEMES.items():
                matches = sorted({m.group(0) for m in rule['compiled'].finditer(text)}, key=str.casefold)
                for match in matches:
                    tier = 'B_existing_domain_family_text' if field == 'orthology_descriptions' and re.search(r'\b(?:PFAM|TIGRFAM|domain|family)\b', text, re.I) else 'B_existing_homologue_text'
                    add_evidence(ev, theme, tier, field, match)
        edge_fields = {'transcript_id': q, 'inclusive_member': is_inc, 'strict_member': is_strict, 'origin_class': r['origin_class']}
        for theme in sorted(ev):
            evidence = {tier: sorted(v) for tier, v in sorted(ev[theme].items())}
            edges.append({**edge_fields, 'theme': theme, 'evidence_tiers': ';'.join(evidence), 'evidence': json.dumps(evidence, ensure_ascii=False, sort_keys=True), 'interpretation_caution': THEMES[theme]['caution']})
        item = {k: r[k] for k in META}
        item.update({'native_Trinity_assembly_group_not_validated_gene': q.rsplit('_i', 1)[0], 'light_inventory_themes': ';'.join(sorted(ev)), 'theme_count': len(ev), 'original_eggNOG_COG_categories': ';'.join(sorted(cog[q])), 'original_eggNOG_pathways': ';'.join(sorted(raw_paths[q])), 'frozen_KO_linked_pathways_all_scopes': ';'.join(sorted(kp)), 'GO_resolved_direct_count': len(resolved), 'GO_propagated_unique_count': len(propagated), 'inventory_interpretation': 'Annotated review candidate; no verified molecular function or host identity inferred' if ev else 'No match to this fixed inventory; not evidence of biological absence'})
        if is_inc: inclusive[q] = item
        elif ev:
            for sample in SAMPLES:
                item[sample + '_original_estimated_fragments'] = r[sample + '_estimated_fragments']
                item[sample + '_original_mixed_reference_TPM'] = r[sample + '_mixed_reference_TPM']
            item['DE_availability'] = 'Outside frozen inclusive/strict memberships; current candidate DE not run; membership unchanged'
            excluded_rows.append(item)
    assert len(all_ids) == 700854 and len(inclusive) == 35681 and len(strict) == 1363
    assert coverage['mixed_assembly']['raw_GO_accession'] == 103106 and coverage['inclusive']['raw_GO_accession'] == 15980
    assert coverage['mixed_assembly']['KEGG_KO'] == 84378 and coverage['inclusive']['KEGG_KO'] == 14405
    assert coverage['mixed_assembly']['eggNOG_COG_category'] == 109885 and coverage['mixed_assembly']['original_eggNOG_pathway'] == 62181
    assert coverage['inclusive']['eggNOG_COG_category'] == 16967 and coverage['inclusive']['original_eggNOG_pathway'] == 11806
    # Validate the lexical guards with examples that should and should not select.
    assert THEMES['antenna_light_harvesting']['compiled'].search('hliC')
    assert THEMES['antenna_light_harvesting']['compiled'].search('PFAM Chlorophyll A-B binding protein')
    assert not THEMES['photosystems_electron_transport']['compiled'].search('protein phosphatase activity')
    assert not THEMES['phycobiliproteins_phycobilisome']['compiled'].search('CPC protein kinase')
    assert 'antenna_light_harvesting' in inclusive['TRINITY_DN78318_c0_g1_i1']['light_inventory_themes']
    assert 'chlorophyll_tetrapyrrole_pigments' in inclusive['TRINITY_DN67653_c0_g3_i1']['light_inventory_themes']

    # Preserve exact published DE strings; strict models have a distinct testing
    # universe even where normalized counts are shared.
    de = {}; de_rows = []; status_counts = collections.Counter(); primary_sig = {}; strict_sig = {}
    for resource, folder in [('inclusive', 'main'), ('strict', 'supplement_strict')]:
        expected_ids = set(inclusive) if resource == 'inclusive' else strict
        for contrast in CONTRASTS:
            a = {r['transcript_id']: r for r in rows(bind(F / f'tables/{folder}/{contrast}.all_transcripts.tsv.gz'))}
            assert set(a) == expected_ids
            sig = set()
            for q in sorted(a):
                r = a[q]; assert r['resource'] == ('conservative' if resource == 'strict' else resource)
                assert r['contrast'] == contrast
                is_sig = r['FDR05'].lower() == 'true'
                assert is_sig == (bool(r['padj']) and float(r['padj']) < .05)
                if is_sig: sig.add(q)
                na_reason = r['test_status'] if not r['padj'] else ''
                status_counts[(resource, contrast, r['test_status'])] += 1
                out = {'resource': resource, 'contrast': contrast, 'transcript_id': q, 'strict_member': q in strict, 'light_inventory_themes': inclusive[q]['light_inventory_themes'], **{k: r[k] for k in DE_FIELDS}, 'adjusted_P_NA_reason': na_reason}
                de_rows.append(out); de[(resource, contrast, q)] = out
            (primary_sig if resource == 'inclusive' else strict_sig)[contrast] = sig
    assert [len(primary_sig[c]) for c in CONTRASTS] == [161, 37, 144]
    assert len(set().union(*primary_sig.values())) == 283
    for q, item in inclusive.items():
        for resource in ['inclusive'] + (['strict'] if q in strict else []):
            for contrast in CONTRASTS:
                r = de[(resource, contrast, q)]
                for field in ['log2FoldChange', 'lfcSE', 'pvalue', 'padj', 'FDR05', 'direction', 'test_status', 'adjusted_P_NA_reason']:
                    item[resource + '_' + contrast + '_' + field] = r[field]
        if q not in strict:
            for contrast in CONTRASTS:
                for field in ['log2FoldChange', 'lfcSE', 'pvalue', 'padj', 'FDR05', 'direction', 'test_status', 'adjusted_P_NA_reason']:
                    item['strict_' + contrast + '_' + field] = 'outside_strict_membership' if field in ['test_status', 'adjusted_P_NA_reason'] else ''

    profile_rows = []; norm = {}; profile_checks = 0
    for resource, original in [('inclusive', 'inclusive'), ('strict', 'conservative')]:
        n = {r['transcript_id']: r for r in rows(bind(MATRIX / original / 'normalized_counts.tsv.gz'))}
        v = {r['transcript_id']: r for r in rows(bind(MATRIX / original / 'VST.tsv.gz'))}
        assert set(n) == set(v) == (set(inclusive) if resource == 'inclusive' else strict)
        for q in sorted(n):
            if resource == 'inclusive': norm[q] = n[q]
            else: assert n[q] == norm[q]
            vals = [float(n[q][s]) for s in SAMPLES]
            assert all(math.isfinite(x) and x >= 0 for x in vals)
            assert all(math.isfinite(float(v[q][s])) for s in SAMPLES)
            mean = sum(vals) / 12
            recorded = float(de[(resource, 'H_vs_M', q)]['all12_mean_normalized_count'])
            assert math.isclose(mean, recorded, rel_tol=2e-13, abs_tol=1e-9), q
            profile_checks += 1
            profile_rows.append({'resource': resource, 'transcript_id': q, 'strict_member': q in strict, 'light_inventory_themes': inclusive[q]['light_inventory_themes'], **{s + '_normalized_count': n[q][s] for s in SAMPLES}, **{s + '_VST': v[q][s] for s in SAMPLES}})

    write('inclusive_all_transcripts_inventory.tsv.gz', (inclusive[q] for q in sorted(inclusive)))
    write('strict_all_transcripts_inventory.tsv.gz', (inclusive[q] for q in sorted(strict)))
    candidates = {q for q, r in inclusive.items() if r['theme_count']}
    write('inclusive_light_response_candidates.tsv.gz', (inclusive[q] for q in sorted(candidates)))
    write('strict_light_response_candidates.tsv.gz', (inclusive[q] for q in sorted(candidates & strict)))
    write('all_current_DE_results.tsv.gz', de_rows)
    write('all12_normalized_counts_and_VST.tsv.gz', profile_rows)
    write('mixed_assembly_excluded_related_annotations.tsv.gz', excluded_rows)
    write('unique_transcript_theme_evidence.tsv.gz', edges)
    write('annotation_coverage.csv', ({'resource': k, **v} for k, v in sorted(coverage.items())))
    summary = []
    edge_index = collections.defaultdict(set)
    for e in edges: edge_index[e['theme']].add(e['transcript_id'])
    for theme, ids in sorted(edge_index.items()):
        inc = ids & inclusive.keys(); st = ids & strict
        for resource, members in [('inclusive', inc), ('strict', st)]:
            for contrast in CONTRASTS:
                ds = [de[(resource, contrast, q)] for q in members]
                summary.append({'theme': theme, 'resource': resource, 'contrast': contrast, 'candidate_transcripts': len(members), 'candidate_native_groups_not_genes': len({inclusive[q]['native_Trinity_assembly_group_not_validated_gene'] for q in members}), 'FDR05_up': sum(r['FDR05'].lower() == 'true' and float(r['log2FoldChange']) > 0 for r in ds), 'FDR05_down': sum(r['FDR05'].lower() == 'true' and float(r['log2FoldChange']) < 0 for r in ds), 'finite_adjusted_P': sum(bool(r['padj']) for r in ds), 'low_count_prefilter': sum(r['test_status'] == 'low_count_prefilter' for r in ds), 'other_adjusted_P_NA': sum(not r['padj'] and r['test_status'] != 'low_count_prefilter' for r in ds), 'mixed_assembly_annotated_related_excluded': len(ids - inclusive.keys()), 'interpretation_caution': THEMES[theme]['caution']})
    write('theme_DE_summary.csv', summary)
    write('DE_status_counts.csv', ({'resource': a, 'contrast': b, 'test_status': c, 'transcripts': n} for (a, b, c), n in sorted(status_counts.items())))
    def annotations(collection):
        records = []
        for (resource, kind), counts in sorted(counters.items()):
            if kind not in collection: continue
            denom = coverage[resource]['transcripts']; annotated = coverage[resource][kind]
            for term, n in sorted(counts.items()):
                info = terms.get(term, {}) if kind.endswith('GO') else hierarchy.get(term, {})
                records.append({'resource': resource, 'assignment_basis': kind, 'term': term, 'name': info.get('name', ''), 'namespace_or_category': info.get('namespace', info.get('category', '')), 'subcategory': info.get('subcategory', ''), 'unique_transcripts': n, 'resource_transcripts': denom, 'percent_resource': 100 * n / denom, 'annotated_transcript_denominator': annotated, 'percent_annotated': 100 * n / annotated if annotated else '', 'overlap_policy': 'Each transcript once per term/category; categories can overlap and must not be summed as genes'})
        return records
    write('GO_descriptive_term_counts.tsv.gz', annotations({'resolved_GO', 'propagated_GO'}))
    write('KEGG_descriptive_membership_counts.tsv.gz', annotations({'KEGG_KO', 'KEGG_KO_linked_pathway', 'original_eggNOG_pathway'}))
    write('eggNOG_COG_category_counts.csv', annotations({'eggNOG_COG_category'}))
    write('unresolved_GO_accessions.csv', ({'original_GO_accession': k, 'mixed_assembly_transcripts': v, 'policy': 'Original field retained; unresolved/obsolete without unique replacement not propagated'} for k, v in sorted(unresolved_go.items())))
    significant = [r for r in de_rows if r['FDR05'].lower() == 'true' and r['light_inventory_themes']]
    significant.sort(key=lambda r: (r['resource'], CONTRASTS.index(r['contrast']), float(r['padj']), r['transcript_id']))
    write('FDR05_light_response_candidates_all_contrasts.csv', ({**r, 'NR_best_title': inclusive[r['transcript_id']]['NR_best_title'], 'SwissProt_best_title': inclusive[r['transcript_id']]['SwissProt_best_title'], 'orthology_preferred_names': inclusive[r['transcript_id']]['orthology_preferred_names'], 'orthology_descriptions': inclusive[r['transcript_id']]['orthology_descriptions'], 'KEGG_KO': inclusive[r['transcript_id']]['KEGG_KO'], 'original_reason_codes': inclusive[r['transcript_id']]['original_reason_codes'], 'additional_source_conflict_flags': inclusive[r['transcript_id']]['additional_source_conflict_flags']} for r in significant))
    # Explicit closure between broad category unions and all candidate tables.
    assert candidates == set().union(*(ids & inclusive.keys() for ids in edge_index.values()))
    assert len(edges) == len({(r['transcript_id'], r['theme']) for r in edges})
    assert len(de_rows) == 111132
    assert len(profile_rows) == 37044
    assert len(excluded_rows) == len({r['transcript_id'] for r in excluded_rows})
    assert set(q for ids in edge_index.values() for q in ids) <= all_ids
    result = {'status': 'passed', 'scope': 'Existing local outputs only; no searches, mappings, refits, threshold changes or membership changes', 'all_assembly_transcripts': len(all_ids), 'inclusive_transcripts': len(inclusive), 'strict_nested_transcripts': len(strict), 'inclusive_light_inventory_candidates': len(candidates), 'strict_light_inventory_candidates': len(candidates & strict), 'excluded_related_annotated_transcripts': len(excluded_rows), 'unique_transcript_theme_edges': len(edges), 'all_three_contrast_DE_rows': len(de_rows), 'all12_profile_rows': len(profile_rows), 'normalized_mean_checks': profile_checks, 'frozen_membership_comparisons': dict(frozen_closure), 'original_eggNOG_protein_rows': len(seen_proteins), 'protein_map_rows': len(protein_map), '32_original_eggNOG_member_SHA_checks': egg_members, 'lexical_guard_fixtures': 'passed; hliC and chlorophyll family included, generic CPC/kinase and phosphatase not selected as photosystems', 'inclusive_FDR05_counts': {c: len(s) for c, s in primary_sig.items()}, 'strict_FDR05_counts': {c: len(s) for c, s in strict_sig.items()}, 'significant_theme_rows': len(significant), 'warnings': ['Inventory themes are inclusive review candidates; broad GO/KEGG terms and names do not establish exact enzyme identity, organelle location or host origin.', 'Shared names and native Trinity groups are not validated independent genes.', 'Domain accessions without retained labels are preserved but no function is invented from them.', 'Absence from a fixed annotation inventory or an inclusive set is not biological absence.', 'The four independent flasks per condition user correction is current; no physical flask codes invented.']}
    (O / 'completion.json').write_text(json.dumps(result, indent=2) + '\n')
    (O / 'source_manifest.json').write_text(json.dumps({'sources': SOURCES, 'script_SHA256': sha(Path(__file__)), 'outputs': {str(p.relative_to(O)): sha(p) for p in sorted(O.rglob('*')) if p.is_file() and p.name != 'source_manifest.json'}}, indent=2) + '\n')
    print(json.dumps({k: v for k, v in result.items() if k != '32_original_eggNOG_member_SHA_checks'}, indent=2))


if __name__ == '__main__': main()
