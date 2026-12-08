"""Expand a reversible candidate union from completed results, without new searches."""
import collections,csv,datetime,functools,hashlib,io,json,math,re,sqlite3,tarfile
from pathlib import Path
BASE=Path(__file__).resolve().parent
R=BASE/'monitoring/additional_red_candidates_20261123'
PAPER=BASE.parent/'data_for_gelatinosum_paper'
OUT=PAPER/'source_data/red_algal_candidate_union_v2_20261123'
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(1024**2),b''):h.update(b)
 return h.hexdigest()
def put(p,d):p.write_text(json.dumps(d,indent=2)+'\n')
def ref(p):return dict(path=str(p.resolve()),sha256=sha(p))
old_dir=PAPER/'source_data/red_algal_candidate_union_v1_20261123'
old_manifest=json.loads((old_dir/'selection_policy_and_manifest.json').read_text())
oldref=old_manifest['outputs']['expanded_candidates.ids.txt'];assert sha(oldref['path'])==oldref['sha256']
old=set(Path(oldref['path']).read_text().splitlines());assert len(old)==35567
assert sha(R/'nodes.dmp')=='d783047c225815e24faec938e7fab4208d02f08199fa83d51b5a703d1e0c1304'
assert sha(R/'merged.dmp')=='0932442b19b3d7595abd6c70667432cea613bef367d1590d8af7a17a093fdc26'
parent={};merged={}
for l in (R/'nodes.dmp').open():
 a=l.split('|',2);parent[int(a[0])]=int(a[1])
for l in (R/'merged.dmp').open():
 a=l.split('|',2);merged[int(a[0])]=int(a[1])
GROUPS=[('Rhodophyta',2763),('stramenopiles',33634),('green_plants',33090),('fungi',4751),('animals',33208),('bacteria',2),('archaea',2157),('other_eukaryotes',2759)]
@functools.lru_cache(maxsize=None)
def lineage(t):
 seen=set();found=set()
 while t not in seen:
  seen.add(t);found.add(t)
  if t in merged:t=merged[t]
  elif t in parent:t=parent[t]
  else:return None
 return frozenset(found)
def group(t):
 lin=lineage(t)
 return next((n for n,i in GROUPS if i in lin),'unknown') if lin is not None else 'unknown'
assert group(2763)==group(130081)=='Rhodophyta' and group(9606)=='animals' and group(999999999999)=='unknown'
assert sha(R/'protein_transcript_map.tsv')=='23a232ae79d0d8424fccd3fe0c505a18fb185e888afa7a0400f640e44b90e2b7'
mp={}
for a in csv.DictReader((R/'protein_transcript_map.tsv').open(),delimiter='\t'):
 assert a['protein_id'] not in mp;mp[a['protein_id']]=a['transcript_id']
assert len(mp)==188508
s=(R/'remote_inventory.txt').read_text().splitlines();integration=json.loads(next(l[11:] for l in s if l.startswith('completion ')));bound={x['path']:x['sha256'] for x in integration['inputs']};assert integration['status']=='passed'
allseedgroups=collections.defaultdict(set);allproteins=set();ehits=[];inputs=[];seed_rows=0
with tarfile.open(R/'eggnog_original_outputs.tar') as t:
 for task in range(32):
  prefix='stages/eggnog/task_%02d/'%task;rawreceipt=t.extractfile(prefix+'completion.json').read();receipt=json.loads(rawreceipt)
  remotepath='/scratch/stiwar30/Gelatinosum_RNASeq_fresh_20261028/runs/functional_annotation_fr_native_02_recovery_20261109/'+prefix+'completion.json'
  assert hashlib.sha256(rawreceipt).hexdigest()==bound[remotepath] and receipt['status']=='passed'
  data=t.extractfile(prefix+'eggnog.emapper.annotations').read();source=receipt['outputs']['result'];assert hashlib.sha256(data).hexdigest()==source['sha256'];inputs.append(source);header=None;nn=0
  for line in io.StringIO(data.decode()):
   if line.startswith('#'):
    a=line.lstrip('#').rstrip('\n').split('\t')
    if a[0]=='query':header=a
    continue
   if not line.strip():continue
   a=line.rstrip('\n').split('\t');assert header and len(a)==len(header);d=dict(zip(header,a));q=d['query'];assert q in mp and q not in allproteins;allproteins.add(q);nn+=1;seed_rows+=1
   m=re.fullmatch(r'(\d+)\..+',d['seed_ortholog']);assert m;tid=int(m[1]);g=group(tid);assert lineage(tid) is not None;allseedgroups[mp[q]].add(g)
   ogs=[int(x) for x in re.findall(r'@(\d+)\|',d['eggNOG_OGs'])];lvl=re.match(r'^(\d+)\|',d['max_annot_lvl']);context_red=any(group(z)=='Rhodophyta' for z in ogs) or bool(lvl and group(int(lvl[1]))=='Rhodophyta')
   ev=float(d['evalue']);score=float(d['score']);assert math.isfinite(ev) and ev>=0 and math.isfinite(score) and score>0
   if g=='Rhodophyta' or context_red:ehits.append(dict(transcript_id=mp[q],protein_id=q,source='eggNOG_seed' if g=='Rhodophyta' else 'eggNOG_taxonomic_context',subject=d['seed_ortholog'],taxid=tid,reference_lineage=g,evalue=ev,bitscore=score,source_file=source['path'],max_annot_lvl=d['max_annot_lvl'],red_context=context_red,metadata_sequence_matched='not_applicable',warning='seed_homologue_taxonomy_not_query_origin'))
  assert receipt['counts'].get('rows',nn)==nn
assert seed_rows==117204
catalogue=BASE/'monitoring/host_core_criteria_review_20261123/version_exact_catalog.sqlite';assert sha(catalogue)=='624cde4dd20949be4bf8da86a13fc7009db78ba56e26ec34b7657587d8698f76'
c=sqlite3.connect('file:'+str(catalogue)+'?mode=ro&immutable=1',uri=True);cat={a:(tid,match) for a,tid,match in c.execute('SELECT acc,taxid,matched FROM catalog')};c.close()
assert sha(R/'swissprot.blastp.tsv')=='c3fc83e1706623420f0513fea17aa701775c75a440bacb99c8a04d54e9282715'
bhits=[];rows=0
for line in (R/'swissprot.blastp.tsv').open():
 a=line.rstrip('\n').split('\t');assert len(a)==12;q,s=a[:2];assert q in mp;acc=s.split('|')[1] if s.startswith(('sp|','tr|')) else s;assert acc in cat
 ev=float(a[10]);bits=float(a[11]);assert math.isfinite(ev) and 0<=ev<=1e-5 and math.isfinite(bits) and bits>0;tid,match=cat[acc];rows+=1
 if group(tid)=='Rhodophyta':bhits.append(dict(transcript_id=mp[q],protein_id=q,source='SwissProt_ORF_BLASTP',subject=s,taxid=tid,reference_lineage='Rhodophyta',evalue=ev,bitscore=bits,source_file=str(R/'swissprot.blastp.tsv'),max_annot_lvl='not_applicable',red_context=False,metadata_sequence_matched=bool(match),warning='max_target_seqs_1_not_exhaustive_competition'))
assert rows==139808 and all(x['metadata_sequence_matched'] for x in bhits)
e={x['transcript_id'] for x in ehits};b={x['transcript_id'] for x in bhits};selected=old|e|b;added=selected-old
assert len(e)==3415 and len(b)==168 and len(selected)==35681 and len(added)==114 and len((e&b)-old)==0
snap=json.loads((BASE/'monitoring/host_tiers_alias_snapshot_20261123T213330Z.json').read_text());assert sha(R/'all_transcript_tiers.tsv')==snap['completion']['outputs']['all_transcript_tiers']['sha256']
prior={};allids=set()
for d in csv.DictReader((R/'all_transcript_tiers.tsv').open(),delimiter='\t'):
 q=d['transcript_id'];assert q not in allids;allids.add(q)
 if q in selected:prior[q]=d
assert len(allids)==700854 and set(prior)==selected and set(mp.values())<=allids
byq=collections.defaultdict(list)
for h in ehits+bhits:byq[h['transcript_id']].append(h)
OUT.mkdir(exist_ok=False);fields=list(next(iter(prior.values())))+['candidate_sources','newly_added','additional_source_conflict_flags','best_red_seed_evalue','additional_red_evidence_json']
newflags=collections.Counter();newtiers=collections.Counter()
with (OUT/'candidate_evidence.tsv').open('x') as f,(OUT/'new_candidates.tsv').open('x') as nf:
 w=csv.DictWriter(f,fieldnames=fields,delimiter='\t');nw=csv.DictWriter(nf,fieldnames=fields,delimiter='\t');w.writeheader();nw.writeheader()
 for q in sorted(selected):
  row=dict(prior[q]);hits=byq[q];sources=sorted({h['source'] for h in hits}|({'NR_or_SwissProt_transcript_hit'} if q in old else set()));flags=[]
  if q in e or q in b:
   if any(row[k] not in ('Rhodophyta','unresolved','unknown_or_mixed') for k in ['NR_candidate','SwissProt_candidate']):flags.append('additional_red_hit_disagrees_with_NR_or_Swiss_candidate')
  if any(g!='Rhodophyta' for g in allseedgroups.get(q,set())):flags.append('non_Rhodophyta_eggNOG_seed_also_present')
  eh=[h for h in hits if h['source'].startswith('eggNOG')]
  best=min((h['evalue'] for h in eh),default=None)
  if best is not None and best>1e-5:flags.append('red_eggNOG_seed_evalue_above_1e_minus_5_retained_under_any_hit_policy')
  if any(h['source']=='SwissProt_ORF_BLASTP' for h in hits):flags.append('Swiss_ORF_search_max_target_seqs_1')
  row.update(candidate_sources=';'.join(sources),newly_added=str(q in added).lower(),additional_source_conflict_flags=';'.join(flags),best_red_seed_evalue='' if best is None else best,additional_red_evidence_json=json.dumps(hits,separators=(',',':')));w.writerow(row)
  if q in added:nw.writerow(row);newflags.update(flags);newtiers[row['tier']]+=1
for name,ids in [('expanded_candidates.ids.txt',selected),('new_candidates.ids.txt',added),('eggnog_red_hit_candidates.ids.txt',e),('swiss_ORF_red_hit_candidates.ids.txt',b)]:
 (OUT/name).write_text(''.join(q+'\n' for q in sorted(ids)))
# Copy exact sequence records into a derived FASTA; do not alter the assembly.
fasta=R/'trinity_out.Trinity.fasta';assert sha(fasta)=='4c69af6c69ce89786cd9aac19c0caaccbd4250b3da97067b072243579518d548'
seen=set();found=set();key=None;record=[];total=0
with (OUT/'red_algal_candidates.fasta').open('x') as f:
 def emit():
  if key is None:return
  assert key not in seen;seen.add(key)
  if key in selected:
   assert sum(len(x.strip()) for x in record[1:])==int(prior[key]['length_nt']);f.writelines(record);found.add(key)
 with fasta.open() as src:
  for line in src:
   if line.startswith('>'):emit();key=line[1:].split()[0];record=[line]
   else:record.append(line)
  emit()
assert len(seen)==700854 and found==selected
counts=dict(previous_union=len(old),eggnog_red_hit_transcripts=len(e),eggnog_new=len(e-old),Swiss_ORF_red_hit_transcripts=len(b),Swiss_ORF_new=len(b-old),new_source_overlap_outside_previous=len((e&b)-old),added=len(added),expanded_union=len(selected),eggnog_annotation_rows=seed_rows,Swiss_ORF_alignment_rows=rows,new_candidates_previous_tiers=dict(newtiers),new_candidate_additional_flags=dict(newflags))
manifest=dict(schema='expanded_red_algal_candidate_union_v2',status='complete_and_verified',created_phoenix=datetime.datetime.now(datetime.timezone(datetime.timedelta(hours=-7))).isoformat(),counts=counts,policy='Inclusive union of any completed taxon-resolved red-algal hit; existing per-source thresholds retained; conflicts and weak hits retained with flags. Candidate evidence is not confirmed origin.',old_selection=ref(old_dir/'selection_policy_and_manifest.json'),assembly=ref(fasta),annotation_inputs=inputs,protein_map=ref(R/'protein_transcript_map.tsv'),taxonomy=[ref(R/n) for n in ['nodes.dmp','merged.dmp']],no_search_or_quantification_rerun=True,all_original_sequences_retained=True,old_tiers_unchanged=True,sources_not_counted_as_taxonomic_votes={'InterPro_Pfam':'Family/domain signatures lack query-origin assignments in saved result schema.','Rfam':'RNA family matches lack query-origin assignments in saved result schema.','TransDecoder':'ORF prediction supplies sequence coordinates, not lineage.','NT':'No NT alignment source in the completed bound integration.','UniProt':'Swiss-Prot is the completed UniProt-derived search; no separate TrEMBL search in the bound integration.'},outputs={p.name:ref(p) for p in OUT.iterdir() if p.is_file()})
put(OUT/'selection_manifest.json',manifest);put(R/'expanded_union_result.json',dict(output_directory=str(OUT),counts=counts));print(json.dumps(counts,indent=2))
