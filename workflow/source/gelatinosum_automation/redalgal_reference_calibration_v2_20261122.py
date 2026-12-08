"""Species-held-out calibration against complete NR plus audited close red algae.
No project transcript classification or sequence exclusion occurs here.
"""
import argparse,collections,gzip,hashlib,json,math,re,time,urllib.request,urllib.parse,xml.etree.ElementTree as ET
from pathlib import Path
from redalgal_calibration_common_v2_20261122 import *
GROUPS=[('Rhodophyta',2763),('stramenopiles',33634),('green_plants',33090),('fungi',4751),('animals',33208),('bacteria',2),('archaea',2157),('other_eukaryotes',2759)]
CODONS=dict(zip('ACDEFGHIKLMNPQRSTVWY',['GCT','TGT','GAT','GAA','TTT','GGT','CAT','ATT','AAA','CTG','ATG','AAT','CCT','CAA','CGT','TCT','ACT','GTT','TGG','TAT']))
CLOSE={'Batrachospermales':31370,'Thoreales':891383,'Acrochaetiales':31355,'Nemaliales':2807,'Palmariales':2819,'Colaconematales':658648}
def hkey(s):return hashlib.sha256(s.encode()).hexdigest()
class Taxonomy:
    def __init__(self,folder):
        self.parent={};self.rank={};self.merged={};self.cache={}
        with (folder/'nodes.dmp').open() as f:
            for line in f:
                a=[s.strip() for s in line.split('|')];i=int(a[0]);self.parent[i]=int(a[1]);self.rank[i]=a[2]
        with (folder/'merged.dmp').open() as f:
            for line in f:
                a=line.split('|');self.merged[int(a[0])]=int(a[1])
    def lineage(self,taxid):
        t=int(taxid);seen=set();out=[]
        while t not in seen:
            seen.add(t)
            if t in self.merged:t=self.merged[t];continue
            if t not in self.parent:return []
            out.append(t)
            if self.parent[t]==t:break
            t=self.parent[t]
        return out
    def label(self,taxid):
        if taxid not in self.cache:
            lineage=self.lineage(taxid);g=next((n for n,i in GROUPS if i in lineage),None);species=next((i for i in lineage if self.rank[i]=='species'),None)
            self.cache[taxid]=(g,species,lineage)
        return self.cache[taxid]
def split_species(taxa):
    ordered=sorted(set(taxa),key=lambda x:hkey(str(x)));return {t:('reference','tune','heldout')[i%3] for i,t in enumerate(ordered)}
def parse_export(path,tax):
    inventory=collections.Counter();species=collections.defaultdict(set);records=[];seen=set()
    with Path(path).open() as f:
        for line in f:
            a=line.rstrip('\n').split('\t');need(len(a)==4,'Unexpected blastdbcmd export fields');accession,taxid,sequence,title=a;inventory['export_rows']+=1
            need(accession not in seen,'Duplicate exported accession');seen.add(accession)
            if not taxid.isdigit():inventory['non_single_taxid_rows']+=1;continue
            group,sp,lin=tax.label(int(taxid))
            if group is None or sp is None:inventory['unresolved_lineage_rows']+=1;continue
            inventory['records_'+group]+=1;species[group].add(sp)
            if len(sequence)<120 or not set(sequence)<=set(CODONS):inventory['short_or_ambiguous_protein_rows']+=1;continue
            records.append(dict(id=accession,taxid=int(taxid),species=sp,group=group,sequence=sequence,protein_sha=hkey(sequence),organellar_title_flag=bool(re.search('chloroplast|mitochondri|plastid',title,re.I)),title=title))
    return records,dict(inventory),species
def assign(hits,span,coverage,margin):
    eligible=[x for x in hits if x['span']>=span and x['coverage']>=coverage]
    if not eligible:return 'unresolved'
    best=max(x['bits'] for x in eligible);groups={x['group'] for x in eligible if abs(x['bits']-best)<1e-8}
    if len(groups)!=1:return 'unresolved'
    winner=next(iter(groups));alt=max((x['bits'] for x in hits if x['group']!=winner),default=0)
    if (best-alt)/best<margin:return 'unresolved'
    return winner
def metrics(truth,predicted):
    need(set(truth)==set(predicted),'Truth/prediction coverage differs');tp=sum(truth[x]=='Rhodophyta' and predicted[x]=='Rhodophyta' for x in truth);fp=sum(truth[x]!='Rhodophyta' and predicted[x]=='Rhodophyta' for x in truth);fn=sum(truth[x]=='Rhodophyta' and predicted[x]!='Rhodophyta' for x in truth);n=len(truth)
    def ratio(a,b):return a/b if b else None
    def interval(a,b):
        if not b:return None
        z=1.95996398454;x=a/b;den=1+z*z/b;center=(x+z*z/(2*b))/den;width=z*math.sqrt(x*(1-x)/b+z*z/(4*b*b))/den;return [max(0,center-width),min(1,center+width)]
    return dict(queries=n,host_queries=tp+fn,host_true_positive=tp,host_false_positive=fp,host_precision=ratio(tp,tp+fp),host_precision_CI95=interval(tp,tp+fp),host_recall=ratio(tp,tp+fn),host_recall_CI95=interval(tp,tp+fn),unresolved_fraction=ratio(sum(x=='unresolved' for x in predicted.values()),n),lineage_accuracy=ratio(sum(truth[x]==predicted[x] for x in truth),n))

def reference_term(taxid,stratum):
    base='(txid'+str(taxid)+'[Organism:exp] AND 120:10000[SLEN])';org='(chloroplast[filter] OR mitochondrion[filter] OR plastid[Title])'
    need(stratum in ['unflagged','organelle'],'Unknown acquisition stratum')
    return base+(' NOT ' if stratum=='unflagged' else ' AND ')+org
def validate_strata(all_count,unflagged_count,organelle_count,unflagged_ids,organelle_ids):
    need(unflagged_count+organelle_count==all_count,'Reference stratum counts are not complementary')
    need(not(set(unflagged_ids)&set(organelle_ids)),'Reference strata overlap')
def fetch(endpoint,params,d,label):
    params=dict(params,tool='gelatinosum_reference_calibration');url='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'+endpoint+'?'+urllib.parse.urlencode(params)
    put(d/(label+'.request.json'),dict(url=url,requested_utc=now(),maximum_response_bytes=32*1024**2))
    errors=[]
    for attempt in range(3):
        time.sleep(.5 if attempt==0 else 2**attempt)
        try:
            req=urllib.request.Request(url,headers={'User-Agent':'GelatinosumReferenceCalibration/1.0'})
            with urllib.request.urlopen(req,timeout=45) as response:
                need(response.status==200,'NCBI HTTP response failed');raw=response.read(32*1024**2+1)
            need(len(raw)<=32*1024**2,'NCBI response exceeds bound');root=ET.fromstring(raw)
            need(root.find('.//ERROR') is None and root.find('.//Error') is None and root.find('.//ErrorList') is None,'NCBI XML error')
            put(d/(label+'.xml'),raw);put(d/(label+'.response.json'),dict(response=ref(d/(label+'.xml')),fetched_utc=now(),attempt=attempt,prior_errors=errors));return root
        except Exception as e:errors.append(str(e))
    put(d/(label+'.failed.json'),dict(errors=errors));raise RuntimeError('NCBI acquisition failed '+label)

def parse_genpept(root,tax,expected_order):
    result=[];excluded=collections.Counter()
    for node in root.findall('GBSeq'):
        accession=node.findtext('GBSeq_accession-version');seq=(node.findtext('GBSeq_sequence') or '').upper();title=node.findtext('GBSeq_definition') or '';taxids=[];organelles=[]
        for feature in node.findall('./GBSeq_feature-table/GBFeature'):
            if feature.findtext('GBFeature_key')!='source':continue
            for q in feature.findall('./GBFeature_quals/GBQualifier'):
                name=q.findtext('GBQualifier_name');value=q.findtext('GBQualifier_value') or ''
                if name=='db_xref' and re.fullmatch(r'taxon:[0-9]+',value):taxids.append(int(value[6:]))
                if name=='organelle':organelles.append(value)
        if not accession or len(set(taxids))!=1:excluded['missing_accession_or_unique_taxid']+=1;continue
        group,sp,lineage=tax.label(taxids[0])
        if group!='Rhodophyta' or sp is None or expected_order not in lineage:excluded['unresolved_or_wrong_lineage']+=1;continue
        if len(seq)<120 or not set(seq)<=set(CODONS):excluded['short_or_ambiguous']+=1;continue
        result.append(dict(id=accession,taxid=taxids[0],species=sp,group=group,sequence=seq,protein_sha=hkey(seq),title=title,organellar_title_flag=bool(organelles or re.search('chloroplast|mitochondri|plastid',title,re.I)),organelle_qualifiers=organelles,source='NCBI_GenPept',acquisition_order=expected_order))
    return result,dict(excluded)

def interleave(rows,cap):
    bins=collections.defaultdict(list)
    for r in sorted(rows,key=lambda r:hkey(r['id'])):bins[r['species']].append(r)
    out=[]
    while bins and len(out)<cap:
        for sp in sorted(list(bins),key=lambda x:hkey(str(x))):
            candidate=bins[sp].pop(0)
            if candidate['protein_sha'] not in {r['protein_sha'] for r in out}:out.append(candidate)
            if not bins[sp]:del bins[sp]
            if len(out)==cap:break
    return out

def panel(records):
    # Species partitions are assigned before similarity searches or labels are scored.
    bygroup=collections.defaultdict(list)
    for r in records:bygroup[r['group']].append(r)
    queries=[];partition_inventory={};partition_by_species={}
    for group,rows in bygroup.items():
        splits=split_species(r['species'] for r in rows);partition_by_species.update(splits);partition_inventory[group]=dict(collections.Counter(splits.values()))
        for part in ['tune','heldout']:
            eligible=[r for r in rows if splits[r['species']]==part]
            # Reserve half the positive cohort for close orders if available.
            close=[r for r in eligible if r.get('close_order')]
            selected=interleave(close,25) if group=='Rhodophyta' else []
            used={r['protein_sha'] for r in selected};remaining=[r for r in eligible if r['protein_sha'] not in used]
            selected+=interleave(remaining,50-len(selected))
            queries.extend(dict(r,partition=part) for r in selected)
    # Identical full proteins never straddle tuning and evaluation.
    tune_hashes={r['protein_sha'] for r in queries if r['partition']=='tune'}
    before=len(queries);queries=[r for r in queries if r['partition']!='heldout' or r['protein_sha'] not in tune_hashes]
    query_hashes={r['protein_sha'] for r in queries};excluded_species={r['species'] for r in queries}
    supplement=[r for r in records if r['group']=='Rhodophyta' and r['species'] not in excluded_species and r['protein_sha'] not in query_hashes]
    # The whole audited red-algal reference partition is retained, not a random cap.
    return supplement,queries,excluded_species,partition_inventory,before-len(queries)

def database_letters(text):
    for pattern in [r'Database letters\s*[:=]\s*([0-9,]+)',r'Letters\s*(?:[:=]\s*)?([0-9,]+)']:
        m=re.search(pattern,text,re.I)
        if m:return int(m.group(1).replace(',',''))
    raise RuntimeError('Cannot read native NR database letter count')

def prepare(p,d):
    old=read(p['old_calibration']);need(old['status']=='passed' and old['job_id']=='2125608','Old calibration binding changed');accounting('2125608')
    readiness=read(p['taxonomy_readiness']);taxfiles=readiness['taxonomy_files']
    for r in taxfiles:need(identity(r['path'])==r['identity'] and sha(r['path'])==r['sha256'],'Taxonomy changed')
    tax=Taxonomy(Path(taxfiles[0]['path']).parent);need(identity(p['swiss_export']['path'])==p['swiss_export']['identity'],'Swiss export identity changed');export_ref=ref(p['swiss_export']['path']);records,inventory,_=parse_export(p['swiss_export']['path'],tax);bound(export_ref)
    for r in records:r.update(source='audited_SwissProt',organelle_qualifiers=[])
    raw=d/'ncbi';raw.mkdir();acquisition={};seen={r['id']:r['protein_sha'] for r in records}
    for name,tid in CLOSE.items():
        total_root=fetch('esearch.fcgi',dict(db='protein',term='(txid'+str(tid)+'[Organism:exp] AND 120:10000[SLEN])',retmax=0,retmode='xml'),raw,name+'_all_count');total_count=int(total_root.findtext('Count'));stratum_counts={};stratum_ids={}
        # Separate organellar and unflagged strata avoid filling a cap entirely with plastomes.
        for stratum,expr in [('unflagged','NOT (chloroplast[filter] OR mitochondrion[filter] OR plastid[Title])'),('organelle','(chloroplast[filter] OR mitochondrion[filter] OR plastid[Title])')]:
            label=name+'_'+stratum;cap=1000 if name=='Batrachospermales' else 300
            term=reference_term(tid,stratum)
            root=fetch('esearch.fcgi',dict(db='protein',term=term,retmax=cap,retmode='xml'),raw,label+'_search');count=int(root.findtext('Count'));ids=[x.text for x in root.findall('./IdList/Id')];need(len(ids)==len(set(ids)) and len(ids)==min(count,cap),'NCBI returned an incomplete UID list')
            translation=root.findtext('QueryTranslation') or '';need(stratum!='unflagged' or ' NOT ' in translation,'NCBI dropped the NOT operator');stratum_counts[stratum]=count;stratum_ids[stratum]=ids
            stats=collections.Counter();added=0
            for start in range(0,len(ids),100):
                batch=ids[start:start+100];xml=fetch('efetch.fcgi',dict(db='protein',id=','.join(batch),rettype='gp',retmode='xml'),raw,label+'_fetch_'+str(start))
                need(len(xml.findall('GBSeq'))==len(batch),'NCBI record count differs from requested batch');rows,skip=parse_genpept(xml,tax,tid);stats.update(skip)
                for r in rows:
                    if r['id'] in seen:need(seen[r['id']]==r['protein_sha'],'Conflicting accession content');stats['duplicate_accession']+=1;continue
                    seen[r['id']]=r['protein_sha'];records.append(r);added+=1
            acquisition[label]=dict(taxid=tid,query=term,query_translation=translation,total_records=count,requested_records=len(ids),truncated=count>cap,added_usable=added,exclusions=dict(stats))
        validate_strata(total_count,stratum_counts['unflagged'],stratum_counts['organelle'],stratum_ids['unflagged'],stratum_ids['organelle'])
    for r in records:
        lineage=tax.lineage(r['taxid']);r['close_order']=next((name for name,tid in CLOSE.items() if tid in lineage),None);r['secondary_plastid_lineage_flag']=bool(set(lineage)&{33634,2830,3027})
    refs,queries,excluded,partitions,removed=panel(records);need(refs,'No supplementary red-algal reference proteins')
    for part in ['tune','heldout']:
        positive=[r for r in queries if r['partition']==part and r['group']=='Rhodophyta'];need(len(positive)>=10 and len({r['species'] for r in positive})>=3,'Too few independent positive species for calibration')
    qmap={};rmap={};queryhashes={r['protein_sha'] for r in queries}
    with (d/'queries.fna').open('x') as f:
        for i,r in enumerate(queries):
            for size in [60,120]:
                aa=r['sequence'];start=(len(aa)-size)//2;fragment=aa[start:start+size];name='q'+str(i)+'_'+str(size);qmap[name]={k:v for k,v in r.items() if k!='sequence'};qmap[name].update(amino_acids=size,nucleotides=size*3);f.write('>'+name+'\n'+''.join(CODONS[x] for x in fragment)+'\n')
    with (d/'supplement.faa').open('x') as f:
        for i,r in enumerate(refs):
            need(r['species'] not in excluded and r['protein_sha'] not in queryhashes,'Reference leakage');name='close'+str(i);rmap[name]={k:v for k,v in r.items() if k!='sequence'};f.write('>'+name+'\n'+r['sequence']+'\n')
    put(d/'query_truth.json',qmap);put(d/'supplement_labels.json',rmap);put(d/'excluded_species.json',sorted(excluded));put(d/'all_query_protein_hashes.json',sorted(queryhashes))
    need(identity(p['nr']['path'])==p['nr']['identity'],'NR identity changed');command([p['tools']['diamond']['path'],'dbinfo','--db',p['nr']['path']],d,'nr_dbinfo');letters=database_letters((d/'nr_dbinfo.log').read_text());need(letters>100000000000,'Unexpectedly small NR search space')
    audit=dict(swiss_export=export_ref,acquisition=acquisition,swiss_inventory=inventory,partitions=partitions,queries=len(qmap),query_proteins=len(queries),supplement_proteins=len(refs),excluded_species=len(excluded),identical_tune_heldout_removed=removed,nr_letters=letters,close_reference_counts=dict(collections.Counter(r['close_order'] for r in refs if r['close_order'])),query_close_counts=dict(collections.Counter(r['close_order'] for r in queries if r['close_order'])),organelle_reference_counts=dict(collections.Counter(str(bool(r['organellar_title_flag'])) for r in refs)),all_downloads='Bounded GenPept responses, sequences and provenance remain on SOL; unflagged records are not established nuclear genes',scope='Rhodophyta-associated, not species-confirmed B.gelatinosum')
    put(d/'download_manifest.json',dict(files=[ref(x) for x in sorted(raw.iterdir())],all_payloads_remain_on_SOL=True));audit['downloads']=ref(d/'download_manifest.json')
    put(d/'reference_audit.json',audit)
    # Native syntax/output check on a tiny derived reference before either larger search.
    smoke=d/'native_smoke';smoke.mkdir();subject=refs[0]['sequence'];put(smoke/'one.faa',('>smoke\n'+subject+'\n').encode());put(smoke/'one.fna',('>smoke_query\n'+''.join(CODONS[x] for x in subject[:120])+'\n').encode());diamond=p['tools']['diamond']['path']
    command([diamond,'makedb','--in',str(smoke/'one.faa'),'--db',str(smoke/'one'),'--threads','4'],smoke,'index')
    args=search_args(diamond,smoke/'one.fna',smoke/'one',smoke/'hits.tsv',letters);args[args.index('staxids')]='slen';args[args.index('--threads')+1]='4';command(args,smoke,'search');lines=gzip.open(smoke/'hits.tsv.gz','rt').read().splitlines();need(lines,'Native full-subject smoke emitted no hits')
    for line in lines:
        fields=line.split('\t');need(len(fields)==11 and fields[0]=='smoke_query' and fields[1]=='smoke' and hkey(fields[10])==hkey(subject),'Native full-subject output semantics differ')
    return dict(outputs={k:ref(d/v) for k,v in dict(queries='queries.fna',truth='query_truth.json',supplement='supplement.faa',labels='supplement_labels.json',excluded='excluded_species.json',hashes='all_query_protein_hashes.json',audit='reference_audit.json',downloads='download_manifest.json').items()},host_selection_performed=False)

def search_args(diamond,query,db,output,letters):
    return [diamond,'blastx','--query',str(query),'--db',str(db),'--out',str(output),'--compress','1','--very-sensitive','--block-size','0.5','--index-chunks','8','--threads','16','--max-target-seqs','0','--max-hsps','1','--evalue','1e-5','--dbsize',str(letters),'--outfmt','6','qseqid','sseqid','staxids','bitscore','length','qstart','qend','qlen','pident','evalue','full_sseq']

def search_nr(p,d):
    v=prior(p,'prepare');a=v['outputs'];audit=read(a['audit']);excluded=read(a['excluded']);need(identity(p['nr']['path'])==p['nr']['identity'],'NR changed')
    args=search_args(p['tools']['diamond']['path'],a['queries']['path'],p['nr']['path'],d/'hits.tsv',audit['nr_letters']);args+=['--taxon-exclude',','.join(map(str,excluded))];command(args,d,'nr_search')
    need(identity(p['nr']['path'])==p['nr']['identity'],'NR changed during search');return dict(outputs=dict(hits=ref(d/'hits.tsv.gz')),host_selection_performed=False)

def search_close(p,d):
    v=prior(p,'prepare');a=v['outputs'];audit=read(a['audit']);diamond=p['tools']['diamond']['path'];db=d/'close'
    command([diamond,'makedb','--in',a['supplement']['path'],'--db',str(db),'--threads','16'],d,'close_makedb')
    # staxids are not available for this unannotated local index. The bound ID->taxon map supplies them.
    args=search_args(diamond,a['queries']['path'],db,d/'hits.tsv',audit['nr_letters']);args[args.index('staxids')]='slen';command(args,d,'close_search')
    return dict(outputs=dict(hits=ref(d/'hits.tsv.gz')),host_selection_performed=False)

def parse_hits(path,truth,tax,excluded,hashes,labels=None):
    scores=collections.defaultdict(list);seen=collections.Counter();audit=collections.Counter()
    opener=gzip.open if str(path).endswith('.gz') else open
    with opener(path,'rt') as f:
        for line in f:
            a=line.rstrip('\n').split('\t');need(len(a)==11,'Unexpected DIAMOND hit fields');qid,sid,tids=a[:3];need(qid in truth,'Unknown query');seen[qid]+=1
            bits,span,start,end,qlen,pid,ev=map(float,a[3:10]);seq=a[10].upper();need(all(math.isfinite(x) for x in [bits,span,start,end,qlen,pid,ev]) and bits>0 and span>0 and qlen==truth[qid]['nucleotides'] and 0<pid<=100 and ev>=0,'Invalid numeric search evidence')
            if hkey(seq) in hashes:audit['identical_query_protein_hit_removed']+=1;continue
            if labels is not None:
                need(sid in labels,'Unknown supplementary subject');r=labels[sid];need(hkey(seq)==r['protein_sha'],'Supplementary full sequence differs');taxids=[r['taxid']]
            else:taxids=[int(x) for x in re.split('[;,]',tids) if x.isdigit()]
            infos=[tax.label(t) for t in taxids]
            if any(set(tax.lineage(t))&excluded for t in taxids):audit['heldout_species_association_hit_removed']+=1;continue
            groups={x[0] for x in infos};group=next(iter(groups)) if len(groups)==1 and None not in groups else 'unknown_or_mixed'
            if group=='unknown_or_mixed':audit['unknown_or_mixed_hit_retained_as_competitor']+=1
            scores[qid].append(dict(group=group,bits=bits,span=span,coverage=abs(end-start+1)/qlen))
    capped=set();audit['hit_cap_censored_queries']=0;audit['maximum_reported_hits_per_query']=max(seen.values(),default=0);audit['queries_with_at_least200reported_hits']=sum(n>=200 for n in seen.values())
    return scores,capped,dict(audit)

def evaluate(truth,scores,capped,partition,rule,size=120,subset=None):
    selected={q:r for q,r in truth.items() if r['partition']==partition and r['amino_acids']==size and (subset is None or subset(r))};need(selected,'Empty evaluation cohort')
    pred={q:'unresolved' if q in capped else assign(scores.get(q,[]),**rule) for q in selected};out=metrics({q:r['group'] for q,r in selected.items()},pred);out['species']=len({r['species'] for r in selected.values()});out['positive_species']=len({r['species'] for r in selected.values() if r['group']=='Rhodophyta'});return out

def summarize(p,d):
    pv=prior(p,'prepare');nv=prior(p,'search_nr');cv=prior(p,'search_close');a=pv['outputs'];truth=read(a['truth']);labels=read(a['labels']);excluded=set(read(a['excluded']));hashes=set(read(a['hashes']));readiness=read(p['taxonomy_readiness']);tax=Taxonomy(Path(readiness['taxonomy_files'][0]['path']).parent)
    for item in readiness['taxonomy_files']:need(identity(item['path'])==item['identity'] and sha(item['path'])==item['sha256'],'Taxonomy changed before summarization')
    nr,nc,na=parse_hits(nv['outputs']['hits']['path'],truth,tax,excluded,hashes);close,cc,ca=parse_hits(cv['outputs']['hits']['path'],truth,tax,excluded,hashes,labels)
    enriched={q:nr.get(q,[])+close.get(q,[]) for q in truth};reports={}
    for label,scores,capped in [('NR_only',nr,nc),('NR_plus_close_red_algae',enriched,nc|cc)]:
        grid=[]
        for span in [30,60,100]:
            for coverage in [.5,.8]:
                for margin in [0,.02,.05,.1,.2]:
                    rule=dict(span=span,coverage=coverage,margin=margin);grid.append(dict(rule=rule,tuning=evaluate(truth,scores,capped,'tune',rule)))
        candidates=[x for x in grid if x['tuning']['host_precision'] is not None and x['tuning']['host_precision']>=.95 and x['tuning']['host_recall'] is not None and x['tuning']['host_recall']>=.5]
        chosen=max(candidates,key=lambda x:(x['tuning']['host_recall'],x['tuning']['host_precision'],-x['tuning']['unresolved_fraction'])) if candidates else None
        reports[label]=dict(tuning_grid=grid,selected_on_tuning=chosen,heldout=evaluate(truth,scores,capped,'heldout',chosen['rule']) if chosen else None,secondary_60aa=evaluate(truth,scores,capped,'heldout',chosen['rule'],60) if chosen else None)
        if chosen:
            for name,fn in [('close_orders',lambda r:bool(r.get('close_order'))),('secondary_plastid_lineages',lambda r:r.get('secondary_plastid_lineage_flag',False)),('organelle_flagged',lambda r:r.get('organellar_title_flag',False))]:
                if any(r['partition']=='heldout' and r['amino_acids']==120 and fn(r) for r in truth.values()):reports[label][name]=evaluate(truth,scores,capped,'heldout',chosen['rule'],subset=fn)
    put(d/'calibration_report.json',dict(target='Rhodophyta-associated',target_taxid=2763,reference_audit=a['audit'],comparisons=reports,hit_audit=dict(NR=na,close=ca),primary_test='120aa synonymous coding fragments; tuning rule frozen before heldout evaluation; 60aa is secondary',status='candidate_rules_pending_review' if reports['NR_plus_close_red_algae']['selected_on_tuning'] else 'no_supported_operating_point',host_selection_ready=False,host_assignments_performed=False,limitations=['No species-confirmed B.gelatinosum or nuclear-host purity claim.','Species-disjoint benchmark, but gene families and synthetic coding fragments are not independent natural transcripts. Wilson intervals are descriptive protein-query intervals, not species-cluster confidence limits.','Positive/negative benchmark balance differs from the environmental assembly; reported precision is not guaranteed deployment precision.','References unflagged for organelles are not proven nuclear. Shared red-plastid ancestry remains an ambiguity.','No UTR/chimera/abundance calibration; no project transcripts selected or discarded.','Current project annotation top10percent/multiple-HSP outputs differ from this all-significant-target/topHSP calibration; no automatic threshold transfer.','NR-only and enriched rules each frozen on tuning before reporting heldout; no choosing a final rule by heldout performance.','All native significant targets are reported without the old200subject cap. DIAMOND is heuristic; this is not proof of exhaustive biological similarity.']))
    return dict(outputs=dict(report=ref(d/'calibration_report.json')),host_selection_performed=False,biological_rule_accepted=False)

if __name__=='__main__':
    cli=argparse.ArgumentParser();cli.add_argument('plan');cli.add_argument('sha256');cli.add_argument('role',choices=['prepare','search_nr','search_close','summarize']);x=cli.parse_args();stage(dict(path=x.plan,sha256=x.sha256),x.role,globals()[x.role])
