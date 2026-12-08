"""Exact sufficient-hit reduction for the frozen calibration summary rule grid.

Keep each lineage's global maximum and maximum eligible hit for every existing
span/coverage cell. Global competitors must survive even when ineligible to win.
The frozen assign/evaluate/report functions remain unchanged; no search runs.
"""
import collections,contextlib,functools,gzip,hashlib,io,json,math,re,time
from pathlib import Path
SPANS=(30,60,100)
COVERAGES=(.5,.8)
CELLS=tuple((s,c) for s in SPANS for c in COVERAGES)
GROUPS=(('Rhodophyta',2763),('stramenopiles',33634),('green_plants',33090),('fungi',4751),('animals',33208),('bacteria',2),('archaea',2157),('other_eukaryotes',2759))
def need(x,message):
 if not x:raise RuntimeError(message)
class SufficientHits:
 def __init__(self):self.data={}
 def add(self,q,hit):
  cells=self.data.setdefault(q,{}).setdefault(hit['group'],[None]*7)
  eligible=[0]+[i+1 for i,(s,c) in enumerate(CELLS) if hit['span']>=s and hit['coverage']>=c]
  for i in eligible:
   if cells[i] is None or hit['bits']>cells[i]['bits']:cells[i]=hit
 def scores(self):
  out={}
  for q,groups in self.data.items():
   hits={}
   for cells in groups.values():
    for h in cells:
     if h is not None:hits[(h['group'],h['bits'],h['span'],h['coverage'])]=h
   out[q]=list(hits.values())
  return out
 def retained_slots(self):return sum(sum(h is not None for h in cells) for groups in self.data.values() for cells in groups.values())

class DigestReader(io.RawIOBase):
 def __init__(self,raw):super().__init__();self.raw=raw;self.hash=hashlib.sha256();self.bytes_read=0
 def readable(self):return True
 def readinto(self,b):
  n=self.raw.readinto(b)
  if n:self.hash.update(memoryview(b)[:n]);self.bytes_read+=n
  return n

@contextlib.contextmanager
def hashed_lines(path):
 with Path(path).open('rb') as raw:
  digest=DigestReader(raw)
  with io.BufferedReader(digest,buffer_size=1024**2) as buffered:
   if str(path).endswith('.gz'):
    with gzip.GzipFile(fileobj=buffered,mode='rb') as decompressed:
     with io.TextIOWrapper(decompressed) as text:yield text,digest
   else:
    with io.TextIOWrapper(buffered) as text:yield text,digest

def parse_hits_stream(path,truth,tax,excluded,hashes,labels=None,expected_sha256=None,progress=None):
 before=Path(path).stat();size=before.st_size;compact=SufficientHits();seen=collections.Counter();audit=collections.Counter();rows=0;began=time.monotonic()
 @functools.lru_cache(maxsize=200000)
 def classify(t):
  lineage=set(tax.lineage(t));return next((name for name,tid in GROUPS if tid in lineage),None),bool(lineage&excluded)
 with hashed_lines(path) as (lines,digest):
  for line in lines:
   a=line.rstrip('\n').split('\t');need(len(a)==11,'Unexpected DIAMOND hit fields');qid,sid,tids=a[:3];need(qid in truth,'Unknown query');seen[qid]+=1;rows+=1
   bits,span,start,end,qlen,pid,ev=map(float,a[3:10]);seq=a[10].upper();need(all(math.isfinite(x) for x in [bits,span,start,end,qlen,pid,ev]) and bits>0 and span>0 and qlen==truth[qid]['nucleotides'] and 0<pid<=100 and ev>=0,'Invalid numeric search evidence')
   protein_hash=hashlib.sha256(seq.encode()).hexdigest()
   if protein_hash in hashes:audit['identical_query_protein_hit_removed']+=1
   else:
    if labels is not None:
     need(sid in labels,'Unknown supplementary subject');r=labels[sid];need(protein_hash==r['protein_sha'],'Supplementary full sequence differs');taxids=[r['taxid']]
    else:taxids=[int(x) for x in re.split('[;,]',tids) if x.isdigit()]
    infos=[classify(t) for t in taxids]
    if any(x[1] for x in infos):audit['heldout_species_association_hit_removed']+=1
    else:
     groups={x[0] for x in infos};group=next(iter(groups)) if len(groups)==1 and None not in groups else 'unknown_or_mixed'
     if group=='unknown_or_mixed':audit['unknown_or_mixed_hit_retained_as_competitor']+=1
     compact.add(qid,dict(group=group,bits=bits,span=span,coverage=abs(end-start+1)/qlen))
   if progress is not None and rows%500000==0:progress(dict(rows=rows,compressed_bytes_read=digest.bytes_read,compressed_size=size,retained_slots=compact.retained_slots(),queries_seen=len(seen),taxonomy_cache_entries=classify.cache_info().currsize,elapsed_seconds=time.monotonic()-began))
  checksum=digest.hash.hexdigest();need(digest.bytes_read==size,'Input checksum stream did not cover the entire file')
 after=Path(path).stat();need((before.st_ino,before.st_mode,before.st_size,before.st_mtime_ns)==(after.st_ino,after.st_mode,after.st_size,after.st_mtime_ns),'Search result changed while parsing')
 if expected_sha256 is not None:need(checksum==expected_sha256,'Completed search output checksum mismatch')
 audit['hit_cap_censored_queries']=0;audit['maximum_reported_hits_per_query']=max(seen.values(),default=0);audit['queries_with_at_least200reported_hits']=sum(n>=200 for n in seen.values())
 result=compact.scores();runtime=dict(rows=rows,compressed_bytes_read=size,compressed_sha256=checksum,retained_slots=compact.retained_slots(),retained_hits=sum(map(len,result.values())),queries_seen=len(seen),taxonomy_cache_entries=classify.cache_info().currsize,elapsed_seconds=time.monotonic()-began)
 if progress is not None:progress(dict(**runtime,parse_finished=True))
 return result,set(),dict(audit),runtime

def apply_summary(legacy,old_plan,receipts,parser,out):
 """Inject only prerequisite lookup and hit parser into one private legacy import."""
 original_prior=legacy.prior;original_parser=legacy.parse_hits
 try:
  legacy.prior=lambda _p,role:receipts[role]
  legacy.parse_hits=parser
  return legacy.summarize(old_plan,out)
 finally:legacy.prior=original_prior;legacy.parse_hits=original_parser
