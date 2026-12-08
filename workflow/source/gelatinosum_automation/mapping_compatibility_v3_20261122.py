"""Audit exported Salmon1.10.3 placements against explicit mate/strand geometry.

Original SAM bytes remain immutable; retained records keep order, sequence,
quality, alignment coordinates and tags. No read deduplication or score filter.
"""
import collections,hashlib,json
from pathlib import Path

def need(x,message):
 if not x:raise RuntimeError(message)
def decode(line):
 f=line.rstrip('\r\n').split('\t');need(len(f)>=11,'Malformed exported SAM');flag=int(f[1]);return f,flag
def normalize_native_R2_orphan(line,kind):
 f,flag=decode(line)
 if kind=='paired' and flag&1 and flag&8 and flag&128 and not flag&4:
  # Pinned Salmon1.10.3/Pufferfish SAMWriter: orphan qa.fwd is
  # written to flags2 bit0x20; flags2 bit0x10 uses qa.mateIsFwd.
  # SEQ/QUAL were already oriented using qa.fwd; never change them.
  fixed=(flag&~(16|32))|(16 if flag&32 else 0)
  if fixed!=flag:
   f[1]=str(fixed);return '\t'.join(f)+'\n',True
 return line,False

def placements(lines,kind):
 it=iter(lines)
 for line in it:
  if line.startswith('@'):yield [line],True;continue
  f,flag=decode(line)
  if flag&4:yield [line],False;continue
  if kind!='paired':
   need(not flag&1,'Single-end source was already paired');yield [line],False;continue
  need(flag&1 and bool(flag&64)!=bool(flag&128),'Paired source lost mate identity')
  if flag&8:yield [line],False;continue
  need(flag&2,'Nonconcordant mapped pair');b=next(it,None);need(b is not None,'Missing adjacent mapping mate');g,bf=decode(b)
  need(g[0]==f[0] and g[2]==f[2] and bf&1 and bf&2 and not bf&(4|8) and bool(flag&64)!=bool(bf&64),'Invalid native adjacent placement')
  need(f[7]==g[3] and g[7]==f[3] and f[6] in ['=',g[2]] and g[6] in ['=',f[2]],'Nonreciprocal placement')
  yield [line,b],False

def compatible(lines,kind,geometry='bam'):
 f,flag=decode(lines[0])
 if flag&4:return False
 if kind!='paired':return (not bool(flag&16)) if kind=='orphan_R1' else bool(flag&16)
 if flag&8:return (bool(flag&64) and not bool(flag&16)) or (bool(flag&128) and bool(flag&16))
 g,bf=decode(lines[1]);r1,r2=(f,g) if flag&64 else (g,f);a,b=int(r1[1]),int(r2[1])
 if a&16 or not b&16:return False
 if geometry=='strand':return True
 if geometry=='native5prime':return int(r1[3])<=int(r2[3])+len(r2[9])
 need(geometry=='bam','Unknown geometry');return int(r1[3])<=int(r2[3])

def filter_export(source,destination,kind,geometry='bam'):
 raw=set();kept=set();seen=set();last=None;counts=collections.Counter();hraw=hashlib.sha256();hkeep=hashlib.sha256();discard=hashlib.sha256()
 with Path(source).open(newline='') as inp,Path(destination).open('x',newline='') as out:
  for lines,header in placements(inp,kind):
   for line in lines:hraw.update(line.encode())
   if header:out.writelines(lines);continue
   name=lines[0].split('\t',1)[0]
   if name!=last:need(name not in seen,'Export fragment groups not contiguous');seen.add(name);last=name
   if not int(lines[0].split('\t')[1])&4:raw.add(name)
   else:counts['unmapped_records']+=len(lines)
   counts['raw_records']+=len(lines);counts['raw_placements']+=1
   normalized=[]
   for line in lines:
    fixed,changed=normalize_native_R2_orphan(line,kind);normalized.append(fixed);counts['native_R2_orphan_flag_corrections']+=int(changed)
   if compatible(normalized,kind,geometry):
    kept.add(name);out.writelines(normalized);counts['retained_records']+=len(lines);counts['retained_placements']+=1
    for line in normalized:hkeep.update(line.encode())
   else:
    counts['excluded_records']+=len(lines);counts['excluded_placements']+=1
    for line in lines:discard.update(line.encode())
 need(counts['raw_records']==counts['retained_records']+counts['excluded_records'],'Placement record conservation failed')
 return dict(kind=kind,geometry=geometry,raw_fragments=len(raw),retained_fragments=len(kept),excluded_only_fragments=len(raw-kept),counts=dict(counts),raw_file_sha256=hraw.hexdigest(),retained_record_sha256=hkeep.hexdigest(),excluded_record_sha256=discard.hexdigest())
