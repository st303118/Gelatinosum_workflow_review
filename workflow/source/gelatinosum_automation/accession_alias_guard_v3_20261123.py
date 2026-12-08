"""Preserve exact frozen-database accession versions; never guess a version."""
import hashlib
class AliasAudit:
 def __init__(self):self.oids={};self.aliases=set();self.h=hashlib.sha256();self.rows=0
 def add(self,oid,alias,length,catalog):
  if type(oid)is not int or oid<0 or not alias or type(length)is not int or length<=0:raise RuntimeError('Malformed native alias metadata')
  if alias in self.aliases:raise RuntimeError('Duplicate frozen accession version')
  if catalog is None:raise RuntimeError('Native alias has no verified sequence catalogue record')
  encoding,matched,taxid,oldoid,seqsha=catalog
  if oldoid!=oid or not seqsha or len(seqsha)!=64:raise RuntimeError('Frozen accession version/object identity differs')
  key=(length,seqsha)
  if oid in self.oids and self.oids[oid]!=key:raise RuntimeError('Aliases disagree on exact protein sequence')
  self.oids[oid]=key;self.aliases.add(alias);self.rows+=1;self.h.update(f'{oid}\t{alias}\t{length}\n'.encode());return (alias,encoding,matched,taxid,oid,seqsha)
 def verify(self,rc,expected):
  out=dict(rows=self.rows,unique_OIDs=len(self.oids),total_unique_OID_residues=sum(a[0]for a in self.oids.values()),metadata_sha256=self.h.hexdigest())
  if rc!=0 or self.rows!=expected['rows'] or len(self.aliases)!=expected['unique_accessions']:raise RuntimeError('Incomplete native alias extraction')
  if len(self.oids)!=expected['unique_OIDs'] or min(self.oids)!=0 or max(self.oids)!=expected['unique_OIDs']-1:raise RuntimeError('Incomplete physical object coverage')
  if out['total_unique_OID_residues']!=expected['total_unique_OID_residues'] or out['metadata_sha256']!=expected['output_sha256']:raise RuntimeError('Frozen alias metadata/residue identity differs')
  return out
