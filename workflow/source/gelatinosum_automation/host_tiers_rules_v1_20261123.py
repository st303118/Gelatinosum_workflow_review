"""Conservative draft origin tiers from existing homology; no sequence removal."""
import collections,hashlib,math,re
from calibration_summary_stream_v1_20261123 import SufficientHits
from redalgal_reference_calibration_v2_20261122 import assign
RULE=dict(span=30,coverage=.5,margin=0)
RISK=re.compile(r'chloroplast|mitochond|plastid|cyanelle|apicoplast|photosystem|photosynthetic reaction cent|ribulose.{0,30}carboxylase|\bsecy\b|cytochrome b6|plastocyanin',re.I)
TIERS=('core','probable','unresolved','confident_non_target')
def need(x,m):
 if not x:raise RuntimeError(m)
def accession(s):
 a=s.split('|');return a[1] if len(a)>2 and a[0] in ('sp','tr') else s.split('.')[0]
def parse_row(line,lengths,classify):
 a=line.rstrip('\n').split('\t',13);need(len(a)==14,'Expected14homologyfields');q,s=a[:2];need(q in lengths,'Unknown transcript in hit file')
 vals=[float(x) for x in a[3:13]];need(all(math.isfinite(x) for x in vals),'Nonfinite evidence');pid,span,qlen,slen,qs,qe,ss,se,ev,bits=vals
 need(0<=pid<=100 and span>0 and qlen==lengths[q] and slen>0 and all(x.is_integer() for x in [span,qlen,slen,qs,qe,ss,se]) and 1<=min(qs,qe)<=max(qs,qe)<=qlen and 1<=min(ss,se)<=max(ss,se)<=slen and ev>=0 and bits>0,'Invalid coordinates/counts/search evidence')
 tids=[]
 for t in re.split('[;,]',a[2]):
  if t in ('','-','0','N/A'):continue
  need(t.isdigit() and int(t)>0,'Malformed taxid');tids.append(int(t))
 infos=[classify(t) for t in tids];groups={x for x in infos if x is not None};group=next(iter(groups)) if len(groups)==1 and len(infos)>0 and all(x is not None for x in infos) else 'unknown_or_mixed'
 return q,dict(subject=s,group=group,any_red='Rhodophyta' in infos,taxids=sorted(set(tids)),bits=bits,span=span,coverage=(abs(qe-qs)+1)/qlen,legacy_coverage=abs(qe-qs+1)/qlen,qs=int(qs),qe=int(qe),ss=int(ss),se=int(se),evalue=ev,title_risk=bool(RISK.search(a[13])),accession=accession(s))
def witness(h):return {k:h[k] for k in ('group','bits','span','coverage')}
class Query:
 def __init__(self):self.subjects={};self.all=SufficientHits();self.rows=0;self.any_red=False;self.tied_geometry=False
 def add(self,h):
  self.rows+=1;self.any_red|=h['any_red'];self.all.add('q',witness(h));old=self.subjects.get(h['subject'])
  if old is not None:
   need((old['taxids'],old['group'])==(h['taxids'],h['group']),'Taxonomy changed between HSPs of same target')
   if old['bits']==h['bits'] and any(old[k]!=h[k] for k in ('qs','qe','ss','se')):self.tied_geometry=True
  if old is None or h['bits']>old['bits']:self.subjects[h['subject']]=h
 def result(self,kind):
  hs=list(self.subjects.values());comp=SufficientHits();legacy=SufficientHits()
  for h in hs:
   comp.add('q',witness(h));v=witness(h);v['coverage']=h.get('legacy_coverage',h['coverage']);legacy.add('q',v)
  scores=comp.scores().get('q',[]);candidate=assign(scores,**RULE);allcandidate=assign(self.all.scores().get('q',[]),**RULE);globalbest=max((h['bits'] for h in hs),default=0);near=[h for h in hs if h['bits']>=.9*globalbest-1e-8];eligible=[h for h in hs if h['span']>=30 and h['coverage']>=.5];best=max(eligible,key=lambda h:h['bits']) if eligible else None
  return dict(rows=self.rows,subjects=len(hs),any_red_hit=self.any_red,exclusive_red_subject=any(h['group']=='Rhodophyta' for h in hs),candidate=candidate,all_HSP_candidate=allcandidate,HSP_policy_dependent=candidate!=allcandidate,coverage_policy_dependent=candidate!=assign(legacy.scores().get('q',[]),**RULE),best_HSP_geometry_tie=self.tied_geometry,global_bits=globalbest,eligible_best=best,near_groups=sorted({h['group'] for h in near}),title_organelle_risk=any(h['title_risk'] for h in near),NR_window_sufficient=kind!='nr' or bool(best and best['bits']>=.9*globalbest-1e-8),subject_cap_possible=kind=='swissprot' and len(hs)>=50,swiss_accessions=sorted({h['accession'] for h in near}) if kind=='swissprot' else [],score_witnesses=scores)
def empty(kind):return Query().result(kind)
def classify_tier(nr,sw,orf_count,compartment_flags):
 reasons=[];groups=set(nr['near_groups'])|set(sw['near_groups']);red=nr['candidate']=='Rhodophyta' or sw['candidate']=='Rhodophyta';risk=nr['title_organelle_risk'] or sw['title_organelle_risk'] or compartment_flags['non_nuclear']
 if risk:reasons.append('organellar_or_shared_plastid_risk')
 if nr['HSP_policy_dependent'] or sw['HSP_policy_dependent']:reasons.append('HSP_policy_dependent')
 if nr.get('coverage_policy_dependent') or sw.get('coverage_policy_dependent'):reasons.append('legacy_vs_coordinate_coverage_dependent')
 if nr['best_HSP_geometry_tie'] or sw['best_HSP_geometry_tie']:reasons.append('best_HSP_geometry_ambiguous')
 if orf_count>1:reasons.append('multiple_ORFs_require_reconstruction_review')
 if red and any(g not in ('Rhodophyta',) for g in groups):reasons.append('near_best_conflicting_or_unknown_lineage')
 if nr['candidate'] not in ('unresolved','unknown_or_mixed') and sw['candidate'] not in ('unresolved','unknown_or_mixed',nr['candidate']):reasons.append('NR_Swiss_lineage_conflict')
 if nr['candidate'] not in ('unresolved','unknown_or_mixed') and any(g!=nr['candidate'] for g in sw['near_groups']):reasons.append('near_best_cross_source_origin_ambiguity')
 if red and nr['candidate']=='Rhodophyta' and not nr['NR_window_sufficient']:reasons.append('NR_score_window_insufficient_for_eligible_winner')
 if compartment_flags.get('orf_geometry_conflict'):reasons.append('homology_ORF_orientation_or_interval_conflict')
 if reasons:tier='unresolved';lineage='unresolved'
 elif red:
  lineage='Rhodophyta';strong=nr['candidate']=='Rhodophyta' and nr['near_groups']==['Rhodophyta'] and nr['NR_window_sufficient'] and sw['candidate']=='Rhodophyta' and sw['near_groups']==['Rhodophyta'] and not sw['subject_cap_possible'] and orf_count==1 and compartment_flags.get('orf_concordant',True) and compartment_flags['all_near_swiss_sequence_matched']
  tier='core' if strong else 'probable';reasons=['concordant_informative_reported_evidence' if strong else 'positive_red_algal_evidence_with_support_limitations']
 elif nr['candidate'] not in ('Rhodophyta','unresolved','unknown_or_mixed') and nr['near_groups']==[nr['candidate']] and nr['NR_window_sufficient']:
  tier='confident_non_target';lineage=nr['candidate'];reasons=['positive_consistent_alternative_lineage']
 else:tier='unresolved';lineage='unresolved';reasons=['insufficient_or_ambiguous_origin_evidence']
 # Nuclear eligibility needs explicit positive genomic encoding metadata.
 nuclear=tier=='core' and compartment_flags['explicit_nuclear'] and not risk
 return dict(tier=tier,lineage=lineage,reason_codes=reasons,compartment='non_nuclear_or_shared_plastid_risk' if risk else 'explicit_nuclear_reference_support' if compartment_flags['explicit_nuclear'] else 'unknown',nuclear_expression_eligible=nuclear,confidence_scope='provisional_broad_lineage_evidence_not_species_or_purity_probability')
