"""Rebuild the review figures from the included tables; no statistical fits."""
from pathlib import Path
import csv,math,statistics
import plotting as pl
ROOT=Path(__file__).resolve().parents[1];pl.W=ROOT
read=lambda p:list(csv.DictReader(open(ROOT/p),delimiter='\t'))
S=['H1','H2','H7','H8','M2','M6','M7','M8','L2','L3','L7','L8']
for p in ['01_read_composition/figures','02_nuclear_candidates/figures','04_calibration/figures']:(ROOT/p).mkdir(exist_ok=True)
# All-input read denominators, including ambiguous and absent compatible mappings.
a={r['sample_id']:r for r in read('01_read_composition/data/all12_input_read_and_fragment_counts.tsv') if r['unit']=='individual_reads'}
keys=['Rhodophyta_hit','other_lineage_supported','taxonomically_unresolved','cross_class_ambiguous','no_compatible_mapping'];colors=['#008577','#6A8C9F','#BFC2C5','#B89467','#ECEEEF'];labels=['Rhodophyta-hit only','Other-lineage only','Unresolved only','Cross-class alternatives','No compatible mapping']
c=pl.Chart('01_read_composition/figures/read_composition',720,430);c.text(48,31,'Read-level composition across the twelve libraries',15,bold=True)
x0,y0,ww,hh=57,72,612,240
for t in [0,25,50,75,100]:
 y=y0+hh*(1-t/100);c.line([(x0,y),(x0+ww,y)],'#DCE1E3',.45);c.text(x0-9,y+3,str(t),8,anchor='end')
for i,s in enumerate(S):
 r=a[s];den=int(r['input_units']);assert sum(int(r[k]) for k in keys)==den;xx=x0+i*51+10;bottom=y0+hh
 for k,col in zip(keys,colors):
  h=hh*int(r[k])/den;bottom-=h;c.rect(xx,bottom,30,h,col)
 c.text(xx+15,y0+hh+16,s,9,anchor='middle')
for x,lab in [(159,'High light'),(363,'Medium light'),(567,'Low light')]:c.text(x,58,lab,10,bold=True,anchor='middle')
c.text(57,352,'Percent of all corrected input individual reads',9)
for i,(lab,col) in enumerate(zip(labels,colors)):
 x=57+(i%3)*213;y=376+(i//3)*19;c.rect(x,y-8,10,8,col,border='#8A9598');c.text(x+15,y,lab,8)
c.text(57,418,'Mapping support for annotation classes; not species confirmation or organism abundance.',8,color='#536469');c.save()
# Putative nuclear LHC count precision: all fifteen candidates, all twelve libraries.
ann=read('02_nuclear_candidates/data/nuclear_LHC_quantification_review.tsv');ids=[r['transcript_id'] for r in ann];bi={(r['transcript_id'],r['sample_id']):r for r in read('02_nuclear_candidates/data/candidate_bootstrap_by_library.tsv')};assert len(bi)==180
c=pl.Chart('02_nuclear_candidates/figures/nuclear_LHC_coverage',970,470);c.text(30,28,'Putative nuclear light-harvesting candidates: coverage and uncertainty',14,bold=True);x1,x2=227,607;cell=25;yy=99;rh=18
c.text(x1+150,55,'Salmon estimated fragments',11,bold=True,anchor='middle');c.text(x2+150,55,'Bootstrap coefficient of variation',11,bold=True,anchor='middle')
mx=max(math.log10(1+float(r['point_count'])) for r in bi.values())
def rgb(v,hi):
 lo=(246,249,249);return '#'+''.join(f'{round(a+(b-a)*v):02x}' for a,b in zip(lo,hi))
for x in [x1,x2]:
 for j,s in enumerate(S):c.text(x+j*cell+cell/2,86,s,8,anchor='middle')
for i,t in enumerate(ids):
 y=yy+i*rh;c.text(30,y+12,t.replace('TRINITY_',''),7.9)
 for j,s in enumerate(S):
  r=bi[t,s];v=math.log10(1+float(r['point_count']))/mx;c.rect(x1+j*cell,y,cell-1,rh-1,rgb(v,(0,111,105)))
  cv=r['bootstrap_CV'];col='#D4D7D8' if not cv else rgb(min(float(cv),1),(182,61,49));c.rect(x2+j*cell,y,cell-1,rh-1,col)
for x,label,hi,scale in [(x1,'log10(1 + estimated fragments)',(0,111,105),mx),(x2,'CV; values above1 use the darkest shade',(182,61,49),1)]:
 for j in range(100):c.rect(x+j*2.1,389,2.1,10,rgb(j/99,hi))
 for j in [0,25,50,75,100]:c.text(x+j*2.1,411,f'{scale*j/100:.2g}',7.5,anchor='middle')
 c.text(x,430,label.replace('above1','above 1'),8)
c.rect(x2+225,389,9,10,'#D4D7D8');c.text(x2+239,398,'CV undefined',7)
c.text(30,454,'Fifteen transcripts occupy ten native groups. Bootstrap precision does not establish nuclear origin, DE or adequate detection power.',8,color='#536469');c.save()
# Matched known-signal calibration data; do not mix the separate held-out voom experiment.
a=read('04_calibration/data/known_signal_calibration.tsv');c=pl.Chart('04_calibration/figures/calibration_warning',720,420);c.text(50,30,'Known-signal simulation: false-discovery calibration',15,bold=True);c.text(50,50,'The detection-rate simulations are not validated power estimates.',10,color='#A83C32')
x0,y0,ww,hh=65,80,590,226
for t in [0,10,20,30,40,50,60,70]:
 y=y0+hh*(1-t/70);c.line([(x0,y),(x0+ww,y)],'#DCE1E3',.45);c.text(x0-9,y+3,str(t),8,anchor='end')
for i,contrast in enumerate(['H_vs_M','L_vs_M','H_vs_L']):
 x=x0+50+i*195
 for j,(method,col) in enumerate([('original_Wald','#4E7F93'),('edgeR_QL','#B88C56')]):
  r=next(z for z in a if z['contrast']==contrast and z['method']==method);v=100*float(r['mean_false_discovery_proportion']);h=hh*v/70;xx=x+j*49;c.rect(xx,y0+hh-h,34,h,col);c.text(xx+17,y0+hh-h-7,f'{v:.1f}',9,anchor='middle');lo=100*float(r['MC95_low']);hi=100*float(r['MC95_high']);c.line([(xx+17,y0+hh*(1-lo/70)),(xx+17,y0+hh*(1-hi/70))],'#333333',.8)
 c.text(x+41,y0+hh+18,contrast.replace('_vs_',' / ').replace('H','High').replace('M','Medium').replace('L','Low'),9,anchor='middle')
y=y0+hh*(1-5/70);c.line([(x0,y),(x0+ww,y)],'#A83C32',1);c.text(x0+ww+3,y+3,'5%',8,color='#A83C32');c.text(65,352,'Mean simulated false-discovery proportion (%)',9)
for x,lab,col in [(65,'Original DESeq2 Wald','#4E7F93'),(286,'Robust edgeR QL','#B88C56')]:c.rect(x,369,10,8,col);c.text(x+16,377,lab,9)
c.text(65,397,'100 matched datasets per comparison; error bars: 95% Monte Carlo intervals.',8);c.text(65,412,'Conditional on the generator. These rates do not estimate the false fraction among the real283 transcripts.'.replace('real283','real 283'),8,color='#536469');c.save()
print('Rebuilt three review figures with source-table checks')
