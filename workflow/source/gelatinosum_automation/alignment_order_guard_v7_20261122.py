"""Check the record order required by the pinned native paired BAM parser."""
import subprocess
from pathlib import Path
def require(x,message):
    if not x:raise RuntimeError(message)
def inspect_order(lines):
    it=iter(lines);seen=set();last=None;pairs=0;orphans=0;records=0
    for line in it:
        if line.startswith('@'):continue
        a=line.rstrip('\n').split('\t');require(len(a)>=11,'Invalid SAM record');flag=int(a[1]);name=a[0]
        require(flag&1 and not flag&4 and bool(flag&64)!=bool(flag&128),'Invalid mapped fragment flags')
        if name!=last:
            require(name not in seen,'Fragment alignment group is not contiguous');seen.add(name);last=name
        records+=1
        if flag&8:
            require(not flag&2,'An orphan cannot be a proper pair');orphans+=1;continue
        require(flag&2,'Mapped pair is not marked concordant');nextline=next(it,None);require(nextline is not None,'Missing adjacent alignment mate');b=nextline.rstrip('\n').split('\t');require(len(b)>=11,'Invalid adjacent SAM mate');bf=int(b[1]);records+=1
        require(b[0]==name and b[2]==a[2] and bf&1 and bf&2 and not bf&(4|8) and bool(flag&64)!=bool(bf&64) and bool(flag&128)!=bool(bf&128),'Paired placement adjacency was changed')
        require(a[7]==b[3] and b[7]==a[3] and a[6]in['=',b[2]]and b[6]in['=',a[2]],'Reciprocal mate coordinates differ');pairs+=1
    require(bool(seen),'Empty mapped fragment input');return dict(mapped_fragments=len(seen),paired_placements=pairs,orphan_placements=orphans,sam_records=records,invalid_adjacent_placements=0,fragment_groups_contiguous=True)
def audit_bam(samtools,bam,folder,label,put):
    argv=[samtools,'view',str(bam)];put(Path(folder)/(label+'.command.json'),dict(argv=argv))
    with (Path(folder)/(label+'.log')).open('xb') as errorlog:
        p=subprocess.Popen(argv,stdout=subprocess.PIPE,stderr=errorlog,text=True)
        try:result=inspect_order(p.stdout);p.stdout.close();code=p.wait();require(code==0,'BAM export failed')
        except BaseException:
            p.kill();p.wait();raise
    put(Path(folder)/(label+'.return.json'),dict(returncode=code));put(Path(folder)/(label+'.audit.json'),result);return result
