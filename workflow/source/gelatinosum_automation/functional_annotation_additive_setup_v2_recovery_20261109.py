#!/usr/bin/env python3
"""Read-only adoption of exact installed annotation prefix after metadata failure.

The old failure stays failed. This source never solves or installs packages.
It binds the old195-package transaction and freshly inventories/verifies its
existing prefix, then emits a new adoption receipt in a new HOME namespace.
Reference preparation follows only actual successful adoption. All incomplete
attempts and partial downloads remain in place for separately reviewed recovery.
"""
import argparse, contextlib, datetime, fcntl, gzip, hashlib, json, os, re
from pathlib import Path
import stat, subprocess, tarfile, urllib.parse, urllib.request, uuid, sqlite3, time

R=Path('/scratch/stiwar30/Gelatinosum_RNASeq_fresh_20261028')
ENV=R/'envs/functional-annotation-20261109'
REF=R/'references/functional_annotation_fr02_20261109'
HOME=Path('/home/stiwar30/Gelatinosum_RNASeq_archive_20261029/history')
RECOVERY_HOME=HOME/'functional_annotation_fr02_recovery_20261109'
OLD_HOME=HOME/'functional_annotation_fr02_20261109'
OLD_WORKER_SHA='8fa6ab9e15f3e8a6a8552d80e81c8260ff27edc727fa451926c87632ce9398a4'
OLD_CONFIG_SHA='d254685f9f41009c34d9c9a9ac6b6aa149c195aa34f4309227075bcbb4950f7e'
OLD_JOB='786976'
PACKAGE_COUNT=195
PACKAGE_METADATA_CAP=16*1024**2
TOTAL_METADATA_CAP=64*1024**2
UID=1907640
SCHEMA='functional_annotation_additive_setup_v1'
HASH=re.compile(r'[0-9a-f]{64}')
NAMES={'transdecoder':'5.7.1','eggnog-mapper':'2.1.15','infernal':'1.1.5','hmmer':'3.4','blast':'2.16.0'}
HOSTS={'conda.anaconda.org','anaconda.org','api.anaconda.org','eggnog5.embl.de','ftp.ebi.ac.uk','ftp.ncbi.nlm.nih.gov'}
PINS=['python=3.10','transdecoder=5.7.1','eggnog-mapper=2.1.15','infernal=1.1.5','hmmer=3.4','diamond=2.0.15','blast=2.16.0']
INTERPRETER_OVERRIDES=['PYTHONPATH','PYTHONHOME','PERL5LIB','PERLLIB','PERL5OPT']
SITE_OVERRIDES={'PYTHONPATH':'/etc/python'}

def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def need(ok,message):
    if not ok:raise RuntimeError(message)
def encoded(v):return (json.dumps(v,sort_keys=True,indent=2)+'\n').encode()
def ident(p):
    s=Path(p).lstat();return dict(inode=s.st_ino,mode=s.st_mode,size=s.st_size,mtime_ns=s.st_mtime_ns)
def no_links(path):
    p=Path(path);need(p.is_absolute() and '..' not in p.parts,'Absolute canonical path required')
    for parent in [*reversed(p.parents),p]:
        if parent.exists() or parent.is_symlink():need(not parent.is_symlink(),'Symlink path refused: '+str(parent))
    return p

def mkdir(path):
    p=no_links(path);p.mkdir(parents=True,exist_ok=True,mode=0o750);need(p.is_dir(),'Expected setup directory');return p

def syncdir(path):
    fd=os.open(path,os.O_RDONLY|os.O_DIRECTORY)
    try:os.fsync(fd)
    finally:os.close(fd)

def exclusive(path,raw):
    path=no_links(path);fd=os.open(path,os.O_WRONLY|os.O_CREAT|os.O_EXCL|os.O_NOFOLLOW,0o440)
    with os.fdopen(fd,'wb') as f:f.write(raw);f.flush();os.fsync(f.fileno())
    syncdir(path.parent)

def digest(path,algorithm='sha256'):
    path=no_links(path);before=ident(path);need(stat.S_ISREG(before['mode']),'Regular file required')
    h=hashlib.new(algorithm);fd=os.open(path,os.O_RDONLY|os.O_NOFOLLOW)
    with os.fdopen(fd,'rb') as f:
        need(ident(path)==before,'File changed before hash')
        for block in iter(lambda:f.read(4*1024**2),b''):h.update(block)
    need(ident(path)==before,'File changed during hash');return h.hexdigest()

def bound_json(record,maxbytes=5000000):
    need(isinstance(record,dict) and HASH.fullmatch(record.get('sha256','')),'Exact JSON binding required')
    p=no_links(record.get('path',''));need(ident(p)['size']<=maxbytes,'Oversized metadata')
    need(digest(p)==record['sha256'],'Bound JSON checksum differs: '+str(p));return json.loads(p.read_bytes())

def relative(value):
    p=Path(value);need(not p.is_absolute() and p.parts and all(x not in ('','..','.') for x in p.parts),'Unsafe relative artifact path')
    return p

def validate_url(value):
    p=urllib.parse.urlsplit(value)
    need(p.scheme=='https' and p.hostname in HOSTS and not p.username and not p.password and not p.fragment,'Unapproved/non-HTTPS artifact URL')
    return value

def validate_artifact(a,package=False):
    need(isinstance(a,dict),'Artifact record required');validate_url(a.get('url',''))
    need(type(a.get('size'))is int and a['size']>0,'Exact positive artifact size required')
    strong=bool(HASH.fullmatch(a.get('sha256','')));md5=bool(re.fullmatch(r'[0-9a-f]{32}',a.get('md5','')))
    if package:need(strong,'Package SHA256 required')
    elif not(strong or md5):
        need(a.get('allow_no_upstream_checksum') is True and isinstance(a.get('checksum_limitation'),str) and a['checksum_limitation'].strip(),'Missing upstream checksum must be explicitly disclosed')
        need(isinstance(a.get('last_modified'),str) and a['last_modified'],'No-checksum reference requires frozen Last-Modified')
    relative(a.get('name',''))
    return a

def config(record):
    c=bound_json(record)
    need(c.get('schema')==SCHEMA and c.get('project_root')==str(R),'Wrong setup schema/project')
    need(c.get('environment_prefix')==str(ENV) and c.get('reference_root')==str(REF),'Wrong isolated setup namespace')
    h=no_links(c.get('receipt_root',''));need(h.is_relative_to(HOME) and h!=HOME,'Setup receipts must be in HOME history')
    need(h==RECOVERY_HOME/'setup','Recovery must use its new exact receipt namespace')
    cache=no_links(c.get('package_cache',''));need(cache.is_relative_to(REF) and cache!=REF,'Cache escaped isolated references')
    installer=c.get('installer',{});p=no_links(installer.get('path',''))
    need(HASH.fullmatch(installer.get('sha256','')) and p.is_absolute(),'Exact installer binding required')
    need(digest(p)==installer['sha256'],'Installer source changed')
    need(1<=c.get('installer_timeout_seconds',7200)<=14400,'Unbounded installer timeout')
    need(1<=c.get('solver_timeout_seconds',3600)<=14400,'Unbounded solver timeout')
    allowed=c.get('allowed_interpreter_overrides',{});need(isinstance(allowed,dict) and all(k in SITE_OVERRIDES and v==SITE_OVERRIDES[k] for k,v in allowed.items()),'Unreviewed interpreter override allowance')
    need(isinstance(c.get('recovery'),dict),'Exact recovery evidence bindings required')
    return c

def validate_packages(items):
    need(isinstance(items,list) and 1<=len(items)<=1500,'Frozen explicit package records required')
    seen={};found={}
    for a in items:
        validate_artifact(a,True)
        for k in ['name','version','build','subdir']:need(isinstance(a.get(k),str) and a[k],'Incomplete package identity')
        need(a['subdir'] in ('linux-64','noarch'),'Package platform differs')
        u=urllib.parse.urlsplit(a['url']);parts=u.path.split('/')
        need(u.hostname=='conda.anaconda.org' and len(parts)==4 and parts[1] in ('conda-forge','bioconda') and parts[2]==a['subdir'],'Package channel/platform URL differs')
        need(a['name'] not in seen,'Duplicate package name');seen[a['name']]=a;found[a['name']]=a['version']
    need(all(found.get(k)==v for k,v in NAMES.items()),'Scientific package versions differ')
    need(found.get('python','').startswith('3.10.'),'Python3.10 required')
    need(found.get('diamond')=='2.0.15','Pinned DIAMOND2.0.15 required')
    return items

def private_env(c):
    env=dict(os.environ)
    allowed=c.get('allowed_interpreter_overrides',{});need(isinstance(allowed,dict) and all(k in SITE_OVERRIDES and v==SITE_OVERRIDES[k] for k,v in allowed.items()),'Unreviewed interpreter override allowance')
    for key in INTERPRETER_OVERRIDES:need(not env.get(key) or env[key]==allowed.get(key),'Foreign interpreter override requires separate review: '+key)
    env['PATH']=str(ENV/'bin')+os.pathsep+env.get('PATH','/usr/bin:/bin');env['CONDA_PKGS_DIRS']=str(mkdir(c['package_cache']));env['MAMBA_ROOT_PREFIX']=str(REF/'mamba_root');env['CONDA_ENVS_PATH']=str(REF/'private_envs');env['CONDA_SUBDIR']='linux-64';env['PYTHONDONTWRITEBYTECODE']='1';env.setdefault('BASH_ENV','/usr/share/lmod/lmod/init/bash');return env

def bound_file(ref,maxbytes=None):
    need(isinstance(ref,dict) and HASH.fullmatch(ref.get('sha256','')),'Exact recovery file binding required')
    p=no_links(ref.get('path',''));identity=ident(p);need(stat.S_ISREG(identity['mode']),'Recovery evidence must be regular')
    if ref.get('identity'):need(identity==ref['identity'],'Recovery evidence identity changed')
    if maxbytes is not None:need(identity['size']<=maxbytes,'Oversized bounded recovery evidence')
    need(digest(p)==ref['sha256'],'Recovery evidence SHA changed: '+str(p));return p

def ref(path):
    p=no_links(path);return {'path':str(p),'sha256':digest(p),'identity':ident(p)}

def pinned(record):return {k:record[k] for k in ('path','sha256')}

def prefix_inventory(c):
    inventory=bound_json(c['recovery']['prefix_inventory'])
    need(inventory.get('schema')=='isolated_annotation_prefix_inventory_v1' and inventory.get('prefix')==str(ENV),'Wrong installed-prefix inventory')
    records=inventory.get('metadata_files');need(isinstance(records,list) and len(records)==PACKAGE_COUNT,'Exact195 metadata inventory required')
    need(all(isinstance(x,dict) and x.get('identity') for x in records),'Every installed metadata identity must be frozen')
    expected={x['path'] for x in records};need(len(expected)==PACKAGE_COUNT,'Duplicate package metadata inventory path')
    need(sum(x['identity']['size'] for x in records)<=TOTAL_METADATA_CAP,'Frozen package metadata total exceeded bounded64MiB')
    actual={str(no_links(p)) for p in (ENV/'conda-meta').glob('*.json')};need(actual==expected,'Installed metadata filename set differs from frozen195 inventory')
    need(all(Path(x).parent==ENV/'conda-meta' for x in expected),'Package metadata inventory escaped exact prefix')
    history=inventory.get('conda_meta_history');need(history and Path(history['path'])==ENV/'conda-meta/history','Exact installed transaction history binding required');bound_file(history)
    return inventory,records

def read_package_metadata(record):
    # This larger limit applies only to prebound installed package records.
    p=bound_file(record,PACKAGE_METADATA_CAP);return json.loads(p.read_bytes())

def installed_packages(items,c):
    need(ENV.is_dir() and not ENV.is_symlink(),'Exact existing environment required')
    need(len(items)==PACKAGE_COUNT,'Recovered frozen lock is not exact195 packages')
    inventory,records=prefix_inventory(c);wanted={(a['name'],a['version'],a['build']) for a in items};got=set();metadata=[]
    packages={x['name']:x for x in items}
    for record in records:
        a=read_package_metadata(record);key=(a.get('name'),a.get('version'),a.get('build'))
        need(key in wanted and key not in got,'Installed package name/version/build differs or duplicated');got.add(key)
        need(Path(record['path']).name=='-'.join(key)+'.json','Installed package metadata filename differs')
        package=packages[key[0]]
        for checksum in ('sha256','md5'):
            if a.get(checksum) is not None:need(a[checksum]==package.get(checksum),'Installed metadata archive checksum differs')
        metadata.append((record,a,package))
    need(got==wanted,'Installed package identities do not match exact frozen lock')
    declared={name for _,a,_ in metadata for name in a.get('files',[])}
    core={}
    for n in ['python','TransDecoder.LongOrfs','TransDecoder.Predict','emapper.py','cmscan','cmpress','hmmscan','diamond','blastp']:
        p=ENV/'bin'/n;need(p.exists() and os.access(p,os.X_OK),'Installed command missing: '+n);resolved=p.resolve(strict=True);need(resolved.is_relative_to(ENV),'Required tool resolves outside exact prefix');need(str(p.relative_to(ENV)) in declared and str(resolved.relative_to(ENV)) in declared,'Required tool not owned by exact frozen package paths: '+n)
        core[n]=ref(resolved)
    return {'package_count':len(got),'exact_package_set_matches':True,'metadata_files':[record for record,_,_ in metadata],'conda_meta_history':inventory['conda_meta_history'],'core_tool_bindings':core,'commands_present_not_scientifically_validated':True},metadata

def terminal_predecessor(h):
    argv=['sacct','-n','-P','-j',OLD_JOB,'--format=JobIDRaw,State,ExitCode']
    execution=subprocess.run(argv,capture_output=True,text=True,timeout=30,stdin=subprocess.DEVNULL)
    exclusive(h/'prior_scheduler_accounting.json',encoded({'argv':argv,'returncode':execution.returncode,'stdout':execution.stdout,'stderr':execution.stderr,'observed_utc':now()}))
    need(execution.returncode==0,'Cannot verify predecessor terminal accounting')
    rows=[x.split('|') for x in execution.stdout.splitlines() if x.strip()]
    main=[x for x in rows if x[0]==OLD_JOB]
    need(len(main)==1 and main[0][1]=='FAILED' and main[0][2]=='1:0','Original786976 is not exact terminal FAILED1:0')
    need(all(x[1] in ('FAILED','COMPLETED') for x in rows if x[0].startswith(OLD_JOB+'.')),'Original job steps are not terminal')
    return {'path':str(h/'prior_scheduler_accounting.json'),'sha256':digest(h/'prior_scheduler_accounting.json'),'old_job_id':OLD_JOB,'actual_state':'FAILED','actual_exit_code':'1:0'}

def recovery_evidence(c,h):
    r=c['recovery'];old_config=bound_json(r['old_config']);need(r['old_config']['sha256']==OLD_CONFIG_SHA,'Original setup config source differs')
    old_worker=bound_file(r['old_worker']);need(r['old_worker']['sha256']==OLD_WORKER_SHA,'Original failed setup worker source differs')
    need(old_config.get('environment_prefix')==str(ENV) and old_config.get('reference_root')==str(REF) and old_config.get('receipt_root')==str(OLD_HOME/'setup'),'Original setup namespace differs')
    binding={'config':pinned(r['old_config']),'worker_sha256':OLD_WORKER_SHA,'phase':'install'}
    intent=bound_json(r['old_install_intent']);failure=bound_json(r['old_install_failure'])
    need(intent.get('binding')==binding and intent.get('status')=='intent' and intent.get('actual_slurm_job_id')==OLD_JOB,'Original durable installation intent differs')
    need(failure.get('binding')==binding and failure.get('status')=='failed' and failure.get('actual_slurm_job_id')==OLD_JOB and failure.get('error')=='Oversized package metadata','Original installation failure differs')
    admission=bound_json(r['admission']);need(admission.get('schema')=='functional_annotation_setup_recovery_admission_v1' and admission.get('status')=='actual_failed_technical_setup_all_old_roles_terminal_no_scientific_execution' and admission.get('prior_jobs',{}).get('env_setup')==OLD_JOB and admission.get('history_preserved') is True,'Exact reviewed technical-recovery admission differs')
    stage=bound_json(r['old_stage_failure']);need(stage.get('schema')=='functional_annotation_stage_v1' and stage.get('status')=='failed' and stage.get('role')=='env_setup' and stage.get('actual_slurm_job_id')==OLD_JOB and stage.get('logical_job_id')==OLD_JOB and stage.get('error')=='Oversized package metadata','Original failed role receipt differs')
    need(pinned(r['old_stage_failure'])==pinned(admission['failed_stage']) and pinned(r['old_install_failure'])==pinned(admission['failed_install']),'Recovery admission old failure bindings differ')
    need(not (OLD_HOME/'setup/install.complete.json').exists(),'Old failure unexpectedly has successful completion; reconcile before adoption')
    lock=bound_json(r['old_package_lock']);items=validate_packages(lock.get('packages'));need(len(items)==PACKAGE_COUNT,'Original exact195 package lock required')
    explicit=bound_file(r['old_explicit_lock']);lines=['@EXPLICIT']
    archives=[]
    for package in items:
        archive=REF/'downloads/packages'/Path(urllib.parse.urlsplit(package['url']).path).name
        need(ident(archive)['size']==package['size'] and digest(archive)==package['sha256'],'Original package archive integrity differs')
        md5=package.get('md5') or digest(archive,'md5');need(digest(archive,'md5')==md5,'Original package archive MD5 differs')
        lines.append(archive.as_uri()+'#'+md5);archives.append(ref(archive))
    need(explicit.read_bytes()==('\n'.join(lines)+'\n').encode(),'Original explicit package list differs from exact lock')
    argv=bound_json(r['old_install_argv']);expected=[old_config['installer']['path'],'--no-rc','create','-y','--offline','-p',str(ENV),'--file',str(explicit)]
    need(argv.get('argv')==expected,'Original installation command arguments differ')
    log=bound_file(r['old_install_log']);need(b'Transaction finished' in log.read_bytes(),'Original completed transaction log marker missing')
    accounting=terminal_predecessor(h)
    return items,{'original_intent':r['old_install_intent'],'original_failure':r['old_install_failure'],'original_stage_failure':r['old_stage_failure'],'reviewed_recovery_admission':r['admission'],'original_source':r['old_worker'],'original_config':r['old_config'],'original_explicit':r['old_explicit_lock'],'original_lock':r['old_package_lock'],'original_install_log':r['old_install_log'],'original_install_argv':r['old_install_argv'],'package_archive_integrity':archives,'actual_terminal_predecessor':accounting,'old_install_command_returncode_zero_evidence':'inferred from exact failed source controlflow: run_logged rejects nonzero command returns before installed_packages reaches this exact Oversized package metadata failure; no historical direct returncode receipt was written','old_failure_preserved_as_failed':True}

def installed_path_manifest(c,metadata):
    folder=mkdir(REF/'recovery_adoption_786976_20261109');target=folder/'installed_paths.manifest.jsonl.gz';need(not target.exists() and not Path(str(target)+'.partial').exists(),'Unknown prior adoption path manifest refused')
    partial=Path(str(target)+'.partial');fd=os.open(partial,os.O_WRONLY|os.O_CREAT|os.O_EXCL|os.O_NOFOLLOW,0o440);counts={'paths':0,'regular':0,'symlink':0,'directory':0,'original_digest_matches_actual':0,'different_or_unavailable_original_digest_recorded':0,'installer_digest_field_mismatch_recorded':0,'known_unused_dangling_package_links':0};seen=set()
    with os.fdopen(fd,'wb') as raw:
        with gzip.GzipFile(fileobj=raw,mode='wb',mtime=0) as stream:
            for record,a,package in metadata:
                files=a.get('files');need(isinstance(files,list) and len(files)==len(set(files)),'Exact package path list missing/duplicated')
                specs=a.get('paths_data',{}).get('paths',[]);need(isinstance(specs,list),'Invalid package paths_data')
                bypath={x.get('_path'):x for x in specs};need(len(bypath)==len(specs),'Duplicate paths_data records')
                need(set(bypath)<=set(files),'Package paths_data escaped installed file list')
                for name in files:
                    rp=relative(name);p=ENV/rp;need(p.is_relative_to(ENV),'Installed package path escaped prefix')
                    key=(package['name'],name);need(key not in seen,'Duplicate package path');seen.add(key)
                    need(p.parent.resolve(strict=True).is_relative_to(ENV),'Installed path parent resolves outside prefix')
                    actual=ident(p);audit={};spec=bypath.get(name,{})
                    if stat.S_ISLNK(actual['mode']):
                        link=os.readlink(p);lexical=Path(os.path.normpath(link if Path(link).is_absolute() else str(p.parent/link)));need(lexical.is_relative_to(ENV),'Declared symlink points lexically outside prefix')
                        resolved=p.resolve(strict=False);need(resolved.is_relative_to(ENV),'Declared symlink chain resolves outside prefix')
                        if not resolved.exists():
                            need(package['name']=='transdecoder' and name=='bin/*.pl','Unexpected dangling installed package symlink')
                            archive=REF/'downloads/packages'/Path(urllib.parse.urlsplit(package['url']).path).name;need(str(archive).endswith('.tar.bz2'),'Exact TransDecoder archive format required')
                            before=ident(archive)
                            with tarfile.open(archive,'r:bz2') as tar:
                                member=tar.getmember(name);need(member.issym() and member.linkname==link,'Unused TransDecoder wildcard link differs from verified original archive')
                            need(ident(archive)==before,'TransDecoder archive changed during link verification');counts['known_unused_dangling_package_links']+=1
                        audit={'path_type':'symlink','link_text':link,'resolved_path':str(resolved),'target_exists':resolved.exists(),'scope':'declared link, core executable symlinks separately require strict resolution'};counts['symlink']+=1
                    elif stat.S_ISDIR(actual['mode']):audit={'path_type':'directory'};counts['directory']+=1
                    else:
                        need(stat.S_ISREG(actual['mode']),'Nonregular installed package path')
                        resolved=p.resolve(strict=True);need(resolved.is_relative_to(ENV),'Declared regular path resolves outside prefix');aliases=[]
                        for parent in p.parents:
                            if parent==ENV:break
                            if parent.is_symlink():aliases.append({'path':str(parent),'identity':ident(parent),'link_text':os.readlink(parent)})
                        actual_sha=digest(resolved);need(ident(p)==actual and p.resolve(strict=True)==resolved,'Declared path changed during canonical target hash')
                        for alias in aliases:need(ident(alias['path'])==alias['identity'] and os.readlink(alias['path'])==alias['link_text'],'Internal directory alias changed during hash')
                        original=spec.get('sha256');installed=spec.get('sha256_in_prefix')
                        if original and actual_sha==original:counts['original_digest_matches_actual']+=1;check='actual_digest_matches_frozen_original_package_path_digest'
                        else:counts['different_or_unavailable_original_digest_recorded']+=1;check='actual_installed_digest_observed_no_claim_of_publisher_postrelocation_verification'
                        if installed and installed!=actual_sha:counts['installer_digest_field_mismatch_recorded']+=1
                        audit={'path_type':'regular','sha256':actual_sha,'canonical_hash_target':str(resolved),'internal_directory_aliases':aliases,'integrity_check':check,'installer_sha256_in_prefix_matches_actual':installed==actual_sha if installed else None};counts['regular']+=1
                    counts['paths']+=1;stream.write((json.dumps({'package':package['name'],'path':str(p),'identity':actual,'package_path_metadata':spec,**audit},sort_keys=True)+'\n').encode())
        raw.flush();os.fsync(raw.fileno())
    os.rename(partial,target);syncdir(target.parent)
    return {'manifest':ref(target),'counts':counts,'scope':'Observed SHA/identities of all exact paths declared by195 frozen installed metadata records; no broad traversal. All original archive SHA256s are independently verified. Installed file digests are observations; relocation/generated content and known inconsistent installer sha256_in_prefix fields do not establish full publisher postinstallation integrity. Core tool hashes/versions and actual downstream controls are required.'}

def write_stream(target,stream,maxbytes):
    target=no_links(target);mkdir(target.parent);partial=Path(str(target)+'.partial')
    need(not target.exists() and not target.is_symlink() and not partial.exists() and not partial.is_symlink(),'Unknown existing artifact/partial refused')
    h=hashlib.sha256();size=0;fd=os.open(partial,os.O_WRONLY|os.O_CREAT|os.O_EXCL|os.O_NOFOLLOW,0o440)
    with os.fdopen(fd,'wb') as f:
        for b in iter(lambda:stream.read(4*1024**2),b''):
            size+=len(b);need(size<=maxbytes,'Artifact exceeded declared byte bound');h.update(b);f.write(b)
        f.flush();os.fsync(f.fileno())
    os.rename(partial,target);syncdir(target.parent)
    return {'path':str(target),'size':size,'sha256':h.hexdigest(),'identity':ident(target)}

def fetch(a,destination):
    validate_artifact(a);destination=no_links(destination)
    if destination.exists():
        need(ident(destination)['size']==a['size'],'Cached artifact size differs')
        if a.get('sha256'):need(digest(destination)==a['sha256'],'Cached SHA differs')
        elif a.get('md5'):need(digest(destination,'md5')==a['md5'],'Cached MD5 differs')
        else:need(False,'No-checksum cached artifact cannot be adopted without its completion receipt')
        return {'path':str(destination),'size':a['size'],'sha256':digest(destination),'identity':ident(destination),'existing_verified':True}
    request=urllib.request.Request(a['url'],headers={'User-Agent':'nativeFR02-functional-annotation-setup/1.0'})
    with urllib.request.urlopen(request,timeout=90) as response:
        validate_url(response.geturl());headers=dict(response.headers)
        if a.get('last_modified'):need(response.headers.get('Last-Modified')==a['last_modified'],'Reference Last-Modified changed')
        if response.headers.get('Content-Length'):need(int(response.headers['Content-Length'])==a['size'],'Reference Content-Length differs')
        # Preserve a final .partial until integrity succeeds; never promote an invalid download.
        mkdir(destination.parent);partial=Path(str(destination)+'.partial');need(not partial.exists() and not partial.is_symlink(),'Partial download exists; preserve and review')
        h=hashlib.sha256();m=hashlib.md5();size=0;fd=os.open(partial,os.O_WRONLY|os.O_CREAT|os.O_EXCL|os.O_NOFOLLOW,0o440)
        with os.fdopen(fd,'wb') as f:
            for b in iter(lambda:response.read(4*1024**2),b''):
                size+=len(b);need(size<=a['size'],'Download exceeded exact size');h.update(b);m.update(b);f.write(b)
            f.flush();os.fsync(f.fileno())
        need(size==a['size'],'Download truncated')
        if a.get('sha256'):need(h.hexdigest()==a['sha256'],'Downloaded SHA256 differs')
        if a.get('md5'):need(m.hexdigest()==a['md5'],'Downloaded publisher MD5 differs')
        os.rename(partial,destination);syncdir(destination.parent)
    result={'path':str(destination),'size':size,'sha256':h.hexdigest(),'md5':m.hexdigest(),'identity':ident(destination),'url':a['url'],'final_url':response.geturl(),'expected_checksum_verified':bool(a.get('sha256') or a.get('md5')),'publisher_checksum_verified':bool(a.get('sha256') or a.get('md5')) and a.get('checksum_origin','').startswith('publisher'),'checksum_origin':a.get('checksum_origin'),'checksum_limitation':a.get('checksum_limitation'),'headers':headers}
    exclusive(Path(str(destination)+'.download.json'),encoded({'schema':'source_bound_reference_download_v1','artifact':a,'completed_utc':now(),'result':result}))
    return result

def run_logged(argv,h,label,timeout,env=None):
    out=h/(label+'.log');exclusive(h/(label+'.argv.json'),encoded({'argv':argv,'at':now()}));fd=os.open(out,os.O_WRONLY|os.O_CREAT|os.O_EXCL|os.O_NOFOLLOW,0o440)
    with os.fdopen(fd,'wb') as f:p=subprocess.run(argv,stdout=f,stderr=subprocess.STDOUT,timeout=timeout,env=env);f.flush();os.fsync(f.fileno())
    need(p.returncode==0,'Setup command failed; preserved log: '+str(out));return {'argv':argv,'returncode':p.returncode,'log':str(out)}

def install(c,h):
    items,evidence=recovery_evidence(c,h);environment,metadata=installed_packages(items,c)
    audit=installed_path_manifest(c,metadata);env=private_env(c);versions=[]
    checks=[('python',['--version'],r'Python 3\.10\.'),('TransDecoder.LongOrfs',['--version'],r'5\.7\.1'),('TransDecoder.Predict',['--version'],r'5\.7\.1'),('emapper.py',['--version'],r'2\.1\.15'),('cmscan',['-h'],r'INFERNAL 1\.1\.5'),('hmmscan',['-h'],r'HMMER 3\.4'),('diamond',['version'],r'2\.0\.15'),('blastp',['-version'],r'blastp: 2\.16\.0')]
    for binary,args,pattern in checks:
        label='version.'+binary;check=run_logged([str(ENV/'bin'/binary),*args],h,label,120,env);p=Path(check['log']);need(p.stat().st_size<=1000000,'Oversized version output');need(re.search(pattern,p.read_text()),'Installed tool version output differs: '+binary);versions.append({**check,'expected_pattern':pattern,'log_sha256':digest(p)})
    installed_packages(items,c)
    for tool_record in environment['core_tool_bindings'].values():bound_file(tool_record)
    adoption={'schema':'isolated_annotation_prefix_adoption_v1','environment':environment,'path_integrity':audit,'evidence':evidence,'version_checks':versions,'prefix_changed_by_recovery':False,'package_install_or_solve_executed':False}
    exclusive(h/'adoption.json',encoded(adoption));outputs=[*environment['metadata_files'],environment['conda_meta_history'],*environment['core_tool_bindings'].values(),audit['manifest'],ref(h/'adoption.json')]
    return {'package_lock':c['recovery']['old_package_lock'],'explicit_lock':c['recovery']['old_explicit_lock'],'adoption':adoption,'environment':environment,'version_checks':versions,'interpreter_environment':{'PATH_first':env['PATH'].split(os.pathsep)[0],'BASH_ENV':env['BASH_ENV'],'observed_interpreter_overrides':{key:env.get(key,'') for key in INTERPRETER_OVERRIDES},'allowed_interpreter_overrides':c.get('allowed_interpreter_overrides',{}),'site_baseline_preserved_without_silent_removal':True},'outputs':outputs,'prefix_changed_by_recovery':False,'package_install_or_solve_executed':False,'scientific_runtime_validation':'pending_actual_tool_smokes'}

def sqlite_integrity(path):
    with Path(path).open('rb') as f:need(f.read(16)==b'SQLite format 3\x00','eggNOG SQLite header invalid')
    connection=sqlite3.connect(Path(path).as_uri()+'?mode=ro',uri=True,timeout=60)
    try:
        deadline=time.monotonic()+7200;connection.set_progress_handler(lambda:int(time.monotonic()>deadline),100000)
        connection.execute('PRAGMA query_only=ON')
        integrity=list(connection.execute('PRAGMA quick_check'))
        need(integrity==[('ok',)],'eggNOG SQLite integrity check failed')
        tables=[x[0] for x in connection.execute("SELECT name FROM sqlite_master WHERE type='table' ORDER BY name")]
        need(tables,'eggNOG SQLite database has no tables')
        return {'path':str(path),'sqlite_header_valid':True,'quick_check':'ok','tables':tables,'database_version_claim':'5.0.2 from official pinned distribution URL; semantic version and positive controls validated separately'}
    finally:connection.close()

class BoundedReader:
    def __init__(self,stream,limit):self.stream=stream;self.limit=limit;self.total=0
    def read(self,size=-1):
        size=min(size if size>=0 else 4*1024**2,self.limit-self.total+1);data=self.stream.read(size);self.total+=len(data);need(self.total<=self.limit,'Global decompressed tar byte cap exceeded');return data

def references(c,h,record):
    p=h/'install.complete.json';need(p.exists(),'References require completed source-bound adoption');prior=bound_json({'path':str(p),'sha256':digest(p)});need(prior.get('binding')=={'config':record,'worker_sha256':digest(__file__),'phase':'install'} and prior.get('status')=='complete' and prior['result'].get('package_install_or_solve_executed') is False,'Adoption completion belongs to another source/config');items=validate_packages(bound_json(prior['result']['package_lock']).get('packages'));installed_packages(items,c);manifest=bound_json(c['references_manifest']);artifacts=manifest.get('artifacts');need(isinstance(artifacts,list) and artifacts,'Reference artifacts required')
    for output in prior['result']['outputs']:bound_file(output)
    results=[];outputs=[];seen=set();format_checks=[]
    for a in artifacts:
        validate_artifact(a);name=relative(a['name']);need(len(name.parts)==1 and a['name'] not in seen,'Duplicate or nested download name');seen.add(a['name']);download=fetch(a,REF/'downloads/references'/name);results.append(download)
        operation=a.get('operation')
        if operation in ('gzip','copy'):
            output=REF/relative(a['output']);limit=a.get('uncompressed_max_bytes',a['size']);need(type(limit)is int and limit>0,'Exact extraction cap required')
            opener=gzip.open if operation=='gzip' else open
            with opener(download['path'],'rb') as stream:outputs.append(write_stream(output,stream,limit))
            if a.get('validate')=='sqlite_quick_check':format_checks.append(sqlite_integrity(output))
        elif operation=='tar_gzip':
            members=a.get('members');need(isinstance(members,list) and members,'Exact tar member map required');mapping={str(relative(x['member'])):x for x in members};need(len(mapping)==len(members),'Duplicate declared tar member');found=set()
            total=0;directories=[];limit=a.get('uncompressed_max_bytes');need(type(limit)is int and limit>0,'Global tar extraction cap required')
            with gzip.open(download['path'],'rb') as uncompressed:
                bounded=BoundedReader(uncompressed,limit)
                with tarfile.open(fileobj=bounded,mode='r|') as archive:
                    for member in archive:
                        if member.isdir():
                            need(member.size==0,'Nonempty tar directory entry refused')
                            if member.name not in ('.','./'):relative(member.name)
                            directories.append(member.name);need(len(directories)<=1000,'Too many tar directory entries');continue
                        clean=str(relative(member.name));need(member.isreg() and clean not in found,'Nonregular or duplicate tar member');found.add(clean);total+=member.size;need(total<=limit,'Global tar extraction cap exceeded')
                        if clean not in mapping:
                            need(a.get('ignore_unselected_regular_members') is True,'Unexpected tar member');continue
                        spec=mapping[clean];need(type(spec.get('max_bytes'))is int and 0<=member.size<=spec['max_bytes'],'Tar member cap exceeded');output=REF/relative(spec['output']);outputs.append(write_stream(output,archive.extractfile(member),spec['max_bytes']))
                        if spec.get('validate')=='sqlite_quick_check':format_checks.append(sqlite_integrity(output))
                for block in iter(lambda:bounded.read(4*1024**2),b''):pass
            need({k for k,v in mapping.items() if v.get('required',True)}<=found,'Required tar members missing')
            download['archive_member_audit']={'regular_members':sorted(found),'zero_size_directories_ignored_without_extraction':directories,'unselected_regular_members_retained_in_original_archive':sorted(found-set(mapping))}
        else:need(False,'Unknown reference operation')
    indexes=[]
    for step in manifest.get('index_steps',[]):
        need(step.get('type')=='cmpress','Only explicit Rfam cmpress indexing is supported');p=REF/relative(step['input']);need(p.exists(),'Rfam input missing')
        targets=[Path(str(p)+suffix) for suffix in ['.i1f','.i1i','.i1m','.i1p']];need(not any(x.exists() or x.is_symlink() for x in targets),'Unknown pressed Rfam index exists')
        execution=run_logged([str(ENV/'bin/cmpress'),str(p)],h,'rfam.cmpress',3600,private_env(c))
        for target in targets:need(target.is_file() and target.stat().st_size>0,'Pressed Rfam index missing');outputs.append({'path':str(target),'sha256':digest(target),'identity':ident(target)})
        indexes.append(execution)
    return {'downloads':results,'outputs':outputs,'indexes':indexes,'format_checks':format_checks,'gzip_crc_checked_for_gzip_and_tar_gzip_operations':True,'scientific_reference_validation':'pending_actual_known_control_checks'}

def verify_existing_complete(path,binding):
    d=bound_json({'path':str(path),'sha256':digest(path)});need(d.get('binding')==binding and d.get('status')=='complete','Existing setup completion belongs to different source/config')
    for a in d['result'].get('outputs',[]):need(ident(a['path'])==a['identity'],'Completed setup output identity changed')
    return d

def execute(record,phase):
    need(phase in ('install','references'),'Unknown recovery phase');c=config(record);need(os.getuid()==UID,'Wrong setup owner');job=os.environ.get('SLURM_JOB_ID','');need(re.fullmatch('[1-9][0-9]*',job),'Setup actions require a Slurm allocation')
    h=mkdir(c['receipt_root']);mkdir(REF);binding={'config':record,'worker_sha256':digest(__file__),'phase':phase};lock=h/'setup.lock';fd=os.open(lock,os.O_RDWR|os.O_CREAT|os.O_NOFOLLOW,0o600)
    with os.fdopen(fd,'a+') as f:
        fcntl.flock(f,fcntl.LOCK_EX|fcntl.LOCK_NB);complete=h/(phase+'.complete.json');intent=h/(phase+'.intent.json')
        if complete.exists():return verify_existing_complete(complete,binding)
        need(not intent.exists(),'Incomplete prior setup intent exists; preserve and review, never repeat blindly')
        exclusive(intent,encoded({'schema':SCHEMA,'status':'intent','binding':binding,'actual_slurm_job_id':job,'at':now()}))
        try:
            result=install(c,h) if phase=='install' else references(c,h,record)
            value={'schema':SCHEMA,'status':'complete','binding':binding,'actual_slurm_job_id':job,'completed_utc':now(),'result':result};exclusive(complete,encoded(value));return value
        except Exception as error:
            exclusive(h/(phase+'.failed.'+uuid.uuid4().hex+'.json'),encoded({'schema':SCHEMA,'status':'failed','binding':binding,'actual_slurm_job_id':job,'at':now(),'error_type':type(error).__name__,'error':str(error),'partial_artifacts_preserved':True}));raise

def main():
    parser=argparse.ArgumentParser();parser.add_argument('phase',choices=['install','references','validate-config']);parser.add_argument('config',type=Path);parser.add_argument('sha256');args=parser.parse_args();record={'path':str(args.config),'sha256':args.sha256}
    if args.phase=='validate-config':
        c=config(record)
        validate_packages(bound_json(c['recovery']['old_package_lock']).get('packages'))
        print(json.dumps({'config_valid':True,'requested_pins':PINS,'execution_readiness':False,'remote_mutations':False,'recovery_only':True,'package_installation':False}));return
    print(json.dumps(execute(record,args.phase)))
if __name__=='__main__':main()
