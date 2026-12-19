"""Link fresh stages via exact member bytes. References never populate analysis results."""
from pathlib import Path
import csv, shutil, zipfile, json, os
from controls import digest,load,store,require,fresh,normal,member,verify_inputs,copy_checked
from runtime import GROUPS,R1,BASE,LOCK
from primary import layout

def row_count(p):
    if p.suffix=='.json':return 1
    with p.open('r',encoding='utf-8-sig',newline='') as f:
        r=csv.reader(f,strict=True);h=next(r);require(len(set(h))==len(h),'duplicate header')
        n=0
        for row in r:require(len(row)==len(h),'bad record width');n+=1
    return n

def archive(dest,src,names,docs=None):
    names=list(names);require(len(set(names))==len(names),'repeated member')
    with zipfile.ZipFile(dest,'x',compression=zipfile.ZIP_DEFLATED) as z:
        for n in names:z.writestr(member(n),(src/n).read_bytes())
        if docs is not None:
            for n in ('PROTOCOL.md', 'PROTOCOL.sha256'):
                require(n not in names,'protocol collision')
                names.append(n);z.writestr(n,(docs/n).read_bytes())
    with zipfile.ZipFile(dest) as z:require(z.testzip() is None and z.namelist()==names,'zip readback')

def catalog(stage):
    seq=[k.split('/',1)[1] for k in LOCK['aggregates'] if k.split('/',1)[0]==stage]
    require(seq,'unknown stage');return seq

def exact(j,stage,name,p):
    k=stage+'/'+name;spec=LOCK['aggregates'][k]
    j.equal(stage,name+' rows',row_count(p),spec['rows'])
    j.equal(stage,name+' bytes',digest(p),spec['sha256'])

def cp(p,q):
    q.parent.mkdir(exist_ok=True,parents=True)
    with q.open('xb') as stream:stream.write(p.read_bytes())
    require(digest(p)==digest(q),'copy verification')
    return q

def collect(j,stage,name,p):
    exact(j,stage,name,p);dest=j.out/stage/name
    if dest!=p:cp(p,dest)

def windows_output(j,name,p):
    # Two first-run writers used OS newlines. Recreate the recorded Windows representation
    # only on non-Windows hosts, recording both payload digests. Never alter the raw output.
    if os.linesep=='\r\n':return p
    b=p.read_bytes();require(b'\r' not in b,'unexpected newline convention')
    saved=j.root/'native'/name;saved.parent.mkdir(exist_ok=True,parents=True)
    p.rename(saved);p.write_bytes(b.replace(b'\n',b'\r\n'))
    j.equal('line_endings',name,digest(normal(p)),digest(saved));return p

def check_saved_directory(saved_dir):
    from controls import input_grid
    expected=set(LOCK['visit_inputs']) | {
        g+'/'+f for g in GROUPS for f in ('input_counts.csv','bridge_bounds.csv.gz')}
    require(len(expected)==19 and input_grid(saved_dir)==expected,'saved input file grid')
    for n,h in LOCK['visit_inputs'].items():require(digest(saved_dir/n)==h,'changed repeat input')


def saved(j,saved_dir):
    # No event, partition, or source-fit claim in this branch.
    check_saved_directory(saved_dir)
    data=Path(saved_dir).resolve();fresh(j.work)
    cp(BASE/'engine/code/masks.py',j.work/'code/masks.py')
    for g in GROUPS:
        for n in ('input_counts.csv','bridge_bounds.csv.gz'):
            src=data/g/n;j.equal('saved',g+'/'+n,digest(normal(src)),LOCK['pilots'][g][n]);cp(src,j.work/layout(g)/n)
    for n,h in LOCK['visit_inputs'].items():
        j.equal('saved',n,digest(data/n),h);cp(data/n,j.work/'paired'/n)

def prepare(j,intermediate=False):
    j.follow=j.root/'follow';copy_checked(BASE/'follow',j.follow)
    src=j.ref/'inputs/primary' if intermediate else j.out/'primary'
    for n in catalog('primary'):
        if intermediate:j.equal('baseline',n,digest(src/n),LOCK['reference']['primary/'+n])
        else:exact(j,'primary',n,src/n)
    # Include the public protocol in the local reader interface, not in the analytical grid.
    archive(j.follow/'primary.zip',src,catalog('primary'),docs=j.ref)
    j.equal('sampler','frozen routine',digest(j.work/'code/masks.py'),LOCK['sampler'])

def overlap(j):
    r=j.follow/'overlap'; kit=r/'overlap';out=fresh(r/'new');local=fresh(r/'local')
    for n in ('check_overlap.py','test_overlap.py'):cp(j.ref/'analysis'/n,kit/n)
    control=fresh(kit/'fort_check')/'overlap_results.csv'
    control.write_bytes(normal(j.ref/'inputs/overlap/FORT/overlap_results.csv'))
    j.equal('FORT','pilot table LF',digest(control),LOCK['fort_crosschecks']['overlap'])
    cp(j.ref/'inputs/overlap/new_summary.csv',kit/'comparisons.csv')
    def run(name,cmd,*a):j.run('overlap_'+name,cmd,*a,cwd=r,ver='312')
    run('test','overlap/test_overlap.py');cp(j.logs/'overlap_test.log',local/'test.log')
    run('audit','overlap/audit_aggregates.py',j.follow/'primary.zip',out/'new_summary.csv');cp(j.logs/'overlap_audit.log',local/'audit.log')
    windows_output(j,'new_summary.csv',out/'new_summary.csv');exact(j,'overlap','new_summary.csv',out/'new_summary.csv')
    paths={};files=[j.follow/'primary.zip',j.work/'code/masks.py',control,kit/'check_overlap.py']
    for g in GROUPS:
        orig=j.work/layout(g);files.extend([orig/'input_counts.csv',orig/'bridge_bounds.csv.gz'])
        paths[g]=dict(directory=str(orig),mask_overlap_rows=row_count(orig/'input_counts.csv')*90)
        run(g,'overlap/check_overlap.py',orig,out/g)
        for n in ('overlap_results.csv','checks.json'):
            k=g+'/'+n;windows_output(j,k,out/k);exact(j,'overlap',k,out/k)
    store(local/'intake.json',dict(five_groups=paths,read_only_sha256={str(p):digest(p) for p in files},sampler=LOCK['sampler'],pilot_control=LOCK['fort_crosschecks']['overlap']))
    run('oracle','audit/oracle.py');run('report','audit/report.py')
    for n in catalog('overlap'):collect(j,'overlap',n,out/n)

def thresholds(j):
    r=j.follow/'thresholds';kit=r/'reviewer';out=fresh(r/'new');local=fresh(r/'local')
    cp(j.ref/'analysis/records/review_checks.py',kit/'review_checks.py')
    def run(name,cmd,*a):j.run('thresholds_'+name,cmd,*a,cwd=r,ver='312')
    run('prior','reviewer/from_archives.py',j.follow/'primary.zip',out/'check_archive')
    name='checks/original_audit.csv';prior=out/'check_archive/original_audit.csv';collect(j,'thresholds',name,prior)
    cp(prior,kit/'original_summary/original_audit.csv')
    cases={};fort={};files=[j.follow/'primary.zip',prior]
    for g in GROUPS:
        orig=j.work/layout(g)/'input_counts.csv';files.append(orig)
        cases[g]=dict(original=str(orig),sha256=digest(orig))
        run(g,'reviewer/review_checks.py',orig,out/g)
        for n in ('gaps.csv','transfer.csv','predictor.csv'):
            k=g+'/'+n;collect(j,'thresholds',k,out/k);files.append(out/k)
            if g=='FORT':
                fort[n]=LOCK['aggregates']['thresholds/'+k]['sha256'];cp(out/k,kit/'fort_exploratory'/n)
        if g=='FORT':run('test','reviewer/test_checks.py')
    store(local/'intake.json',dict(cases=cases,hashes={str(p):digest(p) for p in files},fort=fort,original_audit=LOCK['aggregates']['thresholds/'+name]['sha256']))
    run('reconcile','audit/reconcile.py')
    for n in catalog('thresholds'):
        if n.startswith(('checks/','comparisons/')) and n!=name:collect(j,'thresholds',n,out/n)
    archive(j.follow/'thresholds.zip',j.out/'thresholds',catalog('thresholds'))
