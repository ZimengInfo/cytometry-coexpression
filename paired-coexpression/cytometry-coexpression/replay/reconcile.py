"""Audit the complete analytical grid without fitting, rounding or pooling observations."""
import csv,io,json,zipfile,math,re,shutil
from decimal import Decimal
from pathlib import Path
from runtime import LOCK,REFERENCE,BASE,DISPLAY
from summary_inputs import project
import sys
from controls import require,digest,fresh,verify_inputs,copy_checked
from stages import catalog,cp,row_count

STUDY={'primary':'Cytometry_Part_A_aggregates.zip','overlap':'Cytometry_overlap_stage1_aggregates.zip',
       'thresholds':'Cytometry_Part_A_stage2A_aggregates.zip', 'visits':'Cytometry_Stage2A_followup_Stage2B_aggregates.zip',
       'matched':'Cytometry_Stage2C_aggregates.zip'}
# Only design identifiers. The group of a single-cohort table also appears in the filename.
KEYS='section group cohort visit visit_role row_type scope metric analysis check table instrument parent marker_A marker_B marker shared_marker record_type denominator comparison partition design percent_joint filter cut_pp delete_any_k overlap_pct method precision delta_pp source subset arm'.split()
INT=re.compile(r'[+-]?\d+\Z')
NUM=re.compile(r'[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?\Z')

def keyed(b,keys):
    reader=csv.reader(io.StringIO(b.decode('utf-8-sig'),newline=''),strict=True)
    header=next(reader);require(header and len(set(header))==len(header) and all(header),'header')
    by=[header.index(n) for n in keys];require(by,'no design key');out={}
    for r in reader:
        require(len(r)==len(header),'field count');k=tuple(r[i] for i in by)
        require(k not in out,'nonunique design key');out[k]=r
    require(out,'no records');return header,out

def compare_csv(a,b,keys):
    ha,ra=keyed(a,keys);hb,rb=keyed(b,keys)
    require(ha==hb and ra.keys()==rb.keys(),'schema/key set')
    blank=integer=number=other=0;drift=Decimal(0)
    for i,k in enumerate(ra,1):
        for field,v,w in zip(ha,ra[k],rb[k]):
            # No identifiers or values in the exception. Reference-order row positions are local only.
            msg='row '+str(i)+', field '+field
            if v=='':require(w=='',msg);blank+=1
            elif INT.fullmatch(v):require(bool(INT.fullmatch(w)) and int(v)==int(w),msg);integer+=1
            elif NUM.fullmatch(v):
                require(bool(NUM.fullmatch(w)),msg);d=abs(Decimal(v)-Decimal(w));drift=max(d,drift);require(d==0,msg);number+=1
            else:require(v==w,msg);other+=1
    require(blank+integer+number+other==len(ha)*len(ra),'coverage')
    return dict(rows=len(ra),fields=len(ha),cells=len(ha)*len(ra),integer_literals=integer,decimal_literals=number,empty=blank,other=other,max_abs=str(drift))

def csv_out(p,records):
    with p.open('x',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(records[0]),lineterminator='\n');w.writeheader();w.writerows(records)

def attach(j,folder):
    if not folder:return
    root=Path(folder).resolve();verify_inputs(root,LOCK['source_archives'])
    j.archives={k:root/n for k,n in STUDY.items()}
    for k,z in j.archives.items():
        j.equal('archives',k,digest(z),LOCK['source_archives'][z.name])
        with zipfile.ZipFile(z) as f:require(f.testzip() is None and len(f.namelist())==len(set(f.namelist())),'archive CRC/duplicates')

def historical(j,k):
    group,name=k.split('/',1)
    with zipfile.ZipFile(j.archives[group]) as z:b=z.read(name)
    if k=='primary/inventory.csv':
        # Exactly the paired cohort, eligibility and split rows, no unrelated branch.
        lines=b.splitlines(keepends=True);b=lines[0]+b''.join(l for l in lines[1:] if l.startswith((b'paired cohort,',b'losses,',b'R1 split,')))
    return b

def check_members(j,subset=False):
    # Protocol text and the synthetic illustration are outside the analytical grid.
    out=[];spec=LOCK['aggregates'];need=set(spec)
    if subset:need={k for k in need if k.startswith(('thresholds/','overlap/','visits/influence/','visits/visits/')) or k.endswith('_matched.csv')}
    present={p.relative_to(j.out).as_posix() for p in j.out.rglob('*') if p.is_file()}
    require(present==need,'regenerated set')
    for k in sorted(need):
        p=j.out/k;b=p.read_bytes();a=None;how='original ZIP fingerprint'
        if getattr(j,'archives',None):
            a=historical(j,k);how='original ZIP'
            j.equal('historical',k,digest(a),spec[k]['sha256'])
        if k in REFERENCE:
            ref=(j.ref/'inputs'/k).read_bytes()
            if a is not None:require(ref==a,'ZIP vs supplied reference '+k)
            a=ref;how='study + original ZIP' if getattr(j,'archives',None) else 'study'
        j.equal('file',k,digest(b),spec[k]['sha256'])
        if a is not None:require(a==b,'byte mismatch: '+k)
        data=dict(stage=k.split('/')[0],table=k,source=how)
        if k.endswith('.csv') and a is not None:
            head=next(csv.reader(io.StringIO(a.decode('utf-8-sig'))));keys=[x for x in KEYS if x in head]
            try:stats=compare_csv(a,b,keys)
            except ValueError as e:j.stop('keyed',k+': '+str(e))
            data.update(key='|'.join(keys),**stats)
        elif k.endswith('.json') and a is not None:
            x,y=map(json.loads,(a,b));require(x==y,'audit receipt '+k)
            data.update(key='JSON fields',rows=1,fields=len(x),cells=len(x),integer_literals='',decimal_literals='',empty='',other='',max_abs='')
        else:data.update(key='whole-file digest',rows=row_count(p),fields='',cells='',integer_literals='',decimal_literals='',empty='',other='',max_abs='')
        require(data['rows']==spec[k]['rows'],'record count '+k)
        data.update(sha256=digest(b),byte_match=True,status='PASS');out.append(data)
    csv_out(j.root/'aggregate_checks.csv',out)
    verify_inputs(j.out,{k:spec[k]['sha256'] for k in need})
    if getattr(j,'archives',None):verify_inputs(next(iter(j.archives.values())).parent,LOCK['source_archives'])
    return out

def render(j,source,tag):
    dst=j.root/tag
    more=['--full-results',j.out] if tag=='rebuilt_exports' else []
    j.run(tag,'reproduce.py','--release-root',BASE.parent,'--output',dst,*more,ver='312',cwd=source)
    with (BASE/'checks/exports.csv').open(encoding='utf-8',newline='') as f:
        receipt={r['artifact']:r['saved_sha256'] for r in csv.DictReader(f,strict=True)}
    if sys.platform.startswith('linux'):
        other={name:h for h,name in (l.split('  ',1) for l in
               (BASE/'checks/linux_exhibits.sha256').read_text().splitlines())}
        require(set(other)==set(receipt),'historical Linux grid')
        receipt=other
    files={p.relative_to(dst).as_posix() for p in dst.rglob('*') if p.is_file()}
    require(files==set(receipt)|{'figures/fig1_examples.pdf'},'rendered file grid')
    for n in sorted(receipt):
        j.equal(tag,n,digest(dst/n),receipt[n])
    return {k:digest(dst/k) for k in sorted(files)}


def export(j,rebuilt=False):
    # Never derive expected hashes from new output. Match the locked historical render,
    # and in public mode also compare each new artifact directly to the baseline render.
    left=render(j,j.ref,'saved_exports')
    right={}
    if rebuilt:
        dest=fresh(j.root/'rebuilt_study')
        for p in ('INPUTS.sha256','TABLES.sha256','PROTOCOL.md','PROTOCOL.sha256','reproduce.py'):
            cp(j.ref/p,dest/p)
        copy_checked(j.ref/'analysis',dest/'analysis')
        project(j.out,dest/'inputs',LOCK)
        verify_inputs(dest/'inputs',DISPLAY)
        right=render(j,dest,'rebuilt_exports')
        require(right==left,'different exhibits')
    records=[]
    for n,h in left.items():
        if rebuilt:j.equal('export',n,right[n],h)
        records.append(dict(artifact=n,saved_sha256=h,rebuilt_sha256=right.get(n,''),status='PASS'))
    csv_out(j.root/'exports.csv',records)
    return dict(figures=sum(k.endswith('.pdf') for k in left),table_bodies=sum(k.endswith('.tex') for k in left),
                historical_exhibits_checked=24,exhibits_compared=len(right),illustration='synthetic')
