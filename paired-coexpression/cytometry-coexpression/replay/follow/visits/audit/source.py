"""Read-only identity gates for the authorized, secondary and exploratory follow-up."""
import sys,io,csv,re,hashlib,json,itertools,zipfile,platform,math,collections,zlib
from pathlib import Path
import os
ROOT=Path(__file__).resolve().parents[1]; PVT=ROOT/'private'; KIT=ROOT/'supplied'; LOG=ROOT.parents[1]/'logs'
OLD=ROOT.parents[1]/'analysis';L=OLD/'local'; I=L/'input'; Z7=os.environ['PAIRED_7Z']; PM=Path(os.environ['PAIRED_DATA'])/'patientdata.7z'
REF=ROOT.parent/'thresholds.zip'; ANCHOR=json.loads((ROOT.parent/'lock.json').read_bytes())
SIZES={'FORT':14,'R1_train':50,'R1_validation':50,'R1_test':53,'R2':52}
REPEAT={'R1_train':(16,41),'R1_validation':(24,70),'R1_test':(20,50)}
INPUT={k:(OLD/'fort_pilot' if k=='FORT' else L/('run_'+k))/'input_counts.csv' for k in SIZES}
FIXED={PM:ANCHOR['assets']['patientdata.7z']['sha256']}
ROLE='secondary and exploratory';EP=[(p,a,b) for p in ('CD8','CD4') for a,b in [('CD27','CD28'),('CD57','CD27'),('CD57','PD1')]];TH=(0,1,2,5);INST=('navios','lx')
IDS='parent marker_A marker_B'.split();KEYS=['donor','specimen','instrument',*IDS];NUM='CD3_count parent_count pp pn np nn'.split();SCHEMA=KEYS+NUM

def need(x,text):
    if not x:raise ValueError(text)

def sha(f):
    with Path(f).open('rb') as fd:return hashlib.file_digest(fd,'sha256').hexdigest()

def digest(b):return hashlib.sha256(b).hexdigest()

def load(f):return json.loads(Path(f).read_bytes())

def fresh(f,b):
    f=Path(f);need(f.resolve().is_relative_to(ROOT) and not f.resolve().is_relative_to(KIT),'output must be new and local')
    f.parent.mkdir(parents=True,exist_ok=True)
    with f.open('xb') as fp:fp.write(b)
    need(f.read_bytes()==b,'incomplete output')

def jbytes(v):return (json.dumps(v,indent=2,sort_keys=True,allow_nan=False)+'\n').encode()

def table(f):
    b=f if isinstance(f,bytes) else f.read_bytes();r=csv.reader(io.StringIO(b.decode('utf-8-sig'),newline=''),strict=True)
    h=next(r,[]);need(h and len(h)==len(set(h)) and all(h),'bad header');data=[]
    for row in r:
        need(len(row)==len(h),'row width');data.append(dict(zip(h,row)))
    need(data,'empty table');return data

def emit(rows):
    need(rows,'no rows');b=io.StringIO(newline='');h=list(rows[0]);w=csv.DictWriter(b,fieldnames=h,lineterminator='\n');w.writeheader()
    for r in rows:need(list(r)==h,'nonuniform fields');w.writerow(r)
    return b.getvalue().encode()

def keyed(seq,keys):
    d={}
    for r in seq:
        t=tuple(r[k] for k in keys);need(t not in d,'duplicate key');d[t]=r
    return d

def identity(st,d,s):return (d,s) if st=='FORT' else (st+'_'+d,st+'_'+s)

def study(g):return g.split('_')[0]
def split(g):return g[3:] if g in REPEAT else 'prospective'
def pct(x,y):return round(100*x/y,6) if y else ''

def control():
    with zipfile.ZipFile(REF) as z:
        expected={k.split('/',1)[1]:v['sha256'] for k,v in ANCHOR['aggregates'].items() if k.startswith('thresholds/')}
        need(sorted(z.namelist())==sorted(expected) and all(digest(z.read(n))==v for n,v in expected.items()),'threshold reference')
    need(sha(KIT/'scripts/review_checks.py')==sha(ROOT.parent/'thresholds/reviewer/review_checks.py'),'review script')

def textsha(f):return digest(f.read_bytes().replace(b'\r\n',b'\n'))
def first_visits():
    out={};keys=table(I/'keys.csv');need(textsha(I/'keys.csv')==ANCHOR['index']['keys.csv'],'roster')
    for g,f in INPUT.items():
        n=SIZES[g];sig=sha(f)
        need(sig==load(f.parent/'run.json')['input_sha256'] and textsha(f)==ANCHOR['pilots'][g]['input_counts.csv'],'original first counts')
        data=table(f);need(list(data[0])==SCHEMA,'first header')
        expected={identity(x['study'],x['dID'],x['sID']) for x in keys if x['study']==study(g) and x['tvt']==split(g) and x['first']=='True'}
        need(len(expected)==n and len({d for d,s in expected})==len({s for d,s in expected})==n,'first identities')
        need(set(keyed(data,KEYS))=={(*k,j,*e) for k,j,e in itertools.product(expected,INST,EP)},'first visit exact grid')
        out[g]=dict(donors=n,rows=len(data),sha256=sig,author_first_match=True)
    return out

