"""Read-only public inputs. Metadata and row keys only during inventory."""
import hashlib, json, subprocess as sp, re, io, binascii, csv, datetime as dt, itertools as it
from pathlib import Path, PurePosixPath
import pandas as pd
import numpy as np
import os
ROOT=Path(__file__).resolve().parents[1]; L=ROOT/'local'
SEVEN=os.environ.get('PAIRED_7Z','7z')
BATCHES=('FORT','R1','R2'); INSTR=('navios','lx'); PARENTS=('CD4','CD8'); MARKERS=(('CD27','CD28'),('CD57','CD27'),('CD57','PD1')); SIGNS=('++','+-','-+','--'); CD3='/Singlets/CD45+/CD3+'; ID=['study','dID','sID']; COLUMNS=['donor','specimen','instrument','parent','marker_A','marker_B','CD3_count','parent_count','pp','pn','np','nn']
def utc():return dt.datetime.now(dt.timezone.utc).isoformat()
def sha(p,alg='sha256'):
 if isinstance(p,bytes):return hashlib.new(alg,p).hexdigest()
 with Path(p).open('rb') as f:return hashlib.file_digest(f,alg).hexdigest()
def store(p,obj):
 with p.open('x',encoding='utf-8',newline='\n') as f:json.dump(obj,f,ensure_ascii=True,sort_keys=True,indent=2,allow_nan=False);f.write('\n')
def read(p):return json.loads(p.read_bytes())
def ensure(ok,msg):
 if not ok:raise ValueError(msg)
def originals():
 return {n:Path(os.environ['PAIRED_DATA'])/n for n in ('patientdata.7z','FORT.03-1-gatedCD3.7z','CORE.03-1-gatedCD3.7z','GATINGSETS.7z')}
def safe(n):
 n=n.replace('\\','/');parts=n.split('/')
 ensure(all(x and x not in ('.','..') and x.rstrip(' .')==x and not re.search(r'[:<>|?*"\x00-\x1F]',x) and not re.fullmatch(r'CON|NUL|AUX|PRN|COM[0-9]|LPT[0-9]',x.split('.')[0],re.I) for x in parts),'unsafe name');return n
def list7(p):
 raw=sp.check_output([SEVEN,'l','-sccUTF-8','-slt','-ba',str(p)]).decode('utf8').replace('\r','');out=[];seen=set()
 for block in raw.strip().split('\n\n'):
  x=dict(l.split(' = ',1) for l in block.splitlines());n=safe(x['Path']);sz=int(x['Size']);ensure(n.casefold() not in seen and x['Encrypted']=='-' and ' -r' in x['Attributes'] and 0<=sz<=2**29 and len(x['CRC'])==8,'duplicate or invalid archive member');seen.add(n.casefold());out.append((n,sz,x['CRC']))
 return out
def take7(p,rows,select):
 # Consume the solid stream in archive order. No archived names are used as destinations.
 with sp.Popen([SEVEN,'x','-so','-bd','-bsp0',str(p)],stdout=sp.PIPE,stdin=sp.DEVNULL) as proc:
  try:
   for n,sz,crc in rows:
    buf=proc.stdout.read(sz);ensure(len(buf)==sz and format(binascii.crc32(buf),'08X')==crc,'archive order or CRC failure')
    if select(n):yield n,buf
   ensure(not proc.stdout.read(1) and proc.wait()==0,'archive remainder or error')
  finally:
   if proc.poll() is None:proc.kill()
def projection(b):
 return pd.read_csv(io.BytesIO(b),usecols=lambda x:x in ID+['tvt','presentation_n'],dtype=str,keep_default_na=False,encoding='utf-8-sig')
def check_meta(t):
 ensure(t.dID.str.fullmatch(r'd\d{3}').all() and t.sID.str.fullmatch(r's\d{3}').all() and t.study.isin(BATCHES).all(),'bad IDs');ensure(not t.duplicated(['study','sID']).any(),'ambiguous sample key');g=t.groupby(['study','dID']);ensure((g.tvt.nunique()==1).all(),'split leak');return len(g)
def meta():
 p=originals()['patientdata.7z']; names={f'pheno/{x}_pheno_processed.csv':x for x in BATCHES}; names.update({'pheno/R1_pheno_first_processed.csv':'first','pheno/pheno_full_processed.csv':'full'})
 ds={names[n]:projection(b) for n,b in take7(p,list7(p),lambda n:n in names)}
 for k in BATCHES:ensure(set(ds[k].study)=={k},'study key');check_meta(ds[k])
 for k in ['R1','R2']:
  def norm(f):return f.sort_values(ID).reset_index(drop=True)
  pd.testing.assert_frame_equal(norm(ds[k]),norm(ds['full'].query('study==@k')))
 pd.testing.assert_frame_equal(norm(ds['first']),norm(ds['R1'].query('presentation_n=="1"')))
 t=pd.concat([ds[k] for k in BATCHES],ignore_index=True).fillna('');ensure(not ds['first'].dID.duplicated().any() and set(ds['first'].dID)==set(ds['R1'].dID),'first visit coverage');check_meta(t);t['first']=t.presentation_n.isin(['','1']);return t.sort_values(ID).reset_index(drop=True)
def check_files():
 d=read(L/'zenodo17094078.json');ensure(d['id']==17094078 and d['metadata']['access_right']=='open','wrong access');files={x['key']:x for x in d['files']};md={}
 for n,p in originals().items():
  x=files[n];ensure(p.stat().st_size==x['size'] and x['checksum']=='md5:'+sha(p,'md5'),'archive identity');md[n]={'md5':x['checksum'][4:],'size':x['size'],'sha256':sha(p)}
 ensure(md==read(ROOT/'frozen.json')['assets'],'source SHA256');return md