"""Local files only. Verify before parsing; never extract user-controlled member paths."""
import csv, gzip, hashlib, io, json, os, re, stat, zipfile
from pathlib import Path

def require(ok, reason):
    if not ok: raise ValueError(reason)

def fresh(p):
    p=Path(p);p.mkdir(mode=0o700,parents=True,exist_ok=False);return p

def digest(x):
    if isinstance(x,bytes):return hashlib.sha256(x).hexdigest()
    with Path(x).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()

def normal(p):
    b=Path(p).read_bytes()
    return (gzip.decompress(b) if str(p).endswith('.gz') else b).replace(b'\r\n',b'\n')

def fingerprint(x):return digest(json.dumps(x,sort_keys=True,separators=(',',':'),allow_nan=False).encode())
def load(p):return json.loads(Path(p).read_bytes())
def store(p,x):
    with Path(p).open('x',encoding='utf-8',newline='\n') as f:json.dump(x,f,sort_keys=True,indent=2,allow_nan=False);f.write('\n')

def hashes(root):
    return {f.relative_to(root).as_posix():digest(f) for f in sorted(root.rglob('*')) if f.is_file()}

def copy_checked(source,target):
    import shutil
    before=hashes(source)
    shutil.copytree(source,target)
    require(before and before==hashes(target)==hashes(source),'staging copy changed')


def member(name):
    require(not re.search(r'[\\:*?<>|"\x00-\x1f]',name),'non-portable filename')
    for bit in name.split('/'):
        require(bit and bit not in ('.','..') and bit==bit.strip(' .') or bool(re.fullmatch(r'\.[\w-]+',bit)),'unsafe name')
        require(not re.fullmatch(r'con|prn|aux|nul|com\d|lpt\d',bit.split('.')[0],re.I),'reserved name')
    return name

def input_grid(root):
    from verify_bundle import inventory
    return inventory(Path(root),allow_git=False)


def verify_inputs(root,expected):
    require(input_grid(root)==set(expected),'unexpected or missing input files')
    for name,expected_hash in expected.items():
        p=root/member(name)
        require(not p.is_symlink() and p.resolve().is_relative_to(root.resolve()) and p.is_file() and digest(p)==expected_hash, 'missing or changed input: '+name)

def safe_unpack(archive,out,sha):
    require(digest(archive)==sha,'archive identity')
    with zipfile.ZipFile(archive) as z:
        seen=set(); todo=[]
        for m in z.infolist():
            name=member(m.filename.removesuffix('/'))
            require(not stat.S_ISLNK(m.external_attr>>16) and name.casefold() not in seen, 'link/duplicate member')
            seen.add(name.casefold())
            if not m.is_dir():todo.append((m,out/name))
        require(z.testzip() is None,'bad ZIP CRC');fresh(out)
        for m,p in todo:
            p.parent.mkdir(parents=True,exist_ok=True)
            with p.open('xb') as f:f.write(z.read(m))
    return out
