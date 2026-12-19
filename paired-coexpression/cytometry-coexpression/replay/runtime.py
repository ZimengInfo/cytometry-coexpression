"""Version-locked subprocess runner; all byproducts and traces stay below a fresh job."""
import json, os, sys, platform, shutil, subprocess, time, csv
from pathlib import Path
from controls import fresh, digest, load, store, require, verify_inputs

BASE=Path(__file__).resolve().parent
LOCK=load(BASE/'frozen.json')
from summary_inputs import WHOLE
REFERENCE={k:LOCK['reference'][k] for k in WHOLE}
STUDY=BASE.parent/'studies'/'paired-coexpression'
DISPLAY={name.removeprefix('inputs/'):h for h,name in (row.split('  ',1) for row in (STUDY/'INPUTS.sha256').read_text().splitlines())}
GROUPS=('FORT','R1_train','R1_validation','R1_test','R2')
R1=GROUPS[1:4]

class Trace:
    def __init__(self,root):self.root=root
    def stop(self,stage,key,expected=None,actual=None):
        failure=self.root/'STOP.json'
        if not failure.exists():store(failure,dict(stage=stage,check=key,expected=expected,actual=actual))
        raise ValueError('mismatch or failed command: '+stage+' / '+key+'; preserve job and investigate STOP.json and logs')
    def equal(self,stage,key,actual,expected):
        require(not (self.root/'STOP.json').exists(),'stopped run')
        if actual!=expected:self.stop(stage,key,expected,actual)
        with (self.root/'checks.csv').open('a',newline='',encoding='utf8') as f:
            w=csv.writer(f)
            if not f.tell():w.writerow(['stage','check','actual','expected','status'])
            w.writerow([stage,key,actual,expected,'PASS'])

def check_data(data):
    from controls import input_grid
    names=input_grid(data)
    require(names==set(LOCK['assets']), 'provide exactly the four data archives')
    for n in sorted(names):
        spec=LOCK['assets'][n]
        require((data/n).stat().st_size==spec['size'] and digest(data/n)==spec['sha256'],'public file: '+n)
    return len(names)

def make_env():
    env=os.environ.copy()
    for k in ['PYTHONHOME','PYTHONPATH','PYTHONOPTIMIZE','PYTHONINSPECT','PYTHONSTARTUP','PYTHONWARNINGS','PAIRED_7Z','PAIRED_DATA']:env.pop(k,None)
    env.update(PYTHONNOUSERSITE='1',PYTHONDONTWRITEBYTECODE='1',PYTHONUTF8='1',MKL_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',NUMEXPR_NUM_THREADS='1',MPLBACKEND='Agg',SOURCE_DATE_EPOCH='1704067200')
    return env

def require_runtime(exe,env,ver):
    code="import importlib.metadata as m,sys,json,platform; print(json.dumps([platform.python_version(),platform.python_implementation(),__debug__,{n:m.version(n) for n in sys.argv[1:]}]))"
    lock=dict(line.strip().split('==') for line in (BASE/('requirements-'+ver+'.txt')).read_text().splitlines() if line.strip())
    got=json.loads(subprocess.check_output([str(exe),'-I','-B','-c',code,*lock],env=env))
    require(got==[{'313':'3.13.5','312':'3.12.14'}[ver],'CPython',True,lock],'runtime or dependency mismatch: '+ver)
    return got

class Job(Trace):
    def __init__(self,output,python312):
        require(__debug__ and sys.flags.optimize==0,'assertions required')
        super().__init__(fresh(Path(output).resolve()));self.logs=fresh(self.root/'logs')
        self.py={'313':sys.executable,'312':str(Path(python312).absolute())}
        base=make_env();base['MPLCONFIGDIR']=str(fresh(self.root/'mpl'))
        self.env={v:base.copy() for v in self.py}
        versions={v:require_runtime(self.py[v],self.env[v],v) for v in self.py}
        store(self.root/'versions.json',versions)
        self.ref=STUDY
        verify_inputs(self.ref/'inputs',DISPLAY)
        self.equal('reference','direct study inputs',len(REFERENCE),12)
        self.work=self.root/'analysis';self.out=fresh(self.root/'regenerated')
        self.local=self.work/'local'
    def run(self,tag,script,*args,ver='313',cwd=None):
        print('RUN',tag,flush=True);start=time.monotonic()
        # Downstream receipt readers require exact stdout for these commands. Keep all
        # stderr separately in this case, including interpreter startup diagnostics.
        from contextlib import ExitStack
        with ExitStack() as stack:
            f=stack.enter_context((self.logs/(tag+'.log')).open('xb'))
            err=subprocess.STDOUT
            if tag.startswith(('influence_', 'matched_R1_','paired_R1_')):
                err=stack.enter_context((self.logs/(tag+'.stderr.log')).open('xb'))
            r=subprocess.run([self.py[ver],'-B',str(script),*map(str,args)],cwd=cwd or self.work,
                             env=self.env[ver],stdin=subprocess.DEVNULL,stdout=f,stderr=err)
        self.equal('process',tag,r.returncode,0)
        print('OK',tag,round(time.monotonic()-start,2),'s',flush=True)
