"""Read-only Stage 1 crosswalk, using the first release as the numerical baseline.
All R2 comparisons are secondary and exploratory. No allocation selection.
"""
from pathlib import Path
import hashlib, json, zipfile, itertools, math, platform, sys
import numpy as np
import pandas as pd
import scipy
ROOT=Path(__file__).resolve().parents[1]
NEW=ROOT/'new'; LOCAL=ROOT/'local'; PACK=ROOT/'overlap'
PROVENANCE=json.loads((LOCAL/'intake.json').read_bytes())
FOLDERS={g:Path(d['directory']) for g,d in PROVENANCE['five_groups'].items()}
PRIOR=FOLDERS['FORT'].parent
FIRST=ROOT.parent/'primary.zip'
SIZE={'FORT':14,'R1_train':50,'R1_validation':50,'R1_test':53,'R2':52}
SCOPES={'FORT':'exploratory pilot','R1_train':'development: training','R1_validation':'development: validation','R1_test':'development: test','R2':'secondary and exploratory'}
END=[(p,a,b) for p in ('CD4','CD8') for a,b in [('CD27','CD28'),('CD57','CD27'),('CD57','PD1')]]
LEVELS=(5,10,20)
METH=['joint_subset','equal_original','equal_signs','direct80_original','direct80_signs']
KEY=['parent','marker_A','marker_B','overlap_pct','method']
NUM='donors masks pairs concordant mean_correct mean_abstained total_wrong mean_gain_vs_original mean_lost_vs_original delta_vs_subset mean_width_pp intervals misses families_with_miss empty'.split()
MATCH={'joint_subset_alone':'joint_subset','combined':'equal_original'}
TOL=1.e-8

def sha(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest()
def require(ok,label):
    if not ok: raise ValueError(label)
def frame(f):return pd.read_csv(f,float_precision='round_trip',keep_default_na=False,na_values=[''])
def load(g):return frame(NEW/g/'overlap_results.csv')
def unchanged():
    require(__debug__ and sys.version_info[:2]==(3,12),'runtime')
    for f,h in PROVENANCE['read_only_sha256'].items(): require(sha(f)==h,'changed input: '+Path(f).name)
    return True

def maxabs(x,y,name,tol=TOL,blanks=False):
    a,b=np.asarray(x,dtype=float),np.asarray(y,dtype=float)
    a,b=np.broadcast_arrays(a,b)
    if blanks:
        require(np.array_equal(np.isnan(a),np.isnan(b)),name+' missing mismatch')
        keep=~np.isnan(a);a,b=a[keep],b[keep]
    require(a.size and np.isfinite(a).all() and np.isfinite(b).all(),name+' nonfinite')
    err=float(np.abs(a-b).max())
    require(err<tol,name+' discrepancy '+str(err))
    return err

def ordered(df,expected,name):
    require(len(df)==len(expected) and not df.duplicated(KEY).any() and set(map(tuple,df[KEY].to_numpy()))==expected,name+' grid')
    return df.set_index(KEY).sort_index()

def compare(g,results):
    m=SIZE[g]; n=m*(m-1)//2
    require(list(results)==KEY+NUM,'schema')
    grid={(*ep,p,t) for ep,p,t in itertools.product(END,LEVELS,METH)}
    base={k for k in grid if k[-1] in MATCH.values()}
    full=ordered(results,grid,'follow-up')
    for fld in NUM:
        missing=(results.method=='joint_subset') if fld in ['mean_gain_vs_original','mean_lost_vs_original'] else np.zeros(len(results),dtype=bool)
        require(np.array_equal(missing,results[fld].isna()) and np.isfinite(results.loc[~missing,fld]).all(),'missing '+fld)
    for fld,val in [('masks',30),('pairs',n),('donors',m),('intervals',2*m*30)]:require(full[fld].eq(val).all(),fld)
    for fld in ['concordant','misses','families_with_miss','empty','total_wrong']:
        require((full[fld]>=0).all() and (full[fld]%1==0).all(),fld)
    require(full.concordant.le(n).all() and full.misses.le(full.intervals).all() and full.families_with_miss.le(30).all() and full.families_with_miss.le(full.misses).all() and full['empty'].le(full.misses).all(),'totals')
    maxabs(full.mean_correct+full.mean_abstained+full.total_wrong/30,n,'decision accounting')
    require(full.mean_abstained.ge(0).all() and full.mean_correct.between(0,full.concordant).all() and full.mean_width_pp.between(0,100).all(),'ranges')
    extract=lambda k: full.xs(k,level='method')
    for t in METH:
        e=extract(t);o=extract('equal_original');q=extract('joint_subset')
        maxabs(e.delta_vs_subset,e.mean_correct-q.mean_correct,'subset deltas')
        maxabs(e.concordant,q.concordant,'concordant')
        if t!='joint_subset': maxabs(e.mean_gain_vs_original-e.mean_lost_vs_original,e.mean_correct-o.mean_correct,'gain/loss')
    with zipfile.ZipFile(FIRST) as z:
        b=frame(z.open('bridge_summary.csv')); c=frame(z.open('interval_coverage.csv'))
    def baseline(d):
        ok=d.cohort.eq(g)&d.partition.eq('none')&d.design.isin(MATCH)&d.percent_joint.isin(LEVELS)
        if 'denominator' in d:ok &= d.denominator.eq('parent_count')
        return ordered(d[ok].rename(columns={'percent_joint':'overlap_pct'}).assign(method=lambda x:x.design.map(MATCH)),base,'first run')
    b=baseline(b);c=baseline(c);sub=full.loc[b.index]
    require(len(sub)==36 and sub.index.equals(b.index) and sub.index.equals(c.index),'36 paired rows')
    errors={fld:maxabs(sub[fld],b[fld],fld) for fld in ['mean_correct','total_wrong','mean_width_pp']}
    maxabs(sub.mean_abstained,b.mean_abstentions,'abstentions')
    for x,y in [('concordant','same_order'),('pairs','eligible_pairs'),('masks','masks'),('donors','donors')]:maxabs(sub[x],b[y],x)
    for x,y in [('intervals','intervals'),('misses','missed_intervals'),('families_with_miss','families_with_miss'),('empty','empty_intersections'),('mean_width_pp','mean_width_parent_pp')]:maxabs(sub[x],c[y],y)
    receipt=json.loads((NEW/g/'checks.json').read_bytes())
    match=dict(donors=m,masks=30,seed=20261218,alpha=.05,all_exposures_match=True,original_and_subset_intervals_match=True,nesting_checked=True,python=platform.python_version(),numpy='2.3.5',pandas='2.2.3',scipy='1.17.0',script_sha256=sha(PACK/'check_overlap.py'))
    require(receipt==match,'checks.json')
    fmax=None
    if g=='FORT':
        ctl=PACK/'fort_check'
        require(sha(ctl/'overlap_results.csv')==PROVENANCE['pilot_control'],'original normalized FORT control')
        ref=ordered(frame(ctl/'overlap_results.csv'),grid,'FORT check')
        fmax=max(maxabs(full[k],ref[k],k,tol=1.e-12,blanks=True) for k in NUM)
    return dict(group=g,role=SCOPES[g],donors=m,expected_rows=len(grid),actual_rows=len(results),original_exposure_rows=PROVENANCE['five_groups'][g]['mask_overlap_rows'],exposures_match=True,original_intervals_match=True,nesting_checked=True,baseline_rows=len(sub),baseline_matched=int(len(sub)),strict_abs_tolerance=TOL,**{'max_abs_'+k:v for k,v in errors.items()},abstentions_match=True,coverage_match=True,fort_control_rows=90 if g=='FORT' else None,reference_max_abs=fmax,passed=True)
