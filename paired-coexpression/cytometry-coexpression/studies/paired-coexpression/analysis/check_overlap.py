"""Secondary partial-overlap sensitivity for the paired FORT/R1/R2 analysis.

Reads the original count runner's working directory without altering it.
Use the original ordering of input_counts.csv. See README.md.
"""
from pathlib import Path
import argparse, hashlib, json, platform
import numpy as np
import pandas as pd
import scipy
from scipy.stats import hypergeom

SEED=20261218
REPS=30
ALPHA=.05
KEY=['parent','marker_A','marker_B']
PCTS=[5,10,20]

def lower(N,n,k,tail):
    # P_T(X>=k) = P_{N-T}(number of failures <= n-k).
    lo=k.copy()
    hi=N-n+k
    while True:
        ii=np.flatnonzero(lo<hi)
        if not len(ii):return lo
        t=(lo[ii]+hi[ii])//2
        good=hypergeom.cdf(n[ii]-k[ii],N[ii],N[ii]-t,n[ii])>=tail
        hi[ii[good]]=t[good]
        lo[ii[~good]]=t[~good]+1

def limits(N,n,k,tail):
    return lower(N,n,k,tail), N-lower(N,n,n-k,tail)

def intersect(N,A,B,Q,joint,use_signs):
    al,au=A
    bl,bu=B
    ql,qu=Q
    if not use_signs:
        return np.maximum(ql,al+bl-N),np.minimum(np.minimum(au,bu),qu)
    pp,pn,np_,nn=joint
    return (np.maximum(np.maximum(ql,pp),al+bl-N+nn),
            np.minimum(np.minimum(au-pn,bu-np_),qu))

def data(path):
    counts=pd.read_csv(path/'input_counts.csv',dtype={'donor':str,'specimen':str})
    x=counts[['pp','pn','np','nn']].to_numpy()
    m=counts.donor.nunique()
    assert np.issubdtype(x.dtype,np.integer) and (x>=0).all()
    assert (x.sum(1)==counts.parent_count).all()
    assert 1< m and len(counts)==12*m and counts.parent_count.between(1,10**9).all()
    assert len(counts[['donor','specimen']].drop_duplicates())==counts.specimen.nunique()==m
    assert not counts.duplicated(KEY+['donor','instrument']).any()
    assert set(counts.instrument)=={'lx','navios'} and len(counts.groupby(KEY))==6
    rng=np.random.default_rng(SEED)
    srng=np.random.default_rng(SEED+1)
    draws=[]
    for i,row in enumerate(x):
        N=int(row.sum())
        n=2*N//5
        for rep in range(REPS):
            a=rng.multivariate_hypergeometric(row,n)
            b=rng.multivariate_hypergeometric(row-a,n)
            for pct in PCTS:
                j=pct*N//100
                sub=srng.multivariate_hypergeometric(a,j)
                removed=srng.multivariate_hypergeometric(b,j)
                obs_b=b-removed+sub
                draws.append([i,rep,pct,n,j,a[0]+a[1],obs_b[0]+obs_b[2],*sub])
    r=pd.DataFrame(draws,columns=['table','mask','pct','n','j','kA','kB','kJoint','jpn','jnp','jnn'])
    d=r.join(counts,on='table',validate='many_to_one')
    old=pd.read_csv(path/'bridge_bounds.csv.gz',dtype={'donor':str,'specimen':str})
    for k in ['table','mask','pct','n','j','kA','kB','kJoint','donor','specimen','instrument',
              *KEY,'parent_count','pp','pn','np','nn']:
        if not np.array_equal(old[k].to_numpy(),d[k].to_numpy()):
            raise ValueError('Original exposure mismatch in '+k)
    return d,old,m

def calculate(d,old,m):
    N,n,j,a,b,pp,pn,np_,nn=[d[k].to_numpy() for k in
        ('parent_count','n','j','kA','kB','kJoint','jpn','jnp','jnn')]
    assert np.array_equal(pp+pn+np_+nn,j)
    out={}
    F=2*m
    out['joint_subset']=limits(N,j,pp,ALPHA/(2*F))
    for label,w in [('equal',1/3),('direct80',.8)]:
        t=ALPHA*(1-w)/(4*F)
        if label=='equal':t=ALPHA/(6*F)
        A=limits(N,n,a,t)
        B=limits(N,n,b,t)
        Q=limits(N,j,pp,ALPHA/(6*F) if label=='equal' else ALPHA*w/(2*F))
        for use in (False,True):
            name=label+('_signs' if use else '_original')
            out[name]=intersect(N,A,B,Q,(pp,pn,np_,nn),use)
        l,u=out[label+'_original']
        ll,uu=out[label+'_signs']
        assert (ll>=l).all() and (uu<=u).all()
    for method,prefix in [('equal_original','combined'),('joint_subset','subset')]:
        for arr,side in zip(out[method],('L','U')):
            if not np.array_equal(arr,old[prefix+'_'+side].to_numpy()):
                raise ValueError('Original count limits mismatch '+method+side)
    return out

def summarize(d,out,m):
    ii,jj=np.triu_indices(m,1)
    rows=[]
    for key,g in d.groupby(KEY+['pct']):
        g=g.sort_values(['mask','instrument','donor'])
        assert (g.groupby(['mask','instrument']).donor.nunique()==m).all()
        idx=g.index.to_numpy()
        def grid(v):return np.asarray(v,dtype=np.int64).reshape(REPS,2,m)
        N=grid(g.parent_count)
        truth=grid(g.pp)
        def signs(l,u):
            valid=l<=u
            pos=l[:,:,ii]*N[:,:,jj]>u[:,:,jj]*N[:,:,ii]
            neg=u[:,:,ii]*N[:,:,jj]<l[:,:,jj]*N[:,:,ii]
            vote=np.where(valid[:,:,ii]&valid[:,:,jj],pos.astype(int)-neg.astype(int),0)
            return np.where(vote[:,0]==vote[:,1],vote[:,0],0)
        ref=signs(truth,truth)
        assert (ref==ref[0]).all()
        good={}
        for name,(L,U) in out.items():
            l,u=grid(L[idx]),grid(U[idx])
            empty=l>u
            miss=(l>truth)|(u<truth)
            pred=signs(l,u)
            ok=(pred!=0)&(pred==ref)
            wrong=(pred!=0)&(pred!=ref)
            good[name]=ok
            correct=ok.sum(axis=1)
            improved=ok&~good['equal_original'] if 'equal_original' in good else None
            lost=~ok&good['equal_original'] if 'equal_original' in good else None
            rows.append(dict(zip(KEY+['overlap_pct'],key),method=name,donors=m,masks=REPS,
                pairs=len(ii),concordant=(ref[0]!=0).sum(),mean_correct=correct.mean(),
                mean_abstained=(pred==0).sum(axis=1).mean(),total_wrong=wrong.sum(),
                mean_gain_vs_original=None if improved is None else improved.sum(axis=1).mean(),
                mean_lost_vs_original=None if lost is None else lost.sum(axis=1).mean(),
                delta_vs_subset=(correct-good['joint_subset'].sum(axis=1)).mean(),
                mean_width_pp=np.mean(100*(u-l)[~empty]/N[~empty]) if (~empty).any() else None,
                intervals=truth.size,misses=miss.sum(),families_with_miss=miss.any(axis=(1,2)).sum(),
                empty=empty.sum()))
    return pd.DataFrame(rows)

def main():
    if not __debug__:raise RuntimeError('Run without -O')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('original_results',type=Path)
    p.add_argument('fresh_output_directory',type=Path)
    args=p.parse_args()
    root=args.original_results
    dest=args.fresh_output_directory
    if dest.exists():raise FileExistsError(dest)
    d,old,m=data(root)
    results=calculate(d,old,m)
    t=summarize(d,results,m)
    dest.mkdir(parents=True,exist_ok=False)
    t.to_csv(dest/'overlap_results.csv',index=False)
    audit=dict(donors=m,masks=REPS,seed=SEED,alpha=ALPHA,all_exposures_match=True,
        original_and_subset_intervals_match=True,nesting_checked=True,
        python=platform.python_version(),numpy=np.__version__,pandas=pd.__version__,scipy=scipy.__version__,
        script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    (dest/'checks.json').write_text(json.dumps(audit,indent=2)+'\n',encoding='utf-8')
    print(t.pivot(index=KEY+['overlap_pct'],columns='method',values='mean_correct').round(2).to_string())
    print(t.groupby('method')[['total_wrong','misses','families_with_miss','empty']].sum().to_string())

if __name__=='__main__':main()
