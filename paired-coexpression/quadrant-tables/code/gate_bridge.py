"""Experimental analysis of two archived quadrant tables with a repeated gate.

Python 3.9+. Counts alone require the standard library. Optional, aligned y0/y1/y2
caches from the original study require NumPy. All exported rows are aggregates.
See Section S1 of the supplement and the package README.txt.
"""
import argparse
import csv
import itertools
import re
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path
from statistics import median

PLOTS = [('CD27', 'CD28'), ('CD57', 'CD27'), ('CD57', 'PD1')]
# left marker, repeated gate, right marker, left plot index, right plot index
PATHS = [('CD28', 'CD27', 'CD57', 0, 1), ('CD27', 'CD57', 'PD1', 1, 2)]
# Direction and strict percentage-point cutoffs retained from the original paper.
DELTAS = (0, 1, 2, 5)
# Maximum excess disagreement in basis points of the parent count, not a fitted rate.
BUDGETS = (0, 50, 100, 200, 500, 1000)
INST = ('navios', 'lx')
SIZES = {'FORT': 14, 'R1_train': 50, 'R1_validation': 50, 'R1_test': 53, 'R2': 52}
SIGNS = ('-+', '++', '+-', '--')

def require(ok, reason):
    if not ok:
        raise ValueError(reason)

def interval(n,b,d,x,y,u,v,k=None):
    """Bounds on |A & C|. x,y count A in B+/B-, u,v count C in D+/D-.
    Shared-gate sizes are b,d. Require |B xor D| <= abs(b-d)+2*k.
    k=None ignores the shared gate. See Section S1 of the supplement.
    """
    require(n>0 and 0<=x<=b<=n and 0<=y<=n-b and 0<=u<=d<=n
            and 0<=v<=n-d, 'inconsistent input tables')
    lower, upper = max(0,x+y+u+v-n), min(x+y,u+v)
    if k is None:
        return lower, upper
    require(isinstance(k,int) and k>=0,'k must be a nonnegative integer')
    return (max(lower, x+u-max(b,d)-k, y+v-max(n-b,n-d)-k),
            min(upper, y+u+max(0,b-d)+k, x+v+max(0,d-b)+k))

def load(path):
    reports, samples, parents = defaultdict(dict), {}, {}
    with path.open(encoding='utf-8-sig',newline='') as src:
        for row in csv.DictReader(src):
            g,s,t,p,a,b = (row[h].strip() for h in
                          ('donor','specimen','instrument','parent','marker_A','marker_B'))
            require(all(re.fullmatch(r'[A-Za-z0-9_-]+',w) for w in (g,s)),
                    'unexpected donor/specimen key')
            require(t in INST and p in ('CD4','CD8') and (a,b) in PLOTS, 'unknown plot')
            require(samples.setdefault(g,s)==s, 'use exactly one visit per donor within a group')
            n=int(row['parent_count'])
            counts=tuple(int(row[h]) for h in ('pp','pn','np','nn'))
            key=(g,s,t,p)
            j=PLOTS.index((a,b))
            require(n>0 and parents.setdefault(key,n)==n and sum(counts)==n
                    and min(counts)>=0 and j not in reports[key], 'bad counts or duplicate')
            reports[key][j]=counts
    require(len(samples)>=2 and len(set(samples.values()))==len(samples)
            and len(reports)==4*len(samples) and all(len(r)==3 for r in reports.values()),
            'incomplete group or non-unique sample key')
    return reports, sorted(samples.items())

def joint_inputs(plots, path, signs):
    a,mid,c,i,j = path
    def split(index, outer, sign):
        pp,pn,np,nn=plots[index]
        if PLOTS[index][1]==outer:
            pn,np=np,pn
        return pp+np, *((pp,pn) if sign=='+' else (np,nn))
    b,x,y=split(i,a,signs[0])
    d,u,v=split(j,c,signs[1])
    return sum(plots[i]),b,d,x,y,u,v

def cache_evidence(reports, directory):
    """Only the two marginal plot masks are needed for the gate audit.
    Outer-marker intersections are for evaluation only, never for decisions.
    """
    import numpy as np
    truth, extra = {}, {}
    for key,plots in reports.items():
        with np.load(directory / ('_'.join(key)+'.npz'),allow_pickle=False) as z:
            states=[z['y'+str(j)] for j in range(3)]
        for j,t in enumerate(states):
            require(t.ndim==1 and t.dtype.kind in 'iu' and int(t.min())>=0
                    and int(t.max())<=3 and tuple(np.bincount(t.astype(int),minlength=4)[::-1])==plots[j],
                    'cached labels do not reproduce report quadrants')
        def pos(j,marker):
            return (states[j] & (2 if PLOTS[j][0]==marker else 1))!=0
        for path in PATHS:
            a,mid,c,i,j=path
            left=pos(i,mid)
            right=pos(j,mid)
            x=pos(i,a)
            y=pos(j,c)
            e=int((left^right).sum())-abs(int(left.sum())-int(right.sum()))
            require(e>=0 and e%2==0, 'inconsistent membership difference')
            extra[key,mid]=e
            for signs in SIGNS:
                truth[key,mid,signs]=int(((x if signs[0]=='+' else ~x)
                                         & (y if signs[1]=='+' else ~y)).sum())
    return extra,truth

def frequency(bounds,n):
    return tuple(Fraction(100*x,n) for x in bounds)

def directed_gaps(i,j):
    # Two worst-case separations in percentage points. At most one direction
    # can be positive. The operands are tuples for the two instruments.
    return (min(x[0]-y[1] for x,y in zip(i,j)),
            min(y[0]-x[1] for x,y in zip(i,j)))

def direction(gaps,delta):
    return int(gaps[0]>delta)-int(gaps[1]>delta)

def loss_threshold(high,low,delta):
    """Smallest cap (fraction of parent) that voids this signed gap on one instrument.
    None means even unrestricted gate disagreement cannot invalidate the gap.
    """
    n,m=high[0],low[0]
    l0=interval(*high,0)[0]
    u0=interval(*low,0)[1]
    lf=interval(*high)[0]
    uf=interval(*low)[1]
    def lost(a,b):
        return 100*(max(lf,l0-a)*m-min(uf,u0+b)*n)<=delta*n*m
    require(not lost(0,0),'direction unsupported at zero excess disagreement')
    if not lost(n//2,m//2):
        return None
    # At least one of the two floor functions jumps at the first failure.
    candidates=[]
    for size in (n,m):
        lo,hi=0,size//2
        if not lost(hi*n//size,hi*m//size):
            continue
        while hi-lo>1:
            mid=(hi+lo)//2
            if lost(mid*n//size,mid*m//size):
                hi=mid
            else:
                lo=mid
        candidates.append(Fraction(2*hi,size))
    return min(candidates)

def aggregate(group,reports,samples,evidence=None):
    n=len(samples)
    if group in SIZES:
        require(n==SIZES[group], 'unexpected size for this group')
    pairs=list(itertools.combinations(range(n),2))
    for parent,path,signs in itertools.product(('CD8','CD4'),PATHS,SIGNS):
        a,mid,c,_,_=path
        keys=[(g,s,t,parent) for g,s in samples for t in INST]
        vals=[joint_inputs(reports[key],path,signs) for key in keys]
        base=[interval(*z) for z in vals]
        meta=dict(group=group,role='exploratory',parent=parent,
                  endpoint=a+signs[0]+' '+c+signs[1],shared=mid,
                  donors=n,eligible=len(pairs),acquisitions=len(keys),
                  unequal_gate_totals=sum(z[1]!=z[2] for z in vals))
        def gaps(limits):
            f=[frequency(v,z[0]) for v,z in zip(limits,vals)]
            return [directed_gaps(f[2*i:2*i+2],f[2*j:2*j+2]) for i,j in pairs]
        baseline=gaps(base)
        if evidence is not None:
            extra,truth=evidence
            actual=[truth[k,mid,signs] for k in keys]
            ref=gaps([(q,q) for q in actual])
        modes=[('margins',None),('identical_only',None)]+[('cap',r) for r in BUDGETS]
        if evidence is not None:
            modes.append(('observed_cap',None))
        for mode,rate in modes:
            if mode=='margins':
                bounds=base
            elif mode=='identical_only':
                # With no cache this row is conditional on nesting. With a cache
                # require actual equality of memberships, else fall back to margins.
                ks=[0 if z[1]==z[2] and (evidence is None or extra[key,mid]==0) else z[0]
                    for key,z in zip(keys,vals)]
                bounds=[interval(*z,k) for z,k in zip(vals,ks)]
            else:
                ks=[(extra[k,mid]//2 if mode=='observed_cap' else z[0]*rate//20000)
                    for k,z in zip(keys,vals)]
                bounds=[interval(*z,k) for z,k in zip(vals,ks)]
            predictions=gaps(bounds)
            row=dict(meta,method=mode,excess_disagreement_pct='' if rate is None else rate/100,
                     median_width_pp=round(float(median(Fraction(100*(u-l),z[0])
                                      for (l,u),z in zip(bounds,vals))),6))
            if evidence is not None:
                bad=sum(extra[key,mid]>2*k for key,k in zip(keys,ks)) if mode!='margins' else 0
                misses=sum(not (l<=q<=u) for (l,u),q in zip(bounds,actual))
                row.update(cap_violations=bad,out_of_bounds=misses)
                require(not misses or bad,'interval miss with a supported cap')
            for delta in DELTAS:
                base_calls=[direction(x,delta) for x in baseline]
                calls=[direction(x,delta) for x in predictions]
                require(all(not b or b==p for b,p in zip(base_calls,calls)), 'non-nested result')
                incidence=Counter(k for pair,p in zip(pairs,calls) if p for k in pair)
                total=sum(bool(x) for x in calls)
                output=dict(row,delta_pp=delta,decisions=total,
                            additional_vs_margins=total-sum(bool(x) for x in base_calls),
                            after_one_donor_removed_min=total-max(incidence[i] for i in range(n)),
                            after_one_donor_removed_max=total-min(incidence[i] for i in range(n)),
                            remaining_eligible=(n-1)*(n-2)//2)
                output['median_failure_pct_added']=''
                if rate==0 and total:
                    fail=[]
                    for (i,j),p,b in zip(pairs,calls,base_calls):
                        if not p or b:
                            continue
                        if p<0:
                            i,j=j,i
                        options=[loss_threshold(vals[2*i+t],vals[2*j+t],delta) for t in (0,1)]
                        fail.append(min(x for x in options if x is not None))
                    if fail:
                        output['median_failure_pct_added']=round(float(100*median(fail)),6)
                if evidence is not None:
                    target=[direction(x,delta) for x in ref]
                    m=sum(bool(x) for x in target)
                    wrong=sum(p!=0 and p!=r for p,r in zip(calls,target))
                    require(not wrong or bad, 'wrong decision with supported cap')
                    output.update(measured_common=m,wrong=wrong,
                                  retained_pct=round(100*(total-wrong)/m,5) if m else '')
                yield output

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('group',choices=list(SIZES)+['demo'])
    parser.add_argument('counts',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('--events',type=Path,help='aligned original event-cache directory, optional')
    args=parser.parse_args()
    reports,samples=load(args.counts)
    evidence=cache_evidence(reports,args.events) if args.events else None
    result=list(aggregate(args.group,reports,samples,evidence))
    with args.output.open('x',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(result[0]))
        w.writeheader()
        w.writerows(result)
    print(args.group,len(result),'aggregate rows.', 'With reference labels.' if evidence else 'Counts only.')

if __name__=='__main__':
    main()
