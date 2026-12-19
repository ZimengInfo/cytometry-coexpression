"""Audit output totals, simultaneous interval coverage and inversion for small frames."""
from math import comb
from itertools import product
import numpy as np
import pandas as pd
from analyze import HERE, total_limits, ALPHA

def check_small_frames():
    tested = 0
    for h in [1, 28, 56, 84]:
        # Compare the binary search to direct integer combinatorics at each tail.
        cases=[]
        for N in range(1,19):
            for n in range(0,N+1):
                for k in range(0,n+1):
                    good=[]
                    for T in range(k,N-n+k+1):
                        greater=sum(comb(T,x)*comb(N-T,n-x) for x in range(k,n+1))
                        smaller=sum(comb(T,x)*comb(N-T,n-x) for x in range(k+1))
                        if min(greater,smaller)*40*h >= comb(N,n):
                            good.append(T)
                    cases.append([N,n,k,min(good),max(good)])
        N,n,k,low,high=np.asarray(cases).T
        x,y=total_limits(N,n,k,ALPHA/(2*h))
        assert np.array_equal(x,low) and np.array_equal(y,high)
        tested+=len(cases)
    print('Small-frame inversions verified',tested)

def audit(here=HERE, fort=True):
    ids=['parent','marker_A','marker_B']
    b=pd.read_csv(here/'masked_bounds.csv.gz')
    c=pd.read_csv(here/'bridge_bounds.csv.gz')
    out=[]
    for t,design,pct in [(b,'split',0),(b,'joint',40)]+[
        (c[c.pct==p],d,p) for p,d in product([5,10,20],['combined','subset'])]:
        ok=t.pp.between(t[design+'_L'],t[design+'_U'])
        for key,g in t.assign(ok=ok).groupby(ids):
            families=g.groupby('mask').ok.all()
            out.append([*key,design,pct,len(g),int((~g.ok).sum()),len(families),
                        int((~families).sum()),families.mean()])
    report=pd.DataFrame(out,columns=ids+['design','joint_pct','intervals','missed_intervals',
                  'mask_families','families_with_miss','empirical_family_coverage'])
    report.to_csv(here/'interval_coverage.csv',index=False)
    print(report.groupby('design')[['intervals','missed_intervals','families_with_miss']].sum())
    exact=pd.read_csv(here/'summary.csv').query("denominator=='parent_count'").sort_values(ids)
    paired=pd.read_csv(here/'all_pairs.csv').query("denominator=='parent_count'")
    compare=paired.groupby(ids)[['same_order','exact_resolved']].sum().reset_index()
    assert exact[ids+['same_order','exact_resolved']].reset_index(drop=True).equals(compare)
    if fort:
        assert exact.same_order.tolist()==[86,80,90,88,85,84]
        assert exact.exact_resolved.tolist()==[82,0,0,53,17,0]
        assert (pd.read_csv(here/'marginal_checks.csv').difference!=0).sum()==1
    print('Exact comparisons agree between vectorized and integer implementations')

if __name__=='__main__':
    check_small_frames()
    audit()
