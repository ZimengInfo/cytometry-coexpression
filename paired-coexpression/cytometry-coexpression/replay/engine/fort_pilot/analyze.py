"""Reproduce the exploratory analysis of the archived FORT reported counts.

Usage: python analyze.py [path/to/fort_reported_framework_eval_v1_results.zip]
The optional archive rebuilds the compact input table. Otherwise the supplied
input is used. All outputs are written beside this script.
"""
from pathlib import Path
from itertools import combinations
import sys
import zipfile
import hashlib
import json
import numpy as np
import pandas as pd
import scipy
from scipy.stats import hypergeom

HERE = Path(__file__).resolve().parent
SEED = 20261218
REPS = 30
ALPHA = 0.05
PLATFORMS = ['navios', 'lx']
# Each set of four labels is ordered ++, +-, -+, -- in its own plot.
PAIRS = [('CD27', 'CD28', [2, 3, 4, 5]),
         ('CD57', 'CD27', [6, 7, 10, 11]),
         ('CD57', 'PD1', [8, 9, 12, 13])]

def validate(t, require_fort=True):
    m = int(t.donor.nunique())
    assert m >= 2 and (not require_fort or m == 14)
    assert not t.isna().any().any()
    assert len(t) == 12*m and m == t.specimen.nunique()
    assert set(zip(t.marker_A,t.marker_B)) == {(a,b) for a,b,_ in PAIRS}
    names = ['CD3_count','parent_count','pp','pn','np','nn']
    assert all(pd.api.types.is_integer_dtype(t[c]) for c in names)
    assert t.CD3_count.max() < 10**9
    assert (t.groupby(['donor','instrument']).CD3_count.nunique()==1).all()
    assert len(t[['donor','specimen']].drop_duplicates()) == m
    assert not t.duplicated(['donor','instrument','parent','marker_A','marker_B']).any()
    assert set(t.instrument) == set(PLATFORMS) and set(t.parent) == {'CD4','CD8'}
    assert (t.parent_count > 0).all() and (t.parent_count <= t.CD3_count).all()
    cells = t[['pp','pn','np','nn']].to_numpy()
    assert (cells >= 0).all() and np.array_equal(cells.sum(1),t.parent_count)
    audits = []
    for key,g in t.groupby(['donor','specimen','instrument','parent']):
        assert g.parent_count.nunique() == g.CD3_count.nunique() == 1
        groups = g.set_index(['marker_A','marker_B'])
        first, second, third = [groups.loc[(a,b)] for a,b,_ in PAIRS]
        for marker,x,y in [('CD27',first.pp+first.pn,second.pp+second['np']),
                           ('CD57',second.pp+second.pn,third.pp+third.pn)]:
            audits.append([*key,marker,x,y,x-y])
    pd.DataFrame(audits,columns=['donor','specimen','instrument','parent','marker',
                 'count_in_first_plot','count_in_second_plot','difference']).to_csv(
                 HERE/'marginal_checks.csv',index=False)

def lower_total(N, n, k, tail):
    # Smallest full-frame success count T for which Pr_T(K >= k) >= tail.
    lo = k.copy()
    hi = N - n + k
    while np.any(lo < hi):
        ix = np.flatnonzero(lo < hi)
        mid = (lo[ix]+hi[ix])//2
        accept = hypergeom.sf(k[ix]-1,N[ix],mid,n[ix]) >= tail
        hi[ix[accept]] = mid[accept]
        lo[ix[~accept]] = mid[~accept]+1
    return lo

def total_limits(N,n,k,tail):
    return lower_total(N,n,k,tail), N-lower_total(N,n,n-k,tail)

def simulate(counts):
    rng = np.random.default_rng(SEED)
    draws = []
    for i,row in enumerate(counts):
        n = 2*int(row.sum())//5
        for rep in range(REPS):
            first = rng.multivariate_hypergeometric(row,n)
            second = rng.multivariate_hypergeometric(row-first,n)
            draws.append([i,rep,n,first[0]+first[1],second[0]+second[2],first[0]])
    return pd.DataFrame(draws,columns=['table','mask','n','kA','kB','kJoint'])

def interval_direction(left_low,left_high,right_low,right_high):
    return (left_low > right_high).astype(int)-(left_high < right_low).astype(int)

def paired_descriptions(bounds):
    # Strict cross-products keep exact ties unresolved, including zero counts.
    records = []
    m = bounds.donor.nunique()
    pairs = np.array(list(combinations(range(m),2)))
    i,j = pairs.T
    for (parent,marker_a,marker_b),g in bounds.groupby(['parent','marker_A','marker_B']):
        g = g.sort_values(['mask','instrument','donor'])
        # Sorting is lexicographic, giving lx first and navios second.
        assert (g.groupby(['mask','instrument']).donor.nunique() == m).all()
        def grid(col):
            return g[col].to_numpy(dtype=np.int64).reshape(REPS,2,m)
        def signs(low,high,denom):
            return interval_direction(low[:,:,i]*denom[:,:,j],high[:,:,i]*denom[:,:,j],
                                      low[:,:,j]*denom[:,:,i],high[:,:,j]*denom[:,:,i])
        def stable(s):
            return np.where(s[:,0]==s[:,1],s[:,0],0)
        for denominator in ['parent_count','CD3_count']:
            den = grid(denominator)
            observed = signs(grid('pp'),grid('pp'),den)
            truth = stable(observed)
            assert (truth == truth[0]).all()
            for design in ['exact','split','joint','independence']:
                if design == 'independence':
                    value = grid('A')*grid('B')
                    # Fourth-order products can overflow 64-bit integers.
                    v=value[:1].astype(object)
                    decision = signs(v,v,(den*grid('parent_count'))[:1].astype(object))
                else:
                    decision = signs(grid(design+'_L'),grid(design+'_U'),den)
                common = stable(decision)
                for rep in range(1 if design in ('exact','independence') else REPS):
                    true = truth[rep]
                    claimed = common[rep]
                    correct = (claimed != 0)&(true == claimed)
                    wrong = (claimed != 0)&(claimed != true)
                    tied = (observed[rep]==0).any(0)
                    both = (true!=0).sum()
                    if design == 'exact':
                        assert not wrong.any()
                    records.append([parent,marker_a,marker_b,denominator,design,rep,both,
                        int(tied.sum()),int(len(pairs)-both-tied.sum()),int(correct.sum()),
                        int(wrong.sum()),int((claimed==0).sum()),int(((true!=0)&(claimed==0)).sum())])
    return pd.DataFrame(records,columns=['parent','marker_A','marker_B','denominator','design',
        'mask','observed_same_order','observed_tie_either','observed_reversal',
        'supported_correct','supported_incorrect_or_discordant','unresolved','same_order_unresolved'])

def run(require_fort=True):
    t = pd.read_csv(HERE/'input_counts.csv', dtype={'donor':str,'specimen':str})
    validate(t, require_fort=require_fort)
    t['A'] = t.pp+t.pn
    t['B'] = t.pp+t['np']
    t['exact_L'] = (t.A+t.B-t.parent_count).clip(lower=0)
    t['exact_U'] = np.minimum(t.A,t.B)
    assert ((t.exact_L<=t.pp)&(t.pp<=t.exact_U)).all()
    t.to_csv(HERE/'exact_bounds.csv',index=False)
    sim = simulate(t[['pp','pn','np','nn']].to_numpy())
    b = sim.join(t,on='table',validate='many_to_one')
    N = b.parent_count.to_numpy()
    n = b.n.to_numpy()
    # For each of the six endpoints separately, simultaneously cover all donors
    # x 2 instruments. The two observation designs each have their own 95% budget.
    intervals = t.donor.nunique()*2
    aL,aU = total_limits(N,n,b.kA.to_numpy(),ALPHA/(4*intervals))
    bL,bU = total_limits(N,n,b.kB.to_numpy(),ALPHA/(4*intervals))
    b['split_L'] = np.maximum(0,aL+bL-N)
    b['split_U'] = np.minimum(aU,bU)
    b['joint_L'],b['joint_U'] = total_limits(N,n,b.kJoint.to_numpy(),ALPHA/(2*intervals))
    for design in ['split','joint']:
        low,high=b[design+'_L'],b[design+'_U']
        assert ((low>=0)&(high>=low)&(high<=N)).all()
        b[design+'_contains'] = (low<=b.pp)&(b.pp<=high)
    b.to_csv(HERE/'masked_bounds.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    comparisons = paired_descriptions(b)
    comparisons.to_csv(HERE/'contrast_results.csv',index=False)
    summaries=[]
    for key,g in t.groupby(['parent','marker_A','marker_B']):
        for denominator in ['parent_count','CD3_count']:
            c = comparisons
            c = c[(c.parent==key[0])&(c.marker_A==key[1])&(c.marker_B==key[2])&
                  (c.denominator==denominator)]
            exact = c[c.design=='exact'].iloc[0]
            pred = c[c.design=='independence'].iloc[0]
            row = dict(parent=key[0],marker_A=key[1],marker_B=key[2],denominator=denominator,
                       same_order=exact.observed_same_order,measured_reversals=exact.observed_reversal,
                       measured_ties=exact.observed_tie_either,exact_resolved=exact.supported_correct,
                       independence_correct=pred.supported_correct,
                       independence_unsupported_by_both=pred.supported_incorrect_or_discordant,
                       median_exact_width_pp=(100*(g.exact_U-g.exact_L)/g[denominator]).median())
            for design in ['split','joint']:
                x = c[c.design==design]
                row[design+'_mean_correct'] = x.supported_correct.mean()
                row[design+'_min_correct'] = x.supported_correct.min()
                row[design+'_max_correct'] = x.supported_correct.max()
                row[design+'_incorrect_sum'] = x.supported_incorrect_or_discordant.sum()
            summaries.append(row)
    summary=pd.DataFrame(summaries)
    summary.to_csv(HERE/'summary.csv',index=False)
    print(summary.round(3).to_string(index=False))
    metadata={'seed':SEED,'mask_repetitions':REPS,'alpha_per_endpoint_per_design':ALPHA,
              'pandas':pd.__version__,'numpy':np.__version__,'scipy':scipy.__version__,
              'input_sha256':hashlib.sha256((HERE/'input_counts.csv').read_bytes()).hexdigest()}
    (HERE/'run.json').write_text(json.dumps(metadata,indent=2)+'\n',encoding='utf8')

if __name__ == '__main__':
    run()
