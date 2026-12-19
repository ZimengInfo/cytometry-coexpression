"""Secondary analyses of reported tables. Run after analyze.py."""
from itertools import combinations
import numpy as np
import pandas as pd
from analyze import HERE, SEED, REPS, ALPHA, total_limits, paired_descriptions

def gap_analysis(t, fort=True):
    records = []
    for key,g in t.groupby(['parent','marker_A','marker_B']):
        for denominator in ['parent_count','CD3_count']:
            by_id = g.set_index(['donor','instrument'])
            for x,y in combinations(sorted(g.donor.unique()),2):
                ds = []
                limits = []
                sd = []
                for system in ['navios','lx']:
                    a, b = by_id.loc[(x,system)], by_id.loc[(y,system)]
                    scale = int(a[denominator])*int(b[denominator])
                    def diff(c,d):
                        return int(a[c])*int(b[denominator])-int(b[d])*int(a[denominator])
                    ds.append(diff('pp','pp'))
                    limits.append((diff('exact_L','exact_U'),diff('exact_U','exact_L')))
                    sd.append(scale)
                agree = ds[0]*ds[1]>0
                resolved = all(lo>0 for lo,hi in limits) or all(hi<0 for lo,hi in limits)
                assert not resolved or agree
                rec = [*key,denominator,x,y,100*ds[0]/sd[0],100*ds[1]/sd[1],agree,resolved]
                for pct in [0,10,50,100,200,500]:
                    rec.append(agree and all(abs(v)*10000>pct*s for v,s in zip(ds,sd)))
                records.append(rec)
    ids = ['parent','marker_A','marker_B','denominator']
    cuts = ['gap_gt_'+str(i)+'bp' for i in [0,10,50,100,200,500]]
    frame = pd.DataFrame(records,columns=ids+['donor_i','donor_j','navios_i_minus_j_pp',
                         'lx_i_minus_j_pp','same_order','exact_resolved']+cuts)
    frame.to_csv(HERE/'all_pairs.csv',index=False)
    results=[]
    for k,g in frame.groupby(ids):
        for label in cuts:
            ok = g[label]
            results.append([*k,label,int(ok.sum()),int((ok&g.exact_resolved).sum())])
        if fort:
            # The pre-existing omission diagnostic only, not an exclusion from main analyses.
            audits=pd.read_csv(HERE/'marginal_checks.csv'); flagged=audits.loc[audits.difference.ne(0)]
            assert len(flagged)==1 and tuple(flagged.iloc[0][['instrument','parent','marker','difference']])==('lx','CD8','CD27',1)
            code=flagged.iloc[0].donor
            clean = g[(g.donor_i!=code)&(g.donor_j!=code)]
            results.append([*k,'omit_'+code+'_all_gaps',clean.same_order.sum(),clean.exact_resolved.sum()])
    pd.DataFrame(results,columns=ids+['filter','same_order','exact_resolved']).to_csv(
        HERE/'sensitivity_summary.csv',index=False)

def bridge(t):
    # A fixed budget of 2*n binary target-marker observations in each table.
    # J is a random subset of the first group. J new B readings replace J
    # readings removed uniformly from the second group. The first group is
    # identical to that used by analyze.py. Each J is marginally uniform.
    rng = np.random.default_rng(SEED)
    s_rng = np.random.default_rng(SEED+1)
    cells = t[['pp','pn','np','nn']].to_numpy()
    designs = [5,10,20]
    rows=[]
    for i,row in enumerate(cells):
        N = int(row.sum())
        n = 2*N//5
        for rep in range(REPS):
            first = rng.multivariate_hypergeometric(row,n)
            second = rng.multivariate_hypergeometric(row-first,n)
            for percentage in designs:
                j = percentage*N//100
                shared = s_rng.multivariate_hypergeometric(first,j)
                removed = s_rng.multivariate_hypergeometric(second,j)
                sample_B = second-removed+shared
                assert sample_B.sum()==n and j>=0
                rows.append([i,rep,percentage,n,j,first[0]+first[1],
                             sample_B[0]+sample_B[2],shared[0],first[0]])
    d = pd.DataFrame(rows,columns=['table','mask','pct','n','j','kA','kB','kJoint','directK'])
    b=d.join(t,on='table',validate='many_to_one')
    old = pd.read_csv(HERE/'masked_bounds.csv.gz')
    assert np.array_equal(d.kA.values[::3],old.kA)
    assert np.array_equal(d.directK.values[::3],old.kJoint)
    N, n, j = b.parent_count.to_numpy(),b.n.to_numpy(),b.j.to_numpy()
    frames = 2*t.donor.nunique()
    tail = ALPHA/(2*frames*3)
    aL,aU=total_limits(N,n,b.kA.to_numpy(),tail)
    bL,bU=total_limits(N,n,b.kB.to_numpy(),tail)
    qL,qU=total_limits(N,j,b.kJoint.to_numpy(),tail)
    b['split_L']=np.maximum(aL+bL-N,qL)
    b['split_U']=np.minimum(np.minimum(aU,bU),qU)
    # Comparator uses the identical j joint observations alone.
    b['joint_L'],b['joint_U']=total_limits(N,j,b.kJoint.to_numpy(),ALPHA/(2*frames))
    if (b.split_L>b.split_U).any():
        raise RuntimeError('An empty intersection requires explicit handling.')
    b.rename(columns={'split_L':'combined_L','split_U':'combined_U',
                      'joint_L':'subset_L','joint_U':'subset_U'}).to_csv(
                      HERE/'bridge_bounds.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    records=[]
    for pct,g in b.groupby('pct'):
        results = paired_descriptions(g)
        results = results[results.design.isin(['split','joint'])].copy()
        results['design'] = results.design.map({'split':'combined','joint':'joint_subset_alone'})
        results['percent_joint']=pct
        records.append(results)
    all_results=pd.concat(records)
    all_results.to_csv(HERE/'bridge_results.csv',index=False)
    groups=['parent','marker_A','marker_B','denominator','percent_joint','design']
    summary=all_results.groupby(groups).agg(mean_correct=('supported_correct','mean'),
        min_correct=('supported_correct','min'),max_correct=('supported_correct','max'),
        total_wrong=('supported_incorrect_or_discordant','sum')).reset_index()
    summary.to_csv(HERE/'bridge_summary.csv',index=False)
    show=summary[summary.denominator=='parent_count']
    print(show.pivot(index=groups[:3],columns=['design','percent_joint'],
                     values='mean_correct').round(2).to_string())
    print('Incorrect claims across all dependent rows',summary.total_wrong.sum())

if __name__=='__main__':
    table=pd.read_csv(HERE/'exact_bounds.csv')
    gap_analysis(table)
    bridge(table)