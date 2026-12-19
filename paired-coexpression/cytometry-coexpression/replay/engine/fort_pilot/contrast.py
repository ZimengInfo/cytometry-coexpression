"""Compute the paired descriptive contrast from exact margins, with donor jackknife."""
from pathlib import Path
import argparse
from math import comb
import numpy as np
import pandas as pd

def contrast(here):
    t=pd.read_csv(here/'all_pairs.csv',dtype={'donor_i':str,'donor_j':str})
    g=t[(t.parent=='CD8') & (t.denominator=='parent_count')]
    keys=['donor_i','donor_j']
    def select(a,b):
        return g[(g.marker_A==a)&(g.marker_B==b)][keys+['same_order','exact_resolved']]
    p=select('CD27','CD28').merge(select('CD57','PD1'),how='outer',on=keys,
        validate='one_to_one',suffixes=('_27_28','_57_PD1'))
    ids=sorted(set(p.donor_i)|set(p.donor_j))
    m=len(ids)
    assert m>=2 and len(p)==comb(m,2) and not p.isna().any().any()
    assert (p.donor_i<p.donor_j).all()
    def ratio(n,d):
        return n/d if d else float('nan')
    def compute(z,mode):
        a,b=z.same_order_27_28,z.same_order_57_PD1
        if mode=='common_concordant_pairs':
            a=b=a&b
        if mode=='all_pairs':
            a=b=pd.Series(True,index=z.index)
        ra,na=int((a&z.exact_resolved_27_28).sum()),int(a.sum())
        rb,nb=int((b&z.exact_resolved_57_PD1).sum()),int(b.sum())
        delta=100*(ratio(ra,na)-ratio(rb,nb))
        return ra,na,rb,nb,delta
    results=[]
    for mode in ['endpoint_specific_concordant_pairs','common_concordant_pairs','all_pairs']:
        full=compute(p,mode)
        loo=np.array([compute(p[(p.donor_i!=i)&(p.donor_j!=i)],mode)[-1] for i in ids])
        ok=np.isfinite(loo).all() and m>2
        limits=[loo.min(),loo.max(),np.sqrt((m-1)/m*np.sum((loo-loo.mean())**2))] if ok else [np.nan]*3
        results.append([mode,m,*full,*limits,int(np.sum(~np.isfinite(loo)))])
    out=pd.DataFrame(results,columns=['comparison','donors','resolved_27_28','total_27_28',
        'resolved_57_PD1','total_57_PD1','difference_pp','loo_min_pp','loo_max_pp',
        'jackknife_se_pp','undefined_loo'])
    out.to_csv(here/'primary_contrast.csv',index=False)
    print(out.to_string(index=False))

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('results_dir',nargs='?',type=Path,default=Path(__file__).resolve().parent)
    contrast(p.parse_args().results_dir)
