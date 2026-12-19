"""Verify the first aggregate ZIP and export the paired within-run comparisons."""
import argparse, zipfile, hashlib
from pathlib import Path
import numpy as np
import pandas as pd

def run(archive,output):
    with zipfile.ZipFile(archive) as z:
        assert z.testzip() is None
        def get(n):
            return pd.read_csv(z.open(n+'.csv'),keep_default_na=False,na_values=[''])
        p,s,b,g,c,q=map(get,['primary_contrast','summary','bridge_summary','sensitivity_summary',
                          'interval_coverage','gate_and_join_QC'])
        assert hashlib.sha256(z.read('PROTOCOL.md')).hexdigest() + '  PROTOCOL.md' == z.read('PROTOCOL.sha256').decode('ascii').strip()
    def eq(x,y):
        np.testing.assert_allclose(x,y,rtol=1.e-9,atol=1.e-9,equal_nan=True)
    eq(s.eligible_pairs,s.donors*(s.donors-1)//2)
    eq(s.eligible_pairs,s.same_order+s.measured_reversals+s.measured_ties)
    eq(s.same_order,s.exact_resolved+s.higher_zero_lower+s.positive_lower_but_overlap)
    eq(s.same_order,s.exact_resolved+s.neither_separates+s.only_lx_separates+s.only_navios_separates)
    eq(s.D,s.exact_resolved/s.same_order)
    eq(b.mean_correct+b.mean_wrong+b.mean_abstentions,b.eligible_pairs)
    eq(b.correct_fraction_concordant,b.mean_correct/b.same_order)
    eq(p.difference_pp,100*(p.resolved_27_28/p.total_27_28-p.resolved_57_PD1/p.total_57_PD1))
    eq(c.tail_probability,.05/(2*c.scalar_intervals_per_family))
    bc=b[b.design.eq('combined')]
    eq(bc.delta_vs_joint_only,bc.info_gain+bc.allocation_effect)
    eq(bc.delta_vs_joint_only,bc.gain_correct_pairs-bc.lost_correct_pairs)
    eq(bc.masks_better+bc.masks_equal+bc.masks_worse,bc.masks)
    print('Consistency checks passed on contrasts, summaries, bridge rows and coverage budgets',
          len(p),len(s),len(b),len(c))
    plots=q.query("row_type=='plot'")
    mismatches=plots.filter(regex='^replay_mismatches_').sum().sum()
    print('Reported plots and summed quadrant mismatch counts',int(plots.checked.sum()),int(mismatches))
    print('R2 primary contrast in percentage points',p.loc[p.is_primary,'difference_pp'].item())
    gap=g.query("cohort=='R2' and parent=='CD8' and record_type=='gap' and cut_pp==5 and denominator=='parent_count'")
    print(gap[['marker_A','marker_B','same_order','exact_resolved']].to_string(index=False))
    k=['cohort','parent','marker_A','marker_B']
    x=b[b.denominator.eq('parent_count')]
    rows=x[x.partition.eq('none') & x.design.eq('combined')]
    di=rows.pivot(index=k,columns='percent_joint',values='delta_vs_joint_only')
    di.columns=['delta_'+str(int(v))+'pct' for v in di.columns]
    print('CD8 combinations with a positive combined versus subset difference')
    print((di.xs('CD8',level='parent')>0).sum())
    rang=x.groupby(k+['design']).mean_correct.max().unstack()
    direct=rang.joint-rang.drop('joint',axis=1).max(axis=1)
    print('Direct 40% highest across all sampled designs',(direct>0).sum(),'of',len(direct))
    t=rows.merge(x[x.partition.eq('none') & x.design.eq('joint_subset_alone')][k+['percent_joint','mean_correct']],
        on=k+['percent_joint'],suffixes=('','_subset'),validate='one_to_one')
    eq(t.delta_vs_joint_only,t.mean_correct-t.mean_correct_subset)
    check=x.query("cohort=='R2' and partition=='tree_depth2' and design=='combined'")
    print('R2 tree less than no strata under partial overlap',(check.delta_vs_no_strata<0).sum(),'of',len(check))
    di['joint40_minus_best_other_sampled']=direct
    di.to_csv(output,mode='x')

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use standard Python with assertions')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('archive',type=Path)
    p.add_argument('new_csv',type=Path)
    a=p.parse_args()
    run(a.archive,a.new_csv)
