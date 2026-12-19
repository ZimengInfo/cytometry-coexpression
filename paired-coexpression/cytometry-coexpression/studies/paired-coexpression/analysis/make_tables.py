"""Rebuild R2 and development tables from the frozen aggregate study."""
from pathlib import Path
from zipfile import ZipFile
import pandas as pd
from decimal import Decimal, ROUND_HALF_UP
root=Path(__file__).resolve().parents[1]
out=root/'tables'
out.mkdir(exist_ok=True)
with ZipFile(root/'resources'/'Cytometry_Part_A_aggregates.zip') as z:
    def read(n):
        return pd.read_csv(z.open(n+'.csv'),keep_default_na=False,na_values=[''])
    s,b,p,c,g=[read(n) for n in ['summary','bridge_summary','primary_contrast','interval_coverage','sensitivity_summary']]
def f(x,n=1):
    return format(Decimal(str(x)).quantize(Decimal(1).scaleb(-n),rounding=ROUND_HALF_UP),',.'+str(n)+'f')
def i(x):return f(x,0)
def sign(x):return ('$+$' if x>0 else '$-$' if x<0 else '')+f(abs(x),2 if 0 < abs(x) < 0.05 else 1)
def write(name,rows):
    lines=[(' & '.join(row)+r'\\') if isinstance(row,list) else row for row in rows]
    (out/(name+'.tex')).write_text('% From analysis/make_tables.py'+'\n'+'\n'.join(lines)+'\n',encoding='utf-8')
def base(t):
    return t[(t.cohort=='R2')&(t.denominator=='parent_count')].copy()
data=base(s)
meas=base(b)
def targets():
    for a in ['CD8','CD4']:
        for k,bb in enumerate(['CD28','CD27','PD1']):
            yield a,bb,[r'\cd{'+a[-1]+'}' if k==0 else '',[r'\ct{}',r'\dc{}',r'\dpd{}'][k]]
def groups():
    return {n:[] for n in ['primary','independence','partitions','split','overlap','components','subsets']}
tables=groups()
for a,bb,prefix in targets():
    if a=='CD4' and bb=='CD28':
        for t in tables.values():t.append(r'\addlinespace')
    u=data[(data.parent==a)&(data.marker_B==bb)].set_index('partition')
    x=u.loc['none']
    tables['primary'].append(prefix+[i(x.same_order),i(x.exact_resolved),f(100*x.D,2),i(x.exact_zero_lower),f(x.median_exact_width_pp,2)])
    assert x.measured_ties==0
    tables['independence'].append(prefix+[i(x.independence_correct),i(x.independence_opposite_concordant),
        i(x.independence_unsupported_by_both-x.independence_opposite_concordant),i(x.independence_abstentions)])
    order=['none','CD45_4','CCR7_4','tree_depth2']
    tables['partitions'].append(prefix+[i(x.same_order)]+[i(u.at[t,'exact_resolved']) for t in order])
    m=meas[(meas.parent==a)&(meas.marker_B==bb)]
    l=m[m.design=='split'].set_index('partition')
    tables['split'].append(prefix+[f(l.at[t,'mean_correct']) for t in order]+
        [f(l.at[t,'mean_width_pp'],2) for t in ['none','tree_depth2']])
    h=m[m.partition=='none']
    combined=h[h.design=='combined'].sort_values('percent_joint')
    h5=h[h.design.isin(['split','combined','joint'])].sort_values('percent_joint')
    tables['overlap'].append(prefix+[f(val) for val in h5.mean_correct])
    for k,r in enumerate(combined.itertuples()):
        tables['components'].append((prefix if k==0 else ['',''])+[i(r.percent_joint),
            f(r.mean_correct-r.delta_vs_joint_only),f(r.mean_correct),sign(r.info_gain),sign(r.allocation_effect),sign(r.delta_vs_joint_only)])
    v=base(g)
    v=v[(v.record_type=='fixed_size')&(v.parent==a)&(v.marker_B==bb)]
    y=v[v.design=='exact'].iloc[0]
    tables['subsets'].append(prefix+[f(y.mean_concordant_pairs,2),f(y.mean_correct,2),f(100*y.mean_fraction_concordant,2)]+
        [f(z,2) for z in v[v.design=='combined'].sort_values('percent_joint').delta_vs_joint_only])
for n,table in tables.items():write(n,table)
rows=[]
x=p[(p.comparison=='endpoint_specific_concordant_pairs')&(p.denominator=='parent_count')].set_index('cohort')
for label,gp in [('FORT','FORT'),('R1 training','R1_train'),('R1 validation','R1_validation'),('R1 test','R1_test'),('R2','R2')]:
    u=x.loc[gp]
    rows.append([label,i(u.donors),i(u.resolved_27_28)+'/'+i(u.total_27_28),
        i(u.resolved_57_PD1)+'/'+i(u.total_57_PD1),f(u.difference_pp,2),f(u.jackknife_se_pp,2),
        f(u.loo_min_pp,2)+'--'+f(u.loo_max_pp,2)])
write('cohorts',rows)
u=c[(c.cohort=='R2')&(c.partition=='none')&(c.design!='joint_at_combined_tail')]
labels={'joint':'Direct joint','joint_subset_alone':'Joint subset alone','combined':'Combined','split':'Disjoint'}
rows=[]
for (pct,style),w in u.groupby(['percent_joint','design']):
    rows.append([labels[style],i(pct),i(w.scalar_intervals_per_family.iloc[0]),i(w.intervals.sum()),
                 i(w.missed_intervals.sum()),i(w.families_with_miss.sum())])
write('coverage',rows)

# Exploratory designs selected after first-run review.
with ZipFile(root/'resources'/'Cytometry_overlap_stage1_aggregates.zip') as z:
    pc=pd.read_csv(z.open('paired_comparisons.csv'))
    cs=pd.read_csv(z.open('coverage_summary.csv'))
    res=pd.read_csv(z.open('R2/overlap_results.csv'))
methods=['equal_original','equal_signs','direct80_original','direct80_signs']
desc=['Equal','Equal + quadrants','80/10/10','80/10/10 + quadrants']
over=[5,10,20]
keys=['parent','marker_B','overlap_pct','method']
def signed2(x):
    return ('$+$' if x>0 else '$-$' if x<0 else '')+f(abs(x),2)
counts=[]
for method,label in zip(methods,desc):
    cells=[]
    for parent in ['CD8','CD4']:
        t=pc[(pc.parent==parent)&(pc.method==method)]
        h=t.pivot(index=['group','marker_B'],columns='overlap_pct',values='sum_delta')[over]
        assert h.shape==(15,3) and h.notna().all().all() and (h!=0).all().all()
        cells.extend([i(k) for k in (h>0).sum().values])
        cells.append(i((h.diff(axis=1).iloc[:,1:]<0).all(axis=1).sum()))
    counts.append([label]+cells)
write('trend',counts)

miss=[]
for gp,lab in [('FORT','FORT'),('R1_train','R1 training'),('R1_validation','R1 validation'),('R1_test','R1 test'),('R2','R2')]:
    u=cs[cs.group==gp].set_index('method')
    assert len(u)==5 and u.intervals.nunique()==1 and (u.mask_families==540).all()
    miss.append([lab,i(u.intervals.iloc[0])]+[i(u.at[m,'misses'])+'/'+i(u.at[m,'families_with_miss'])
                                             for m in ['joint_subset']+methods])
write('stage_coverage',miss)
r=pc.loc[pc.group=='R2'].set_index(keys)
rr=res.set_index(keys)
panel=[]
masks=[]
for a,bb,prefix in targets():
    if len(panel):
        panel.append(r'\addlinespace[2pt]')
    for pct in over:
        sub=rr.loc[(a,bb,pct,'joint_subset')]
        vals=[r.loc[(a,bb,pct,m)] for m in methods]
        assert all(abs(x.mean_subset-sub.mean_correct)<1e-10 for x in vals)
        row=prefix if pct==5 else ['','']
        panel.append(row+[str(pct),f(sub.mean_correct,2)]+[signed2(x.sum_delta/x.masks) for x in vals])
    if a=='CD4' and bb=='CD28':
        masks.append(r'\addlinespace')
    w=r.loc[(a,bb,20,'direct80_signs')]
    v=rr.loc[(a,bb,20,'direct80_signs')]
    masks.append(prefix+[f(w.mean_gained_vs_subset,2),f(w.mean_lost_vs_subset,2),
                         signed2(w.sum_delta/w.masks),f(v.mean_abstained,2),
                         '/'.join(i(k) for k in (w.masks_better,w.masks_same,w.masks_worse))])
write('paired_gains',panel)
write('mask_balance',masks)

