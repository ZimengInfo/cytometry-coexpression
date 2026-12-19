"""Aggregate-only Stage 1 reporting. All R2 comparisons are secondary and exploratory."""
from confirm import *

ALL={(*ep,p,t) for ep,p,t in itertools.product(END,LEVELS,METH)}
PART={key for key in ALL if key[-1]!='joint_subset'}
PAIRCOLUMNS=['group','role']+KEY+'masks pairs mean_correct mean_subset delta_vs_subset sum_delta min_delta max_delta masks_better masks_same masks_worse mean_gained_vs_subset mean_lost_vs_subset'.split()

def contrasts(g,x):
    y=ordered(x,ALL,g)
    require(y.masks.eq(30).all(),'mask count')
    a=y.mean_correct.unstack('method')[METH]*30
    maxabs(a,a.round(),'integer totals')
    c=a.round().astype('int64')
    j,o,s,w,h=(c[k] for k in METH)
    out=pd.DataFrame({'mean_subset':j, **{'delta_'+k:c[k]-j for k in METH[1:]},
        'signs_at_equal':s-o,'signs_at_direct80':h-w,'allocation_without_signs':w-o,
        'allocation_with_signs':h-s,'interaction':(h-w)-(s-o)})/30
    for k in METH[1:]:maxabs(out['delta_'+k],y.xs(k,level='method').delta_vs_subset,k)
    out=out.reset_index();out.insert(0,'role',SCOPES[g]);out.insert(0,'group',g)
    return out

def table_totals(g,x):
    t=ordered(x,ALL,g).groupby(level='method').agg(
        intervals=('intervals','sum'),misses=('misses','sum'),mask_families=('masks','sum'),
        families_with_miss=('families_with_miss','sum'),empty=('empty','sum'),total_wrong=('total_wrong','sum'),
        min_mean_abstained=('mean_abstained','min'),max_mean_abstained=('mean_abstained','max')).loc[METH].reset_index()
    t.insert(0,'role',SCOPES[g]);t.insert(0,'group',g)
    require(t.mask_families.eq(540).all() and t.intervals.eq(2*SIZE[g]*540).all(),'coverage totals')
    return t

def read_check(g):
    d=LOCAL/'crosscheck'; csv=d/(g+'.csv'); receipt=json.loads((d/(g+'.json')).read_bytes())
    files=dict(sampler=PRIOR/'code/masks.py',results=NEW/g/'overlap_results.csv',checks=NEW/g/'checks.json',
        oracle=ROOT/'audit/oracle.py',validator=ROOT/'audit/confirm.py',aggregates=csv)
    for k,f in files.items():require(receipt[k+'_sha256']==sha(f),'recomputation checksum '+k)
    for k,v in dict(group=g,role=SCOPES[g],frames=PROVENANCE['five_groups'][g]['mask_overlap_rows'],checked_rows=90,
            exposures_and_directK=True,both_baseline_bounds=True,covered_components_imply_covered_truth=True).items():
        require(receipt[k]==v,'recheck '+k)
    errors=receipt['max_abs_by_column']
    require(set(errors)==set(NUM) and all(0<=a<1.e-10 for a in errors.values()) and max(errors.values())==receipt['max_abs_error'],'oracle results')
    return receipt,frame(csv)

def matched(g,x,pairs):
    require(list(pairs)==PAIRCOLUMNS and pairs.group.eq(g).all() and pairs.role.eq(SCOPES[g]).all(),'group/columns')
    y=ordered(x,ALL,'results');p=ordered(pairs,PART,'paired'); direct=y.xs('joint_subset',level='method')
    require(np.isfinite(p.drop(columns=['group','role']).to_numpy(dtype=float)).all(),'nonfinite')
    for col in ['masks','pairs','mean_correct','delta_vs_subset']:maxabs(p[col],y.loc[p.index,col],col)
    maxabs(p.mean_subset,direct.mean_correct.reindex(p.index.droplevel('method')),'same subset')
    maxabs(p.mean_correct-p.mean_subset,p.delta_vs_subset,'delta')
    maxabs(p.delta_vs_subset*p.masks,p.sum_delta,'integer delta')
    maxabs(p.mean_gained_vs_subset-p.mean_lost_vs_subset,p.delta_vs_subset,'gain-loss')
    wins=p[['masks_better','masks_same','masks_worse']]
    require((wins.sum(axis=1)==30).all() and (wins>=0).all().all() and (wins%1==0).all().all(),'paired masks')
    require((p.min_delta<=p.delta_vs_subset).all() and (p.max_delta>=p.delta_vs_subset).all() and
        (p.masks_better.gt(0)==p.max_delta.gt(0)).all() and (p.masks_worse.gt(0)==p.min_delta.lt(0)).all(),'paired range')
    for k in ['mean_gained_vs_subset','mean_lost_vs_subset']:
        require((p[k]>=0).all() and (p[k]<=p.pairs).all(),k)
        maxabs(p[k]*30,(p[k]*30).round(),k)
    return True

def tables():
    unchanged()
    require((LOCAL/'test.log').read_text().splitlines()==['Full-table, shared-sample and interval combinations checked 251938', 'Small hypergeometric cases checked 14160'],'supplied tests')
    require((LOCAL/'audit.log').read_text().splitlines()[0]=='Consistency checks passed on contrasts, summaries, bridge rows and coverage budgets 30 204 2244 1122','archive audit')
    old=NEW/'new_summary.csv'
    require(old.read_bytes().replace(b'\r\n',b'\n')==(PACK/'comparisons.csv').read_bytes().replace(b'\r\n',b'\n'),'first archive audit')
    checks=[]; wide=[]; pairs=[]; counts=[]
    for g in SIZE:
        x=load(g);check=compare(g,x);r,z=read_check(g);matched(g,x,z)
        check.update(independent_rows=r['checked_rows'],independent_max_abs=r['max_abs_error'],
            component_coverage_implies_truth=r['covered_components_imply_covered_truth'],
            original_sampler_exposures=r['exposures_and_directK'],results_sha256=r['results_sha256'],checks_sha256=r['checks_sha256'])
        checks.append(check);wide.append(contrasts(g,x));pairs.append(z);counts.append(table_totals(g,x))
    c=pd.DataFrame(checks); c['fort_control_rows']=c.fort_control_rows.astype('Int64')
    w,p,v=(pd.concat(blocks,ignore_index=True) for blocks in [wide,pairs,counts])
    k=['group']+KEY[:3];b=frame(old).rename(columns={'cohort':'group'}).set_index(k).sort_index()
    a=w.set_index(k+['overlap_pct']).delta_equal_original.unstack().sort_index()
    require(a.index.is_unique and a.index.equals(b.index) and len(a)==30,'original deltas')
    for level in LEVELS:maxabs(b[f'delta_{level}pct'],a[level],'first delta')
    return {'comparison_checks.csv':c,'overlap_contrasts.csv':w,'paired_comparisons.csv':p,'coverage_summary.csv':v}

if __name__=='__main__':
    for name,t in tables().items():
        f=NEW/name;t.to_csv(f,index=False,lineterminator='\n',mode='x')
        pd.testing.assert_frame_equal(t,frame(f),check_dtype=False,check_exact=True)
        print(name,len(t))
