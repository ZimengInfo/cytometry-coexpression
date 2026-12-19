"""Summary tables compiled only from authorised aggregates, with role and QC checks."""
from independent import *
V=ROOT/'verified'
def verified(key):return table(V/(key+'.csv'))

def deltas():
    sel=load(PVT/'selection.json');d=[]
    for r in table(PVT/'qc_summary.csv'):
        g=r['group'];u=r['scope'];x=sel[g]
        v={b['specimen'] for b in x if dict(first=b['first'],earliest=b['first'] and b['repeat'],latest=b['latest'],intermediate=not b['first'] and not b['latest'])[u]}
        y=[int(z['difference']) for z in table(L/study(g)/'checks.csv') if z['specimen'] in v and z['tvt']==split(g)]
        need(len(y)==int(r['cross_plot_checks']) and sum(q!=0 for q in y)==int(r['unequal_positive_counts']),'difference count check')
        d.append(dict(group=g,role=ROLE,scope=u,checks=len(y),left_higher=sum(q>0 for q in y),right_higher=sum(q<0 for q in y),same=y.count(0),
                      sum_signed_count_differences=sum(y),sum_absolute_count_differences=sum(map(abs,y))))
    return d

def roles():
    # Never compare person labels across study groups. Intersections use only nonempty reversal sets.
    rows=[]
    for g in SIZES:
        ds,vals,_,_=read_records(g,['first'])['first'];pairs=list(itertools.combinations(range(len(ds)),2));hl={}
        ref=keyed([r for r in table(ROOT/'influence'/(g+'_influence.csv')) if r['subset']=='all'],SOURCES)
        for e in EP:
            for t in TH:
                flags=[tuple(direction(vals[ds[i],u,e],vals[ds[j],u,e],t) for u in INST) for i,j in pairs]
                for k,u in enumerate(INST):
                    ar={(i,j) if f[k][2]==1 else (j,i) for (i,j),f in zip(pairs,flags) if f[k][2]*f[1-k][0]<0}
                    a=ref[*e,str(t),u];need((len(ar),len({j for i,j in ar}),len({i for i,j in ar}))==(int(a['other_reversals']),int(a['distinct_reversal_low']),int(a['distinct_reversal_high'])),'directed reversal validation')
                    hl[e,u,t]=ar
        for e,u in itertools.product(EP,INST):
            sets=[hl[e,u,t] for t in TH];need(all(t<=s for s,t in zip(sets,sets[1:])),'reversals should be nested for all source claims')
            all_arcs=set().union(*sets);nonempty=[{i for i,j in s} for s in sets if s];hs={i for i,j in all_arcs};ls={j for i,j in all_arcs}
            alt=('CD8' if e[0]=='CD4' else 'CD4',*e[1:]);other={i for t in TH for i,j in hl[alt,u,t]}
            rows.append(dict(group=g,role=ROLE,**dict(zip(IDS,e)),source=u,other=INST[1-INST.index(u)],**{'reversals_at_'+str(t)+'pp':len(hl[e,u,t]) for t in TH},
                  nonempty_reversal_grids=len(nonempty),unique_reversed_pairs=len(all_arcs),distinct_reversal_high_across_cutoffs=len(hs),distinct_reversal_low_across_cutoffs=len(ls),
                  common_reversal_high_over_nonempty_grids=len(set.intersection(*nonempty)) if nonempty else '',same_target_other_parent_high_overlap=len(other&hs)))
    return rows

if __name__=='__main__':
    for name,t in [('marker_differences',deltas()),('reversal_overlap',roles())]:fresh(V/(name+'.csv'),emit(t));print(name,len(t))
