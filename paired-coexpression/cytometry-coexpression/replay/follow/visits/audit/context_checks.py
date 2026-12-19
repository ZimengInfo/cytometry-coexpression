"""De-identified checks of original cut coordinates and overlap with audited outcomes.
No replacement of any count, gate, donor or decision. All sets fixed by the two runners.
"""
from independent import *
from check_projection import rectangles,paths,quad,PAR

def budget(lookup,s,u,e):
    return sum(lookup.get((s,u,e[0],m),0) for m in e[1:])

def distance(a,b,t,ra,rb,measured):
    # One source positive-count discrepancy contributes <= 1 to a lower/upper bound in counts;
    # a signed event can contribute <=1 to the measured double positive. Sum across both axes.
    need(ra>=0 and rb>=0 and t in TH,'invalid diagnostic')
    n,x,lo,_=a;m,y,_,hi=b
    return 100*((x*m-y*n) if measured else (lo*m-hi*n))-t*n*m-100*(ra*m+rb*n)

def clears(a,b,t,ra,rb):return distance(a,b,t,ra,rb,False)>0

def within(a,b,t,ra,rb):return distance(a,b,t,ra,rb,True)>0

def getflags():
    f=table(PVT/'local_flags.csv');h=['specimen','instrument','parent','marker'];need(len(keyed(f,h))==len(f),'cross-plot keys')
    return {tuple(x[k] for k in h):int(x['abs_difference']) for x in f}

def focal():
    # The shared role is determined from the nonempty reversal sets, not specified by ID.
    g='R2';ds,v,_,spec=read_records(g,['first'])['first'];n=len(ds);flags=getflags();shared=[];rows=[]
    for e in [EP[1],EP[4]]:
        t=5;pr=list(itertools.combinations(range(n),2));obs=[tuple(direction(v[ds[i],u,e],v[ds[j],u,e],t) for u in INST) for i,j in pr]
        d,m,s,o=analyze_one(obs,0,pr);high={i for i,j,k in d['all'] if k=='reverse'};need(len(high)==1 and not o['claims'],'not a unique reversal-high');key=next(iter(high));shared.append(key)
        record=spec[ds[key]];need(budget(flags,record,'navios',e)==1 and not budget(flags,record,'lx',e),'repeated axis affected')
        for sub in ('all','source_only'):
            entire=d[sub];left=[x for x in entire if key not in x[:2]];b=metrics(entire,len(pr));f=metrics(left,math.comb(n-1,2))
            need(all(j!=key for i,j,k in entire),'focus donor also in a low role');z,w=influence(n,entire)
            need(f['claims']==z['loo_min_claims'] and not f['other_reversals'],'not maximum impact')
            rows.append(dict(group=g,role=ROLE,**dict(zip(IDS,e)),delta_pp=t,source='navios',other='lx',subset=sub,eligible_pairs=len(pr),claims=b['claims'],
                 above=b['agree_above'],same_sign_only=b['agree_not_above'],reversed=b['other_reversals'],ties=b['other_ties'],distinct_reversal_high=len(high),
                 shared_reversal_high_across_targets_verified=True,incident_claims=b['claims']-f['claims'],incident_above=b['agree_above']-f['agree_above'],incident_short=b['agree_not_above']-f['agree_not_above'],
                 incident_reversed=b['other_reversals']-f['other_reversals'],retained_pairs=math.comb(n-1,2),retained_claims=f['claims'],retained_above=f['agree_above'],
                 retained_short=f['agree_not_above'],retained_reversed=f['other_reversals'],retained_ties=f['other_ties'],retained_above_per_claim_pct=f['above_of_claims_pct'],
                 retained_above_per_all_pct=f['above_of_all_pct'],all_deletions=n,undefined_deletions=z['loo_no_claims']))
    need(len(set(shared))==1,'not the same paired donor');return rows

def exposed(g,mode,e,t,k,points,flags):
    n=len(points);c=Counter();k2=1-k
    for (s1,d1),(s0,d0) in points:
        u=INST[k];w=INST[k2];a=d1[u];b=d0[u];y=d1[w];z=d0[w];x=direction(a,b,t)[2]
        if not x:continue
        if x<0:a,b,y,z,s1,s0=b,a,z,y,s0,s1
        rec=direction(y,z,t);cat=classify(1,rec);r1,r0=budget(flags,s1,u,e),budget(flags,s0,u,e);r2,r3=budget(flags,s1,w,e),budget(flags,s0,w,e)
        flagged=bool(r1+r0);either=bool(r1+r0+r2+r3);c['source_claims']+=1;c['exposed_source_claims']+=flagged
        source_ok=clears(a,b,t,r1,r0);need(source_ok or flagged,'false slack flag');c['source_slack_not_clear']+=not source_ok
        if cat=='reverse':
            c['reversals']+=1;c['reversals_exposed_either']+=either
            sign_ok=within(z,y,0,r3,r2);c['reversal_with_source_or_sign_slack_not_clear']+=not (source_ok and sign_ok)
        if rec[2]==-1:
            c['opposed']+=1;c['opposed_exposed_either']+=either
            c['opposed_slack_not_clear_either']+=not (source_ok and clears(z,y,t,r3,r2))
        if rec[2]==1:
            c['both_guaranteed']+=1;c['both_guaranteed_exposed_either']+=either
            c['both_guaranteed_slack_not_clear_either']+=not (source_ok and clears(y,z,t,r2,r3))
    fields='source_claims exposed_source_claims source_slack_not_clear reversals reversals_exposed_either reversal_with_source_or_sign_slack_not_clear opposed opposed_exposed_either opposed_slack_not_clear_either both_guaranteed both_guaranteed_exposed_either both_guaranteed_slack_not_clear_either'.split()
    for key,middle,last in zip(fields[::3],fields[1::3],fields[2::3]):need(0<=c[last]<=c[middle]<=c[key]<=n,'accounting error')
    return dict(group=g,role=ROLE,analysis=mode,**dict(zip(IDS,e)),delta_pp=t,source=INST[k],eligible_units=n,**{t:c[t] for t in fields})

def gate_audit():
    first=[];long=[];checks=[];geo={};flags=getflags()
    for x in load(I/'joins.json'):
        st,d,s,u=x['key'];key=identity(st,d,s)[1],u;need(key not in geo,'specimen repeated')
        geo[key]=rectangles(paths((I/x['members']['pb'][0]['file']).read_bytes()))
    def cuts(s,u,e):
        k=geo[s,u];return k[PAR[e[0]]],k[quad(e)[0]][0][0],k[quad(e)[0]][1][0]
    def single(h,d,e):return h[3][d],{u:h[1][d,u,e] for u in INST}
    for g in SIZES:
        modes=['first']+(['earliest','latest'] if g in REPEAT else []);z=read_records(g,modes);infl=keyed(table(ROOT/'influence'/(g+'_influence.csv')),SOURCES+['subset'])
        if g in REPEAT:
            tr=keyed(table(ROOT/'visits'/g/'transfer.csv'),SOURCES);ch=keyed(table(ROOT/'visits'/g/'changes.csv'),CELLS)
        for e in EP:
            base=dict(group=g,role=ROLE,**dict(zip(IDS,e)))
            for u in INST:
                a=[cuts(s,u,e) for s in z['first'][3].values()];first.append(dict(**base,instrument=u,records=len(a),distinct_parent_rectangles=len({v[0] for v in a}),
                  distinct_target_cut_pairs=len({v[1:] for v in a}),distinct_marker_A_cuts=len({v[1] for v in a}),distinct_marker_B_cuts=len({v[2] for v in a})))
                if g in REPEAT:
                    cmp=[(cuts(z['earliest'][3][d],u,e),cuts(z['latest'][3][d],u,e)) for d in z['earliest'][0]]
                    long.append(dict(**base,instrument=u,paired_visits=len(cmp),both_rectangles_identical=sum(a==b for a,b in cmp),
                         parent_rectangle_changed=sum(a[0]!=b[0] for a,b in cmp),target_cuts_changed=sum(a[1:]!=b[1:] for a,b in cmp),
                         marker_A_cut_changed=sum(a[1]!=b[1] for a,b in cmp),marker_B_cut_changed=sum(a[2]!=b[2] for a,b in cmp),
                         both_parent_and_target_changed=sum(a[0]!=b[0] and a[1:]!=b[1:] for a,b in cmp)))
            pairs=[(single(z['first'],i,e),single(z['first'],j,e)) for i,j in itertools.combinations(z['first'][0],2)]
            if g in REPEAT:changes=[(single(z['latest'],i,e),single(z['earliest'],i,e)) for i in z['earliest'][0]]
            for t,k in itertools.product(TH,range(2)):
                s=exposed(g,'first_pairs',e,t,k,pairs,flags);key=(*e,str(t),INST[k]);r=infl[*key,'all'];b=infl[*key,'both_opposite'];q=infl[*key,'source_only']
                need((s['source_claims'],s['reversals'],s['opposed'])==tuple(map(int,[r['claims'],r['other_reversals'],b['claims']])) and s['both_guaranteed']==s['source_claims']-s['opposed']-int(q['claims']),'QC vs influence');checks.append(s)
                if g in REPEAT:
                    v=exposed(g,'within_donor',e,t,k,changes,flags);r=tr[key];b=ch[key[:-1]]
                    need((v['source_claims'],v['reversals'],v['opposed'],v['both_guaranteed'])==tuple(map(int,[r['claimed'],r['opposite'],b['both_claim_opposite'],b['guaranteed']])),'QC vs longitudinal');checks.append(v)
    return first,long,checks

def context():
    a,b,c=gate_audit();return dict(first_gate_context=a,visit_gate_context=b,margin_qc_overlap=c,shared_influence=focal())

if __name__=='__main__':
    for name,r in context().items():fresh(ROOT/'verified'/(name+'.csv'),emit(r));print(name,len(r))
