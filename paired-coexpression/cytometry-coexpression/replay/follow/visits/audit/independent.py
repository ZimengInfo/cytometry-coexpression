"""Exact checks from cached all-visit counts, not from runner calculations. No event processing."""
from oracle import *
from datetime import date

CELLS=IDS+['delta_pp'];SOURCES=CELLS+['source'];CATEGORIES=('all','source_only','both_opposite')

def read_records(g,modes):
    # Independently select visits using earliest/latest ISO dates. Verify against ordinal, first and the files supplied to the runner.
    v=load(PVT/'selection.json')[g];by=defaultdict(list)
    for r in v:by[r['donor']].append(r)
    need(len(by)==SIZES[g],'group size');st=study(g)
    master=keyed(table(L/st/'all.csv'),KEYS);out={};sets={}
    for mode in modes:
        inc=sorted((k for k,rs in by.items() if mode=='first' or len(rs)>1),reverse=True)
        n=SIZES[g] if mode=='first' else REPEAT[g][0];need(len(inc)==n,'donor universe');scored=table(INPUT[g] if mode=='first' else PVT/g/(mode+'.csv'))
        taken=[];lookup={};labeled={};specs={};den={}
        for d in inc:
            seq=by[d];choose=max if mode=='latest' else min
            if st=='R1':
                visit=choose(seq,key=lambda r:date.fromisoformat(r['date']));need(visit==choose(seq,key=lambda r:int(r['visit_ordinal'])),'date order')
            else:need(len(seq)==1,'unexpected visit');visit=seq[0]
            s=visit['specimen'];specs[d]=s;need(visit['first']==(mode!='latest') and visit['group']==g,'unmatched split/extremum')
            for u,e in itertools.product(INST,EP):
                r=master[d,s,u,*e];taken.append(r);cd,n0,q,left,right,h=[int(r[c]) for c in NUM]
                need(0<n0<=cd and den.setdefault((d,u,'CD3'),cd)==cd and den.setdefault((d,u,e[0]),n0)==n0,'parent mismatch')
                lookup[d,u,e]=interval(n0,q,left,right,h);labeled[d,u,e]=((q+left)*(q+right),n0*n0)
        need(len(set(specs.values()))==n and len(lookup)==12*n and keyed(taken,KEYS)==keyed(scored,KEYS),'all-visit count provenance')
        out[mode]=(inc,lookup,labeled,specs);sets[mode]=specs
    if 'latest' in modes:
        need(out['earliest'][0]==out['latest'][0] and set(sets['latest'].values()).isdisjoint(sets['earliest'].values()),'different earliest/latest donor panels')
    return out

def vectors(obs,index):return [(p[index],q[index]) for p,q in obs]

def joint(obs):
    # Decompose each instrument pair on measured/guaranteed 3 x 3 grids.
    n=len(obs);z={}
    for idx,k in ((1,'measured'),(2,'guaranteed')):
        M=Counter(vectors(obs,idx));need(sum(M.values())==n and set(M)<=set(itertools.product((-1,0,1),repeat=2)),'not a ternary grid')
        for x,label in [(1,'increase'),(-1,'decrease')]:
            z[k+'_'+label]=M[x,x]
            for j,u in enumerate(INST):z[k+'_'+u+'_'+label]=sum(val for pair,val in M.items() if pair[j]==x)
        z[k]=M[1,1]+M[-1,-1]
    m=z['measured'];g=z['guaranteed'];s=sum(x[1]==y[1]==x[3]==y[3]!=0 for x,y in obs)
    rev=M[1,-1]+M[-1,1];nav=M[1,0]+M[-1,0];lx=M[0,1]+M[0,-1];unresolved=rev+nav+lx+M[0,0]
    need(0<=g<=s<=m<=n and unresolved+g==n,'common partition')
    z.update(sign_among_measured=s,sign_only_in_measured=s-g,not_even_sign_in_measured=m-s,unresolved=unresolved,both_claim_opposite=rev,
             navios_claim_only=nav,lx_claim_only=lx,neither_claims=M[0,0],guaranteed_of_all_pct=pct(g,n),guaranteed_of_measured_pct=pct(g,m))
    return z

def landscape(obs):
    J=joint(obs);n=len(obs);M=Counter(vectors(obs,1));U=Counter(vectors(obs,0));o=M[1,-1]+M[-1,1];cm=J['measured'];g=J['guaranteed']
    nav=M[-1,0]+M[1,0];lx=M[0,1]+M[0,-1];neither=M[0,0];cn=U[1,1]+U[-1,-1];opp=U[1,-1]+U[-1,1]
    nt=U[0,1]+U[0,-1];lt=U[-1,0]+U[1,0];bt=U[0,0]
    need(n==cm+o+nav+lx+neither==cn+opp+nt+lt+bt and cm<=cn and o<=opp,'measured partition')
    z=dict(common_measured=cm,common_measured_up=J['measured_increase'],common_measured_down=J['measured_decrease'],measured_opposing_above=o,
        measured_navios_only_above=nav,measured_lx_only_above=lx,measured_neither_above=neither,without_common_measured=n-cm,
        measured_same_sign_not_both_above=cn-cm,measured_opposing_not_both_above=opp-o,measured_navios_tied_only=nt,measured_lx_tied_only=lt,measured_both_tied=bt,
        common_measured_not_guaranteed=cm-g,guaranteed_up=J['guaranteed_increase'],guaranteed_down=J['guaranteed_decrease'],
        opposing_guarantees=J['both_claim_opposite'],navios_guarantee_only=J['navios_claim_only'],lx_guarantee_only=J['lx_claim_only'],neither_guarantees=J['neither_claims'],unresolved=n-g)
    need(z['unresolved']==z['without_common_measured']+z['common_measured_not_guaranteed'],'unresolved identity')
    return z

def transfer(s,n):
    return dict(claimed=s['claims'],abstained=n-s['claims'],same_direction_above_delta=s['agree_above'],same_direction_at_most_delta=s['agree_not_above'],
                tied=s['other_ties'],opposite=s['other_reversals'],success_of_claims_pct=pct(s['agree_above'],s['claims']),success_of_all_pct=pct(s['agree_above'],n))

def analyze_one(flagpairs,k,orientations):
    # `orientations` contains distinct within-donor units for visits, unordered donor pairs otherwise.
    groups={s:[] for s in CATEGORIES};same=[]
    for (first,second),pair in zip(orientations,flagpairs,strict=True):
        d=pair[k][2];b=pair[1-k][2]
        if d==0:continue
        high,low=(first,second) if d==1 else (second,first);category=classify(d,pair[1-k]);ev=(high,low,category);groups['all'].append(ev)
        if b==0:groups['source_only'].append(ev)
        elif b!=d:need(category=='reverse','opposite without measured reversal');groups['both_opposite'].append(ev)
        else:need(category=='above','claim not borne out');same.append(ev)
    N=len(orientations);all0,only,opp=[metrics(groups[s],N) for s in CATEGORIES];q=joint(flagpairs)
    need(len(same)==q['guaranteed'] and opp['claims']==q['both_claim_opposite'] and only['claims']==q[INST[k]+'_claim_only'],'source subset partition')
    need(all0['claims']==q['guaranteed_'+INST[k]+'_increase']+q['guaranteed_'+INST[k]+'_decrease']==len(same)+only['claims']+opp['claims'],'row total')
    need(all0['agree_above']-only['agree_above']==len(same) and all0['other_reversals']-only['other_reversals']==opp['claims'],'source outcomes')
    need(all0['agree_not_above']==only['agree_not_above'] and all0['other_ties']==only['other_ties'],'unassigned outcomes')
    return groups,all0,only,opp

def visits(g):
    a=read_records(g,['earliest','latest']);ds,early,_,_=a['earliest'];late=a['latest'][1];n=len(ds);out=defaultdict(list)
    for e in EP:
        prev=None
        for t in TH:
            # Chronological contrast is always LAST minus FIRST using each visit's own parent count.
            r=[tuple(direction(late[d,u,e],early[d,u,e],t) for u in INST) for d in ds];q=joint(r)
            if prev is not None:need(all(not x[f] or x[f]==y[f] for row,old in zip(r,prev) for x,y in zip(row,old) for f in (1,2)),'non-nested longitudinal threshold')
            prev=r;base=dict(group=g,role=ROLE,**dict(zip(IDS,e)),donors=n,delta_pp=t);out['changes'].append({**base,**q});out['measured'].append({**base,**landscape(r)})
            for i,u in enumerate(INST):
                _,m,s,opp=analyze_one(r,i,[(j,j) for j in range(n)])
                row=dict(**base,source=u,other=INST[1-i],**transfer(m,n));out['transfer'].append(row)
                out['directional'].append(dict(**row,same_direction=m['agree_direction'],direction_per_claim_pct=m['direction_of_claims_pct'],direction_per_all_pct=pct(m['agree_direction'],n),
                    both_same=q['guaranteed'],both_opposing=opp['claims'],source_only=s['claims'],source_only_above=s['agree_above'],source_only_reverse=s['other_reversals']))
    need([len(out[s]) for s in ['changes','measured','transfer','directional']]==[24,24,48,48],'longitudinal grid');return out

def original_product(pairs,obs,ds,products,e):
    P=Counter()
    for (a,b),signs in zip(pairs,obs,strict=True):
        preds=[]
        for k,u in enumerate(INST):
            num,den=products[ds[a],u,e];n2,d2=products[ds[b],u,e];preds.append(sgn(num*d2-den*n2))
            need(not signs[k][2] or signs[k][2]==preds[-1],'old product outside bounds')
        l,r=preds;x,y=signs
        if x[2] and x[2]==y[2]:P['forced']+=1
        elif not l or l!=r:
            P['no_joint_prediction']+=1;which='reversal' if l*r else 'both' if not(l or r) else 'lx' if l else 'navios';P[which]+=1
        elif not x[0]*y[0]:P['extra_tie']+=1
        elif x[0]!=y[0]:P['extra_instrument_disagreement']+=1
        elif l==x[0]:P['extra_matches']+=1
        else:P['extra_opposes']+=1
    orig={n:P[n] for n in ['forced','extra_matches','extra_opposes','extra_instrument_disagreement','extra_tie','no_joint_prediction']}
    need(sum(orig.values())==len(pairs),'product totals')
    more=dict(all_product_calls=len(pairs)-P['no_joint_prediction'],correct_including_forced=P['forced']+P['extra_matches'],
              additional_calls=len(pairs)-P['no_joint_prediction']-P['forced'],abstain_due_to_product_reversal=P['reversal'],
              abstain_product_tied_navios_only=P['navios'],abstain_product_tied_lx_only=P['lx'],abstain_product_both_tied=P['both'])
    return orig,more

def reference0(core,obs,J,P,add,prior,audit):
    m=J['measured'];g=J['guaranteed'];z=J['unresolved'];tied=sum(not x[0]*y[0] for x,y in obs);rev=len(obs)-m-tied
    only=[sum(x[0]==y[0]!=0 and bool(x[2]) and not y[2] for x,y in (r[::step] for r in obs)) for step in (1,-1)]
    totals=[sum(bool(d[k][2]) for d in obs) for k in range(2)];neither=m-g-sum(only)
    need([m,g,rev,tied]==[int(prior[k]) for k in ['same_order','exact_resolved','measured_reversals','measured_ties']],'frozen summary inconsistent')
    need([len(obs),m,g,*only,neither,add['additional_calls'],P['extra_matches'],P['extra_opposes'],P['extra_tie']+P['extra_instrument_disagreement']]==
        [int(audit[k]) for k in ['eligible','concordant','resolved_on_both','on_navios_only_if_concordant','on_lx_only_if_concordant','neither_if_concordant','additional_product_claims','additional_match_both','additional_oppose_both','additional_discordant_or_tied']],'original audit totals')
    need(g==P['forced'],'product forced count')
    return dict(**core,measured=m,summary_same_order=m,audit_concordant=m,guaranteed=g,summary_exact_resolved=g,audit_resolved_on_both=g,unresolved=z,original_abstained=z,
       measured_reversals=rev,measured_ties=tied,navios_only_among_concordant=only[0],lx_only_among_concordant=only[1],neither_among_concordant=neither,
       navios_claims_all_pairs=totals[0],lx_claims_all_pairs=totals[1],navios_claims_outside_concordance=totals[0]-only[0]-g,
       lx_claims_outside_concordance=totals[1]-only[1]-g,exact_zero_verified=True,product_verified=True,observed_gap_rows_verified=len(TH))

def contrast(g):
    ds,values,products,spec=read_records(g,['first'])['first'];n=len(ds);pr=list(itertools.combinations(range(n),2));m=math.comb(n,2);need(len(pr)==m,'pair size')
    old=keyed((r for r in table(INPUT[g].parent/'summary.csv') if r['denominator']=='parent_count'),IDS)
    with zipfile.ZipFile(REF) as z:aud=keyed([r for r in table(z.read('checks/original_audit.csv')) if r['group']==g],IDS)
    out=defaultdict(list)
    for e in EP:
        orig=dict(**dict(zip(IDS,e)),donors=n,all_pairs=m);core=dict(group=g,role=ROLE,**orig);prev=None
        zeros=[sum(values[d,u,e][2]==0 for d in ds) for u in INST];out['limits'].append(dict(**core,records=2*n,zero_lower_total=sum(zeros),zero_lower_navios=zeros[0],zero_lower_lx=zeros[1],
            donors_with_positive_lower_either=sum(any(values[d,u,e][2]>0 for u in INST) for d in ds)))
        for t in TH:
            obj=dict(**orig,precision='exact',delta_pp=t);base=dict(**core,precision='exact',delta_pp=t)
            obs=[tuple(direction(values[ds[i],u,e],values[ds[j],u,e],t) for u in INST) for i,j in pr]
            if prev is not None:need(all(not u[k] or u[k]==v[k] for a,b in zip(obs,prev) for u,v in zip(a,b) for k in (1,2)),'threshold nesting')
            prev=obs;q=joint(obs);l=landscape(obs);M=q['measured'];S=q['sign_among_measured'];G=q['guaranteed'];O=q['both_claim_opposite']
            both=[p for p,(x,y) in zip(pr,obs) if x[2]==y[2]!=0];need(len(both)==G,'same-direction both')
            if t==0:
                P,add=original_product(pr,obs,ds,products,e);out['predictor'].append({**orig,**P});out['product'].append({**core,**P,**add})
                out['zero'].append(reference0(core,obs,q,P,add,old[e],aud[e]));M0=M;S0=S
            if t in (2,5):need([M0-M,S0-S]==[int(aud[e][col+str(t)+'pp']) for col in ('concordant_with_smaller_measured_gap_at_most_','resolved_in_this_subset_')],'observed gap filter mismatches')
            common_fields={k:q[k] for k in ('sign_among_measured','guaranteed','unresolved','guaranteed_of_all_pct','guaranteed_of_measured_pct')}
            out['gap0'].append(dict(**obj,measured=M,**common_fields,jackknife_SE_pp=jack(n,both)))
            out['gap'].append(dict(**base,measured_above=M,without_measured_agreement=m-M,**common_fields,sign_only_in_measured=S-G,not_even_sign_in_measured=M-S,
                   both_claim_opposite=O,navios_claim_only=q['navios_claim_only'],lx_claim_only=q['lx_claim_only'],neither_claims=q['neither_claims'],sign_of_measured_pct=pct(S,M)))
            out['observed'].append(dict(**core,delta_pp=t,measured_above=M,concordant_not_above=l['measured_same_sign_not_both_above'],reversals_both_above=l['measured_opposing_above'],
                reversals_not_both_above=l['measured_opposing_not_both_above'],tie_navios_only=l['measured_navios_tied_only'],tie_lx_only=l['measured_lx_tied_only'],tie_both=l['measured_both_tied'],
                sign_among_measured_exact=S,guaranteed_exact=G,sign_but_gap_not_guaranteed=S-G,unresolved_exact=m-G))
            for k,u in enumerate(INST):
                name=dict(source=u,other=INST[1-k]);info={**base,**name};subsets,full,alone,op=analyze_one(obs,k,pr)
                success=[(a,b) for a,b,t0 in subsets['all'] if t0=='above'];out['trans0'].append(dict(**obj,**name,**transfer(full,m),jackknife_SE_pp=jack(n,success)))
                out['trans'].append(dict(**info,**full,abstentions=m-full['claims'],direction_of_all_pct=pct(full['agree_direction'],m)))
                out['decomp'].append(dict(**info,claims=full['claims'],abstentions=m-full['claims'],agree_above=full['agree_above'],agree_above_per_claim_pct=full['above_of_claims_pct'],
                     agree_above_per_pair_pct=full['above_of_all_pct'],both_force_same=G,both_force_opposite=O,source_alone_forces=alone['claims'],source_alone_agree_above=alone['agree_above'],
                     source_alone_agree_at_most=alone['agree_not_above'],source_alone_reverse=alone['other_reversals'],source_alone_tie=alone['other_ties'],
                     agree_above_among_source_alone_pct=alone['above_of_claims_pct'],both_decisive=G+O,opposite_among_both_decisive_pct=pct(O,G+O)))
                for subset,seq in subsets.items():
                    z,w=influence(n,seq);out['influence'].append(dict(**info,subset=subset,**z))
                    keep=['claims','other_reversals','max_incident_claims','max_incident_reversals','loo_min_claims','loo_max_claims','loo_min_other_reversals','loo_max_other_reversals','loo_no_claims']
                    out['concentration'].append(dict(**info,subset=subset,**{c:z[c] for c in keep},**w))
                    if subset=='both_opposite':
                        if not k:
                            arcs={(a,b) for a,b,c in seq};cover_n=cover(n,sorted(arcs));need(cover_n<=w['distinct_incident'],'cover size')
                            out['opposing'].append(dict(**base,opposing_pairs=O,navios_high=z['distinct_high'],navios_low=z['distinct_low'],both_roles=w['high_and_low'],
                                distinct_incident=w['distinct_incident'],min_donors_covering_all=cover_n,max_single_incident=z['max_incident_claims'],
                                max_single_share_pct=w['peak_share_pct'],loo_pairs=z['loo_pairs'],loo_min_opposing=z['loo_min_claims'],loo_max_opposing=z['loo_max_claims']))
                        else:need(arcs=={(b,a) for a,b,c in seq},'opposites not mirrored')
    for k,r in [('influence',144),('concentration',144),('opposing',24),('limits',6),('gap',24),('trans',48),('product',6),('decomp',48)]:need(len(out[k])==r,'grid missing')
    return out

def assess(g):
    control()
    need(all(sha(ROOT/p)==h for p,h in load(PVT/'count_receipts.json').items()),'longitudinal file changed')
    out=contrast(g);checks=[]
    def check(name,series,obs,keys):
        expected=out[series];n,c=equal(expected,obs,keys);checks.append(dict(group=g,role=ROLE,check=name,rows=n,fields_per_row=c//n,fields_checked=c,mismatches=0,status='PASS'))
    def exact(r):return [s for s in r if s.get('group',g)==g and s.get('precision','exact')=='exact']
    with zipfile.ZipFile(REF) as z:
        for series,name,file,k in [('gap','stage2a_gap_decisions','comparisons/gap_decisions',CELLS),('trans','stage2a_transfer_agreement','comparisons/transfer_agreement',SOURCES),
               ('gap0','stage2a_original_gaps_incl_jackknife',g+'/gaps',CELLS),('trans0','stage2a_original_transfer_incl_jackknife',g+'/transfer',SOURCES),
               ('zero','stage2a_zero_threshold_and_first_run','checks/zero_threshold_check',IDS),('predictor','stage2a_original_predictor','%s/predictor'%g,IDS),('product','stage2a_predictor_accounting','comparisons/predictor_accounting',IDS)]:
            check(name,series,exact(table(z.read(file+'.csv'))),k)
        exact_fields=list(out['observed'][0]);check('stage2a_gap_comparison_exact_columns','observed',[{k:r[k] for k in exact_fields} for r in exact(table(z.read('comparisons/gap_comparison.csv')))],CELLS)
    # Control only: canonical row-set fingerprint from the original supplied exact decomposition, not an input to analysis.
    def canonical(a):return digest(json.dumps(sorted(json.dumps({k:str(t) for k,t in r.items()},sort_keys=True) for r in a)).encode())
    d=out['decomp'];need(canonical(d)==ANCHOR['decomposition'][g],'transfer decomposition control')
    checks.append(dict(group=g,role=ROLE,check='supplied_transfer_decomposition_exact',rows=len(d),fields_per_row=len(d[0]),fields_checked=len(d)*len(d[0]),mismatches=0,status='PASS'))
    path=ROOT/'influence'/(g+'_influence.csv');check('influence_original_runner','influence',table(path),SOURCES+['subset'])
    need((LOG/('influence_'+g+'.log')).read_text().strip()==g+' Stage 2A exact tables verified, 144 aggregate rows written','missing runner receipt')
    if g=='FORT':
        # Historical ledger label. Compare the complete file with its frozen SHA-256.
        need(sha(path)==ANCHOR['fort_crosschecks']['influence'],'FORT fingerprint')
        check('supplied_fort_byte_match','influence',table(path),SOURCES+['subset'])
    if g in REPEAT:
        out.update(visits(g));p=ROOT/'visits'/g
        need(set(f.name for f in p.iterdir())=={'changes.csv','transfer.csv'},'longitudinal output files')
        check('paired_changes_original_runner','changes',table(p/'changes.csv'),CELLS)
        check('paired_transfer_original_runner','transfer',table(p/'transfer.csv'),SOURCES)
    out['checks']=checks
    return out

def combined():
    # Vertical catalogue only, with group and full keys in each record. Never combine observations.
    out={g:assess(g) for g in SIZES}
    pick={'concentration':'decision_concentration','opposing':'opposing_pairs','limits':'lower_bound_support','checks':'cell_verification','measured':'visit_partitions','directional':'visit_agreement'}
    return {path: [row for g in SIZES for row in out[g].get(field,[])] for field,path in pick.items()}

if __name__=='__main__':
    result=combined()
    for name,rows in result.items():fresh(ROOT/'verified'/(name+'.csv'),emit(rows));print(name,len(rows),len(rows[0]))
    for g in SIZES:
        a=[r for r in result['cell_verification'] if r['group']==g];print(g, 'tables',len(a),'fields',sum(r['fields_checked'] for r in a),'mismatches',sum(r['mismatches'] for r in a))
