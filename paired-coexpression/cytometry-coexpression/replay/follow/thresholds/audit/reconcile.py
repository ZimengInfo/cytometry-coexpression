"""Stage 2A | Independent deterministic audit. Only the five first-visit files.
No imports from the supplied code. All receptor endpoints remain exploratory.
Use integer bounds, exact signed contrasts and leave-out graph variances.
"""
from pathlib import Path
import csv,hashlib,itertools,math,sys,io,json,zipfile
from collections import Counter,defaultdict
from functools import lru_cache
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'new'; LOCAL=ROOT/'local'; KIT=ROOT/'reviewer'
INTAKE=json.loads((LOCAL/'intake.json').read_bytes());GROUPS={'FORT':14,'R1_train':50,'R1_validation':50,'R1_test':53,'R2':52}
FIRST=ROOT.parent/'primary.zip'
ROLE='secondary and exploratory'; INST=('navios','lx');TH=(0,1,2,5)
MODES={'exact':0,'nearest_0.1_pp':1000,'nearest_1_pp':100}
EP=[(p,u,v) for p in ['CD8','CD4'] for u,v in [('CD27','CD28'),('CD57','CD27'),('CD57','PD1')]]
IDS=['parent','marker_A','marker_B']; COMMON=IDS+['donors','all_pairs']; CTX=COMMON+['precision','delta_pp']
SCHEMA={'gaps':CTX+'measured sign_among_measured guaranteed unresolved guaranteed_of_all_pct guaranteed_of_measured_pct jackknife_SE_pp'.split(),
        'transfer':CTX+'source other claimed abstained same_direction_above_delta same_direction_at_most_delta tied opposite success_of_claims_pct success_of_all_pct jackknife_SE_pp'.split(),
        'predictor':COMMON+'forced extra_matches extra_opposes extra_instrument_disagreement extra_tie no_joint_prediction'.split()}
REQUIRED={t:len(EP)*(1 if t=='predictor' else len(MODES)*len(TH)*(2 if t=='transfer' else 1)) for t in SCHEMA}

def need(test,what):
    if not test:raise ValueError(what)

def sha(f):
    with Path(f).open('rb') as fd:return hashlib.file_digest(fd,'sha256').hexdigest()

def guarded():
    need(__debug__ and set(INTAKE['cases'])==set(GROUPS),'wrong run')
    for name,h in INTAKE['hashes'].items():need(sha(name)==h,'guard mismatch: '+Path(name).name)
    return len(INTAKE['hashes'])

def rows(f):
    stream=io.StringIO((f if isinstance(f,bytes) else Path(f).read_bytes()).decode('utf-8-sig'),newline='')
    header,*body=csv.reader(stream,strict=True);need(len(set(header))==len(header) and all(len(r)==len(header) for r in body),'malformed rows')
    return [dict(zip(header,r)) for r in body]

def as_csv(table):
    buf=io.StringIO(newline='');w=csv.DictWriter(buf,fieldnames=list(table[0]),lineterminator='\n');w.writeheader()
    for row in table:need(list(row)==list(table[0]),'nonuniform columns');w.writerow(row)
    return buf.getvalue().encode()

def idx(data,fields):
    obj={tuple(r[k] for k in fields):r for r in data};need(len(obj)==len(data),'duplicate key');return obj

def box(n,a,b,scale):
    # Compute the minimum from joint absence; the maximum is the smaller marginal.
    if not scale:return max(0,n-((n-a)+(n-b))),min(a,b),n
    def band(x):
        q,r=divmod(x*scale,n);rounded=q+(2*r>=n)
        return max(0,2*rounded-1),min(2*scale,2*rounded+1)
    (la,ua),(lb,ub)=band(a),band(b);d=scale*2
    return max(0,la+lb-d),min(ua,ub),d

def compare(x,y,pp):
    l,u,d=x;lo,hi,e=y;cost=pp*d*e
    if 100*(l*e-hi*d)>cost:return 1
    if 100*(lo*d-u*e)>cost:return -1
    return 0

def sgn(n):return (n>0)-(n<0)
def classify(i,j):
    if not i:return 'navios_tied' if j else 'both_tied'
    if not j:return 'lx_tied'
    return 'same' if (i>0)==(j>0) else 'opposite'

def jack(n,edges):
    # Integer sum of squared centered degrees. Each leave-one graph has C(n-1,2) edges possible.
    degree=[0]*n
    for i,j in edges:degree[i]+=1;degree[j]+=1
    sq=sum((n*v-2*len(edges))**2 for v in degree)
    return math.sqrt(10000*(n-1)*sq/(n**3*math.comb(n-1,2)**2))

def rate(a,b):return 100*a/b if b else None

def source_tables(g):
    need(g in GROUPS,'unexpected source')
    folder=OUT/g;need({f.name for f in folder.iterdir()}=={t+'.csv' for t in SCHEMA},'unexpected files')
    return {t:rows(folder/(t+'.csv')) for t in SCHEMA}

def clean_tables(ts):
    need(set(ts)==set(SCHEMA),'three tables')
    lookup={}
    for t,fields in SCHEMA.items():
        need(len(ts[t])==REQUIRED[t] and all(list(row)==fields for row in ts[t]),'columns/length: '+t)
        names=IDS+([] if t=='predictor' else ['precision','delta_pp'])+(['source'] if t=='transfer' else [])
        expected={ep+ks for ep in EP for ks in ([()] if t=='predictor' else itertools.product(MODES,map(str,TH),*([INST] if t=='transfer' else [])))}
        lookup[t]=idx(ts[t],names);need(set(lookup[t])==expected,'grid '+t)
    return lookup

def controls(g):
    with zipfile.ZipFile(FIRST) as z:
        def filt(name):return [r for r in rows(z.read(name+'.csv')) if r['cohort']==g and r['partition']=='none' and r['denominator']=='parent_count']
        base=idx(filt('summary'),IDS)
        gap=idx([r for r in filt('sensitivity_summary') if r['record_type']=='gap' and r['cut_pp'] in set(map(str,TH))],IDS+['cut_pp'])
    manual=KIT/'original_summary/original_audit.csv';rebuilt=OUT/'check_archive/original_audit.csv'
    need(sha(manual)==INTAKE['original_audit'] and manual.read_bytes()==rebuilt.read_bytes() and len(rows(manual))==30,'archive reference file')
    audit=idx([r for r in rows(manual) if r['group']==g],IDS)
    need(set(base)==set(audit)==set(EP) and set(gap)=={(*ep,str(p)) for ep in EP for p in TH},'control grids')
    return base,gap,audit

def source(g):
    f=Path(INTAKE['cases'][g]['original']);need(sha(f)==INTAKE['cases'][g]['sha256'],'count file input')
    data=rows(f);d=idx(data,['donor','instrument']+IDS);donors=sorted({r['donor'] for r in data},reverse=True)
    need(len(donors)==GROUPS[g] and set(d)=={(u,k,*e) for u,k,e in itertools.product(donors,INST,EP)},'input grid')
    def one(r):
        n,q,u,v,h=(int(r[k]) for k in ('parent_count','pp','pn','np','nn'))
        need(n>0 and min(q,u,v,h)>=0 and n==q+u+v+h,'closure')
        return n,n-h-v,n-h-u,q
    return {ep:[[one(d[u,k,*ep]) for u in donors] for k in INST] for ep in EP}

def truth_and_product(frames,pairs):
    truth=[];pred=[]
    for frame in frames:
        calc={};point={}
        for e in pairs:
            i,j=e;n,a,b,q=frame[i];m,c,d,r=frame[j];calc[e]=(100*(q*m-r*n),n*m)
            point[e]=sgn((a*m)*(b*m)-(c*n)*(d*n))
        truth.append(calc);pred.append(point)
    return truth,pred

def original_matches(base,audit,expected,fields,where):
    for a,b,c in fields:
        if a:need(int(base[a])==expected[c],where+' '+a)
        if b:need(int(audit[b])==expected[c],where+' '+b)

def compare_group(g,tables):
    need(g in GROUPS,'unapproved group')
    inputs=source(g);raw=clean_tables(tables);base,oldgap,prior=controls(g);n=GROUPS[g];pairs=list(itertools.combinations(range(n),2));m=math.comb(n,2)
    if g=='FORT':
        for t in SCHEMA:
            name=t+'.csv';need(sha(OUT/g/name)==INTAKE['fort'][name],'FORT control bytes')
    checked=set();diffs=[];se_diffs=[];blank=Counter();issues=[];reports={k:[] for k in ['control','sensitivity','transfer','product','decisions']}
    def check(t,key,expected):
        row=raw[t][key];need(set(row)==set(expected),'oracle schema');checked.add((t,key))
        for k,a in expected.items():
            v=row[k]
            if a is None:need(v=='','undefined '+k);blank[t]+=1
            elif isinstance(a,float):
                err=abs(float(v)-a);need(math.isfinite(err) and float(v)==round(a,6),'rounded output '+k)
                (se_diffs if k=='jackknife_SE_pp' else diffs).append(err)
            else:need(v==str(a),'independent value: '+t+' '+k)
    for ep in EP:
        names=dict(zip(IDS,ep));head=dict(**names,donors=n,all_pairs=m);meta=dict(group=g,role=ROLE,**head)
        frames=inputs[ep];s=base[ep];r=prior[ep];truth,product=truth_and_product(frames,pairs)
        dirs={e:classify(truth[0][e][0],truth[1][e][0]) for e in pairs};ct=Counter(dirs.values())
        ties=m-ct['same']-ct['opposite'];need(ties==ct['navios_tied']+ct['lx_tied']+ct['both_tied'],'tie split')
        concord={e for e in pairs if dirs[e]=='same'}
        measured={p:{e for e in concord if all(abs(z[e][0])>p*z[e][1] for z in truth)} for p in TH}
        both_pass={p:{e for e in pairs if all(abs(z[e][0])>p*z[e][1] for z in truth)} for p in TH}
        cert={};guar={};retrospective={};cond={};actual={}
        for mode,scale in MODES.items():
            bxs=[[box(nn,aa,bb,scale) for nn,aa,bb,q in frame] for frame in frames]
            for k,frame in enumerate(frames):
                for i,(nn,aa,bb,q) in enumerate(frame):
                    l,u,d=bxs[k][i]
                    need(0<=l<=u<=d and l*nn<=q*d<=u*nn and l*nn**2<=aa*bb*d<=u*nn**2,'contained measured fraction and product')
            for p in TH:
                key=ep+(mode,str(p));context=dict(**head,precision=mode,delta_pp=p)
                dirs_claim=[{e:x for e in pairs if (x:=compare(b[e[0]],b[e[1]],p))} for b in bxs]
                cert[mode,p]=dirs_claim
                for k,ch in enumerate(dirs_claim):
                    need(all(truth[k][e][0]*side>p*truth[k][e][1] for e,side in ch.items()),'source guarantee')
                    need(ch.items()<=cert['exact',p][k].items(),'coarsening contains exact')
                    if p:need(ch.items()<=cert[mode,TH[TH.index(p)-1]][k].items(),'monotonic source')
                yes={e for e in dirs_claim[0] if dirs_claim[0][e]==dirs_claim[1].get(e)}
                guar[mode,p]=yes;eligible=measured[p];d0=guar[mode,0]&eligible;retrospective[mode,p]=d0
                need(yes<=d0<=eligible and yes<=guar['exact',p],'gap nesting')
                if p:need(yes<=guar[mode,TH[TH.index(p)-1]],'threshold containment')
                src0,src1=map(set,dirs_claim);mutual=src0&src1;opp=mutual-yes
                need(not (opp-set(e for e in both_pass[p] if dirs[e]=='opposite')),'contradictory calls not observed')
                a0=len(src0-src1);a1=len(src1-src0);none=m-len(src0|src1);a2=len(opp)
                need(a0+a1+a2+none==m-len(yes),'two-record abstention')
                per=lambda u,v:round(100*u/v,6) if v else ''
                reports['decisions'].append(dict(group=g,role=ROLE,**context,measured_above=len(eligible),without_measured_agreement=m-len(eligible),
                    sign_among_measured=len(d0),sign_only_in_measured=len(d0-yes),not_even_sign_in_measured=len(eligible-d0),
                    guaranteed=len(yes),unresolved=m-len(yes),both_claim_opposite=a2,navios_claim_only=a0,lx_claim_only=a1,neither_claims=none,
                    sign_of_measured_pct=per(len(d0),len(eligible)),guaranteed_of_measured_pct=per(len(yes),len(eligible)),guaranteed_of_all_pct=per(len(yes),m)))
                check('gaps',key,dict(**context,measured=len(eligible),sign_among_measured=len(d0),guaranteed=len(yes),unresolved=m-len(yes),
                    guaranteed_of_all_pct=rate(len(yes),m),guaranteed_of_measured_pct=rate(len(yes),len(eligible)),jackknife_SE_pp=jack(n,yes)))
                for k,ch in enumerate(dirs_claim):
                    correct=set();c=Counter()
                    for e,side in ch.items():
                        num,den=truth[1-k][e];value=num*side
                        if value>den*p:correct.add(e)
                        elif value>0:c['small']+=1
                        elif value<0:c['reversal']+=1
                        else:c['tie']+=1
                    a=len(ch);h=len(correct);sg=h+c['small'];need(h+sum(c.values())==a and yes<=correct and correct<=eligible,'transfer success partition')
                    need({e for e in ch if e in eligible}==correct,'source and observed gap')
                    check('transfer',key+(INST[k],),dict(**context,source=INST[k],other=INST[1-k],claimed=a,abstained=m-a,same_direction_above_delta=h,
                        same_direction_at_most_delta=c['small'],tied=c['tie'],opposite=c['reversal'],success_of_claims_pct=rate(h,a),success_of_all_pct=rate(h,m),jackknife_SE_pp=jack(n,correct)))
                    def pct(u,w):return round(rate(u,w),6) if w else ''
                    reports['transfer'].append(dict(group=g,role=ROLE,**context,source=INST[k],other=INST[1-k],claims=a,abstentions=m-a,agree_direction=sg,
                        agree_above=h,agree_not_above=c['small'],other_reversals=c['reversal'],other_ties=c['tie'],direction_of_claims_pct=pct(sg,a),
                        direction_of_all_pct=pct(sg,m),above_of_claims_pct=pct(h,a),above_of_all_pct=pct(h,m)))
                    if not p and not scale:cond[k]=len(set(ch)&concord);actual[k]=a
        for p in TH:
            ow=oldgap[ep+(str(p),)];cond_dir=len(retrospective['exact',p]);passed=len(measured[p]);size=len(guar['exact',p]);rev=len(both_pass[p])-passed
            for field,val in [('pass_absolute_gap',len(both_pass[p])),('same_order',passed),('measured_reversals',rev),('exact_resolved',cond_dir),('eligible_pairs',m),('donors',n)]:need(int(ow[field])==val,'observed filter '+field)
            if p in (2,5):
                need(int(r[f'concordant_with_smaller_measured_gap_at_most_{p}pp'])==len(concord)-passed and int(r[f'resolved_in_this_subset_{p}pp'])==len(guar['exact',0])-cond_dir,'audit complement')
            fine=guar['nearest_0.1_pp',p];coarse=guar['nearest_1_pp',p]
            reports['sensitivity'].append(dict(**meta,delta_pp=p,measured_above=passed,concordant_not_above=len(concord)-passed,reversals_both_above=rev,
                reversals_not_both_above=ct['opposite']-rev,tie_navios_only=ct['navios_tied'],tie_lx_only=ct['lx_tied'],tie_both=ct['both_tied'],
                sign_among_measured_exact=cond_dir,guaranteed_exact=size,sign_but_gap_not_guaranteed=cond_dir-size,unresolved_exact=m-size,
                guaranteed_nearest_0_1_pp=len(fine),lost_vs_exact_nearest_0_1_pp=size-len(fine),guaranteed_nearest_1_pp=len(coarse),
                lost_vs_exact_nearest_1_pp=size-len(coarse),unique_to_finer_rounding=len(fine-coarse),unique_to_coarser_rounding=len(coarse-fine)))
        forced=guar['exact',0];f=len(forced);single=[cond[i]-f for i in range(2)];neither=len(concord)-sum(single)-f
        need(min(*single,neither)>=0,'nonnegative separation partition')
        info={'m':m,'n':n,'same':len(concord),'f':f,'abs':m-f,'opp':ct['opposite'],'t':ties,'tie2':ct['both_tied'],'zero':0,'one':single[0],'two':single[1],'neither':neither}
        original_matches(s,r,info,[('eligible_pairs','eligible','m'),('donors',None,'n'),('same_order','concordant','same'),('exact_resolved','resolved_on_both','f'),('exact_wrong',None,'zero'),('exact_abstentions',None,'abs'),('measured_reversals',None,'opp'),('measured_ties',None,'t'),('tied_both',None,'tie2'),('only_navios_separates','on_navios_only_if_concordant','one'),('only_lx_separates','on_lx_only_if_concordant','two'),('neither_separates','neither_if_concordant','neither')],'summary')
        need(abs(float(s['fraction_all'])-f/m)<1e-12 and abs(float(s['D'])-f/len(concord))<1e-12,'exact yield denominator')
        prod=Counter();nil=Counter()
        for e in pairs:
            signs=product[0][e],product[1][e];kind=classify(*signs)
            if e in forced:need(kind=='same' and signs[0]==cert['exact',0][0][e],'product extends forced');continue
            if kind!='same':nil[kind]+=1
            elif dirs[e]=='same':prod['match' if signs[0]==sgn(truth[0][e][0]) else 'oppose']+=1
            elif dirs[e]=='opposite':prod['discordant']+=1
            else:prod['tie']+=1
        u=sum(nil.values());v=sum(prod.values());dis=prod['discordant']+prod['tie'];need(f+u+v==m,'product split')
        product_line=dict(**head,forced=f,extra_matches=prod['match'],extra_opposes=prod['oppose'],extra_instrument_disagreement=prod['discordant'],extra_tie=prod['tie'],no_joint_prediction=u)
        check('predictor',ep,product_line)
        original_matches(s,r,dict(v=v,u=u,corr=f+prod['match'],wrong=prod['oppose']+dis,oppose=prod['oppose'],dis=dis,match=prod['match']),
            [('independence_correct',None,'corr'),('independence_abstentions',None,'u'),('independence_unsupported_by_both',None,'wrong'),('independence_opposite_concordant','additional_oppose_both','oppose'),
            (None,'additional_product_claims','v'),(None,'additional_match_both','match'),(None,'additional_discordant_or_tied','dis')],'product')
        reports['product'].append(dict(group=g,role=ROLE,**product_line,all_product_calls=m-u,correct_including_forced=f+prod['match'],additional_calls=v,
            abstain_due_to_product_reversal=nil['opposite'],abstain_product_tied_navios_only=nil['navios_tied'],abstain_product_tied_lx_only=nil['lx_tied'],abstain_product_both_tied=nil['both_tied']))
        reports['control'].append(dict(**meta,measured=len(concord),summary_same_order=s['same_order'],audit_concordant=r['concordant'],guaranteed=f,summary_exact_resolved=s['exact_resolved'],
            audit_resolved_on_both=r['resolved_on_both'],unresolved=m-f,original_abstained=s['exact_abstentions'],measured_reversals=ct['opposite'],measured_ties=ties,
            navios_only_among_concordant=single[0],lx_only_among_concordant=single[1],neither_among_concordant=neither,
            navios_claims_all_pairs=actual[0],lx_claims_all_pairs=actual[1],navios_claims_outside_concordance=actual[0]-cond[0],lx_claims_outside_concordance=actual[1]-cond[1],
            exact_zero_verified=True,product_verified=True,observed_gap_rows_verified=len(TH)))
    need(len(checked)==sum(REQUIRED.values()),'all rows checked')
    reports['check']=dict(group=g,role=ROLE,donors=n,all_pairs_per_endpoint=m,input_rows=12*n,hash_matches_first_and_stage1=True,first_visits_match=True,
        gap_rows=REQUIRED['gaps'],transfer_rows=REQUIRED['transfer'],predictor_rows=REQUIRED['predictor'],matched_source_rows=len(checked),
        fort_reference_rows=len(checked) if g=='FORT' else '',zero_threshold_rows=len(base),original_audit_rows=len(prior),archive_gap_rows=len(oldgap),
        undefined_guaranteed_of_measured=blank['gaps'],undefined_success_of_claims=blank['transfer'],max_unrounded_rate_diff_pp=max(diffs),max_unrounded_SE_diff_pp=max(se_diffs),passed=True)
    return reports

KINDS={'checks/zero_threshold_check.csv':('control',30),'comparisons/gap_decisions.csv':('decisions',360),
       'comparisons/gap_comparison.csv':('sensitivity',120),'comparisons/transfer_agreement.csv':('transfer',720),
       'comparisons/predictor_accounting.csv':('product',30)}
if __name__=='__main__':
    guarded();res={g:compare_group(g,source_tables(g)) for g in GROUPS}
    def save(n,data):
        p=OUT/n;p.parent.mkdir(parents=True,exist_ok=True)
        with p.open('xb') as stream:stream.write(as_csv(data))
        print(n,len(data))
    save('checks/consistency_checks.csv',[z['check'] for z in res.values()])
    need(sum(z['check']['matched_source_rows'] for z in res.values())==1110,'receipt length')
    for member,(key,target) in KINDS.items():
        data=[r for obj in res.values() for r in obj[key]];need(len(data)==target and all(len(obj[key])==target//len(res) for obj in res.values()),'grid size');save(member,data)
    guarded()
