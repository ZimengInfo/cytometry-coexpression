"""Reconcile every reported cell, each exact gap and bound, and produce release tables."""
from fractions import Fraction as F
import csv,sys
from itertools import product
from zipfile import ZipFile
from intake import G,EP,CUTS,DEV,ROLE,ROOT,REF,CTRL,ANCHORS,sha,loadjson,paths,require,store,rows
from grid import ARMS,ID,base,put_num,compare,compute


def clock_receipt():
    gate=ROOT/'private/permitted.json'; before=ROOT/'private/before.json';receipt=loadjson(ROOT/'private/cli_receipt.json');q=loadjson(gate)
    require(q['script']==sha(ROOT/'audit/intake.py') and q['unittest']==sha(ROOT/'logs/supplied_unit.log') and q['snapshot']==sha(before) and receipt['gate']==sha(gate),'pre-control gate changed')
    require(q['at']<=receipt['at'] and all(sha(p)==v for p,v in ANCHORS.items()),'control timing or protected files changed')
    require(receipt['runners']=={p.name:sha(p) for p in CTRL.glob('*.py')},'runner changed')
    files={p.name:[p.stat().st_mtime_ns,sha(p)] for p in (ROOT/'results').glob('*')}
    require(set(files)=={g+'_matched.csv' for g in G} and files==receipt['files'] and all(gate.stat().st_mtime_ns<t for t,_ in files.values()),'control output identity or timing')
    for g in G:
        lead=g+' both paired references verified, 48 descriptive aggregate rows written'
        require((ROOT/'logs'/('run_'+g+'.log')).read_text(encoding='utf-8').strip()==lead,'execution record mismatch')
    return files

def fraction_point(r):
    n,q,u,v,h=(int(r[k]) for k in ['parent_count','pp','pn','np','nn'])
    require(min(q,u,v,h)>=0 and q+u+v+h==n>0,'invalid cell count')
    # Start from complements rather than the ++ diagonal. Use exact rational pp.
    first=100-F(100*(v+h),n);second=100-F(100*(u+h),n)
    return F(100*q,n),max(0,first+second-100),min(first,second)

def corners(source,target):
    diffs=[b-a for a,b in product(source[1:],target[1:])]
    return target[0]-source[0],min(diffs),max(diffs)

def assert_pair(a,b,v,L):
    x,lo,hi=zip(*(corners(s,t) for s,t in zip(a,b)))
    for observed,expected in zip((v.x,v.lo,v.hi),(x,lo,hi)):
        require(all(F(i,L)==f for i,f in zip(observed,expected)),'device values or bounds differ')
    if x[0]*x[1]<=0:
        require(v.d is None and v.g is None and not v.zero_high and not v.distinct,'gap defined on nonconcordance')
        return
    # Enumerate device-wise compatible corners, orient before taking both minima.
    high,low=(b,a) if x[1]>0 else (a,b)
    d=[abs(y) for y in x];gu=[min(p-q for p in h[1:] for q in l[1:]) for h,l in zip(high,low)]
    require(F(v.d,L)==min(d) and F(v.g,L)==min(gu) and F(v.d-v.g,L)==min(d)-min(gu),'wrong d, g or loss')
    require(v.distinct==(not any(y==min(d) and z==min(gu) for y,z in zip(d,gu))) and v.zero_high==(min(w[1] for w in high)==0),'gap diagnostic mismatch')
    for t in CUTS:
        m=all(y>t for y in d);direct=all(all(p>t+q for p,q in product(h[1:],l[1:])) for h,l in zip(high,low))
        require((v.d>t*L)==m and (v.g>t*L)==direct and (v.g>0)==all(y>0 for y in gu),'inequality disagreement')

class Probe:
    """Look up records by the specimen selected by date, not by row order or row donor alone."""
    def __init__(self,g):
        self.g=g;self.n,_,self.c=G[g];f0,f1,roster=paths(g)
        with roster.open(newline='',encoding='utf-8-sig') as f:records=list(csv.DictReader(f))
        self.lookup={}
        for d in {r['donor'] for r in records}:
            t=sorted([(r['date'],r['specimen']) for r in records if r['donor']==d]);self.lookup[d]=(t[0][1],t[-1][1])
        self.tables=[];self.done={}
        for j,path in enumerate((f0,f1)):
            lookup={}
            with path.open(newline='',encoding='utf-8-sig') as f:
                for r in csv.DictReader(f):
                    k=tuple(r[h] for h in ['specimen','parent','marker_A','marker_B','instrument']);require(k not in lookup and k[0]==self.lookup[r['donor']][j],'specimen identity')
                    lookup[k]=fraction_point(r)
            require(len(lookup)==self.n*12,'count fields');self.tables.append(lookup)
    def __call__(self,ep,arm,keys,evs,L):
        expect={(a,b) for a,b in product(self.lookup,repeat=2) if (a==b)==(arm=='same_donor')}
        require(len(keys)==len(evs)==len(expect) and set(keys)==expect and (ep,arm) not in self.done,'role grid mismatch')
        for (x,y),v in zip(keys,evs):
            a,b=([self.tables[t][self.lookup[d][t],*ep,i] for i in DEV] for t,d in enumerate((x,y)))
            assert_pair(a,b,v,L)
        self.done[ep,arm]=len(evs)

METRICS=[('M_of_N','M_N'),('G_of_N','G_N'),('M_minus_G_of_N','short_N'),('S_of_M','S_M'),('G_of_M','G_M'),('mean_d','d'),('mean_g','g'),('mean_d_minus_g','loss')]

def side_by_side(g,e,delta,a,b):
    row=base(g,e,delta)
    for tag,r in [('same',a),('different',b)]:
        for k in ['N','M','S','G']:row[tag+'_'+k]=r[k]
    for title,k in METRICS:
        p,q=a[k],b[k];sfx='_pp' if title.startswith('mean_') else '_pct'
        row['same_'+title+sfx]=put_num(p);row['different_'+title+sfx]=put_num(q)
        row['diff_minus_same_'+title+'_pp']=put_num(q-p if p is not None and q is not None else None)
    require((b['M_N']-a['M_N'])-(b['G_N']-a['G_N'])==b['short_N']-a['short_N'],'frequency gap identity')
    return row

def parts(g,e,delta,arm,h):
    v=dict(**base(g,e,delta),arm=arm,N=h['N'],M=h['M'],S=h['S'],G=h['G'],N_minus_M=h['N']-h['M'],M_minus_S=h['M']-h['S'],S_minus_G=h['S']-h['G'],
        measured_opposite_above_delta=h['m_opp'],measured_navios_only_above_delta=h['m_nav'],measured_lx_only_above_delta=h['m_lx'],measured_neither_above_delta=h['m_none'],
        measured_any_exact_tie_all_N=h['tied_any'],measured_raw_opposite_sign_all_N=h['raw_disagree'],either_measured_abs_equal_delta_all_N=h['m_eq'],
        negative_g_in_M=h['g_negative'],zero_g_in_M=h['g_zero'],positive_g_at_most_delta_in_M=h['g_short'],g_equal_delta_in_M=h['g_eq'],
        higher_record_zero_lower_bound_any_device_in_M=h['zero_high'],distinct_device_minima_in_M=h['distinct'])
    require(v['N_minus_M']+v['M_minus_S']+v['S_minus_G']+v['G']==v['N'] and v['M_minus_S']==h['g_negative']+h['g_zero'],'partition accounting')
    return v

def audit(g,write=False):
    files=clock_receipt();probe=Probe(g);s,a,b,stats=compute(g,probe)
    require(len(probe.done)==len(EP)*2,'missing probe cell')
    target=g+'_matched.csv';out=rows((ROOT/'results'/target).read_bytes());cells=compare(s,out,ID+['arm'],g+' 2C')
    with ZipFile(REF) as z:
        def cmp(ref,name,idx):return compare(ref,rows(z.read('visits/'+g+'/'+name+'.csv')),idx,g+' 2B '+name)
        cc=cmp(a,'changes',ID);ct=cmp(b,'transfer',ID+['source'])
    contrasts=[side_by_side(g,e,d,*(stats[e,d,x] for x in ARMS)) for e in EP for d in CUTS]
    diag=[parts(g,e,d,x,stats[e,d,x]) for e in EP for d in CUTS for x in ARMS]
    n,_,off=G[g];qc=[]
    for arm,N in zip(ARMS,[n,off]):
        H=[v for (e,d,x),v in stats.items() if x==arm]
        require(len(H)==24 and {h['N'] for h in H}=={N} and {probe.done[e,arm] for e in EP}=={N},'unexpected N')
        undefined=sum(v['M']==0 for v in H)
        blankcols=['sign_of_measured_pct','guaranteed_of_measured_pct','mean_d_pp','mean_g_pp','mean_d_minus_g_pp']
        require(all(all((r[k]=='')==(int(r['measured'])==0) for k in blankcols) and r['measured_of_all_pct'] and r['guaranteed_of_all_pct'] for r in out if r['arm']==arm),'conditional blank')
        qc.append(dict(group=g,role=ROLE,arm=arm,donors=n,N_per_target_threshold=N,appearances_per_donor_in_each_role=N//n,targets=len(EP),thresholds=len(CUTS),result_rows=len(H),columns=len(out[0]),result_fields_checked=len(H)*len(out[0]),
              ordered_pair_target_checks_before_cutoffs=N*len(EP),device_difference_intervals_checked=2*N*len(EP),concordant_d_g_checks_before_cutoffs=sum(stats[e,0,arm]['M'] for e in EP),
              pct_fields_or_blanks_checked=4*len(H),mean_fields_or_blanks_checked=3*len(H),panels_with_M_zero=undefined,conditional_blanks=5*undefined,
              panels_loss_would_differ_subtracting_rounded_means=sum(put_num(h['loss'])!=round(put_num(h['d'])-put_num(h['g']),6) for h in H if h['M']),
              paired_change_fields_verified=cc if arm==ARMS[0] else '',paired_transfer_fields_verified=ct if arm==ARMS[0] else '',mismatches=0,status='PASS'))
    require(cells==sum(r['result_fields_checked'] for r in qc),'cell totals')
    if write:
        for name,table in [('comparison',contrasts),('partitions',diag),('checks',qc)]:store(g+'_'+name+'.csv',table)
    return qc,contrasts,diag

if __name__=='__main__':
    require(len(sys.argv)==2 and sys.argv[1] in G,'one original split is required');g=sys.argv[1]
    q,c,d=audit(g,write=True)
    for v in q:print(g,v['arm'],'PASS',v['N_per_target_threshold'],'per cell;',v['result_fields_checked'],'fields;',v['device_difference_intervals_checked'],'device intervals;',v['panels_with_M_zero'],'undefined panels')
    print('Stage 2B independently matched',q[0]['paired_change_fields_verified'],q[0]['paired_transfer_fields_verified'],'fields. Panels:',len(c),len(d))
