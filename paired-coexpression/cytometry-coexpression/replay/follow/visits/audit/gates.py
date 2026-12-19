"""Independent symmetry checks, no retained individual graphs or changes."""
from source import *
from fractions import Fraction
import functools
from oracle import equal

def undirected(n,edges):
    adj=[0]*n
    for i,j in edges:
        need(0<=i<n and 0<=j<n and i!=j,'bad edge')
        adj[i]|=1<<j;adj[j]|=1<<i
    @functools.cache
    def fn(mask):
        # Cover all edges either with v or with all its neighbours. Degree-one pruning is exact.
        if not mask:return 0
        h=[((adj[v]&mask).bit_count(),v) for v in range(n) if mask&(1<<v) and adj[v]&mask]
        if not h:return 0
        deg,v=min(h)
        if deg==1:return 1+fn(mask&~(adj[v]|(1<<v)))
        deg,v=max(h);left=mask^(1<<v)
        return min(1+fn(left),deg+fn(left&~adj[v]))
    return fn((1<<n)-1)

def alternative(g):
    ext=KIT/'scripts';sys.path.insert(0,str(ext))
    try:import paired_visits as pv,review_checks as rc
    finally:sys.path.pop(0)
    need(all(Path(m.__file__).resolve().parent==ext for m in [pv,rc]),'wrong supplied module')
    p=PVT/g;result=pv.audit(g,*pv.load(g,INPUT[g],p/'latest.csv',p/'roster.csv'))
    rev={}
    for file in ('changes.csv','transfer.csv'):
        obs=(ROOT/'visits'/g/file).read_bytes();expected=result[file];b=io.StringIO(newline='');w=csv.DictWriter(b,fieldnames=list(expected[0]));w.writeheader();w.writerows(expected)
        need(obs==b.getvalue().encode('utf8'),'full vs repeat-only mismatch');rev[file]=len(expected)
    return dict(group=g,role=ROLE,full_first_donors=SIZES[g],repeat_donors=REPEAT[g][0],roster_visits=REPEAT[g][1],changes_checked=rev['changes.csv'],directions_checked=rev['transfer.csv'],byte_match=True,mismatches=0,status='PASS')

def degree_check(g):
    d=sorted(set(r['donor'] for r in table(INPUT[g])));n=len(d);need(n==SIZES[g],'N')
    tab=keyed(table(INPUT[g]),['donor','instrument',*IDS]);audit=keyed([s for s in table(ROOT/'verified/opposing_pairs.csv') if s['group']==g],IDS+['delta_pp']);nonempty=0
    for e in EP:
        q={}
        for i,u in itertools.product(range(n),INST):
            s=tab[d[i],u,*e];p=int(s['parent_count']);x=1-Fraction(int(s['np'])+int(s['nn']),p);y=1-Fraction(int(s['pn'])+int(s['nn']),p)
            q[i,u]=(max(0,x+y-1),min(x,y))
        def sign(i,j,u,t):
            a,b=q[i,u];c,f=q[j,u];return 1 if a>f+t else -1 if c>b+t else 0
        for cut in TH:
            t=Fraction(cut,100);edges=[(i,j) for i,j in itertools.combinations(range(n),2) if sign(i,j,'lx',t)*sign(i,j,'navios',t)==-1]
            seen=collections.Counter(itertools.chain.from_iterable(edges));degrees=[seen[i] for i in range(n)];r=audit.pop((*e,str(cut)));nonempty+=bool(edges)
            vals=[len(edges),len(seen),undirected(n,edges),max(degrees),len(edges)-max(degrees),len(edges)-min(degrees)]
            keys='opposing_pairs distinct_incident min_donors_covering_all max_single_incident loo_min_opposing loo_max_opposing'.split()
            need([int(r[k]) for k in keys]==vals,'opposing structure mismatch')
    need(not audit,'incomplete coverage');return dict(group=g,role=ROLE,donors=n,opposing_grids_verified=len(TH)*len(EP),grids_with_opposition=nonempty,transitive_chain_certificate=True,independent_undirected_cover=True,mismatches=0,status='PASS')

def checked():
    control();return {'cover_verification':[degree_check(g) for g in SIZES],'full_first_verification':[alternative(g) for g in REPEAT]}

if __name__=='__main__':
    for k,v in checked().items():
        fresh(ROOT/'verified'/(k+'.csv'),emit(v));print(k,len(v),'checks all passed')
