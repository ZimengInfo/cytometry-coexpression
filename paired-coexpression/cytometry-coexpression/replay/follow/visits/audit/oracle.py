"""Independent integer computations. No imports of the supplied or prior analysis scripts."""
from source import *
from collections import Counter,defaultdict

def equal(expected,observed,cols):
    def cast(rs):return keyed([{k:str(t) for k,t in r.items()} for r in rs],cols)
    a,b=map(cast,(expected,observed));need(a.keys()==b.keys() and a,'aggregate key/grid mismatch')
    for k in a:
        need(a[k].keys()==b[k].keys(),'field set differs')
        for name,v in a[k].items():need(v==b[k][name],'cell mismatch: '+name+' on aggregate '+str(k))
    return len(a),sum(map(len,a.values()))

def interval(n,q,u,v,h):
    need(all(type(t)==int and t>=0 for t in [q,u,v,h,n]) and n>0 and n==q+u+v+h,'denominator or closure')
    return (n,q,max(0,q-h),q+min(u,v))

def sgn(z):return (z>0)-(z<0)

def direction(a,b,t):
    n,q,lo,hi=a;m,r,ll,hh=b
    need(t in TH,'unexpected threshold');cut=n*m*t
    gap=100*(q*m-n*r);minimum=100*(lo*m-n*hh);maximum=100*(hi*m-n*ll)
    need(minimum<=gap<=maximum,'observed outside feasible interval')
    at=sgn(gap) if abs(gap)>cut else 0;forced=int(minimum>cut)-int(maximum< -cut);strict=int(minimum>0)-int(maximum<0)
    need((not forced or forced==at==strict) and (not strict or strict==sgn(gap)),'invalid guarantee')
    return sgn(gap),at,forced,strict

def classify(orientation,receiving):
    s,passed=receiving[:2];need(abs(orientation)==1 and (not passed or passed==s),'claim or measured sign')
    if not s:return 'tie'
    if s!=orientation:return 'reverse'
    return 'above' if passed else 'short'

def cover(n,arcs):
    # Conflicts are a strict partial order: orient in the Navios direction.
    # Compute and verify a vertex cover and a disjoint chain certificate of the same bound.
    adj=[set() for _ in range(n)]
    for i,j in arcs:
        need(0<=i<n and 0<=j<n and i!=j and j not in adj[i],'invalid arcs');adj[i].add(j)
    need(all(adj[j]<=adj[i] for i in range(n) for j in adj[i]),'nontransitive order')
    match={}
    def aug(v,seen):
        for w in sorted(adj[v]):
            if w in seen:continue
            seen.add(w)
            if w not in match or aug(match[w],seen):match[w]=v;return True
        return False
    for i in range(n):aug(i,set())
    nxt={l:r for r,l in match.items()};need(len(nxt)==len(match),'matching conflict')
    vertices=set(range(n));left=vertices-set(nxt);right=set();todo=list(left)
    while todo:
        i=todo.pop()
        for j in adj[i]-right:
            if nxt.get(i)==j:continue
            right.add(j);need(j in match,'augmenting path');u=match[j]
            if u not in left:left.add(u);todo.append(u)
    uncovered=left-right;selected=vertices-uncovered
    need(len(selected)==len(match) and all(i in selected or j in selected for i,j in arcs),'cover infeasible')
    visited=set();lower=0
    for head in vertices-set(match):
        path=[];v=head
        while v is not None:
            need(v not in visited and all(v in adj[z] for z in path),'not a disjoint clique')
            path.append(v);visited.add(v);v=nxt.get(v)
        lower+=len(path)-1
    need(visited==vertices and lower==len(selected),'cover not proven optimal');return lower

def metrics(seq,m):
    C=Counter(t[2] for t in seq);n=len(seq);a,s,r,q=[C[x] for x in ('above','short','reverse','tie')]
    need(n==a+s+r+q and n<=m,'outcome accounting')
    return dict(claims=n,agree_above=a,agree_not_above=s,other_reversals=r,other_ties=q,agree_direction=a+s,
                direction_of_claims_pct=pct(a+s,n),above_of_claims_pct=pct(a,n),above_of_all_pct=pct(a,m))

def influence(n,events):
    m=math.comb(n,2);reduced=math.comb(n-1,2)
    vertices=set(range(n));need(len({frozenset((h,l)) for h,l,_ in events})==len(events) and all(h!=l and h in vertices and l in vertices for h,l,t in events),'repeat pair or donor outside ledger')
    all0=metrics(events,m);omits=[metrics([e for e in events if e[0]!=i and e[1]!=i],reduced) for i in range(n)]
    out=all0.copy();extra={}
    for k,s in [('claims',events),('reversals',[x for x in events if x[2]=='reverse'])]:
        h={r[0] for r in s};l={r[1] for r in s};cnt=Counter(x for v in s for x in v[:2]);peak=max(cnt.values(),default=0)
        pre='' if k=='claims' else 'reversal_';out['distinct_'+pre+'high']=len(h);out['distinct_'+pre+'low']=len(l);out['max_incident_'+k]=peak
        extra[pre+'distinct_incident']=len(h|l);extra[pre+'high_and_low']=len(h&l);extra[pre+'peak_share_pct']=pct(peak,len(s));extra[pre+'donors_at_peak']=sum(a==peak for a in cnt.values());extra[pre+'without_incidence']=n-len(h|l)
        attr='claims' if k=='claims' else 'other_reversals'
        need(all(len(s)-o[attr]==cnt[i] for i,o in enumerate(omits)) and sum(cnt.values())==2*len(s),'deletion identity')
    out.update(loo_pairs=reduced,loo_no_claims=sum(not v['claims'] for v in omits))
    for col in all0:
        vals=[o[col] for o in omits if o[col]!=''];out['loo_min_'+col]=min(vals,default='');out['loo_max_'+col]=max(vals,default='')
        need(len(vals)==(n-out['loo_no_claims'] if col.endswith('of_claims_pct') else n),'undefined denominator')
    return out,extra

def jack(n,edges):
    # Closed form using centred donor degrees, not floating point leave-one estimates.
    count=Counter(v for p in edges for v in p);D=math.comb(n-1,2)
    ss=n*sum(t*t for t in count.values())-(2*len(edges))**2
    return round(100*math.sqrt((n-1)*ss)/(n*D),6)
