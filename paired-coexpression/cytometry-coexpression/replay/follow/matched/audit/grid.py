"""Independent integer-lattice reconstruction. Never imports supplied scoring code."""
from collections import Counter
from fractions import Fraction as F
from math import lcm
from typing import NamedTuple
from intake import G,EP,DEV,CUTS,ROLE,require,inputs

ARMS=('same_donor','different_donors')
ID=['group','parent','marker_A','marker_B','delta_pp']

def sharp(r):
    n,q,u,v,h=r
    require(n>0 and n==q+u+v+h and min(q,u,v,h)>=0,'invalid joint counts')
    # Shift mass between diagonals preserving the two one-marker totals.
    lo=q-min(q,h);hi=q+min(u,v)
    def possible(x):
        k=x-q;cell=(q+k,u-k,v-k,h+k)
        return min(cell)>=0 and sum(cell)==n and cell[0]+cell[1]==q+u and cell[0]+cell[2]==q+v
    require(possible(lo) and possible(hi) and not possible(lo-1) and not possible(hi+1) and lo<=q<=hi,'not sharp')
    return lo,hi

def point(r,L):
    n,q,*_=r;lo,hi=sharp(r);require(L>0 and L%n==0,'inexact grid');scale=100*(L//n)
    return q*scale,lo*scale,hi*scale

def enumerate_pairs(ids):
    ids=sorted(ids,reverse=True);n=len(ids);require(n>=2 and len(set(ids))==n,'duplicate or missing donors')
    # Cyclic derangements exhaust ordered comparisons; this layout differs from the runner.
    same=[(j,j) for j in ids];other=[(ids[(k+s)%n],j) for s in range(1,n) for k,j in enumerate(ids)]
    orders=set(other)
    require(len(orders)==n*(n-1)==len(other) and not set(same)&orders and len(set(other+same))==n*n and all((j,i) in orders for i,j in other),'wrong off-diagonal grid')
    for arm,mul in ((same,1),(other,n-1)):
        for col in zip(*arm):require(Counter(col)==Counter({d:mul for d in ids}),'role imbalance')
    return same,other

class Evidence(NamedTuple):
    x:tuple       # measured signed difference, per instrument
    lo:tuple      # smallest compatible signed difference
    hi:tuple      # largest compatible signed difference
    d:int|None    # minimum measured separation when the two signs agree
    g:int|None    # minimum signed bound in that direction
    distinct:bool # minima attained on disjoint sets of devices
    zero_high:bool

def contrast(early,late):
    require(len(early)==2==len(late),'unpaired records')
    x,lo,hi=zip(*[(b[0]-a[0],b[1]-a[2],b[2]-a[1]) for a,b in zip(early,late)])
    require(all(a<=v<=b for a,v,b in zip(lo,x,hi)),'observed outside bounds')
    if min(x)>0 or max(x)<0:
        a,b=(early,late) if min(x)>0 else (late,early)
        ds=[abs(v) for v in x];gs=[high[1]-low[2] for low,high in zip(a,b)];d,g=min(ds),min(gs)
        require(g<=d and g==(min(lo) if min(x)>0 else -max(hi)),'orientation error')
        return Evidence(x,lo,hi,d,g,(ds[0]-ds[1])*(gs[0]-gs[1])<0,any(r[1]==0 for r in b))
    return Evidence(x,lo,hi,None,None,False,False)

def code(x,t):return 1 if x>t else -1 if x< -t else 0
def decide(a,b,t):return 1 if a>t else -1 if b< -t else 0
def flags(v,t):return tuple(code(x,t) for x in v.x),tuple(decide(a,b,t) for a,b in zip(v.lo,v.hi))
def pct(x,n):return F(x*100,n) if n else None
def put_num(q):return '' if q is None else round(float(q),6)

def statistics(evs,delta,L):
    t=delta*L;N=len(evs);require(N>0 and t>=0,'empty panel');c=Counter()
    for v in evs:
        m,a=flags(v,t)
        require(all(k==0 or k==u for u,k in zip(m,a)),'unmeasured claim')
        c['tied_any']+=0 in v.x;c['m_eq']+=any(abs(y)==t for y in v.x)
        c['raw_disagree']+=v.x[0]*v.x[1]<0
        c['opp']+=a[0]*a[1]<0;c['nav']+=bool(a[0]) and not a[1];c['lx']+=bool(a[1]) and not a[0];c['none']+=not any(a)
        c['m_opp']+=m[0]*m[1]<0;c['m_nav']+=bool(m[0]) and not m[1];c['m_lx']+=bool(m[1]) and not m[0];c['m_none']+=not any(m)
        c['M+']+=min(v.x)>t;c['M-']+=max(v.x)< -t;c['G+']+=min(v.lo)>t;c['G-']+=max(v.hi)< -t
        measured=v.d is not None and v.d>t
        require(measured==(m[0]*m[1]==1) and (measured and v.g>t)==(a[0]*a[1]==1),'membership mismatch')
        if not measured:continue
        c['M']+=1;c['S']+=v.g>0;c['G']+=v.g>t
        c['g_negative']+=v.g<0;c['g_zero']+=v.g==0;c['g_eq']+=v.g==t;c['g_short']+=0<v.g<=t
        c['zero_high']+=v.zero_high;c['distinct']+=v.distinct;c['d_sum']+=v.d;c['g_sum']+=v.g;c['loss_sum']+=v.d-v.g
        require(not v.zero_high or v.g<=0,'zero endpoint conflict')
    M,S,A=c['M'],c['S'],c['G']
    require(0<=A<=S<=M<=N and (delta or S==A) and c['M+']+c['M-']==M and c['G+']+c['G-']==A,'M S G accounting')
    require(M-S==c['g_negative']+c['g_zero'] and S-A==c['g_short'] and c['loss_sum']==c['d_sum']-c['g_sum']>=0,'gap accounting')
    require(all(total+sum(c[p+x] for x in ['opp','nav','lx','none'])==N for p,total in [('',A),('m_',M)]),'abstention accounting')
    c.update({'N':N,'M':0,'S':0,'G':0})
    for x in ('d','g','loss'):c[x]=F(c[x+'_sum'],L*M) if M else None
    for name,num,den in [('M_N',M,N),('G_N',A,N),('S_M',S,M),('G_M',A,M),('short_N',M-A,N)]:c[name]=pct(num,den)
    return c

def base(g,ep,t):return dict(group=g,role=ROLE,parent=ep[0],marker_A=ep[1],marker_B=ep[2],delta_pp=t)

def shared(h):
    return dict(sign_among_measured=h['S'],sign_only_in_measured=h['S']-h['G'],not_even_sign_in_measured=h['M']-h['S'],
        both_claim_opposite=h['opp'],navios_claim_only=h['nav'],lx_claim_only=h['lx'],neither_claims=h['none'],unresolved=h['N']-h['G'])

def matched(g,e,t,arm,h):
    r=dict(**base(g,e,t),arm=arm,donors=G[g][0],eligible=h['N'])
    for k,l in [('M','measured'),('G','guaranteed')]:
        r[l]=h[k];r[l+'_latest_higher']=h[k+'+'];r[l+'_earliest_higher']=h[k+'-']
    r.update(shared(h))
    for a,b in [('measured_of_all_pct','M_N'),('guaranteed_of_all_pct','G_N'),('sign_of_measured_pct','S_M'),('guaranteed_of_measured_pct','G_M'),('mean_d_pp','d'),('mean_g_pp','g'),('mean_d_minus_g_pp','loss')]:r[a]=put_num(h[b])
    return r

def paired_tables(g,e,delta,evs,L):
    t=delta*L;h=statistics(evs,delta,L);n=len(evs);start=dict(**base(g,e,delta),donors=n);r=start.copy()
    codes=[flags(v,t) for v in evs]
    for idx,k in enumerate(['measured','guaranteed']):
        for dr,sd in [('increase',1),('decrease',-1)]:
            for j,d in enumerate(DEV):r[k+'_'+d+'_'+dr]=sum(f[idx][j]==sd for f in codes)
            r[k+'_'+dr]=sum(f[idx]==(sd,sd) for f in codes)
        r[k]=r[k+'_increase']+r[k+'_decrease']
    r.update(shared(h));r.update(guaranteed_of_all_pct=put_num(h['G_N']),guaranteed_of_measured_pct=put_num(h['G_M']))
    trans=[]
    for j,dev in enumerate(DEV):
        z=Counter()
        for v,(_,a) in zip(evs,codes):
            if not a[j]:z['abstained']+=1;continue
            y=v.x[1-j]
            if y==0:z['tied']+=1
            elif (y>0)!=(a[j]>0):z['opposite']+=1
            elif abs(y)>t:z['same_direction_above_delta']+=1
            else:z['same_direction_at_most_delta']+=1
        total=n-z['abstained'];yes=z['same_direction_above_delta']
        require(sum(z.values())==n and yes>=h['G'] and z['opposite']>=h['opp'],'source accounting')
        trans.append(dict(**start,source=dev,other=DEV[1-j],claimed=total,**{k:z[k] for k in ('abstained','same_direction_above_delta','same_direction_at_most_delta','tied','opposite')},success_of_claims_pct=put_num(pct(yes,total)),success_of_all_pct=put_num(pct(yes,n))))
    return r,trans

def compare(expected,actual,key,desc):
    def idx(table):
        require(table and len(table)==len(expected),'incorrect length '+desc)
        t={}
        for row in table:
            require(set(row)==set(expected[0]),'schema mismatch '+desc)
            k=tuple(str(row[x]) for x in key);require(k not in t,'duplicate key '+desc);t[k]=row
        return t
    a=idx(expected);b=idx(actual);require(a.keys()==b.keys(),'unmatched index '+desc)
    for k in a:
        for field,val in a[k].items():require(str(val)==str(b[k][field]),'value mismatch '+desc+' '+str(k)+' '+field)
    return len(a)*len(expected[0])

def compute(g,probe=None):
    ends,visits,skip,(early,late)=inputs(g);arms=enumerate_pairs(ends);n,_,c=G[g]
    require(tuple(map(len,arms))==(n,c),'arm totals');stage=[];changes=[];transfer=[];checks={}
    for ep in EP:
        L=lcm(*(t[d,i,*ep][0] for t in (early,late) for d in ends for i in DEV))
        mapped=[{d:[point(t[d,i,*ep],L) for i in DEV] for d in ends} for t in (early,late)]
        for label,keys in zip(ARMS,arms):
            evs=[contrast(mapped[0][i],mapped[1][j]) for i,j in keys]
            if probe is not None:probe(ep,label,keys,evs,L)
            prev=(len(keys),)*3
            for t in CUTS:
                h=statistics(evs,t,L);checks[ep,t,label]=h;stage.append(matched(g,ep,t,label,h))
                now=h['M'],h['S'],h['G'];require(all(y<=x for x,y in zip(prev,now)),'failure of monotonicity');prev=now
                if label==ARMS[0]:
                    r,tr=paired_tables(g,ep,t,evs,L);changes.append(r);transfer.extend(tr)
    require((len(stage),len(changes),len(transfer),len(checks))==(48,24,48,48),'incomplete grid')
    return stage,changes,transfer,checks
