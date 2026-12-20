"""Shared Stage 3B closed-form bounds and strict integer comparisons."""
import csv
import json
import re
from collections import defaultdict
from itertools import combinations
from pathlib import Path

VERSION = '3B.1'
PARENTS = ('CD8','CD4')
FROZEN = ('M0','M1','M2')
METHODS = FROZEN + ('M3','M4')
PLOTS = [('CD27', 'CD28'), ('CD57', 'CD27'), ('CD57', 'PD1')]
# left marker, repeated gate, right marker, left plot index, right plot index
PATHS = [('CD28', 'CD27', 'CD57', 0, 1), ('CD27', 'CD57', 'PD1', 1, 2)]
# Direction and strict percentage-point cutoffs retained from the original paper.
DELTAS = (0, 1, 2, 5)
INST = ('navios', 'lx')
SIZES = {'FORT': 14, 'R1_train': 50, 'R1_validation': 50, 'R1_test': 53, 'R2': 52}
SIGNS = ('-+', '++', '+-', '--')

def require(ok, reason):
    if not ok:
        raise ValueError(reason)

def interval(n,b,d,x,y,u,v,k=None):
    """Bounds on |A & C|. x,y count A in B+/B-, u,v count C in D+/D-.
    Shared-gate sizes are b,d. Require |B xor D| <= abs(b-d)+2*k.
    k=None ignores the shared gate. See Section S1 of the supplement.
    """
    require(n>0 and 0<=x<=b<=n and 0<=y<=n-b and 0<=u<=d<=n
            and 0<=v<=n-d, 'inconsistent input tables')
    lower, upper = max(0,x+y+u+v-n), min(x+y,u+v)
    if k is None:
        return lower, upper
    require(isinstance(k,int) and k>=0,'k must be a nonnegative integer')
    return (max(lower, x+u-max(b,d)-k, y+v-max(n-b,n-d)-k),
            min(upper, y+u+max(0,b-d)+k, x+v+max(0,d-b)+k))

def load(path):
    reports, samples, parents = defaultdict(dict), {}, {}
    with path.open(encoding='utf-8-sig',newline='') as src:
        for row in csv.DictReader(src):
            g,s,t,p,a,b = (row[h].strip() for h in
                          ('donor','specimen','instrument','parent','marker_A','marker_B'))
            require(all(re.fullmatch(r'[A-Za-z0-9_-]+',w) for w in (g,s)),
                    'unexpected donor/specimen key')
            require(t in INST and p in ('CD4','CD8') and (a,b) in PLOTS, 'unknown plot')
            require(samples.setdefault(g,s)==s, 'use exactly one visit per donor within a group')
            n=int(row['parent_count'])
            counts=tuple(int(row[h]) for h in ('pp','pn','np','nn'))
            key=(g,s,t,p)
            j=PLOTS.index((a,b))
            require(n>0 and parents.setdefault(key,n)==n and sum(counts)==n
                    and min(counts)>=0 and j not in reports[key], 'bad counts or duplicate')
            reports[key][j]=counts
    require(len(samples)>=2 and len(set(samples.values()))==len(samples)
            and len(reports)==4*len(samples) and all(len(r)==3 for r in reports.values()),
            'incomplete group or non-unique sample key')
    return reports, sorted(samples.items())

def joint_inputs(plots, path, signs):
    a,mid,c,i,j = path
    def split(index, outer, sign):
        pp,pn,np,nn=plots[index]
        if PLOTS[index][1]==outer:
            pn,np=np,pn
        return pp+np, *((pp,pn) if sign=='+' else (np,nn))
    b,x,y=split(i,a,signs[0])
    d,u,v=split(j,c,signs[1])
    return sum(plots[i]),b,d,x,y,u,v


def read_config(path):
    return json.loads(path.read_text(encoding='utf-8-sig'))


def file_path(config, value):
    if value is None:
        return None
    require(isinstance(value, str) and value.strip(), 'Expected a path or null')
    return (config.resolve().parent / Path(value)).resolve()


def study_for(group):
    return group.split('_')[0]


def group_keys(samples, parent):
    return [(donor,specimen,inst,parent) for donor,specimen in samples for inst in INST]


def strict_calls(ns, bounds):
    """An interval for each acquisition, Navios then LX, in sorted donor order.
    The two cross-products test strict separation with NO numerical tolerance.
    """
    require(len(bounds)==len(ns) and len(ns)%2==0, 'Bad block length')
    require(all(0<=lo<=hi<=n and n>0 for (lo,hi),n in zip(bounds,ns)), 'Bad interval')
    result = {str(d):[] for d in DELTAS}
    for i,j in combinations(range(0,len(ns),2),2):
        x,y=ns[i],ns[j]
        a,b=ns[i+1],ns[j+1]
        (li,ui),(lj,uj)=bounds[i],bounds[j]
        (ci,di),(cj,dj)=bounds[i+1],bounds[j+1]
        p,q=100*(li*y-uj*x),100*(ci*b-dj*a)
        r,s=100*(lj*x-ui*y),100*(cj*a-di*b)
        for d in DELTAS:
            z,w=d*x*y,d*a*b
            result[str(d)].append('+' if p>z and q>w else '-' if r>z and s>w else '0')
    return {d:''.join(chars) for d,chars in result.items()}


def calls_for_block(ns, boxes):
    by_sign={sign:strict_calls(ns,boxes[sign]) for sign in SIGNS}
    return {str(d):{s:by_sign[s][str(d)] for s in SIGNS} for d in DELTAS}
