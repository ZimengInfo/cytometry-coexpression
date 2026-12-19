"""Exploratory review of fixed-gate, finite event counts. Python 3.9+, standard library.

    python review_checks.py path/to/input_counts.csv NEW_OUTPUT_DIRECTORY

Run separately for FORT, R1_train, R1_validation, R1_test and R2, without
pooling groups or visits. Reads the count runner's 12-rows-per-donor file.
The script never writes donor IDs, event data, original paths or pair-level
outputs. All results are exploratory, including runs on R2. No input is modified.

Output
* gaps.csv: target, reporting precision and delta. "Measured" is the count
  of direction-concordant pairs with both measured absolute gaps > delta.
  "Sign_among_measured" asks the retrospective question in manuscript Fig. 2.
  "Guaranteed" counts pairs whose available summaries guarantee the same
  strict gap > delta on both instruments, testing both directions. The
  denominator available before inspecting hidden joint counts is ALL pairs.
  "Jackknife_SE_pp" is the delete-one-donor SE of guaranteed/all in points.
* transfer.csv: decisions made using only one instrument. The other instrument
  serves as a held-out measurement. Decisions include all pairs, with no
  concordance filter. Agreement on direction and on effect size are separate.
  The jackknife SE is for the fraction of all pairs with a source claim and a
  target measurement agreeing beyond delta. It is not an SE for precision.
* predictor.csv: independence product predictions, partitioned into exact
  forced orders and additional, assumption-dependent orders at delta zero.
  Additional claims opposing both measurements are distinct from claims
  on pairs where the two measurements disagree or tie.

Delta = 0, 1, 2, 5 percentage points is an illustrative grid, not a clinical
threshold. The rounded scenarios simulate half-up reporting of each percentage,
propagate a closed half-unit interval (clipped to 0..100%) and deliberately
withhold N. These are conservative continuous bounds, including rounding ties.
The two margins must refer to exactly the same gated events within a record.
No inference about patient outcomes, independent aliquots, or new centers.
"""
import argparse
import csv
from fractions import Fraction as F
from itertools import combinations
from math import sqrt
from pathlib import Path

INST = ('navios', 'lx')
TARGETS = [(p,a,b) for p in ('CD8','CD4')
           for a,b in [('CD27','CD28'),('CD57','CD27'),('CD57','PD1')]]
DELTAS = (0,1,2,5)
MODES = (('exact',None), ('nearest_0.1_pp',1000), ('nearest_1_pp',100))
FIELDS = 'donor specimen instrument parent marker_A marker_B CD3_count parent_count pp pn np nn'.split()

def check(ok, reason):
    if not ok:
        raise ValueError(reason)

def read_counts(path):
    data, specimens, sizes = {}, {}, {}
    with path.open(encoding='utf-8-sig', newline='') as f:
        r = csv.DictReader(f)
        check(r.fieldnames and len(set(r.fieldnames)) == len(r.fieldnames)
              and set(FIELDS) <= set(r.fieldnames), 'Invalid headers')
        for row in r:
            donor, sample, inst, p, a, b = (row[c].strip() for c in FIELDS[:6])
            key = (donor,inst,p,a,b)
            cd3,n,q,u,v,h = (int(row[c]) for c in FIELDS[6:])
            check(donor and sample and inst in INST and (p,a,b) in TARGETS,
                  'Missing or unexpected key')
            check(n>0 and min(q,u,v,h)>=0 and q+u+v+h==n and cd3>=n,
                  'Invalid quadrant totals or denominator')
            check(specimens.setdefault(donor,sample)==sample and key not in data,
                  'Duplicate data or multiple visits. Run a first-visit group separately.')
            check(sizes.setdefault((donor,inst,p),n)==n and
                  sizes.setdefault((donor,inst,'CD3'),cd3)==cd3, 'Different parent totals')
            data[key] = (F(q+u,n), F(q+v,n), F(q,n))
    check(len(specimens)>=3 and len(set(specimens.values()))==len(specimens)
          and len(data)==12*len(specimens), 'Incomplete paired records or ambiguous specimens')
    return data, sorted(specimens)

def observed(x,scale):
    if scale is None:
        return x,x
    rounded = int(x*scale+F(1,2))
    return max(0,F(2*rounded-1,2*scale)), min(1,F(2*rounded+1,2*scale))

def bounds(a,b,scale):
    la,ua = observed(a,scale)
    lb,ub = observed(b,scale)
    return max(0,la+lb-1),min(ua,ub)

def sign(x):
    return int(x>0)-int(x<0)

def common(a,b):
    return a if a==b else 0

def decision(i,j,delta):
    return int(i[0]-j[1]>delta)-int(j[0]-i[1]>delta)

def pct(x,n):
    return round(100*x/n,6) if n else ''

def jackknife(n,events):
    incidence=[0]*n
    for i,j in events:
        incidence[i]+=1
        incidence[j]+=1
    leave=[100*(len(events)-k)/((n-1)*(n-2)//2) for k in incidence]
    mean=sum(leave)/n
    return round(sqrt((n-1)/n*sum((x-mean)**2 for x in leave)),6)

def audit(data,donors):
    gaps,transfer,predictors=[],[],[]
    n=len(donors)
    pairs=list(combinations(range(n),2))
    m=len(pairs)
    for ep in TARGETS:
        named=dict(zip(['parent','marker_A','marker_B'],ep))
        base=dict(**named,donors=n,all_pairs=m)
        rec=[[data[(d,k,*ep)] for k in INST] for d in donors]
        truth={(i,j):tuple(rec[i][k][2]-rec[j][k][2] for k in range(2))
               for i,j in pairs}
        for mode,scale in MODES:
            # Generate a decision from the available marginal frequencies only.
            limits=[[bounds(a,b,scale) for a,b,_ in row] for row in rec]
            for pp in DELTAS:
                delta=F(pp,100)
                row=dict(**base,precision=mode,delta_pp=pp)
                flags={(i,j):tuple(decision(limits[i][k],limits[j][k],delta)
                                   for k in range(2)) for i,j in pairs}
                if pp==0:
                    direction=flags
                measured={x for x in pairs if common(*map(sign,truth[x])) and
                          min(map(abs,truth[x]))>delta}
                guaranteed={x for x in pairs if common(*flags[x])}
                check(guaranteed<=measured and all(common(*flags[x])==
                      common(*map(sign,truth[x])) for x in guaranteed),
                      'Observed values violate an exact certificate')
                gaps.append(dict(**row,measured=len(measured),
                     sign_among_measured=sum(bool(common(*direction[x])) for x in measured),
                     guaranteed=len(guaranteed),unresolved=m-len(guaranteed),
                     guaranteed_of_all_pct=pct(len(guaranteed),m),
                     guaranteed_of_measured_pct=pct(len(guaranteed),len(measured)),
                     jackknife_SE_pp=jackknife(n,guaranteed)))
                for k in range(2):
                    selected={x:flags[x][k]*truth[x][1-k] for x in pairs if flags[x][k]}
                    success={x for x in selected if selected[x]>delta}
                    transfer.append(dict(**row,source=INST[k],other=INST[1-k],
                      claimed=len(selected),abstained=m-len(selected),
                      same_direction_above_delta=len(success),
                      same_direction_at_most_delta=sum(0<v<=delta for v in selected.values()),
                      tied=sum(v==0 for v in selected.values()),
                      opposite=sum(v<0 for v in selected.values()),
                      success_of_claims_pct=pct(len(success),len(selected)),
                      success_of_all_pct=pct(len(success),m),
                      jackknife_SE_pp=jackknife(n,success)))
                if scale is None and pp==0:
                    audit=dict(forced=len(guaranteed),extra_matches=0,extra_opposes=0,
                               extra_instrument_disagreement=0,extra_tie=0,no_joint_prediction=0)
                    for x in pairs:
                        i,j=x
                        pred=common(*(sign(rec[i][k][0]*rec[i][k][1]-
                                          rec[j][k][0]*rec[j][k][1]) for k in range(2)))
                        if x in guaranteed:
                            check(pred==common(*flags[x]),'Product outside feasible limits')
                            continue
                        a,b=map(sign,truth[x])
                        if not pred: category='no_joint_prediction'
                        elif not a or not b: category='extra_tie'
                        elif a!=b: category='extra_instrument_disagreement'
                        elif pred==a: category='extra_matches'
                        else: category='extra_opposes'
                        audit[category]+=1
                    check(sum(audit.values())==m,'Predictor accounting error')
                    predictors.append(dict(**base,**audit))
    return {'gaps.csv':gaps,'transfer.csv':transfer,'predictor.csv':predictors}

def main():
    p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('counts',type=Path)
    p.add_argument('out',type=Path)
    args=p.parse_args()
    if args.out.exists():
        p.error('Output path must be new.')
    rows=audit(*read_counts(args.counts))
    args.out.mkdir(parents=True,exist_ok=False)
    for name,table in rows.items():
        with (args.out/name).open('x',newline='',encoding='utf-8') as f:
            writer=csv.DictWriter(f,fieldnames=list(table[0]))
            writer.writeheader()
            writer.writerows(table)
        print(name,len(table),'aggregate rows')
if __name__=='__main__':
    main()
