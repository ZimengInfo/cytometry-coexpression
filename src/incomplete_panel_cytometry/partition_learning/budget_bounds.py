"""Own-family confidence allocation, with no partition/outcome selection.

Only the error allocation changes relative to the archived count construction.
Inputs are observed marginal counts and known backbone-stratum frame sizes.
No joint target count, unexposed label, or truth is accepted by the inference API.
"""
from __future__ import annotations
from fractions import Fraction
import math
from numbers import Integral
from typing import Iterable
import numpy as np
from incomplete_panel_cytometry.partition_learning.archived_stratified_bounds import count_limits

FIELDS=('partition','cell','N','nU','nV','kU','kV')

def own_budget_bounds(observed_rows: Iterable[dict], frame_n: int, alpha: float=.05):
    rows=[{k:r[k] for k in FIELDS} for r in observed_rows]
    if not rows or not math.isfinite(alpha) or not 0 < alpha < 1:
        raise ValueError('Nonempty partition and finite alpha in (0,1) required')
    if not isinstance(frame_n,Integral) or isinstance(frame_n,bool) or frame_n<=0:
        raise ValueError('Positive integer frame size required')
    for r in rows:
        if any(not isinstance(r[k],Integral) or isinstance(r[k],bool) for k in FIELDS):
            raise ValueError('Integer identities/counts required')
        if r['partition']<0 or r['cell']<0 or r['N']<=0:
            raise ValueError('Nonnegative identities; nonempty strata required')
        if not(0<=r['kU']<=r['nU']<=r['N'] and 0<=r['kV']<=r['nV']<=r['N']):
            raise ValueError('Count range error')
        if r['nU']+r['nV']>r['N']:
            raise ValueError('Disjoint-panel exposure counts exceed stratum size')
    if len({r['partition'] for r in rows})!=1 or len({r['cell'] for r in rows})!=len(rows):
        raise ValueError('One partition with unique strata required')
    if sum(r['N'] for r in rows)!=frame_n:
        raise ValueError('Strata must exhaust declared frame')
    G=len(rows); M=2*G; tail=alpha/(2*M)
    Ns=np.asarray([r['N'] for r in rows],dtype=np.int64)
    ku=np.asarray([r['kU'] for r in rows],dtype=np.int64)
    kv=np.asarray([r['kV'] for r in rows],dtype=np.int64)
    nu=np.asarray([r['nU'] for r in rows],dtype=np.int64)
    nv=np.asarray([r['nV'] for r in rows],dtype=np.int64)
    L,H=count_limits(np.r_[ku,kv],np.r_[Ns,Ns],np.r_[nu,nv],tail)
    limits=[]
    for j,r in enumerate(rows):
        limits.append(dict(r,lU=int(L[j]),hU=int(H[j]),lV=int(L[G+j]),hV=int(H[G+j])))
    lo=sum(max(0,r['lU']+r['lV']-r['N']) for r in limits)
    hi=sum(min(r['hU'],r['hV']) for r in limits)
    if not 0<=lo<=hi<=frame_n:raise ArithmeticError('Invalid interval')
    # Integer numerators retain exact frequency endpoints for checks/reporting.
    result={'lower':lo/frame_n,'upper':hi/frame_n,'width':(hi-lo)/frame_n,
            'lower_count':lo,'upper_count':hi,'frame_n':int(frame_n),
            'groups':G,'scalar_intervals':M,'tail':tail,'alpha':alpha,'status':'ok'}
    return result,limits

def exact_frechet(limits,frame_n):
    """An independent, rational summary of already supplied count intervals."""
    lo=Fraction(0);hi=Fraction(0)
    for r in limits:
        lo+=max(Fraction(0),Fraction(r['lU']+r['lV']-r['N'],frame_n))
        hi+=min(Fraction(r['hU'],frame_n),Fraction(r['hV'],frame_n))
    return lo,hi
