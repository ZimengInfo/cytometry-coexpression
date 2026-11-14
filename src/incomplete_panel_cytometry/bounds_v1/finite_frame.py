"""Finite-frame masking mode; no iid biological-cell assumption.

Each panel must be a uniform without-replacement sample from the SAME fixed
frame of N events. Disjoint random panel allocations are allowed. The target
is the phenotype frequency in the WHOLE frame, not a held-out complement.
This module does not justify combining physically different assay laws.
"""
from __future__ import annotations
import numpy as np
from scipy.stats import hypergeom
from incomplete_panel_cytometry.bounds_v1.panel_bounds import Panel


def hypergeom_count_limits(k,N,n,tail):
    """Invert inclusive equal-tail tests for integer population success counts.

    SciPy's argument order is hypergeom(k, M=frame N, n=success K, N=draw n).
    This is tail inversion, NOT hypergeom.interval (which treats K as known).
    """
    x=np.asarray(k)
    if x.dtype.kind not in 'iu' or x.ndim!=1 or (x<0).any():
        raise ValueError('Nonnegative integer observations required')
    if type(N) is not int or type(n) is not int or not 0<n<=N<=2**52 or (x>n).any():
        raise ValueError('Require 0<n<=N<=2**52, counts<=n')
    if not 0<tail<.5:raise ValueError('Tail error must lie in (0,0.5)')
    x=x.astype(np.int64)
    left=x.copy();right=N-n+x
    # SF increases with K. Find smallest accepted K.
    while np.any(left<right):
        mid=(left+right)//2
        passed=hypergeom.sf(x-1,N,mid,n)>=tail
        right=np.where(passed,mid,right)
        left=np.where(passed,left,mid+1)
    lo=left.copy()
    left=x.copy();right=N-n+x
    # CDF decreases with K. Find largest accepted K.
    while np.any(left<right):
        mid=(left+right+1)//2
        passed=hypergeom.cdf(x,N,mid,n)>=tail
        left=np.where(passed,mid,left)
        right=np.where(passed,right,mid-1)
    hi=left.copy()
    if (lo>hi).any():raise ArithmeticError('Empty inverted cell interval')
    return lo,hi


def finite_frame_panels(scopes,counts,frame_size,alpha=.05):
    if len(scopes)!=len(counts) or not scopes or not 0<alpha<1:
        raise ValueError('Matching nonempty lists and 0<alpha<1 required')
    if type(frame_size) is not int or not 0<frame_size<=2**52:raise ValueError('Invalid N')
    n=[];converted=[]
    for scope,c in zip(scopes,counts):
        c=np.asarray(c)
        if c.dtype.kind not in 'iu' or c.ndim!=1 or len(c)!=1<<len(scope) or (c<0).any():
            raise ValueError('Invalid complete-state count table')
        nj=sum(int(x) for x in c)
        if not 0<nj<=frame_size:raise ValueError('Invalid sample denominator')
        converted.append(c.astype(np.int64));n.append(nj)
    m=sum(len(x) for x in converted);tail=alpha/(2*m);panels=[];limits=[]
    for j,(scope,c,nj) in enumerate(zip(scopes,converted,n)):
        lo,hi=hypergeom_count_limits(c,frame_size,nj,tail)
        panels.append(Panel(tuple(scope),lo/frame_size,hi/frame_size,f'frame_tube_{j}'))
        limits.append({'scope':list(scope),'n':nj,'count_lower':lo.tolist(),'count_upper':hi.tolist()})
    return panels,{'mode':'uniform_without_replacement_fixed_frame','frame_size':frame_size,
                   'target':'whole_frame_frequency','alpha':alpha,'cell_constraints':m,
                   'continuous_relaxation':True,'limits':limits}
