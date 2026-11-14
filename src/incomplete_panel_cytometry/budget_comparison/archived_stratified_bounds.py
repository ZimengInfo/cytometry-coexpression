"""Finite-frame stratified conjunction bounds.

A source-trained partition is a function only of measured backbone covariates.
The guarantee is conditional on that partition and on the entire fixed target
frame. Source labels affect stratification, NOT the target association constraints.
Every interval refers to the WHOLE frame under uniform random marker masking.
"""
from __future__ import annotations
import numpy as np
from scipy.stats import hypergeom
from scipy.optimize import linprog
from scipy.sparse import csr_matrix


def count_limits(k, population, draws, tail):
    """Vectorized inclusive equal-tail inversion; arrays can have unequal N/n."""
    arrays=[np.asarray(v) for v in (k,population,draws)]
    if any(a.dtype.kind not in 'iu' for a in arrays):
        raise ValueError('Integer counts required')
    k,N,n=np.broadcast_arrays(*arrays)
    if not (0 < tail < .5) or np.any(N<0) or np.any(n<0) or np.any(n>N) or np.any(k<0) or np.any(k>n):
        raise ValueError('Invalid count, population, sample, or tail')
    k=k.astype(np.int64);N=N.astype(np.int64);n=n.astype(np.int64)
    lo=np.zeros_like(k);hi=N.copy()
    use=n>0
    x=k[use];nn=n[use];NN=N[use]
    a=x.copy();b=NN-nn+x
    while np.any(a<b):
        mid=(a+b)//2
        passed=hypergeom.sf(x-1,NN,mid,nn)>=tail
        b=np.where(passed,mid,b);a=np.where(passed,a,mid+1)
    lo[use]=a
    a=x.copy();b=NN-nn+x
    while np.any(a<b):
        mid=(a+b+1)//2
        passed=hypergeom.cdf(x,NN,mid,nn)>=tail
        a=np.where(passed,mid,a);b=np.where(passed,b,mid-1)
    hi[use]=a
    if np.any(lo>hi):raise ArithmeticError('Numerically empty count interval')
    return lo,hi


def validate_partition(g):
    g=np.asarray(g)
    if g.ndim!=1 or g.dtype.kind not in 'iu' or len(g)==0 or (g<0).any():
        raise ValueError('Nonempty nonnegative integer partition required')
    _,g=np.unique(g,return_inverse=True)
    return g


def observation_constraints(partitions,u_indices,v_indices,u_observed,v_observed,alpha=.05):
    """Observed label arrays contain ONLY indices exposed in their own panel."""
    if not 0<alpha<1:raise ValueError('Invalid alpha')
    gs=[validate_partition(g) for g in partitions]
    N=len(gs[0])
    if any(len(g)!=N for g in gs):raise ValueError('Partition frame mismatch')
    iu=np.asarray(u_indices);iv=np.asarray(v_indices)
    for ix,obs in ((iu,u_observed),(iv,v_observed)):
        if ix.ndim!=1 or ix.dtype.kind not in 'iu' or len(np.unique(ix))!=len(ix) or (ix<0).any() or (ix>=N).any():
            raise ValueError('Bad exposed identities')
        y=np.asarray(obs)
        if y.shape!=ix.shape or not np.isin(y,[0,1]).all():raise ValueError('Bad observed labels')
    if len(np.intersect1d(iu,iv)):raise ValueError('This implementation requires disjoint panels')
    M=2*sum(int(g.max())+1 for g in gs)
    tail=alpha/(2*M)
    rows=[];point=[]
    for pid,g in enumerate(gs):
        G=int(g.max())+1;ng=np.bincount(g,minlength=G)
        nu=np.bincount(g[iu],minlength=G);nv=np.bincount(g[iv],minlength=G)
        ku=np.bincount(g[iu],weights=u_observed,minlength=G).astype(np.int64)
        kv=np.bincount(g[iv],weights=v_observed,minlength=G).astype(np.int64)
        L,H=count_limits(np.r_[ku,kv],np.r_[ng,ng],np.r_[nu,nv],tail)
        for j in range(G):
            rows.append(dict(partition=pid,cell=j,N=int(ng[j]),nU=int(nu[j]),nV=int(nv[j]),kU=int(ku[j]),kV=int(kv[j]),
                             lU=int(L[j]),hU=int(H[j]),lV=int(L[G+j]),hV=int(H[G+j])))
        point.append(dict(N=ng,nU=nu,nV=nv,kU=ku,kV=kv))
    return rows,point,dict(alpha=alpha,scalar_intervals=M,tail=tail)


def closed_bound(rows,N):
    """Exact bound on a rectangular interval region within one partition."""
    lower=sum(max(0,r['lU']+r['lV']-r['N']) for r in rows)/N
    upper=sum(min(r['hU'],r['hV']) for r in rows)/N
    return float(lower),float(upper)


def compatible_bounds(partitions,rows,through=None):
    """4-state LP on the common refinement. No conditional independence imposed."""
    gs=[validate_partition(g) for g in partitions];N=len(gs[0])
    atoms,inverse=np.unique(np.column_stack(gs),axis=0,return_inverse=True)
    na=np.bincount(inverse,minlength=len(atoms));J=len(atoms);dim=4*J
    E=np.zeros((J,dim))
    for j in range(J):E[j,4*j:4*j+4]=1
    B=[];h=[]
    for r in rows:
        if through is not None and r['partition']>through:continue
        aa=np.flatnonzero(atoms[:,r['partition']]==r['cell'])
        for marker,cols in [('U',[2,3]),('V',[1,3])]:
            row=np.zeros(dim)
            row[(4*aa[:,None]+np.asarray(cols)).ravel()]=1
            B.extend([row,-row]);h.extend([r['h'+marker]/N,-r['l'+marker]/N])
    c=np.zeros(dim);c[3::4]=1
    kw=dict(A_ub=csr_matrix(np.asarray(B)),b_ub=np.asarray(h),A_eq=csr_matrix(E),b_eq=na/N,
            bounds=(0,None),method='highs',options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
    a=linprog(c,**kw);b=linprog(-c,**kw)
    if a.status==2 or b.status==2:return dict(status='infeasible',lower=None,upper=None)
    if not a.success or not b.success:return dict(status='solver_failure',lower=None,upper=None,message=(a.message,b.message))
    residual=max(np.max(np.abs(E@x-na/N)) for x in [a.x,b.x])
    if B:residual=max(residual,max(float(np.max(kw['A_ub']@x-kw['b_ub'])) for x in [a.x,b.x]))
    return dict(status='ok',lower=float(a.fun),upper=float(-b.fun),width=float(-b.fun-a.fun),n_variables=dim,n_atoms=J,max_residual=residual)


def project_odds(a,b,odds):
    """Binary marginal projection, vectorized scalar bisection (classical)."""
    a,b,o=np.broadcast_arrays(np.asarray(a,float),np.asarray(b,float),np.asarray(odds,float))
    if not (np.isfinite(a).all() and np.isfinite(b).all() and np.isfinite(o).all()):raise ValueError('Nonfinite input')
    if np.any((a<=0)|(a>=1)|(b<=0)|(b>=1)|(o<=0)):raise ValueError('Positive interior input required')
    left=np.maximum(0,a+b-1);right=np.minimum(a,b)
    for _ in range(70):
        t=(left+right)/2
        value=t*(1-a-b+t)-o*(a-t)*(b-t)
        right=np.where(value>0,t,right);left=np.where(value>0,left,t)
    return (left+right)/2
