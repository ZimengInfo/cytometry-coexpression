"""Optional label-free readout. States are 00,01,10,11; no evaluator inputs."""
from __future__ import annotations
import numpy as np

ITERATIONS=80
MARGIN_ATOL=5e-14
LOG_ODDS_ATOL=1e-8


def _real(value,label):
    x=np.asarray(value)
    if x.dtype.kind not in 'fiu' or not np.isfinite(x).all():raise ValueError(label+' must be finite real numeric data')
    return x.astype(np.float64)


def project_table(reference,a,b):
    """Minimize KL(q||r) at supplied margins; preserve interior odds, not labels."""
    r=_real(reference,'reference');a=_real(a,'a');b=_real(b,'b')
    if r.ndim!=2 or r.shape[1]!=4 or not len(r) or a.shape!=(len(r),) or b.shape!=(len(r),):raise ValueError('Need Nx4 reference and two N-vectors')
    if np.any(r<=0) or np.any(abs(r.sum(axis=1)-1)>1e-12):raise ValueError('Reference must be strictly positive and normalized')
    if np.any((a<0)|(a>1)|(b<0)|(b>1)):raise ValueError('Margins must lie in [0,1]')
    # Only remove accepted floating-point row-sum roundoff; odds are unchanged.
    r=r/r.sum(axis=1,keepdims=True)
    ell=np.log(r[:,0])+np.log(r[:,3])-np.log(r[:,1])-np.log(r[:,2])
    flip_u=a>.5;flip_v=b>.5
    aa=np.where(flip_u,1-a,a);bb=np.where(flip_v,1-b,b)
    oriented_ell=np.where(flip_u^flip_v,-ell,ell)
    # Work with both margins<=1/2 to avoid subtracting large cells to obtain tiny ones.
    base=(.5-aa)+(.5-bb);active=(aa>0)&(bb>0)
    t=np.zeros(len(r));lo=np.zeros(int(active.sum()));hi=np.minimum(aa[active],bb[active])
    with np.errstate(divide='ignore',invalid='raise'):
        for _ in range(ITERATIONS):
            mid=lo+(hi-lo)*.5
            log_or=np.log(base[active]+mid)+np.log(mid)-np.log(aa[active]-mid)-np.log(bb[active]-mid)
            low=log_or<oriented_ell[active]
            lo=np.where(low,mid,lo);hi=np.where(low,hi,mid)
    t[active]=lo+(hi-lo)*.5
    oriented=np.column_stack([base+t,bb-t,aa-t,t])
    permutation=np.arange(4)[None,:]^(2*flip_u.astype(np.int64)+flip_v.astype(np.int64))[:,None]
    q=np.take_along_axis(oriented,permutation,axis=1)
    boundary=(a==0)|(a==1)|(b==0)|(b==1)
    if not np.isfinite(q).all() or np.any(q<0) or np.any(q[~boundary]<=0):raise FloatingPointError('Requested interior table is not representable as positive float64 cells')
    ra=q[:,2]+q[:,3]-a;rb=q[:,1]+q[:,3]-b;mass=q.sum(axis=1)-1
    corrected=np.full(len(r),np.nan)
    if (~boundary).any():
        qi=q[~boundary]
        corrected[~boundary]=np.log(qi[:,0])+np.log(qi[:,3])-np.log(qi[:,1])-np.log(qi[:,2])
    residual=corrected-ell
    if np.any(abs(ra)>MARGIN_ATOL) or np.any(abs(rb)>MARGIN_ATOL) or np.any(abs(mass)>MARGIN_ATOL) or np.any(abs(residual[~boundary])>LOG_ODDS_ATOL):
        raise FloatingPointError('Float64 projection residual exceeds declared numerical tolerance')
    return dict(table=q,joint_probability=q[:,3],reference_table=r,reference_log_odds=ell,corrected_log_odds=corrected,
                marginal_residual_u=ra,marginal_residual_v=rb,mass_residual=mass,log_odds_residual=residual,
                boundary_margins=boundary,odds_defined=~boundary,numerical_warning=np.zeros(len(r),dtype=bool))


def project_counts(counts,a,b):
    """Fixed +0.5 per count cell, once per requested draw mode; never fit smoothing."""
    counts=_real(counts,'counts')
    if counts.ndim!=2 or counts.shape[1]!=4 or not len(counts) or np.any(counts<0) or np.any(counts!=np.floor(counts)):
        raise ValueError('Need nonnegative integer-valued Nx4 draw counts')
    if np.any(counts>2**52-1):raise ValueError('Draw counts exceed the exact half-count float64 domain')
    total=counts.sum(axis=1)
    if not np.isfinite(total).all() or np.any(total<1) or np.any(total>2**52-1):raise ValueError('Require 1..2**52-1 actual draws per event')
    reference=(counts+.5)/(total[:,None]+2.)
    result=project_table(reference,a,b)
    result.update(draw_count=total.astype(np.int64),mc_zero_states=(counts==0).sum(axis=1),pseudocount_per_state=.5)
    return result


def binary_counts(paired_draws,cutoffs):
    """Count joint states of paired observation draws, preserving the sample index."""
    draws=_real(paired_draws,'paired_draws');cutoffs=_real(cutoffs,'cutoffs')
    if draws.ndim!=3 or draws.shape[0]<1 or draws.shape[1]!=2 or draws.shape[2]<1 or cutoffs.shape!=(2,):
        raise ValueError('Require Nx2xS paired draws and two fixed cutoffs')
    u=draws[:,0,:]>cutoffs[0];v=draws[:,1,:]>cutoffs[1]
    return np.stack([np.count_nonzero(~u&~v,axis=1),np.count_nonzero(~u&v,axis=1),
                     np.count_nonzero(u&~v,axis=1),np.count_nonzero(u&v,axis=1)],axis=1)
