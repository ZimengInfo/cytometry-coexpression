"""Evaluator-only post-hoc scores, deliberately separate from the label-free readout."""
import numpy as np


def binary_scores(y,p,groups):
    y=np.asarray(y);p=np.asarray(p);groups=np.asarray(groups)
    if y.dtype.kind not in 'fiu' or p.dtype.kind not in 'fiu' or groups.dtype.kind not in 'iu':raise ValueError('Numeric binary outcomes/probabilities and integer strata required')
    if y.ndim!=1 or not len(y) or y.shape!=p.shape or groups.shape!=y.shape:raise ValueError('Scoring frame mismatch')
    if not np.isfinite(p).all() or not np.isfinite(y).all() or np.any((p<0)|(p>1)) or not np.isin(y,[0,1]).all() or not np.isin(groups,[0,1,2,3]).all():raise ValueError('Invalid diagnostic input')
    y=y.astype(np.float64);p=p.astype(np.float64);pc=np.clip(p,1e-6,1-1e-6)
    estimate=float(p.mean());observed=float(y.mean())
    weighted=sum(float(np.mean(groups==i))*100*abs(float(np.mean(p[groups==i]-y[groups==i]))) for i in range(4) if np.any(groups==i))
    return dict(estimate=estimate,observed=observed,signed_error_pp=100*(estimate-observed),abs_error_pp=100*abs(estimate-observed),
                brier=float(np.mean((p-y)**2)),logloss_bits=float(-np.mean(y*np.log2(pc)+(1-y)*np.log2(1-pc))),weighted_subgroup_error_pp=weighted)
