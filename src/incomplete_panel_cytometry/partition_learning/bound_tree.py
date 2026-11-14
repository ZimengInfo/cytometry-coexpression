"""Source-only axis-aligned partitions for binary-conjunction bounds.

No target observations are accepted by the fitting API. Objectives govern source
partition design only; target intervals are computed separately from observed
counts with their own fixed-family uncertainty allocation.
"""
from __future__ import annotations
from dataclasses import dataclass, asdict
from typing import Any
import numpy as np
from incomplete_panel_cytometry.partition_learning.archived_stratified_bounds import count_limits

OBJECTIVES = ('entropy', 'identification_width', 'nominal_count_width')

@dataclass(frozen=True)
class Settings:
    max_depth: int = 2
    min_source_leaf: int = 500
    grid_denominator: int = 128
    nominal_frame: int = 10000
    exposure_fraction: float = .4
    alpha: float = .05
    leaf_budget: int = 4
    tie_atol: float = 1e-12

    def validate(self):
        for key in ('max_depth','min_source_leaf','grid_denominator','nominal_frame','leaf_budget'):
            value=getattr(self,key)
            if not isinstance(value,int) or isinstance(value,bool) or value<1:
                raise ValueError(f'{key} must be a positive integer')
        if self.grid_denominator<2 or not 0<self.exposure_fraction<=.5 or not 0<self.alpha<1:
            raise ValueError('Invalid design settings')
        if self.leaf_budget<2**self.max_depth or not np.isfinite(self.tie_atol) or self.tie_atol<0:
            raise ValueError('Leaf confidence budget must cover maximum tree size')


def validate_xy(X, Y):
    x=np.asarray(X); y=np.asarray(Y)
    if x.ndim!=2 or not x.shape[0] or not x.shape[1] or x.dtype.kind not in 'iuf':
        raise ValueError('Nonempty finite real source feature matrix required')
    if not np.isfinite(x).all(): raise ValueError('Nonfinite source features')
    if y.shape!=(len(x),2) or y.dtype.kind not in 'biuf' or not np.isfinite(y).all() or not np.isin(y,[0,1]).all():
        raise ValueError('Source outcomes must be an N by 2 binary array')
    return np.asarray(x,dtype=np.float64),np.asarray(y,dtype=np.int8)


def objective_cost(counts: np.ndarray, source_n: int, objective: str, settings: Settings) -> np.ndarray:
    """Return source-weighted cost per cell; counts have state order 00,01,10,11.

    The nominal score evaluates rounded expected counts, not a Monte Carlo
    expectation of interval width. It is a design proxy, not target inference.
    """
    c=np.asarray(counts)
    if c.ndim==1:c=c[None,:]
    if c.ndim!=2 or c.shape[1]!=4 or c.dtype.kind not in 'iu' or (c<0).any():
        raise ValueError('Four nonnegative integer state counts required')
    if not isinstance(source_n,(int,np.integer)) or isinstance(source_n,(bool,np.bool_)) or source_n<=0:
        raise ValueError('Positive source sample count required')
    n=c.sum(1)
    if (n<=0).any() or (n>source_n).any():raise ValueError('Invalid cell totals')
    a=c[:,2]+c[:,3]; b=c[:,1]+c[:,3]; w=n/source_n
    if objective=='identification_width':
        return np.minimum.reduce([a,b,n-a,n-b])/source_n
    if objective=='entropy':
        prob=c/n[:,None]
        logp=np.zeros_like(prob,dtype=float)
        np.log2(prob,out=logp,where=prob>0)
        return -w*np.sum(prob*logp,axis=1)
    if objective!='nominal_count_width':raise ValueError('Unknown objective')
    N=np.maximum(1,np.floor(settings.nominal_frame*w+.5)).astype(np.int64)
    draw=np.floor(settings.exposure_fraction*N).astype(np.int64)
    ka=np.floor(draw*(a/n)+.5).astype(np.int64)
    kb=np.floor(draw*(b/n)+.5).astype(np.int64)
    tail=settings.alpha/(4*settings.leaf_budget)
    # Deduplicate identical count problems; this is caching, not approximation.
    problems=np.column_stack([np.r_[ka,kb],np.r_[N,N],np.r_[draw,draw]])
    unique,idx=np.unique(problems,axis=0,return_inverse=True)
    lo,hi=count_limits(unique[:,0],unique[:,1],unique[:,2],tail)
    L=lo[idx];H=hi[idx];G=len(n)
    lower=np.maximum(0,L[:G]+L[G:]-N)
    upper=np.minimum(H[:G],H[G:])
    return w*(upper-lower)/N


def fit_partition(reference_X, reference_Y, objective: str, settings: Settings=Settings()):
    """Fit one deterministic depth-limited source-only partition.

    All feasible nodes are split to the capacity limit, including flat objectives.
    This deliberately fixes capacity across the three objective variants. Ties
    prefer balanced sample counts, then feature order and smaller threshold.
    The search is greedy on a declared empirical quantile grid, not globally optimal.
    """
    settings.validate()
    if objective not in OBJECTIVES:raise ValueError('Unknown objective')
    X,Y=validate_xy(reference_X,reference_Y);N,d=X.shape;labels=2*Y[:,0]+Y[:,1]
    nodes=[];audit=[]
    quantiles=np.arange(1,settings.grid_denominator)/settings.grid_denominator
    def build(ix,depth):
        node_id=len(nodes);counts=np.bincount(labels[ix],minlength=4).astype(np.int64)
        node={'id':node_id,'depth':depth,'n_source':len(ix),'state_counts':counts.tolist(),
              'feature':-1,'threshold':None,'left':-1,'right':-1,
              'source_objective_contribution':float(objective_cost(counts,N,objective,settings)[0])}
        nodes.append(node)
        if depth>=settings.max_depth or len(ix)<2*settings.min_source_leaf:return node_id
        features=[];thresholds=[];nl=[];leftcounts=[]
        for j in range(d):
            values=X[ix,j]
            if values.min()==values.max():continue
            cand=np.unique(np.quantile(values,quantiles,method='linear'))
            order=np.argsort(values,kind='stable');sv=values[order]
            pos=np.searchsorted(sv,cand,side='right')
            valid=(pos>=settings.min_source_leaf)&((len(ix)-pos)>=settings.min_source_leaf)
            cand=cand[valid];pos=pos[valid]
            if not len(pos):continue
            cum=np.zeros((len(ix)+1,4),dtype=np.int64)
            cum[1:]=np.cumsum(np.eye(4,dtype=np.int64)[labels[ix[order]]],axis=0)
            features.extend([j]*len(pos));thresholds.extend(cand.tolist());nl.extend(pos.tolist());leftcounts.extend(cum[pos].tolist())
        if not features:return node_id
        fc=np.asarray(features,dtype=int);th=np.asarray(thresholds);nleft=np.asarray(nl,dtype=int)
        lc=np.asarray(leftcounts,dtype=np.int64);rc=counts-lc
        costs=objective_cost(lc,N,objective,settings)+objective_cost(rc,N,objective,settings)
        if not np.isfinite(costs).all():raise FloatingPointError('Nonfinite split objective')
        low=float(costs.min());eligible=np.flatnonzero(costs<=low+settings.tie_atol)
        chosen=min(eligible,key=lambda i:(abs(2*int(nleft[i])-len(ix)),int(fc[i]),float(th[i])))
        for i in range(len(costs)):
            audit.append({'node':node_id,'depth':depth,'feature':int(fc[i]),'threshold':float(th[i]),
                          'left_n':int(nleft[i]),'right_n':int(len(ix)-nleft[i]),'objective':objective,
                          'weighted_child_cost':float(costs[i]),'selected':bool(i==chosen)})
        j=int(fc[chosen]);t=float(th[chosen]);take=X[ix,j]<=t
        node.update(feature=j,threshold=t,child_cost=float(costs[chosen]),n_candidates=len(costs),
                    local_gain=node['source_objective_contribution']-float(costs[chosen]))
        node['left']=build(ix[take],depth+1);node['right']=build(ix[~take],depth+1)
        return node_id
    build(np.arange(N),0)
    tree={'schema':'source_only_bound_tree_v1','objective':objective,'settings':asdict(settings),'n_source':N,
          'n_features':d,'nodes':nodes,'leaf_ids':[n['id'] for n in nodes if n['left']==-1],
          'fit_contract':'source features and two binary source outcomes only; no target labels, covariates, masks or scores'}
    return tree,audit


def apply_partition(tree:dict[str,Any], X):
    x=np.asarray(X)
    if x.ndim!=2 or x.dtype.kind not in 'iuf' or x.shape[1]!=tree['n_features'] or not np.isfinite(x).all():
        raise ValueError('Finite real feature matrix with fitted schema required')
    nodes=tree['nodes']; ids=np.zeros(len(x),dtype=np.int64)
    for _ in range(tree['settings']['max_depth']):
        for node in [n for n in nodes if n['left']!=-1]:
            # Route all applicable nodes of the current depth only.
            if node['depth']!=_:continue
            at=np.flatnonzero(ids==node['id'])
            left=x[at,node['feature']]<=node['threshold']
            ids[at]=np.where(left,node['left'],node['right'])
    if not np.isin(ids,tree['leaf_ids']).all():raise ArithmeticError('Unrouted event')
    return ids


def apply_archived_depth2(tree,X):
    x=np.asarray(X);ids=np.zeros(len(x),dtype=np.int64)
    l=np.asarray(tree['children_left']);r=np.asarray(tree['children_right'])
    f=np.asarray(tree['feature']);t=np.asarray(tree['threshold'])
    for _ in range(2):
        at=np.flatnonzero(l[ids]!=-1);old=ids[at]
        ids[at]=np.where(x[at,f[old]]<=t[old],l[old],r[old])
    return ids
