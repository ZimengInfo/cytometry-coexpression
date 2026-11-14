"""Reference panel-count bounds; classical junction-tree LP + simultaneous CP limits.

This is a research prototype, not clinical software. A binary predicate is fixed
before sampling and has the SAME meaning in every supplied panel. Panels must
sample one specimen/parent law. Do not merge different patients or assay-defined
laws. No conditional-independence model is imposed on the unknown distribution.
"""
from __future__ import annotations
from dataclasses import dataclass
from itertools import combinations, product
from time import perf_counter
from typing import Sequence
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
from scipy.stats import beta


@dataclass(frozen=True)
class Panel:
    scope: tuple[int, ...]
    lower: np.ndarray
    upper: np.ndarray
    name: str = ""

    def __post_init__(self):
        scope = tuple(self.scope)
        if not scope or tuple(sorted(set(scope))) != scope or any(type(v) is not int or v < 0 for v in scope):
            raise ValueError("Scope must contain sorted distinct nonnegative Python integers")
        k = 1 << len(scope)
        for key in ("lower", "upper"):
            raw = np.asarray(getattr(self, key))
            if raw.dtype.kind not in "fiu" or raw.ndim != 1 or len(raw) != k:
                raise ValueError(f"{key} must be a real numeric vector of length 2**len(scope)")
            a = raw.astype(float, copy=True)
            if not np.isfinite(a).all() or (a < 0).any() or (a > 1).any():
                raise ValueError("Limits must be finite probabilities")
            a.setflags(write=False)
            object.__setattr__(self, key, a)
        object.__setattr__(self, "scope", scope)
        if (self.lower > self.upper).any():
            raise ValueError("Lower limit exceeds upper limit")
        # Inconsistent normalization is returned by the LP as infeasible, not repaired.

    @classmethod
    def exact(cls, scope, probabilities, name=""):
        p = np.asarray(probabilities, dtype=float)
        return cls(tuple(scope), p, p, name)


def simultaneous_count_panels(scopes, counts, alpha=0.05):
    """Equal-allocation Bonferroni + two-sided Clopper-Pearson per panel state.

    Cell counts have binomial marginals within each fixed-size tube. Their
    dependence within/across tubes does not invalidate the union bound.
    n=0 is not assigned a pseudo-count: omit an unobserved panel explicitly.
    """
    if not 0 < alpha < 1 or len(scopes) != len(counts) or not scopes:
        raise ValueError("Require matching nonempty scope/count lists and 0<alpha<1")
    converted = []
    for scope, values in zip(scopes, counts):
        x = np.asarray(values)
        if x.dtype.kind not in "iu" or x.ndim != 1 or len(x) != 1 << len(scope) or (x < 0).any():
            raise ValueError("Counts must be nonnegative integer vectors with complete states")
        n = sum(int(v) for v in x)
        if not 0 < n <= 2**52:
            raise ValueError("Positive panel denominator <=2**52 required")
        converted.append((np.asarray(x, dtype=np.int64), n))
    m = sum(len(x) for x, n in converted)
    tail = alpha / (2*m)
    panels = []
    for i, (scope, (x, n)) in enumerate(zip(scopes, converted)):
        lo = np.zeros(len(x)); hi = np.ones(len(x))
        use = x > 0
        lo[use] = beta.ppf(tail, x[use], n-x[use]+1)
        use = x < n
        hi[use] = beta.isf(tail, x[use]+1, n-x[use])
        panels.append(Panel(tuple(scope), lo, hi, f"tube_{i}"))
    return panels, {"alpha": alpha, "cell_constraints": m,
                    "per_cell_noncoverage": alpha/m,
                    "method": "Bonferroni_Clopper_Pearson"}


def states(scope):
    k = len(scope)
    return ((np.arange(1 << k, dtype=np.uint64)[:, None]
             >> np.arange(k-1, -1, -1, dtype=np.uint64)) & 1).astype(np.int8)


def index_on(bag, sub, st=None):
    if not set(sub) <= set(bag):
        raise ValueError("Scope is not contained in bag")
    if st is None:
        st = states(bag)
    if not sub:
        return np.zeros(len(st), dtype=np.int64)
    return st[:, [bag.index(v) for v in sub]].astype(np.int64) @ (1 << np.arange(len(sub)-1, -1, -1))


def marginal(full_probabilities, d, scope):
    p = np.asarray(full_probabilities, dtype=float)
    if p.shape != (1 << d,):
        raise ValueError("Full joint size mismatch")
    return np.bincount(index_on(tuple(range(d)), tuple(scope)), weights=p, minlength=1 << len(scope))


def junction_tree(scopes, query_scope, max_bag=18):
    """Deterministic min-fill triangulation; exact, NOT minimum treewidth.

    Include the QUERY clique as well as measured-panel cliques. Omitting it
    can erroneously force a particular coupling or lose query information.
    """
    all_scopes = [tuple(s) for s in scopes] + [tuple(query_scope)]
    active = sorted(set().union(*(set(s) for s in all_scopes)))
    adj = {v: set() for v in active}
    for scope in all_scopes:
        for u,v in combinations(scope,2):
            adj[u].add(v); adj[v].add(u)
    bags=[]
    while adj:
        def key(v):
            neigh=sorted(adj[v])
            fill=sum(w not in adj[u] for u,w in combinations(neigh,2))
            return fill,len(neigh),v
        v=min(adj,key=key)
        neigh=sorted(adj[v])
        bag=tuple(sorted([v]+neigh))
        if len(bag)>max_bag:
            raise MemoryError(f"Compiled bag size {len(bag)} exceeds declared limit {max_bag}")
        bags.append(bag)
        for u,w in combinations(neigh,2):
            adj[u].add(w);adj[w].add(u)
        for u in neigh:adj[u].remove(v)
        del adj[v]
    unique=sorted(set(bags))
    bags=[b for b in unique if not any(set(b)<set(c) for c in unique)]
    candidates=sorted((-len(set(bags[i])&set(bags[j])),i,j)
                      for i in range(len(bags)) for j in range(i+1,len(bags)))
    parent=list(range(len(bags)))
    def root(i):
        while parent[i]!=i:
            parent[i]=parent[parent[i]];i=parent[i]
        return i
    edges=[]
    for weight,i,j in candidates:
        ri,rj=root(i),root(j)
        if ri!=rj:
            parent[ri]=rj
            edges.append((i,j,tuple(sorted(set(bags[i])&set(bags[j])))))
    # Validate the running-intersection property, including disconnected inputs.
    for v in active:
        nodes={i for i,b in enumerate(bags) if v in b}
        seen={next(iter(nodes))}
        while True:
            extra=set()
            for i,j,s in edges:
                if i in seen and j in nodes:extra.add(j)
                if j in seen and i in nodes:extra.add(i)
            if extra<=seen:break
            seen|=extra
        if seen!=nodes:raise RuntimeError("Invalid running-intersection tree")
    return bags,edges


class LP:
    def __init__(self,n):
        self.n=n;self.er=[];self.ec=[];self.ev=[];self.eb=[]
        self.ur=[];self.uc=[];self.uv=[];self.ub=[]
    def eq(self,cols,vals,rhs):
        i=len(self.eb);self.er.extend([i]*len(cols));self.ec.extend(cols);self.ev.extend(vals);self.eb.append(rhs)
    def le(self,cols,vals,rhs):
        i=len(self.ub);self.ur.extend([i]*len(cols));self.uc.extend(cols);self.uv.extend(vals);self.ub.append(rhs)
    def limit(self,cols,lo,hi):
        if lo==hi:self.eq(cols,np.ones(len(cols)),lo)
        else:
            if hi<1:self.le(cols,np.ones(len(cols)),hi)
            if lo>0:self.le(cols,-np.ones(len(cols)),-lo)
    def matrices(self):
        E=coo_matrix((self.ev,(self.er,self.ec)),shape=(len(self.eb),self.n)).tocsr()
        U=coo_matrix((self.uv,(self.ur,self.uc)),shape=(len(self.ub),self.n)).tocsr()
        return E,np.asarray(self.eb),U,np.asarray(self.ub)


def compile_lp(panels,query_scope,pattern=None,mode="sparse",max_bag=18):
    query_scope=tuple(query_scope)
    if not query_scope or tuple(sorted(set(query_scope)))!=query_scope:
        raise ValueError("Query scope must be nonempty, sorted and distinct")
    if any(type(v) is not int or v<0 for v in query_scope):raise ValueError("Invalid query variable")
    pattern=(1,)*len(query_scope) if pattern is None else tuple(pattern)
    if len(pattern)!=len(query_scope) or any(type(v) is not int or v not in (0,1) for v in pattern):
        raise ValueError("A binary conjunction pattern is required")
    if mode=="sparse":
        bags,edges=junction_tree([p.scope for p in panels],query_scope,max_bag)
    elif mode=="full":
        active=tuple(sorted(set(query_scope).union(*(set(p.scope) for p in panels))))
        if len(active)>max_bag:raise MemoryError("Full-state reference exceeds declared limit")
        bags=[active];edges=[]
    else:raise ValueError("mode must be sparse or full")
    offsets=np.cumsum([0]+[1<<len(b) for b in bags]).tolist()
    lp=LP(offsets[-1]);tables=[states(b) for b in bags]
    for i,b in enumerate(bags):
        cols=np.arange(offsets[i],offsets[i+1]);lp.eq(cols,np.ones(len(cols)),1.)
    for i,j,sep in edges:
        ii=index_on(bags[i],sep,tables[i]);jj=index_on(bags[j],sep,tables[j])
        for s in range(1<<len(sep)):
            ci=np.flatnonzero(ii==s)+offsets[i];cj=np.flatnonzero(jj==s)+offsets[j]
            lp.eq(np.r_[ci,cj],np.r_[np.ones(len(ci)),-np.ones(len(cj))],0.)
    def assign(scope):
        possible=[i for i,b in enumerate(bags) if set(scope)<=set(b)]
        if not possible:raise RuntimeError("Constraint/query not contained in a compiled bag")
        return min(possible,key=lambda i:(len(bags[i]),bags[i]))
    for p in panels:
        i=assign(p.scope);idx=index_on(bags[i],p.scope,tables[i])
        for s,(lo,hi) in enumerate(zip(p.lower,p.upper)):
            lp.limit(np.flatnonzero(idx==s)+offsets[i],float(lo),float(hi))
    i=assign(query_scope);idx=index_on(bags[i],query_scope,tables[i])
    target=sum(v<<(len(pattern)-1-k) for k,v in enumerate(pattern))
    objective=np.zeros(lp.n);objective[np.flatnonzero(idx==target)+offsets[i]]=1.
    E,b,U,h=lp.matrices()
    meta={"mode":mode,"n_variables":lp.n,"n_equalities":len(b),"n_inequalities":len(h),
          "nnz":int(E.nnz+U.nnz),"max_bag_size":max(map(len,bags)),
          "bag_count":len(bags),"bags":[list(x) for x in bags],
          "edges":[[i,j,list(s)] for i,j,s in edges],"offsets":offsets}
    return objective,E,b,U,h,meta


def query_bounds(panels: Sequence[Panel],query_scope,pattern=None,mode="sparse",max_bag=18,
                 return_witness=False,time_limit=30.0):
    start=perf_counter()
    c,E,b,U,h,meta=compile_lp(panels,query_scope,pattern,mode,max_bag)
    built=perf_counter()
    opts={"time_limit":time_limit,"primal_feasibility_tolerance":1e-9,"dual_feasibility_tolerance":1e-9}
    kwargs={"A_eq":E,"b_eq":b,"A_ub":U if len(h) else None,"b_ub":h if len(h) else None,
            "bounds":(0,None),"method":"highs","options":opts}
    low=linprog(c,**kwargs)
    if low.status==2:
        return {"status":"infeasible","lower":None,"upper":None,"structure":meta,
                "compile_seconds":built-start,"solve_seconds":perf_counter()-built}
    if not low.success:
        return {"status":"solver_failure","message":low.message,"lower":None,"upper":None,"structure":meta}
    high=linprog(-c,**kwargs)
    if not high.success:
        return {"status":"solver_failure","message":high.message,"lower":None,"upper":None,"structure":meta}
    residual=0.
    for x in (low.x,high.x):
        residual=max(residual,float(np.max(np.abs(E@x-b),initial=0)),
                     float(np.max(U@x-h,initial=0)),float(max(0,-np.min(x))))
    if residual>2e-8:raise ArithmeticError(f"Feasibility residual {residual}")
    result={"status":"ok","lower":float(low.fun),"upper":float(-high.fun),
            "width":float(-high.fun-low.fun),"structure":meta,
            "max_primal_residual":residual,"compile_seconds":built-start,
            "solve_seconds":perf_counter()-built}
    if return_witness:
        result["lower_local_witness"]=low.x.tolist();result["upper_local_witness"]=high.x.tolist()
    return result


def lifted_witness(result,which="lower",max_variables=16):
    """Construct ONE global joint witness by junction-tree gluing, for small tests.

    This representative may factorize; factorization is not an assumption
    imposed on the biological law. Query and all constraint marginals are kept.
    """
    if result["status"]!="ok":raise ValueError("Need successful solve")
    meta=result["structure"];bags=[tuple(b) for b in meta["bags"]]
    edges=[(i,j,tuple(s)) for i,j,s in meta["edges"]]
    active=tuple(sorted(set().union(*(set(b) for b in bags))))
    if len(active)>max_variables:raise MemoryError("Witness enumeration limit")
    x=np.asarray(result[f"{which}_local_witness"]);off=meta["offsets"]
    global_st=states(active)
    mus=[x[off[i]:off[i+1]] for i in range(len(bags))]
    out=mus[0][index_on(active,bags[0],global_st)].copy()
    visited={0};queue=[0]
    while queue:
        parent=queue.pop(0)
        for i,j,sep in edges:
            child=j if i==parent else i if j==parent else None
            if child is None or child in visited:continue
            visited.add(child);queue.append(child)
            den=np.bincount(index_on(bags[child],sep),weights=mus[child],minlength=1<<len(sep))
            numer=mus[child][index_on(active,bags[child],global_st)]
            divisor=den[index_on(active,sep,global_st)]
            factor=np.zeros_like(numer);np.divide(numer,divisor,out=factor,where=divisor>0)
            out*=factor
    return active,out
