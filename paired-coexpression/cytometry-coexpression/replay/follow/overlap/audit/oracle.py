"""Stage 1 aggregate audit using the prior mask routine, a different tail inversion,
residual-table algebra and directed comparisons. No FCS access, no tuning.
R2: secondary and exploratory, after exposure to first-run results.
"""
from confirm import *
import ast, time
from scipy.stats import hypergeom

SEED=20261218;REPS=30;PCT=LEVELS
def draws(states):
 a=np.random.default_rng(SEED);b=np.random.default_rng(SEED+1);out=np.zeros((len(states),REPS,8,4),dtype=np.int64)
 for i,row in enumerate(states):
  N=int(row.sum());n=2*N//5
  for rep in range(REPS):
   f=a.multivariate_hypergeometric(row,n);s=a.multivariate_hypergeometric(row-f,n);x=[f,s]
   for pct in PCT:
    j=pct*N//100;x.extend([b.multivariate_hypergeometric(f,j),b.multivariate_hypergeometric(s,j)])
   out[i,rep]=x
 return out

def fixed(group):
    # Statically include the original draw routine, then verify its syntax tree.
    file=PRIOR/'code/masks.py'
    require(sha(file)==PROVENANCE['sampler'],'frozen sampler hash')
    fn,=[s for s in ast.parse(file.read_bytes()).body if isinstance(s,ast.FunctionDef) and s.name=='draws']
    copy,=[s for s in ast.parse(Path(__file__).read_bytes()).body if isinstance(s,ast.FunctionDef) and s.name=='draws']
    require(ast.dump(fn)==ast.dump(copy),'sampler definition');ns={'draws':draws}
    base=FOLDERS[group]
    def tab(f):return pd.read_csv(base/f,dtype={'donor':str,'specimen':str})
    t=tab('input_counts.csv');s=tab('bridge_bounds.csv.gz');m=SIZE[group]
    require(len(t)==12*m and len(s)==len(t)*90 and len(t.donor.unique())==m,'row count')
    for k in t: require(np.array_equal(s[k],np.repeat(t[k],90)),k)
    whole=t[['pp','pn','np','nn']].to_numpy(dtype=np.int64);v=ns['draws'](whole)
    x=v[:,:,0:1,:];y=v[:,:,1:2,:];add=v[:,:,2::2,:];sub=v[:,:,3::2,:];b=y-sub+add
    require((v>=0).all() and (x+y<=whole[:,None,None,:]).all() and (add<=x).all() and (sub<=y).all(),'not subsets')
    require(np.array_equal(sub.sum(axis=3),add.sum(axis=3)),'shared size')
    shape=add.shape[:3]
    def check(k,a):require(np.array_equal(s[k],np.broadcast_to(a,shape).ravel()),'replay failure in '+k)
    check('table',np.arange(len(t))[:,None,None]);check('mask',np.arange(30)[None,:,None]);check('pct',LEVELS)
    check('n',x.sum(axis=3));check('n',b.sum(axis=3));check('j',add.sum(axis=3));check('kA',x[...,0]+x[...,1]);check('kB',b[...,0]+b[...,2]);check('kJoint',add[...,0]);check('directK',x[...,0])
    require((s.n==s.parent_count*2//5).all() and (s.j==s.parent_count*s.pct//100).all(),'sample size')
    return s,add.reshape(-1,4)

def residual(N,A,B,Q,joint):
    # Remove all observed cells, apply the ordinary Frechet bounds to the rest.
    x,y,z,w=joint; R=N-x-y-z-w
    al,au=A[0]-x-y,A[1]-x-y; bl,bu=B[0]-x-z,B[1]-x-z
    lo=x+np.maximum(0,al+bl-R);hi=x+np.minimum(au,bu)
    return np.maximum(Q[0],lo),np.minimum(Q[1],hi)

def invert(N,n,k,d):
    # Exact finite-population tails. Direct SF for the low end, direct CDF for the high end.
    # d is an integer reciprocal of the one-sided family allocation.
    unique,ix=np.unique(np.column_stack((N,n,k)),axis=0,return_inverse=True)
    P,R,H=unique.T; tail=1/d
    require(((0<=H)&(H<=R)&(R<=P)).all() and d>2,'invalid count')
    def side(upper):
        low=H.copy();hi=P-R+H
        while (low<hi).any():
            idx=np.flatnonzero(low<hi);mid=(low[idx]+hi[idx]+int(upper))//2
            if upper:
                good=hypergeom.cdf(H[idx],P[idx],mid,R[idx])>=tail
                low[idx[good]]=mid[good];hi[idx[~good]]=mid[~good]-1
            else:
                good=hypergeom.sf(H[idx]-1,P[idx],mid,R[idx])>=tail
                hi[idx[good]]=mid[good];low[idx[~good]]=mid[~good]+1
        return low[ix]
    a,b=side(False),side(True)
    require(((a>=k)&(a<=b)&(b<=N-n+k)).all(),'inverted bounds')
    return a,b

def directions(lo,hi,N):
    # Directed strict comparisons on both platforms; one possible direction per pair.
    ok=lo<=hi
    gt=lo[:,:,:,None]*N[:,:,None,:]>N[:,:,:,None]*hi[:,:,None,:]
    out=(gt&ok[:,:,:,None]&ok[:,:,None,:]).all(axis=0)
    require(not (out&out.swapaxes(1,2)).any(),'contradictory claim')
    return out

def one_method_limits(s,counts,F):
    N,n,j,a,b,pp=[s[k].to_numpy(dtype=np.int64) for k in ('parent_count','n','j','kA','kB','kJoint')]
    bounds={'joint_subset':invert(N,j,pp,40*F)}
    for scheme,div_a,div_q in [('equal',120*F,120*F),('direct80',400*F,50*F)]:
        require(abs(F*(4/div_a+2/div_q)-.05)<1.e-14,'family budget')
        A=invert(N,n,a,div_a); B=invert(N,n,b,div_a); Q=invert(N,j,pp,div_q)
        L,U=residual(N,A,B,Q,(0,0,0,0)); lo,hi=residual(N,A,B,Q,counts.T)
        require(np.all((L<=lo)&(hi<=U)),'nesting')
        bounds[scheme+'_original']=(L,U);bounds[scheme+'_signs']=(lo,hi)
        cover=lambda x,y:(x[0]<=y)&(x[1]>=y)
        all_in=cover(A,s.A.to_numpy())&cover(B,s.B.to_numpy())&cover(Q,s.pp.to_numpy())
        require(not (all_in & ~cover((lo,hi),s.pp.to_numpy())).any(),'sign constraints excluded covered truth')
    for name,old in [('joint_subset','subset'),('equal_original','combined')]:
        for side,value in zip(('L','U'),bounds[name]):
            require(np.array_equal(s[old+'_'+side],value),'saved bound '+old+' '+side)
    return bounds

def evaluate(g,endpoint=None,pct=None):
    m=SIZE[g];x,signs=fixed(g);real=load(g);compare(g,real)
    if endpoint is not None:
        sel=x.parent.eq(endpoint[0])&x.marker_A.eq(endpoint[1])&x.marker_B.eq(endpoint[2])&x.pct.eq(pct)
        x=x[sel].reset_index(drop=True); signs=signs[sel.to_numpy()];real=real[real.parent.eq(endpoint[0])&real.marker_A.eq(endpoint[1])&real.marker_B.eq(endpoint[2])&real.overlap_pct.eq(pct)]
    limits=one_method_limits(x,signs,2*m); summary=[]; paired=[]
    # Index by workflow, then mask then donor. Donor ordering is rebuilt from keys.
    donors=sorted(x.donor.unique());product=pd.MultiIndex.from_product([['navios','lx'],range(30),donors],names=['instrument','mask','donor'])
    for key,y in x.groupby(KEY[:3]+['pct']):
        keys=y.set_index(['instrument','mask','donor']).index
        require(keys.is_unique and len(keys)==len(product) and set(keys)==set(product),'incomplete mask')
        index=y.index.to_numpy()[keys.get_indexer(product)]
        def order(arr):return np.asarray(arr,dtype=np.int64)[index].reshape(2,30,m)
        truth=order(x.pp);N=order(x.parent_count)
        truth_order=directions(truth,truth,N);require((truth_order==truth_order[0]).all(),'truth drift')
        metrics={}; yes={}; correct={}; pairs=m*(m-1)//2
        for name,(L,U) in limits.items():
            lo,hi=order(L),order(U);invalid=lo>hi
            missing=(truth<lo)|(truth>hi); require((~invalid|missing).all(),'empty interval not missed')
            claims=directions(lo,hi,N);ok=truth_order&claims; yes[name]=ok
            correct[name]=ok.sum(axis=(1,2));wrong=int((claims&~truth_order).sum())
            abstain=pairs-claims.sum(axis=(1,2));require((abstain>=0).all(),'too many decisions')
            metrics[name]=dict(zip(KEY,(*key,name)),donors=m,masks=30,pairs=pairs,concordant=int(truth_order[0].sum()),mean_correct=float(correct[name].mean()),mean_abstained=float(abstain.mean()),total_wrong=wrong,
                mean_gain_vs_original=None,mean_lost_vs_original=None,delta_vs_subset=float((correct[name]-correct['joint_subset']).mean()),mean_width_pp=float(np.mean(((hi-lo)[~invalid]/N[~invalid])*100)) if (~invalid).any() else None,
                intervals=truth.size,misses=int(missing.sum()),families_with_miss=int(missing.any(axis=(0,2)).sum()),empty=int(invalid.sum()))
        for name in METH[1:]:
            ok=yes[name]; base=yes['equal_original']; subset=yes['joint_subset']
            metrics[name].update(mean_gain_vs_original=float((ok&~base).sum()/30),mean_lost_vs_original=float((base&~ok).sum()/30))
            delta=correct[name]-correct['joint_subset'];gain=int((ok&~subset).sum());loss=int((subset&~ok).sum())
            require(gain-loss==delta.sum(),'matched totals')
            paired.append(dict(group=g,role=SCOPES[g],**dict(zip(KEY,(*key,name))),masks=30,pairs=pairs,mean_correct=metrics[name]['mean_correct'],mean_subset=metrics['joint_subset']['mean_correct'],delta_vs_subset=float(delta.mean()),sum_delta=int(delta.sum()),min_delta=int(delta.min()),max_delta=int(delta.max()),masks_better=int((delta>0).sum()),masks_same=int((delta==0).sum()),masks_worse=int((delta<0).sum()),mean_gained_vs_subset=gain/30,mean_lost_vs_subset=loss/30))
        summary.extend(metrics.values())
    alt=pd.DataFrame(summary).set_index(KEY).sort_index();expected=real.set_index(KEY).sort_index();require(alt.index.equals(expected.index),'output keys'); offsets={k:maxabs(alt[k],expected[k],k,1.e-10,blanks=True) for k in NUM}
    return summary,paired,dict(group=g,role=SCOPES[g],frames=len(x),checked_rows=len(summary),max_abs_error=max(offsets.values()),max_abs_by_column=offsets,exposures_and_directK=True,both_baseline_bounds=True,covered_components_imply_covered_truth=True,sampler_sha256=sha(PRIOR/'code/masks.py'),results_sha256=sha(NEW/g/'overlap_results.csv'),checks_sha256=sha(NEW/g/'checks.json'),oracle_sha256=sha(__file__),validator_sha256=sha(ROOT/'audit/confirm.py'))

def run(g):
    _,pairs,receipt=evaluate(g)
    out=LOCAL/'crosscheck'
    f=out/(g+'.csv');pd.DataFrame(pairs).to_csv(f,index=False,mode='x',lineterminator='\n');receipt['aggregates_sha256']=sha(f)
    with (out/(g+'.json')).open('x',encoding='utf8') as file: json.dump(receipt,file,indent=2,allow_nan=False)
    return g, receipt['role'],receipt['frames'], receipt['checked_rows'],receipt['max_abs_error']

if __name__=='__main__':
    from concurrent.futures import ProcessPoolExecutor, as_completed
    unchanged(); (LOCAL/'crosscheck').mkdir(exist_ok=False); start=time.monotonic()
    with ProcessPoolExecutor(max_workers=5) as pool:
        jobs={pool.submit(run,g):g for g in SIZE}
        for task in as_completed(jobs):print('verified',task.result(),round(time.monotonic()-start,1),flush=True)
    unchanged(); print('complete',len(jobs),flush=True)
