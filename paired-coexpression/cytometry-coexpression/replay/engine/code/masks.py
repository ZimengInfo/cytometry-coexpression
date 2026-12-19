"""Fixed-frame randomization. Keep paired counts and one latent allocation across methods."""
from intake import *
import sys
sys.path.insert(0,str(ROOT/'fort_pilot'))
from analyze import SEED,ALPHA,REPS,total_limits
PCT=(5,10,20)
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
def allocate(atoms,v,rng):
 # Conditional on the pilot quadrant draws, allocate counts without replacement to the common refinement, not independently to each partition.
 ensure(atoms.shape==(4,4,4) and v.shape==(REPS,8,4),'atom shape');out=np.zeros((*v.shape,4,4),dtype=np.int64)
 def part(x,n):
  if n==0:return np.zeros((4,4),dtype=np.int64)
  if n==x.sum():return x
  return rng.multivariate_hypergeometric(x.ravel(),int(n),method='marginals').reshape(4,4)
 for rep,z in enumerate(v):
  for j in range(4):
   r=out[rep,:,j];r[0]=part(atoms[j],z[0,j]);r[1]=part(atoms[j]-r[0],z[1,j]);
   for k in range(2,8):r[k]=part(r[k%2],z[k,j])
 ensure(np.array_equal(out.sum(axis=(-2,-1)),v) and ((out[:,0]+out[:,1])<=atoms).all() and (out[:,2::2]<=out[:,0:1]).all() and (out[:,3::2]<=out[:,1:2]).all(),'inconsistent masks');return out
def limits(N,n,k,M):
 N,n,k=np.broadcast_arrays(N,n,k);ensure(isinstance(M,(int,np.integer)) and M>0 and all(a.dtype.kind=='i' for a in (N,n,k)) and (k>=0).all() and (k<=n).all() and (n<=N).all(),'invalid trial');v=(n>0)&(n<N);lo=np.array(k,dtype=np.int64);hi=np.array(k,dtype=np.int64);hi[n==0]=N[n==0]
 if v.any():
  unique,inv=np.unique(np.column_stack([N[v],n[v],k[v]]),axis=0,return_inverse=True);l,h=total_limits(*unique.T,ALPHA/(2*int(M)));lo[v]=l[inv];hi[v]=h[inv]
 ensure(((k<=lo)&(lo<=hi)&(hi<=N-n+k)).all(),'invalid count limits');return lo,hi
def combine(N,al,ah,bl,bh):return np.maximum(0,al+bl-N).sum(axis=-1),np.minimum(ah,bh).sum(axis=-1)
