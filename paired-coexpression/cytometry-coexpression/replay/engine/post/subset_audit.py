from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'code'))
from intake import *
from components import solve,signs
from pipeline import pick,ENDS
from concurrent.futures import ProcessPoolExecutor
from seal import verify
from results import same
D=L/'analysis_R2';U=L/'run_R2'
def select():
 ids=np.load(D/'subsets.npy',allow_pickle=False);g=np.random.default_rng(20261218+3);keep=np.zeros((100,52),bool)
 for r in keep:r[g.choice(52,size=14,replace=False)]=True
 ensure(all(np.array_equal(np.where(m)[0],i) for m,i in zip(keep,ids,strict=True)) and len(np.unique(keep,axis=0))==100,'donor size check');return keep

def check_one(idx):
 verify();e=ENDS[idx];t=pick(pd.read_csv(U/'input_counts.csv'),e);base=pick(pd.read_csv(U/'masked_bounds.csv.gz'),e);j=pick(pd.read_csv(U/'bridge_bounds.csv.gz'),e);keep=select();weights=keep[:,None,:]&keep[:,:,None];fkeep=keep.repeat(2,axis=1);N=t.parent_count.to_numpy()[:,None];Q=t.pp.to_numpy()[:,None];A=Q+t.pn.to_numpy()[:,None];B=Q+t['np'].to_numpy()[:,None];n=N*2//5;rows=[];orig=pick(pd.read_csv(D/'fixed.csv'),e).set_index(['denominator','design','percent_joint']);a=lambda x,y:x[y].to_numpy().reshape(len(t),30);margA={}
 def check(label,pct,l,h,M):
  fail=(l>Q)|(h<Q);failures=fkeep.astype(int)@fail.astype(int);empties=fkeep.astype(int)@(l>h).astype(int);assert not empties.any()
  for dn in ('parent_count','CD3_count'):
   den=t[dn].to_numpy();truth=signs(Q,Q,den);dec=signs(l,h,den)
   def ncomp(v):return np.einsum('sij,tij->st',weights.astype(np.int32),v.astype(np.int32),optimize=True)
   corr=ncomp(truth&dec);wrong=ncomp(~truth&dec);freq=ncomp(truth);per=corr.mean(axis=1);z=orig.loc[dn,label,pct];same([z.mean_correct,z.min_subset_mean_correct,z.max_subset_mean_correct,z.mean_wrong,z.mean_abstentions,z.mean_concordant_pairs,z.mean_fraction_concordant],[per.mean(),per.min(),per.max(),wrong.mean(),(91-corr-wrong).mean(),freq.mean(),(corr/freq).mean()]);rows.append(dict(parent=e[0],marker_A=e[1],marker_B=e[2],denominator=dn,design=label,percent_joint=pct,subset_budget_M=M,empty_intersections=int(empties.sum()),mean_family_coverage=float((failures==0).mean()),mean_frame_coverage=1-float(failures.mean())/28))
 check('exact',-1,np.maximum(0,A+B-N),np.minimum(A,B),0);check('joint',40,*solve(N,n,a(base,'kJoint'),Q,28)[:2],28)
 for pct in [0,5,10,20]:
  M=84 if pct else 56;g=j[j.pct==pct] if pct else base;ensure(np.array_equal(a(g,'kA'),a(base,'kA')) and np.array_equal(a(g,'table'),a(base,'table')),'misaligned masks');
  if M not in margA:margA[M]=solve(N,n,a(g,'kA'),A,M)[:2]
  l,h=margA[M];al,ah,_=solve(N,n,a(g,'kB'),B,M);lo=np.maximum(0,l+al-N);hi=np.minimum(h,ah)
  if pct:
   for mm in (28,M):
    q,z,_=solve(N,N*pct//100,a(g,'kJoint'),Q,mm)
    if mm==M:check('joint_at_combined_tail',pct,q,z,M);check('combined',pct,np.maximum(q,lo),np.minimum(z,hi),M)
    else:check('subset',pct,q,z,28)
  else:check('split',0,lo,hi,M)
 return rows
if __name__=='__main__':
 with ProcessPoolExecutor(max_workers=6) as pool:v=list(pool.map(check_one,range(6)))
 t=pd.DataFrame([x for a in v for x in a]);ensure(len(t)==144,'wrong size');p=L/'fixed_audited.csv';t.to_csv(p,index=False,mode='x');store(L/'fixed_receipt.json',dict(utc=utc(),result=sha(p),script=sha(Path(__file__))));print('checked',len(t),'rebudgeted designs, denominators and endpoints')
