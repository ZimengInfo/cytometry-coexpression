from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'code'))
from intake import *
"""Post-lock verification, not estimator development. Same masks; recompute using CDFs and fixed truth."""
from pipeline import split,source,read_counts,ALL,ENDS,SEED,INSTR,MARKERS,pick,allocate,take
from strong import disaggregate
from concurrent.futures import ProcessPoolExecutor,as_completed
from scipy.stats import hypergeom
from time import perf_counter

def solve(N,n,k,t,M):
 N,n,k,t=np.broadcast_arrays(N,n,k,t);ensure(M>0 and all(x.dtype.kind=='i' for x in [N,n,k,t]) and ((0<=k)&(k<=n)&(n<=N)&(k<=t)&(t<=N-n+k)).all(),'invalid component');tail=1/(40*M);a=np.full(N.shape,0,dtype=np.int64);b=N.copy();bad=np.zeros_like(a,bool);mask=(n>0)&(n<N);a[n==N]=b[n==N]=k[n==N]
 if mask.any():
  # Simultaneously retain T if the CDF of observed successes and that of observed failures both clear the threshold.
  G,r,v,w=[x[mask] for x in [N,n,k,t]];tuples,ix=np.unique(np.c_[G,r,v],axis=0,return_inverse=True);P,S,K=tuples.T
  def span(upper):
   i=K.copy();j=P-S+K
   while True:
    idx=np.flatnonzero(i<j)
    if not len(idx):break
    g,z,y=P[idx],S[idx],K[idx];mid=(i[idx]+j[idx]+int(upper))//2
    if upper:accepted=hypergeom.cdf(y,g,mid,z)>=tail;i[idx[accepted]]=mid[accepted];j[idx[~accepted]]=mid[~accepted]-1
    else:accepted=hypergeom.cdf(z-y,g,g-mid,z)>=tail;j[idx[accepted]]=mid[accepted];i[idx[~accepted]]=mid[~accepted]+1
   return i[ix]
  a[mask]=span(False);b[mask]=span(True);bad[mask]=(hypergeom.cdf(r-v,G,G-w,r)<tail)|(hypergeom.cdf(v,G,w,r)<tail)
 ensure(((a>=k)&(a<=b)&(b<=N-n+k)).all() and np.array_equal(bad,(a>t)|(b<t)),'tail validation');return a,b,bad

def allocations(ref,coh,ep,t,draw):
 yield 'none',t[COLUMNS[-4:]].to_numpy()[:,:,None],draw[...,None]
 if ref is None:return
 rng=np.random.default_rng([SEED+2,ENDS.index(ep)]);aux=np.random.default_rng([SEED+4,ENDS.index(ep)]);auxrules=read(L/'quartiles.json')['cuts'];allcells=[];allz=[]
 for row,D in zip(t.itertuples(),draw,strict=True):
  v=take(coh,(row.donor,row.specimen,row.instrument),row.parent,ref['shas']);x=v['C'].astype(float);y=v['y'+str(MARKERS.index(ep[1:]))].astype(int);s=ref['trees']['_'.join([row.instrument,*ep])];l,r=s['left'][0],s['right'][0];ft=s['feature'];th=s['threshold'];left=x[:,ft[0]]<=th[0];rightside=np.where(left,x[:,ft[l]]>th[l],x[:,ft[r]]>th[r]);j=2*(~left).astype(int)+rightside.astype(int);j=np.unique(j,return_inverse=True)[1];a=np.searchsorted(s['CD45_quartiles'],x[:,0],side='left');b=np.searchsorted(auxrules[row.instrument+'_'+row.parent],x[:,4],side='left');atom=np.zeros((4,4,4,4),int);np.add.at(atom,(3-y,a,j,b),1);z=allocate(atom.sum(axis=-1),D,rng);w=disaggregate(atom,z,aux);ensure((w[:,0]+w[:,1]<=atom).all() and (w[:,2::2]<=w[:,:1]).all() and (w[:,3::2]<=w[:,1:2]).all(),'masks');allcells.append(atom);allz.append(w)
 cells,zs=np.stack(allcells),np.stack(allz)
 for label,i in [('CD45_4',3),('tree_depth2',2),('CCR7_4',1)]:
  axes=tuple(-e for e in (1,2,3) if e!=i);yield label,cells.sum(axis=axes),zs.sum(axis=axes)

def signs(Lw,Up,den):
 # Full m by m matrix per platform. Compare elementwise upper vs lower, require both at once.
 v=np.ones((Lw.shape[1],len(den)//2,len(den)//2),bool)
 for j in [0,1]:
  a=Lw[j::2].T;b=Up[j::2].T;d=den[j::2];v&=(a[:,None,:]*d[None,:,None]>b[:,:,None]*d[None,None,:]) & (a[:,None,:]<=b[:,None,:]) & (a[:,:,None]<=b[:,:,None])
 return v

def check(job):
 name,idx=job;ep=ENDS[idx];coh,p=split(name);ref=source(name);t,z=read_counts(p);g=pick(t,ep);draw=z[g.index];F=len(g);T=z.shape[1];ensure(list(zip(g.donor,g.instrument))==list(it.product(sorted(g.donor.unique()),INSTR)),'cohort order');N=g.parent_count.to_numpy()[:,None];Q=g.pp.to_numpy()[:,None];dens={dn:g[dn].to_numpy() for dn in ['parent_count','CD3_count']};truth={dn:signs(Q,Q,d) for dn,d in dens.items()};c=0;rows=[];logs={}
 for folder in [L/('analysis_'+name)]+([] if ref is None else [L/('strong_'+name)]):
  for f in ['design','coverage']:
   q=pick(pd.read_csv(folder/(f+str(idx)+'.csv')),ep);logs[f]=pd.concat([logs.get(f,pd.DataFrame()),q],ignore_index=True)
 stats=logs['design'].set_index(['partition','design','percent_joint','denominator']);cov=logs['coverage'].set_index(['partition','design','percent_joint']);b=pick(pd.read_csv(p/'masked_bounds.csv.gz'),ep);j=pick(pd.read_csv(p/'bridge_bounds.csv.gz'),ep);u=draw[:,:,0];zz=draw[:,:,1];direct={}
 for part,aa,w in allocations(ref,coh,ep,g,draw):
  ensure(np.array_equal(aa.sum(axis=2),g[COLUMNS[-4:]].to_numpy()) and np.array_equal(w.sum(axis=-1),draw),'atoms');Ns=aa.sum(axis=1)[:,None];G=int(np.count_nonzero(Ns));A=(aa[:,0]+aa[:,1])[:,None];B=(aa[:,0]+aa[:,2])[:,None];ua=w[:,:,0];sa=ua.sum(axis=2);ka=ua[:,:,0]+ua[:,:,1];ensure((sa.sum(axis=-1)==2*N//5).all(),'mask size');cache={}
  def qlim(pct,M):
   if (pct,M) not in direct:
    hit=u[:,:,0] if pct==40 else draw[:,:,2+2*[5,10,20].index(pct),0];direct[pct,M]=solve(N,N*pct//100,hit,Q,M)
   return direct[pct,M]
  def emit(label,pct,lo,hi,M,bad,uns):
   nonlocal c
   c+=1;d=cov.loc[part,label,pct];miss=(lo>Q)|(hi<Q);fmask=miss.any(axis=0);scalar=bad.reshape(F,T,-1).sum(axis=(0,2));charge=F if label in ['joint','subset','joint_at_combined_tail'] else M
   ensure(not (fmask&(scalar==0)).any() and not (lo>hi).any(),'missed truth without component miss');ensure([M,uns,int(miss.sum()),int(fmask.sum())]==list(d[['scalar_intervals_per_family','unsampled_scalar_intervals','missed_intervals','families_with_miss']]),'coverage');ensure(abs(float((100*(hi-lo)/N).mean())-d.mean_width_parent_pp)<1e-10,'width')
   if part=='none' and label!='joint_at_combined_tail':
    h=b if pct in [0,40] else j[j.pct==pct];ensure(np.array_equal(h[label+'_L'],lo.ravel()) and np.array_equal(h[label+'_U'],hi.ravel()),'supplied scalar inversion mismatch')
   for dn,den in dens.items():
    x=stats.loc[part,label,pct,dn];dec=signs(lo,hi,den);yes=(dec&truth[dn]).sum(axis=(1,2));err=dec&~truth[dn];no=x.eligible_pairs-dec.sum(axis=(1,2));np.testing.assert_allclose([yes.mean(),yes.min(),yes.max(),err.sum(),no.mean(),np.median(100*(hi-lo)/den[:,None])],[x.mean_correct,x.min_correct,x.max_correct,x.total_wrong,x.mean_abstentions,x.median_width_pp],atol=1e-10,rtol=0)
   rows.append(dict(cohort=name,parent=ep[0],marker_A=ep[1],marker_B=ep[2],partition=part,design=label,percent_joint=pct,families_with_miss=int(fmask.sum()),active_scalar_per_family=charge,primitive_intervals=charge*T,primitive_misses=int(scalar.sum()),primitive_miss_families=int((scalar>0).sum()),primitive_family_coverage=float((scalar==0).mean()),tail_probability=1/(40*M),frames=F))
  for pct in [40,5,10,20]:
   lo,hi,miss=qlim(pct,F);emit('joint' if pct==40 else 'subset',pct,lo,hi,F,miss,int((N*pct//100==0).sum()*T))
  for num,pct in enumerate([0,5,10,20]):
   M=2*G+F*int(pct>0);ub=w[:,:,1] if not pct else w[:,:,1]+w[:,:,2*num]-w[:,:,2*num+1];sb=ub.sum(axis=2);kb=ub[:,:,0]+ub[:,:,2];ensure((sb.sum(axis=-1)==2*N//5).all(),'mask sizes');uns=int(((sa==0)&(Ns>0)).sum()+((sb==0)&(Ns>0)).sum());
   if M not in cache:cache[M]=solve(Ns,sa,ka,A,M)
   al,ah,ma=cache[M];bl,bh,mb=solve(Ns,sb,kb,B,M);lower=np.sum(np.clip(al+bl-Ns,0,None),axis=2);upper=np.sum(np.stack([ah,bh]).min(axis=0),axis=2);bad=np.dstack([ma,mb]);
   if pct:
    l,h,m=qlim(pct,M);z0=int((N*pct//100==0).sum()*T);emit('joint_at_combined_tail',pct,l,h,M,m,z0);lower=np.maximum(l,lower);upper=np.minimum(h,upper);bad=np.dstack([bad,m]);uns+=z0
   emit('combined' if pct else 'split',pct,lower,upper,M,bad,uns)
 ensure(c==len(cov),'coverage rows');return rows

def all_work(n):
 start=perf_counter();folder=L/'component_verification';folder.mkdir(exist_ok=False);jobs=list(it.product(ALL,range(6)));values={}
 with ProcessPoolExecutor(max_workers=n) as pool:
  tasks={pool.submit(check,j):j for j in jobs}
  for future in as_completed(tasks):
   k=tasks[future];data=future.result();out=pd.DataFrame(data);out.to_csv(folder/(k[0]+'_'+str(k[1])+'.csv'),index=False);values[k]=out;print(k,len(out),round(perf_counter()-start,1),flush=True)
 result=pd.concat([values[k] for k in jobs],ignore_index=True);ensure(len(result)==1122,'aggregate size');result.to_csv(folder/'all.csv',index=False);store(folder/'verified.json',dict(utc=utc(),hashes={x.name:sha(x) for x in folder.glob('*.csv')},script=sha(Path(__file__))));print('COMPLETE',len(result),flush=True)
if __name__=='__main__':all_work(int(sys.argv[1]))
