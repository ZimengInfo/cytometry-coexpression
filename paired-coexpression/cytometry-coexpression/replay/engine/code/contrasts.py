"""Independent count contrasts; sign/gap tests in integer arithmetic, no iid pair assumption."""
from intake import *
from fractions import Fraction
from math import comb, sqrt
MODES=('endpoint_specific_concordant_pairs','common_concordant_pairs','all_pairs')
def ratio(r,d):return r/d if d else float('nan')
def one(d1,r1,d2,r2,mode):
 if mode==MODES[1]:d1=d2=d1&d2
 elif mode==MODES[2]:d1=d2=np.ones_like(d1)
 else:ensure(mode==MODES[0],'invalid mode')
 return (d1,r1&d1,d2,r2&d2)
def estimate(keys,*args):
 d1,r1,d2,r2=one(*args);ids=sorted(set(it.chain.from_iterable(keys)));a,b=map(np.asarray,zip(*keys));m=len(ids);ensure(list(it.combinations(ids,2))==keys,'incompatible pair keys')
 def stats(ix):
  r,n,s,t=[int(w[ix].sum()) for w in (r1,d1,r2,d2)];return r,n,s,t,100*(ratio(r,n)-ratio(s,t))
 r,n,s,t,delta=stats(slice(None));v=np.array([stats((a!=i)&(b!=i))[-1] for i in ids]);u=int((~np.isfinite(v)).sum());ok=u==0 and m>=3 and np.isfinite(delta)
 return dict(comparison=args[-1],donors=m,resolved_27_28=r,total_27_28=n,resolved_57_PD1=s,total_57_PD1=t,difference_pp=delta,loo_min_pp=float(v.min()) if ok else np.nan,loo_max_pp=float(v.max()) if ok else np.nan,jackknife_se_pp=sqrt((m-1)/m*sum((v-v.mean())**2)) if ok else np.nan,undefined_loo=u,D_27_28=ratio(r,n),D_57_PD1=ratio(s,t),stable=bool(ok))
def edge_limits(a,b,m,g,k):
 # Retain any h=m-k vertices; a retained vertex loses at most k neighbors.
 # Bound both the number of edges incident to deletions and remaining degrees.
 h=m-k;deg=sorted(np.bincount(np.r_[a[g],b[g]],minlength=m).tolist());total=int(g.sum());lost=comb(m,2)-comb(h,2)
 lo=max(0,total-lost,total-sum(deg[h:]),(sum(max(0,w-k) for w in deg[:h])+1)//2)
 hi=min(comb(h,2),total,total-sum(deg[:k])+comb(k,2),sum(min(h-1,w) for w in deg[k:])//2);ensure(lo<=hi,'invalid degree certificate');return lo,hi
def band(a,b,m,r,d,k):
 ensure(not np.any(r&~d) and 0<=k<=m-2,'subset');rl,rh=edge_limits(a,b,m,r,k);fl,fh=edge_limits(a,b,m,d&~r,k);dl,dh=edge_limits(a,b,m,d,k)
 dl=max(dl,rl+fl);dh=min(dh,rh+fh);rl=max(rl,dl-fh);fl=max(fl,dl-rh);rh=min(rh,dh-fl);fh=min(fh,dh-rl)
 return Fraction(rl,rl+fh) if rl else Fraction(0),Fraction(rh,rh+fl) if fl else Fraction(1),dl
def compute(src,stress=0):
 p=pd.read_csv(src/'all_pairs.csv',dtype={'donor_i':str,'donor_j':str});rows=[];out=[];master=sorted(pd.read_csv(src/'input_counts.csv',dtype=str).donor.unique());keys=list(it.combinations(master,2));m=len(master);a,b=np.asarray(list(it.combinations(range(m),2))).T
 for den in ['parent_count','CD3_count']:
  w=[]
  for x,y in [('CD27','CD28'),('CD57','PD1')]:
   g=p[(p.parent=='CD8')&(p.denominator==den)&(p.marker_A==x)&(p.marker_B==y)].sort_values(['donor_i','donor_j']);ensure(list(zip(g.donor_i,g.donor_j))==keys,'pair grid differs');ensure(g.same_order.dtype==g.exact_resolved.dtype==bool and not (g.exact_resolved&~g.same_order).any(),'invalid direction');w.extend([g.same_order.to_numpy(),g.exact_resolved.to_numpy()])
  for mode in MODES:
   row=estimate(keys,*w,mode);rows.append(dict(denominator=den,**row))
   if den!='parent_count' or not stress:continue
   d1,r1,d2,r2=one(*w,mode)
   for k in range(min(stress,m-2)+1):
    l,h,t=band(a,b,m,r1,d1,k);ll,hh,tt=band(a,b,m,r2,d2,k)
    out.append(dict(comparison=mode,delete_any_k=k,remaining=m-k,minimum_denominator_bound_27_28=t,minimum_denominator_bound_57_PD1=tt,contrast_lower_pp=float(100*(l-hh)) if min(t,tt) else np.nan,contrast_upper_pp=float(100*(h-ll)) if min(t,tt) else np.nan,both_nonzero_guaranteed=bool(min(t,tt))))
 return pd.DataFrame(rows),pd.DataFrame(out)
