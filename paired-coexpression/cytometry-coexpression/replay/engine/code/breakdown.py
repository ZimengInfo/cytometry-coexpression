"""Comparison layer. Coupled masks; never infer independently from pairs or technical draws."""
from arm import *
import time,math,concurrent.futures
from contrasts import ratio
from collections import Counter
PARTS=['none','CD45_4','tree_depth2']
def subsets(m):
 rng=np.random.default_rng(SEED+3);a=np.asarray([np.sort(rng.choice(m,14,replace=False)) for _ in range(100)]);ensure(len(set(map(tuple,a)))==len(a),'repeated subset');return a

def build_atoms(g,ep,keys,z,source):
 coh=source['cohort'];audit=source['shas'];tr=source['trees'];atoms=[];multi=[];rng=np.random.default_rng([SEED+2,ENDS.index(ep)]);j='y'+str(MARKERS.index(ep[1:]));
 for v,row in enumerate(g.itertuples()):
  spec=(row.donor,row.specimen,row.instrument);data=take(coh,spec,row.parent,audit);rule=tr['_'.join([row.instrument,*ep])];x=data['C'];ensure(len(x)==row.parent_count,'wrong parent');s=labels(rule,x);_,tree_id=np.unique(s[:,1],return_inverse=True);y=data[j].astype(int);ensure((y<4).all() and (tree_id<4).all(),'invalid state');freq=np.bincount((3-y)*16+s[:,0]*4+tree_id,minlength=64).reshape(4,4,4);ensure(np.array_equal(freq.sum(axis=(1,2)),[row.pp,row.pn,row.np,row.nn]),'event mismatch');atoms.append(freq);multi.append(allocate(freq,z[v],rng))
 return np.stack(atoms),np.stack(multi)

def mean_count(x):return float(np.mean(np.sum(x,axis=1)))
def result(b,part,res,g,denname,ep,cov=True):
 den=g[denname].to_numpy(np.int64);pp=g.pp.to_numpy(np.int64)[:,None];truth=compare(pp,pp,den);m=len(g)//2;u=comb(m,2);same=int((truth!=0).sum());empty=0;out=[];coverage=[];good={};wrong={};abst={};claims={};
 for key,(lo,hi,M,uns) in res.items():
  dec=compare(lo,hi,den);claims[key]=dec;good[key]=(dec!=0)&(dec==truth);wrong[key]=(dec!=0)&(dec!=truth);abst[key]=(dec==0);ensure((good[key].astype(int)+wrong[key]+abst[key]==1).all(),'outcome closure')
 for key,(lo,hi,M,uns) in res.items():
  d,p=key;T=lo.shape[1];correct=good[key].sum(axis=1);er=wrong[key].sum(axis=1);na=abst[key].sum(axis=1);miss=(pp<lo)|(pp>hi);inval=lo>hi;mw=np.where(inval,np.nan,100*(hi-lo)/den[:,None]);q=dict(parent=ep[0],marker_A=ep[1],marker_B=ep[2],partition=part,design=d,percent_joint=p)
  if d=='exact':ensure(not er.any() and not miss.any(),'exact contradiction')
  if cov and d!='exact':coverage.append(dict(**q,scalar_intervals_per_family=int(M),intervals=int(lo.size),missed_intervals=int(miss.sum()),mask_families=T,families_with_miss=int(miss.any(axis=0).sum()),empirical_family_coverage=float((~miss.any(axis=0)).mean()),empty_intersections=int(inval.sum()),unsampled_scalar_intervals=uns,mean_width_parent_pp=float(mw.mean())))
  r=dict(**q,denominator=denname,donors=m,eligible_pairs=u,same_order=same,masks=T,mean_correct=float(correct.mean()),min_correct=int(correct.min()),max_correct=int(correct.max()),total_wrong=int(er.sum()),mean_wrong=float(er.mean()),mean_abstentions=float(na.mean()),mean_concordant_abstentions=mean_count(abst[key]&(truth!=0)),correct_fraction_all=float(correct.mean()/u),correct_fraction_concordant=ratio(float(correct.mean()),same),claim_fraction_all=1-float(na.mean()/u),mean_width_pp=float(mw.mean()),median_width_pp=float(np.median(mw)),empty_intersections=int(inval.sum()),mean_delta_vs_split=mean_count(good[key])-mean_count(good['split',0]),mean_delta_vs_joint40=mean_count(good[key])-mean_count(good['joint',40]))
  if d=='exact':r.update(exact_zero_lower=int((lo==0).sum()),exact_frames=len(lo),exact_singletons=int((lo==hi).sum()))
  if d=='combined':
   kc=('combined',p);ks=('subset',p);kw=('joint_at_combined_tail',p);delta=correct-good[ks].sum(axis=1);info=correct-good[kw].sum(axis=1);penalty=good[kw].sum(axis=1)-good[ks].sum(axis=1)
   ensure((info+penalty==delta).all() and (penalty<=0).all() and not (good[kw]&~good[ks]).any(),'joint focus allocation')
   if not inval.any():ensure((info>=0).all() and not (good[kw]&~good[kc]).any(),'same-tail non-nesting')
   r.update(delta_vs_joint_only=float(delta.mean()),delta_mask_sd=float(delta.std(ddof=1)),gain_correct_pairs=mean_count(good[kc]&~good[ks]),lost_correct_pairs=mean_count(good[ks]&~good[kc]),info_gain=float(info.mean()),allocation_effect=float(penalty.mean()),masks_better=int((delta>0).sum()),masks_equal=int((delta==0).sum()),masks_worse=int((delta<0).sum()))
  out.append(r)
 return out,coverage,good,wrong,truth,claims

def fixed_size(g,res,ep,parts):
 from itertools import combinations
 sel=parts;n=len(g)//2;ids=np.full((n,n),-1,dtype=int);ids[np.triu_indices(n,1)]=np.arange(comb(n,2));l,r=np.triu_indices(14,1);idx=ids[sel[:,l],sel[:,r]];ensure((idx>=0).all(),'unordered subset');rows=[]
 for dn in ['parent_count','CD3_count']:
  out,_,correct,wrong,truth,_=result(None,'none',res,g,dn,ep,False);truth=truth[0];freq=(truth[idx]!=0).sum(axis=1)
  for h in out:
   k=h['design'],h['percent_joint'];cc=correct[k][:,idx].sum(axis=-1);ww=wrong[k][:,idx].sum(axis=-1);v=cc.mean(axis=0);f=np.divide(v,freq,where=freq>0,out=np.full(len(freq),np.nan));d=dict(parent=ep[0],marker_A=ep[1],marker_B=ep[2],denominator=dn,filter='100_subsets_14_rebudgeted',design=k[0],percent_joint=k[1],partition='none',subsets=len(idx),donors=14,eligible_pairs=comb(14,2),masks=len(cc),mean_concordant_pairs=float(freq.mean()),mean_correct=float(v.mean()),min_subset_mean_correct=float(v.min()),max_subset_mean_correct=float(v.max()),mean_wrong=float(ww.mean()),mean_abstentions=float((91-cc-ww).mean()),mean_fraction_concordant=float(f.mean()),undefined_subsets=int((freq==0).sum()))
   if k[0]=='combined':d['delta_vs_joint_only']=float((cc-correct['subset',k[1]][:,idx].sum(axis=-1)).mean())
   rows.append(d)
 return rows

def inspect_endpoint(b,t,z,ep,parts,source):
 g=t[(t.parent==ep[0])&(t.marker_A==ep[1])&(t.marker_B==ep[2])];m=len(g)//2;keys=list(zip(g.donor,g.instrument));ensure(keys==list(it.product(sorted(t.donor.unique()),INSTR)),'runner order differs');zz=z[g.index];base=g[COLUMNS[-4:]].to_numpy()[:,:,None];masked=zz[...,None];choices=[(PARTS[0],base,masked)];
 if source is not None:
  atoms,d=build_atoms(g,ep,keys,zz,source);choices.extend([(PARTS[1],atoms.sum(axis=-1),d.sum(axis=-1)),(PARTS[2],atoms.sum(axis=-2),d.sum(axis=-2))]);
 rows=[];intervals=[];sub=[];un={};control={}
 for part,aa,w in choices:
  res=trial(aa,w,2*m);l,h,M,uu=res['exact',-1]
  if part==PARTS[0]:un=res
  else:
   ensure((un['exact',-1][0]<=l).all() and (un['exact',-1][1]>=h).all(),'exact no widening');
   for k in [('joint',40)]+[('subset',p) for p in PCT]:ensure(all(np.array_equal(a,b) for a,b in zip(un[k],res[k])),'different shared subset')
  for dn in ['parent_count','CD3_count']:
   dd,iv,good,bad,truth,cls=result(b,part,res,g,dn,ep,dn=='parent_count');intervals.extend(iv)
   if part==PARTS[0]:control[dn]={}
   for row in dd:
    k=row['design'],row['percent_joint']
    if part==PARTS[0]:control[dn][k]=(good[k],row['mean_width_pp'])
    basegood,width=control[dn][k];row['delta_vs_no_strata']=mean_count(good[k])-mean_count(basegood);row['width_delta_vs_no_strata_pp']=row['mean_width_pp']-width
    row['new_correct_vs_no_strata']=mean_count(good[k]&~basegood);row['lost_correct_vs_no_strata']=mean_count(basegood&~good[k]);
    if k[0]=='exact':ensure(not (basegood&~good[k]).any(),'exact loss')
   rows.extend(dd)
 if len(parts):sub=fixed_size(g,trial(base,masked,28),ep,parts)
 return rows,intervals,sub
