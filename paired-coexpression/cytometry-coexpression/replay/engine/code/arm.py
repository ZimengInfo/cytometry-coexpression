"""Fixed exposure totals -> stratum count intervals, intersection and pair directions."""
from masks import *
from tree import ENDS,take,labels
from math import comb

def read_counts(b):
 t=pd.read_csv(b/'input_counts.csv',dtype={'donor':str,'specimen':str});ensure(list(t)==COLUMNS and not t.duplicated(COLUMNS[:6]).any(),'bad runner input');m=t.donor.nunique();ensure(len(t)==m*12 and len(t[['donor','specimen']].drop_duplicates())==t.specimen.nunique()==m,'incomplete crosswalk');v=draws(t[COLUMNS[-4:]].to_numpy());return t,v

def trial(atoms,z,frames):
 # atoms[frame, ++/+-/-+/--, stratum]; z[frame, mask, draw, quadrant, stratum].
 N=atoms.sum(axis=1)[:,None,:];total=N.sum(axis=-1);G=int((N>0).sum());ensure(z.shape==(len(atoms),REPS,8,4,N.shape[2]),'mask layout');ensure(N.shape[2]==1 or frames==len(N),'fixed-size diagnostic only for global controls');
 if N.shape[2]==1:G=frames
 first=z[:,:,0];second=z[:,:,1];n=2*total//5;out={};T=atoms[:,None];A=T[:,:,0]+T[:,:,1];B=T[:,:,0]+T[:,:,2];out['exact',-1]=(*combine(N,A,A,B,B),0,0)
 def u(x):return x[:,:,0]+x[:,:,1]
 def v(x):return x[:,:,0]+x[:,:,2]
 def q(x):return x[:,:,0].sum(axis=-1)
 def check(x,sz):ensure(np.array_equal(x.sum(axis=(2,3)),np.broadcast_to(sz,x.shape[:2])) and (x>=0).all() and (x<=T).all(),'invalid measured groups')
 check(first,n);check(second,n);ensure(((first+second)<=T).all(),'split overlap');na=first.sum(axis=2);nb=second.sum(axis=2);M=2*G;al,ah=limits(N,na,u(first),M);bl,bh=limits(N,nb,v(second),M)
 def uns(na,nb):return int((((na==0).astype(int)+(nb==0))*(N>0)).sum())
 out['split',0]=(*combine(N,al,ah,bl,bh),M,uns(na,nb));out['joint',40]=(*limits(total,n,q(first),frames),frames,0)
 M=2*G+frames;al,ah=limits(N,na,u(first),M)
 for j,p in enumerate(PCT):
  z1,z2=z[:,:,2+2*j],z[:,:,3+2*j];nj=total*p//100;check(z1,nj);check(z2,nj);ensure((z1<=first).all() and (z2<=second).all(),'partial overlap');b=second-z2+z1;check(b,n);nb=b.sum(axis=2);bl,bh=limits(N,nb,v(b),M);ql,qh=limits(total,nj,q(z1),M);lo,hi=combine(N,al,ah,bl,bh);zq=int((nj==0).sum()*REPS)
  out['combined',p]=(np.maximum(lo,ql),np.minimum(hi,qh),M,uns(na,nb)+zq);out['joint_at_combined_tail',p]=(ql,qh,M,zq);out['subset',p]=(*limits(total,nj,q(z1),frames),frames,zq)
 return out

def compare(lo,hi,den):
 # donor-major, two adjacent instruments; no decision allowed for empty intersections
 n=len(den)//2;ii,jj=np.triu_indices(n,1);d=den[:,None].reshape(n,2,1);v=(lo<=hi).reshape(n,2,-1);lo=lo.reshape(n,2,-1);hi=hi.reshape(n,2,-1)
 y=(lo[ii]*d[jj]>hi[jj]*d[ii]).astype(int)-(lo[jj]*d[ii]>hi[ii]*d[jj]).astype(int)
 out=np.where((v[ii]&v[jj]).all(axis=1)&(y[:,0]==y[:,1]),y[:,0],0);return out.T
