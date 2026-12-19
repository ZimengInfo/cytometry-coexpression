"""Ancillary development-motivated, non-tuned single-marker control. Never selects primary analysis."""
from pipeline import *
from tree import source_keys,COV
from rows import S

def cut(x):return np.quantile(x[:,COV.index('CCR7')].astype(float),[.25,.50,.75],method='linear').tolist()
def ccr(x,cuts):return np.digitize(x[:,COV.index('CCR7')].astype(float),cuts,right=True)
def prepare():
 ks=source_keys(pd.read_csv(S/'keys.csv',keep_default_na=False));refs=read(L/'trees.json');ensure(list(map(tuple,refs['keys']))==ks and all(COV[r['feature'][0]]=='CCR7' for r in refs['trees'].values()),'motivation or source mismatch');info=read(L/'R1/audit.json');q={}
 for d,p in it.product(INSTR,PARENTS):
  x=np.vstack([take('R1',(a,b,d),p,info['event_shas'])['C'] for a,b in ks]);q[d+'_'+p]=cut(x)
 store(L/'quartiles.json',dict(utc=utc(),variable='CCR7',basis=sha(L/'trees.json'),cuts=q));print('pre-R2 CCR7 groups fixed',len(q))
def disaggregate(u,w,rng):
 # Split fixed CD45 x tree x quadrant atoms into conditional CCR7 buckets; each multivariate hypergeometric is drawn via three scalar ones.
 def part(eligible,n):
  eligible=np.broadcast_to(eligible,n.shape+(4,));left=eligible.sum(axis=-1);k=n.copy();ret=np.zeros_like(eligible);ensure(((n>=0)&(n<=left)).all(),'invalid sub-allocation');
  for t in range(3):
   a=eligible[...,t];sel=(k>0)&(k<left)&(a>0)&(a<left);h=np.where(k==left,a,np.where(a==left,k,0));h[sel]=rng.hypergeometric(a[sel],left[sel]-a[sel],k[sel]);ret[...,t]=h;left-=a;k-=h
  ret[...,3]=k;ensure(((ret>=0)&(ret<=eligible)).all(),'invalid allocation');return ret
 sub=np.zeros((*w.shape,4),dtype=np.int64);sub[:,0]=part(u,w[:,0]);sub[:,1]=part(u-sub[:,0],w[:,1]);
 for t in range(2,8):sub[:,t]=part(sub[:,t%2],w[:,t])
 ensure(np.array_equal(sub.sum(axis=-1),w),'shared masks broken');return sub

def ccjob(arg):
 name,ep=arg;c,b=split(name);ref=source(name);t,z=read_counts(b);g=pick(t,ep);fixed_masks(t,z,ep,b);v=z[g.index];m=len(g)//2;cuts=read(L/'quartiles.json');ensure(cuts['basis']==sha(L/'trees.json'),'wrong basis');rng=np.random.default_rng([SEED+2,ENDS.index(ep)]);cc_rng=np.random.default_rng([SEED+4,ENDS.index(ep)]);arrays=[];observed=[];yname='y'+str(MARKERS.index(ep[1:]));
 for i,row in enumerate(g.itertuples()):
  file=take(c,(row.donor,row.specimen,row.instrument),row.parent,ref['shas']);x=file['C'];y=file[yname].astype(int);key='_'.join([row.instrument,*ep]);s=labels(ref['trees'][key],x);tr=np.unique(s[:,1],return_inverse=True)[1];q=ccr(x,cuts['cuts'][row.instrument+'_'+row.parent]);u=np.bincount((3-y)*64+s[:,0]*16+tr*4+q,minlength=256).reshape(4,4,4,4);w=allocate(u.sum(axis=-1),v[i],rng);j=disaggregate(u,w,cc_rng);arrays.append(u.sum(axis=(1,2)));observed.append(j.sum(axis=(3,4)))
 at=np.stack(arrays);obs=np.stack(observed);ensure(np.array_equal(at.sum(axis=-1),g[COLUMNS[-4:]].to_numpy()) and np.array_equal(obs.sum(axis=-1),v),'unpaired');res=trial(at,obs,2*m);global_res=trial(g[COLUMNS[-4:]].to_numpy()[:,:,None],v[...,None],2*m);out=[];iv=[]
 for dn in ['parent_count','CD3_count']:
  one,coverage,gg,err,truth,cls=result(b,'CCR7_4',res,g,dn,ep,dn=='parent_count');nos,_,ng,_,_,_=result(b,'none',global_res,g,dn,ep,False);iv.extend(coverage)
  for r,b0 in zip(one,nos,strict=True):
   k=r['design'],r['percent_joint'];r['delta_vs_no_strata']=r['mean_correct']-b0['mean_correct'];r['width_delta_vs_no_strata_pp']=r['mean_width_pp']-b0['mean_width_pp'];r['new_correct_vs_no_strata']=mean_count(gg[k]&~ng[k]);r['lost_correct_vs_no_strata']=mean_count(ng[k]&~gg[k]);
   if k[0]=='exact':ensure(not r['lost_correct_vs_no_strata'],'nonmonotone refinement')
   if k[0] in ['subset','joint']:ensure(np.array_equal(cls[k],compare(global_res[k][0],global_res[k][1],g[dn].to_numpy())),'inconsistent subset')
  out.extend(one)
 print('CCR7 checked',name,ep,flush=True);return out,iv

def run(names,workers):
 jobs=[]
 for name in names:
  ensure(name!='R1_train','no evaluation on training');source(name);(L/('strong_'+name)).mkdir();jobs.extend((name,e) for e in ENDS)
 with ProcessPoolExecutor(max_workers=workers) as pool:
  for (name,ep),(q,v) in zip(jobs,pool.map(ccjob,jobs),strict=True):
   for f,records in [('design',q),('coverage',v)]:pd.DataFrame(records).to_csv(L/('strong_'+name)/(f+str(ENDS.index(ep))+'.csv'),index=False)
 for name in names:
  d=L/('strong_'+name)
  for f,n in [('design',24),('coverage',11)]:
   df=pd.concat([pd.read_csv(d/(f+str(i)+'.csv')) for i in range(len(ENDS))]);ensure(len(df)==6*n,'partial');df.to_csv(d/(f+'.csv'),index=False)
  store(d/'complete.json',{'utc':utc(),'files':{p.name:sha(p) for p in d.iterdir()}});print('CCR7 complete',name,flush=True)
if __name__=='__main__':
 if sys.argv[1]=='prepare':prepare()
 else:run(sys.argv[2:],int(sys.argv[1]))
