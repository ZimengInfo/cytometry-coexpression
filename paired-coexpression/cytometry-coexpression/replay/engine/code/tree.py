"""Learn only from official R1 training first visits; fixed deployment as plain numeric rules."""
from rows import *
from sklearn.tree import DecisionTreeClassifier
PAR=dict(criterion='entropy',max_depth=6,min_samples_leaf=500,random_state=20261102)
def source_keys(t):
 v=t.loc[(t.study=='R1')&(t.tvt=='train')&(t['first']==True)].sort_values(['dID','sID']);ensure(not v.dID.duplicated().any() and not v.sID.duplicated().any(),'non-unique first visits');return list(zip('R1_'+v.dID,'R1_'+v.sID))
def labels(r,x):
 ensure(r['features']==COV and x.ndim==2 and x.shape[1]==len(COV) and x.dtype==np.float32 and np.isfinite(x).all(),'unknown target features');ids=np.zeros(len(x),dtype=np.int32);left,right,f,thr=map(np.asarray,[r[k] for k in ['left','right','feature','threshold']]);
 for _ in range(2):
  j=np.flatnonzero(left[ids]>=0);k=ids[j];ids[j]=np.where(x[j,f[k]].astype(float)<=thr[k],left[k],right[k])
 return np.column_stack([np.digitize(x[:,0].astype(float),np.array(r['CD45_quartiles']),right=True),ids])
def fit_one(x,y):
 ensure(x.ndim==2 and x.shape[1]==len(COV) and len(x)==len(y) and x.dtype==np.float32 and np.isfinite(x).all() and y.ndim==1 and y.dtype==np.uint8 and (y<4).all(),'source shape or label');model=DecisionTreeClassifier(**PAR).fit(x,y);t=model.tree_;
 r=dict(settings=PAR,features=COV,source_n=len(x),CD45_quartiles=np.quantile(x[:,0].astype(float),[.25,.5,.75],method='linear').tolist(),feature=t.feature.tolist(),threshold=t.threshold.tolist(),left=t.children_left.tolist(),right=t.children_right.tolist());z=labels(r,x);path=model.decision_path(x);ensure(path[np.arange(len(x)),z[:,1]].sum()==len(x),'source routing');ensure(1<=len(np.unique(z[:,1]))<=4,'over-depth');return r
def take(c,k,p,check):
 name='_'.join([*k,p])+'.npz';f=L/c/'events'/name;ensure(sha(f)==check[name],'event provenance');
 with np.load(f,allow_pickle=False) as z:return {v:z[v] for v in z.files}
def fit():
 ks=source_keys(pd.read_csv(S/'keys.csv',keep_default_na=False));ensure(len(ks)==50,'unexpected training set');info=read(L/'R1/audit.json');out={};
 for d,p in it.product(INSTR,PARENTS):
  refs=[take('R1',(a,b,d),p,info['event_shas']) for a,b in ks];x=np.vstack([z['C'] for z in refs]);
  for i,(a,b) in enumerate(MARKERS):
   v='y'+str(i);name='_'.join([d,p,a,b]);ensure(all(v in t for t in refs),'incomplete R1 reference');y=np.concatenate([t[v] for t in refs]);r=fit_one(x,y);out[name]=r;print(name,len(x),len(np.unique(labels(r,x)[:,1])),flush=True)
 store(L/'trees.json',dict(source='R1 training, first presentations',utc=utc(),ref_input=sha(L/'R1/audit.json'),keys=ks,trees=out))
if __name__=='__main__':fit()
