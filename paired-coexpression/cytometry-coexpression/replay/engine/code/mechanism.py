"""Algebraic diagnostic: distinguish zero lower bounds from failure of positive bounds to separate."""
from pipeline import *
from strong import ccr

def account(low,high,pp,den):
 truth=compare(pp,pp,den)[0];det=compare(low,high,den)[0];ii,jj=np.triu_indices(len(den)//2,1);ok=truth!=0;up=np.where(truth==1,ii,jj);ix=np.where(truth==1,jj,ii);lower=low.reshape(-1,2)[up];upper=high.reshape(-1,2)[ix];scale=den.reshape(-1,2);sep=lower*scale[ix]>upper*scale[up];zero=lower==0
 ensure((~(det!=0)|(truth==det)).all() and np.array_equal(det!=0,sep.all(axis=1)&ok),'certificate check');v=dict(same_order=int(ok.sum()),separated=int(np.count_nonzero(det)),higher_zero_lower=int((zero.any(axis=1)&ok).sum()),higher_both_zero_lower=int((zero.all(axis=1)&ok).sum()),positive_lower_but_overlap=int((~zero.any(axis=1)&~sep.all(axis=1)&ok).sum()),only_navios_separates=int((ok&sep[:,0]&~sep[:,1]).sum()),only_lx_separates=int((ok&~sep[:,0]&sep[:,1]).sum()),neither_separates=int((ok&~sep.any(axis=1)).sum()))
 ensure(v['higher_zero_lower']+v['positive_lower_but_overlap']==v['same_order']-v['separated']==v['only_navios_separates']+v['only_lx_separates']+v['neither_separates'],'accounting error');return v

def assess(name):
 c,b=split(name);ref=source(name);t=pd.read_csv(b/'input_counts.csv');out=[];parts=['none'] if not ref else [*PARTS,'CCR7_4'];cut=read(L/'quartiles.json')['cuts'];vv=pd.concat([pd.read_csv(L/(prefix+name)/'design.csv') for prefix in (['analysis_','strong_'] if ref else ['analysis_'])]);ids=['parent','marker_A','marker_B','denominator','partition'];vv=vv[vv.design=='exact'].set_index(ids)
 for e in ENDS:
  g=pick(t,e);ensure(list(zip(g.donor,g.instrument))==list(it.product(sorted(g.donor.unique()),INSTR)),'order');lo={p:[] for p in parts};hi={p:[] for p in parts};tag='y'+str(MARKERS.index(e[1:]));gates={p:[] for p in parts}
  for row in g.itertuples():
   if ref:
    v=take(c,(row.donor,row.specimen,row.instrument),row.parent,ref['shas']);y=v[tag];x=v['C'];key='_'.join([row.instrument,*e]);s=labels(ref['trees'][key],x);splits={'CD45_4':s[:,0],'tree_depth2':s[:,1],'CCR7_4':ccr(x,cut[row.instrument+'_'+row.parent])}
   for part in parts:
    if part=='none':V=np.array([[row.nn,row.np,row.pn,row.pp]])
    else:
     iy=np.unique(splits[part],return_inverse=True)[1];V=np.bincount(4*iy+y,minlength=16).reshape(4,4);ensure(np.array_equal(V.sum(axis=0),[row.nn,row.np,row.pn,row.pp]),'wrong signs')
    # Equivalent sharp expressions: L=sum(max(0,pp-nn)); U=sum(pp+min(np,pn)).
    lo[part].append(int(np.maximum(0,V[:,3]-V[:,0]).sum()));hi[part].append(int((V[:,3]+np.minimum(V[:,1],V[:,2])).sum()));gates[part].append(int(np.count_nonzero(V.sum(axis=1))))
  for dn,part in it.product(['parent_count','CD3_count'],parts):
   l=np.array(lo[part])[:,None];h=np.array(hi[part])[:,None];pp=g.pp.to_numpy()[:,None];den=g[dn].to_numpy();v=account(l,h,pp,den);w=vv.loc[(*e,dn,part)];ensure(v['same_order']==w.same_order and v['separated']==w.mean_correct and (l==0).sum()==w.exact_zero_lower and abs((100*(h-l)/den[:,None]).mean()-w.mean_width_pp)<1e-10,'independent bounds check');out.append(dict(zip(ids,[*e,dn,part]),**v,nonempty_strata=sum(gates[part]),min_nonempty_per_frame=min(gates[part]),max_nonempty_per_frame=max(gates[part])))
 return pd.DataFrame(out)
