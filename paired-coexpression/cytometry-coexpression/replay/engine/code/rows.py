"""Exact reported-count projection, per-plot gate replay and checks; no threshold search."""
from names import *
import sys
from collections import Counter
S=L/'input';COV=['CD45','CD3','CD4','CD8','CCR7','CD45RA']
def authorize(st,freeze):
 ensure(st in BATCHES,'unknown cohort')
 if st=='R2':
  ensure(freeze is not None and Path(freeze)==L/'seal.json','no release');from seal import verify;verify()
 return True
def count(v):
 ensure(isinstance(v,str) and re.fullmatch('[0-9]+',v) and 0<=int(v)<10**9,'missing, fractional or invalid count');return int(v)
def make_plot(d,e):
 vals=[count(d.get(n)) for n in [CD3,pop(e[0])]+quad(*e)];ensure(0<vals[1]<=vals[0] and sum(vals[2:])==vals[1],'nonpositive, nested or nonclosing counts');return vals
def flag(x,rect):
 (a,b),lo,hi=rect;return (x[a]>=lo[0])&(x[a]<=hi[0])&(x[b]>=lo[1])&(x[b]<=hi[1])
def states(x,boxes,xy,ep,expected,diagnose=False):
 flags=np.stack([flag(x,boxes[n])[xy] for n in quad(*ep)]);s=flags.sum(axis=0);obs=flags.sum(axis=1).astype(int);diff=obs-expected
 if diagnose:return obs,diff,int((s==0).sum()),int((s>1).sum())
 ensure(np.all(s==1) and not diff.any(),'membership mismatch');return (3-flags.argmax(axis=0)).astype('uint8')
def values(u,coh):
 # CSV parser selects only sample/pop/count. Match logical CSV records from name pass.
 p=S/u['file'];ensure(p.name.startswith(coh+'_') and sha(p)==u['sha'],'bad count table');d=pd.read_csv(p,usecols=['sample','pop','count'],keep_default_na=False,dtype=str)[['sample','pop','count']]
 return d
def getrec(u):
 f=S/u['file'];ensure(sha(f)==u['sha'],'member change');return f.read_bytes()
def linked(u,d):
 ensure(u['sample'] in set(d['sample']),'unlinked count source');sel=d.loc[(d['sample']==u['sample'])&d['pop'].isin(gate_list())];ensure(not sel['pop'].duplicated().any(),'ambiguous path');ensure(all(u['row_ids'][x['pop']]==i+2 for i,x in sel.iterrows()),'table shifted');return dict(zip(sel['pop'],sel['count']))
def decode(b):
 head=header(b);ensure(head[0]=='custom','unexpected processing');f=flowio.FlowData(io.BytesIO(b));a=f.as_array(preprocess=False);ensure(np.isfinite(a).all() and a.shape==(f.event_count,f.channel_count),'event values');dtp='>f4' if head[2]=='4,3,2,1' else '<f4';a2=np.frombuffer(b,offset=f.header['data_start'],count=a.size,dtype=dtp).reshape(a.shape);ensure(np.array_equal(a,a2),'reader mismatch');channels={v['pnn']:j-1 for j,v in f.channels.items()};return {k:a[:,channels[v]] for k,v in AXES.items()}
def project(coh,dest,freeze=None,source=S):
 authorize(coh,freeze);ensure(source==S,'only fixed inputs');index=[z for z in read(S/'joins.json') if z['key'][0]==coh];t=pd.read_csv(S/'keys.csv',dtype=str,keep_default_na=False).query('study==@coh');g=t.set_index(ID);ensure(len(index)==2*len(t) and all(z['status']=='ok' for z in index),'structural missingness: stop whole runner');dest.mkdir(exist_ok=False);cache={};plots=[];qc=[];cachefiles={};diffrows=[];evt=dest/'events';evt.mkdir();allmarkers=[]
 for z in index:
  k=z['key'];st,don,sid,inst=k;keyID=[don,sid,inst] if coh=='FORT' else [coh+'_'+don,coh+'_'+sid,inst];m={a:x[0] for a,x in z['members'].items()};u=m['table'];ensure(key(u['sample'],'ungated')==tuple(k) and m['fcs']['member'].split('/')[-1]==u['sample'].replace('_ungated_','_cd3_'),'linkage');
  if u['file'] not in cache:cache[u['file']]=values(u,coh)
  sourcecounts=linked(u,cache[u['file']]);b=getrec(m['fcs']);f=flowio.FlowData(io.BytesIO(b),only_text=True);tot=f.event_count;x=decode(b);rs=rects(parse_pb(getrec(m['pb'])));record=g.loc[tuple(k[:3])];mask={p:flag(x,rs[pop(p)]) for p in PARENTS};overlap=int((mask['CD4']&mask['CD8']).sum());
  for p in PARENTS:
   xy=mask[p];a=np.column_stack([x[h][xy] for h in COV]).astype(np.float32);out={'C':a};good={};per={};checker={}
   for i,(va,vb) in enumerate(MARKERS):
    e=(p,va,vb);keyrow=keyID+list(e);q=dict(zip(COLUMNS[:6],keyrow));q.update(tvt=record.tvt,first=record['first'],parent_intersection=overlap,CD3_FCS=tot,events_replayed=int(xy.sum()),row_issue='',event_issue='');
    try:cs=make_plot(sourcecounts,e)
    except ValueError as err:q['row_issue']=str(err);qc.append(q);continue
    q['CD3_diff']=tot-cs[0];q['parent_diff']=int(xy.sum())-cs[1];actual,dif,miss,multi=states(x,rs,xy,e,cs[2:],True);q.update({'diff_'+k:int(v) for k,v in zip(COLUMNS[-4:],dif)});q.update(no_quad=miss,multi_quad=multi)
    if q['CD3_diff']:q['row_issue']='reported CD3 vs FCS mismatch'
    if not q['row_issue']:plots.append(keyrow+cs);per[i]=cs
    if q['row_issue'] or q['parent_diff'] or np.any(dif) or miss or multi:q['event_issue']='event replay mismatch'
    else:
     y=states(x,rs,xy,e,cs[2:]);out['y'+str(i)]=y;good[i]=y
    qc.append(q)
   for marker,i,j,posi,posj in [('CD27',0,1,2,1),('CD57',1,2,2,2)]:
    if i in per and j in per:
     uy=lambda c,k:c[2]+c[3 if k==2 else 4];x1,x2=uy(per[i],posi),uy(per[j],posj);cut1=rs[quad(p,*MARKERS[i])[0]][1][2-posi];cut2=rs[quad(p,*MARKERS[j])[0]][1][2-posj];mismatch=None if not {i,j}<=set(good) else int(np.count_nonzero((good[i]&posi!=0)!=(good[j]&posj!=0)));allmarkers.append([*keyID,p,marker,x1,x2,x1-x2,mismatch,cut1!=cut2,record.tvt,record['first']]);ensure(mismatch is None or mismatch>=abs(x1-x2),'replay failure')
   filename='_'.join([*keyID,p])+'.npz';np.savez(evt/filename,**out);cachefiles[filename]=sha(evt/filename)
 data=pd.DataFrame(plots,columns=COLUMNS);data.to_csv(dest/'all.csv',index=False);quality=pd.DataFrame(qc);quality.to_csv(dest/'qc.csv',index=False);check=pd.DataFrame(allmarkers,columns=COLUMNS[:4]+['marker','x1','x2','difference','event_mismatch','different_cuts','tvt','first']);check.to_csv(dest/'checks.csv',index=False)
 slices={'FORT':['prospective'],'R1':['train','validation','test'],'R2':['prospective']}[coh];sizes={}
 for split in slices:
  cohort=coh+('_'+split if coh=='R1' else '');ss=t[(t['first']=='True')&(t.tvt==split)];kk=set(ss.sID if coh=='FORT' else coh+'_'+ss.sID);sm=data[data.specimen.isin(kk)].copy();ensure(sm.donor.nunique()<=len(ss) and not sm.duplicated(COLUMNS[:6]).any(),'duplicate');sizes[cohort]=[len(ss),len(sm),int((sm.groupby('donor').size()==12).sum())];sm.to_csv(dest/(cohort+'_counts.csv'),index=False)
 if coh=='FORT':
  # Pilot reconstruction: ordered donor/specimen, Navios then LX, lineage, fixed plots.
  orig=data.sort_values(COLUMNS[:6],key=lambda s:-s.map({'navios':1,'lx':0}) if s.name=='instrument' else s)
  out=ROOT/'fort_pilot/input_counts.csv';orig.to_csv(out,index=False,mode='x',lineterminator='\n')
  ensure(sha(out)==read(ROOT/'frozen.json')['pilots']['FORT']['input_counts.csv'],'original FORT input ordering')
 store(dest/'audit.json',{'time':utc(),'rows':len(plots),'size':sizes,'event_shas':cachefiles,'output_hash':{p.name:sha(p) for p in dest.glob('*.csv')}});print(coh,sizes,'QC:',quality.groupby(['row_issue','event_issue']).size().to_dict());print('plot conflicts:',check.loc[check.difference!=0].groupby(['parent','marker','instrument'])['difference'].agg(['size','min','max']).to_dict('index'));print('cut discrepancies',int(check.different_cuts.sum()),'of',len(check),'replay available',check.event_mismatch.notna().sum(),flush=True)
if __name__=='__main__':
 for st in sys.argv[1:]:project(st,L/st,L/'seal.json' if st=='R2' else None)