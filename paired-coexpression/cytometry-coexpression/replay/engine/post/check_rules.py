from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'code'))
from intake import *
from seal import verify,I
from names import parse_pb,rects,pop,AXES,quad
from sklearn.tree import DecisionTreeClassifier
from concurrent.futures import ProcessPoolExecutor
import flowio
FEATURES=['CD45','CD3','CD4','CD8','CCR7','CD45RA']

def refit(d,p):
 ensure(d in INSTR and p in PARENTS,'invalid engine, holdout or parent');verify();trees=read(L/'trees.json');t=pd.read_csv(I/'keys.csv');ks=t[(t.study=='R1')&t['first']&t.tvt.eq('train')].sort_values(ID);eligible=[('R1',x.dID,x.sID,d) for x in ks.itertuples()];ensure(trees['keys']==[['R1_'+a,'R1_'+b] for _,a,b,_ in eligible] and len(eligible)==50,'first split');j={tuple(x['key']):x['members'] for x in read(I/'joins.json')};xx=[];yy=[]
 for k in eligible:
  m=j[k];x=m['fcs'][0];raw=(I/x['file']).read_bytes();ensure(sha(raw)==x['sha'],'training member');f=flowio.FlowData(io.BytesIO(raw),only_text=True);text=f.text;crd=[text['p'+str(i)+'n'] for i in range(1,f.channel_count+1)];vals=np.frombuffer(raw,dtype='<f4' if text['byteord']=='1,2,3,4' else '>f4',offset=f.header['data_start'],count=f.event_count*f.channel_count).reshape(f.event_count,-1).astype(float);vec={n:vals[:,crd.index(ax)] for n,ax in AXES.items()};boxes=rects(parse_pb((I/m['pb'][0]['file']).read_bytes()));axes,lo,hi=boxes[pop(p)];sel=np.logical_and.reduce([(vec[a]>=l)&(vec[a]<=h) for a,l,h in zip(axes,lo,hi)]);X=np.column_stack([vec[v][sel] for v in FEATURES]);Y=[]
  for a,b in MARKERS:
   _,(ca,cb),_=boxes[quad(p,a,b)[0]];ensure(not np.any(vec[a][sel]==ca) and not np.any(vec[b][sel]==cb),'on gate');Y.append(2*(vec[a][sel]>ca).astype(np.uint8)+(vec[b][sel]>cb))
  xx.append(X);yy.append(np.column_stack(Y))
 X=np.vstack(xx);Y=np.vstack(yy);qs=np.percentile(X[:,[0,4]],[25,50,75],axis=0);ensure(np.array_equal(qs[:,1],read(L/'quartiles.json')['cuts'][d+'_'+p]),'CCR7 rule');
 for i,(a,b) in enumerate(MARKERS):
  m=DecisionTreeClassifier(criterion='entropy',max_depth=6,min_samples_leaf=500,random_state=20261102).fit(X,Y[:,i]).tree_;f=trees['trees']['_'.join([d,p,a,b])];ensure(len(X)==f['source_n'] and f['features']==FEATURES and np.array_equal(qs[:,0],f['CD45_quartiles']),'CD45 or features');ensure(all(np.array_equal(y,f[k]) for k,y in [('threshold',m.threshold),('feature',m.feature),('left',m.children_left),('right',m.children_right)]),'frozen tree mismatch')
 return dict(instrument=d,parent=p,trees=3,events=len(X),train_donors=len(eligible),shared_features=len(FEATURES))
if __name__=='__main__':
 with ProcessPoolExecutor(4) as pool:x=[p.result() for p in [pool.submit(refit,d,p) for d,p in it.product(INSTR,PARENTS)]]
 store(L/'rules_verified.json',dict(utc=utc(),rows=x,script=sha(Path(__file__))));print('Recreated all source-only rules from float bytes',x)
