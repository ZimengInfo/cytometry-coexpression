from __future__ import annotations
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1');os.environ.setdefault('OMP_NUM_THREADS','1')
from pathlib import Path
import sys,json,zipfile,io,hashlib,time,csv
import numpy as np
from sklearn.tree import DecisionTreeClassifier

import argparse
from incomplete_panel_cytometry._execution import external_output
_packaging_parser=argparse.ArgumentParser(description='Recovered original study driver; scientific execution requires explicit external inputs/output. Packaging checks use --help only.')
_packaging_parser.add_argument('--output-dir',required=True)
_packaging_parser.add_argument('--archive',required=True)
_packaging_args=_packaging_parser.parse_args()
_PACKAGING_OUTPUT=external_output(_packaging_args.output_dir,Path(__file__).resolve().parents[2])

ROOT=Path(__file__).resolve().parent
from incomplete_panel_cytometry.bounds_v2.stratified_bounds import observation_constraints,closed_bound,compatible_bounds,count_limits,project_odds
P=json.loads((ROOT/'EXECUTION_PROTOCOL.json').read_text());OUT=_PACKAGING_OUTPUT;OUT.mkdir(exist_ok=True)
sha=lambda x:hashlib.sha256(x).hexdigest()
def save(name,rows):
 with (OUT/name).open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def unpack(z,name):
 bb=z.read(name)
 with np.load(io.BytesIO(bb),allow_pickle=False) as f:dd={k:f[k] for k in f.files}
 return dd,sha(bb)

def truncated_ids(tree,X,depth):
 tr=tree.tree_;ids=np.zeros(len(X),dtype=int)
 for _ in range(depth):
  internal=tr.children_left[ids]!=-1
  jj=np.flatnonzero(internal)
  feat=tr.feature[ids[jj]]
  left=X[jj,feat]<=tr.threshold[ids[jj]]
  ids[jj]=np.where(left,tr.children_left[ids[jj]],tr.children_right[ids[jj]])
 return ids

def all_partitions(tree,X,edges):
 return [np.zeros(len(X),dtype=int),np.digitize(X[:,0],edges,right=True)]+[truncated_ids(tree,X,d) for d in [2,4,6]]

start=time.perf_counter();results=[];pointrows=[];truthrows=[];receipts=[];oracle=[];obsrows=[]
with zipfile.ZipFile(_packaging_args.archive) as z:
 prep=json.loads(z.read('data/PREPARED_ACQUISITIONS.json'))
 ref,refsha=unpack(z,'data/prepared/COMMON_REFERENCE.npz');assert refsha==prep['bank_sha256']
 X=ref['reference'][:,:7];Y=(ref['reference'][:,7:]>ref['cuts']).astype(np.int8)
 assert not np.isin(ref['source_acquisition'],P['targets']).any()
 tree=DecisionTreeClassifier(**{k:v for k,v in P['source_tree'].items() if k!='class_target'})
 tree.fit(X,2*Y[:,0]+Y[:,1])
 # Serialize plain tree structure; no pickle needed in results.
 treerec={'reference_sha256':refsha,'n_source':len(X),'source_ids':sorted(np.unique(ref['source_acquisition']).tolist()),
          'feature':tree.tree_.feature.tolist(),'threshold':tree.tree_.threshold.tolist(),
          'children_left':tree.tree_.children_left.tolist(),'children_right':tree.tree_.children_right.tolist(),
          'partition_settings':P['source_tree'],'protocol_sha256':sha((ROOT/'EXECUTION_PROTOCOL.json').read_bytes())}
 (OUT/'SOURCE_TREE_FROZEN.json').write_text(json.dumps(treerec,indent=2))
 source_groups=all_partitions(tree,X,ref['cd45_edges']);globalc=np.bincount(2*Y[:,0]+Y[:,1],minlength=4)+.5
 globalodds=globalc[0]*globalc[3]/(globalc[1]*globalc[2])
 frames={};rng=np.random.default_rng(P['mask_seed'])
 for sid in P['targets']:
  cp,csha=unpack(z,'data/permitted/'+sid+'.npz');truth,tsha=unpack(z,'data/evaluator_only/'+sid+'.npz')
  assert csha==prep['samples'][sid]['permitted_sha256']
  np.testing.assert_array_equal(cp['query_row_index'],truth['query_row_index'])
  C=cp['query_c'];N=len(C);u=(truth['U']>ref['cuts'][0]).astype(np.int8);v=(truth['V']>ref['cuts'][1]).astype(np.int8)
  rawg=all_partitions(tree,C,ref['cd45_edges']);levels=[];gs=[];sourcecounts=[]
  for g,sg in zip(rawg,source_groups):
   labels,gg=np.unique(g,return_inverse=True);gs.append(gg);levels.append(labels)
   cnt=[]
   for lab in labels:cnt.append(np.bincount(2*Y[sg==lab,0]+Y[sg==lab,1],minlength=4))
   sourcecounts.append(np.asarray(cnt))
  frames[sid]=(gs,u,v)
  receipts.append(dict(acquisition=sid,N=N,permitted_sha256=csha,truth_sha256=tsha,
                        partition_cells=[int(g.max())+1 for g in gs],partition_sha256=sha(np.column_stack(gs).tobytes())))
  n=int(.4*N)
  for rep in range(P['masks']):
   ind=rng.permutation(N);iu=ind[:n];iv=ind[n:2*n]
   rows,points,meta=observation_constraints(gs,iu,iv,u[iu],v[iv],.05)
   obshash=sha(json.dumps(rows,sort_keys=True).encode())
   if rep==0:obsrows.extend([dict(acquisition=sid,mask=rep,**rr) for rr in rows])
   prev=(0.,1.)
   for pid,name in enumerate(P['partitions']):
    own=[r for r in rows if r['partition']==pid];lo,hi=closed_bound(own,N)
    # Per-partition analytic reference; full atom LP must give the same bounds.
    base=compatible_bounds(gs,own)
    if base['status']!='ok' or max(abs(base['lower']-lo),abs(base['upper']-hi))>2e-8:raise AssertionError('Analytical parity')
    out=compatible_bounds(gs,rows,through=pid)
    if out['status']=='ok':
     if out['lower']<prev[0]-2e-8 or out['upper']>prev[1]+2e-8:raise AssertionError('Nested bounds expanded')
     prev=(out['lower'],out['upper'])
    results.append(dict(acquisition=sid,mask=rep,stage=name,stage_index=pid,frame_n=N,alpha=.05,
                        n_intervals=meta['scalar_intervals'],single_partition_lower=lo,single_partition_upper=hi,
                        single_partition_width=hi-lo,analytical_parity_delta=max(abs(base['lower']-lo),abs(base['upper']-hi)),
                        count_receipt=obshash,**out))
    s=points[pid];a=(s['kU']+.5)/(s['nU']+1);b=(s['kV']+.5)/(s['nV']+1);w=s['N']/N
    rr=sourcecounts[pid]+.5;od=rr[:,0]*rr[:,3]/(rr[:,1]*rr[:,2])
    estimates={'conditional_independence':a*b,'constant_reference_odds':project_odds(a,b,globalodds),
               'stratum_reference_odds':project_odds(a,b,od),'source_joint':rr[:,3]/rr.sum(axis=1)}
    for method,est in estimates.items():pointrows.append(dict(acquisition=sid,mask=rep,partition=name,method=method,estimate=float(w@est)))
   jointk=int(np.sum(u[iu]*v[iu]));l,h=count_limits(np.array([jointk]),np.array([N]),np.array([n]),.025)
   results.append(dict(acquisition=sid,mask=rep,stage='direct_joint_40pct',stage_index=5,frame_n=N,alpha=.05,n_intervals=1,
                       single_partition_lower=l[0]/N,single_partition_upper=h[0]/N,single_partition_width=(h[0]-l[0])/N,
                       analytical_parity_delta=0.,count_receipt=sha(str(jointk).encode()),status='ok',lower=l[0]/N,upper=h[0]/N,
                       width=(h[0]-l[0])/N,n_variables=0,n_atoms=0,max_residual=0.))
   if rep%10==9:print(sid,'mask',rep+1,'completed',flush=True)
  print(sid,'predictions and bounds fixed',flush=True)
 # Freeze all prediction and interval outputs before computing aggregate scoring.
 save('BOUNDS_FROZEN.csv',results);save('POINT_ESTIMATES_FROZEN.csv',pointrows);save('OBSERVED_COUNT_EXAMPLE.csv',obsrows)
 (OUT/'OUTPUT_FREEZE.json').write_text(json.dumps({'bounds_sha256':sha((OUT/'BOUNDS_FROZEN.csv').read_bytes()),'points_sha256':sha((OUT/'POINT_ESTIMATES_FROZEN.csv').read_bytes()),'inputs':receipts},indent=2))
 for sid,(gs,u,v) in frames.items():
  N=len(u);f=float(np.mean(u*v));truthrows.append(dict(acquisition=sid,N=N,count=int(np.sum(u*v)),frequency=f))
  for pid,name in enumerate(P['partitions']):
   g=gs[pid];G=int(g.max())+1;ng=np.bincount(g,minlength=G);uu=np.bincount(g,weights=u,minlength=G).astype(int);vv=np.bincount(g,weights=v,minlength=G).astype(int)
   lower=np.maximum(0,uu+vv-ng).sum()/N;upper=np.minimum(uu,vv).sum()/N
   oracle.append(dict(acquisition=sid,partition=name,groups=G,lower=lower,upper=upper,width=upper-lower))
  for r in results:
   if r['acquisition']==sid:r.update(truth=f,covered=r['status']=='ok' and r['lower']-1e-8<=f<=r['upper']+1e-8)
  for r in pointrows:
   if r['acquisition']==sid:r.update(truth=f,signed_error_pp=100*(r['estimate']-f),abs_error_pp=100*abs(r['estimate']-f))
save('BOUNDS_EVALUATION.csv',results);save('POINT_EVALUATION.csv',pointrows);save('EXACT_MARGIN_DIAGNOSTICS.csv',oracle);save('FRAME_TRUTHS.csv',truthrows)
import pandas as pd
b=pd.DataFrame(results);p=pd.DataFrame(pointrows)
s=b.groupby(['acquisition','stage','stage_index'],sort=False).agg(masks=('mask','size'),covered=('covered','sum'),mean_width=('width','mean'),mean_lower=('lower','mean'),mean_upper=('upper','mean'),max_width=('width','max'),mean_single_width=('single_partition_width','mean')).reset_index()
s.to_csv(OUT/'BOUND_SUMMARY.csv',index=False)
p.groupby(['acquisition','partition','method'],sort=False).agg(mean_abs_error_pp=('abs_error_pp','mean'),signed_error_pp=('signed_error_pp','mean')).reset_index().to_csv(OUT/'POINT_SUMMARY.csv',index=False)
(OUT/'RUN_RECEIPT.json').write_text(json.dumps({'elapsed_seconds':time.perf_counter()-start,'bound_rows':len(results),'point_rows':len(pointrows),'one_source_tree_fit':True,'new_HGB_or_neural_fit':False,'source_protocol':P,'inputs':receipts},indent=2))
print(s.to_string(index=False));print('COMPLETE',time.perf_counter()-start,flush=True)
