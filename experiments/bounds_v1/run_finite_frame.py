import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1');os.environ.setdefault('OMP_NUM_THREADS','1')
from pathlib import Path
import json,sys,csv,hashlib,time
import numpy as np

import argparse
from incomplete_panel_cytometry._execution import external_output
_packaging_parser=argparse.ArgumentParser(description='Recovered original study driver; scientific execution requires explicit external inputs/output. Packaging checks use --help only.')
_packaging_parser.add_argument('--output-dir',required=True)
_packaging_args=_packaging_parser.parse_args()
_PACKAGING_OUTPUT=external_output(_packaging_args.output_dir,Path(__file__).resolve().parents[2])

ROOT=Path(__file__).resolve().parent
from incomplete_panel_cytometry.bounds_v1.panel_bounds import states,index_on,marginal,query_bounds,Panel
from incomplete_panel_cytometry.bounds_v1.finite_frame import finite_frame_panels
OUT=_PACKAGING_OUTPUT;P=json.loads((ROOT/'FINITE_FRAME_PROTOCOL.json').read_text())
receipt={'protocol_sha256':hashlib.sha256((ROOT/'FINITE_FRAME_PROTOCOL.json').read_bytes()).hexdigest(),
         'extension_code_sha256':hashlib.sha256((Path(__import__('incomplete_panel_cytometry.bounds_v1.finite_frame',fromlist=['finite_frame_panels']).__file__)).read_bytes()).hexdigest(),
         'lp_code_sha256':hashlib.sha256((Path(__import__('incomplete_panel_cytometry.bounds_v1.panel_bounds',fromlist=['Panel']).__file__)).read_bytes()).hexdigest(),'status':'started'}
(OUT/'FINITE_FRAME_RECEIPT.json').write_text(json.dumps(receipt,indent=2))
start=time.perf_counter();rng=np.random.default_rng(P['seed'])
st=states((0,1,2,3))
def independent(a):return np.prod(np.where(st,np.array(a),1-np.array(a)),axis=1)
laws={'independent':independent([.3,.45,.5,.4]),
      'mixture':.75*independent([.1,.2,.15,.25])+.25*independent([.9,.8,.85,.75]),
      'even_parity':np.array([.125 if sum(x)%2==0 else 0 for x in st])}
scopes=[tuple(s) for s in P['panels']];qs=[tuple(q) for q in P['queries']];N=P['frame_size']
rows=[];reps=[];summ=[];parity=[];frames={}
for name,p in laws.items():
    frame=st[rng.choice(16,size=N,p=p)]
    full=np.bincount(index_on((0,1,2,3),(0,1,2,3),frame),minlength=16)/N
    true_ms=[marginal(full,4,s) for s in scopes]
    truth=[float(marginal(full,4,q)[-1]) for q in qs]
    oracle=[query_bounds([Panel.exact(s,m) for s,m in zip(scopes,true_ms)],q) for q in qs]
    frames[name]={'state_counts':(full*N).round().astype(int).tolist(),'query_truth':truth}
    for n in P['events_per_panel']:
        local=[];meta=[]
        for r in range(P['replications']):
            ids=rng.permutation(N)
            counts=[np.bincount(index_on((0,1,2,3),s,frame[ids[j*n:(j+1)*n]]),minlength=1<<len(s)) for j,s in enumerate(scopes)]
            ps,info=finite_frame_panels(scopes,counts,N,P['alpha'])
            input_covers=all(np.all(m>=v.lower-1e-14) and np.all(m<=v.upper+1e-14) for m,v in zip(true_ms,ps))
            allcover=True;nonempty=True
            for k,q in enumerate(qs):
                ans=query_bounds(ps,q);ok=ans['status']=='ok';nonempty&=ok
                cover=ok and ans['lower']-1e-8<=truth[k]<=ans['upper']+1e-8
                allcover&=cover
                if input_covers and not cover:raise AssertionError('Theoretical containment violated')
                if r==0:
                    ref=query_bounds(ps,q,mode='full')
                    difference=max(abs(ans[z]-ref[z]) for z in ['lower','upper'])
                    if difference>2e-8:raise AssertionError('Reference discrepancy')
                    parity.append({'law':name,'n':n,'query':str(q),'max_difference':difference})
                row={'law':name,'n_per_panel':n,'replicate':r,'query':','.join(map(str,q)),
                     'full_frame_truth':truth[k],'lower':ans['lower'],'upper':ans['upper'],
                     'width':ans.get('width'),'status':ans['status'],'covers_frame_truth':cover,
                     'panel_region_contains_frame_marginals':input_covers,'oracle_width':oracle[k]['width']}
                rows.append(row);local.append(row)
            m={'law':name,'n_per_panel':n,'replicate':r,'all_query_coverage':allcover,
               'nonempty':nonempty,'panel_region_contains_frame_marginals':input_covers}
            reps.append(m);meta.append(m)
        for q in qs:
            v=[r for r in local if r['query']==','.join(map(str,q))]
            summ.append({'law':name,'n_per_panel':n,'query':','.join(map(str,q)),
                         'covered':sum(x['covers_frame_truth'] for x in v),'replications':len(v),
                         'mean_width':float(np.mean([x['width'] for x in v if x['status']=='ok'])),
                         'oracle_width':v[0]['oracle_width'],
                         'all_query_covered':sum(x['all_query_coverage'] for x in meta),
                         'panel_region_covered':sum(x['panel_region_contains_frame_marginals'] for x in meta)})
        print(name,n,'complete',flush=True)
for name,tab in [('FINITE_FRAME_RESULTS.csv',rows),('FINITE_FRAME_REPLICATES.csv',reps),('FINITE_FRAME_SUMMARY.csv',summ),('FINITE_FRAME_PARITY.csv',parity)]:
    with open(OUT/name,'w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(tab[0]));w.writeheader();w.writerows(tab)
(OUT/'FIXED_SYNTHETIC_FRAMES.json').write_text(json.dumps(frames,indent=2))
receipt.update(status='complete',elapsed_seconds=time.perf_counter()-start)
(OUT/'FINITE_FRAME_RECEIPT.json').write_text(json.dumps(receipt,indent=2));print(receipt,flush=True)
