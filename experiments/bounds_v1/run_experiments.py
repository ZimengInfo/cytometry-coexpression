from __future__ import annotations
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1');os.environ.setdefault('OMP_NUM_THREADS','1')
from pathlib import Path
import sys,json,csv,hashlib,platform,time
import numpy as np
import scipy

import argparse
from incomplete_panel_cytometry._execution import external_output
_packaging_parser=argparse.ArgumentParser(description='Recovered original study driver; scientific execution requires explicit external inputs/output. Packaging checks use --help only.')
_packaging_parser.add_argument('--output-dir',required=True)
_packaging_args=_packaging_parser.parse_args()
_PACKAGING_OUTPUT=external_output(_packaging_args.output_dir,Path(__file__).resolve().parents[2])

ROOT=Path(__file__).resolve().parent

from incomplete_panel_cytometry.bounds_v1.panel_bounds import Panel,query_bounds,marginal,simultaneous_count_panels,states
OUT=_PACKAGING_OUTPUT

def savecsv(name,rows):
    if not rows:raise ValueError('No rows')
    with open(OUT/name,'w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def law_independent(probs):
    s=states(tuple(range(len(probs))))
    return np.prod(np.where(s,np.asarray(probs),1-np.asarray(probs)),axis=1)

def mixed_marginal(scope,d):
    a=.08+.22*np.arange(d)/max(1,d-1)
    b=.9-.2*np.arange(d)/max(1,d-1)
    return .65*law_independent(a[list(scope)])+.35*law_independent(b[list(scope)])

def summarize_result(r):
    return {k:r[k] for k in ['status','lower','upper']}

protocol=json.loads((ROOT/'EXPERIMENT_PROTOCOL.json').read_text())
receipt={'protocol_sha256':hashlib.sha256((ROOT/'EXPERIMENT_PROTOCOL.json').read_bytes()).hexdigest(),
         'code_sha256':hashlib.sha256((Path(__import__('incomplete_panel_cytometry.bounds_v1.panel_bounds',fromlist=['Panel']).__file__)).read_bytes()).hexdigest(),
         'runner_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
         'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__,
         'platform':platform.platform(),'stage':'start'}
(OUT/'RUN_RECEIPT.json').write_text(json.dumps(receipt,indent=2))
start=time.perf_counter()
# Solver warm-up: excluded from runtime tables.
query_bounds([Panel.exact((0,),[.5,.5])],(0,))

p=np.array([.34,.06,.04,.06,.06,.04,.06,.34])
demos={}
for name,scopes in [('complete',[(0,1,2)]),('two_overlap',[(0,1),(1,2)]),('singles',[(0,),(1,),(2,)])]:
    ps=[Panel.exact(s,marginal(p,3,s)) for s in scopes]
    demos[name]=query_bounds(ps,(0,1,2),return_witness=True)
demos['truth']=float(p[-1])
demos['all_pairwise_uniform']=query_bounds([Panel.exact(s,[.25]*4) for s in [(0,1),(0,2),(1,2)]],(0,1,2),return_witness=True)
demos['incompatible_cycle']=query_bounds([Panel.exact((0,1),[.4,.1,.1,.4]),Panel.exact((1,2),[.4,.1,.1,.4]),Panel.exact((0,2),[.1,.4,.4,.1])],(0,1,2))
# Explicit two incompatible empirical shared-marker proportions with a coherent sampling interpretation.
cs=[[20,30,20,30],[25,25,25,25]]
demos['raw_shared_marker_equalities']=query_bounds([Panel.exact(s,np.array(c)/100) for s,c in zip([(0,1),(1,2)],cs)],(0,2))
cp,_=simultaneous_count_panels([(0,1),(1,2)],cs)
demos['same_counts_with_sampling_limits']=query_bounds(cp,(0,2))
(OUT/'EXAMPLES.json').write_text(json.dumps(demos,indent=2))
print('Examples complete',flush=True)

rows=[];rng=np.random.default_rng(protocol['parity']['seed'])
for d in protocol['parity']['dimensions']:
    for design in protocol['parity']['designs']:
        if design=='chain':scopes=[(i,i+1) for i in range(d-1)]
        elif design=='cycle':scopes=[(i,i+1) for i in range(d-1)]+[(0,d-1)]
        elif design=='core':scopes=[(0,1,i) for i in range(2,d)]
        elif design=='disconnected':scopes=[tuple(range(i,min(i+2,d))) for i in range(0,d,2)]
        else:scopes=[(i,i+1,i+2) for i in range(d-2)]
        for rep in range(protocol['parity']['repetitions_per_design_dimension']):
            p=rng.dirichlet(np.full(1<<d,.5));q=(0,d//2,d-1)
            ms=[marginal(p,d,s) for s in scopes]
            exact=[Panel.exact(s,m) for s,m in zip(scopes,ms)]
            cs=[rng.multinomial(500,m) for m in ms]
            uncertain,_=simultaneous_count_panels(scopes,cs)
            for mode,ps in [('exact',exact),('count_intervals',uncertain)]:
                a=query_bounds(ps,q);b=query_bounds(ps,q,mode='full')
                if a['status']!=b['status']:raise AssertionError('Status mismatch')
                diff=max(abs(a[k]-b[k]) for k in ['lower','upper']) if a['status']=='ok' else None
                if diff is not None and diff>2e-8:raise AssertionError(f'Numerical mismatch {diff}')
                rows.append({'d':d,'design':design,'repeat':rep,'input_type':mode,'status':a['status'],
                             'max_endpoint_difference':diff,'sparse_variables':a['structure']['n_variables'],
                             'full_variables':b['structure']['n_variables'],'max_bag_size':a['structure']['max_bag_size']})
savecsv('PARITY.csv',rows)
print('Parity complete',len(rows),flush=True)

rng=np.random.default_rng(protocol['sampling']['seed'])
laws={
'independent':law_independent([.3,.45,.5,.4]),
'mixture':.75*law_independent([.1,.2,.15,.25])+.25*law_independent([.9,.8,.85,.75]),
'even_parity':np.array([(sum(s)%2==0)/8 for s in states((0,1,2,3))])}
scopes=[tuple(x) for x in protocol['sampling']['panels']]
queries=[tuple(x) for x in protocol['sampling']['queries']]
rows=[];sample_rows=[];summary=[]
for law,p in laws.items():
    ms=[marginal(p,4,s) for s in scopes]
    oracle=[query_bounds([Panel.exact(s,m) for s,m in zip(scopes,ms)],q,mode='full') for q in queries]
    true=[float(marginal(p,4,q)[-1]) for q in queries]
    for n in protocol['sampling']['events_per_panel']:
        local=[];meta=[]
        for rep in range(protocol['sampling']['replications_per_law_count']):
            cs=[rng.multinomial(n,m) for m in ms]
            ps,_=simultaneous_count_panels(scopes,cs,protocol['confidence_alpha'])
            covered=all(np.all(m>=v.lower-1e-14) and np.all(m<=v.upper+1e-14) for m,v in zip(ms,ps))
            raw=[Panel.exact(s,c/n) for s,c in zip(scopes,cs)]
            naive=query_bounds(raw,queries[0])
            all_ok=True;all_target=True;all_oracle=True
            for k,q in enumerate(queries):
                r=query_bounds(ps,q)
                ok=r['status']=='ok';all_ok&=ok
                contains=ok and r['lower']-1e-8<=true[k]<=r['upper']+1e-8
                oracle_contains=ok and r['lower']<=oracle[k]['lower']+1e-8 and r['upper']>=oracle[k]['upper']-1e-8
                if covered and not oracle_contains:raise AssertionError('Theoretical containment violated')
                all_target&=contains;all_oracle&=oracle_contains
                row={'law':law,'n_per_panel':n,'repeat':rep,'query':','.join(map(str,q)),
                     'truth':true[k],'oracle_lower':oracle[k]['lower'],'oracle_upper':oracle[k]['upper'],
                     'lower':r['lower'],'upper':r['upper'],'width':r.get('width'),
                     'status':r['status'],'contains_truth':contains,'contains_oracle_interval':oracle_contains,
                     'simultaneous_panel_cell_event':covered}
                rows.append(row);local.append(row)
            rmeta={'law':law,'n_per_panel':n,'repeat':rep,'panel_region_contains_true_marginals':covered,
                   'all_queries_nonempty':all_ok,'all_queries_cover_truth':all_target,
                   'all_oracle_intervals_contained':all_oracle,'raw_empirical_equalities_feasible':naive['status']=='ok'}
            sample_rows.append(rmeta);meta.append(rmeta)
        for k,q in enumerate(queries):
            v=[r for r in local if r['query']==','.join(map(str,q))]
            widths=[r['width'] for r in v if r['status']=='ok']
            summary.append({'law':law,'n_per_panel':n,'query':','.join(map(str,q)),
                            'replications':len(v),'nonempty':sum(r['status']=='ok' for r in v),
                            'covered':sum(r['contains_truth'] for r in v),
                            'oracle_interval_covered':sum(r['contains_oracle_interval'] for r in v),
                            'oracle_width':oracle[k]['width'],'mean_width':float(np.mean(widths)) if widths else None,
                            'median_width':float(np.median(widths)) if widths else None,
                            'all_query_coverage_count':sum(r['all_queries_cover_truth'] for r in meta),
                            'true_marginal_region_coverage_count':sum(r['panel_region_contains_true_marginals'] for r in meta),
                            'empirical_equality_feasible_count':sum(r['raw_empirical_equalities_feasible'] for r in meta)})
        print('Sampling',law,n,'complete',flush=True)
savecsv('SAMPLING_QUERY_RESULTS.csv',rows);savecsv('SAMPLING_REPLICATES.csv',sample_rows);savecsv('SAMPLING_SUMMARY.csv',summary)

rows=[]
for d in protocol['resources']['dimensions']:
    scopes=[(0,1,i) for i in range(2,d)]
    ps=[Panel.exact(s,mixed_marginal(s,d)) for s in scopes];q=(2,d//2,d-1)
    for rep in range(protocol['resources']['repetitions']):
        for mode in ['sparse']+(['full'] if d<=protocol['resources']['paired_full_reference_max_dimension'] else []):
            begin=time.perf_counter();r=query_bounds(ps,q,mode=mode,max_bag=18,time_limit=30)
            elapsed=time.perf_counter()-begin
            rows.append({'d':d,'repeat':rep,'mode':mode,'status':r['status'],
                         'variables':r['structure']['n_variables'],'full_state_count_theoretical':str(1<<d),
                         'max_bag_size':r['structure']['max_bag_size'],
                         'equalities':r['structure']['n_equalities'],'inequalities':r['structure']['n_inequalities'],
                         'nonzeros':r['structure']['nnz'],'compile_seconds':r.get('compile_seconds'),
                         'solve_seconds':r.get('solve_seconds'),'total_seconds':elapsed,
                         'lower':r['lower'],'upper':r['upper']})
    print('Resources',d,'complete',flush=True)
savecsv('RESOURCE_RESULTS.csv',rows)
receipt['stage']='complete';receipt['elapsed_seconds']=time.perf_counter()-start
receipt['max_parity_endpoint_difference']=max(r['max_endpoint_difference'] or 0 for r in __import__('csv').DictReader(open(OUT/'PARITY.csv'))) if False else None
(OUT/'RUN_RECEIPT.json').write_text(json.dumps(receipt,indent=2))
print('All complete',receipt['elapsed_seconds'],flush=True)
