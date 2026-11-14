"""New controlled masking from ONLY the accepted public pilot's saved U,V,C arrays.

Input archive is read-only. No FCS parser, model/torch loader or clinical CSV is
used. Complete frames are for masking/evaluation; solver gets aggregate observed
counts only. Former evaluator arrays are explicitly repurposed development data.
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1');os.environ.setdefault('OMP_NUM_THREADS','1')
from pathlib import Path
import json,sys,csv,zipfile,io,hashlib,time,argparse
import numpy as np

import argparse
from incomplete_panel_cytometry._execution import external_output
_packaging_parser=argparse.ArgumentParser(description='Recovered original study driver; scientific execution requires explicit external inputs/output. Packaging checks use --help only.')
_packaging_parser.add_argument('--output-dir',required=True)
_packaging_parser.add_argument('--archive',required=True)
_packaging_args=_packaging_parser.parse_args()
_PACKAGING_OUTPUT=external_output(_packaging_args.output_dir,Path(__file__).resolve().parents[2])

ROOT=Path(__file__).resolve().parent
from incomplete_panel_cytometry.bounds_v1.panel_bounds import Panel,query_bounds,index_on
from incomplete_panel_cytometry.bounds_v1.finite_frame import finite_frame_panels

args=argparse.Namespace(archive=Path(_packaging_args.archive))
P=json.loads((ROOT/'PUBLIC_MASKING_PROTOCOL.json').read_text());OUT=_PACKAGING_OUTPUT
def sha(x):return hashlib.sha256(x).hexdigest()
def save(name,rows):
    with open(OUT/name,'w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
rng=np.random.default_rng(P['seed']);start=time.perf_counter()
receipt={'protocol_sha256':sha((ROOT/'PUBLIC_MASKING_PROTOCOL.json').read_bytes()),'inputs':[],
         'code_sha256':sha((Path(__import__('incomplete_panel_cytometry.bounds_v1.panel_bounds',fromlist=['Panel']).__file__)).read_bytes()),
         'frame_code_sha256':sha((Path(__import__('incomplete_panel_cytometry.bounds_v1.finite_frame',fromlist=['finite_frame_panels']).__file__)).read_bytes()),
         'phase':'constructing_masked_inputs','historical_exposure':'development'}
(OUT/'PUBLIC_MASKING_RECEIPT.json').write_text(json.dumps(receipt,indent=2))
frames={};results=[];parity=[]
with zipfile.ZipFile(args.archive) as z:
    prepared=json.loads(z.read('data/PREPARED_ACQUISITIONS.json'))
    regbytes=z.read('data/evaluator_only/TRUTH_REGISTRY.json')
    assert sha(regbytes)==prepared['truth_registry_sha256']
    reg=json.loads(regbytes)
    cuts=np.array(prepared['cuts']);edges=np.array(prepared['cd45_edges'])
    np.testing.assert_array_equal(cuts,[1.2863946557044983,.7677052021026611])
    np.testing.assert_array_equal(edges,[3.750157594680786,4.007519483566284,4.243609070777893])
    for sid in P['targets']:
        ubytes=z.read('data/evaluator_only/'+reg['samples'][sid]['path'])
        cbytes=z.read('data/'+prepared['samples'][sid]['permitted_path'])
        assert sha(ubytes)==reg['samples'][sid]['sha256']
        assert sha(cbytes)==prepared['samples'][sid]['permitted_sha256']
        with np.load(io.BytesIO(ubytes),allow_pickle=False) as f:
            qi=f['query_row_index'];u=f['U'];v=f['V']
        with np.load(io.BytesIO(cbytes),allow_pickle=False) as f:
            np.testing.assert_array_equal(qi,f['query_row_index']);C=f['query_c']
        if not (np.isfinite(u).all() and np.isfinite(v).all() and np.isfinite(C).all()):raise ValueError('Nonfinite source')
        g=np.digitize(C[:,0],edges,right=True)
        frame=np.column_stack((g//2,g%2,u>cuts[0],v>cuts[1])).astype(np.int8)
        N=len(frame);frames[sid]=frame; n=int(np.floor(.4*N))
        ccounts=np.bincount(g,minlength=4);backbone=Panel.exact((0,1),ccounts/N,'known_full_frame_CD45_strata')
        receipt['inputs'].append({'id':sid,'N':N,'historical_evaluator_sha256':sha(ubytes),
                                  'permitted_sha256':sha(cbytes),'binary_frame_sha256':sha(frame.tobytes()),
                                  'row_order_sha256':sha(qi.tobytes())})
        for r in range(P['replications']):
            idx=rng.permutation(N);a=idx[:n];b=idx[n:2*n];ab=idx[:2*n]
            scenarios=[('joint_80pct',[(0,1,2,3)],[ab]),
                       ('split_40pct_each',[(0,1,2),(0,1,3)],[a,b]),
                       ('V_absent_80pct_U',[(0,1,2)],[ab])]
            for name,scopes,subsets in scenarios:
                counts=[np.bincount(index_on((0,1,2,3),scope,frame[sel]),minlength=1<<len(scope)) for scope,sel in zip(scopes,subsets)]
                ps,info=finite_frame_panels(scopes,counts,N,.05);ps.append(backbone)
                answer=query_bounds(ps,(2,3))
                results.append({'acquisition':sid,'frame_n':N,'mask':r,'scenario':name,
                                'status':answer['status'],'lower':answer['lower'],'upper':answer['upper'],
                                'width':answer.get('width'),'n_variables':answer['structure']['n_variables'],
                                'observed_count_tables_sha256':sha(json.dumps([c.tolist() for c in counts]).encode())})
                if r==0:
                    ref=query_bounds(ps,(2,3),mode='full')
                    if answer['status']!=ref['status']:raise AssertionError('Full reference status mismatch')
                    diff=max(abs(answer[k]-ref[k]) for k in ['lower','upper']) if answer['status']=='ok' else None
                    if diff is not None and diff>2e-8:raise AssertionError('Full reference discrepancy')
                    parity.append({'acquisition':sid,'scenario':name,'max_difference':diff})
        print(sid,'all bounds produced',flush=True)
save('PUBLIC_MASK_BOUNDS.csv',results)
(OUT/'PUBLIC_BOUNDS_FROZEN.json').write_text(json.dumps({'bounds_sha256':sha((OUT/'PUBLIC_MASK_BOUNDS.csv').read_bytes()),'rows':len(results),'source_provenance':receipt},indent=2))
# Aggregate evaluation starts only after the output above has been saved.
evals=[];truth_rows=[];summary=[]
for sid,frame in frames.items():
    N=len(frame);joint=int(np.sum(frame[:,2]*frame[:,3]));true=joint/N
    counts=np.bincount(index_on((0,1,2,3),(0,1,2,3),frame),minlength=16)
    cc=np.bincount(index_on((0,1,2,3),(0,1),frame),minlength=4)
    ps=[Panel.exact(s,np.bincount(index_on((0,1,2,3),s,frame),minlength=1<<len(s))/N) for s in [(0,1,2),(0,1,3)]]
    oracle=query_bounds(ps,(2,3))
    pU=float(frame[:,2].mean())
    truth_rows.append({'acquisition':sid,'frame_n':N,'observed_joint_count':joint,'observed_frequency':true,
                      'oracle_split_lower':oracle['lower'],'oracle_split_upper':oracle['upper'],
                      'oracle_split_width':oracle['width'],'oracle_absent_V_upper':pU,
                      'frame_table_sha256':sha(counts.tobytes())})
    for row in [r for r in results if r['acquisition']==sid]:
        ok=row['status']=='ok';cover=ok and row['lower']-1e-8<=true<=row['upper']+1e-8
        evals.append(dict(row,observed_frequency=true,covers_whole_frame=cover))
    for sc in P['scenarios']:
        vs=[r for r in evals if r['acquisition']==sid and r['scenario']==sc];valid=[r for r in vs if r['status']=='ok']
        summary.append({'acquisition':sid,'scenario':sc,'masks':len(vs),'nonempty':len(valid),
                        'cover_count':sum(r['covers_whole_frame'] for r in vs),'observed_frequency':true,
                        'mean_lower':float(np.mean([r['lower'] for r in valid])) if valid else None,
                        'mean_upper':float(np.mean([r['upper'] for r in valid])) if valid else None,
                        'mean_width':float(np.mean([r['width'] for r in valid])) if valid else None})
save('PUBLIC_MASK_EVALUATION.csv',evals);save('PUBLIC_MASK_SUMMARY.csv',summary);save('PUBLIC_EXACT_FRAME_SUMMARY.csv',truth_rows);save('PUBLIC_MASK_PARITY.csv',parity)
receipt.update(phase='complete',elapsed_seconds=time.perf_counter()-start,rows=len(evals),neural_fits=0,clinical_files_opened=0)
(OUT/'PUBLIC_MASKING_RECEIPT.json').write_text(json.dumps(receipt,indent=2))
print(json.dumps(summary,indent=2),flush=True)
