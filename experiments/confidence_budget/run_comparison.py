"""Execute one allocation-only comparison on unchanged archived public masks."""
from __future__ import annotations
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1'); os.environ.setdefault('OMP_NUM_THREADS','1')
import sys, json, hashlib, io, zipfile, time, datetime
from pathlib import Path
import numpy as np
import pandas as pd

import argparse
from incomplete_panel_cytometry._execution import external_output
_packaging_parser=argparse.ArgumentParser(description='Recovered original study driver; scientific execution requires explicit external inputs/output. Packaging checks use --help only.')
_packaging_parser.add_argument('--output-dir',required=True)
_packaging_parser.add_argument('--archive',required=True)
_packaging_args=_packaging_parser.parse_args()
_PACKAGING_OUTPUT=external_output(_packaging_args.output_dir,Path(__file__).resolve().parents[2])

R=Path(__file__).resolve().parent

from incomplete_panel_cytometry.budget_comparison.archived_stratified_bounds import observation_constraints,closed_bound,compatible_bounds
from incomplete_panel_cytometry.budget_comparison.budget_bounds import own_budget_bounds,exact_frechet
P=json.loads((R/'PROTOCOL.json').read_text()); V=Path(__file__).resolve().parents[2]/'results/reference/bounds_v2'; O=_PACKAGING_OUTPUT
sha=lambda x:hashlib.sha256(x).hexdigest()

def csvsave(name,rows):
    p=O/name
    if p.exists():raise FileExistsError(p)
    pd.DataFrame(rows).to_csv(p,index=False)
    return sha(p.read_bytes())

def unpack(z,name):
    bb=z.read(name)
    with np.load(io.BytesIO(bb),allow_pickle=False) as f:
        d={k:f[k] for k in f.files}
    return d,sha(bb)

def frozen_groups(tree,C,edges):
    feature=np.asarray(tree['feature'],dtype=int); threshold=np.asarray(tree['threshold'])
    left=np.asarray(tree['children_left'],dtype=int);right=np.asarray(tree['children_right'],dtype=int)
    parts=[np.zeros(len(C),dtype=int),np.digitize(C[:,0],edges,right=True)]
    for depth in [2,4,6]:
        ix=np.zeros(len(C),dtype=int)
        for _ in range(depth):
            jj=np.flatnonzero(left[ix]!=-1);old=ix[jj]
            le=C[jj,feature[old]]<=threshold[old]
            ix[jj]=np.where(le,left[old],right[old])
        parts.append(ix)
    return [np.unique(g,return_inverse=True)[1] for g in parts]

def main(archive):
    started=time.perf_counter(); now=datetime.datetime.now(datetime.timezone.utc).isoformat()
    assert sha((R/'PROTOCOL.json').read_bytes())==(R/'PROTOCOL_SHA256.txt').read_text().split()[0]
    old=pd.read_csv(V/'BOUNDS_FROZEN.csv',float_precision='round_trip')
    idx=old.set_index(['acquisition','mask','stage'])
    old_receipt=json.loads((V/'OUTPUT_FREEZE.json').read_text())
    receipts={r['acquisition']:r for r in old_receipt['inputs']}
    assert sha((V/'BOUNDS_FROZEN.csv').read_bytes())==old_receipt['bounds_sha256']
    tree=json.loads((V/'SOURCE_TREE_FROZEN.json').read_text())
    archived_masks=[];standalone=[];observations=[];limits_out=[];checks=[];inputs=[];budgets=[]
    rng=np.random.default_rng(P['mask_seed'])
    with zipfile.ZipFile(archive) as z:
        bb=z.read('data/prepared/COMMON_REFERENCE.npz')
        assert sha(bb)==tree['reference_sha256']
        with np.load(io.BytesIO(bb),allow_pickle=False) as f:
            cuts=f['cuts'].copy();edges=f['cd45_edges'].copy()
        # Source event matrix is neither decoded nor fitted; only frozen metadata.
        for sid in P['targets']:
            permitted,ph=unpack(z,'data/permitted/'+sid+'.npz')
            values,vh=unpack(z,'data/evaluator_only/'+sid+'.npz')
            assert ph==receipts[sid]['permitted_sha256'] and vh==receipts[sid]['truth_sha256']
            np.testing.assert_array_equal(permitted['query_row_index'],values['query_row_index'])
            C=permitted['query_c'];N=len(C);gs=frozen_groups(tree,C,edges)
            gh=sha(np.column_stack(gs).tobytes())
            assert gh==receipts[sid]['partition_sha256']
            counts=[int(g.max())+1 for g in gs]
            assert counts==receipts[sid]['partition_cells'] and N==receipts[sid]['N']
            M=2*sum(counts)
            for pid,name in enumerate(P['partitions']):
                budgets.append(dict(acquisition=sid,partition=name,groups=counts[pid],own_scalar_intervals=2*counts[pid],
                    family_scalar_intervals=M,alpha=.05,own_tail=.05/(4*counts[pid]),family_tail=.05/(2*M)))
            inputs.append(dict(acquisition=sid,N=N,permitted_sha256=ph,values_sha256=vh,partition_sha256=gh,groups=counts))
            n=int(.4*N)
            for rep in range(P['masks']):
                ix=rng.permutation(N);iu=ix[:n];iv=ix[n:2*n]
                yu=(values['U'][iu]>cuts[0]).astype(np.int8);yv=(values['V'][iv]>cuts[1]).astype(np.int8)
                shared,_,meta=observation_constraints(gs,iu,iv,yu,yv,.05)
                oh=sha(json.dumps(shared,sort_keys=True).encode())
                assert oh==idx.loc[(sid,rep,P['partitions'][0]),'count_receipt']
                archived_masks.append(dict(acquisition=sid,mask=rep,observed_counts_sha256=oh,
                    u_indices_sha256=sha(iu.tobytes()),v_indices_sha256=sha(iv.tobytes())))
                observations.extend(dict(acquisition=sid,mask=rep,**r) for r in shared)
                for pid,name in enumerate(P['partitions']):
                    rr=[r for r in shared if r['partition']==pid]
                    oldrow=idx.loc[(sid,rep,name)]
                    lo,hi=closed_bound(rr,N)
                    shared_delta=max(abs(lo-oldrow.single_partition_lower),abs(hi-oldrow.single_partition_upper))
                    cumulative=compatible_bounds(gs,shared,through=pid)
                    if cumulative['status']!='ok':raise ArithmeticError(cumulative)
                    cumulative_delta=max(abs(cumulative['lower']-oldrow.lower),abs(cumulative['upper']-oldrow.upper))
                    if shared_delta>1e-8 or cumulative_delta>1e-8:raise ArithmeticError('Archived endpoint mismatch')
                    out,limits=own_budget_bounds(rr,N,.05)
                    exactlo,exacthi=exact_frechet(limits,N)
                    assert float(exactlo)==out['lower'] and float(exacthi)==out['upper']
                    lp=compatible_bounds(gs,limits)
                    if lp['status']!='ok':raise ArithmeticError(lp)
                    parity=max(abs(lp['lower']-out['lower']),abs(lp['upper']-out['upper']))
                    if parity>1e-8:raise ArithmeticError('Own analytical/LP mismatch')
                    for own,oldlim in zip(limits,rr):
                        assert own['lU']>=oldlim['lU'] and own['lV']>=oldlim['lV']
                        assert own['hU']<=oldlim['hU'] and own['hV']<=oldlim['hV']
                        limits_out.append(dict(acquisition=sid,mask=rep,**own))
                    assert out['lower']>=lo-1e-12 and out['upper']<=hi+1e-12
                    standalone.append(dict(acquisition=sid,mask=rep,partition=name,partition_index=pid,
                        allocation='own_partition_alpha',**out,analytic_lp_delta=parity,
                        max_lp_residual=lp['max_residual'],observed_counts_sha256=oh,
                        archived_single_lower=lo,archived_single_upper=hi,
                        archived_cumulative_lower=cumulative['lower'],archived_cumulative_upper=cumulative['upper']))
                    checks.append(dict(acquisition=sid,mask=rep,partition=name,shared_endpoint_delta=shared_delta,
                        cumulative_endpoint_delta=cumulative_delta,own_analytic_lp_delta=parity,
                        own_subset_of_shared=True,own_lp_max_residual=lp['max_residual']))
                if rep%10==9:print(sid,rep+1,'paired masks complete',flush=True)
    frozen={name:csvsave(name,rows) for name,rows in [
        ('OWN_BOUNDS_FROZEN.csv',standalone),('OBSERVED_COUNTS_SHARED_LIMITS.csv',observations),
        ('OWN_COUNT_LIMITS.csv',limits_out),('REPRODUCTION_AND_PARITY.csv',checks),
        ('MASK_IDENTITIES.csv',archived_masks),('BUDGETS.csv',budgets)]}
    if len(standalone)!=450 or len(archived_masks)!=90:raise AssertionError('Incomplete outputs')
    record={'created_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),
        'design_exposure':'previously examined targets, masks, partitions; new own-budget calculations',
        'protocol_sha256':sha((R/'PROTOCOL.json').read_bytes()),'source_tree_sha256':sha((V/'SOURCE_TREE_FROZEN.json').read_bytes()),
        'files':frozen,'input_identities':inputs,'new_fit':False,'new_masks':False,'joint_scoring_started':False}
    (O/'OUTPUT_FREEZE.json').write_text(json.dumps(record,indent=2))
    (O/'RUN_RECEIPT.json').write_text(json.dumps({'started_utc':now,'ended_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),
       'elapsed_seconds':time.perf_counter()-started,'new_bounds':len(standalone),'mask_pairs':len(archived_masks),
       'observed_stratum_rows':len(observations),'new_models':0,'new_masks':0},indent=2))
    print('FROZEN',len(standalone),'standalone intervals; scoring not started',flush=True)

if __name__=='__main__':
    main(_packaging_args.archive)
