"""Bounded public-study runner. The publication/implementation is NOT reproduced here.

Uses inherited HGB/coupling unchanged on author-transformed marker data; excludes all
samples of the held-out patient. Query U,V are accessed only by an evaluator after
prediction hashes are written. Additional modern comparator is a separate validated adapter.
"""
from __future__ import annotations
from pathlib import Path
from collections import defaultdict
import hashlib,json,platform,sys
import numpy as np
import pandas as pd
from sklearn.neighbors import NearestNeighbors
from sklearn.preprocessing import StandardScaler
from incomplete_panel_cytometry.public_multiquery_v1.inherited_core import ProbModel,MarginalModel,EPS,joint_from_log_odds,frechet,prediction_metrics
from incomplete_panel_cytometry.public_multiquery_v1.public_io import file_hash


def stable_seed(*items) -> int:
    return int.from_bytes(hashlib.sha256('|'.join(map(str,items)).encode()).digest()[:4],'little')


def real_matrix(x, label='matrix'):
    x=np.asarray(x)
    if x.dtype.kind not in 'fiu' or x.ndim!=2 or not np.isfinite(x).all():
        raise ValueError(f'{label} must be a finite real matrix')
    return x.astype(np.float64,copy=False)


def load_prepared(manifest_path:Path)->tuple[dict,dict]:
    m=json.loads(manifest_path.read_text(encoding='utf-8'))
    if m.get('status')!='prepared_verified_gt' or not m.get('identity_evidence'):
        raise ValueError('Missing metadata approval / patient-linkage evidence')
    if m.get('transform_state')!='author_compensated_arcsinh_gt':raise ValueError('Unexpected scaling')
    tables={};seen_hash=set()
    for s in m['samples']:
        if s['sample_id'] in tables:raise ValueError('Duplicate sample ID')
        path=manifest_path.parent/s['path']
        if path.resolve().parent != manifest_path.parent.resolve():raise ValueError('Nonlocal prepared-array path')
        h=file_hash(path)
        if h!=s['sha256'] or h in seen_hash:raise ValueError('Input hash mismatch or duplicate file')
        seen_hash.add(h)
        with np.load(path,allow_pickle=False) as z:
            x=real_matrix(z['X']);names=z['markers'].tolist()
        if len(set(names))!=len(names) or len(names)!=x.shape[1]:raise ValueError('Invalid named schema')
        tables[s['sample_id']]={**s,'X':x,'markers':names}
    if len({s['patient_id'] for s in tables.values()})<3:raise ValueError('Need at least three independently mapped patients')
    return m,tables


def roles(n:int, sample:str, repeat:int, seed:int):
    if n<500:raise ValueError('Insufficient events for this fixed pilot; retain and report exclusion')
    base=np.random.default_rng(stable_seed(seed,sample,'query')).permutation(n)
    q=base[:int(.2*n)];pool=base[int(.2*n):].copy()
    np.random.default_rng(stable_seed(seed,sample,'mask',repeat)).shuffle(pool)
    u,v=np.array_split(pool,2)
    assert not len(np.intersect1d(u,v)) and not len(np.intersect1d(q,pool))
    return u,v,q


def marginal(c,y,seed):
    n=int(.75*len(y))
    if n==0 or n==len(y):raise ValueError('Bad fit/calibration split')
    return MarginalModel('hgb',seed).fit(c[:n],y[:n],c[n:],y[n:])


def source_reference(tables:dict,held_patient:str,markers:list[str],cap:int,seed:int):
    groups=defaultdict(list)
    for sid,s in sorted(tables.items()):
        if s['patient_id']==held_patient:continue
        idx=[s['markers'].index(n) for n in markers]
        groups[s['patient_id']].append((sid,s['X'][:,idx]))
    if not groups:raise ValueError('No independent source patients')
    minimum=min(sum(len(x) for _,x in ss) for ss in groups.values())
    size=min(cap,minimum) # same number of reference events per patient
    if size<200:raise ValueError('Too few reference events')
    matrices=[];ledger=[]
    for patient,ss in sorted(groups.items()):
        # All specimens of a patient are grouped; total weight per patient is equal.
        x=np.vstack([a for _,a in ss])
        idx=np.random.default_rng(stable_seed(seed,held_patient,patient,'reference')).choice(len(x),size,replace=False)
        matrices.append(x[idx]);ledger.append(dict(patient_id=patient,sample_ids=[sid for sid,_ in ss],n=size,
                            indices_sha256=hashlib.sha256(idx.tobytes()).hexdigest()))
    return np.vstack(matrices),ledger


def knn_joint_posterior(source_c,source_class,query_c,k=50):
    """Generic source-paired kNN baseline; NOT branded as CyTOFmerge."""
    scale=StandardScaler().fit(source_c)
    nn=NearestNeighbors(n_neighbors=min(k,len(source_c)),algorithm='auto',n_jobs=1).fit(scale.transform(source_c))
    chunks=[]
    for start in range(0,len(query_c),2048):
        ids=nn.kneighbors(scale.transform(query_c[start:start+2048]),return_distance=False)
        labels=source_class[ids]
        counts=np.stack([(labels==j).sum(axis=1) for j in range(4)],axis=1)+.5
        chunks.append(counts/counts.sum(axis=1,keepdims=True))
    return np.vstack(chunks)


def paired_draw_query(samples:np.ndarray,u_index:int,v_index:int,u_cut:float,v_cut:float):
    """Expected conjunction from joint predictive draws, shape cells x proteins x draws.
    This utility is tested; it is NOT a completed CytoVI fit adapter.
    """
    x=np.asarray(samples)
    if x.dtype.kind not in 'fiu' or x.ndim!=3 or not np.isfinite(x).all() or x.shape[2]<1:
        raise ValueError('Need finite joint observation draws with explicit three-axis shape')
    if u_index==v_index or not (0<=u_index<x.shape[1] and 0<=v_index<x.shape[1]):raise ValueError('Invalid query-marker indices')
    return ((x[:,u_index,:]>u_cut)&(x[:,v_index,:]>v_cut)).mean(axis=1)


def predict_context(ref:np.ndarray,u_panel:np.ndarray,v_panel:np.ndarray,query_c:np.ndarray,
                    cut:tuple[float,float],seed:int):
    # ref columns C,U,V; panels respectively C,U and C,V. No hidden outcomes accepted.
    ref=real_matrix(ref);u_panel=real_matrix(u_panel);v_panel=real_matrix(v_panel);query_c=real_matrix(query_c)
    d=query_c.shape[1]
    if ref.shape[1]!=d+2 or u_panel.shape[1]!=d+1 or v_panel.shape[1]!=d+1:raise ValueError('Panel visibility mismatch')
    c1,c2=cut
    yc1=(u_panel[:,-1]>c1).astype(int);yc2=(v_panel[:,-1]>c2).astype(int)
    a=marginal(u_panel[:,:d],yc1,seed).predict(query_c)
    b=marginal(v_panel[:,:d],yc2,seed+1).predict(query_c)
    yc=2*(ref[:,-2]>c1).astype(int)+(ref[:,-1]>c2).astype(int)
    r=ProbModel('hgb',4,seed+2).fit(ref[:,:d],yc).predict(query_c)
    logodds=np.log(r[:,0])+np.log(r[:,3])-np.log(r[:,1])-np.log(r[:,2])
    cnt=np.bincount(yc,minlength=4)+.5
    constant=float(np.log(cnt[0])+np.log(cnt[3])-np.log(cnt[1])-np.log(cnt[2]))
    lo,hi=frechet(a,b)
    rp=knn_joint_posterior(ref[:,:d],yc,query_c)
    lk=np.log(rp[:,0])+np.log(rp[:,3])-np.log(rp[:,1])-np.log(rp[:,2])
    out={
        'global_independence':np.full(len(query_c),yc1.mean()*yc2.mean()),
        'conditional_independence':a*b,
        'source_joint':r[:,3],
        'constant_reference_odds':joint_from_log_odds(a,b,constant),
        'marginally_constrained_reference':joint_from_log_odds(a,b,logodds),
        'frechet_midpoint':(lo+hi)/2,
        'frechet_upper':hi,
        'knn_joint_reference_generic':rp[:,3],
        'knn_association_projection_generic':joint_from_log_odds(a,b,lk),
    }
    return out,dict(a=a,b=b,low=lo,high=hi,r=r,rp=rp,constant_log_odds=np.asarray(constant))


def run_task(manifest_path:Path,protocol_path:Path,out:Path,target_sample:str,query_id:str,
             quantile:float,mask:int, *, allow_smoke=False):
    if out.exists():raise FileExistsError('Fresh task output required; existing evidence will not be overwritten')
    protocol=json.loads(protocol_path.read_text());m,tables=load_prepared(manifest_path)
    if protocol.get('status')!='frozen_after_metadata_and_adapter_audit' and not allow_smoke:
        raise ValueError('Full benchmark requires final protocol approval; --smoke produces engineering output only.')
    spec=next(q for q in protocol['queries'] if q['id']==query_id)
    if quantile not in protocol['quantiles'] or mask not in range(protocol['masks']):raise ValueError('Undeclared condition')
    target=tables[target_sample];cols=protocol['backbone']+[spec['U'],spec['V']]
    x=target['X'][:,[target['markers'].index(c) for c in cols]]
    ref,ledger=source_reference(tables,target['patient_id'],cols,protocol['reference_events_per_patient'],protocol['seed'])
    cuts=tuple(np.quantile(ref[:,-2:],quantile,axis=0))
    ui,vi,qi=roles(len(x),target_sample,mask,protocol['seed']);d=len(protocol['backbone'])
    out.mkdir(parents=True,exist_ok=False)
    meta=dict(status='engineering_smoke_not_validation' if allow_smoke else 'benchmark',
              held_patient=target['patient_id'],sample_id=target_sample,query_id=query_id,
              threshold_quantile=quantile,mask=mask,cuts=list(cuts),source_ledger=ledger,
              protocol_sha256=file_hash(protocol_path),prepared_manifest_sha256=file_hash(manifest_path),
              code_sha256=file_hash(Path(__file__)),inherited_core_sha256=file_hash(Path(__file__).with_name('inherited_core.py')),
              hidden_query_outcomes_passed_to_predictor=False)
    (out/'TASK_FROZEN.json').write_text(json.dumps(meta,indent=2))
    # Materialize permitted views only; true query labels are read below after predictions are saved.
    u=np.column_stack([x[ui,:d],x[ui,-2]]);v=np.column_stack([x[vi,:d],x[vi,-1]])
    pred,aux=predict_context(ref,u,v,x[qi,:d],cuts,stable_seed(protocol['seed'],target_sample,query_id,quantile,mask))
    np.savez_compressed(out/'predictions.npz',**pred,**aux,query_row_index=qi)
    pred_hash=file_hash(out/'predictions.npz');(out/'PREDICTIONS_FROZEN.json').write_text(json.dumps({'sha256':pred_hash}))
    y=((x[qi,-2]>cuts[0])&(x[qi,-1]>cuts[1])).astype(int)
    rows=[]
    for method,p in pred.items():
        row={k:meta[k] for k in ['held_patient','sample_id','query_id','threshold_quantile','mask']}
        row.update(method=method,query_n=len(y),observed_count=int(y.sum()),**prediction_metrics(y,p))
        rows.append(row)
    pd.DataFrame(rows).to_csv(out/'frequency_metrics.csv',index=False)
    # Predetermined backbone stratification: source quartiles of CD45.
    cindex=protocol['backbone'].index('CD45');edges=np.quantile(ref[:,cindex],[.25,.5,.75])
    strata=np.digitize(x[qi,cindex],edges,right=True);sr=[]
    for method,p in pred.items():
        weighted=0.
        for g in range(4):
            sel=strata==g
            if not sel.any():continue
            pp=100*abs(p[sel].mean()-y[sel].mean());weighted+=sel.mean()*pp
            sr.append(dict(method=method,stratum=g,n=int(sel.sum()),abs_error_pp=pp))
        whole=100*abs(p.mean()-y.mean())
        if weighted+1e-10<whole:raise AssertionError('Stratification/cancellation inequality failed')
    pd.DataFrame(sr).to_csv(out/'stratum_metrics.csv',index=False)
    (out/'COMPLETE.json').write_text(json.dumps(dict(status='complete',rows=len(rows),prediction_sha256=pred_hash,
        stage=meta['status'],python=platform.python_version()),indent=2))
    return rows
