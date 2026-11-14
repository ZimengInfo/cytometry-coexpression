"""Bounded source-only partition comparison. Execute fit, infer, then evaluate."""
from __future__ import annotations
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1');os.environ.setdefault('OMP_NUM_THREADS','1')
import sys,json,io,zipfile,hashlib,time,datetime,platform
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import linprog

import argparse
from incomplete_panel_cytometry._execution import external_output, verify_model_protocol, verify_inference_identity
_packaging_parser=argparse.ArgumentParser(description='Recovered original study driver; scientific execution requires explicit external inputs/output. Packaging checks use --help only.')
_packaging_parser.add_argument('--output-dir',required=True)
_packaging_parser.add_argument('--archive',required=True)
_packaging_parser.add_argument('action',choices=['fit','infer','evaluate'])
_packaging_parser.add_argument('--models-dir')
_packaging_parser.add_argument('--inference-dir',type=Path,help='Required for evaluate: existing frozen infer output; outputs go to a different new directory')
_packaging_args=_packaging_parser.parse_args()
if _packaging_args.action=='evaluate' and _packaging_args.inference_dir is None:_packaging_parser.error('evaluate requires --inference-dir')
INFERENCE_DIR=_packaging_args.inference_dir.resolve() if _packaging_args.inference_dir else None
_PACKAGING_OUTPUT=external_output(_packaging_args.output_dir,Path(__file__).resolve().parents[2])
MODEL_DIR=Path(_packaging_args.models_dir).resolve() if _packaging_args.models_dir else (_PACKAGING_OUTPUT/'models' if _packaging_args.action=='fit' else Path(__file__).resolve().parents[2]/'results/reference/partition_learning/models')
if _packaging_args.action=='fit':MODEL_DIR=external_output(MODEL_DIR,Path(__file__).resolve().parents[2])

R=Path(__file__).resolve().parent
from incomplete_panel_cytometry.partition_learning.bound_tree import Settings,fit_partition,apply_partition,apply_archived_depth2,objective_cost
from incomplete_panel_cytometry.partition_learning.budget_bounds import own_budget_bounds
P=json.loads((R/'PROTOCOL.json').read_text());O=_PACKAGING_OUTPUT
METHODS=['archived_entropy','grid_entropy','identification_width','nominal_count_width']
sha=lambda b:hashlib.sha256(b).hexdigest()
now=lambda:datetime.datetime.now(datetime.timezone.utc).isoformat()

def check_protocol():
    assert sha((R/'PROTOCOL.json').read_bytes())==(R/'PROTOCOL_SHA256.txt').read_text().strip()

def writej(path,data):
    path=Path(path)
    if path.exists():raise FileExistsError(path)
    path.write_text(json.dumps(data,indent=2)+'\n');return sha(path.read_bytes())

def writecsv(path,rows):
    path=Path(path)
    if path.exists():raise FileExistsError(path)
    pd.DataFrame(rows).to_csv(path,index=False);return sha(path.read_bytes())

def npz(z,name):
    raw=z.read(name)
    with np.load(io.BytesIO(raw),allow_pickle=False) as f:data={k:f[k].copy() for k in f.files}
    return data,sha(raw)

def group(tree,X,method):
    a=apply_archived_depth2(tree,X) if method=='archived_entropy' else apply_partition(tree,X)
    labels,ids=np.unique(a,return_inverse=True)
    return labels,ids

def loadtrees():
    verify_model_protocol(MODEL_DIR/'MODELS_FROZEN.json', R/'PROTOCOL.json')
    freeze=json.loads((MODEL_DIR/'MODELS_FROZEN.json').read_text());trees={}
    for m,rec in freeze['models'].items():
        raw=(MODEL_DIR/rec['filename']).read_bytes();assert sha(raw)==rec['sha256']
        trees[m]=json.loads(raw)
    return trees

def fit(archive):
    check_protocol();t0=time.perf_counter();started=now()
    with zipfile.ZipFile(archive) as z:
        r,h=npz(z,P['reference_member'])
    assert h==P['reference_expected_sha256']
    np.testing.assert_array_equal(r['cuts'],P['query_cuts'])
    assert len(r['reference'])==102000 and not np.isin(r['source_acquisition'],P['targets']).any()
    X=r['reference'][:,:7];Y=(r['reference'][:,7:]>r['cuts']).astype(np.int8)
    settings=Settings();models={};source_stats=[];fits=[]
    archived=json.loads((R/'inputs/SOURCE_TREE_FROZEN.json').read_text())
    for m in METHODS:
        started_model=time.perf_counter()
        if m=='archived_entropy':tree=archived;candidate_count=0
        else:
            objective='entropy' if m=='grid_entropy' else m
            tree,audit=fit_partition(X,Y,objective,settings)
            writecsv(O/(m+'_SPLIT_SEARCH.csv'),audit);candidate_count=len(audit)
        filename=m+'.json';hh=writej(MODEL_DIR/filename,tree)
        models[m]={'filename':filename,'sha256':hh,'fit_seconds':time.perf_counter()-started_model,'candidates':candidate_count}
        labels,g=group(tree,X,m);G=len(labels);counts=np.zeros((G,4),dtype=np.int64)
        np.add.at(counts,(g,2*Y[:,0]+Y[:,1]),1)
        for j,l in enumerate(labels):
            c=counts[j];n=int(c.sum());a=int(c[2]+c[3]);b=int(c[1]+c[3]);w=n/len(X)
            source_stats.append(dict(method=m,cell=j,leaf_label=int(l),N=n,nA=a,nB=b,
                weight=w,margin_A=a/n,margin_B=b/n,source_joint=float(c[3]/n),
                source_id_width_contribution=float(objective_cost(c,len(X),'identification_width',settings)[0]),
                source_nominal_width_contribution=float(objective_cost(c,len(X),'nominal_count_width',settings)[0]),
                source_entropy_contribution=float(objective_cost(c,len(X),'entropy',settings)[0])))
        fits.append(dict(method=m,groups=G,source_n=len(X),fit_seconds=models[m]['fit_seconds'],candidate_count=candidate_count,
                         source_id_width=float(objective_cost(counts,len(X),'identification_width',settings).sum()),
                         source_nominal_width=float(objective_cost(counts,len(X),'nominal_count_width',settings).sum()),
                         source_entropy=float(objective_cost(counts,len(X),'entropy',settings).sum())))
        print(m,': frozen',G,'groups;',round(models[m]['fit_seconds'],3),'seconds',flush=True)
    writecsv(O/'SOURCE_LEAF_DIAGNOSTICS.csv',source_stats);writecsv(O/'SOURCE_OBJECTIVES.csv',fits)
    writej(MODEL_DIR/'MODELS_FROZEN.json',dict(created_utc=now(),started_utc=started,elapsed_seconds=time.perf_counter()-t0,
        source_sha256=h,protocol_sha256=sha((R/'PROTOCOL.json').read_bytes()),models=models,
        target_arrays_opened_during_fit=False,target_outcomes_used=False,source_objective_scope='training description, not held-out source validation',
        versions={'python':platform.python_version(),'numpy':np.__version__}))
    print('ALL MODELS FROZEN before target array loading',flush=True)

def independent_lp(limits,N):
    # Small full four-state-per-stratum LP, independent construction.
    G=len(limits);d=4*G;E=np.zeros((G,d));rhs=[];ineq=[];upper=[]
    for g,r in enumerate(limits):
        E[g,4*g:4*g+4]=1;rhs.append(r['N']/N)
        for marker,cols in [('U',[2,3]),('V',[1,3])]:
            row=np.zeros(d);row[4*g+np.array(cols)]=1
            ineq.extend([row,-row]);upper.extend([r['h'+marker]/N,-r['l'+marker]/N])
    q=np.zeros(d);q[3::4]=1
    kw=dict(A_eq=E,b_eq=rhs,A_ub=np.array(ineq),b_ub=upper,bounds=(0,None),method='highs')
    lo=linprog(q,**kw);hi=linprog(-q,**kw)
    if not lo.success or not hi.success:raise ArithmeticError((lo.message,hi.message))
    return float(lo.fun),float(-hi.fun)

def infer(archive):
    check_protocol();t0=time.perf_counter();trees=loadtrees()
    old=pd.read_csv(R/'inputs/budget_OWN_BOUNDS_FROZEN.csv').query('partition == "source_tree_depth2"').set_index(['acquisition','mask'])
    maskold=pd.read_csv(R/'inputs/budget_MASK_IDENTITIES.csv').set_index(['acquisition','mask'])
    oldrec={r['acquisition']:r for r in json.loads((R/'inputs/OUTPUT_FREEZE.json').read_text())['inputs']}
    rng=np.random.default_rng(P['mask_seed']);rows=[];countrows=[];masks=[];groupids=[];inputrec=[];parity=[]
    with zipfile.ZipFile(archive) as z:
        for sid in P['targets']:
            c,ch=npz(z,'data/permitted/'+sid+'.npz');v,vh=npz(z,'data/evaluator_only/'+sid+'.npz')
            assert ch==oldrec[sid]['permitted_sha256'] and vh==oldrec[sid]['truth_sha256']
            np.testing.assert_array_equal(c['query_row_index'],v['query_row_index'])
            C=c['query_c'];N=len(C);n=int(.4*N);groups={}
            for m,tree in trees.items():
                labels,g=group(tree,C,m);groups[m]=g
                groupids.append(dict(acquisition=sid,method=m,groups=len(labels),group_sha256=sha(g.tobytes()),labels=labels.tolist()))
            inputrec.append(dict(acquisition=sid,N=N,permitted_sha256=ch,values_sha256=vh))
            for rep in range(P['masks']):
                ix=rng.permutation(N);iu=ix[:n];iv=ix[n:2*n]
                uh=sha(iu.tobytes());vhidx=sha(iv.tobytes())
                assert uh==maskold.loc[(sid,rep),'u_indices_sha256'] and vhidx==maskold.loc[(sid,rep),'v_indices_sha256']
                masks.append(dict(acquisition=sid,mask=rep,u_indices_sha256=uh,v_indices_sha256=vhidx))
                # Only the permitted single-marker slices enter inference.
                u=(v['U'][iu]>P['query_cuts'][0]).astype(np.int8);vv=(v['V'][iv]>P['query_cuts'][1]).astype(np.int8)
                for m in METHODS:
                    g=groups[m];G=int(g.max())+1;Ns=np.bincount(g,minlength=G)
                    nu=np.bincount(g[iu],minlength=G);nv=np.bincount(g[iv],minlength=G)
                    ku=np.bincount(g[iu],weights=u,minlength=G).astype(np.int64)
                    kv=np.bincount(g[iv],weights=vv,minlength=G).astype(np.int64)
                    observed=[dict(partition=0,cell=j,N=int(Ns[j]),nU=int(nu[j]),nV=int(nv[j]),kU=int(ku[j]),kV=int(kv[j])) for j in range(G)]
                    out,limits=own_budget_bounds(observed,N,P['nominal_design']['alpha'])
                    lo,hi=independent_lp(limits,N)
                    delta=max(abs(lo-out['lower']),abs(hi-out['upper']))
                    if delta>1e-8:raise ArithmeticError('Analytic/LP disagreement')
                    olddelta=None
                    if m=='archived_entropy':
                        prev=old.loc[(sid,rep)]
                        assert int(prev.lower_count)==out['lower_count'] and int(prev.upper_count)==out['upper_count']
                        olddelta=0.
                    row=dict(acquisition=sid,mask=rep,method=m,**out,lp_endpoint_delta=delta,archived_endpoint_delta=olddelta)
                    rows.append(row);countrows.extend(dict(acquisition=sid,mask=rep,method=m,**r) for r in limits)
                    parity.append(dict(acquisition=sid,mask=rep,method=m,lp_endpoint_delta=delta,archived_endpoint_delta=olddelta))
            print(sid,': all 30 masks and four fixed methods completed; no truth scoring',flush=True)
    assert len(rows)==360 and len(masks)==90
    hashes={}
    for fn,r in [('BOUNDS_FROZEN.csv',rows),('COUNT_LIMITS.csv',countrows),('MASK_IDENTITIES.csv',masks),('LP_PARITY.csv',parity)]:
        hashes[fn]=writecsv(O/fn,r)
    writej(O/'PARTITION_IDENTITIES.json',groupids)
    writej(O/'OUTPUT_FREEZE.json',dict(created_utc=now(),protocol_sha256=sha((R/'PROTOCOL.json').read_bytes()),
        models_freeze_sha256=sha((MODEL_DIR/'MODELS_FROZEN.json').read_bytes()),files=hashes,inputs=inputrec,
        inference_rows=len(rows),technical_masks=len(masks),elapsed_seconds=time.perf_counter()-t0,
        transport_note='Complete NPZ transport arrays decoded only after model freeze; only each permitted marker slice passed to inference. No full joint scoring before this output freeze.',
        joint_scoring_started=False))
    print('All 360 interval outputs frozen before joint-truth evaluation.',flush=True)

def evaluate(archive):
    fr=json.loads((INFERENCE_DIR/'OUTPUT_FREEZE.json').read_text())
    verify_inference_identity(fr, MODEL_DIR/'MODELS_FROZEN.json', R/'PROTOCOL.json')
    check_protocol();trees=loadtrees()
    for name,h in fr['files'].items():assert sha((INFERENCE_DIR/name).read_bytes())==h
    tab=pd.read_csv(INFERENCE_DIR/'BOUNDS_FROZEN.csv');diagnostics=[];truths=[]
    with zipfile.ZipFile(archive) as z:
        for sid in P['targets']:
            cp,ch=npz(z,'data/permitted/'+sid+'.npz');raw,vh=npz(z,'data/evaluator_only/'+sid+'.npz')
            C=cp['query_c'];N=len(C);u=(raw['U']>P['query_cuts'][0]).astype(np.int8);v=(raw['V']>P['query_cuts'][1]).astype(np.int8)
            truth=int(np.sum(u*v));truths.append(dict(acquisition=sid,N=N,joint_count=truth,frequency=truth/N))
            at=tab.acquisition==sid;tab.loc[at,'truth_count']=truth
            tab.loc[at,'covered']=(tab.loc[at,'lower_count']<=truth)&(truth<=tab.loc[at,'upper_count'])
            for m,tree in trees.items():
                labels,g=group(tree,C,m);G=len(labels);ng=np.bincount(g);a=np.bincount(g,weights=u).astype(int);b=np.bincount(g,weights=v).astype(int)
                lo=int(np.maximum(0,a+b-ng).sum());hi=int(np.minimum(a,b).sum())
                for j in range(G):
                    diagnostics.append(dict(acquisition=sid,method=m,cell=j,leaf_label=int(labels[j]),N=int(ng[j]),
                        exact_A=int(a[j]),exact_B=int(b[j]),lower_count=max(0,int(a[j]+b[j]-ng[j])),upper_count=min(int(a[j]),int(b[j])),
                        whole_frame_N=N,diagnostic_only=True))
                assert lo<=truth<=hi
                use=at&(tab.method==m);tab.loc[use,'exact_width_pp']=100*(hi-lo)/N
    writecsv(O/'BOUNDS_EVALUATION.csv',tab.to_dict('records'));writecsv(O/'EXACT_MARGIN_DIAGNOSTICS.csv',diagnostics);writecsv(O/'FRAME_TRUTHS.csv',truths)
    summaries=[]
    for (sid,m),t in tab.groupby(['acquisition','method'],sort=False):
        summaries.append(dict(acquisition=sid,method=m,masks=len(t),covered=int(t.covered.sum()),groups=int(t.groups.iloc[0]),
            mean_width_pp=100*t.width.mean(),min_width_pp=100*t.width.min(),max_width_pp=100*t.width.max(),
            sd_width_pp=100*t.width.std(ddof=1),mean_lower_percent=100*t.lower.mean(),mean_upper_percent=100*t.upper.mean(),
            exact_margin_width_pp=t.exact_width_pp.iloc[0]))
    writecsv(O/'METHOD_SUMMARIES.csv',summaries)
    ix=tab.set_index(['acquisition','mask','method']);pairs=[];ps=[]
    comparisons=[('nominal_count_width','archived_entropy'),('identification_width','archived_entropy'),('grid_entropy','archived_entropy'),
                 ('nominal_count_width','grid_entropy'),('nominal_count_width','identification_width')]
    for sid in P['targets']:
        N=int(ix.loc[(sid,0,METHODS[0]),'frame_n'])
        for cand,ctrl in comparisons:
            ds=[]
            for rep in range(P['masks']):
                a=ix.loc[(sid,rep,cand)];b=ix.loc[(sid,rep,ctrl)]
                dc=int(a.upper_count-a.lower_count)-int(b.upper_count-b.lower_count);ds.append(dc)
                pairs.append(dict(acquisition=sid,mask=rep,candidate=cand,control=ctrl,delta_width_count=dc,
                    delta_width_pp=100*dc/N,candidate_narrower=dc<0,tie=dc==0,candidate_covered=bool(a.covered),control_covered=bool(b.covered)))
            ds=np.array(ds)
            ps.append(dict(acquisition=sid,candidate=cand,control=ctrl,mean_delta_pp=100*ds.mean()/N,
                sd_delta_pp=100*ds.std(ddof=1)/N,min_delta_pp=100*ds.min()/N,max_delta_pp=100*ds.max()/N,
                narrower=int((ds<0).sum()),equal=int((ds==0).sum()),wider=int((ds>0).sum()),masks=len(ds)))
    writecsv(O/'PAIRED_COMPARISONS.csv',pairs);writecsv(O/'PAIRED_SUMMARY.csv',ps)
    writej(O/'EVALUATION_RECEIPT.json',dict(completed_utc=now(),bounds_rows=len(tab),observed_coverage=int(tab.covered.sum()),
        max_lp_delta=float(tab.lp_endpoint_delta.max()),same_author_check=True,independent_donor_validation=False,
        results_selected_for_method_or_settings=False,primary_candidate='nominal_count_width',primary_control='archived_entropy'))
    print(pd.DataFrame(summaries).to_string(index=False));print('\nPAIRED\n',pd.DataFrame(ps).to_string(index=False))

if __name__=='__main__':
    action=_packaging_args.action;archive=Path(_packaging_args.archive)
    {'fit':fit,'infer':infer,'evaluate':evaluate}[action](archive)
