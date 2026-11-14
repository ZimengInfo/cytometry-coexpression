"""Bounded development extension contracts. No evaluator input to prediction helpers."""
from pathlib import Path
import hashlib,json
import numpy as np
from incomplete_panel_cytometry.public_multiquery_v1.acquisition_pilot import TARGETS,BACKBONE,METHODS as OLD_METHODS
from incomplete_panel_cytometry.public_multiquery_v1.benchmark import stable_seed,marginal,predict_context
from incomplete_panel_cytometry.public_multiquery_v1.public_io import file_hash
from incomplete_panel_cytometry.public_multiquery_v1.readout import binary_counts,project_counts
ROOT=None;OLD=None  # External prepared-data roots must be supplied explicitly.
PAIRS={'KLRG1_TIGIT':('KLRG1','TIGIT'),'CD57_CD28':('CD57','CD28'),'CD27_TIM3':('CD27','TIM-3')}
QUANTILES=(.5,.75)
METHODS=OLD_METHODS+('cytovi_smoothed','cytovi_marginal_consistency')
CONTROLS=('conditional_independence','constant_reference_odds','marginally_constrained_reference')

def write_json(p,x):
 p=Path(p);p.parent.mkdir(parents=True,exist_ok=True)
 if p.exists():raise FileExistsError(p)
 p.write_text(json.dumps(x,indent=2,allow_nan=False),encoding='utf-8')

def context_id(sid,pair,q):return f'{sid}__{pair}__q{int(q*100):03d}'
def contexts():return [(s,p,q) for s in TARGETS for p in PAIRS for q in QUANTILES]
def seed(*parts):return stable_seed('public_multiquery_v1',*parts)%(2**32-16)
def array_sha(x):
 x=np.ascontiguousarray(x);return hashlib.sha256(x.tobytes()).hexdigest()

def frozen_protocol(root=ROOT):
 root=Path(root);f=json.loads((root/'manifests/PROTOCOL_FREEZE.json').read_text());p=json.loads((root/'MULTIQUERY_PROTOCOL.json').read_text())
 if f['protocol_sha256']!=file_hash(root/'MULTIQUERY_PROTOCOL.json') or p['context_count']!=18 or p['methods']!=list(METHODS):raise ValueError('Protocol identity')
 for name,h in f['files'].items():
  path=root/name
  if not path.resolve().is_relative_to(root.resolve()) or file_hash(path)!=h:raise ValueError('Source/configuration changed: '+name)
 return p

def table_from_joint(a,b,t):
 a,b,t=np.broadcast_arrays(np.asarray(a,float),np.asarray(b,float),np.asarray(t,float));x=np.column_stack([1-a-b+t,b-t,a-t,t])
 if not np.isfinite(x).all() or x.min() < -1e-14:raise ValueError('Invalid reconstructed diagnostic table')
 # Canonicalize cancellation-scale negatives to exact structural zeros; never a positive floor.
 count=int((x<0).sum());x=np.maximum(x,0)
 if np.max(np.abs(x.sum(1)-1))>1e-13:raise ValueError('Nonunit table')
 return x,count

def baseline_tables(pred,aux,u,v,cuts):
 a,b=aux['a'],aux['b'];out={};roundoff={}
 for name in ['conditional_independence','constant_reference_odds','marginally_constrained_reference','frechet_midpoint','frechet_upper','knn_association_projection_generic']:
  out[name],roundoff[name]=table_from_joint(a,b,pred[name])
 gu=np.full(len(a),float((u[:,-1]>cuts[0]).mean()));gv=np.full(len(a),float((v[:,-1]>cuts[1]).mean()))
 out['global_independence'],roundoff['global_independence']=table_from_joint(gu,gv,pred['global_independence'])
 if 'r' in aux:out['source_joint']=aux['r'];out['knn_joint_reference_generic']=aux['rp']
 return out,roundoff

def optional_baseline_tables(pred,aux,u,v,cuts,builder=baseline_tables):
 """Isolate optional diagnostics from primary predictions and marginals."""
 from copy import deepcopy
 try:
  tables,roundoff=builder(*deepcopy((pred,aux,u,v,cuts)))
  return tables,roundoff,None
 except Exception as exc:
  return {},{},repr(exc)

def failed_model_receipt(receipt,exc,reused):
 """Retain completed training provenance when a later operation fails."""
 return {**receipt,'reused':reused,'error':repr(exc),'new_fit_attempted':not reused,'no_retries':True}

def verify_reused_predictions(current,original,item,methods=OLD_METHODS):
 """Compare successful original methods and require failed slots absent."""
 good,bad=set(item['methods']),set(item['failures'])
 if good & bad:raise ValueError('Prediction and failure slots overlap')
 for method in methods:
  if method in bad:
   if method in current:raise ValueError('Failed prediction slot present: '+method)
  elif method in good:
   np.testing.assert_array_equal(current[method],original[method])
  else:raise ValueError('Missing frozen method slot: '+method)

def shadow_marginal(panel,cut,diagnostic_seed):
 """Fixed observed-panel 10% outer holdout; inherited 75/25 fit/calibration inside remaining90%. Not the primary provider."""
 panel=np.asarray(panel);ids=np.random.default_rng(diagnostic_seed).permutation(len(panel));nh=max(1,int(.1*len(ids)));hold,train=ids[:nh],ids[nh:]
 model=marginal(panel[train,:7],(panel[train,-1]>cut).astype(int),diagnostic_seed)
 return model.predict(panel[hold,:7]),hold,train

def neural_readouts(draws,cuts,a=None,b=None):
 counts=binary_counts(draws,cuts);raw=counts/float(draws.shape[2]);smooth=(counts+.5)/(draws.shape[2]+2)
 tables={'cytovi':raw,'cytovi_smoothed':smooth};numerics={}
 if a is not None:
  projected=project_counts(counts,a,b);tables['cytovi_marginal_consistency']=projected['table']
  numerics=dict(max_margin_residual=float(max(np.max(abs(projected['marginal_residual_u'])),np.max(abs(projected['marginal_residual_v'])))),max_mass_residual=float(np.max(abs(projected['mass_residual']))),
   max_log_odds_residual=float(np.max(abs(projected['log_odds_residual'][projected['odds_defined']]))) if projected['odds_defined'].any() else None,
   boundary_events=int(projected['boundary_margins'].sum()),mc_zero_events=int((counts==0).any(1).sum()))
 return counts,tables,numerics

def prediction_barrier(root=ROOT):
 root=Path(root);protocol=frozen_protocol(root);run=root/'results/predictions';record=json.loads((run/'PREDICTIONS_FROZEN.json').read_text())
 expected={context_id(*x) for x in contexts()}
 if set(record['contexts'])!=expected or record['protocol_sha256']!=file_hash(root/'MULTIQUERY_PROTOCOL.json'):raise ValueError('Incomplete global18-context freeze')
 for relative,h in record.get('model_artifacts',{}).items():
  p=root/relative
  if not p.resolve().is_relative_to((root/'results/models').resolve()) or file_hash(p)!=h:raise ValueError('Model/draw receipt identity changed')
 for key,item in record['contexts'].items():
  good=set(item['methods']);bad=set(item['failures'])
  if good & bad or good|bad!=set(METHODS):raise ValueError('Every method needs frozen prediction or failure')
  for relative,h in item['files'].items():
   p=run/relative
   if not p.resolve().is_relative_to(run.resolve()) or file_hash(p)!=h:raise ValueError('Prediction payload changed')
  with np.load(run/item['prediction_file'],allow_pickle=False) as z:
   ids=z['query_row_index'];n=len(ids)
   if len(np.unique(ids))!=n:raise ValueError('Duplicate Q identities')
   for method in good:
    p=z[method]
    if p.shape!=(n,) or not np.isfinite(p).all() or np.any((p<0)|(p>1)):raise ValueError('Invalid frozen probabilities')
 return record
