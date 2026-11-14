"""Observed-only scientific supervision of the unchanged CytoVI architecture."""
from __future__ import annotations
from dataclasses import dataclass
import math


@dataclass
class StopPolicy:
    start_epoch:int
    patience:int
    min_delta:float
    best_score:float=math.inf
    best_epoch:int|None=None
    bad_epochs:int=0

    def observe(self,epoch,score):
        if not math.isfinite(score):raise ValueError('Nonfinite observed validation score')
        if epoch<self.start_epoch:return False,False
        improved=score<self.best_score-self.min_delta
        if improved:self.best_score=score;self.best_epoch=epoch;self.bad_epochs=0
        else:self.bad_epochs+=1
        return improved,self.bad_epochs>=self.patience


def validation_score(stats):
    if set(stats)!={'source','target_U','target_V'}:raise ValueError('Require all three observed validation roles')
    roles={}
    for role,s in stats.items():
        if s['n']<1 or s['features']<1 or not all(math.isfinite(s[k]) for k in ['nll_sum','kl_sum']):
            raise ValueError('Invalid observed-only validation totals')
        denominator=s['n']*s['features']
        roles[role]=dict(n=s['n'],features=s['features'],nll_per_marker=s['nll_sum']/denominator,
                         kl_per_marker=s['kl_sum']/denominator,
                         normalized_full_kl_elbo=(s['nll_sum']+s['kl_sum'])/denominator)
    return dict(score=sum(s['normalized_full_kl_elbo'] for s in roles.values())/3,roles=roles)


def fit_scientific(reference,u_panel,v_panel,reference_acquisitions,recipe,out_dir,*,engineering=False,pair=None):
    from pathlib import Path
    from functools import partial
    import csv,hashlib,json,time
    import numpy as np
    import scvi,torch
    from lightning.pytorch.callbacks import Callback
    from scvi.dataloaders import DataSplitter
    from incomplete_panel_cytometry.public_multiquery_v1.acquisition_pilot import BACKBONE,PAIR as DEFAULT_PAIR,TARGETS
    PAIR=DEFAULT_PAIR if pair is None else tuple(pair)
    if PAIR not in {('KLRG1','TIGIT'),('CD57','CD28'),('CD27','TIM-3')}:raise ValueError('Undeclared continuous pair')
    from incomplete_panel_cytometry.public_multiquery_v1.benchmark import stable_seed
    from incomplete_panel_cytometry.public_multiquery_v1.cytovi_adapter import build_training_data,_seed,FittedCytoVI
    from incomplete_panel_cytometry.public_multiquery_v1.public_io import file_hash
    expected='generated_unit_fixture' if engineering else 'scientific_acquisition_feasibility'
    if recipe['purpose']!=expected:raise ValueError('Engineering and scientific recipes are distinct')
    if not 0<=recipe['kl_warmup_epochs']<=recipe['early_stop_start_epoch']<recipe['max_epochs']:
        raise ValueError('Stopping cannot select warm-up checkpoints')
    if not engineering and (recipe['max_epochs']!=500 or recipe['kl_warmup_epochs']!=100):
        raise ValueError('Only the prospectively bounded scientific recipe is supported')
    out=Path(out_dir);out.mkdir(parents=True,exist_ok=False)
    observed=build_training_data(reference,u_panel,v_panel,BACKBONE,PAIR)
    nr,nu,nv=map(len,[reference,u_panel,v_panel]);groups=np.asarray(reference_acquisitions)
    if groups.shape!=(nr,) or any(g in TARGETS for g in groups):raise ValueError('Invalid source acquisition ledger')
    _seed(recipe['fit_seed'])
    kwargs=dict(n_hidden=128,n_latent=10,n_layers=1,dropout_rate=0.1,protein_likelihood='normal',
                latent_distribution='normal',encode_backbone_only=True,encoder_marker_list=list(BACKBONE),
                prior_mixture=True,prior_mixture_k=10,log_variational=False,encode_covariates=False,
                use_batch_norm='both',use_layer_norm='none')
    scvi.external.CYTOVI.setup_anndata(observed,batch_key='technical_batch',sample_key=None,labels_key=None,
                                     nan_layer='observed',categorical_covariate_keys=None,continuous_covariate_keys=None)
    model=scvi.external.CYTOVI(observed,**kwargs)
    np.testing.assert_array_equal(model.module.encoder_marker_mask,[True]*7+[False]*2)
    train=[];validation=[];role_validation={'source':[],'target_U':[],'target_V':[]};split_details=[]
    blocks=[('source',str(g),np.flatnonzero(groups==g)) for g in sorted(set(groups))]
    blocks += [('target_U','target_U',np.arange(nr,nr+nu)),('target_V','target_V',np.arange(nr+nu,nr+nu+nv))]
    for role,group,idx in blocks:
        idx=idx.copy();np.random.default_rng(stable_seed(recipe['split_seed'],role,group)).shuffle(idx)
        nval=max(1,int(recipe['validation_fraction']*len(idx)))
        if nval>=len(idx):raise ValueError('Insufficient observed rows for role-stratified validation')
        vi,ti=idx[:nval],idx[nval:];validation.extend(vi);train.extend(ti);role_validation[role].extend(vi)
        split_details.append(dict(role=role,acquisition_group=group,n_train=len(ti),n_validation=len(vi)))
    train=np.asarray(train,dtype=np.int64);validation=np.asarray(validation,dtype=np.int64)
    assert not len(np.intersect1d(train,validation)) and len(np.unique(np.r_[train,validation]))==len(observed)
    if len(train)%recipe['batch_size']==1:raise ValueError('Recipe would create a singleton training batch; no silent row dropping')
    np.savez_compressed(out/'fit_validation_indices.npz',train=train,validation=validation,
                        **{role:np.asarray(v,dtype=np.int64) for role,v in role_validation.items()})
    model._data_splitter_cls=partial(DataSplitter,external_indexing=[train,validation,np.array([],dtype=np.int64)],num_workers=0)

    class Observer(Callback):
        def __init__(self):
            self.policy=StopPolicy(recipe['early_stop_start_epoch'],recipe['patience'],recipe['min_delta'])
            self.best_state=None;self.records=[];self.stopped=False;self.started=time.perf_counter()
        def on_validation_epoch_end(self,trainer,pl_module):
            if trainer.sanity_checking:return
            epoch=int(trainer.current_epoch);device=next(model.module.parameters()).device
            was_training=model.module.training;stats={}
            model.module.eval()
            try:
                with torch.random.fork_rng(devices=[device.index] if device.type=='cuda' else []),torch.no_grad():
                    torch.default_generator.manual_seed(recipe['validation_seed'])
                    if device.type=='cuda':torch.cuda.manual_seed(recipe['validation_seed'])
                    for role,indices in role_validation.items():
                        nll=0.;kl=0.;n=0
                        loader=model._make_data_loader(adata=observed,indices=np.asarray(indices),shuffle=False,
                                                      batch_size=recipe['validation_batch_size'])
                        for tensors in loader:
                            tensors={k:v.to(device) for k,v in tensors.items()}
                            _,_,loss=model.module(tensors,loss_kwargs={'kl_weight':1.0})
                            nll+=float(loss.reconstruction_loss_sum.double().cpu())
                            kl+=float(loss.kl_local_sum.double().cpu());n+=int(loss.n_obs_minibatch)
                        stats[role]=dict(n=n,nll_sum=nll,kl_sum=kl,features=9 if role=='source' else 8)
            finally:model.module.train(was_training)
            result=validation_score(stats);beta=float(pl_module.kl_weight.detach().cpu())
            if epoch>=self.policy.start_epoch and beta<1.-1e-7:raise ValueError('KL not fully warmed at selection start')
            improved,stop=self.policy.observe(epoch,result['score'])
            if improved:
                self.best_state={k:v.detach().cpu().clone() for k,v in model.module.state_dict().items()}
                torch.save(self.best_state,out/'best_validation_weights.pt')
            self.stopped=stop
            record=dict(epoch=epoch,training_kl_weight=beta,eligible=epoch>=self.policy.start_epoch,
                        score=result['score'],roles=result['roles'],improved=improved,best_epoch=self.policy.best_epoch,
                        best_score=None if self.policy.best_epoch is None else self.policy.best_score,
                        bad_epochs=self.policy.bad_epochs,elapsed_seconds=time.perf_counter()-self.started)
            self.records.append(record)
            with (out/'observed_validation.jsonl').open('a',encoding='utf-8') as f:f.write(json.dumps(record)+'\n')
            if epoch%25==0 or stop:print(json.dumps(dict(epoch=epoch,observed_role_normalized_elbo=result['score'],best_epoch=self.policy.best_epoch,stop=stop)),flush=True)
            if stop:trainer.should_stop=True

    observer=Observer()
    train_kwargs=dict(max_epochs=recipe['max_epochs'],lr=recipe['learning_rate'],accelerator=recipe['accelerator'],devices=1,
                      train_size=0.9,validation_size=0.1,batch_size=recipe['batch_size'],early_stopping=False,
                      check_val_every_n_epoch=1,n_epochs_kl_warmup=recipe['kl_warmup_epochs'],n_steps_kl_warmup=None,
                      adversarial_classifier=False,callbacks=[observer],deterministic=True,benchmark=False,
                      logger=None,log_save_dir=None,enable_progress_bar=False,enable_checkpointing=False,
                      enable_model_summary=False,num_sanity_val_steps=0,log_every_n_steps=10)
    started=time.perf_counter();model.train(**train_kwargs)
    if observer.best_state is None:raise ValueError('No eligible post-warmup observed checkpoint; do not substitute last/engineering weights')
    history_dir=out/'history';history_dir.mkdir()
    for name,frame in model.history.items():
        if not np.isfinite(frame.to_numpy(dtype=np.float64)).all():raise ValueError('Nonfinite optimization history')
        frame.to_csv(history_dir/(name+'.csv'))
    model.module.load_state_dict(observer.best_state)
    for name,value in model.module.state_dict().items():
        if value.dtype.is_floating_point and not torch.isfinite(value).all():raise ValueError('Nonfinite selected weights')
        torch.testing.assert_close(value.cpu(),observer.best_state[name],rtol=0,atol=0)
    roles_counts={r:dict(validation=len(vi),training=(nr if r=='source' else nu if r=='target_U' else nv)-len(vi)) for r,vi in role_validation.items()}
    eligible=[x['score'] for x in observer.records if x['eligible']]
    tail=eligible[-20:]
    scientific=dict(best_epoch=observer.policy.best_epoch,best_score=observer.policy.best_score,epochs_executed=len(observer.records),
                    stopped_on_observed_patience=observer.stopped,cap_reached=not observer.stopped and len(observer.records)==recipe['max_epochs'],
                    terminal_validation_unstable=(max(tail)-min(tail)>0.1),
                    weights_restored_from_best_validation=True,selected_weights_sha256=file_hash(out/'best_validation_weights.pt'),
                    query_rows_used=0,split_counts=roles_counts,split_blocks=split_details,
                    split_indices_sha256=file_hash(out/'fit_validation_indices.npz'),fit_seconds=time.perf_counter()-started,
                    training_role_row_weights={r:s['training']/len(train) for r,s in roles_counts.items()},
                    validation_role_weights={r:1/3 for r in roles_counts})
    metadata=dict(scvi_tools=scvi.__version__,model_kwargs=kwargs,seed=recipe['fit_seed'],scientific_training=scientific,
                  recipe=recipe,normalization='none_stored_assay_scale',patient_used_as_batch=False,
                  query_rows_used_for_fitting=False,fit_X_sha256=hashlib.sha256(observed.X.tobytes()).hexdigest(),
                  observed_mask_sha256=hashlib.sha256(observed.layers['observed'].tobytes()).hexdigest())
    (out/'scientific_fit_receipt.json').write_text(json.dumps(metadata,indent=2),encoding='utf-8')
    return FittedCytoVI(model,BACKBONE,PAIR,metadata)
