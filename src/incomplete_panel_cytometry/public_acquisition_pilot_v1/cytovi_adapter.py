"""CytoVI adapter with explicit permitted views and no evaluator-truth inputs.

Stored author-transformed values are not compensated, normalized or transformed.
The registered `observed` layer uses 1=measured, 0=unmeasured (not observed zero).
"""
from __future__ import annotations
import numpy as np
import pandas as pd
from anndata import AnnData


def _matrix(values, width):
    x = np.asarray(values)
    if x.dtype.kind not in 'fiu' or x.ndim != 2 or x.shape[1] != width or not len(x):
        raise ValueError('Incorrect real-valued permitted-view shape')
    if not np.isfinite(x).all():
        raise ValueError('Nonfinite observed value')
    with np.errstate(over='ignore', invalid='ignore'):
        result = x.astype(np.float32)
    if not np.isfinite(result).all() or not np.array_equal(result.astype(x.dtype), x):
        raise ValueError('Float32 conversion would change stored values; no silent rounding')
    return result


def _names(backbone, pair):
    names = list(backbone) + list(pair)
    if not backbone or len(pair) != 2 or any(not isinstance(n, str) or not n for n in names):
        raise ValueError('Need named backbone and exactly two queried markers')
    if len(set(names)) != len(names):
        raise ValueError('Duplicate biological marker name')
    return names


def build_training_data(reference, u_panel, v_panel, backbone, pair):
    names = _names(backbone, pair)
    d = len(backbone)
    reference, u_panel, v_panel = (_matrix(x, w) for x, w in
                                 [(reference, d + 2), (u_panel, d + 1), (v_panel, d + 1)])
    nr, nu, nv = map(len, [reference, u_panel, v_panel])
    x = np.zeros((nr + nu + nv, d + 2), dtype=np.float32)
    mask = np.zeros_like(x)
    x[:nr] = reference
    mask[:nr] = 1
    x[nr:nr + nu, :d + 1] = u_panel
    mask[nr:nr + nu, :d + 1] = 1
    x[nr + nu:, :d] = v_panel[:, :d]
    x[nr + nu:, -1] = v_panel[:, -1]
    mask[nr + nu:, :d] = 1
    mask[nr + nu:, -1] = 1
    obs = pd.DataFrame({'view': ['source'] * nr + ['target_U'] * nu + ['target_V'] * nv,
                        'technical_batch': ['single_technical_batch'] * (nr + nu + nv)},
                       index=[f'fit_{i}' for i in range(len(x))])
    return AnnData(x, obs=obs, var=pd.DataFrame(index=names), layers={'observed': mask})


def _seed(seed):
    import os
    os.environ['CUBLAS_WORKSPACE_CONFIG'] = ':4096:8'
    import scvi
    import torch
    if not isinstance(seed, int) or not 0 <= seed < 2**32:
        raise ValueError('Seed must be a literal unsigned 32-bit integer')
    scvi.settings.seed = seed
    torch.set_num_threads(1)
    torch.use_deterministic_algorithms(True)
    torch.backends.cudnn.benchmark = False
    torch.set_float32_matmul_precision('highest')


class FittedCytoVI:
    def __init__(self, model, backbone, pair, metadata):
        self.model = model
        self.backbone = list(backbone)
        self.pair = list(pair)
        self.metadata = metadata

    def posterior_draws(self, query_c, *, n_samples=256, seed, batch_size=256):
        if not isinstance(n_samples, int) or n_samples < 1:
            raise ValueError('Need a positive integer posterior draw count')
        c = _matrix(query_c, len(self.backbone))
        x = np.zeros((len(c), len(self.backbone) + 2), dtype=np.float32)
        mask = np.zeros_like(x)
        x[:, :len(self.backbone)] = c
        mask[:, :len(self.backbone)] = 1
        obs = pd.DataFrame({'view': ['query_C_only'] * len(c),
                            'technical_batch': ['single_technical_batch'] * len(c)},
                           index=[f'query_{i}' for i in range(len(c))])
        query = AnnData(x, obs=obs, var=pd.DataFrame(index=self.backbone + self.pair),
                        layers={'observed': mask})
        _seed(seed)
        self.model.module.eval()
        # Request all proteins, then index explicit biological names. The installed API
        # filters in AnnData order, not the order of a supplied protein_list.
        draws = self.model.posterior_predictive_sample(adata=query, protein_list=None,
                                                       n_samples=n_samples, batch_size=batch_size)
        if draws.ndim == 2 and n_samples == 1:
            draws = draws[:, :, None]
        expected = (len(c), len(self.backbone) + 2, n_samples)
        if draws.shape != expected or not np.isfinite(draws).all():
            raise ValueError('Unexpected actual posterior draw shape/nonfinite samples')
        indices = [self.model.adata.var_names.tolist().index(marker) for marker in self.pair]
        return draws[:, indices, :]

    def save(self, directory):
        from pathlib import Path
        import json
        from incomplete_panel_cytometry.public_acquisition_pilot_v1.public_io import file_hash
        path = Path(directory)
        if path.exists():
            raise FileExistsError('Fresh adapter checkpoint directory required')
        self.model.save(str(path), overwrite=False, save_anndata=True)
        payload = {name: file_hash(path / name) for name in ['model.pt', 'adata.h5ad']}
        record = dict(schema=1, backbone=self.backbone, pair=self.pair,
                      metadata=self.metadata, payload_sha256=payload)
        (path / 'adapter.json').write_text(json.dumps(record, indent=2), encoding='utf-8')

    @classmethod
    def load(cls, directory, *, accelerator='cpu'):
        """Load own locally produced checkpoints, never untrusted third-party models."""
        from pathlib import Path
        import json
        import scvi
        from incomplete_panel_cytometry.public_acquisition_pilot_v1.public_io import file_hash
        path = Path(directory)
        record = json.loads((path / 'adapter.json').read_text(encoding='utf-8'))
        if record.get('schema') != 1 or set(record.get('payload_sha256', {})) != {'model.pt', 'adata.h5ad'}:
            raise ValueError('Unknown own-checkpoint schema')
        for name, expected in record['payload_sha256'].items():
            if file_hash(path / name) != expected:
                raise ValueError('Checkpoint payload hash mismatch; refuse before deserialization')
        if accelerator not in {'cpu', 'gpu'}:
            raise ValueError('Unsupported checkpoint accelerator')
        _names(record['backbone'], record['pair'])
        _seed(record['metadata']['seed'])
        model = scvi.external.CYTOVI.load(str(path), accelerator=accelerator,
                                         device=[0] if accelerator == 'gpu' else 'auto')
        if model.adata.var_names.tolist() != record['backbone'] + record['pair']:
            raise ValueError('Checkpoint biological marker schema mismatch')
        return cls(model, record['backbone'], record['pair'], record['metadata'])


def fit(reference, u_panel, v_panel, backbone, pair, *, seed, max_epochs=1000,
        early_stopping=True, n_epochs_kl_warmup=400, accelerator='cpu', batch_size=128):
    import hashlib
    import scvi
    if not isinstance(max_epochs, int) or max_epochs < 1 or accelerator not in {'cpu', 'gpu'}:
        raise ValueError('Explicit supported training recipe required')
    observed = build_training_data(reference, u_panel, v_panel, backbone, pair)
    _seed(seed)
    model_kwargs = dict(n_hidden=128, n_latent=10, n_layers=1, dropout_rate=0.1,
                        protein_likelihood='normal', latent_distribution='normal',
                        encode_backbone_only=True, encoder_marker_list=list(backbone),
                        prior_mixture=True, prior_mixture_k=10, log_variational=False,
                        encode_covariates=False, use_batch_norm='both', use_layer_norm='none')
    scvi.external.CYTOVI.setup_anndata(observed, batch_key='technical_batch', sample_key=None,
                                      labels_key=None, nan_layer='observed',
                                      categorical_covariate_keys=None, continuous_covariate_keys=None)
    model = scvi.external.CYTOVI(observed, **model_kwargs)
    np.testing.assert_array_equal(model.module.encoder_marker_mask,
                                  [True] * len(backbone) + [False] * 2)
    train_kwargs = dict(max_epochs=max_epochs, lr=0.001, accelerator=accelerator, devices=1,
                        train_size=0.9, validation_size=0.1, batch_size=batch_size,
                        early_stopping=early_stopping, early_stopping_patience=30,
                        early_stopping_monitor='elbo_validation', early_stopping_mode='min',
                        early_stopping_min_delta=0.0, early_stopping_warmup_epochs=0,
                        check_val_every_n_epoch=1, n_epochs_kl_warmup=n_epochs_kl_warmup,
                        n_steps_kl_warmup=None, adversarial_classifier=False,
                        deterministic=True, benchmark=False, enable_progress_bar=False, logger=None,
                        log_save_dir=None,
                        enable_model_summary=False, enable_checkpointing=False,
                        num_sanity_val_steps=0)
    model.train(**train_kwargs)
    metadata = dict(scvi_tools=scvi.__version__,seed=seed,model_kwargs=model_kwargs,
                    train_kwargs=train_kwargs,normalization='none_stored_assay_scale',
                    patient_used_as_batch=False,query_rows_used_for_fitting=False,
                    fit_X_sha256=hashlib.sha256(observed.X.tobytes()).hexdigest(),
                    observed_mask_sha256=hashlib.sha256(observed.layers['observed'].tobytes()).hexdigest(),
                    view_counts=observed.obs['view'].value_counts().to_dict(),
                    draw_semantics='original-batch joint observation-level predictive samples; paired draw index')
    return FittedCytoVI(model, backbone, pair, metadata)


def conjunction_statistics(draws, cutoffs):
    """Conditional Monte Carlo precision is not patient uncertainty or coverage."""
    from incomplete_panel_cytometry.public_acquisition_pilot_v1.benchmark import paired_draw_query
    x = np.asarray(draws)
    cuts = np.asarray(cutoffs)
    if (x.dtype.kind not in 'fiu' or x.ndim != 3 or x.shape[0] < 1 or x.shape[1] != 2
            or x.shape[2] < 2 or not np.isfinite(x).all()
            or cuts.dtype.kind not in 'fiu' or cuts.shape != (2,) or not np.isfinite(cuts).all()):
        raise ValueError('Need finite paired observation draws, at least two draws, and two fixed cutoffs')
    probability = paired_draw_query(x, 0, 1, float(cuts[0]), float(cuts[1]))
    event = (x[:, 0, :] > cuts[0]) & (x[:, 1, :] > cuts[1])
    frequency_draws = event.mean(axis=0)
    return dict(probability=probability, frequency=float(probability.mean()),
                frequency_mcse=float(frequency_draws.std(ddof=1) / np.sqrt(x.shape[2])),
                per_cell_mcse=event.std(axis=1, ddof=1) / np.sqrt(x.shape[2]),
                draws=x.shape[2])
