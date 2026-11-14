"""Strictly bounded acquisition-only experiment, never a patient approval path."""
from __future__ import annotations
import re
import numpy as np
from incomplete_panel_cytometry.public_acquisition_pilot_v1.benchmark import stable_seed
ACQUISITIONS=('01B_002','02B_003','04B_005','05B_006','07B_007','08B_008','09B_009','10B_010','11B_011','12B_012','15B_014','16B_015','17B_016','18B_017','19B_018','20B_019','21B_020','22B_021','23B_022','24B_023')
TARGETS=('01B_002','12B_012','24B_023')
BACKBONE=('CD45','CD3','CD14','CD4','CD8','CCR7','CD45RA')
PAIR=('KLRG1','TIGIT')
METHODS=('global_independence','conditional_independence','source_joint','constant_reference_odds','marginally_constrained_reference','frechet_midpoint','frechet_upper','knn_joint_reference_generic','knn_association_projection_generic','cytovi')


def validate_acquisition_manifest(m):
    if (m.get('schema')!='bounded_acquisition_pilot_v1' or m.get('status')!='authorized_acquisition_only_feasibility'
            or m.get('identity_unit')!='acquisition' or 'patient_id' not in m or m['patient_id'] is not None
            or m.get('donor_linkage')!='unknown'):
        raise ValueError('Not an explicitly authorized acquisition-only unknown-donor manifest')
    expected=[x for x in ACQUISITIONS if x not in TARGETS]
    if m.get('targets')!=list(TARGETS) or m.get('references')!=expected:
        raise ValueError('All three fixed targets must be excluded from the common reference bank')
    if m.get('transform_state')!='author_compensated_arcsinh_gt':raise ValueError('Only audited stored author-transformed GT is allowed')
    from incomplete_panel_cytometry.public_acquisition_pilot_v1.public_io import PUBLIC_MD5
    if m.get('archive_md5')!=PUBLIC_MD5 or not re.fullmatch('[0-9a-f]{64}',m.get('archive_sha256','')):raise ValueError('Pinned archive identity required')
    samples=m.get('samples',[])
    if [s.get('acquisition_id') for s in samples]!=list(ACQUISITIONS):
        raise ValueError('Require the exact verified 20 acquisitions in fixed order')
    if len({s.get('sha256') for s in samples})!=len(samples):raise ValueError('Duplicate physical GT input')
    for s in samples:
        sid=s['acquisition_id']
        if 'patient_id' not in s or s['patient_id'] is not None or s.get('donor_linkage')!='unknown':
            raise ValueError('No invented donor identities in this acquisition pilot')
        if s.get('member')!=f'Imputation Manuscript Data/In-silico/Intermediate/{sid}/{sid}_gt.fcs':
            raise ValueError('Only specifically audited full-measurement GT is permitted')
        if not re.fullmatch('[0-9a-f]{64}',s.get('sha256','')) or not isinstance(s.get('events'),int) or s['events']<500:
            raise ValueError('Require fixed GT identities and adequate counts')
        mapping=s.get('marker_to_pnn',{})
        if set(mapping)!=set(BACKBONE+PAIR) or len(set(mapping.values()))!=9:raise ValueError('Require all nine unique explicitly mapped markers')
        if any(not isinstance(v,str) or not v or re.search('original.?id|dataset|imp_state|fsom|time|fsc|ssc',v,re.I) for v in mapping.values()):
            raise ValueError('Identifier/scatter/derived channels are not biological predictors')


def common_reference(tables,seed):
    """Equal acquisition caps; no donor weighting or target-dependent reference draws."""
    chunks=[];indices={}
    for sid in ACQUISITIONS:
        if sid in TARGETS:continue
        x=np.asarray(tables[sid])
        if x.dtype.kind not in 'fiu' or x.ndim!=2 or x.shape[1]!=9 or len(x)<6000 or not np.isfinite(x).all():
            raise ValueError('Invalid complete source acquisition; no exclusion or smaller cap is substituted')
        idx=np.random.default_rng(stable_seed(seed,'acquisition_pilot_v1','reference',sid)).choice(len(x),6000,replace=False)
        chunks.append(x[idx]);indices[sid]=idx
    return np.vstack(chunks),indices


def prediction_barrier(run_dir):
    """Verify every prediction/failure receipt before any evaluator truth is opened."""
    from pathlib import Path
    import json
    from incomplete_panel_cytometry.public_acquisition_pilot_v1.public_io import file_hash
    root=Path(run_dir)
    record=json.loads((root/'PREDICTIONS_FROZEN.json').read_text(encoding='utf-8'))
    if (record.get('schema')!='acquisition_prediction_freeze_v1' or record.get('targets')!=list(TARGETS)
            or set(record.get('tasks',{}))!=set(TARGETS)):
        raise ValueError('All three acquisitions must be globally prediction-frozen before evaluation')
    for sid,item in record['tasks'].items():
        emitted=set(item.get('emitted_methods',[]));failed=set(item.get('failures',{}))
        if emitted & failed or emitted|failed!=set(METHODS):raise ValueError('Every method needs a prediction or explicit frozen failure')
        for field in ['predictions','receipt']:
            path=root/item[field]
            if path.resolve().parent!=(root/sid).resolve():raise ValueError('Unsafe prediction receipt path')
            if file_hash(path)!=item[field+'_sha256']:raise ValueError('Prediction/receipt hash mismatch')
        with np.load(root/item['predictions'],allow_pickle=False) as z:
            if not emitted.issubset(z.files):raise ValueError('Missing declared method prediction')
            counts=set()
            for name in emitted:
                p=z[name]
                if p.dtype.kind not in 'fiu' or p.ndim!=1 or not len(p) or not np.isfinite(p).all() or np.any((p<0)|(p>1)):
                    raise ValueError('Invalid frozen probabilities')
                counts.add(len(p))
            if len(counts)>1:raise ValueError('Methods have different query frames')
    return record


def permitted_views(x,ui,vi,qi):
    from incomplete_panel_cytometry.public_acquisition_pilot_v1.benchmark import real_matrix
    x=np.asarray(x)
    if x.ndim!=2 or x.shape[1]!=9:raise ValueError('Expected exactly C,U,V in audited marker order')
    if not np.array_equal(np.sort(np.r_[ui,vi,qi]),np.arange(len(x))):raise ValueError('Roles must partition original event rows')
    u=np.column_stack([x[ui,:7],x[ui,7]])
    v=np.column_stack([x[vi,:7],x[vi,8]])
    return dict(u_panel=real_matrix(u),v_panel=real_matrix(v),query_c=real_matrix(x[qi,:7]),query_row_index=np.asarray(qi,dtype=np.int64))
