"""Stage 3B phase 1. Accept counts and archived gate definitions only."""
import argparse
import hashlib
import json
import traceback
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

from core import (FROZEN, PARENTS, PATHS, SIGNS, SIZES, VERSION, calls_for_block,
                  file_path, group_keys, interval, joint_inputs, load, read_config,
                  require, study_for)
from gate_metadata import GateReader


def predict_group(group, path, reader):
    records,samples=load(path)
    require(len(samples)==SIZES[group], 'Group size is inconsistent with first visits')
    study=study_for(group)
    blocks=[]
    for parent in PARENTS:
        keys=group_keys(samples,parent)
        for link in PATHS:
            shared=link[1]
            vals={s:[joint_inputs(records[key],link,s) for key in keys] for s in SIGNS}
            ns=[z[0] for z in vals['++']]
            states=[reader.classify(study,*key,shared,*z[:3])
                    for key,z in zip(keys,vals['++'])]
            require(set(states)<={'equal_cut','nested_cut','missing','unsupported'},
                    'Unknown metadata classification')
            bounds={m:{} for m in FROZEN}
            for s,inputs in vals.items():
                separate=[interval(*z) for z in inputs]
                bounds['M0'][s]=separate
                for m in ('M1','M2'):
                    bounds[m][s]=[interval(*z,0) if (status=='equal_cut' or
                              (m=='M2' and status=='nested_cut')) else base
                              for status,z,base in zip(states,inputs,separate)]
            calls={m:calls_for_block(ns,boxes) for m,boxes in bounds.items()}
            blocks.append(dict(parent=parent,shared=shared,states=states,
                               bounds=bounds,calls=calls))
    # A private snapshot prevents evaluation from re-reading or changing count inputs.
    return dict(samples=samples,records=[[k,[v[j] for j in range(3)]]
                for k,v in sorted(records.items())],blocks=blocks)


def run(config, job):
    cfg=read_config(config)
    require(set(cfg)=={'metadata','descriptor','counts'} and set(cfg['counts'])==set(SIZES),
            'Use archive.example.json with all five group keys')
    md=file_path(config,cfg['metadata'])
    ds=file_path(config,cfg['descriptor'])
    require((md is None)==(ds is None), 'Specify both metadata paths or set both to null')
    if ds is not None:
        require(ds.is_file() and ds.suffix.lower()=='.bin', 'Select the saved gs_descriptor.bin')
    reader=GateReader(md,ds)
    supplied=[file_path(config,p) for p in cfg['counts'].values() if p is not None]
    require(len(supplied)==len(set(supplied)), 'Duplicate count path across groups')
    job.mkdir(parents=True,exist_ok=False)
    result={'version':VERSION,'groups':{},'status':{}}
    for group in SIZES:
        src=file_path(config,cfg['counts'][group])
        if src is None or not src.is_file():
            result['status'][group]='missing_counts'
            print(group,'missing_counts')
            continue
        try:
            require(src.suffix.lower()=='.csv', 'Select the saved count CSV')
            frozen=predict_group(group,src,reader)
        except Exception:
            (job/(group+'_predict_private.log')).write_text(traceback.format_exc(),encoding='utf-8')
            result['status'][group]='freeze_failed'
            print(group,'freeze_failed (private log)')
            continue
        states=Counter(t for b in frozen['blocks'] for t in b['states'])
        result['groups'][group]=frozen
        total=sum(states.values())
        certified=states['equal_cut']+states['nested_cut']
        kind='complete' if certified==total else 'partial' if certified else 'none'
        result['status'][group]='frozen_'+kind
        print(group,'metadata-supported acquisition/link combinations',certified,'/',total)
    # A duplicated or mixed R1 source must never masquerade as another split.
    r1=[g for g in result['groups'] if study_for(g)=='R1']
    conflicts=set()
    for i,g in enumerate(r1):
        for h in r1[:i]:
            one=result['groups'][g]['samples']
            two=result['groups'][h]['samples']
            if any(set(x[axis] for x in one) & set(x[axis] for x in two) for axis in (0,1)):
                conflicts.update((g,h))
    for g in sorted(conflicts):
        del result['groups'][g]
        result['status'][g]='overlapping_R1_inputs'
        print(g,'overlapping_R1_inputs')
    result['frozen_utc']=datetime.now(timezone.utc).isoformat()
    raw=json.dumps(result,sort_keys=True,separators=(',',':')).encode('utf-8')
    (job/'private_freeze.json').write_bytes(raw)
    # This integrity check covers this newly written snapshot alone.
    (job/'private_freeze.sha256').write_text(hashlib.sha256(raw).hexdigest(),encoding='ascii')
    print('Freeze written. Groups available for evaluation:',len(result['groups']))
    if not result['groups']:
        print('No usable groups. Inspect private logs. Do not open any label caches.')
        return 2
    return 0


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('archive_config',type=Path)
    ap.add_argument('new_private_job',type=Path)
    args=ap.parse_args()
    raise SystemExit(run(args.archive_config,args.new_private_job))
