"""Stage 3B phase 2. Score the frozen methods, then summarize paired recoverability."""
import argparse
import csv
import hashlib
import json
import traceback
import zipfile
from collections import Counter
from itertools import combinations
from pathlib import Path
from statistics import median
from core import (DELTAS, FROZEN, INST, METHODS, PATHS, PLOTS, SIGNS, SIZES,
                  VERSION, file_path, group_keys, interval, joint_inputs,
                  read_config, require, study_for, calls_for_block)
from paired import paired_rows

def cache_evidence(reports, directory):
    """Read the three aligned plot labels once for both adjacent-plot links.
    Outer-marker intersections are for evaluation only, never for decisions.
    """
    import numpy as np
    truth, extra = {}, {}
    for key,plots in reports.items():
        with np.load(directory / ('_'.join(key)+'.npz'),allow_pickle=False) as z:
            states=[z['y'+str(j)] for j in range(3)]
        for j,t in enumerate(states):
            require(t.ndim==1 and t.size==sum(plots[j]) and t.dtype.kind in 'iu' and int(t.min())>=0
                    and int(t.max())<=3 and tuple(np.bincount(t.astype(int),minlength=4)[::-1])==plots[j],
                    'cached labels do not reproduce report quadrants')
        def pos(j,marker):
            return (states[j] & (2 if PLOTS[j][0]==marker else 1))!=0
        for path in PATHS:
            a,mid,c,i,j=path
            left=pos(i,mid)
            right=pos(j,mid)
            x=pos(i,a)
            y=pos(j,c)
            e=int((left^right).sum())-abs(int(left.sum())-int(right.sum()))
            require(e>=0 and e%2==0, 'inconsistent membership difference')
            extra[key,mid]=e
            for signs in SIGNS:
                truth[key,mid,signs]=int(((x if signs[0]=='+' else ~x)
                                         & (y if signs[1]=='+' else ~y)).sum())
    return extra,truth


def pct(num,den):
    return round(100*num/den,6) if den else ''


def counted(vector):
    return len(vector)-vector.count('0')


def compare(meta, n, left, right, a, b):
    """Both signs matter. Recompute the difference after dropping each donor."""
    both=opposite=first=second=0
    incident=[0]*n
    first_touch=[0]*n
    for (i,j),x,y in zip(combinations(range(n),2),a,b):
        if x!='0' and y!='0':
            both+=x==y
            opposite+=x!=y
        elif x!='0':
            first+=1
            incident[i]+=1
            incident[j]+=1
            first_touch[i]+=1
            first_touch[j]+=1
        elif y!='0':
            second+=1
            incident[i]-=1
            incident[j]-=1
    return dict(meta,left=left,right=right,both_same=both,both_opposite=opposite,
                left_only=first,right_only=second,neither=len(a)-both-opposite-first-second,
                exactly_same_signed_calls=int(a==b),net=first-second,
                donors_in_left_only=sum(x>0 for x in first_touch),
                loo_left_only_min=first-max(first_touch),loo_left_only_max=first-min(first_touch),
                loo_net_min=first-second-max(incident),loo_net_max=first-second-min(incident))


def empty_tables():
    return {name:[] for name in ('geometry','recovery','method_pairs','quadrant_pairs')}


def score_group(group, frozen, directory):
    records={tuple(k):{i:tuple(v) for i,v in enumerate(plots)}
             for k,plots in frozen['records']}
    samples=frozen['samples']
    n=len(samples)
    extra,truth=cache_evidence(records,directory)
    tables=empty_tables()
    flags=Counter()
    for block in frozen['blocks']:
        parent,mid=block['parent'],block['shared']
        states=block['states']
        link=next(path for path in PATHS if path[1]==mid)
        keys=group_keys(samples,parent)
        inputs={s:[joint_inputs(records[k],link,s) for k in keys] for s in SIGNS}
        ns=[v[0] for v in inputs['++']]
        diff=[abs(v[1]-v[2]) for v in inputs['++']]
        excess=[extra[k,mid] for k in keys]
        mismatch=[a+b for a,b in zip(diff,excess)]
        for index,t in enumerate(INST):
            ix=range(index,2*n,2)
            count=Counter(states[i] for i in ix)
            equal_fail=sum(states[i]=='equal_cut' and mismatch[i]!=0 for i in ix)
            nested_fail=sum(states[i]=='nested_cut' and excess[i]!=0 for i in ix)
            flags['geometry_conflicts']+=equal_fail+nested_fail
            tables['geometry'].append(dict(group=group,parent=parent,shared=mid,instrument=t,
                records=n,equal_cut=count['equal_cut'],nested_cut=count['nested_cut'],
                nested_cut_equal_totals=sum(states[i]=='nested_cut' and diff[i]==0 for i in ix),
                nested_cut_unequal_totals=sum(states[i]=='nested_cut' and diff[i]!=0 for i in ix),
                missing=count['missing'],unsupported=count['unsupported'],
                M1_supported=count['equal_cut'],M2_supported=count['equal_cut']+count['nested_cut'],
                M2_fallback=count['missing']+count['unsupported'],
                unequal_shared_totals=sum(diff[i]>0 for i in ix),
                identical_membership=sum(mismatch[i]==0 for i in ix),
                nested_nonidentical_membership=sum(diff[i]>0 and excess[i]==0 for i in ix),
                nonnested_membership=sum(excess[i]>0 for i in ix),
                equal_cut_conflicts=equal_fail,nested_cut_conflicts=nested_fail))
        # Leave the actual M0, M1 and M2 results untouched.
        boxes={m:block['bounds'][m] for m in FROZEN}
        calls={m:block['calls'][m] for m in FROZEN}
        boxes['M3']={s:[interval(*z,0 if h==0 else None)
                         for z,h in zip(v,mismatch)] for s,v in inputs.items()}
        boxes['M4']={s:[interval(*z,e//2) for z,e in zip(v,excess)] for s,v in inputs.items()}
        for m in ('M3','M4'):
            calls[m]=calls_for_block(ns,boxes[m])
        actual={s:[truth[k,mid,s] for k in keys] for s in SIGNS}
        refs=calls_for_block(ns,{s:[(q,q) for q in v] for s,v in actual.items()})
        stats={}
        for m in METHODS:
            for s,limits in boxes[m].items():
                misses=sum(not (lo<=q<=hi) for (lo,hi),q in zip(limits,actual[s]))
                flags['interval_misses']+=misses
                w=median(100*(hi-lo)/N for (lo,hi),N in zip(limits,ns))
                stats[m,s]=dict(interval_misses=misses,median_width_pp=round(w,6),
                      different_intervals_vs_M4=sum(tuple(a)!=tuple(b) for a,b in
                                              zip(limits,boxes['M4'][s])))
        for d in DELTAS:
            ref=refs[str(d)]
            pred={m:calls[m][str(d)] for m in METHODS}
            for s in SIGNS:
                meta=dict(group=group,parent=parent,shared=mid,
                          endpoint=link[0]+s[0]+' '+link[2]+s[1],quadrant=s,delta_pp=d,
                          donors=n,eligible=len(ref[s]),measured_common=counted(ref[s]))
                for m in METHODS:
                    seq=pred[m][s]
                    decisions=counted(seq)
                    wrong=sum(x!='0' and x!=y for x,y in zip(seq,ref[s]))
                    flags['unsupported_calls']+=wrong
                    tables['recovery'].append(dict(meta,method=m,acquisitions=len(ns),
                        decisions=decisions,wrong=wrong,unresolved=len(seq)-decisions,
                        net_vs_M0=decisions-counted(pred['M0'][s]),
                        yield_pct=pct(decisions,len(seq)),retained_pct=pct(decisions,meta['measured_common']),
                        **stats[m,s]))
                for m in ('M0','M1','M3','M4'):
                    tables['method_pairs'].append(compare(meta,n,'M2',m,pred['M2'][s],pred[m][s]))
            if not any(flags.values()):
                base={}
                for m in METHODS:
                    for row in paired_rows(group,parent,mid,d,m,n,ref,pred[m]):
                        pair=row['first'],row['second']
                        if m=='M0':
                            base[pair]=row
                        orig=base[pair]
                        added1=row['both']+row['first_only']-orig['both']-orig['first_only']
                        added2=row['both']+row['second_only']-orig['both']-orig['second_only']
                        row.update(first_net_vs_M0=added1,second_net_vs_M0=added2,
                                   paired_gain_vs_M0_pp=pct(added1-added2,row['measured_both']))
                        tables['quadrant_pairs'].append(row)
    if any(flags.values()):
        # Keep the aggregate issue counts. Quarantine all scientific results for this group.
        tables={**empty_tables(),'geometry':tables['geometry']}
    return tables,flags

def lead(row):
    return row['parent']=='CD8' and row['shared']=='CD27' and row['delta_pp']==0


def summary(tables,status):
    lines=['# Stage 3B | Archived gate geometry and paired quadrant recovery','',
           'Secondary and exploratory in every group, including R2. FORT informed the lead choice. '
           'All groups had been examined before this analysis. No pooled comparisons.','',
           '## Availability and eligibility','',
           '| Group | Metadata coverage | Evaluation | Geometry conflicts | Interval misses | Unsupported calls |',
           '|---|---|---|---:|---:|---:|']
    for r in status:
        lines.append('| {group} | {freeze} | {evaluation} | {geometry_conflicts} | {interval_misses} | {unsupported_calls} |'.format(**r))
    lines+=['','A partial freeze uses separate counts for acquisitions lacking compatible metadata. '
            'A freeze marked frozen_none provides no test of metadata support. Blank cells are unavailable. '
            'Only scored groups enter the following tables.','',
            '## CD8 CD28− CD57+ via CD27, strict direction','',
            'N counts all donor pairs. M requires a direct ordering in the same direction on both instruments. '
            'M0 uses separate counts. M1 requires equal cutoffs. M2 also accepts nested thresholds. '
            'M3 uses observed identical membership. M4 uses observed disagreement as a cap. '
            'The last two columns count unmatched signed decisions in each direction of the method comparison.','',
            '| Group | N | M | M0 | M1 | M2 | M3 | M4 | M2 only vs M4 | M4 only vs M2 |',
            '|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|']
    for st in status:
        g=st['group']
        if st['evaluation']!='scored':
            continue
        def here(r):
            return lead(r) and r['group']==g and r['quadrant']=='-+'
        counts={r['method']:r['decisions'] for r in tables['recovery'] if here(r)}
        row=next(r for r in tables['method_pairs'] if here(r) and r['right']=='M4')
        lines.append('| {group} | {eligible} | {measured_common} | {M0} | {M1} | {M2} | {M3} | {M4} | {left_only} | {right_only} |'.format(**row,**counts))
    lines+=['','## Paired CD8 quadrant recovery via CD27, strict direction','',
            'First is CD28− CD57+. Second is CD28+ CD57+. Each included donor pair has a measured '
            'direction on both instruments for each quadrant. Directions may differ across quadrants. '
            'Δ is 100 × (first only − second only) / measured both. The range removes each donor '
            'and all their pairs from both quadrants together, using the reduced denominator.','',
            '| Group | Method | Measured both | Both | First only | Second only | Neither | Δ (pp) | Deletion range (pp) |',
            '|---|---|---:|---:|---:|---:|---:|---:|---|']
    for r in tables['quadrant_pairs']:
        if lead(r) and (r['first'],r['second'])==('-+','++') and r['method'] in ('M2','M4'):
            def fmt(x):
                return '—' if x=='' else f'{x:.2f}'
            lines.append(('| {group} | {method} | {measured_both} | {both} | {first_only} | {second_only} | {neither} | '
                          '{v} | {lo} to {hi} |').format(**r,v=fmt(r['paired_difference_pp']),
                          lo=fmt(r['loo_difference_min_pp']),hi=fmt(r['loo_difference_max_pp'])))
    lines+=['','## Increment over separate marker totals on the same pairs','',
            'These M2 counts use the common measured denominator above. The last column gives '
            'the M2 paired difference minus the M0 paired difference, in percentage points.','',
            '| Group | Additional first | Additional second | Difference in gains (pp) |',
            '|---|---:|---:|---:|']
    for r in tables['quadrant_pairs']:
        if lead(r) and (r['first'],r['second'],r['method'])==('-+','++','M2'):
            value=r['paired_gain_vs_M0_pp']
            lines.append('| {group} | {first_net_vs_M0} | {second_net_vs_M0} | {v} |'.format(
                **r,v='—' if value=='' else f'{value:.2f}'))
    lines+=['','## Interpretation','',
            'See geometry.csv for coverage by instrument, including unequal cuts with equal totals. '
            'Use method_pairs.csv to compare signed pair identities and recovery.csv for interval equality. '
            'A gain over M1 alone cannot isolate the contribution of unequal memberships. '
            'A positive first-only count may coexist with second-only decisions. Compare both cells.',
            '', 'These are finite-sample counts conditional on the recorded parent, gates and event alignment. '
            'Pairs reuse donors. A blank conditional rate has a zero denominator. Unresolved pairs need not be ties. '
            'Neither pair reuse nor agreement with the direct gated counts supplies independent clinical validation.',
            '', 'Derived from the paired first-visit selection of Gunther Glehr and James A. Hutchinson, '
            '[Cross-platform cytometry benchmark data](https://doi.org/10.5281/zenodo.17094078), '
            'v1.0, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). '
            'This exploratory analysis adds geometric classifications, interval decisions and matched comparisons.']
    return '\n'.join(lines)+'\n'


def export(job,tables,status):
    dest=job/'aggregates'
    dest.mkdir(exist_ok=False)
    files=[]
    tables['status']=status
    tables['lead_quadrants']=[r for r in tables['quadrant_pairs'] if lead(r)
                             and r['first']=='-+' and r['second']=='++']
    for name,rows in tables.items():
        if not rows:
            continue
        path=dest/(name+'.csv')
        with path.open('x',encoding='utf-8',newline='') as f:
            writer=csv.DictWriter(f,fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
        files.append(path)
    report=dest/'Stage3B_summary.md'
    report.write_text(summary(tables,status),encoding='utf-8')
    files.append(report)
    archive=job/'Cytometry_Stage3B_aggregates.zip'
    with zipfile.ZipFile(archive,'x',zipfile.ZIP_DEFLATED) as z:
        for file in files:
            z.write(file,arcname=file.name)
    print('Aggregate output:',archive)


def run(job,config):
    require(not (job/'aggregates').exists() and not (job/'Cytometry_Stage3B_aggregates.zip').exists(),
            'This job already has results. Do not repeat evaluation.')
    raw=(job/'private_freeze.json').read_bytes()
    require(hashlib.sha256(raw).hexdigest()==(job/'private_freeze.sha256').read_text(encoding='ascii'),
            'New Stage 3B freeze changed. Stop.')
    frozen=json.loads(raw)
    require(frozen['version']==VERSION and set(frozen['status'])==set(SIZES) and frozen['groups'],
            'Missing or incompatible Stage 3B snapshot')
    cfg=read_config(config)
    require(set(cfg)=={'FORT','R1','R2'}, 'Use events.example.json with all three keys')
    tables,status=empty_tables(),[]
    for group,n in SIZES.items():
        info=dict(group=group,role='secondary_exploratory',expected_donors=n,
                  freeze=frozen['status'][group],evaluation='not_frozen',
                  geometry_conflicts='',interval_misses='',unsupported_calls='')
        status.append(info)
        if group in frozen['groups']:
            cache=file_path(config,cfg[study_for(group)])
            if cache is None or not cache.is_dir():
                info['evaluation']='no_cache'
            else:
                try:
                    data,flags=score_group(group,frozen['groups'][group],cache)
                    info.update(flags)
                    info['evaluation']='quarantined' if any(flags.values()) else 'scored'
                    for name,rows in data.items():
                        tables[name].extend(rows)
                except Exception:
                    (job/(group+'_score_private.log')).write_text(traceback.format_exc(),encoding='utf-8')
                    info['evaluation']='score_failed'
        print(group,info['freeze'],info['evaluation'])
    export(job,tables,status)
    if any(r['evaluation']!='scored' or r['freeze']!='frozen_complete' for r in status):
        print('Incomplete coverage or scoring. Report the status table and do not retry automatically.')
        return 2
    return 0


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('private_job',type=Path)
    ap.add_argument('events_config',type=Path)
    args=ap.parse_args()
    raise SystemExit(run(args.private_job,args.events_config))
