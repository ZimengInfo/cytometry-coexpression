"""One descriptive follow-up to Stage 3B. Inputs remain local, outputs are aggregate only."""
import argparse
import csv
import io
import json

import re
import sys
from itertools import combinations
from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED, BadZipFile

SIZES = {'FORT':14,'R1_train':50,'R1_validation':50,'R1_test':53,'R2':52}
PARENTS = ('CD8','CD4')
INST = ('navios','lx')
PH = ('CD28neg_CD57pos','CD28pos_CD57pos')
SIGNS = ('-+','++')
ROLE = 'secondary_exploratory'
FIELDS = ('group','donor','specimen','instrument','parent','parent_count','cd28neg_cd57pos','cd28pos_cd57pos')
FILENAME = 'Cytometry_StageB_aggregates.zip'

def need(ok,msg):
    if not ok:
        raise ValueError(msg)

def number(x):
    return '' if x is None else round(float(x),6)

def qstats(values,prefix):
    vals=sorted(v for v in values if v is not None)
    def q(p):
        if not vals: return ''
        i,r=divmod((len(vals)-1)*p,4)
        return number(vals[i]+(vals[min(i+1,len(vals)-1)]-vals[i])*r/4)
    return {prefix+'_n':len(vals),prefix+'_q1':q(1),prefix+'_median':q(2),prefix+'_q3':q(3)}

def summarize(rows,metrics):
    out={}
    for j,name in enumerate(metrics):
        out.update(qstats([r[j] for r in rows],name))
    return out

def csvdata(rows):
    buf=io.StringIO(newline='')
    w=csv.DictWriter(buf,fieldnames=list(rows[0]),lineterminator='\n')
    w.writeheader()
    w.writerows(rows)
    return buf.getvalue()

def load_json(p):
    return json.loads(p.read_text(encoding='utf-8-sig'))

def count_reader(countpath):
    ref={}
    with countpath.open('r',encoding='utf-8-sig',newline='') as f:
        rows=csv.DictReader(f)
        need(set(FIELDS).issubset(rows.fieldnames or []),'Counts input lacks required fields. See AGENT.md.')
        for row in rows:
            key=tuple(row[h] for h in FIELDS[:5])
            need(key not in ref,'Duplicate key in reference counts.')
            ref[key]=tuple(int(row[h]) for h in FIELDS[5:])
    def read(group,key,n):
        v=ref.get((group,)+key)
        need(v is not None and v[0]==n and min(v[1:])>=0 and sum(v[1:])<=n,
             'Missing or invalid saved acquisition counts. Use the original cohort and acquisition keys.')
        return v[1:]
    return read

def label_reader(config):
    import numpy as np
    roots=load_json(config)
    def read(group,key,n):
        base=roots.get(group.split('_')[0])
        need(isinstance(base,str) and base.strip(),'Missing cache directory in events.json.')
        need(all(re.fullmatch(r'[a-zA-Z0-9_-]+',s) for s in key),'Invalid acquisition key.')
        src=config.parent / base / ('_'.join(key)+'.npz')
        need(src.is_file(),'Missing original label file. Do not rebuild the cache.')
        # Only the two aligned, previously produced quadrant vectors are needed.
        with np.load(src,allow_pickle=False) as data:
            y0,y1=data['y0'],data['y1']
        need(y0.shape==y1.shape==(n,) and y0.dtype.kind in 'iu' and y1.dtype.kind in 'iu',
             'Incompatible cached array dimensions or type.')
        positive28=(y0 & 1)!=0
        positive57=(y1 & 2)!=0
        pp=int(np.count_nonzero(positive28 & positive57))
        return int(np.count_nonzero(positive57))-pp,pp
    return read

def sgn(x):
    return (x>0)-(x<0)

def info(group,parent,inst=None):
    d=dict(role=ROLE,group=group,parent=parent)
    if inst is not None: d['instrument']=inst
    return d

def one_block(group,g,parent,read,tables):
    samples=g['samples']
    n=len(samples)
    need(n==SIZES[group],'Unexpected roster size in the frozen group.')
    keys=[(d,s,t,parent) for d,s in samples for t in INST]
    counts={tuple(k):sum(plots[0]) for k,plots in g['records'] if k[3]==parent}
    blocks=[b for b in g['blocks'] if b['parent']==parent and b['shared']=='CD27']
    need(len(blocks)==1,'Missing or ambiguous CD27 block.')
    block=blocks[0]
    bounds=block['bounds']['M2']
    calls=block['calls']['M2']['0']
    pairs=n*(n-1)//2
    need(all(len(bounds[s])==2*n and len(calls[s])==pairs for s in SIGNS),'Unsupported frozen block shape.')
    ns=[counts[k] for k in keys]
    refs=[read(group,k,m) for k,m in zip(keys,ns)]
    for t,inst in enumerate(INST):
        obs=[]
        for i in range(t,len(keys),2):
            neg,pos=refs[i]
            total=neg+pos
            obs.append((100*neg/ns[i],100*pos/ns[i],100*total/ns[i],
                        100*neg/total if total else None,
                        100*(bounds['++'][i][1]-bounds['++'][i][0])/ns[i]))
        tables['composition'].append(dict(**info(group,parent,inst),donors=n,
            zero_CD57pos=sum(x[2]==0 for x in obs),
            **summarize(obs,('neg_parent_pct','pos_parent_pct','CD57pos_parent_pct',
                             'CD28neg_among_CD57pos_pct','nested_interval_width_pp'))))
    per_inst=[[[],[]],[[],[]]]
    contrasts=[[],[]]
    both_metrics=[]
    for idx,(u,v) in enumerate(combinations(range(n),2)):
        # Staged M2 decisions remain fixed. Only measure differences for the new summaries.
        tmp=[]
        for t in range(2):
            i,j=2*u+t,2*v+t
            ni,nj=ns[i],ns[j]
            D=ni*nj
            dif=[refs[i][q]*nj-refs[j][q]*ni for q in range(2)]
            tmp.append((i,j,D,dif))
        if any(tmp[0][3][q]*tmp[1][3][q]<=0 for q in range(2)):
            continue
        limits=[[],[]]
        for t,(i,j,D,dif) in enumerate(tmp):
            a,b=map(abs,dif)
            contrasts[t].append((sgn(a-b),100*(a-b)/D,
                                  100*abs(sum(dif))/D, int(dif[0]*dif[1]>0)))
            for q,s in enumerate(SIGNS):
                li,ui=bounds[s][i]
                lj,uj=bounds[s][j]
                lo=li*ns[j]-uj*ns[i]
                hi=ui*ns[j]-lj*ns[i]
                exact=abs(dif[q])
                span=hi-lo
                # Orient the interval toward the event-level winner on this instrument.
                gap=lo if dif[q]>0 else -hi
                limits[q].append(100*gap/D)
                per_inst[t][q].append((100*exact/D,50*span/D,
                    2*exact/span if span else None,50*abs(hi+lo)/D,100*gap/D))
        wins=[calls[s][idx]!='0' for s in SIGNS]
        both_metrics.append((wins[0],wins[1],min(limits[0]),min(limits[1])))
    eligible=len(both_metrics)
    for t,inst in enumerate(INST):
        for q,p in enumerate(PH):
            obs=per_inst[t][q]
            tables['pair_separation'].append(dict(**info(group,parent,inst),
                phenotype=p,eligible_pairs=eligible,zero_half_width=sum(x[1]==0 for x in obs),
                **summarize(obs,('abs_reference_diff_pp','diff_half_width_pp','abs_diff_over_half_width',
                                  'abs_interval_midpoint_pp','oriented_lower_bound_pp'))))
        rows=contrasts[t]
        tables['paired_contrasts'].append(dict(**info(group,parent,inst),eligible_pairs=eligible,
            larger_neg=sum(x[0]>0 for x in rows),equal_abs_diffs=sum(x[0]==0 for x in rows),
            larger_pos=sum(x[0]<0 for x in rows),
            same_direction_between_phenotypes=sum(x[3] for x in rows),
            **qstats([x[1] for x in rows],'paired_abs_diff_neg_minus_pos_pp'),
            **qstats([x[2] for x in rows],'abs_total_CD57pos_diff_pp')))
    for q,p in enumerate(PH):
        resolved=sum(x[q] for x in both_metrics)
        tables['both_instruments'].append(dict(**info(group,parent),phenotype=p,
            donors=n,all_pairs=pairs,eligible_pairs=eligible,resolved_frozen=resolved,
            recovery_pct=number(100*resolved/eligible if eligible else None),
            **qstats([x[q+2] for x in both_metrics],'min_oriented_lower_bound_pp')))
    return n,eligible

def note(tables,mode):
    lines=['# Stage B | Descriptive analysis of the two CD57-positive phenotypes','',
        'Secondary and exploratory throughout, including R2. No pooling or independent-pair inference.',
        'Input for direct counts: '+mode+'. Bounds and decisions: frozen Stage 3B nested gates.',
        'The CD28-negative and CD28-positive columns refer to CD57-positive cells within the indicated parent.',
        'All pair summaries use a strict direction on both instruments for each phenotype. '
        'The two phenotypes can favor opposite donors. Counts of eligible pairs differ by parent.','',
        '## Paired comparisons','',
        '| Group | Parent | Eligible pairs | Resolved CD28-negative | Resolved CD28-positive |',
        '|---|---|---:|---:|---:|']
    rows=tables['both_instruments']
    for a,b in zip(rows[::2],rows[1::2]):
        lines.append('| {group} | {parent} | {eligible_pairs} | {resolved_frozen} | '.format(**a)+str(b['resolved_frozen'])+' |')
    lines+=['','## Composition and differences','',
        'Composition is the median donor percentage CD28-negative among CD57-positive cells. '
        'The other columns give median absolute reference differences between donors and the median of their paired difference (negative minus positive), in percentage points.','',
        '| Group | Parent | Instrument | Composition (%) | Negative | Positive | Paired difference |',
        '|---|---|---|---:|---:|---:|---:|']
    def show(x):return 'NA' if x=='' else f'{x:.2f}'
    rows=tables['pair_separation']
    for a,b,c,d in zip(rows[::2],rows[1::2],tables['composition'],tables['paired_contrasts']):
        values=[show(c['CD28neg_among_CD57pos_pct_median']),show(a['abs_reference_diff_pp_median']),
                show(b['abs_reference_diff_pp_median']),show(d['paired_abs_diff_neg_minus_pos_pp_median'])]
        lines.append('| {group} | {parent} | {instrument} | '.format(**c)+' | '.join(values)+' |')
    lines+=['','Composition uses all first visits with a nonzero CD57-positive count. '
            'The pair statistics use the common eligible subset. Blank values or NA indicate undefined quantities. '
            'See METHODS.md for denominators and the distinction between measured differences and interval separation.','']
    return '\n'.join(lines)

def run(args):
    base=args.job.expanduser().resolve()
    folder=base if (base/'private_freeze.json').is_file() else base/'private'
    frozen=folder/'private_freeze.json'
    need(frozen.is_file(),'No private_freeze.json at job/private or job. Point --job at the existing Stage 3B job.')
    data=load_json(frozen)
    need(data.get('version')=='3B.1' and all(data['status'].get(g)=='frozen_complete' for g in SIZES),
         'Select the completed five-group Stage 3B.1 freeze.')
    target=args.out.expanduser().resolve()
    need(not target.exists() and base not in target.parents,'Use a new output folder outside the source job.')
    if args.counts:
        mode='saved joint counts'
        read=count_reader(args.counts)
    else:
        cfg=args.events or (base/'events.json' if (base/'events.json').is_file() else folder.parent/'events.json')
        need(cfg.is_file(),'events.json missing. Use --events for the existing map or --counts for saved counts.')
        mode='cached aligned labels (y0, y1)'
        read=label_reader(cfg.resolve())
    tables={name:[] for name in ('composition','pair_separation','paired_contrasts','both_instruments')}
    for group in SIZES:
        for parent in PARENTS:
            print(group,parent,flush=True)
            one_block(group,data['groups'][group],parent,read,tables)
    target.mkdir(parents=True,exist_ok=False)
    path=target/FILENAME
    stage=target/'output.partial'
    with ZipFile(stage,'x',compression=ZIP_DEFLATED) as z:
        for name,rows in tables.items():
            z.writestr(name+'.csv',csvdata(rows))
        z.writestr('SUMMARY.md',note(tables,mode))
        z.write(Path(__file__).with_name('METHODS.md'),'METHODS.md')
    stage.rename(path)
    print('Done. Return only '+FILENAME)
    return 0

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--job',required=True,type=Path)
    p.add_argument('--out',required=True,type=Path)
    m=p.add_mutually_exclusive_group()
    m.add_argument('--counts',type=Path,help='Optional existing table in the documented schema')
    m.add_argument('--events',type=Path,help='Existing events.json if not under job')
    try:
        sys.exit(run(p.parse_args()))
    except (ValueError,KeyError,IndexError,TypeError,OSError,ImportError,ZeroDivisionError,BadZipFile,EOFError) as e:
        if type(e) is ValueError and str(e).startswith(('Missing ','Use ','Unexpected ','Invalid ','Unsupported ','Select ','Incompatible ','No ','Duplicate ','Counts ','events.json')):
            print('Stopped. '+str(e),file=sys.stderr)
        else:
            print('Stopped. Input or environment problem ('+type(e).__name__+'). Keep private paths and keys local.',file=sys.stderr)
        sys.exit(2)
