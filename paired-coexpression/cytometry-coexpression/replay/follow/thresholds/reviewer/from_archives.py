"""Usage: python from_archives.py path/to/Cytometry_Part_A_aggregates.zip NEW_FOLDER

Create an audit of all six targets in all five groups from the original run.
This only uses existing summary counts. The "resolved" field concerns direction,
never the size of a guaranteed difference. The cutoff uses observed coexpression.
For guaranteed effect sizes, use review_checks.py on the original per-group counts.
"""
import csv
from io import TextIOWrapper
from pathlib import Path
from sys import argv
from zipfile import ZipFile

def read(z,name):
    with z.open(name+'.csv') as f:
        for r in csv.DictReader(TextIOWrapper(f,encoding='utf-8-sig')):
            if r['partition']=='none' and r['denominator']=='parent_count':
                yield r

def key(r):
    return tuple(r[f] for f in ('cohort','parent','marker_A','marker_B'))

def build(z):
    s={key(r):r for r in read(z,'summary')}
    a={(key(r),int(float(r['cut_pp']))):r for r in read(z,'sensitivity_summary')
       if r['record_type']=='gap' and float(r['cut_pp']) in (2,5)}
    b={(key(r),int(float(r['percent_joint']))):r for r in read(z,'bridge_summary') if r['design']=='combined'}
    if (len(s),len(a),len(b))!=(30,60,90):
        raise ValueError('Unexpected design in original aggregate archive')
    out=[]
    for ep,r in s.items():
        base=dict(zip(('group','parent','marker_A','marker_B'),ep))
        eligible=int(r['eligible_pairs'])
        concordant=int(r['same_order'])
        both=int(r['exact_resolved'])
        either=[int(r[c]) for c in ('only_navios_separates','only_lx_separates','neither_separates')]
        if concordant!=both+sum(either):
            raise ValueError('Invalid resolution counts')
        base.update(eligible=eligible,concordant=concordant,resolved_on_both=both,
                    on_navios_only_if_concordant=either[0],on_lx_only_if_concordant=either[1],
                    neither_if_concordant=either[2])
        for pp in (2,5):
            h=a[ep,pp]
            base['concordant_with_smaller_measured_gap_at_most_%dpp'%pp]=concordant-int(h['same_order'])
            base['resolved_in_this_subset_%dpp'%pp]=both-int(h['exact_resolved'])
        # a*b lies between max(0,a+b-1) and min(a,b), so the independence
        # predictor necessarily gives every exact unstratified forced direction.
        base['additional_product_claims']=eligible-int(r['independence_abstentions'])-both
        base['additional_match_both']=int(r['independence_correct'])-both
        base['additional_oppose_both']=int(r['independence_opposite_concordant'])
        base['additional_discordant_or_tied']=int(r['independence_unsupported_by_both'])-base['additional_oppose_both']
        if base['additional_product_claims']!=sum(base[k] for k in ('additional_match_both','additional_oppose_both','additional_discordant_or_tied')):
            raise ValueError('Product claims do not add up')
        for field in ('info_gain','allocation_effect','delta_vs_joint_only'):
            for percent in (5,10,20):
                base[field+'_%dpct'%percent]=float(b[ep,percent][field])
        out.append(base)
    return out

if __name__=='__main__':
    if len(argv)!=3:
        raise SystemExit(__doc__)
    with ZipFile(argv[1]) as z:
        out=build(z)
    d=Path(argv[2])
    d.mkdir(exist_ok=False,parents=True)
    with (d/'original_audit.csv').open('x',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)
    print('Created',len(out),'rows from the first-run archive.')

