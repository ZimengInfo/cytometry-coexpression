"""Select the report inputs. Never edit an observation or recode a count."""
from pathlib import Path
import hashlib, csv, io

WHOLE = tuple('primary/'+x+'.csv' for x in
              ('summary','bridge_summary','primary_contrast','interval_coverage','sensitivity_summary')) + (
    'overlap/paired_comparisons.csv','overlap/coverage_summary.csv','overlap/R2/overlap_results.csv',
    'overlap/FORT/overlap_results.csv','overlap/new_summary.csv',
    'thresholds/comparisons/gap_decisions.csv', 'thresholds/comparisons/transfer_agreement.csv')
SUBSETS = ('visits/influence/R2_influence.csv', 'matched/R1_train_matched.csv',
           'matched/R1_validation_matched.csv','matched/R1_test_matched.csv')

def subset(key, raw):
    if key not in SUBSETS:
        raise ValueError('Unexpected display source')
    rows = list(csv.DictReader(io.StringIO(raw.decode('utf-8-sig'),newline='')))
    table = io.StringIO(newline='')
    if key.startswith('visits/'):
        rows = [r for r in rows if r['delta_pp']=='5' and r['subset']=='all']
        names = ('parent marker_B source delta_pp subset claims agree_above agree_not_above '
                 'other_reversals other_ties loo_no_claims loo_min_above_of_claims_pct '
                 'loo_max_above_of_claims_pct').split()
        if len(rows)!=12:
            raise ValueError('Table S14 grid')
    else:
        names = ('group parent marker_A marker_B arm delta_pp donors eligible measured guaranteed '
                 'sign_among_measured mean_d_pp mean_g_pp mean_d_minus_g_pp both_claim_opposite '
                 'navios_claim_only lx_claim_only neither_claims').split()
        if len(rows)!=48:
            raise ValueError('R1 grid')
        for r in rows:
            # S16 and S17 use only these specific comparisons. Other cells are absent.
            if (r['parent'],r['marker_B'],r['delta_pp'])!=('CD8','CD28','2'):
                for col in names[10:14]:
                    r.pop(col)
            if (r['parent'],r['marker_B'],r['delta_pp'])!=('CD4','CD28','0'):
                for col in names[14:]:
                    r.pop(col)
    writer = csv.DictWriter(table,fieldnames=names,extrasaction='ignore',lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)
    return table.getvalue().encode('utf-8')

def project(src, dest, spec):
    """Create the small report input set only from locked original outputs."""
    for name in WHOLE+SUBSETS:
        raw = (Path(src)/name).read_bytes()
        if hashlib.sha256(raw).hexdigest() != spec['aggregates'][name]['sha256']:
            raise ValueError('Unverified input '+name)
        target = Path(dest)/name
        target.parent.mkdir(parents=True, exist_ok=True)
        with target.open('xb') as out:
            out.write(subset(name,raw) if name in SUBSETS else raw)
