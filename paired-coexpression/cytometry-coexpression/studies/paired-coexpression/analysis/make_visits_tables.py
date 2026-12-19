"""Build the three supplementary R1 visit tables from aggregate files only.

Run python analysis/make_visits_tables.py from the LaTeX source tree.
Python 3.9+, standard library. The only files written are tables/visit_*.tex.
"""
import csv
import io
from decimal import Decimal, ROUND_HALF_UP
from itertools import product
from pathlib import Path
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]
SPLITS = {'R1_train': ('Training', 16), 'R1_validation': ('Validation', 24),
          'R1_test': ('Test', 20)}
MARKERS = {('CD27', 'CD28'): r'\ct{}', ('CD57', 'CD27'): r'\dc{}',
           ('CD57', 'PD1'): r'\dpd{}'}
PARENTS = ('CD8', 'CD4')
ARMS = {'same_donor': 'Same', 'different_donors': 'Different'}
DELTAS = (0, 1, 2, 5)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read(archive, path):
    with archive.open(path) as f:
        return list(csv.DictReader(io.TextIOWrapper(f, encoding='utf-8-sig')))


def key(row):
    return (row['group'], row['parent'], (row['marker_A'], row['marker_B']),
            row.get('arm', 'same_donor'), int(row['delta_pp']))


def load():
    # Display subset only. The complete visit records and matched controls
    # undergo the paired checks when regenerated from the external inputs.
    data = {}
    with ZipFile(ROOT/'resources'/'Cytometry_Stage2C_aggregates.zip') as z:
        for split in SPLITS:
            for r in read(z, f'{split}_matched.csv'):
                k = key(r)
                require(k[0]==split and k not in data, 'Duplicate or wrong split')
                n = SPLITS[split][1]
                N,M,G = [int(r[c]) for c in ('eligible','measured','guaranteed')]
                require(int(r['donors'])==n and N==(n if k[3]=='same_donor' else n*(n-1))
                        and 0<=G<=M<=N, f'Invalid denominators at {k}')
                if r['sign_among_measured']:
                    require(G<=int(r['sign_among_measured'])<=M,'Invalid sign count')
                if r['both_claim_opposite']:
                    require(G+sum(int(r[c]) for c in ('both_claim_opposite','navios_claim_only',
                            'lx_claim_only','neither_claims'))==N, 'Decision accounting')
                data[k] = r
    require(set(data)==set(product(SPLITS,PARENTS,MARKERS,ARMS,DELTAS)), 'Incomplete grid')
    return data


def write(name, rows):
    path = ROOT/'tables'/('visit_' + name + '.tex')
    path.parent.mkdir(exist_ok=True)
    lines = ['% From analysis/make_visits_tables.py']
    for r in rows:
        lines.append(' & '.join(r) + r'\\' if isinstance(r, list) else r)
    path.write_text('\n'.join(lines)+'\n', encoding='utf-8')
    print('Built', path.name, 'with', sum(isinstance(r, list) for r in rows), 'data rows.')


def mean(value):
    x = Decimal(value).quantize(Decimal('0.01'), rounding=ROUND_HALF_UP)
    return f'{x:.2f}' if x >= 0 else '$-$'+f'{-x:.2f}'


def main():
    data = load()
    grid, gaps, decisions = [], [], []
    for parent, markers in product(PARENTS, MARKERS):
        if grid:
            grid.append(r'\addlinespace[3pt]')
        prefix = r'\cd{' + parent[-1] + r'}\;' + MARKERS[markers]
        for idx, (split, (label, _)) in enumerate(SPLITS.items()):
            row = [prefix if idx == 0 else '', label]
            for arm, delta in product(ARMS, DELTAS):
                r = data[split, parent, markers, arm, delta]
                row.append(r['guaranteed'] + '/' + r['measured'] if int(r['measured']) else '---')
            grid.append(row)
    for split, (label, _) in SPLITS.items():
        if gaps:
            gaps.append(r'\addlinespace[2pt]')
            decisions.append(r'\addlinespace[2pt]')
        for idx, (arm, pairing) in enumerate(ARMS.items()):
            prefix = [label if idx == 0 else '', pairing]
            r = data[split, 'CD8', ('CD27', 'CD28'), arm, 2]
            gaps.append(prefix + [r[c] for c in ('eligible', 'measured', 'sign_among_measured', 'guaranteed')]
                        + [mean(r[c]) for c in ('mean_d_pp', 'mean_g_pp', 'mean_d_minus_g_pp')])
            r = data[split, 'CD4', ('CD27', 'CD28'), arm, 0]
            decisions.append(prefix + [r[c] for c in ('eligible', 'measured', 'guaranteed', 'both_claim_opposite',
                                                       'navios_claim_only', 'lx_claim_only', 'neither_claims')])
    write('grid', grid)
    write('bounds', gaps)
    write('conflicts', decisions)


if __name__ == '__main__':
    main()
