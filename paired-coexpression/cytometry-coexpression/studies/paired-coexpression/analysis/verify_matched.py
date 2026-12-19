"""Run python analysis/verify_matched.py to check the frozen visit aggregates.

Requires pandas and NumPy. Verifies summary identities, paired references and
descriptive claims. Does not re-create records, visit links or donor-level gaps.
"""
from hashlib import sha256
from itertools import product
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1] / 'resources'
SIZES = {'R1_train': 16, 'R1_validation': 24, 'R1_test': 20}
KEY = ['group', 'parent', 'marker_A', 'marker_B', 'delta_pp']
ARM = KEY + ['arm']
TARGETS = [('CD27', 'CD28'), ('CD57', 'CD27'), ('CD57', 'PD1')]
ARMS = ['same_donor', 'different_donors']


def check(ok, label):
    if not np.all(ok):
        raise ValueError(label)


def integrity(z, n):
    hashes = [line.split(None, 1) for line in z.read('SHA256SUMS.txt').decode().splitlines()]
    check(z.testzip() is None and len(z.namelist()) == n+1 and len(hashes) == n
          and len({p for h, p in hashes}) == n
          and {p for h, p in hashes} == set(z.namelist()) - {'SHA256SUMS.txt'}, 'Archive manifest')
    for digest, name in hashes:
        check(sha256(z.read(name)).hexdigest() == digest, name)


def frame(z, pattern):
    files = [pattern.format(s) for s in SIZES] if '{}' in pattern else [pattern]
    return pd.concat([pd.read_csv(z.open(p), keep_default_na=False, na_values=[''])
                      for p in files], ignore_index=True)


def paired(b, c, y):
    replay = frame(c, 'checks/paired_replay.csv').set_index(['group','table'], verify_integrity=True)
    check(len(replay) == 6 and replay.iloc[:, -4:].eq(1).all().all(), 'Replay log')
    for group, table in product(SIZES, ['changes.csv', 'transfer.csv']):
        payload = b.read('visits/'+group+'/'+table)
        check(sha256(payload).hexdigest() == replay.loc[(group,table),'sha256'], 'Frozen member')
    v = frame(b, 'visits/{}/changes.csv').set_index(KEY, verify_integrity=True).sort_index()
    aliases = {'measured_increase':'measured_latest_higher', 'measured_decrease':'measured_earliest_higher',
               'guaranteed_increase':'guaranteed_latest_higher', 'guaranteed_decrease':'guaranteed_earliest_higher'}
    q = v.rename(columns=aliases)
    cols = q.columns.intersection(y.columns)
    pd.testing.assert_frame_equal(q[cols], y[cols], check_exact=True)
    t = frame(b, 'visits/{}/transfer.csv').set_index(KEY+['source'], verify_integrity=True).sort_index()
    z = frame(b, 'summary/visit_agreement.csv').set_index(KEY+['source'], verify_integrity=True).sort_index()
    pd.testing.assert_frame_equal(t, z[t.columns], check_exact=True)
    check(len(t) == 144, 'Visit transfers')
    for src in ['navios', 'lx']:
        u = t.xs(src, level='source')
        check((u.claimed == y.guaranteed + y.both_claim_opposite + y[src+'_claim_only']) &
              (u.claimed == v['guaranteed_'+src+'_increase'] + v['guaranteed_'+src+'_decrease']) &
              (u.claimed + u.abstained == y.donors) & (u.opposite >= y.both_claim_opposite) &
              (u.same_direction_above_delta >= y.guaranteed) &
              (u.claimed == u.same_direction_above_delta + u.same_direction_at_most_delta +
               u.opposite + u.tied), 'Paired source accounting')


def audit(b, c):
    integrity(b, 16)
    integrity(c, 10)
    r = frame(c, '{}_matched.csv').set_index(ARM, verify_integrity=True).sort_index()
    p = frame(c, 'qc/{}_partitions.csv').set_index(ARM, verify_integrity=True).sort_index()
    expected = {(s,h,a,b,d,k) for s,h,(a,b),d,k in
                product(SIZES, ['CD4','CD8'], TARGETS, [0,1,2,5], ARMS)}
    check(set(r.index) == expected and p.index.equals(r.index) and
          r.role.eq('secondary and exploratory').all(), 'Matched grids')
    n, m, s, g = r.eligible, r.measured, r.sign_among_measured, r.guaranteed
    within = r.index.get_level_values('arm') == 'same_donor'
    sizes = r.index.get_level_values('group').map(SIZES)
    check((r.donors == sizes) & (n == np.where(within, sizes, sizes*(sizes-1))), 'Denominators')
    check((0 <= g) & (g <= s) & (s <= m) & (m <= n) & (r.unresolved == n-g) &
          (r.sign_only_in_measured == s-g) & (r.not_even_sign_in_measured == m-s) &
          (g == r.guaranteed_latest_higher+r.guaranteed_earliest_higher) &
          (m == r.measured_latest_higher+r.measured_earliest_higher) &
          (n-g == r.both_claim_opposite+r.navios_claim_only+r.lx_claim_only+r.neither_claims),
          'Matched decision counts')
    counts = {'N':n, 'M':m, 'S':s, 'G':g}
    for col, val in counts.items():
        check(p[col] == val, 'QC '+col)
    check((p.N_minus_M == n-m) & (p.M_minus_S == m-s) & (p.S_minus_G == s-g) &
          (p.negative_g_in_M+p.zero_g_in_M == m-s) & (p.positive_g_at_most_delta_in_M == s-g) &
          (p.higher_record_zero_lower_bound_any_device_in_M <= m-s) &
          (p.filter(regex='^measured_.*_above_delta$').sum(axis=1) == n-m), 'QC partitions')
    delta = r.index.get_level_values('delta_pp')
    check((s[delta == 0] == g[delta == 0]), 'Direction only')
    check(r[['measured','sign_among_measured','guaranteed','both_claim_opposite']].groupby(
        level=ARM[:-2]+['arm']).diff().fillna(0).le(0), 'Nested thresholds')
    rates = {'M_of_N':100*m/n, 'G_of_N':100*g/n, 'M_minus_G_of_N':100*(m-g)/n,
             'S_of_M':100*s/m, 'G_of_M':100*g/m}
    for col, key in [('measured_of_all_pct','M_of_N'), ('guaranteed_of_all_pct','G_of_N'),
                     ('sign_of_measured_pct','S_of_M'), ('guaranteed_of_measured_pct','G_of_M')]:
        np.testing.assert_allclose(r[col], rates[key], rtol=0, atol=5.001e-7, equal_nan=True)
    means = ['mean_d_pp','mean_g_pp','mean_d_minus_g_pp']
    for col in means:
        check(r[col].isna() == (m == 0), 'Undefined means')
    # Each mean is independently rounded to 6 decimals. A three-term identity
    # is accurate to at most three half-units of the final place.
    np.testing.assert_allclose(r.mean_d_pp-r.mean_g_pp, r.mean_d_minus_g_pp,
                               rtol=0, atol=1.501e-6, equal_nan=True)
    check((m == 0) | ((r.mean_d_pp >= delta) & (r.mean_d_minus_g_pp >= 0)), 'Mean bounds')
    comp = frame(c,'comparisons/{}_comparison.csv').set_index(KEY, verify_integrity=True).sort_index()
    a, d = [r.xs(k, level='arm') for k in ARMS]
    check(comp.index.equals(a.index), 'Comparison grid')
    for col, val in counts.items():
        for prefix, arm in zip(['same_', 'different_'], ARMS):
            check(comp[prefix+col] == val.xs(arm, level='arm'), 'Arm counts')
    for col, val in {**rates, **{k:r[k] for k in means}}.items():
        suffix = '' if col in means else '_pct'
        x, y = [val.xs(k, level='arm') for k in ARMS]
        for prefix, arr in [('same_',x), ('different_',y), ('diff_minus_same_',y-x)]:
            field = prefix + col + ('_pp' if prefix.startswith('diff_') and suffix else suffix)
            tol = 1.501e-6 if col in means and prefix.startswith('diff_') else 5.001e-7
            np.testing.assert_allclose(comp[field], arr, rtol=0, atol=tol, equal_nan=True)
    paired(b, c, a)
    # Scope of the exploratory claims. The 2 pp illustration was chosen after
    # seeing the same-donor results. Ordered pairs within a split share records.
    cd27 = r.index.get_level_values('marker_A') == 'CD27'
    cd8 = r.index.get_level_values('parent') == 'CD8'
    floor = ~cd27 & (~cd8 | (r.index.get_level_values('marker_B') == 'PD1'))
    check((g[floor] == 0) & (p.higher_record_zero_lower_bound_any_device_in_M[floor] == m[floor]),
          'Zero-compatible higher record')
    subset = within & cd27 & cd8
    check((p.negative_g_in_M[subset] == m[subset]) &
          (p.higher_record_zero_lower_bound_any_device_in_M[subset] == 0), 'Overlap without a zero lower endpoint')
    active = ~pd.Series(floor, index=r.index).xs(ARMS[0],level='arm')
    check((d.guaranteed*a.eligible > a.guaranteed*d.eligible) == active, 'Direction of yield difference')
    check(g[within & (~cd27 | cd8)] == 0, 'Same-donor endpoint restriction')
    check((m == 0).sum() == 33, 'Zero denominators')
    print('PASS: 26 selected files, 6 frozen tables, 144 matched rows, 72 paired changes,')
    print('144 paired transfer rows, 144 QC partitions and 72 different-minus-same summaries.')
    for split, expected_lower in zip(SIZES, [31,109,56]):
        key = (split,'CD8','CD27','CD28',2)
        other = (split,'CD8','CD57','PD1',2)
        # Same universe of ordered pairs. A lower bound, not an observed count.
        lower = max(0, d.loc[key,'guaranteed']+d.loc[other,'measured']-d.loc[key,'eligible'])
        check(lower == expected_lower, 'Shared-pair lower bound for '+split)
        def counts_at(x, k):
            return '/'.join(str(x.loc[k,c]) for c in ['guaranteed','measured','eligible'])
        print(split, 'CD8 >2 pp, G/M/N, CD27/CD28 same and different:', counts_at(a,key),
              counts_at(d,key), 'CD57/PD1 different:', counts_at(d,other),
              'Minimum CD27/CD28 guarantees among CD57/PD1 measured pairs:', lower)


if __name__ == '__main__':
    with ZipFile(ROOT/'Cytometry_Stage2A_followup_Stage2B_aggregates.zip') as b, \
         ZipFile(ROOT/'Cytometry_Stage2C_aggregates.zip') as c:
        audit(b, c)
