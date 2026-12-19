"""Audit two aggregate ZIPs using Python 3, NumPy and pandas.

Usage: python verify_stage1.py FIRST_RUN.zip STAGE1.zip
Checks saved summaries only. Exposure replay, individual masks and event-level
coverage cannot be independently reconstructed from aggregate tables.
"""
import argparse
import hashlib
import json
from zipfile import ZipFile

import numpy as np
import pandas as pd

DONORS = dict(FORT=14, R1_train=50, R1_validation=50, R1_test=53, R2=52)
TARGETS = [('CD27', 'CD28'), ('CD57', 'CD27'), ('CD57', 'PD1')]
SUB, EQ, EQ4, ALT, ALT4 = METHODS = [
    'joint_subset', 'equal_original', 'equal_signs', 'direct80_original', 'direct80_signs']
END = ['group', 'parent', 'marker_A', 'marker_B']
CASE = END + ['overlap_pct']
KEY = CASE + ['method']
TOL = 1e-8


def check(ok, label):
    if not np.all(ok):
        raise ValueError(label)


def compare(observed, expected):
    """One-to-one join on named keys, rejecting duplicates and missing rows."""
    a, b = observed.sort_index(), expected.sort_index()
    check(a.index.is_unique and b.index.is_unique and a.index.equals(b.index), 'Key mismatch')
    diff = (a[b.columns] - b).abs()
    check(diff.to_numpy() < TOL, 'Disagreement in ' + str(diff.columns.tolist()))
    return diff.max()


def read(z, path):
    return pd.read_csv(z.open(path + '.csv'), keep_default_na=False, na_values=[''],
                       float_precision='round_trip')


def read_stage(z):
    log = read(z, 'comparison_checks').set_index('group', verify_integrity=True)
    flags = ['exposures_match', 'original_intervals_match', 'nesting_checked', 'passed',
             'coverage_match', 'abstentions_match', 'component_coverage_implies_truth',
             'original_sampler_exposures']
    check(log.donors.to_dict() == DONORS and log[flags].eq(True).all().all(), 'Run flags')
    check(log.loc['R2', 'role'] == 'secondary and exploratory', 'R2 role')
    check(log.original_exposure_rows == log.donors * 2 * 6 * 3 * 30, 'Exposure count')
    check((log.independent_rows == 90) & (log.independent_max_abs < TOL) &
          (log.baseline_matched == 36) & (log.actual_rows == 90), 'Reported checks')
    parts = []
    for name, n in DONORS.items():
        for file, col in [('overlap_results.csv', 'results_sha256'), ('checks.json', 'checks_sha256')]:
            raw = z.read(name + '/' + file)
            check(hashlib.sha256(raw).hexdigest() == log.loc[name, col], name + '/' + file)
        meta = json.loads(z.read(name + '/checks.json'))
        check((meta['donors'], meta['masks'], meta['alpha'], meta['seed']) ==
              (n, 30, 0.05, 20261218), name + ' settings')
        d = read(z, name + '/overlap_results').assign(group=name)
        check((d.donors == n) & (d.pairs == n*(n-1)//2) & (d.masks == 30) &
              (d.intervals == 2*n*30), name + ' denominators')
        parts.append(d)
    x = pd.concat(parts, ignore_index=True)
    keys = {(g, p, a, b, r, m) for g in DONORS for p in ['CD4', 'CD8']
            for a, b in TARGETS for r in [5, 10, 20] for m in METHODS}
    check(len(x) == 450 and set(x.set_index(KEY).index) == keys, 'Incomplete design')
    check(x.groupby(END).concordant.nunique() == 1, 'Concordance changed')
    check((x.mean_correct >= 0) & (x.mean_correct <= x.concordant) &
          (x.concordant <= x.pairs) & (x.mean_abstained >= 0) &
          (x.mean_width_pp.between(0, 100)), 'Result limits')
    check(abs(x.mean_correct + x.mean_abstained + x.total_wrong/x.masks - x.pairs) < TOL,
          'Decision counts')
    check((x.empty == 0) & (x.total_wrong == 0), 'Empty interval or incorrect order')
    check((x.families_with_miss.between(0, 30)) & (x.misses >= x.families_with_miss) &
          (x.misses <= 2*x.donors*x.families_with_miss), 'Miss counts')
    check(abs(30*x.mean_correct - np.rint(30*x.mean_correct)) < TOL, 'Integer totals')
    return x


def first_run(z, follow, x):
    def base(name):
        return read(z, name).rename(columns={'cohort': 'group', 'percent_joint': 'overlap_pct'})
    bridge = base('bridge_summary').query('denominator == "parent_count"')
    def subset(d):
        mapping = {'joint_subset_alone': SUB, 'combined': EQ}
        part = d[d.partition.eq('none') & d.design.isin(mapping)].copy()
        part['method'] = part.design.map(mapping)
        return part.set_index(KEY, verify_integrity=True).sort_index()
    old = subset(bridge).rename(columns={'eligible_pairs': 'pairs', 'same_order': 'concordant',
                                         'mean_abstentions': 'mean_abstained'})
    coverage = subset(base('interval_coverage')).rename(
        columns={'missed_intervals': 'misses', 'empty_intersections': 'empty'})
    current = x[x.method.isin([SUB, EQ])].set_index(KEY)
    fields = ['mean_correct', 'total_wrong', 'mean_width_pp']
    errors = compare(current, old[fields + ['mean_abstained', 'donors', 'pairs', 'masks', 'concordant']])
    compare(current, coverage[['intervals', 'misses', 'families_with_miss', 'empty']])
    print('Matched baseline rows:', len(old), 'max difference over three original metrics:',
          '%.4g' % errors[fields].max())
    # The summary in Stage 1 describes the first run only.
    summary = old.xs(EQ, level='method').delta_vs_joint_only.unstack('overlap_pct')
    summary.columns = ['delta_%dpct' % n for n in summary.columns]
    best = bridge.groupby(END + ['design']).mean_correct.max().unstack()
    summary['joint40_minus_best_other_sampled'] = best.joint - best.drop(columns='joint').max(axis=1)
    compare(read(follow, 'new_summary').rename(columns={'cohort': 'group'}).set_index(END), summary)
    check((summary.joint40_minus_best_other_sampled > 0) &
          (best.joint > x.groupby(END).mean_correct.max()), 'Direct 40% benchmark')
    paired = read(follow, 'paired_comparisons').set_index(KEY)
    cols = ['masks_better', 'masks_same', 'masks_worse', 'mean_gained_vs_subset',
            'mean_lost_vs_subset', 'delta_vs_subset']
    compare(paired.xs(EQ, level='method'), old.xs(EQ, level='method').rename(columns={
        'masks_equal': 'masks_same', 'gain_correct_pairs': 'mean_gained_vs_subset',
        'lost_correct_pairs': 'mean_lost_vs_subset', 'delta_vs_joint_only': 'delta_vs_subset'})[cols])


def paired_checks(z, x, means):
    index = x.set_index(KEY)
    control = index.xs(SUB, level='method').mean_correct.rename('mean_subset')
    rows = index.join(control, on=CASE)
    check(abs(rows.mean_correct - rows.mean_subset - rows.delta_vs_subset) < TOL, 'Subset delta')
    c = rows[rows.index.get_level_values('method') != SUB].join(means[EQ], on=CASE)
    check(abs(c.mean_correct - c[EQ] - c.mean_gain_vs_original + c.mean_lost_vs_original)
          < TOL, 'Original gain/loss')
    p = read(z, 'paired_comparisons').set_index(KEY)
    compare(p, c[['masks', 'pairs', 'mean_correct', 'mean_subset', 'delta_vs_subset']])
    check(abs(p.mean_gained_vs_subset - p.mean_lost_vs_subset - p.delta_vs_subset) < TOL,
          'Subset gain/loss')
    check(abs(p.sum_delta - p.delta_vs_subset*p.masks) < TOL, 'Mask sums')
    b, t, w = p.masks_better, p.masks_same, p.masks_worse
    check((b+t+w == 30) & (b >= 0) & (t >= 0) & (w >= 0) &
          ((p.max_delta > 0) == (b > 0)) & ((p.min_delta < 0) == (w > 0)) &
          (p.sum_delta >= b + w*p.min_delta) & (p.sum_delta <= b*p.max_delta - w),
          'Mask signs or ranges')
    r2 = p.reset_index().query('group=="R2" and parent=="CD8" and method=="direct80_signs"')
    print('Secondary exploratory R2, CD8, four quadrants and 80/10/10:')
    print(r2[['marker_A','marker_B','overlap_pct','mean_correct','mean_subset','delta_vs_subset',
              'masks_better','masks_same','masks_worse']].round(3).to_string(index=False))


def coverage_checks(z, x):
    c = x.groupby(['group', 'method']).agg(
        intervals=('intervals','sum'), misses=('misses','sum'), mask_families=('masks','sum'),
        families_with_miss=('families_with_miss','sum'), empty=('empty','sum'),
        total_wrong=('total_wrong','sum'), min_mean_abstained=('mean_abstained','min'),
        max_mean_abstained=('mean_abstained','max'))
    compare(read(z,'coverage_summary').set_index(['group','method']), c)
    misses = c.misses.unstack()
    check((misses[ALT] > misses[EQ]) & (misses[ALT4] > misses[EQ4]), 'Allocation misses')
    print('Missed count intervals by group and procedure:')
    print(misses[METHODS].to_string())


def contrasts(z, x, means):
    out = pd.DataFrame({'mean_subset': means[SUB]})
    for m in METHODS[1:]:
        out['delta_' + m] = means[m] - means[SUB]
    out['signs_at_equal'] = means[EQ4] - means[EQ]
    out['signs_at_direct80'] = means[ALT4] - means[ALT]
    out['allocation_without_signs'] = means[ALT] - means[EQ]
    out['allocation_with_signs'] = means[ALT4] - means[EQ4]
    out['interaction'] = out.signs_at_direct80 - out.signs_at_equal
    compare(read(z, 'overlap_contrasts').set_index(CASE), out)
    cd8 = out.query('parent=="CD8" and overlap_pct==20')
    check(cd8[['allocation_without_signs', 'allocation_with_signs']].min(axis=1) >
          cd8[['signs_at_equal', 'signs_at_direct80']].max(axis=1), 'CD8 allocation effect')
    widths = x.pivot(index=CASE, columns='method', values='mean_width_pp')
    misses = x.pivot(index=CASE, columns='method', values='misses')
    # Compare integer sums across 30 masks, avoiding rounding artifacts around zero.
    totals = (means*30).round().astype('int64')
    for before, after in [(EQ, EQ4), (ALT, ALT4)]:
        diff = totals[after] - totals[before]
        check((widths[after] < widths[before]) & (misses[after] == misses[before]) &
              (diff >= 0), 'Four-quadrant effects')
        print(after, 'narrower in 90, more correct in', (diff > 0).sum(), 'of 90')
    for parent in ['CD8', 'CD4']:
        a = totals.xs(parent, level='parent')
        for m in METHODS:
            absolute = a[m].unstack('overlap_pct')[[5, 10, 20]]
            rising = (np.diff(absolute, axis=1) > 0).all(axis=1)
            if parent == 'CD8':
                check(rising, 'Absolute recovery under ' + m)
            if m != SUB:
                gain = (a[m] - a[SUB]).unstack('overlap_pct')[[5, 10, 20]]
                falling = (np.diff(gain, axis=1) < 0).all(axis=1)
                check(gain != 0, 'Zero mean gain')
                print(parent, m, 'positive at 5,10,20%:', (gain > 0).sum().tolist(),
                      'strictly decreasing gains:', falling.sum(), 'of', len(gain))
                if parent == 'CD8':
                    check(falling, 'CD8 trend under ' + m)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('first_run')
    parser.add_argument('stage1')
    args = parser.parse_args()
    with ZipFile(args.first_run) as old, ZipFile(args.stage1) as z:
        x = read_stage(z)
        means = x.pivot(index=CASE, columns='method', values='mean_correct')
        first_run(old, z, x)
        paired_checks(z, x, means)
        coverage_checks(z, x)
        contrasts(z, x, means)
    print('All aggregate checks passed.')


if __name__ == '__main__':
    main()
