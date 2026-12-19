"""Descriptive R1 visit control, secondary and exploratory. Python 3.9+, stdlib.

  python -B matched_control.py R1_train earliest.csv latest.csv roster.csv Cytometry_Stage2A_followup_Stage2B_aggregates.zip R1_train_matched.csv

Run separately for R1_train, R1_validation and R1_test with the unchanged
paired_visits.py and review_checks.py. Use the same counts and complete roster
of repeat visits as Stage 2B. Verify provenance locally. The runner validates
the observed visit extrema and reproduces both frozen paired CSVs for this
split before evaluating any different-donor contrasts. CSV equality alone
cannot verify donor identities, gates or original data provenance.

One new aggregate CSV, 48 rows per split. Same-donor contrasts compare latest
j with earliest i where i = j. Different-donor controls use every i != j,
retaining BOTH ordered combinations and keeping the instruments paired.
Each earliest and latest specimen appears n-1 times in the control. N is
eligible, n or n(n-1) respectively. Signs always mean latest minus earliest.
Positive and negative cross-donor differences are not longitudinal changes.

M = measured (same direction on both, both measured absolute gaps > delta).
S = sign_among_measured (M cases with direction forced by both margin sets).
G = guaranteed (both margin sets force the same strict gap above delta).
Percentages are M/N, G/N, S/M and G/M. Empty denominators yield blanks.
Within M, align both records to the common measured direction. d is the
smaller measured gap and g the smaller lower_high minus upper_low bound
across instruments. g can be negative. Fields mean_d_pp, mean_g_pp and
mean_d_minus_g_pp average d, g and their difference over M in pp. The minima
can be on different devices. All comparisons use exact rational arithmetic,
with six-decimal rounding for presentation only.

The repeated comparisons are dependent. Do not treat them as independent
sample units, pool groups, tune cutoffs, or infer biological effects.
"""
import argparse
import csv
from fractions import Fraction
import hashlib
import io
from pathlib import Path
from zipfile import ZipFile

import paired_visits as pv
from review_checks import INST, TARGETS, bounds, check, pct

# Original member digests allow storage systems to repackage the container.
FROZEN = {
    'R1_train': {
        'changes.csv': 'eb8d7c9d6e60045db1ffbae07e6ae4910ab08d1ec6f191ef1a9bc8e2c1ca4220',
        'transfer.csv': 'b8897b41e26b3b8e606b98c0ba18992e3277be5682fbc055b8f9a4938a1e283e'},
    'R1_validation': {
        'changes.csv': '9a5acfe91229c592850da8788e90f6b8a53fd8fe9822da71a88792310c9513b4',
        'transfer.csv': 'a3d6ff92327cf5845eeb6354f2cb405a7f1d3cc8c816b6a75c2fa22692e1bcfb'},
    'R1_test': {
        'changes.csv': '6052ade9b2e2931659d5a4e96c469dbf40148b801c8bc1a3241190228ceb01cc',
        'transfer.csv': 'e1dfbd1793340a752820936e475ee80e55b27bb5f6038ebab42f9bbb1a3ff786'}
}


def verify_paired(group, paired, archive):
    with ZipFile(archive) as z:
        for name, size in [('changes.csv', 24), ('transfer.csv', 48)]:
            member = f'visits/{group}/{name}'
            check(z.namelist().count(member) == 1, 'Missing or duplicate ' + member)
            rows = paired[name]
            check(len(rows) == size, 'Unexpected row count for ' + member)
            stream = io.StringIO(newline='')
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
            expected = stream.getvalue().encode('utf-8')
            check(z.getinfo(member).file_size == len(expected), 'Stage 2B size mismatch for ' + member)
            actual = z.read(member)
            check(hashlib.sha256(actual).hexdigest() == FROZEN[group][name],
                  'Unexpected reference hash for ' + member)
            check(actual == expected, 'Paired replay differs from ' + member)


def add_gap_means(keys, early, late, changes):
    """Attach descriptive means to each aggregate, verifying M, S and G."""
    for ep in TARGETS:
        concordant = []
        for key in keys:
            observed, limits = [], []
            for inst in INST:
                a, b, q = early[(key, inst, *ep)]
                x, y, r = late[(key, inst, *ep)]
                observed.append(r-q)
                limits.append((bounds(a,b,None), bounds(x,y,None)))
            if observed[0]*observed[1] <= 0:
                continue
            d = min(abs(v) for v in observed)
            g = min((l[0]-e[1] if observed[0] > 0 else e[0]-l[1]) for e,l in limits)
            check(g <= d, 'Gap bound exceeds measured gap')
            concordant.append((d, g))
        targets = [r for r in changes if (r['parent'], r['marker_A'], r['marker_B']) == ep]
        for r in targets:
            cutoff = Fraction(r['delta_pp'], 100)
            pairs = [(d, g) for d,g in concordant if d > cutoff]
            count = len(pairs)
            check(count == r['measured'] and
                  sum(g > 0 for d,g in pairs) == r['sign_among_measured'] and
                  sum(g > cutoff for d,g in pairs) == r['guaranteed'],
                  'Inconsistent measured and guaranteed gap counts')
            ds, gs = sum(d for d,g in pairs), sum(g for d,g in pairs)
            for field, value in [('mean_d_pp', ds), ('mean_g_pp', gs),
                                 ('mean_d_minus_g_pp', ds-gs)]:
                r[field] = round(float(100*value/count),6) if count else ''
    return changes


def other_pairs(group, donors, first, last):
    # A temporary key per ordered comparison lets paired_visits.audit apply
    # precisely the same per-contrast rule. Both devices use the same i and j.
    keys = [(i, j) for i in donors for j in donors if i != j]
    check(len(keys) == len(donors)*(len(donors)-1), 'Invalid ordered pair count')
    early, late = {}, {}
    for i, j in keys:
        for inst in INST:
            for ep in TARGETS:
                early[((i, j), inst, *ep)] = first[(i, inst, *ep)]
                late[((i, j), inst, *ep)] = last[(j, inst, *ep)]
    changes = pv.audit(group, keys, early, late)['changes.csv']
    return add_gap_means(keys, early, late, changes)


def summarize(row, arm, n):
    total = n if arm == 'same_donor' else n*(n-1)
    m, s, g = (row[key] for key in ('measured', 'sign_among_measured', 'guaranteed'))
    rest = sum(row[k] for k in ('both_claim_opposite', 'navios_claim_only',
                                  'lx_claim_only', 'neither_claims'))
    check(row['donors'] == total and 0 <= g <= s <= m <= total and
          rest == row['unresolved'] == total-g, 'Contrast accounting failed')
    out = {k: row[k] for k in ('group', 'role', 'parent', 'marker_A', 'marker_B', 'delta_pp')}
    out.update(arm=arm, donors=n, eligible=total)
    for label in ('measured', 'guaranteed'):
        out[label] = row[label]
        out[label+'_latest_higher'] = row[label+'_increase']
        out[label+'_earliest_higher'] = row[label+'_decrease']
    for k in ('sign_among_measured', 'sign_only_in_measured', 'not_even_sign_in_measured',
              'both_claim_opposite', 'navios_claim_only', 'lx_claim_only', 'neither_claims', 'unresolved'):
        out[k] = row[k]
    out.update(measured_of_all_pct=pct(m,total), guaranteed_of_all_pct=pct(g,total),
               sign_of_measured_pct=pct(s,m), guaranteed_of_measured_pct=pct(g,m))
    for k in ('mean_d_pp', 'mean_g_pp', 'mean_d_minus_g_pp'):
        out[k] = row[k]
    return out


def run(group, earliest, latest, roster, archive, output):
    if output.exists():
        raise FileExistsError('A new output CSV is required.')
    donors, first, last = pv.load(group, earliest, latest, roster)
    paired = pv.audit(group, donors, first, last)
    verify_paired(group, paired, archive)
    add_gap_means(donors, first, last, paired['changes.csv'])
    controls = other_pairs(group, donors, first, last)
    check(len(controls) == 24, 'Incomplete control grid')
    rows = []
    for x, y in zip(paired['changes.csv'], controls):
        check(all(x[k] == y[k] for k in ('group','parent','marker_A','marker_B','delta_pp')),
              'Misaligned grids')
        rows.append(summarize(x, 'same_donor', len(donors)))
        rows.append(summarize(y, 'different_donors', len(donors)))
    with output.open('x', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    return len(rows)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('group', choices=pv.SPLITS)
    for arg in ('earliest', 'latest', 'roster', 'archive', 'output'):
        p.add_argument(arg, type=Path)
    args = p.parse_args()
    count = run(**vars(args))
    print(args.group, 'both paired references verified,', count, 'descriptive aggregate rows written')
