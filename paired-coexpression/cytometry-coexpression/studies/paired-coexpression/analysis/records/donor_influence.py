"""Secondary and exploratory donor influence analysis. Python 3.9+, stdlib.

    python donor_influence.py FORT input_counts.csv Cytometry_Part_A_stage2A_aggregates.zip FORT_influence.csv

Supply one first-visit group, the same paired input as review_checks.py and a
new output CSV. Six endpoints x four strict gaps x two sources x three subsets.
All exact-count gap and transfer results for this group are checked against the
supplied Stage 2A bundle before writing. No donor IDs or pair rows are written.

all = every strict source claim. source_only = the other instrument's margins
abstain at this gap, excluding BOTH same and opposing certificates. both_opposite
= the margins force opposing directions. These same pairs appear once per
source, with high/low roles swapped. The latter two subsets are retrospective.
Reversals mean ANY opposite measured direction. Confirmed means the measured
gap on the other instrument has the claimed direction and exceeds delta.
High/low roles always follow the source. max_incident counts the largest number
of events involving any one donor, irrespective of role. loo_min/max omit each
paired donor in turn, using all remaining pairs as the yield denominator.
Conditional percentages divide by claims in the subset. Blanks mean undefined.
Ranges exclude undefined values. loo_no_claims counts those deletions. These
are descriptive sensitivity ranges, not confidence intervals.
"""
import argparse
import csv
import io
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from zipfile import ZipFile

from review_checks import (DELTAS, INST, TARGETS, F, bounds, check, common,
                           decision, pct, read_counts, sign)

GROUPS = dict(FORT=14, R1_train=50, R1_validation=50, R1_test=53, R2=52)
ROLE = 'secondary and exploratory'
HASHES = {
    'gap_decisions': 'cc91651bd73ad767365434be4be1234ab075a676c204f88f5f3c4410aa0bdef2',
    'transfer_agreement': '9ab71117fad830ebda7694e3d7cffdf4618b93eb73ed763e91bb236f247cb0d5',
}


def reference(archive, name, group):
    path = 'comparisons/' + name + '.csv'
    check(archive.namelist().count(path) == 1, 'Missing or duplicate reference table')
    content = archive.read(path)
    check(sha256(content).hexdigest() == HASHES[name], 'Unexpected Stage 2A table')
    result = {}
    for row in csv.DictReader(io.StringIO(content.decode('utf-8-sig'))):
        if row['group'] == group and row['precision'] == 'exact':
            key = (row['parent'], row['marker_A'], row['marker_B'],
                   int(row['delta_pp']), row.get('source'))
            check(key not in result and row['role'] == ROLE, 'Invalid reference row')
            result[key] = row
    return result


def verify(reference_rows, key, row):
    expected = reference_rows.pop(key, None)
    check(expected is not None, 'Missing exact Stage 2A reference')
    for field, value in row.items():
        check(str(value) == expected[field], 'Stage 2A mismatch at %s / %s' % (key, field))


def metrics(counts, pairs):
    claims, confirmed, smaller, reversals, ties = counts
    direction = confirmed + smaller
    check(direction + reversals + ties == claims, 'Inconsistent transfer counts')
    return dict(claims=claims, agree_above=confirmed, agree_not_above=smaller,
                other_reversals=reversals, other_ties=ties, agree_direction=direction,
                direction_of_claims_pct=pct(direction, claims),
                above_of_claims_pct=pct(confirmed, claims),
                above_of_all_pct=pct(confirmed, pairs))


def summarize(n, events, delta):
    """Each event contains source-high, source-low and oriented other gap."""
    totals = [0] * 5
    incident = [[0] * 5 for _ in range(n)]
    high, low, rev_high, rev_low = set(), set(), set(), set()
    for h, l, gap in events:
        high.add(h)
        low.add(l)
        category = 1 if gap > delta else 2 if gap > 0 else 3 if gap < 0 else 4
        if gap < 0:
            rev_high.add(h)
            rev_low.add(l)
        for counts in (totals, incident[h], incident[l]):
            counts[0] += 1
            counts[category] += 1
    row = metrics(totals, n*(n-1)//2)
    reduced_pairs = (n-1)*(n-2)//2
    leave = [metrics([x-y for x, y in zip(totals, lost)], reduced_pairs)
             for lost in incident]
    ranges = {}
    for field in row:
        defined = [r[field] for r in leave if r[field] != '']
        ranges['loo_min_' + field] = min(defined, default='')
        ranges['loo_max_' + field] = max(defined, default='')
    row.update(distinct_high=len(high), distinct_low=len(low),
               distinct_reversal_high=len(rev_high), distinct_reversal_low=len(rev_low),
               max_incident_claims=max(x[0] for x in incident),
               max_incident_reversals=max(x[3] for x in incident),
               loo_pairs=reduced_pairs, loo_no_claims=sum(r['claims'] == 0 for r in leave))
    row.update(ranges)
    return row


def analyze(group, counts, stage2a):
    data, donors = read_counts(counts)
    n = len(donors)
    check(n == GROUPS[group], 'Unexpected donor count for this group')
    with ZipFile(stage2a) as archive:
        gaps = reference(archive, 'gap_decisions', group)
        transfers = reference(archive, 'transfer_agreement', group)
    pairs = list(combinations(range(n), 2))
    m = len(pairs)
    rows = []
    for ep in TARGETS:
        records = [[data[(d, inst, *ep)] for inst in INST] for d in donors]
        limits = [[bounds(a, b, None) for a, b, _ in row] for row in records]
        truth = {(i, j): tuple(records[i][k][2] - records[j][k][2] for k in range(2))
                 for i, j in pairs}
        for pp in DELTAS:
            delta = F(pp, 100)
            base = dict(group=group, role=ROLE, parent=ep[0], marker_A=ep[1],
                        marker_B=ep[2], donors=n, all_pairs=m, precision='exact', delta_pp=pp)
            flags = {(i, j): tuple(decision(limits[i][k], limits[j][k], delta)
                                   for k in range(2)) for i, j in pairs}
            if pp == 0:
                direction = flags
            measured = [p for p in pairs if common(*map(sign, truth[p]))
                        and min(map(abs, truth[p])) > delta]
            above = len(measured)
            signed = sum(bool(common(*direction[p])) for p in measured)
            agreed = sum(bool(common(*f)) for f in flags.values())
            opposite = sum(a*b < 0 for a, b in flags.values())
            only = [sum(bool(f[k]) and not f[1-k] for f in flags.values()) for k in range(2)]
            verify(gaps, (*ep, pp, None), dict(
                **base, measured_above=above, without_measured_agreement=m-above,
                sign_among_measured=signed, sign_only_in_measured=signed-agreed,
                not_even_sign_in_measured=above-signed, guaranteed=agreed,
                unresolved=m-agreed, both_claim_opposite=opposite, navios_claim_only=only[0],
                lx_claim_only=only[1], neither_claims=m-agreed-opposite-sum(only),
                sign_of_measured_pct=pct(signed, above),
                guaranteed_of_measured_pct=pct(agreed, above), guaranteed_of_all_pct=pct(agreed, m)))
            for k, source in enumerate(INST):
                info = dict(**base, source=source, other=INST[1-k])
                subsets = dict(all=[], source_only=[], both_opposite=[])
                for p, f in flags.items():
                    if not f[k]:
                        continue
                    check(f[k]*truth[p][k] > delta, 'Invalid source certificate')
                    h, l = p if f[k] > 0 else p[::-1]
                    event = (h, l, f[k]*truth[p][1-k])
                    subsets['all'].append(event)
                    if not f[1-k]:
                        subsets['source_only'].append(event)
                    elif f[k] != f[1-k]:
                        subsets['both_opposite'].append(event)
                for subset, events in subsets.items():
                    s = summarize(n, events, delta)
                    if subset == 'all':
                        full = {field: s[field] for field in metrics([0]*5, m)}
                        verify(transfers, (*ep, pp, source), dict(
                            **info, **full, abstentions=m-s['claims'],
                            direction_of_all_pct=pct(s['agree_direction'], m)))
                        all_stats = s
                    elif subset == 'source_only':
                        check(s['claims'] == only[k] and
                              s['agree_above'] == all_stats['agree_above'] - agreed and
                              s['other_reversals'] == all_stats['other_reversals'] - opposite,
                              'Source-only partition mismatch')
                    else:
                        check(s['claims'] == s['other_reversals'] == opposite,
                              'Opposing certificate mismatch')
                    rows.append(dict(**info, subset=subset, **s))
    check(not gaps and not transfers and len(rows) == 144, 'Incomplete audit')
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('group', choices=GROUPS)
    parser.add_argument('counts', type=Path)
    parser.add_argument('stage2a', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    rows = analyze(args.group, args.counts, args.stage2a)
    with args.output.open('x', newline='', encoding='utf-8') as file:
        writer = csv.DictWriter(file, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(args.group, 'Stage 2A exact tables verified,', len(rows), 'aggregate rows written')


if __name__ == '__main__':
    main()
