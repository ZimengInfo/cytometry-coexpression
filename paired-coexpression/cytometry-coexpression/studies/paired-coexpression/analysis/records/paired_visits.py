"""Optional, exploratory within-donor R1 analysis. Python 3.9+, standard library.

    python paired_visits.py R1_train earliest.csv latest.csv roster.csv NEW_OUT

Run separately for R1_train, R1_validation and R1_test. Each counts file uses
review_checks.py format (12 rows per donor, both instruments, one specimen).
Earliest may contain the full official first-visit split or just the repeat
donors. Latest must contain only the repeat donors. If a group column is
included it must match. Verify file provenance against the official split
locally, as the counts format need not include a group identifier.

Provide a roster of ALL observed visits of repeat donors only, one row per
visit with group,donor,specimen and visit_ordinal (integer) or date (YYYY-MM-DD)
or both. Visit order must be unambiguous within each donor. Gaps are allowed.
Frozen donor/visit totals are 16/41, 24/70 and 20/50 respectively. The runner
checks extrema against this roster. It cannot detect omitted visits replaced
with other records, or verify the underlying gates. Do not drop failed donors.

changes.csv (24 rows) describes latest minus earliest across donors, one
contrast each, six plots and strict cutoffs of 0, 1, 2 and 5 percentage points.
Measured changes use the joint counts. Guaranteed changes use exact margins
only. A common change requires the same direction beyond the cutoff on both
instruments. Unresolved includes opposing claims, one claim and neither.
transfer.csv (48 rows) evaluates each source's claims on all repeat donors
against the other instrument's measured change, without filtering on agreement.
Blank conditional percentages mean no denominator. Only aggregates are written.
"""
import argparse
import csv
from collections import defaultdict
from datetime import date
from fractions import Fraction
from pathlib import Path

from review_checks import (DELTAS, INST, TARGETS, bounds, check, common,
                           decision, pct, read_counts, sign)

# All first visits, repeat donors, observed visits among repeat donors.
SPLITS = {'R1_train': (50, 16, 41), 'R1_validation': (50, 24, 70),
          'R1_test': (53, 20, 50)}


def roster_extrema(path, group):
    visits = defaultdict(list)
    specimens = set()
    with path.open(encoding='utf-8-sig', newline='') as f:
        reader = csv.DictReader(f)
        fields = reader.fieldnames or []
        check(len(fields) == len(set(fields)) and
              {'group', 'donor', 'specimen'} <= set(fields) and
              {'visit_ordinal', 'date'} & set(fields), 'Invalid roster headers')
        for row in reader:
            check(None not in row and None not in row.values(), 'Malformed roster')
            donor, sample = (row[k].strip() for k in ('donor', 'specimen'))
            check(row['group'].strip() == group and donor and sample and
                  sample not in specimens, 'Invalid roster group, key or specimen')
            specimens.add(sample)
            order = []
            if 'visit_ordinal' in fields:
                order.append(int(row['visit_ordinal']))
            if 'date' in fields:
                raw = row['date'].strip()
                day = date.fromisoformat(raw)
                check(day.isoformat() == raw, 'Use YYYY-MM-DD dates')
                order.append(day)
            visits[donor].append((order, sample))
    check((len(visits), len(specimens)) == SPLITS[group][1:],
          'Unexpected repeat donor or visit totals')
    extrema = {}
    for donor, rows in visits.items():
        rows.sort()
        check(len(rows) >= 2 and all(all(x < y for x, y in zip(a[0], b[0]))
              for a, b in zip(rows, rows[1:])), 'Missing, tied or conflicting visit order')
        extrema[donor] = (rows[0][1], rows[-1][1])
    return extrema, specimens


def load(group, earliest, latest, roster):
    extrema, specimens = roster_extrema(roster, group)
    datasets = []
    for index, path in enumerate((earliest, latest)):
        data, donors = read_counts(path)
        allowed = {len(extrema)} if index else {len(extrema), SPLITS[group][0]}
        check(len(donors) in allowed and set(extrema) <= set(donors),
              'Incorrect counts file size or missing repeat donor')
        with path.open(encoding='utf-8-sig', newline='') as f:
            for row in csv.DictReader(f):
                check(row.get('group', group).strip() == group, 'Incorrect split')
                donor, sample = (row[k].strip() for k in ('donor', 'specimen'))
                if donor in extrema:
                    check(sample == extrema[donor][index], 'Wrong visit specimen')
                else:
                    check(sample not in specimens, 'Ambiguous specimen across visits')
        datasets.append(data)
    return sorted(extrema), datasets[0], datasets[1]


def audit(group, donors, first, last):
    changes, transfer = [], []
    n = len(donors)
    for ep in TARGETS:
        # Each entry is (earliest limits, latest limits, measured change).
        def record(key):
            a, b, q = first[key]
            x, y, r = last[key]
            return bounds(a, b, None), bounds(x, y, None), r - q
        records = [[record((d, inst, *ep)) for inst in INST] for d in donors]
        for pp in DELTAS:
            delta = Fraction(pp, 100)
            base = dict(group=group, role='secondary and exploratory', parent=ep[0],
                        marker_A=ep[1], marker_B=ep[2], donors=n, delta_pp=pp)
            measured, claims, direction = [], [], []
            for pair in records:
                measured.append(tuple(sign(v) if abs(v) > delta else 0 for _, _, v in pair))
                claims.append(tuple(decision(b, a, delta) for a, b, _ in pair))
                direction.append(common(*(decision(b, a, 0) for a, b, _ in pair)))
                check(all(c == 0 or c == m for c, m in zip(claims[-1], measured[-1])),
                      'Claim contradicts source measurement')
            row = dict(base)
            for label, flags in [('measured', measured), ('guaranteed', claims)]:
                for k, inst in enumerate(INST):
                    row[label+'_'+inst+'_increase'] = sum(f[k] == 1 for f in flags)
                    row[label+'_'+inst+'_decrease'] = sum(f[k] == -1 for f in flags)
                both = [common(*f) for f in flags]
                row[label+'_increase'] = both.count(1)
                row[label+'_decrease'] = both.count(-1)
                row[label] = n - both.count(0)
            m, g = row['measured'], row['guaranteed']
            s = sum(bool(d) and d == common(*v) for d, v in zip(direction, measured))
            opposite = sum(a*b == -1 for a, b in claims)
            nav = sum(bool(a) and not b for a, b in claims)
            lx = sum(bool(b) and not a for a, b in claims)
            neither = claims.count((0, 0))
            check(g <= s <= m <= n and g+opposite+nav+lx+neither == n,
                  'Change accounting failed')
            row.update(sign_among_measured=s, sign_only_in_measured=s-g,
                       not_even_sign_in_measured=m-s, unresolved=n-g,
                       both_claim_opposite=opposite, navios_claim_only=nav,
                       lx_claim_only=lx, neither_claims=neither,
                       guaranteed_of_all_pct=pct(g, n), guaranteed_of_measured_pct=pct(g, m))
            changes.append(row)
            for k, inst in enumerate(INST):
                aligned = [f[k]*pair[1-k][2] for f, pair in zip(claims, records) if f[k]]
                total = len(aligned)
                above = sum(v > delta for v in aligned)
                short = sum(0 < v <= delta for v in aligned)
                tied = aligned.count(0)
                reverse = sum(v < 0 for v in aligned)
                check(above+short+tied+reverse == total and g <= above and reverse >= opposite,
                      'Transfer accounting failed')
                transfer.append(dict(**base, source=inst, other=INST[1-k],
                    claimed=total, abstained=n-total, same_direction_above_delta=above,
                    same_direction_at_most_delta=short, tied=tied, opposite=reverse,
                    success_of_claims_pct=pct(above, total), success_of_all_pct=pct(above, n)))
    return {'changes.csv': changes, 'transfer.csv': transfer}


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('group', choices=SPLITS)
    for key in ('earliest', 'latest', 'roster', 'out'):
        parser.add_argument(key, type=Path)
    args = parser.parse_args()
    if args.out.exists():
        parser.error('Output path must be new.')
    tables = audit(args.group, *load(args.group, args.earliest, args.latest, args.roster))
    args.out.mkdir(parents=True, exist_ok=False)
    for name, rows in tables.items():
        with (args.out/name).open('x', encoding='utf-8', newline='') as f:
            writer = csv.DictWriter(f, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
        print(name, len(rows), 'aggregate rows')


if __name__ == '__main__':
    main()
