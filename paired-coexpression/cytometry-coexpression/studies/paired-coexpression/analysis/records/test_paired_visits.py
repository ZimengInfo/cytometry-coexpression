"""Synthetic tests only. Run python -B -m unittest -v test_paired_visits."""
import csv
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import paired_visits as pv
from review_checks import FIELDS


def write(path, fields, rows):
    with path.open('w', newline='', encoding='utf-8') as f:
        writer = csv.writer(f)
        writer.writerow(fields)
        writer.writerows(rows)


class PairedTest(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.paths = [Path(temp.name)/x for x in ('first.csv', 'last.csv', 'roster.csv')]
        self.fixture()

    def fixture(self, group='R1_train', full=False, order='both'):
        self.group = group
        all_n, repeats, visits = pv.SPLITS[group]
        self.first, self.last, self.roster = [], [], []
        self.headers = ['group', 'donor', 'specimen', 'visit_ordinal', 'date']
        if order != 'both':
            self.headers.remove(order)
        for i in range(all_n if full else repeats):
            donor = 'fixture-%03d' % i
            count = 2 + int(i < visits-2*repeats)
            # Last ordinal skips a number, roster rows are in reverse order.
            times = [1, 2, 4] if count == 3 else [1, 4]
            if i < repeats:
                for t in reversed(times):
                    rr = dict(group=group, donor=donor, specimen=donor+'-'+str(t),
                              visit_ordinal=t, date='2000-01-0'+str(t))
                    self.roster.append([rr[x] for x in self.headers])
            for j, rows in enumerate([self.first, self.last]):
                if j and i >= repeats:
                    continue
                for k, inst in enumerate(pv.INST):
                    for ep in pv.TARGETS:
                        diff = [(6,6), (-6,-6), (6,-6), (6,5), (0,-6),
                                (5,5), (4,-4), (6,6), (6,6)]
                        active = ep == pv.TARGETS[0] and i < len(diff)
                        q = 30 + (diff[i][k] if j and active else 0)
                        # Donor 7 has an unresolved direction, donor 8 a strict
                        # sign but only a 5 pp lower bound on a measured 6 pp rise.
                        u, v = 100-q, 0  # One 100% margin fixes q.
                        if active and i == 7:
                            u = v = 8
                        elif active and i == 8:
                            u = v = 32 if j else 1
                        rows.append([donor, donor+('-4' if j else '-1'), inst, *ep,
                                     200, 100, q, u, v, 100-q-u-v])
        self.save()

    def save(self):
        write(self.paths[0], FIELDS, self.first)
        write(self.paths[1], FIELDS, self.last)
        write(self.paths[2], self.headers, self.roster)

    def test_counts_and_strict_cutoff(self):
        out = pv.audit(self.group, *pv.load(self.group, *self.paths))
        rows, transfer = out['changes.csv'], out['transfer.csv']
        self.assertEqual((len(rows), len(transfer)), (24, 48))
        r = rows[3]
        expected = dict(delta_pp=5, measured=4, sign_among_measured=3, guaranteed=2,
                        guaranteed_increase=1, guaranteed_decrease=1, unresolved=14,
                        both_claim_opposite=1, navios_claim_only=1, lx_claim_only=1,
                        neither_claims=11, guaranteed_navios_increase=3,
                        guaranteed_lx_decrease=3, guaranteed_of_measured_pct=50,
                        guaranteed_of_all_pct=12.5)
        self.assertEqual({k:r[k] for k in expected}, expected)
        for t, results in zip(transfer[6:8], [(4,12,2,1,0,1), (4,12,2,0,1,1)]):
            self.assertEqual(tuple(t[k] for k in ('claimed','abstained',
                'same_direction_above_delta','same_direction_at_most_delta',
                'tied','opposite')), results)
        self.assertEqual(rows[4]['guaranteed_of_measured_pct'], '')
        self.assertEqual(transfer[8]['success_of_claims_pct'], '')
        self.assertEqual(transfer[8]['success_of_all_pct'], 0)
        self.assertFalse(any('fixture-000' in str(row) for table in out.values() for row in table))

    def test_full_split_and_single_order_fields(self):
        for group, field in zip(pv.SPLITS, ['date', 'visit_ordinal', 'both']):
            self.fixture(group, full=True, order=field)
            donors, _, _ = pv.load(group, *self.paths)
            self.assertEqual(len(donors), pv.SPLITS[group][1])

    def test_invalid_rosters(self):
        for col, bad in [(0,'R1_test'), (1,'other'), (2,'fixture-000-1'),
                         (3,2), (4,'2000-01-01'), (4,'2000-01-02')]:
            with self.subTest(col=col, bad=bad):
                self.fixture()
                self.roster[0][col] = bad
                self.save()
                with self.assertRaises(ValueError):
                    pv.load(self.group, *self.paths)
        self.fixture()
        self.roster.pop()
        self.save()
        with self.assertRaises(ValueError):
            pv.load(self.group, *self.paths)

    def test_invalid_counts(self):
        for kind in ('wrong_latest', 'wrong_earliest', 'missing_donor', 'new_id',
                     'missing_row', 'invalid_total', 'oversized_subset'):
            with self.subTest(kind=kind):
                self.fixture()
                if kind == 'wrong_latest':
                    for r in self.last[:12]:
                        r[1] = 'fixture-000-2'
                elif kind == 'wrong_earliest':
                    for r in self.first[:12]:
                        r[1] = 'fixture-000-4'
                elif kind == 'missing_donor':
                    del self.last[:12]
                elif kind == 'new_id':
                    for r in self.first[:12]:
                        r[0] = 'unlisted'
                elif kind == 'missing_row':
                    self.last.pop()
                elif kind == 'invalid_total':
                    self.first[0][-1] -= 1
                else:
                    self.first.extend([['extra', 'extra1'] + r[2:] for r in self.first[:12]])
                self.save()
                with self.assertRaises(ValueError):
                    pv.load(self.group, *self.paths)


if __name__ == '__main__':
    unittest.main()
