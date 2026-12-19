"""Run with python -B test_donor_influence.py beside donor_influence.py."""
import unittest
from fractions import Fraction as F
from itertools import combinations

from donor_influence import summarize, verify


class DonorInfluenceTests(unittest.TestCase):
    def test_no_claims(self):
        row = summarize(4, [], F(1, 100))
        self.assertEqual(row['loo_no_claims'], 4)
        self.assertEqual(row['above_of_claims_pct'], '')
        self.assertEqual(row['loo_min_direction_of_claims_pct'], '')
        self.assertEqual(row['loo_max_above_of_claims_pct'], '')
        self.assertEqual(row['loo_min_above_of_all_pct'], 0)
        self.assertEqual(row['max_incident_claims'], 0)

    def test_one_high_donor_and_threshold_equality(self):
        row = summarize(5, [(0, 1, F(6, 100)), (0, 2, F(5, 100)),
                            (0, 3, 0), (0, 4, F(-1, 100))], F(5, 100))
        self.assertEqual((row['distinct_high'], row['distinct_low']), (1, 4))
        self.assertEqual(row['max_incident_claims'], 4)
        self.assertEqual(row['loo_no_claims'], 1)
        self.assertEqual(row['loo_min_claims'], 0)
        self.assertEqual(row['loo_max_claims'], 3)
        self.assertEqual(row['above_of_claims_pct'], 25)
        self.assertEqual(row['direction_of_claims_pct'], 50)
        self.assertEqual(row['loo_min_direction_of_claims_pct'], 33.333333)
        self.assertEqual(row['loo_max_above_of_all_pct'], 16.666667)
        for key in ('agree_above', 'agree_not_above', 'other_ties', 'other_reversals'):
            self.assertEqual(row[key], 1)

    def test_delete_both_roles_against_brute_force(self):
        n = 8
        events = [(i, j, F((i+j) % 5 - 2, 100)) for i, j in combinations(range(n), 2)]
        row = summarize(n, events, F(1, 100))
        for field in ('claims', 'agree_above', 'other_reversals', 'above_of_claims_pct',
                      'direction_of_claims_pct', 'above_of_all_pct'):
            values = []
            for d in range(n):
                gaps = [gap for i, j, gap in events if d not in (i, j)]
                count = sum(g > F(1, 100) for g in gaps)
                values.append(dict(claims=len(gaps), agree_above=count,
                    other_reversals=sum(g < 0 for g in gaps),
                    above_of_claims_pct=round(100*count/len(gaps), 6),
                    direction_of_claims_pct=round(100*sum(g > 0 for g in gaps)/len(gaps), 6),
                    above_of_all_pct=round(100*count/21, 6))[field])
            self.assertEqual(row['loo_min_'+field], min(values))
            self.assertEqual(row['loo_max_'+field], max(values))
        self.assertEqual(row['max_incident_claims'], 7)
        self.assertEqual(row['max_incident_reversals'],
                         row['other_reversals'] - row['loo_min_other_reversals'])

    def test_mismatched_reference_rejected(self):
        with self.assertRaises(ValueError):
            verify({'a': {'claims': '12'}}, 'a', {'claims': 11})


if __name__ == '__main__':
    unittest.main()
