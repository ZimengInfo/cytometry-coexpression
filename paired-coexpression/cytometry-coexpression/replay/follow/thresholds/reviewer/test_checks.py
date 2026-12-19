"""Run with python test_checks.py. No external input or dependencies."""
import csv
from pathlib import Path
from fractions import Fraction as F
import unittest
from review_checks import decision, bounds, observed, jackknife

HERE=Path(__file__).resolve().parent

def read(name):
    with (HERE/name).open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))

class TestReview(unittest.TestCase):
    def test_small_exact_tables(self):
        for n in range(1,14):
            for a in range(n+1):
                for b in range(n+1):
                    qs=[F(q,n) for q in range(n+1) if min(q,a-q,b-q,n-a-b+q)>=0]
                    lo,hi=bounds(F(a,n),F(b,n),None)
                    self.assertEqual((lo,hi),(min(qs),max(qs)))
                    self.assertTrue(lo<=F(a*b,n*n)<=hi)
                    for scale in (100,1000):
                        rl,ru=bounds(F(a,n),F(b,n),scale)
                        self.assertTrue(rl<=lo<=hi<=ru)
    def test_strict_and_rounding(self):
        a,b=(F(11,20),F(3,5)),(F(1,5),F(1,2))
        self.assertEqual(decision(a,b,F(1,20)),0)
        self.assertEqual(decision(b,a,F(1,100)),-1)
        self.assertEqual(observed(F(1,200),100),(F(1,200),F(3,200)))
        self.assertEqual(jackknife(4,[]),0)
    def test_fort(self):
        rows=read('fort_exploratory/gaps.csv')
        self.assertEqual(len(rows),72)
        for r in rows:
            self.assertLessEqual(int(r['guaranteed']),int(r['sign_among_measured']))
            self.assertLessEqual(int(r['sign_among_measured']),int(r['measured']))
        ref=[x for x in read('original_summary/original_audit.csv') if x['group']=='FORT']
        for r in ref:
            key=('parent','marker_A','marker_B')
            matches=lambda t: all(t[k]==r[k] for k in key)
            orig=next(t for t in rows if matches(t) and t['delta_pp']=='0' and t['precision']=='exact')
            self.assertEqual(orig['guaranteed'],r['resolved_on_both'])
            self.assertEqual(orig['measured'],r['concordant'])
            model=next(t for t in read('fort_exploratory/predictor.csv') if matches(t))
            self.assertEqual(model['extra_matches'],r['additional_match_both'])
            self.assertEqual(model['extra_opposes'],r['additional_oppose_both'])
        transfer=read('fort_exploratory/transfer.csv')
        self.assertEqual(len(transfer),144)
        for t in transfer:
            self.assertEqual(sum(int(t[k]) for k in ('same_direction_above_delta','same_direction_at_most_delta','tied','opposite')),int(t['claimed']))
            self.assertEqual(int(t['claimed'])+int(t['abstained']),int(t['all_pairs']))

if __name__=='__main__':
    unittest.main()

