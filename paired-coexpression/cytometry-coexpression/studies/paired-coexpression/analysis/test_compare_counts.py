"""Run python analysis/test_compare_counts.py for the exact count calculator."""
from contextlib import redirect_stderr, redirect_stdout
import csv
from fractions import Fraction as F
from io import StringIO
from itertools import product
from pathlib import Path
import unittest

from compare_counts import decide, endpoints, gap, main, percentages


class CountTests(unittest.TestCase):
    def test_quadrant_tables(self):
        for n in range(1, 8):
            for a, b in product(range(n+1), repeat=2):
                # Enumerate all possible joint counts with the given margins.
                valid = [(q, a-q, b-q, n-a-b+q) for q in range(n+1)
                         if q <= a and q <= b and a+b-q <= n]
                self.assertEqual(endpoints(n,a,b), (valid[0], valid[-1]))
                self.assertEqual(percentages((n,a,b)), (F(100*valid[0][0],n), F(100*valid[-1][0],n)))

    def test_strict_decisions(self):
        x, y = (3,3,2), (3,3,1)
        a, b = gap(x,y), gap(y,x)
        self.assertEqual(decide([a], F(100,3)), ('unresolved', None))
        self.assertEqual(decide([a], F('33.333333')), ('X higher', F(100,3)))
        self.assertEqual(decide([b]), ('Y higher', F(100,3)))
        self.assertEqual(decide([a,b]), ('opposite', None))
        self.assertEqual(decide([a,(0,20)]), ('unresolved', None))
        self.assertEqual(decide([b,(-50,-20)], 10), ('Y higher', 20))
        self.assertEqual(decide([(0,0)]), ('unresolved', None))

    def test_invalid_input(self):
        for v in [(0,0,0),(-1,0,0),(10,-1,2),(10,11,0),(10,0,11),(10,4.5,0)]:
            with self.assertRaises(ValueError):
                endpoints(*v)
        for text in ['-1','1/0','NaN']:
            with redirect_stderr(StringIO()), self.assertRaises(SystemExit):
                main(['3','3','2','3','3','1','--delta',text])

    def test_cli_synthetic(self):
        out = StringIO()
        with redirect_stdout(out):
            main('100 95 90 100 20 20 --second 80 74 70 80 24 20 --delta 5 --tables'.split())
        self.assertIn('Strict gap > 5 pp: X higher', out.getvalue())

    def test_synthetic_gaps(self):
        from synthetic_figure import EXAMPLES, N, frequencies
        for row in EXAMPLES:
            for v in row[2:]:
                frequencies(*v)
        for panel in (2,3):
            records = [gap((N,*EXAMPLES[i][panel][:2]),(N,*EXAMPLES[i+1][panel][:2])) for i in (0,2)]
            if panel==2:
                self.assertEqual([lo for lo,hi in records],[22,18])
                self.assertEqual(decide(records,15),('X higher',18))
                self.assertEqual(decide(records,20),('unresolved',None))
            else:
                self.assertTrue(all(lo<0<hi for lo,hi in records))
                self.assertEqual(decide(records),('unresolved',None))


if __name__ == '__main__':
    unittest.main()
