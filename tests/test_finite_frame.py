import sys
from pathlib import Path
import unittest
from math import comb
from fractions import Fraction
import numpy as np
from incomplete_panel_cytometry.bounds_v1.finite_frame import hypergeom_count_limits,finite_frame_panels
from incomplete_panel_cytometry.bounds_v1.panel_bounds import query_bounds

class FrameTests(unittest.TestCase):
    def test_exact_fraction_tail_inversion(self):
        delta=Fraction(1,40)
        for N in range(2,13):
            for n in range(1,N+1):
                x=np.arange(n+1,dtype=int)
                lo,hi=hypergeom_count_limits(x,N,n,float(delta))
                for k in x:
                    accepted=[]
                    for K in range(N+1):
                        den=comb(N,n)
                        probs={t:Fraction(comb(K,t)*comb(N-K,n-t),den)
                               for t in range(max(0,n-(N-K)),min(n,K)+1)}
                        cdf=sum((p for t,p in probs.items() if t<=k),Fraction(0))
                        sf=sum((p for t,p in probs.items() if t>=k),Fraction(0))
                        if cdf>=delta and sf>=delta:accepted.append(K)
                    self.assertEqual(int(lo[k]),min(accepted));self.assertEqual(int(hi[k]),max(accepted))
    def test_finite_population_coverage_exact(self):
        delta=Fraction(1,40);worst=Fraction(0)
        for N in range(2,16):
            for n in range(1,N+1):
                lo,hi=hypergeom_count_limits(np.arange(n+1),N,n,float(delta))
                for K in range(N+1):
                    miss=Fraction(0)
                    for k in range(max(0,n-(N-K)),min(n,K)+1):
                        if not lo[k]<=K<=hi[k]:miss+=Fraction(comb(K,k)*comb(N-K,n-k),comb(N,n))
                    worst=max(worst,miss)
                    self.assertLessEqual(miss,2*delta)
    def test_complete_frame_exact(self):
        p,_=finite_frame_panels([(0,1)],[[1,2,3,4]],10)
        np.testing.assert_array_equal(p[0].lower,p[0].upper)
        r=query_bounds(p,(0,1));self.assertAlmostEqual(r['lower'],.4);self.assertAlmostEqual(r['upper'],.4)
    def test_zero_sample_positive_possible(self):
        p,_=finite_frame_panels([(0,)],[[20,0]],100)
        self.assertEqual(p[0].lower[1],0);self.assertGreater(p[0].upper[1],0)

if __name__=='__main__':unittest.main(verbosity=2)
