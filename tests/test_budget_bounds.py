from pathlib import Path
import sys, unittest, copy
from fractions import Fraction
from math import comb
import numpy as np
from incomplete_panel_cytometry.budget_comparison.budget_bounds import own_budget_bounds,exact_frechet
from incomplete_panel_cytometry.budget_comparison.archived_stratified_bounds import count_limits,observation_constraints,compatible_bounds

class BudgetTests(unittest.TestCase):
    def test_exact_tiny_frame_inversion(self):
        for N in range(1,11):
            for n in range(N+1):
                for k in range(n+1):
                    for tail in [Fraction(1,320),Fraction(1,6160)]:
                        feasible=[]
                        for T in range(k,N-n+k+1):
                            probabilities={x:Fraction(comb(T,x)*comb(N-T,n-x),comb(N,n))
                                           for x in range(max(0,n-(N-T)),min(n,T)+1)}
                            if (sum(p for x,p in probabilities.items() if x>=k)>=tail and
                                sum(p for x,p in probabilities.items() if x<=k)>=tail):feasible.append(T)
                        L,H=count_limits(np.array([k]),np.array([N]),np.array([n]),float(tail))
                        self.assertEqual((int(L[0]),int(H[0])),(min(feasible),max(feasible)))
    def test_exact_scalar_coverage(self):
        # A direct finite enumeration, not a stochastic simulation.
        for N in range(1,10):
            for n in range(N+1):
                for T in range(N+1):
                    tail=Fraction(1,320); failure=Fraction(0)
                    for k in range(max(0,n-(N-T)),min(n,T)+1):
                        L,H=count_limits(np.array([k]),np.array([N]),np.array([n]),float(tail))
                        if not L[0]<=T<=H[0]:
                            failure+=Fraction(comb(T,k)*comb(N-T,n-k),comb(N,n))
                    self.assertLessEqual(failure,2*tail)
    def test_budget_algebra(self):
        rows=[dict(partition=2,cell=g,N=20,nU=8,nV=8,kU=3,kV=4) for g in range(4)]
        out,_=own_budget_bounds(rows,80)
        self.assertEqual(out['scalar_intervals'],8)
        self.assertEqual(out['tail'],.05/16)
        self.assertAlmostEqual(2*out['scalar_intervals']*out['tail'],.05)
    def test_empty_exposure_and_full_exposure(self):
        L,H=count_limits(np.array([0,0,5]),np.array([10,10,10]),np.array([0,10,10]),.003125)
        np.testing.assert_array_equal(L,[0,0,5]);np.testing.assert_array_equal(H,[10,0,5])
    def test_alpha_monotonicity(self):
        N=np.array([100]*5);n=np.array([40]*5);k=np.array([0,2,20,38,40])
        a,b=count_limits(k,N,n,.05/(4*4));c,d=count_limits(k,N,n,.05/(4*77))
        self.assertTrue(np.all(a>=c) and np.all(b<=d))
    def test_analytic_lp_and_exact_ratio(self):
        g=np.repeat(np.arange(4),20);iu=np.arange(0,80,3);iv=np.arange(1,80,3)
        u=(iu%7<4).astype(int);v=(iv%5<2).astype(int)
        shared,_,_=observation_constraints([np.zeros(80,dtype=int),g],iu,iv,u,v)
        rows=[r for r in shared if r['partition']==1]
        out,new=own_budget_bounds(rows,80)
        lp=compatible_bounds([np.zeros(80,dtype=int),g],new)
        self.assertEqual(lp['status'],'ok')
        self.assertAlmostEqual(out['lower'],lp['lower']);self.assertAlmostEqual(out['upper'],lp['upper'])
        lo,hi=exact_frechet(new,80);self.assertEqual(float(hi-lo),out['width'])
    def test_invalid_inputs(self):
        row=dict(partition=0,cell=0,N=10,nU=4,nV=4,kU=1,kV=2)
        for bad in [dict(row,N=9),dict(row,kU=5),dict(row,nV=7),dict(row,kU=1.5)]:
            with self.assertRaises(ValueError):own_budget_bounds([bad],10)
        with self.assertRaises(ValueError):own_budget_bounds([row,row],20)
        for alpha in [0,1,float('nan'),float('inf')]:
            with self.assertRaises(ValueError):own_budget_bounds([row],10,alpha)
    def test_no_input_mutation(self):
        row=dict(partition=0,cell=0,N=10,nU=4,nV=4,kU=1,kV=2,truth=.1)
        saved=copy.deepcopy(row);own_budget_bounds([row],10)
        self.assertEqual(saved,row)
        # Extra fields have no role, including any incidentally attached truth.
        out,_=own_budget_bounds([row],10);row['truth']=.99
        out2,_=own_budget_bounds([row],10);self.assertEqual(out,out2)

if __name__=='__main__':unittest.main()
