import sys
from pathlib import Path
import unittest,itertools,math
from fractions import Fraction
import numpy as np
from incomplete_panel_cytometry.bounds_v2.stratified_bounds import count_limits,observation_constraints,closed_bound,compatible_bounds,project_odds

class TestBounds(unittest.TestCase):
 def test_hypergeom_exact_small(self):
  # Direct exact-rational tail sums, independent of scipy CDF/SF.
  tail=Fraction(1,40)
  for N in range(1,11):
   for n in range(N+1):
    for k in range(n+1):
     accepted=[]
     for T in range(k,N-n+k+1):
      pm={j:Fraction(math.comb(T,j)*math.comb(N-T,n-j),math.comb(N,n)) for j in range(max(0,n-(N-T)),min(T,n)+1)}
      if sum(v for j,v in pm.items() if j<=k)>=tail and sum(v for j,v in pm.items() if j>=k)>=tail:accepted.append(T)
     lo,hi=count_limits(np.array([k]),np.array([N]),np.array([n]),float(tail))
     self.assertEqual((int(lo[0]),int(hi[0])),(min(accepted),max(accepted)))
 def test_zero_and_complete_sample(self):
  lo,hi=count_limits(np.array([0,4]),np.array([8,8]),np.array([0,8]),.025)
  np.testing.assert_array_equal(lo,[0,4]);np.testing.assert_array_equal(hi,[8,4])
 def test_refinement_and_parity(self):
  rng=np.random.default_rng(991)
  for _ in range(20):
   N=60;g0=np.zeros(N,int);g1=np.arange(N)%3;g2=np.arange(N)%4
   gs=[g0,g1,g2];u=rng.integers(0,2,N);v=rng.integers(0,2,N);ix=rng.permutation(N)
   rs,_,_=observation_constraints(gs,ix[:20],ix[20:40],u[ix[:20]],v[ix[20:40]])
   old=(0.,1.)
   for pid in range(3):
    rr=[r for r in rs if r['partition']==pid]
    expect=closed_bound(rr,N);got=compatible_bounds(gs,rr)
    self.assertAlmostEqual(expect[0],got['lower'],places=10);self.assertAlmostEqual(expect[1],got['upper'],places=10)
    now=compatible_bounds(gs,rs,through=pid)
    self.assertGreaterEqual(now['lower']+1e-10,old[0]);self.assertLessEqual(now['upper'],old[1]+1e-10)
    old=(now['lower'],now['upper'])
 def test_exact_margins(self):
  g=np.array([0,0,0,0,1,1,1,1]);rows=[]
  for j,a,b in [(0,3,3),(1,1,2)]:rows.append(dict(partition=0,cell=j,N=4,lU=a,hU=a,lV=b,hV=b))
  got=compatible_bounds([g],rows)
  self.assertAlmostEqual(got['lower'],2/8);self.assertAlmostEqual(got['upper'],4/8)
 def test_incompatibility_is_explicit(self):
  g=np.zeros(10,int)
  rs=[dict(partition=0,cell=0,N=10,lU=7,hU=8,lV=4,hV=6),dict(partition=0,cell=0,N=10,lU=0,hU=2,lV=4,hV=6)]
  self.assertEqual(compatible_bounds([g],rs)['status'],'infeasible')
 def test_projection_interior(self):
  rng=np.random.default_rng(99);a=rng.uniform(.02,.98,200);b=rng.uniform(.02,.98,200);o=np.exp(rng.uniform(-3,3,200))
  t=project_odds(a,b,o);np.testing.assert_allclose(t*(1-a-b+t),o*(a-t)*(b-t),atol=1e-14)
  np.testing.assert_allclose(project_odds(a,b,np.ones(200)),a*b,atol=1e-14)
 def test_inputs_are_not_changed(self):
  g=np.arange(10)%2;u=np.array([1,0,0]);v=np.array([0,1,1]);copy=[x.copy() for x in [g,u,v]]
  observation_constraints([g],np.array([0,1,2]),np.array([3,4,5]),u,v)
  for x,y in zip([g,u,v],copy):np.testing.assert_array_equal(x,y)
 def test_rejects_bad_inputs(self):
  with self.assertRaises(ValueError):count_limits(np.array([2.5]),np.array([10]),np.array([5]),.01)
  with self.assertRaises(ValueError):count_limits(np.array([6]),np.array([10]),np.array([5]),.01)
  with self.assertRaises(ValueError):observation_constraints([np.arange(5)%2],np.array([0,1]),np.array([1,2]),np.array([1,0]),np.array([1,1]))

if __name__=='__main__':unittest.main()
