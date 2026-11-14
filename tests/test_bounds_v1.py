import sys
from pathlib import Path
import unittest
import numpy as np
from incomplete_panel_cytometry.bounds_v1.panel_bounds import Panel,query_bounds,marginal,simultaneous_count_panels,lifted_witness

class Tests(unittest.TestCase):
    def test_frechet(self):
        ps=[Panel.exact((0,),[.5,.5]),Panel.exact((1,),[.5,.5])]
        r=query_bounds(ps,(0,1));self.assertAlmostEqual(r['lower'],0);self.assertAlmostEqual(r['upper'],.5)
    def test_query_clique_no_false_markov_assumption(self):
        ps=[Panel.exact((0,1),[.4,.1,.1,.4]),Panel.exact((1,2),[.4,.1,.1,.4])]
        r=query_bounds(ps,(0,2));np.testing.assert_allclose([r['lower'],r['upper']],[.3,.5],atol=1e-10)
    def test_pairwise_does_not_identify_triple(self):
        ps=[Panel.exact(x,[.25]*4) for x in [(0,1),(0,2),(1,2)]]
        r=query_bounds(ps,(0,1,2));np.testing.assert_allclose([r['lower'],r['upper']],[0,.25],atol=1e-10)
    def test_incompatible_cycle(self):
        ps=[Panel.exact((0,1),[.4,.1,.1,.4]),Panel.exact((1,2),[.4,.1,.1,.4]),Panel.exact((0,2),[.1,.4,.4,.1])]
        self.assertEqual(query_bounds(ps,(0,2))['status'],'infeasible')
    def test_unobserved_marker_and_disconnected(self):
        ps=[Panel.exact((0,),[.7,.3])]
        r=query_bounds(ps,(0,4));np.testing.assert_allclose([r['lower'],r['upper']],[0,.3],atol=1e-10)
    def test_negative_literal(self):
        ps=[Panel.exact((0,1),[.1,.2,.3,.4])]
        r=query_bounds(ps,(0,1),(1,0));self.assertAlmostEqual(r['lower'],.3);self.assertAlmostEqual(r['upper'],.3)
    def test_raw_independent_samples_not_equalities(self):
        raw=[Panel.exact((0,1),[.2,.3,.2,.3]),Panel.exact((1,2),[.25]*4)]
        self.assertEqual(query_bounds(raw,(0,2))['status'],'infeasible')
        ps,info=simultaneous_count_panels([(0,1),(1,2)],[[20,30,20,30],[25,25,25,25]])
        self.assertEqual(query_bounds(ps,(0,2))['status'],'ok')
    def test_zero_observed_is_not_population_zero(self):
        ps,_=simultaneous_count_panels([(0,)],[np.array([100,0])])
        self.assertEqual(ps[0].lower[1],0);self.assertGreater(ps[0].upper[1],0)
    def test_count_validation(self):
        for bad in [[1.,2.],[-1,3],[0,0]]:
            with self.assertRaises(ValueError):simultaneous_count_panels([(0,)],[bad])
    def test_exact_helper_rejects_complex(self):
        with self.assertRaises(ValueError):Panel.exact((0,),np.array([.5+1j,.5-1j]))
    def test_probability_validation(self):
        for x in [[np.nan,.5],[-.1,1.1],[1+1j,0]]:
            with self.assertRaises(ValueError):Panel((0,),np.array(x),np.array(x))
    def test_random_parity_and_lifted_witness(self):
        rng=np.random.default_rng(90473)
        for d in range(3,9):
            for repeat in range(3):
                p=rng.dirichlet(np.ones(1<<d))
                scopes=[(i,i+1) for i in range(d-1)]
                ps=[Panel.exact(s,marginal(p,d,s)) for s in scopes]
                q=(0,d//2,d-1)
                a=query_bounds(ps,q,return_witness=True);b=query_bounds(ps,q,mode='full')
                np.testing.assert_allclose([a['lower'],a['upper']],[b['lower'],b['upper']],atol=2e-8,rtol=0)
                for end in ['lower','upper']:
                    vs,w=lifted_witness(a,end)
                    self.assertAlmostEqual(w.sum(),1,places=7)
                    for s in scopes:np.testing.assert_allclose(marginal(w,d,s),marginal(p,d,s),atol=2e-8,rtol=0)
                    self.assertAlmostEqual(marginal(w,d,q)[-1],a[end],places=7)
    def test_interval_sparse_equals_full(self):
        rng=np.random.default_rng(239)
        for d in range(3,8):
            p=rng.dirichlet(np.ones(1<<d));scopes=[(i,i+1) for i in range(d-1)]
            counts=[rng.multinomial(200,marginal(p,d,s)) for s in scopes]
            panels,_=simultaneous_count_panels(scopes,counts)
            a=query_bounds(panels,(0,d-1));b=query_bounds(panels,(0,d-1),mode='full')
            np.testing.assert_allclose([a['lower'],a['upper']],[b['lower'],b['upper']],atol=2e-8,rtol=0)
    def test_complete_panel(self):
        p=np.arange(1,17)/136
        r=query_bounds([Panel.exact((0,1,2,3),p)],(0,3))
        np.testing.assert_allclose([r['lower'],r['upper']],[marginal(p,4,(0,3))[-1]]*2,atol=1e-10)
    def test_resource_limit(self):
        with self.assertRaises(MemoryError):query_bounds([],tuple(range(20)),max_bag=10)

if __name__=='__main__':unittest.main(verbosity=2)
