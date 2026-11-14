import importlib,importlib.util
import numpy as np
import pytest


def component():
    assert importlib.util.find_spec('incomplete_panel_cytometry.public_marginal_diagnostic_v1.readout') is not None, 'Label-free marginal-consistency component is missing'
    return importlib.import_module('incomplete_panel_cytometry.public_marginal_diagnostic_v1.readout')


def test_positive_table_readout_conserves_margins_and_odds():
    m=component();rng=np.random.default_rng(20261026)
    r=rng.dirichlet(np.ones(4)*2,size=128);a=rng.uniform(.02,.98,128);b=rng.uniform(.02,.98,128)
    result=m.project_table(r,a,b);q=result['table']
    assert q.shape==r.shape and np.isfinite(q).all() and (q>0).all()
    np.testing.assert_allclose(q.sum(axis=1),1,rtol=0,atol=5e-15)
    np.testing.assert_allclose(q[:,2]+q[:,3],a,rtol=0,atol=5e-15)
    np.testing.assert_allclose(q[:,1]+q[:,3],b,rtol=0,atol=5e-15)
    ell=lambda x:np.log(x[:,0])+np.log(x[:,3])-np.log(x[:,1])-np.log(x[:,2])
    np.testing.assert_allclose(ell(q),ell(r),rtol=0,atol=1e-11)
    assert not result['boundary_margins'].any() and not result['numerical_warning'].any()


def test_finite_mc_zero_cells_use_fixed_half_count_per_state():
    m=component();assert hasattr(m,'project_counts'), 'Fixed count-smoothing wrapper is missing'
    counts=np.eye(4,dtype=np.int64)*512;a=np.array([.1,.8,.5,.95]);b=np.array([.9,.3,.5,.99])
    result=m.project_counts(counts,a,b)
    np.testing.assert_array_equal(result['reference_table'],(counts+.5)/514)
    np.testing.assert_array_equal(result['draw_count'],np.full(4,512))
    np.testing.assert_array_equal(result['mc_zero_states'],np.full(4,3))
    assert result['pseudocount_per_state']==.5 and (result['table']>0).all()
    with pytest.raises(ValueError):m.project_counts(np.zeros((1,4),dtype=int),np.array([.5]),np.array([.5]))
    with pytest.raises(ValueError):m.project_counts(np.array([[.5,1.,2.,3.]]),np.array([.5]),np.array([.5]))
    with pytest.raises(TypeError):m.project_counts(counts,a,b,pseudocount=1.)
    with pytest.raises(TypeError):m.project_counts(counts,a,b,evaluator_labels=np.ones(4))


def test_paired_draw_counting_uses_original_order_and_float64_cutoffs():
    m=component();assert hasattr(m,'binary_counts'), 'Paired observation counter is missing'
    x=np.array([[[0,0,1,1],[0,1,0,1]],[[1,1,1,1],[0,0,0,0]]],dtype=np.float32)
    np.testing.assert_array_equal(m.binary_counts(x,np.array([.5,.5])),[[1,1,1,1],[0,0,4,0]])
    upper=np.nextafter(np.float32(1),np.float32(2));cut=(np.float64(1)+np.float64(upper))/2
    x=np.array([[[1,upper],[1,upper]]],dtype=np.float32)
    np.testing.assert_array_equal(m.binary_counts(x,np.array([cut,cut])),[[1,0,0,1]])


def test_boundary_margins_have_unique_tables_but_no_defined_odds_ratio():
    m=component();a=np.array([0.,0.,1.,.2,1.,0.]);b=np.array([0.,.4,.4,1.,1.,1.])
    r=np.tile([.1,.2,.3,.4],(len(a),1));out=m.project_table(r,a,b)
    expected=np.column_stack([(1-a)*(1-b),(1-a)*b,a*(1-b),a*b])
    np.testing.assert_allclose(out['table'],expected,rtol=0,atol=5e-15)
    assert out['boundary_margins'].all() and not out['odds_defined'].any()
    assert np.isnan(out['corrected_log_odds']).all()


def test_identity_and_independence_cases_and_no_input_mutation():
    m=component();r=np.array([[.1,.2,.3,.4],[.25,.25,.25,.25]])
    a=r[:,2]+r[:,3];b=r[:,1]+r[:,3];before=[x.copy() for x in [r,a,b]]
    np.testing.assert_allclose(m.project_table(r,a,b)['table'],r,rtol=0,atol=5e-15)
    out=m.project_table(np.tile([.12,.18,.28,.42],(2,1)),np.array([.1,.8]),np.array([.9,.4]))
    np.testing.assert_allclose(out['joint_probability'],np.array([.1,.8])*np.array([.9,.4]),rtol=0,atol=5e-15)
    for old,new in zip(before,[r,a,b]):np.testing.assert_array_equal(old,new)
    with pytest.raises(TypeError):m.project_table(r,a,b,evaluator_labels=np.ones(2))


def test_invalid_and_unrepresentable_inputs_fail_closed():
    m=component();r=np.array([[.25,.25,.25,.25]]);a=np.array([.5]);b=a.copy()
    for bad in [np.array([[0.,.25,.25,.5]]),np.array([[.25,.25,.25,.3]]),r.astype(complex),np.full((1,4),np.nan),np.array([['.25']*4])]:
        with pytest.raises(ValueError):m.project_table(bad,a,b)
    for bad in [np.array([-0.1]),np.array([1.1]),np.array([np.nan]),np.array([.5,.5])]:
        with pytest.raises(ValueError):m.project_table(r,bad,b)
    with pytest.raises(FloatingPointError):m.project_table(r,np.array([1e-300]),np.array([1e-300]))
    with pytest.raises(ValueError):m.project_counts(np.array([[2**52,0,0,0]],dtype=np.int64),a,b)


def test_extreme_hgb_range_and_deterministic_mc_counts_remain_valid():
    m=component();a=np.array([1e-6,1-1e-6,.5,.2]);b=np.array([1-1e-6,1e-6,.5,.8])
    counts=np.array([[0,256,256,0],[256,0,0,256],[512,0,0,0],[0,0,0,512]])
    out=m.project_counts(counts,a,b)
    np.testing.assert_allclose(out['table'][:,2]+out['table'][:,3],a,rtol=0,atol=5e-15)
    np.testing.assert_allclose(out['table'][:,1]+out['table'][:,3],b,rtol=0,atol=5e-15)
    np.testing.assert_allclose(out['corrected_log_odds'],out['reference_log_odds'],rtol=0,atol=1e-8)


def kl(p,q):
    use=p>0
    return float(np.sum(p[use]*(np.log(p[use])-np.log(q[use]))))


def test_exact_margin_kl_identity_and_estimated_margin_error_identity_against_optimizer():
    from scipy.optimize import minimize_scalar
    m=component();rng=np.random.default_rng(20261026)
    for trial in range(200):
        p=rng.dirichlet(np.ones(4)*2);r=rng.dirichlet(np.ones(4)*2)
        at=p[2]+p[3];bt=p[1]+p[3];a,b=(at,bt) if trial%2==0 else rng.uniform(.05,.95,2)
        q=m.project_table(r[None,:],np.array([a]),np.array([b]))['table'][0]
        ratio=np.log(q/r);lam=ratio[2]-ratio[0];mu=ratio[1]-ratio[0]
        delta=kl(p,r)-kl(p,q);rhs=kl(q,r)+lam*(at-a)+mu*(bt-b)
        assert abs(delta-rhs)<1e-11
        if trial%2==0:assert delta>=-1e-12 and abs(delta-kl(q,r))<1e-11
        def objective(t):return kl(np.array([1-a-b+t,b-t,a-t,t]),r)
        opt=minimize_scalar(objective,bounds=(max(0,a+b-1),min(a,b)),method='bounded',options={'xatol':1e-14})
        assert abs(kl(q,r)-opt.fun)<1e-10


def test_exact_margin_kl_does_not_imply_abundance_improvement():
    m=component();p=np.array([.4,.1,.1,.4]);r=np.array([.1,.2,.3,.4])
    q=m.project_table(r[None,:],np.array([.5]),np.array([.5]))['table'][0]
    assert kl(p,q)<kl(p,r)
    assert abs(q[3]-p[3])>abs(r[3]-p[3])


def test_estimated_margins_can_worsen_four_state_kl():
    m=component();p=np.full(4,.25);r=p.copy()
    q=m.project_table(r[None,:],np.array([.8]),np.array([.7]))['table'][0]
    assert kl(p,r)==0 and kl(p,q)>0
