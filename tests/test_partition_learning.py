import sys,json
from pathlib import Path
import numpy as np
import pytest
R=Path(__file__).resolve().parents[1]
from incomplete_panel_cytometry.partition_learning.bound_tree import Settings,objective_cost,fit_partition,apply_partition

def example():
    # Feature 0 changes marginals, feature 1 changes association only.
    states=np.array([[0,0],[0,1],[1,0],[1,1]])
    law={(0,0):[100,500,400,0],(0,1):[500,100,0,400],
         (1,0):[0,400,500,100],(1,1):[400,0,100,500]}
    X=[];Y=[]
    for key,c in law.items():
        X.extend([key]*sum(c));Y.extend(np.repeat(states,c,axis=0).tolist())
    return np.array(X,float),np.array(Y,dtype=np.int8)

def test_width_identity():
    rng=np.random.default_rng(15);c=rng.integers(0,1000,(1000,4));n=c.sum(1);a=c[:,2]+c[:,3];b=c[:,1]+c[:,3]
    got=objective_cost(c,int(n.max()),'identification_width',Settings())
    want=(np.minimum(a,b)-np.maximum(0,a+b-n))/n.max()
    np.testing.assert_array_equal(got,want)

def test_association_distractor():
    X,Y=example();s=Settings(max_depth=1,min_source_leaf=20,grid_denominator=8,leaf_budget=2)
    e,_=fit_partition(X,Y,'entropy',s);w,_=fit_partition(X,Y,'identification_width',s)
    assert e['nodes'][0]['feature']==1
    assert w['nodes'][0]['feature']==0

def test_nominal_score_prefers_information():
    X,Y=example();s=Settings(max_depth=1,min_source_leaf=20,grid_denominator=8,leaf_budget=2)
    w,_=fit_partition(X,Y,'nominal_count_width',s)
    assert w['nodes'][0]['feature']==0

def test_pairing_irrelevant_to_bound_objectives():
    # Same two margins, drastically different associations.
    c=np.array([[50,0,0,50],[0,50,50,0]])
    for obj in ('identification_width','nominal_count_width'):
        v=objective_cost(c,200,obj,Settings());assert v[0]==v[1]

def test_serialization_determinism_and_immutability():
    X,Y=example();x=X.copy();y=Y.copy();s=Settings(max_depth=2,min_source_leaf=20,grid_denominator=8)
    a,aa=fit_partition(X,Y,'identification_width',s);b,bb=fit_partition(X,Y,'identification_width',s)
    assert a==b and aa==bb
    np.testing.assert_array_equal(apply_partition(a,X),apply_partition(json.loads(json.dumps(a)),X))
    np.testing.assert_array_equal(X,x);np.testing.assert_array_equal(Y,y)
    assert len(a['leaf_ids'])==4

def test_source_rows_permuted():
    X,Y=example();s=Settings(min_source_leaf=20,grid_denominator=8)
    a,_=fit_partition(X,Y,'identification_width',s);p=np.random.default_rng(16).permutation(len(X))
    b,_=fit_partition(X[p],Y[p],'identification_width',s)
    assert a==b

def test_invalid_inputs():
    for X,Y in [(np.array([[np.nan]]),np.array([[0,1]])),(np.array([[1+2j]]),np.array([[0,1]])),(np.zeros((1,2)),np.array([[2,0]]))]:
        with pytest.raises(ValueError):fit_partition(X,Y,'identification_width')
    with pytest.raises(ValueError):fit_partition(np.ones((2,2)),np.zeros((2,2)),'unknown')
    with pytest.raises(ValueError):Settings(max_depth=3,leaf_budget=4).validate()

def test_constant_features():
    X=np.ones((40,3));Y=np.tile([[0,0],[1,1]],(20,1));s=Settings(min_source_leaf=5,grid_denominator=8)
    t,_=fit_partition(X,Y,'identification_width',s)
    assert len(t['leaf_ids'])==1 and np.all(apply_partition(t,X)==0)

def test_capacity_and_min_leaf():
    rng=np.random.default_rng(2);X=rng.normal(size=(300,3));Y=(rng.random((300,2))<.5).astype(int)
    s=Settings(min_source_leaf=30,grid_denominator=16)
    t,_=fit_partition(X,Y,'nominal_count_width',s)
    assert len(t['leaf_ids'])<=4
    assert all(t['nodes'][k]['n_source']>=30 for k in t['leaf_ids'])
