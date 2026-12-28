from itertools import product
from types import SimpleNamespace

import numpy as np
import pytest

import component_effects
import component_limit as scope
from scores import flatten
from witness_components import RULES


def brute(original,parts):
    def metric(counts):
        return np.array([flatten(SimpleNamespace(name=ep,macro=ep!="VGNC"),counts[ix])
                         for ep,ix in scope.slices()])
    ref = metric(original)
    best = 0
    for order in product([False,True],repeat=len(parts)):
        gain = parts[np.array(order)].sum(0)
        change = original.copy()
        change[:,:2] += gain
        change[:,2] -= gain[:,0]
        now = metric(change)
        if np.all(now[:,::2]>=ref[:,::2]):
            best = max(best,now[:,2].sum())
    return best


def design():
    original = np.tile([16,1,65],(20,1))
    original[0]=[300,1,65]
    original[-1]=[50,12,120]
    return original


def test_reverse_solver_and_brute_force():
    assert RULES==component_effects.ORDER
    old = design()
    rng = np.random.default_rng(61952)
    for k in (1,3,5,7,8):
        for j in range(3):
            parts = np.zeros((k,20,2),np.int64)
            parts[:,[0,1,5,9],0] = rng.integers(0,3,(k,4))
            parts[:,-1,0] = rng.integers(0,12,k)
            parts[:,0,1] = rng.random(k)<.2
            parts[:,-1,1] = rng.integers(0,5,k)
            _,opt,proof = scope.optimum(old,parts)
            assert 0<proof["passing"]<=proof["states"]
            assert sum(x[2] for x in scope.scores(old,opt).values())==pytest.approx(brute(old,parts),abs=1e-14)


def test_joint_optimism_never_splits_one_component():
    old = design()
    pieces = np.zeros((4,20,2),np.int64)
    pieces[0,0]=[9,1]
    pieces[0,-1]=[60,0]
    pieces[1,3]=[12,0]
    pieces[2,-1]=[12,3]
    pieces[3,-1]=[11,4]
    clean,choice,detail = scope.optimum(old,pieces)
    np.testing.assert_array_equal(clean,pieces[1])
    assert choice[0,0]==0 and choice[-1].tolist()==[12,3]
    assert detail["optional"]==2
    # Tying both positive increments to one VGNC error now blocks them.
    group = np.array([pieces[:2].sum(0),pieces[2]+pieces[3]])
    assert not scope.optimum(old,group)[1].any()


def test_proof_dependencies_and_overflow(monkeypatch):
    old = design()
    parts = np.zeros((1,20,2),np.int64)
    parts[0,0,0]=3
    parts[0,-1,1]=1
    with pytest.raises(ValueError):
        scope.optimum(old,np.roll(parts,-1,axis=1))
    with pytest.raises(ValueError):
        scope.optimum(old//100,parts)
    old[0]=[3,1,15]
    with pytest.raises(ValueError,match="VGNC"):
        scope.optimum(old,parts)
    monkeypatch.setattr(scope,"CAP",1)
    for fn in (scope.reachable,scope.reverse):
        with pytest.raises(ValueError):
            fn(parts)


def test_labels():
    rows = [dict(component=i,owner=0,unit=0,tp=i,fp=1-i,endpoint=ep,mask=19)
            for i,ep in enumerate(("VGNC","TreeFam-A"))]
    m,a,b = scope.cells(rows)
    assert m.tolist()==[19,19] and b.shape==(1,20,2)
    assert b[0,0,1]==b[0,-1,0]==1
    assert np.array_equal(a.sum(0),b[0])
    for bad in (rows[0],dict(rows[1],component=0,owner=3),dict(rows[0],unit=1)):
        with pytest.raises(ValueError):
            scope.cells(rows+[bad])


def test_mask_exposure():
    rows = [dict(endpoint=ep,mask=19,components=1,additions=20,assessed=6,scored=2,unassessed=18)
            for ep in scope.QFO]
    assert scope.populations(rows)[19]["size"]==(20,1,6)
    for bad in ({"mask":33},{"mask":5},{"scored":4},{"assessed":7},{"components":0}):
        with pytest.raises(ValueError):
            scope.populations([dict(x,**bad) for x in rows])
