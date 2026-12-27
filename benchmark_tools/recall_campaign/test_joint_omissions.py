from itertools import product
from fractions import Fraction
from math import prod

import numpy as np
import pytest

import joint_omissions as j
import omission_check as audit


@pytest.mark.parametrize("seed",range(10))
def test_exact_summation(seed):
    rng = np.random.default_rng(seed)
    values = np.array([.01,.2,.21,.4,np.nextafter(.4,1),.7,.9])
    parts = [rng.choice(values,(2,n)) for n in (2,1,4,1,5)]
    for weights in j.COEF.values():
        terms,scale = j.scaled(parts,weights)
        actual = []
        for index in product(*(range(len(t)) for t in terms)):
            total = sum(Fraction(int(t[i]),scale) for t,i in zip(terms,index))
            explicit = sum(w*(Fraction(x[0,i])-Fraction(x[1,i])) for w,x,i in zip(weights,parts,index))/sum(weights)
            assert total==explicit
            actual.append((total>0)-(total<0))
        assert j.signs(terms)==tuple(actual.count(k) for k in (-1,0,1))


def test_combinations():
    for m in j.TOTAL:
        dims = j.dimensions(m)
        assert prod(dims)==j.TOTAL[m]
        assert dims==[sum(len(x)<=m for x in j.choices(n)) for n in j.COUNTS]


def test_zero_sign_and_insufficient_range():
    v = np.zeros(2)
    t,s = j.scaled([(v,v)]*3,(1,1,1))
    assert s==3 and j.signs(t)==(0,8,0)
    with pytest.raises(OverflowError):
        j.scaled([(np.array([.000001,1]),v)],(1,))
    with pytest.raises(ValueError):
        j.scaled([(v,v)],(0,))
    with pytest.raises(ValueError):
        j.signs(t+[t[0]])


@pytest.mark.parametrize("reverse",[False,True])
def test_reverse_and_direct(reverse):
    d = [np.arange(n,dtype=float) for n in (7,1,4,1,12)]
    d[1][0] = -7
    with pytest.raises(ValueError,match="int64"):
        j.signs(d)
    assert audit.compare(d,reverse,True)==j.signs([x.astype(np.int64) for x in d])
    with pytest.raises(ValueError,match="floating-point tie"):
        audit.compare(d,reverse,False)
    d[1][0] += .5
    assert audit.compare(d,reverse,False)==j.signs([(x*2).astype(np.int64) for x in d])


def test_witness():
    cells = [(j.choices(n),None,None) for n in (3,0,2,0,5)]
    parts = [np.arange(len(c[0])) for c in cells]
    code = j.witness(cells,parts,np.argmax)
    assert audit.witness(code,cells,parts,2)==sum(max(v) for v in parts)
    assert audit.witness("none",cells,parts,2)==0
    for altered in ("OrthoBench:0;OrthoBench:1","OrthoBench:0+1","OrthoBench:4","other:1"):
        with pytest.raises(ValueError):
            audit.witness(altered,cells,parts,1)


def test_unit_weights():
    c = np.array([[[3.,1.,1.]],[[2.,2.,0.]],[[5.,3.,1.]]])
    w = np.array([1/3,1/2,1/4])
    cases = j.choices(3)
    rates = audit.arithmetic("OrthoBench",c,w,cases)
    assert rates.shape==(7,1,3)
    assert rates[4,0,0]==pytest.approx(.625)
    assert rates[0,0,0]==pytest.approx((1+1+1.25)/(4/3+2+2))
    with pytest.raises(ValueError):
        audit.arithmetic("OrthoBench",c,np.array([.6,.2,.25]),cases)
    with pytest.raises(ValueError):
        audit.arithmetic("SwissTrees",c,w,cases)
