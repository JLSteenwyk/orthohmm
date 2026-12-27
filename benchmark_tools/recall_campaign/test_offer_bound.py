from fractions import Fraction as F
from itertools import product

import numpy as np
import pytest

import offer_bound as a


def answers(prob):
    for mask in product([0,1],repeat=len(prob.terms)):
        chosen = [e for e,ok in zip(prob.terms,mask) if ok]
        touches = [i for e in chosen for i in set(e[:2])]
        if len(set(touches))!=len(touches) or sum(z[-1] for z in chosen)>prob.room:
            continue
        yield (prob.numerator+sum(z[2] for z in chosen))/(prob.denominator+sum(z[3] for z in chosen))


@pytest.mark.parametrize("measure",["f1","precision","recall"])
def test_price_certificate_dominates_every_disjoint_solution(measure):
    rng = np.random.default_rng(99)
    for _ in range(10):
        gains = [(int(x),int(y),F(int(t),7),F(int(f),11))
            for x,y,t,f in rng.integers(0,10,(8,4)) if t>0]
        prob = a.model((F(17,2),F(2),F(25)),gains,measure,F(1,10**9))
        assert max(answers(prob))<=a.verify(prob,a.suggest(prob))


def test_no_claim_without_valid_dual():
    prob = a.model((F(8),F(2),F(10)),[(1,1,F(1),F(0)),(1,3,F(2),F(0))],"recall")
    proof = a.suggest(prob)
    assert a.verify(prob,proof)==1
    for bad in (dict(b=a.SCALE-1),dict(prices=[]),
                dict(prices=[[1,a.SCALE],[1,a.SCALE]]),dict(lam=-1)):
        with pytest.raises(ValueError):
            a.verify(prob,dict(proof,**bad))


def test_shared_endpoint_error_and_credit():
    gains = [(0,0,F(1),F(0)),(0,1,F(3),F(0)),(2,3,F(1),F(100))]
    prob = a.model((F(8),F(0),F(12)),gains,"f1")
    cap = a.verify(prob,a.suggest(prob))
    assert float(cap)==pytest.approx(22/23)
    assert a.verify(prob,a.suggest(prob))>=max(answers(prob))


def test_empty_offers():
    prob = a.model((F(3),F(1),F(6)),[],"f1")
    assert a.verify(prob,a.suggest(prob))==F(3,5)


def test_source_reads_whole_inventory_once(tmp_path,monkeypatch):
    monkeypatch.setattr(a.a.p.s,"prior",lambda run,ds:(tmp_path,"receipt"))
    a.write(tmp_path/"verified.json",dict(code=a.digest(a.a.__file__)))
    events = [dict(endpoint="example",layer=name,replayed=n)
              for name,n in zip(a.a.LAYERS,[24]*3+[18]*4,strict=True)]
    a.table(tmp_path/"events.tsv",events)
    assert a.source("ob")== (tmp_path,"receipt",["example"])
    a.table(tmp_path/"events.tsv",events[:-1])
    with pytest.raises(ValueError):
        a.source("ob")
