import itertools
import re

import numpy as np
import pytest

import gap_characters as m


def chars(rows):
    return np.array([list(r.encode()) for r in rows],np.uint8)


def test_exact_tract_states_and_calls():
    data=chars(["AA---DD","CC---AA","AAAAAAA","CCCCCCC","AA--AAA","XA---AA","AA---AX"])
    sp=np.array([0,4,0,4,9,9,9])
    s,t,g,f,run=m.characters(data,sp)
    assert run.tolist()==[[2,5]]
    assert s[:,0].tolist()==[1,1,-1,-1,0,0,0]
    a,b=np.array([[0,1],[3,0],[2,3],[0,4]]).T
    out=m.evaluate(data,sp,a,b)
    m.validate(out)
    assert out.tolist()==[[1,1,1,0,0,1],[0,0,0,1,1,1],[0,0,0,0,0,1],[0]*6]
    assert np.array_equal(m.evaluate(data,sp,b,a),out)
    with pytest.raises(ValueError):
        m.evaluate(data,sp,np.array([0]),np.array([2]))
    with pytest.raises(ValueError):
        m.validate(out-1)


@pytest.mark.parametrize("r,sp",[("--AAAA",[1,2,3,4]),("AAAA--",[1,2,3,4]),("AA--AA",[1,1,3,4]),
                      ("AA--AA",[1,2,3,3]),("AAAAAA",[1,2,3,4]),("AA-AXX",[1,2,3,4])])
def test_exclude_terminal_ambiguous_or_one_species(r,sp):
    data=chars([r,r,"AAAAAA","CCCCCC"])
    assert m.characters(data,np.asarray(sp))[0].shape==(4,0)


def test_randomized_state_oracle():
    rng=np.random.default_rng(1177)
    sp=np.repeat([1,4,9,11,14],3)
    for _ in range(20):
        rows=["".join(rng.choice(list("AAACCX-T-"),100)) for _ in sp]
        alphabet=set("ACT")
        expected={}
        for a,b in itertools.chain.from_iterable(
                (event.span() for event in re.finditer("-+",seq)) for seq in rows):
            if a<2 or b+2>len(rows[0]):
                continue
            state=[]
            for seq in rows:
                if not set(seq[a-2:a]+seq[b:b+2])<=alphabet:
                    state.append(0)
                elif set(seq[a:b])<=alphabet:
                    state.append(-1)
                else:
                    state.append(int(set(seq[a:b])=={"-"}))
            if all(len(set(sp[np.array(state)==v]))>=2 for v in [1,-1]):
                expected[a,b]=state
        calls=m.characters(chars(rows),sp)
        assert {tuple(k):v.tolist() for k,v in zip(calls[-1],calls[0].T)}==expected
