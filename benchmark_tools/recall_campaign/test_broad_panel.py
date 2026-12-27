"""Nested design invariants, with no simulated sequences or method outputs."""
from collections import Counter
import json

import pytest
import broad_cli as engine
from broad_cli import design


def test_nesting():
    names = [str(i) for i in range(51)]
    find = []
    for seed in design.SEEDS:
        mask = design.roster(names,seed)
        assert mask==design.roster(names[::-1],seed)
        for n in design.SIZES:
            assert len(mask[str(n)])==n
            if n>48:
                assert set(mask[str(n-1)]) < set(mask[str(n)])
        find.append(tuple(mask["48"]))
    assert len(set(find))==8
    with pytest.raises(ValueError):
        design.roster(names[1:]+[names[1]],0)


def test_orders():
    for j in range(4):
        assert Counter(design.order(i)[j] for i in range(8))=={n:2 for n in design.SIZES}
    for i,seed in enumerate(design.SEEDS):
        for j,n in enumerate(design.order(i)):
            items = design.cli.sequence(i,j)+[("seq","of"),("phy","of")]
            plans = [dict(mode=m,arm=a,seed=seed,context=j,taxa=n,position=k%4)
                     for k,(m,a) in enumerate(items)]
            assert engine.schedule(plans,i,j,n,False)==items[:4]
            assert engine.schedule(plans,i,j,n,True)==items[4:]
            with pytest.raises(ValueError):
                engine.schedule(plans[:-1],i,j,n,True)
            with pytest.raises(ValueError):
                engine.schedule(plans,i,j,0,False)


def test_fingerprint():
    protocol = design.protocol()
    assert json.loads(json.dumps(protocol))==protocol
    assert len(protocol["loci"])==60 and len(protocol["drivers"])==len(design.DRIVERS)
