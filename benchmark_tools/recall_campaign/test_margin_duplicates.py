import numpy as np
import pytest

import margin_duplicates as md


STAR = "((g00000000,g00000001,g00000002),g00000003,g00000004);"
TOKENS = {f"g{i:08d}":s for i,s in enumerate(["same","same","same","y","z"])}
SP = np.array([0,0,0,1,2])


def test_external_only():
    group,reason = md.contracted(STAR,SP,TOKENS)
    assert reason=="contracted"
    guide = [(-1,-1)]*3+[(0,1),(3,2)]
    extra,mass = md.expand(guide,SP,group,np.arange(5),5)
    for j in (3,4):
        coords = [np.flatnonzero(extra==i*5+j) for i in range(3)]
        assert all(len(ix)==1 for ix in coords)
        assert len({mass[ix[0]] for ix in coords})==1
    assert not set(extra)&{1,2,7}


def test_conflict():
    assert md.contracted(STAR,np.array([0,0,1,1,2]),TOKENS)==(None,"distinct_species")
    assert md.contracted(STAR,SP,dict(TOKENS,g00000002="other"))==(None,"distinct_sequences")
    with pytest.raises(ValueError):
        md.contracted(STAR,SP,{})
    with pytest.raises(ValueError):
        md.contracted(STAR.replace("g00000000,g00000001","(g00000000,g00000001)"),SP,TOKENS)
