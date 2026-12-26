import numpy as np
import pytest
from profile_guide import validate_sets


def test_audited_sources_must_be_unique_and_masked():
    groups = [[0,1,2],[3,4],[5,6]]
    names = list("abcdefg")
    species = np.array([0,0,1,0,2,0,2])
    blocks = [dict(origin=[0,1],genes=list("cde")),dict(origin=[2],genes=list("fg"))]
    parts,cut = validate_sets(blocks,names,species,groups)
    assert parts==[[[2],[3,4]],[[5,6]]] and cut==1
    with pytest.raises(ValueError,match="Reused"):
        validate_sets(blocks*2,names,species,groups)
    blocks[0]["genes"] = ["a","d","e"]
    with pytest.raises(ValueError,match="contents"):
        validate_sets(blocks,names,species,groups)
