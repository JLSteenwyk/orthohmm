import numpy as np
import pytest

from context_scope import strata, equal_blocks


def test_scope_distinguishes_equal_blocks_and_partial_sources():
    block = np.repeat(np.arange(5), 4)
    all_genes = np.arange(len(block))
    sp = np.tile([0, 1, 0, 2], 5)
    old = all_genes.copy()
    pre, can = all_genes.copy(), all_genes.copy()
    pre[:4] = 0
    can[4:8] = 6
    # Only one intact source in the fourth block. The fifth is single-copy.
    old[12:15] = old[0:3]
    sp[16:] = np.arange(4)
    ctx = strata(block, old, sp, pre, can, np.ones(len(sp)))
    assert ctx["regime"].tolist() == [0,0,1,0,0]
    assert ctx["intact_roots"].tolist() == [1,4,4,1,4]
    assert equal_blocks(pre, block).sum() == 4


def test_caps_and_pilot_weights():
    sizes = [3, 4, 6, 9, 9, 200, 201, 1000, 1001]
    blocks = np.repeat(np.arange(len(sizes)), sizes)
    ids = np.arange(len(blocks))
    args = [blocks, ids, ids%2, ids, ids, 2*ids+1]
    out = strata(*args, bins=2)
    assert out["regime"].tolist() == [1]*6+[2,2,3]
    assert out["pilot"].sum() == 4
    assert out["weights"].sum() == 8
    assert not out["pilot"][-1]
    with pytest.raises(ValueError):
        strata(*args[:-1], ids)


def test_single_species_sources_do_not_borrow_other_species_from_broken_roots():
    ids = np.arange(8)
    old = np.array([0,1,2,3,2,3,4,5])
    blocks = ids//4
    owners = np.array([0,0,1,1,0,0,0,1])
    ctx = strata(blocks, old, owners, ids, ids, ids+1)
    assert ctx["intact_roots"].tolist() == [2,2]
    assert ctx["regime"].tolist() == [0,1]
