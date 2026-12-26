import numpy as np
from scipy.sparse import csr_matrix

from compatible_paths import compatible


def check(mask, budget=200, sizes=None, extra=False):
    # The first three-edge path repeats taxon 70. The second can be valid.
    net = np.zeros((6, 6), bool)
    net[[0, 1, 2, 0, 3, 4], [1, 2, 5, 3, 4, 5]] = True
    if extra:
        net[0, 5] = True
    adj = csr_matrix(net | net.T)
    masks = np.zeros((6, 2), np.uint64)
    masks[0, 0], masks[1, 1], masks[2, 1] = 1, 64, 64
    masks[3, 1], masks[4, 1], masks[5, 0] = 64, mask, 2
    sizes = np.ones(6, int) if sizes is None else sizes
    args = (np.array([0]), np.array([5]), adj.indptr, adj.indices, sizes, masks, budget)
    result = compatible(*args)[0]
    assert result == getattr(compatible, "py_func", compatible)(*args)[0]
    return result


def test_full_path_conflicts_backtrack_across_mask_blocks():
    assert check(64) == 0
    assert check(1) == 3
    assert check(64, extra=True) == 1


def test_unexplored_paths_are_not_counted_as_impossible():
    assert check(1, budget=1) == -1
    assert check(1, sizes=np.array([50]*6)) == 3
    assert check(1, sizes=np.array([51]*6)) == 0
