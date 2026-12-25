import numpy as np
import pytest

from common import equivalent, labels, read_groups, read, write
from panel import frontier, prf, rank, verify_table


def test_partition(tmp_path):
    f = tmp_path / "groups"
    f.write_text("OG1: b c\nOG2: a\n")
    x = labels(read_groups(f, dict(a=0, b=1, c=2), named=True), 3)
    assert equivalent(x, np.array([0, 1, 1]))
    assert not equivalent(x, np.array([0, 1, 2]))
    assert not equivalent(x, np.array([0, 0, 0]))
    assert not equivalent(x, np.array([0, 0, -1]))
    with pytest.raises(ValueError):
        labels([[0], [0, 1]], 3)
    with pytest.raises(ValueError):
        labels([[0], [], [1]], 2)


def test_no_clobber(tmp_path):
    f = tmp_path / "log"
    write(f, {"before": True})
    with pytest.raises(FileExistsError):
        write(f, {})
    assert read(f) == {"before": True}


def test_pareto_ties_and_ranks():
    pts = {"a": (1., .8), "b": (1., .8), "c": (.9, .8), "d": (.9, .9)}
    assert [frontier(pts, i) for i in pts] == [True, True, False, True]
    assert rank([1, 1, 1, 0], 1) == 2
    assert rank([1, 1, 1, 0], 0) == 4
    assert prf(0., 0.) == (0., 0., 0.)


def test_manuscript_readback():
    result = verify_table()
    assert result["OrthoHMM2-Phy"]["mean_rank"] == 5.4
    assert result["OrthoHMM2-Phy"]["mean_F1"] == pytest.approx(.792652183042039)
    assert result["OrthoFinder-Phy"]["mean_rank"] == 1.8
    assert len(result) == 10
