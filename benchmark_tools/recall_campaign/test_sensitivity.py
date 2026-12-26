import numpy as np
import pytest

from reference import Reference
from scores import Outcome
from sensitivity import block_score, dependency, vgnc_units, withhold
from error_channels import changes, label


def test_channel_distinguishes_deletions_and_rejects_conflicting_provenance():
    g, copies = np.array([0, 0, 1, 2]), np.array([False, False, True, True])
    assert label(g, copies, 0, 1, "phy", True) == "root"
    assert label(g, copies, 0, 1, "seq", False) == "core_split"
    assert label(g, copies, 2, 3, "phy", True) == "single_copy"
    with pytest.raises(ValueError):
        label(g, copies, 1, 2, "phy", True)
    with pytest.raises(ValueError):
        label(g, copies, 2, 3, "phy", False)


def test_overlapping_labels_and_fp_links_stay_together():
    r = Reference("VGNC", [("a", 0, 1, True, False), ("b", 0, 2, True, False),
            ("c", 3, 4, True, False), ("d", 5, 6, True, False)], np.arange(7))
    old = Outcome(r, pred=np.array([True, True, False, True]), fp={(2, 3)})
    new = Outcome(r, pred=np.ones(4, bool), fp=set())
    assert list(changes(r, old, new)) == [(True, True, 3, 4, 2), (False, False, 2, 3, None)]
    w, a, b = vgnc_units(r, old, new)
    assert sorted(w) == [1, 3]
    assert a[w == 3].tolist() == [[2, 1, 1]]
    assert b[w == 3].tolist() == [[3, 0, 0]]
    sensitivity = list(dependency(r, "phy", old, new))
    assert all(row["changed_units"] == 1 and row["min_drop_one"] == 0 for row in sensitivity)


def test_withholding_taxon_removes_incident_fp_and_retains_weighting():
    r = Reference("OrthoBench", [("a", 0, 1, True, False), ("b", 2, 3, True, False),
        ("b", 2, 4, True, False), ("b", 3, 4, True, False)], np.arange(6))
    r.groups = {0:{0, 1}, 1:{2, 3, 4}}
    old = Outcome(r, pred=np.array([True, True, False, False]), fp={(0, 1, 5), (1, 2, 5)})
    assert withhold(r, old, 5)[:2] == (1., .6)
    np.testing.assert_allclose(withhold(r, old, 0)[:2], (.25, 1/3), rtol=1e-15)
    np.testing.assert_allclose(block_score(old, np.array([False, True]))[:2], (.5, 1/3), rtol=1e-15)


def test_macro_deletion_removes_negatives_and_keeps_pseudocounts():
    r = Reference("SwissTrees", [("a", 0, 1, True, False), ("a", 1, 2, False, False)],
                  np.arange(3))
    old = Outcome(r, pred=np.array([True, True]), fp={1})
    assert withhold(r, old, 2)[:2] == (.6, .6)
    assert withhold(r, old, 1)[:2] == (.5, .5)
