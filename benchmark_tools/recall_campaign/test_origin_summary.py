from copy import deepcopy

import pytest

import origin_summary as o


def example():
    def pair(a, b, n, ok, bad):
        return dict(before=a, after=b, predicted=n, tp=ok, fp=bad, unlabelled=n-ok-bad)
    old = [dict(pair(o.HIGH, o.HIGH, 5, 1, 1), directions="2"),
           dict(pair(o.HIGH, o.HIGH, 1, 1, 0), directions="0"),
           dict(pair("none", o.COMP, 1, 1, 0), directions="1"),
           dict(pair(o.MEDIUM, o.HIGH, 2, 0, 0), directions="1")]
    new = [pair("single_copy", "single_copy", 5, 2, 1),
           pair("speciation", "speciation", 1, 0, 0),
           pair("none", o.COMP, 1, 1, 0), pair("conflict", "speciation", 2, 0, 0)]
    meta = {"control": dict(predictions=8, cross=0, bypass_pairs=5),
            "recovery": dict(predictions=9, cross=1, bypass_pairs=5)}
    return new, old, meta


def test_summarize_provenance_preserves_different_total_and_conditional_fractions():
    data = o.verify(*example())
    ctl, new = (o.shares(data[arm]) for arm in ("control", "recovery"))
    assert ctl["frac_without_tree"] == new["frac_high_no_tree"] == 5/8
    assert new["tree"] == ctl["tree"] == 3
    assert ctl["frac_high_no_tree"] == 5/6
    assert new["frac_without_tree"] == 6/9
    assert o.totals(data["recovery"], None) == dict(predicted=9, tp=3, fp=1, unlabelled=5)
    assert o.shares([])["frac_high_no_tree"] is None


@pytest.mark.parametrize("row,k,v", [
    (0,"before","speciation"), (1,"after","conflict"), (2,"before","na"),
    (2,"before","conflict"), (3,"after","conflict"), (1,"unlabelled",0), (1,"tp",-1),
])
def test_corrupt_path(row, k, v):
    data = example()
    data[0][row][k] = v
    with pytest.raises(ValueError):
        o.verify(*data)


def test_duplicate_or_missing_rows_and_marginal_check():
    for i in range(2):
        data = example()
        data[i].append(deepcopy(data[i][0]))
        with pytest.raises(ValueError):
            o.verify(*data)
        data[i].pop()
        data[i].pop(0)
        with pytest.raises(ValueError):
            o.verify(*data)
    for k in ("predictions", "cross", "bypass_pairs"):
        data = example()
        data[2]["recovery"][k] += 1
        with pytest.raises(ValueError):
            o.verify(*data)


def test_inventory_metadata():
    original = {k: "a"*64 for k in ("nodes", "groups", "candidates", "inside_sha256",
                                    "calls", "confidence", "joins", "search")}
    original.update(families=3, trees=1, single_copy=1, one_species=1, within=3, cross=2,
                    predictions=5, bypass_pairs=1, removed=0)
    o.binding(original, original)
    for k, v in (("confidence","a"), ("nodes","b"), ("families",4),
                 ("single_copy",2), ("within",5), ("bypass_pairs",0), ("removed",-1)):
        with pytest.raises(ValueError):
            o.binding({**original,k:v}, original)
