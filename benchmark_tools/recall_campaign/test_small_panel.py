from collections import Counter
import pytest

import small_panel as p


def test_balanced_order_and_all_three_versions():
    data = list(p.design())
    assert len(data)==len({r["run"] for r in data})==9
    for group in ("block","position"):
        assert len(Counter((r[group],r["version"]) for r in data))==9
    assert all((r["arm"]=="candidate")== (r["version"]!="original") for r in data)
    assert all((r["freeze"]==p.RELEASE)== (r["version"]=="release") for r in data)
    for r in data:
        r.update({k:2 for k in p.MEASURES})
        r.update(missing_taxon_search_s=2,family_recovery_s=2)
    a = list(p.compare(data))
    assert len(a)==51 and all(v["ratio"]==1 for v in a)
    with pytest.raises(ValueError):
        list(p.compare(data[1:]))
