import pytest

import stock_summary as audit


def test_scope_of_phy_receipt():
    r = dict(checkpoints=3,read_from_source=6,local_files=30,mode="phy")
    assert audit.tally(r,36)["new_rooted_and_reconciled"]==6
    for change in (dict(checkpoints=2),dict(mode="seq"),dict(local_files=32),dict(read_from_source=0)):
        with pytest.raises(ValueError):
            audit.tally(dict(r,**change),36)


def test_graph_evidence_limit(monkeypatch):
    rows = [dict(phase=k,groups=4,edges=60,membership="1"*64,comparison="between_modes")
            for k in audit.STAGES]
    assert audit.layers("ob4",6,rows)["archived_partitions"]==0
    with pytest.raises(ValueError):
        audit.layers("ob",6,rows)
    with pytest.raises(ValueError):
        audit.layers("ob4",6,rows[:-1])
    traces = [dict(mode=m,stage=k,edges="60") for k in audit.STAGES for m in audit.MODES]
    monkeypatch.setattr(audit,"records",lambda *a,**k:traces)
    for r in rows:
        r["edges"] = "60"
    assert audit.layers("ygob",6,rows)["control_edge_counts"]==8
    traces[-1]["edges"] = "61"
    with pytest.raises(ValueError):
        audit.layers("ygob",6,rows)


def test_identical_counts_are_not_identical_hits():
    case = dict(mode="phy", block="0", blocks="1", tested="6", matching="4", choices="2",
                score_differences="0", evalue_differences="0", shared="1", passed="2", gained="1", lost="1")
    base = dict(blocks="1", proposals="6", positive="2")
    result = audit.observer(case,[case],base)
    assert not result["nomination_equal"] and not result["significant_set_equal"]
    same = dict(case, gained="0", lost="0", shared="2")
    assert audit.observer(same,[same],base)["significant_set_equal"]
    for update in (dict(shared="0"),dict(choices="0"),dict(tested="5"),dict(block="1")):
        bad = dict(case,**update)
        with pytest.raises(ValueError):
            audit.observer(bad,[bad],base)
