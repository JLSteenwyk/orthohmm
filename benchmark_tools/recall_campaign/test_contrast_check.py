import pytest
from contrast_check import balanced,evaluate,SEEDS


def test_unpaired_successes_are_disclosed_but_not_paired():
    cases = [dict(taxa=n,condition=k,seed=s,case=f"{s}-{k}",
                  status="complete" if j<3 or k=="accelerated" else "no_connected_markers",active=j<3)
             for n,seeds in SEEDS.items() for j,s in enumerate(seeds) for k in ("moderate","accelerated")]
    matched,results,gates = evaluate(cases,[])
    assert not results and sum(x["status"]=="unpaired" for x in matched)==6
    assert sum(x["status"]=="complete" for x in cases)==18
    assert all(r["pairs"]==3 and not r["qualified"] for r in gates)
    with pytest.raises(ValueError):
        list(balanced(cases+cases[:1]))
    with pytest.raises(ValueError):
        evaluate(cases[1:],[])
