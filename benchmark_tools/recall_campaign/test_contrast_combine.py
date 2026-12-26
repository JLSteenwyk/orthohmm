import pytest
from contrast_combine import choose


def test_selection_needs_new_evidence_nonnegative_recall_and_strongest_tie():
    docs,choices = [],[]
    for label,rank,n,drop in (("a:none",5,4,False),("a:direct.1.veto",4,3,False),
                 ("a:direct.0.test",3,2,False),("a:direct.1.test",1,3,False),
                 ("a:young.2.all",1,5,False),("a:young.2.test",1,4,False),("a:direct.3.test",2,2,True)):
        choices.append(dict(experiment=label,point_gate="True",mean_F1=rank))
        for ep in ["VGNC","SwissTrees","TreeFam-A"]:
            docs.append(dict(dataset="qfo",experiment=label,endpoint=ep,extra_pairs=n,
                      vs_selected_delta_f1=0,vs_selected_delta_precision=0,
                      vs_selected_delta_recall=-1 if drop else 0))
    assert choose(choices,docs)=="a:young.2.test"
    with pytest.raises(ValueError):
        choose(choices[:3],docs)
    with pytest.raises(ValueError):
        choose(choices,docs[1:-1])
