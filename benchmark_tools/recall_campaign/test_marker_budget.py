from marker_budget import connect,select,stats


def test_ranked_forest_retains_connectors_and_repeats():
    pool = [[0,1,2]]*7 + [[2,3]]*3
    selected,rounds = select(4,pool,6)
    assert selected==[0,1,2,7,8,9]
    assert len(rounds)==3 and connect(4,pool[:6])==2
    assert stats(4,[pool[i] for i in selected])["cut"]==3


def test_spanning_sets_sufficient_not_necessary():
    pool = [[0,1],[1,2],[0,2]]
    selected,rounds = select(3,pool)
    assert len(rounds)==1 and selected==[0,1,2]
    assert stats(3,pool)["cut"]==2
    assert select(4,[])==([],[])
    assert stats(3,[])["cut"]==0
