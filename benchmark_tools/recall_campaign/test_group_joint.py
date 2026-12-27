from group_joint import connected, decisions


def test_reference_bridge():
    pairs = {(1,2),(3,4)}
    rival = {(1,4)}
    raw = pairs.__contains__
    single = decisions(pairs,rival,connected(pairs),raw)
    assert single["tp"]==2 and single["forced_negative"]==0
    both = connected(pairs | {(2,3)})
    joint = decisions(pairs,rival,both,raw)
    assert joint["tp"]==2 and joint["additional_negative"]==1
    joint = decisions(pairs,rival,both,lambda p:True)
    assert not joint["additional_negative"] and joint["negative_already_called"]==1
