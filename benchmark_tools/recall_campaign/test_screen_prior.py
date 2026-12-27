from screen_prior import select


def test_gate_before_ranking():
    failed = dict(experiment="untested",advance="False",mean_F1=.94)
    assert select([failed]) is None
    data = [dict(experiment=label,advance="True",mean_F1=.89)
            for label in ["targeted.full.only.all","primary.both.only.all","primary.drop.only.margin"]]
    assert select([failed,*data])=="primary.drop.only.margin"
    data[0]["mean_F1"]=.91
    assert select(data)=="targeted.full.only.all"
