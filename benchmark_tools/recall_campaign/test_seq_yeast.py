from seq_yeast import POLICY,eligible


def test_only_declared_pair_rule_with_all_required_exposures():
    labels = ["closure",POLICY]
    points = [dict(policy=x,pass_points="True") for x in labels]
    scores = [dict(policy=x,stage=j,condition=i,eligible="True",cases=5*j)
              for i in range(7) for j in (1,2) for x in labels]
    assert eligible(points,scores)
    assert not eligible(points,scores[:-1])
    assert not eligible(points[:-1],scores)
    assert not eligible(points,scores[:-1]+scores[1:2])
    scores[0]["eligible"] = "False"
    assert not eligible(points,scores)
