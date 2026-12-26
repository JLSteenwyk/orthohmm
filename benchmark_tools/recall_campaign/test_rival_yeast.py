from rival_yeast import eligible


def test_exclude_incomplete_and_uncertain_transfer():
    data = [dict(stage="rival"+n,passed="True",attempted=20,pairs=4,extra_tp=30)
            for n in ("12","20")]
    assert eligible(data)
    assert not eligible(data[:1])
    assert not eligible([data[0],data[0]])
    for k,v in (("attempted",19),("pairs",3),("passed","False"),("extra_tp",0)):
        assert not eligible([data[0],dict(data[1],**{k:v})])
