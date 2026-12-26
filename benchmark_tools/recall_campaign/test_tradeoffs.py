from tradeoffs import envelope


def test_pareto_strict_ties_and_dependent_dominance():
    trial = [dict(run="1", experiment=str(k), x=x, y=y)
             for k, (x, y) in enumerate([(1,.5), (1,.5), (.9,.5), (.8,.7),
                                        (.8,.6), (.4,.7), (.3,1)])]
    actual = [z["experiment"] for z in envelope(trial[::-1],"x","y")]
    assert actual == ["0","1","3","6"]
    assert list(envelope([],"x","y")) == []
