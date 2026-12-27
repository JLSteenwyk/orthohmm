from collections import Counter
import pytest

import stability as s


def test_pairing():
    plan = list(s.plan())
    assert [a["run"] for a in plan]==["R861"+x for x in "abcdefghijklmnop"]
    assert len(s.signatures())==10
    assert Counter((a["build"],a["slot"],a["builder"]) for a in plan)=={
        (v,t,b):1 for v in s.BUILD for t in (0,1) for b in s.ORDER}
    for pair in range(8):
        a,b = [x for x in plan if x["pair"]==pair]
        assert a["build"]==b["build"] and a["builder"]!=b["builder"]


def test_bracketing():
    expected, = s.score.records("R846_checks",layout="reverse",start="0")
    samples = [dict(repeat=seq,tested=3720187,steps=52,norm=expected["norm"],
                    evalue="same",significant=119726) for seq in range(2)]
    steps = [dict(repeat=seq,step=k) for seq in range(2) for k in range(52)]
    rows = []
    for r in steps:
        for phase,point in zip(("block","profile","take","take","profile","score","score","block"),
                               ("begin",)*3+("end",)*2+("begin","end","end")):
            rows.append(dict(repeat=r["repeat"],part=r["step"],phase=phase,point=point))
    s.check_summary(samples,steps,rows)
    with pytest.raises(ValueError):
        s.check_summary(samples,steps,rows[::-1])
    with pytest.raises(ValueError):
        s.check_summary(samples,steps[:-1],rows)
