from math import nextafter
import precision_price as p


def test_every_tie_but_not_dominated():
    v = [dict(run=str(i), cost=x, y=y) for i,(x,y) in
         enumerate([(1,7),(0,3),(1,2),(1,7),(2,7),(2,5),(3,10)])]
    assert [(x, y, [z["run"] for z in t]) for x, y, t in p.frontier(v, "y")] == [
        (0,3,["1"]), (1,7,["0","3"]), (3,10,["6"])]
    assert not list(p.frontier([], "y"))


def test_worst_and_exact():
    diff = nextafter(.8,0.)-.8
    cases = [dict(min_dp_a=0., min_dp_b=diff, min_df_a=.1, min_df_b=diff)]
    assert list(p.priced(cases, ("a","b"), False))[0]["cost"] == -diff
    assert list(p.priced(cases, ("a",), True))[0]["cost"] == 0.
    assert list(p.priced(cases, ("a","b"), True)) == []


def test_exclusion_of_entire_screen():
    pool = [dict(run=s,f=v) for s, v in (("b",5),("a",4),("b",6),("c",2))]
    assert [r["best_without"] for r in p.omission(pool,"f","acbd")] == [6,4,6,6]
    assert list(p.omission(pool[:1],"f","b")) == [dict(omitted="b",best_without=None)]
    assert list(p.omission(pool+[dict(run="c",f=6)],"f","b"))[0]["best_without"] == 6
