from itertools import product
import pytest

import group_constraints as g
import group_limits as b
from test_group_constraints import partitions


def examples(smooth):
    yes = {(1,3),(1,4),(2,3),(2,4),(4,5),(3,6),(3,5)}
    no = {(1,5),(1,6),(2,6),(4,6)}
    n = len(yes)+1
    info,rows,_ = g.design("t","u",n,yes,no)
    profiles = [(r["fn_cost"],r["fp_cost"],r["total"]) for r in rows]
    opts = list(b.choices(n,len(yes),info["forced_negative"],profiles,smooth))
    rates = set()
    for p in partitions(6):
        def hits(edges):
            return sum(p[x-1]==p[y-1] for x,y in edges)
        rates.add(b.coordinates(hits(yes),hits(no),n,smooth))
    assert all(any(x>=p and y>=r for x,y in opts) for p,r in rates)
    return opts,rates


@pytest.mark.parametrize("smooth",[True,False])
def test_all_six_gene_assignments(smooth):
    opts,rates = examples(smooth)
    cuts = [0.,.25,.8,1.]
    f,guards = b.limits([opts],smooth,cuts)
    for p,r in rates:
        assert b.fscore(p,r)<=f
        assert all(p<c or r<=t for c,t in zip(cuts,guards))


def test_two_macro_units_scorer_order():
    opts,rates = examples(True)
    cuts = [.501,.70,.79]
    f,guards = b.limits([opts,opts],True,cuts)
    for (p1,r1),(p2,r2) in product(rates,repeat=2):
        p,r = round((p1+p2)/2,8),round((r1+r2)/2,8)
        assert b.fscore(p,r)<=f
        assert all(p<c or r<=t for c,t in zip(cuts,guards))
    assert f<1 and guards==sorted(guards,reverse=True)


def test_macro_averaging_does_not_average_f1():
    a,b_ = (.99,.48),(.48,.99)
    upper,guard = b.limits([[a],[b_]],True,[.73])
    assert .735<=upper<.7350001 and guard[0]>=.735
