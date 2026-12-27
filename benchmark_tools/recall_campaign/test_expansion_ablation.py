from types import SimpleNamespace

import numpy as np
import pytest

import expansion_inputs as design
import expansion_guide as guides
import expansion_outcomes as study
from expansion_cross import effects
from reference import Reference


def test_seed_unions():
    seeds = [("a","c"),("b",),("d",)]
    joined = [("a","b","c"),("d",)]
    valid = [dict(candidate_family="Family0000000",seed_families="Seed0000000,Seed0000001"),
             dict(candidate_family="Family0000001",seed_families="Seed0000002")]
    assert design.check_unions(seeds,joined,valid)==1
    for broken in ("Seed0000001","Seed0000002,Seed0000002","Seed0000003","Seed-000001","Rubb0000002"):
        with pytest.raises(ValueError):
            design.check_unions(seeds,joined,[valid[0],dict(valid[1],seed_families=broken)])
    with pytest.raises(ValueError):
        design.check_unions(seeds,joined[:-1],valid[:-1])
    with pytest.raises(ValueError):
        design.check_unions(seeds,[("a","b"),("c","d")],valid)
    with pytest.raises(ValueError):
        design.check_unions(seeds,joined,valid[::-1])


def test_mixed_calls_and_unchanged_groups_are_distinct():
    sp = np.array([0,1,2])
    ref = Reference("SwissTrees",[("a",0,1,True,False),("a",0,2,False,False)],sp)
    d = SimpleNamespace(name="dummy",sp=sp,refs=[ref])
    panel = [("closure",np.zeros(3,int),None,"old"),
             ("native",np.zeros(3,int),np.array([1]),"new")]
    cells,changes = study.evaluate(d,panel,("closure","native"),(("closure","native"),))
    assert [c["unit"] for c in cells]==["membership","native"]
    assert changes[0]["delta_precision"]>0 and changes[0]["delta_recall"]==0
    assert changes[0]["removed_fp"]==changes[0]["retained_tp"]==1
    assert changes[0]["marginal_precision"] is None
    with pytest.raises(ValueError):
        study.evaluate(d,panel,("closure","native","extra"),())
    counts = {k:v for k,v in changes[0].items() if k.endswith(("_tp","_fp"))}
    with pytest.raises(ValueError,match="Counts"):
        study.delta("e","a","b",cells[0],cells[1],dict(counts,lost_tp=2),None)


def test_same_values_do_not_imply_same_pre_post_events():
    r = effects(.5,.6,.4,.5)
    assert r["change"]==0
    assert r["family"]==pytest.approx(-.1)
    assert r["guide"]==pytest.approx(.1)
    assert r["interaction"]==pytest.approx(0)
    r = effects(.2,.2,.2,.6)
    assert r["interaction"]==pytest.approx(.4)
    assert r["guide"]==pytest.approx(.2)
    assert r["family"]==pytest.approx(.2)
    with pytest.raises(ValueError):
        effects(0,.3,.4,float("nan"))


def test_same_splits_different_root_and_changed_species():
    dendropy = pytest.importorskip("dendropy")
    def tree(s):
        return dendropy.Tree.get(data=s,schema="newick",rooting="force-rooted")
    t = tree("((a,b),(c,d));")
    assert guides.compare(t,tree("((b,a),(d,c));"))["different_clades"]==0
    assert guides.compare(t,tree("(a,(b,(c,d)));"))["different_clades"]==2
    with pytest.raises(ValueError):
        guides.compare(t,tree("((a,b),(x,d));"))
