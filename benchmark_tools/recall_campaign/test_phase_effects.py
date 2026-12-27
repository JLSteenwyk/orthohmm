"""Exercise the movement, partition and prospective selection guards."""
import numpy as np
import pytest

import phase_effects as p
from panel import prf


def controls():
    prior = p.keyed(p.records("R668_units",configuration=p.SEQ),"endpoint","index")
    for r in p.records("R668_scores",configuration=p.SEQ,arm="recovery"):
        e = r["endpoint"]
        origin = [prior[e,str(i)] for i in range(p.SIZES[e])] if e in p.DRAW else [dict(r,weight="1")]
        values = [dict(x,**{"old_"+k:x[k] for k in p.FIELDS}) for x in origin]
        same = dict(r,rule="exchange",retained_tp=r["tp"],retained_fp=r["fp"],
                    added_tp="0",lost_tp="0",added_fp="0",removed_fp="0",
                    delta_precision="0",delta_recall="0",delta_f1="0")
        yield e,values,prior,r,same


def test_round_trip_with_unchanged_controls():
    for e,data,prior,control,row in controls():
        before,after,w,_ = p.units(e,data,prior,control,row)
        assert np.array_equal(before,after)
        if e in p.DRAW:
            arm = dict.fromkeys(p.ARMS,after)
            assert not next(p.draws(e,w,before,arm)).any()
        with pytest.raises(ValueError):
            p.units(e,data,prior,control,dict(row,removed_fp="1"))
        with pytest.raises(ValueError):
            p.units(e,[dict(data[0],tp="0.5"),*data[1:]],prior,control,row)


def test_ideal_checker():
    t = np.array([[10,2,2],[15,3,5]])
    arms = dict.fromkeys(p.ARMS+p.LIMITS,t)
    p.bounds(arms)
    # No net change, but a unit exceeds its upper bound.
    with pytest.raises(ValueError):
        p.bounds(dict(arms,exchange=np.array([[9,2,3],[16,3,4]])))
    with pytest.raises(ValueError):
        p.bounds(dict(arms,split=np.array([[10,1,2],[15,4,5]])))


def test_changed_pair_conservation():
    by = dict(cross_pairs="10",all_pairs="12",old_cross_pairs="9",old_all_pairs="12",
              cross_pairs_added="1",cross_pairs_lost="0",all_pairs_added="1",all_pairs_lost="1")
    data = dict(endpoint="VGNC",scored_added="0",scored_lost="0",unscored_added="1",unscored_lost="0")
    assert p.exposure(data,by,by)==dict(added_assayed_fraction=0,lost_assayed_fraction=None)
    for x in (dict(data,unscored_added="-1"),dict(data,unscored_added="0"),dict(data,endpoint="OrthoBench")):
        with pytest.raises(ValueError):
            p.exposure(x,by,by)


def test_point_selection_needs_strict_recall_and_never_picks_a_limit():
    base = p.anchor("R138")[p.SEQ]
    def flags(arm):
        return list(p.panel(dict.fromkeys(p.ARMS+p.LIMITS,arm)))
    assert not any(x["thresholds"] for x in flags(base))
    perfect = dict.fromkeys(base,(1.,1.,1.))
    rows = flags(perfect)
    assert all(x["thresholds"] for x in rows)
    assert [x["rule"] for x in rows if x["eligible"]]==["exchange"]
    perfect["OrthoBench"] = prf(1.,base["OrthoBench"][1]-.000001)
    assert not any(x["thresholds"] for x in flags(perfect))
