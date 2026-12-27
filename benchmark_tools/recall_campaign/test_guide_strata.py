from types import SimpleNamespace
import numpy as np
import pytest

from guide_strata import calls,score_change,stratum
from guide_balance import BINS,coverage


def test_absences_not_assigned_to_last_taxon():
    occupancy = np.array([3,2,1,3])
    result = stratum(occupancy,np.array([-1,0,0,3,3]),np.array([3,-1,3,1,2]))
    assert result.tolist()==[0,0,3,2,1]


def test_call_turnover_preserves_all_cross_species_counts():
    values = calls(np.array([3,2,1,3]),np.array([1,2]),np.array([2,3]))
    assert values["common"].tolist()==[0,1,0,0]
    assert values["added"].tolist()==[0,0,0,1]
    assert values["lost"].tolist()==[0,0,1,0]
    panel = {("a","b",k):{x:v[i] for x,v in values.items()} for i,k in enumerate(BINS)}
    result = list(coverage(panel,"a","b",2,2))
    assert [r["gain"] for r in result]==[0,0,-1,1]
    with pytest.raises(ValueError):
        list(coverage(panel,"a","b",2,3))


def test_positive_and_false_counts_are_separate():
    ref = SimpleNamespace(x=np.array([0,1,1]),y=np.array([-1,2,3]),positive=np.ones(3,bool),
                          eligible=np.array([False,True,True]))
    change = score_change(ref,np.array([1,3,3,2]),(np.array([False,True,False]),{(0,2)}),
                          (np.array([False,False,True]),{(1,3)}))
    assert change["positives"].tolist()==[1,0,1,1]
    assert change["eligible"].tolist()==[0,0,1,1]
    assert change["lost_tp"].tolist()==[0,0,0,1]
    assert change["added_tp"].tolist()==[0,0,1,0]
    assert change["added_fp"].tolist()==[0,0,1,0]
    assert change["removed_fp"].tolist()==[0,1,0,0]
