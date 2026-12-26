import pytest
from calibration_trees import identify, familial


def test_training_data_never_includes_confirmation_panels():
    assert identify(16,3)=="x16p3"
    for n,i in ((20,0),(48,0),(56,6),(16,-1)):
        with pytest.raises(ValueError):
            identify(n,i)


def test_truth_requires_speciation_and_complete_disjoint_labels():
    history = dict(tree="((a:1,b:1)S:1,c:1)D;", origins={"a":["s"],"b":["t"],"c":["v"]}, index=0)
    species = {"a":"s","b":"t","c":"v"}
    truth = dict(ortholog_pairs=[["a","b"]])
    assert familial([history],species,truth)==[["a","b","c"]]
    with pytest.raises(ValueError):
        familial([history,dict(history,index=1)],species,truth)
    with pytest.raises(ValueError):
        familial([history],species,dict(ortholog_pairs=[["a","b"],["b","c"]]))
