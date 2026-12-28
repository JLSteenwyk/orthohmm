from collections import Counter
from copy import deepcopy

import numpy as np
import pytest

from common import HERE,read
import guard_types as builds
import guard_contract as contract


def test_unchanged_code_and_environment():
    earlier = read(HERE/"R540_frozen.json")
    trial = deepcopy(earlier)
    for k in builds.GUARD:
        trial["files"][k] = trial["sources"]["orthohmm/"+k] = "changed"
    trial["files"][builds.CUDA] = "ignored"
    builds.comparison(earlier,trial)
    for section,key in (("files","search/csrc/hmm_viterbi.so"),("sources","orthohmm/compact_recovery.py"),
                        ("files","new.py")):
        bad = deepcopy(trial)
        bad[section][key] = "unexpected"
        with pytest.raises(ValueError):
            builds.comparison(earlier,bad)
    with pytest.raises(ValueError):
        builds.comparison(earlier,dict(trial,python="different"))


def test_known_results():
    sp = np.array([0,1,1,1])
    first = ((np.array([0,0,0,0,0]),np.array([0,2,2,3,1]),np.array([4.,2.,2.,1.5,2.])),)
    assert tuple(v.tolist() for v in contract.oracle(sp,first))==([0,1,1,1,1],[2],[2.],[2.])
    def second(w):
        return (np.array([0]),np.array([3]),np.array([w]))
    assert contract.oracle(sp,(*first,second(np.nextafter(1.5,-np.inf)))) is None
    assert contract.oracle(sp,(*first,second(-3))) is not None


def test_generated_ledger_matches_dictionary():
    ledger = Counter()
    for origin,conflict,sp,batches in contract.cases():
        expected = contract.oracle(sp,batches)
        assert (expected is None)==bool(conflict)
        ledger[origin,conflict]+=1
    assert ledger["none",0]==24
    for label in ("both","single","primary","secondary"):
        assert ledger[label,0]==ledger[label,1]==60


def test_measure_layout_on_inputs_not_outputs():
    a = np.arange(12)[::2]
    b = a.copy()
    assert contract.signify([a])!=contract.signify([b])
    assert contract.signify([a],False)==contract.signify([b],False)
    b.flags.writeable = False
    assert contract.signify([b])!=contract.signify([a.copy()])


def test_stops_on_ignored_conflict(monkeypatch):
    def failed(sp,*batches):
        return (np.array([]),)*4
    monkeypatch.setattr(contract.algorithm,"leaders",failed)
    route = contract.algorithm._compact
    _,disagree,sp,batches = next(r for r in contract.cases() if r[1])
    with pytest.raises(ValueError,match="disagrees"):
        list(contract.run_case(sp,batches,disagree))
    assert contract.algorithm._compact is route
