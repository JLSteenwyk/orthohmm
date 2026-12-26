from collections import Counter
import numpy as np
import pytest

from site_jackknife import samples, stability


def test_each_site_kept_three_times_in_input_order():
    raw = {"a":"ACDEFGHIKLMN","b":"acdefghiklmn"}
    issued = list(samples(raw))
    assert issued==list(samples(raw)) and len(issued)==4
    retained = Counter()
    for a in issued:
        _,x,_,y = a.decode().splitlines()
        assert x.lower()==y and len(x)==9 and "".join(sorted(x))==x
        retained.update(x)
    assert retained==Counter({x:3 for x in raw["a"]})


def test_replicate_with_all_gaps_has_no_positive_evidence():
    assert list(samples({"a":"----K---","b":"HisWQH--"})).count(None)==1
    with pytest.raises(ValueError,match="width"):
        list(samples({"a":"W","b":"CA"}))


def test_repeats_do_not_imply_prior_compatibility():
    # Pair 0-2 is replicated, but 0-1 is missing in that replicate.
    g = np.array([0,0,2,3])
    k = np.array([2])
    good = dict(keys=np.array([1,2]),family=np.zeros(4,int),roots=np.zeros(4,int))
    bad = {**good,"keys":k}
    report = stability(k,g,np.array([1]),[good,bad])
    assert report["repeated"].tolist()==[[True,True]]
    assert report["local"].tolist()==report["global_ok"].tolist()==[[True,False]]
