from itertools import combinations

import numpy as np

from branch_replay import bounds,compare,settings,shared


def test_reference_non_nested_calls_and_fragmentation():
    owners = dict(a="x",b="y",c="z",d="x",e="y")
    truth = {("a","b"),("a","c"),("b","c"),("d","e")}
    locus = [["a","b","c"],[],["d","e"]]
    order,*ref = bounds((owners,truth,locus))
    old = new = None
    for y in ([1,1,4,1,2],[1,1,1,2,2]):
        m,pairs = shared(np.asarray(y),ref)
        expected = {(a,b) for a,b in combinations(order,2) if owners[a]!=owners[b] and y[order[a]]==y[order[b]]}
        assert (m["present"],m["other"])==(len(expected&truth),len(expected-truth))
        if y[2]==4:
            assert m["fragmented"]==2 and m["merged"]==1 and m["groups"]==3
            old = pairs
        else:
            assert m["fragmented"]==m["merged"]==0 and m["groups"]==2
            new = pairs
    assert compare(old,new)==dict(positive_new=3,positive_lost=0,other_new=0,other_lost=1)


def test_forced_paths_never_depend_on_the_test_taxon_count():
    for n in range(48,52):
        assert settings("observed",n)==(n>=50,{})
        assert settings("ordinary",n)==(False,{"copy_split_min_dataset_species":52})
        assert settings("broad",n)==(True,{"copy_split_min_dataset_species":48})
        assert settings("no_large",n)==(True,{"copy_split_min_dataset_species":48,"copy_split_min_size":0})
