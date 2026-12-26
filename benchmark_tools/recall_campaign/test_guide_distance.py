import numpy as np
import pytest
from guide_distance import affinities,build,distances
from marker_tree import splits


def test_affinity_is_directed_and_per_taxon():
    sp = np.array([0,1,1])
    scores = np.array([[100,10,40],[12,25,35],[35,33,100]],np.int16)
    a = affinities(scores,sp,scores.diagonal())
    np.testing.assert_allclose(a[:,:,0],[[1,.24,.35],[1,.48,.35]])
    assert a[0,0,1]==pytest.approx(.4)
    vectors = dict(observed=a,sparse=np.zeros_like(a),control=np.zeros_like(a))
    for k,_,_,d in distances(vectors,sp):
        np.testing.assert_array_equal(d,d.T)
        assert d[0,0]==d[1,1]==0 and d[1,0]>0
    with pytest.raises(ValueError):
        affinities(scores,np.array([0,2,2]),scores.diagonal())


def test_known_split_stable_to_taxon_order(tmp_path):
    d = np.array([[0,.1,.5,.6],[.1,0,.6,.5],[.5,.6,0,.2],[.6,.5,.2,0]])
    labels = ["species_1","species_2","species_3","species_4"]
    for i,order in enumerate(([0,1,2,3],[2,1,3,0])):
        path = tmp_path/f"estimate{i}.nwk"
        build(d,labels,np.asarray(order),path)
        assert splits(path,set(labels))=={frozenset([frozenset(labels[:2]),frozenset(labels[2:])])}
