import numpy as np
import pytest
import band_probe as probe


def test_detect_either_not_necessarily_both():
    a,b = probe.detections(np.array([1.e-4,1.e-6,1.e-8,1.e-6,1.e-9,2.e-4]))
    assert a.all() and b.tolist()==[False,True,False]
    for z in ([1],[1.e-8,-1],[np.nan,2]):
        with pytest.raises(ValueError):
            probe.detections(np.array(z))


def test_composition_permutation_by_protein_and_stable():
    x = np.arange(20,dtype=np.uint8)
    y = np.array([1,2,3,1],np.uint8)
    db = probe.take([x,y])
    a,b = probe.pack(db,[1,0])
    _,c = probe.pack(db,[1,0])
    assert np.array_equal(a.get_sequence(0),y)
    assert np.array_equal(b.flat_sequences,c.flat_sequences)
    assert np.array_equal(np.sort(b.get_sequence(1)),x)
    assert not np.array_equal(b.get_sequence(1),x)
