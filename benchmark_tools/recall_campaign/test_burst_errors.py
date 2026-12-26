from burst_errors import classify


def test_independent_copy_labels():
    x = (3,0,2)
    assert classify(x,(3,0,2))=="same_track"
    assert classify(x,(3,0,0))=="different_track"
    assert classify(x,(3,0,None))==classify((3,0,None),x)=="outgroup"
    assert classify((1,0,None),(1,1,None))=="ancestral_copies"
    assert classify(x,(0,0,2))=="different_loci"
