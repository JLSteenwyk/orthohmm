import pytest
from root_effects import check_units


def test_refinement_cannot_add_pairs():
    a = [(4.,.5,3.,1.),(2.,.5,5.,1.)]
    assert check_units(a,a)==0
    assert check_units(a,[(3.,0.,4.,1.),a[1]])==1
    for row in ((5.,0.,2.,1.),(4.,1.,3.,1.),(4.,0.,4.,1.),(4.,0.,3.,2.)):
        with pytest.raises(ValueError,match="refinement"):
            check_units(a,[row,a[1]])
