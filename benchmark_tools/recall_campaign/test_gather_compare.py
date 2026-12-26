from collections import Counter
import numpy as np
import pytest
import gather_compare as study


@pytest.mark.parametrize("gather",[study.view,study.loop])
def test_gather_exact_nonmonotone_and_repeated_offsets(gather):
    flat = np.arange(254,dtype=np.uint8)
    flat.flags.writeable = False
    for index in ([],[0],[1,0,2],[3,0,3,1,2]):
        x = np.array([5,245,253,0],np.int64)[index]
        n = np.array([0,9,1,210],np.int32)[index]
        gathered = gather(flat,x,n)
        assert gathered.dtype==np.uint8 and gathered.flags.writeable
        np.testing.assert_array_equal(gathered,study.study.mt.secondary._gather(flat,x,n))


def test_latin_square():
    for axis in (0,1):
        for k in range(3):
            assert Counter(r[2] for r in study.order() if r[axis]==k)==Counter(study.ORDER)
