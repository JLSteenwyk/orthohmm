import numpy as np

from copy_capacity import directions


def test_duplicated_records_not_copies():
    sp = np.array([0,1,1,0,2],np.int16)
    # 0-1, 0-2 and 3-1: 0-1 has alternatives in both directions.
    assert directions(sp,np.array([1,1,2,8,9]),np.array([1,2,8,9,13])).tolist()==[2,1,1,0,2]
    assert directions(sp,np.array([],int),np.array([1])).tolist()==[0]
    assert directions(sp,np.array([1]),np.array([],int)).tolist()==[]
