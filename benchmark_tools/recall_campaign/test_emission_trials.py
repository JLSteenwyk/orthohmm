import numpy as np
import pytest

import emission_trials as trial


@pytest.mark.parametrize("n",[0,1,19,48,256,8193])
@pytest.mark.parametrize("kind",["lookup","sentinel"])
def test_direct(n,kind):
    matrix = trial.layout.engine.get_matrix("BLOSUM62")
    data = np.arange(2*n,dtype=np.uint8)[::2].copy()
    if n:
        data[-1] = 255
    data = np.concatenate([data,np.arange(256,dtype=np.uint8)]) if n>=256 else data
    out = trial.emission(data,matrix,kind)
    assert out.shape==(len(data),20) and out.flags.c_contiguous and out.dtype==np.int8
    assert np.array_equal(out[data<20],matrix[data[data<20]])
    assert np.all(out[data>=20]==0)


def test_rotation():
    for n in range(3):
        assert {trial.rotate(k)[n] for k in range(3)}==set(trial.KINDS)
