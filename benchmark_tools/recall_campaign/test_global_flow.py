import numpy as np
import pytest

import global_flow as f


def test_canonical_graph_and_strict_indexing():
    z=dict(x=np.array([0,1],np.int32),y=np.array([1,2],np.int32),weight=np.array([.1,.1]))
    x,y,w=f.verify_graph(z,3)
    assert len(x)==len(y)==len(w)==2
    with pytest.raises(ValueError):
        f.verify_graph(z,2)
    for change in (dict(x=y),dict(x=x[::-1],y=y[::-1]),dict(weight=np.array([np.inf,1.]))):
        with pytest.raises(ValueError):
            f.verify_graph(dict(z,**change),3)


def test_omitted_isolates_not_omitted_active(tmp_path):
    output=tmp_path/"members"
    output.write_text("3 2\n0 1\n")
    pre=np.zeros(6,np.int8)
    groups=f.read_part(output,pre,np.ones(6,bool),np.arange(4))
    assert list(groups)==[0,0,2,2,4,5]
    with pytest.raises(ValueError):
        f.read_part(output,pre,np.ones(6,bool),np.arange(5))
