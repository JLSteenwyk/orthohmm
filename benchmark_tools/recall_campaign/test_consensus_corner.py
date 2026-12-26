from types import SimpleNamespace

import numpy as np
import pytest

from consensus_corner import internal_graph,agree,partition


def test_graph(tmp_path):
    f = tmp_path/"edges"
    ids = {k:i for i,k in enumerate("abcde")}
    pre = np.array([0,0,1,1,0])
    active = np.array([1,1,1,1,0],bool)
    f.write_text("e a 5\nc a 4\nb b 8\n")
    assert internal_graph(f,ids,pre,active) is None
    with f.open("a") as stream:
        stream.write("d c 3\nb a 1\na b 2\n")
    x,y,w = internal_graph(f,ids,pre,active)
    agree(x,[0,2],"origins")
    agree(y,[1,3],"targets")
    agree(w,[2.,3.],"weights")
    with pytest.raises(ValueError,match="weight"):
        agree(w,[1.,3.],"weight")


def test_no_active(tmp_path):
    d = SimpleNamespace(pre=np.arange(3),can=np.arange(3))
    plan,detail = partition(d,d.pre,None,tmp_path)
    assert plan==[] and not detail["active"]
    with pytest.raises(ValueError,match="active"):
        partition(d,d.pre,None,tmp_path,{"shattered":[True,False,False]})
