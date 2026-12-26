import math
from pathlib import Path
import subprocess

import numpy as np
import pytest

from profile_columns import align,decode,pairs,get_matrix


def reference(a,b,diagonal,width,score):
    # Whole DP tables, not a rolling buffer.
    hi,down,right=({},{},{})
    def penalize(v,gap):
        return v[0]-64*gap,v[1]
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            if abs(j-i-diagonal)>width:
                continue
            up=hi.get((i-1,j),(0,0))
            left=hi.get((i,j-1),(0,0))
            down[i,j]=max(penalize(up,13),penalize(down.get((i-1,j),(0,0)),3))
            right[i,j]=max(penalize(left,13),penalize(right.get((i,j-1),(0,0)),3))
            diag=hi.get((i-1,j-1),(0,0))
            current=max((diag[0]+score(x,y),diag[1]+1),down[i,j],right[i,j])
            hi[i,j]=current if current[0]>0 else (0,0)
    return max(hi.values(),default=(0,0))


@pytest.fixture(scope="module")
def library(tmp_path_factory):
    src=Path(__file__).with_name("profile_columns.c")
    out=tmp_path_factory.mktemp("columns")/"test.so"
    subprocess.run(["gcc","-std=c11","-shared","-fPIC","-fopenmp","-O3","-ffp-contract=off",
                    "-Wall","-Wextra","-Werror",str(src),"-lm","-o",str(out)],check=True)
    return out


@pytest.mark.parametrize("width",[0,1,4,40])
def test_band_and_control_paths_match_independent_reference(width,library):
    m=np.ascontiguousarray(get_matrix("BLOSUM62"))
    bg=np.repeat(.05,20)
    seq=np.array([1,3,2,2,3,1,0,1,1,2,3,0,1,3,2,2,3,0,1,0,1,0,1,1,2,3,0],np.uint8)
    raw=np.full((len(seq),20),-5,np.int8)
    raw[np.arange(len(seq)),seq]=8
    values=decode(raw,bg)
    length=np.array([12,15],np.int32)
    offset=np.array([0,12],np.int64)
    ab=np.array([[0,1,d] for d in (-15,-5,0,1,4,10,18)]*10,np.int32)
    o=align(library,m,length,offset,seq,values,ab,2,width)
    assert np.array_equal(o,align(library,m,length,offset,seq,values,ab,1,width))
    score=lambda a,b: math.floor(128*math.log2(np.dot(a,b))-.1*128+.5)
    base=lambda a,b: int(m[a,b])*64
    for (_,_,s),actual in zip(ab[:7],o[:7]):
        expected=(*reference(values[:12],values[12:],s,width,score),
                  *reference(values[:12],values[12:][::-1],s,width,score),
                  *reference(seq[:12],seq[12:],s,width,base))
        assert actual.tolist()==list(expected)
    with pytest.raises(ValueError):
        align(library,m,length,offset,seq,values,np.array([[0,2,0]],np.int32),1)
    assert not len(align(library,m,length,offset,seq,values,ab[:0],1))


def test_rank_beats_weight_then_direction_breaks_equal_support():
    z=dict(a=np.array([0]),b=np.array([1]),ranks=np.array([[3,2,1,1]]),
           priority=np.array([[50.,30.,1.,3.]]),shifts=np.array([[2,3,1,7]]))
    assert pairs(z).tolist()==[[0,1,7]]
    with pytest.raises(ValueError):
        decode(np.zeros((1,20),np.int8),np.zeros(20))
