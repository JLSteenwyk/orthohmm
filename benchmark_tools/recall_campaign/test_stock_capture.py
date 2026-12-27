import json
from types import SimpleNamespace

import numpy as np
import pytest

from stock_capture import Observer,sha


def test_capture_is_observational(tmp_path):
    ids = np.array([2,1,0],np.int32)
    fake = SimpleNamespace(flat_sequences=np.arange(5,dtype=np.uint8),lengths=np.array([2,3]))
    layout = ([(fake,0)],ids,fake,np.full(2,5))
    scoring = SimpleNamespace(scores=np.array([1.,2.]),evalues=np.array([.1,.00001]),
                             candidate_count=2,query_indices=np.array([0,1]),target_indices=np.array([1,2]))
    hits = ((np.array([1]),np.array([2]),np.array([2.])),2)
    observer = Observer(tmp_path,lambda *a:hits,lambda:layout,lambda *a:scoring)
    assert observer.layout() is layout
    chosen = np.array([[1,-1],[-1,2]],np.int32)
    assert observer.block(fake,None,None,4,None,chosen) is scoring
    assert observer.begin(None,None,ids,ids,ids,"BLOSUM62",1e-4,4) is hits
    assert np.array_equal(np.load(tmp_path/"input-0.npz")["pending"],chosen)
    assert np.array_equal(np.load(tmp_path/"output-0.npz")["values"],scoring.evalues)
    assert json.loads((tmp_path/"hits.json").read_text())["score"]==sha(hits[0][2])
    with pytest.raises(FileExistsError):
        observer.layout()


def test_reordered_output_is_not_silently_kept(tmp_path):
    fake = SimpleNamespace(flat_sequences=np.arange(3),lengths=np.array([1,2]))
    data = SimpleNamespace(scores=np.array([3.,2.]),candidate_count=2,target_indices=np.array([0,1]))
    observer = Observer(tmp_path,None,None,lambda *a:data)
    with pytest.raises(ValueError, match="layout"):
        observer.block(fake,None,None,4,None,np.array([[1,0]],np.int32))
