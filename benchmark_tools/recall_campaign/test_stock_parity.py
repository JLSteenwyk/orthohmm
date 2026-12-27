import json
from types import SimpleNamespace

import numpy as np
import pytest

from stock_capture import archive,sha
from stock_parity import changes,load,mode_check,observer,digest,order


def test_pair_identity_and_scoring_are_separate():
    prev = np.array([[4,5,-1,8,9],[1,2,3,4,5]])
    chosen = np.array([[4,7,8,-1,9],[1,2,3,4,5]])
    norm = np.ones(prev.shape)
    values = np.full(prev.shape,.00001)
    new = dict(norm=np.ones(9),values=np.full(9,.00001))
    new["norm"][:3] += 1
    new["values"][3] = .0001
    result = changes(prev,chosen,norm,values,new)
    assert result==dict(tested=9,matching=7,choices=3,score_differences=1,evalue_differences=1,
                        passed=8,shared=6,lost=3,gained=2)
    new["norm"][0] = np.inf
    with pytest.raises(ValueError):
        changes(prev,chosen,norm,values,new)


def test_known_permutation_and_receipt(tmp_path):
    expected = np.array([7,3,8])
    assert order(expected,np.array([3,8,7]),10).tolist()==[1,2,0]
    with pytest.raises(ValueError):
        order(expected,np.array([7,3,3]),10)
    archive(tmp_path,"sample",values=expected)
    assert np.array_equal(load(tmp_path,"sample")["values"],expected)
    (tmp_path/"sample.json").write_text("{}")
    with pytest.raises(ValueError):
        load(tmp_path,"sample")


def test_gene_order_not_proposal_order(tmp_path):
    path = tmp_path/"seq"
    trace = path/"trace"
    trace.mkdir(parents=True)
    (path/"replay.json").write_text(json.dumps(dict(phy=False,worker=digest(observer.EXE))))
    (trace/"taxa.json").write_text("{}")
    model = dict(genes=np.array([0,1]),lengths=np.ones(2,np.int32),ids=np.arange(2),
                 taxa=[0,1],residues={},flat=np.array([11,12],np.uint8),offset=np.arange(2),
                 masks=np.array([[1],[2]],np.uint64),sizes=np.ones(2,np.int64),
                 choice=np.array([[-1,1],[0,-1]]),norm=np.array([[0.,2.],[3.,0.]]),
                 values=np.array([[1.,1e-5],[1e-6,1.]]))
    d = SimpleNamespace(sp=np.arange(2),n=2)
    archive(trace,"requests",species=d.sp,genes=model["genes"][::-1],masks=model["masks"][::-1])
    archive(trace,"layout",taxa=np.array([1,0]),ids=np.array([1,0]),
            lengths=model["lengths"],sizes=model["sizes"])
    (trace/"query.json").write_text(json.dumps(dict(residues=sha(model["flat"][::-1]),
                                                      lengths=sha(model["lengths"]))))
    archive(trace,"input-0",pending=np.array([[-1,1],[0,-1]],np.int32))
    archive(trace,"output-0",values=np.array([1e-6,1e-5]),norm=np.array([3.,2.]))
    archive(trace,"hits",query=np.array([1,0]),target=np.array([0,1]),score=np.array([3.,2.]))
    _,summary = mode_check(tmp_path,"seq",d,model)
    assert summary["shared"]==summary["reordered_queries"]==summary["reordered_rows"]==2
    assert summary["choices"]==summary["evalue_differences"]==summary["score_differences"]==0
