import numpy as np
import pytest

from common import write
import screen_report as report
import tree_blocks as b


def test_disjoint_chunks():
    for size in (16,39,1213):
        v=[b.indices(s,size) for s in range(16)]
        assert [a.tolist() for a in v[:8]]==[[i] for i in range(8)]
        np.testing.assert_array_equal(np.sort(np.concatenate(v)),np.arange(size))
    with pytest.raises(ValueError):
        b.indices(16,345)


def test_representation_guards():
    g=np.array([0,0,2,2])
    sp=np.array([1,2,2,1])
    np.testing.assert_array_equal(b.check_keys(np.array([11,1]),g,sp),[1,11])
    for bad in ([1,1],[0],[4],[3],[2],[-1],[18]):
        with pytest.raises(ValueError):
            b.check_keys(np.array(bad),g,sp)
    with pytest.raises(ValueError):
        b.check_keys(np.array([11]),g,np.zeros_like(sp))


def test_time_log_rejects_signal_even_if_zero(monkeypatch,tmp_path):
    monkeypatch.setattr(report,"REC",tmp_path)
    (tmp_path/"logs").mkdir()
    file=tmp_path/"logs/fake-2.log"
    proof=tmp_path/"verified.json"
    write(proof,dict(job=2))
    timing="""Elapsed example: 1:45.13
User time (seconds): 6.0
System time (seconds): 2.5
Maximum resident set size (kbytes): 125
Exit status: 0
"""
    file.write_text(timing)
    assert report.cost(proof)["job_cpu_s"]==8.5
    for bad in ("Command terminated by signal 11\n"+timing,timing.replace("status: 0","status: 1"),timing*2):
        file.write_text(bad)
        with pytest.raises(ValueError):
            report.cost(proof)
