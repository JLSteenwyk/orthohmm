import pytest
from tree_qa import resources


def test_gnu_time_and_failure_detection():
    log="""User time (seconds): 3.15
System time (seconds): 1.38
Elapsed (wall clock) time (h:mm:ss or m:ss): 1:00:01.3
Maximum resident set size (kbytes): 196
Average resident set size (kbytes): 0
Exit status: 2
"""
    result=resources(log)
    assert result==dict(status=2,job_wall_s=3601.3,job_cpu_s=4.53,job_max_process_kib=196)
    with pytest.raises(ValueError):
        resources(log+log)
    with pytest.raises(ValueError):
        resources("")
