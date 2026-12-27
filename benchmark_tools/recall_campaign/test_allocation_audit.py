import pytest
import allocation_audit as a


def test_single_status_requires_matching_execution(tmp_path):
    row = dict(JobName="oh-r70ob",State="COMPLETED",ExitCode="0:0",Start="time",
               ReqCPUS="2",ReqMem="4G",ElapsedRaw="7")
    log = tmp_path/"r70ob-107040.log"
    log.write_text("Exit status: 0")
    prior = dict(log_sha256=a.digest(log),exit="0",runs="R070")
    assert a.record(107040,row,log,prior)["allocation_s"]==7
    for update in (dict(JobName="oh-r70qfo"),dict(State="RUNNING"),dict(State="FAILED"),
                   dict(ExitCode="0:9"),dict(Start="None")):
        with pytest.raises(ValueError):
            a.record(107040,{**row,**update},log,prior)
    log.write_text("Exit status: 1")
    with pytest.raises(ValueError):
        a.record(107040,row,log,prior)


def test_explicit_missing_dependencies_are_not_successes():
    row = dict(JobName="oh-r72qfo",State="CANCELLED by user",ExitCode="0:0",
               Start="None",ReqCPUS="1",ReqMem="12G",ElapsedRaw="0")
    rec = a.record(107050,row,None,None)
    assert rec["state"]=="CANCELLED" and not rec["started"] and rec["log_sha256"] is None
    with pytest.raises(ValueError):
        a.record(107051,row,None,None)
    with pytest.raises(ValueError):
        a.record(107050,dict(row,State="COMPLETED",Start="time"),None,None)
