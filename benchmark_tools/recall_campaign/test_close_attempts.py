import pytest

import close_attempts as c
from allocation_audit import expected_dir


def test_isolated_workdirs_are_exact():
    for job, label in ((110170, "R715a"), (110171, "R715a"), (110240, "R722"), (110241, "R722")):
        assert expected_dir(job) == c.REC/f"results/{label}-local/payload/benchmark_tools/recall_campaign"
    assert expected_dir(110172) == c.REC


def test_exact_historic_fields():
    assert c.same(dict(a=None, b=True, c=10), dict(a="NA", b="True", c="10"))
    assert not c.same(dict(a=None, c=10), dict(a="NA", b="True", c="10"))
    with pytest.raises(ValueError):
        c.unique([dict(job=17),dict(job="17")])


def test_guard_withdrawal_did_not_run():
    row = dict(JobName="oh-r962ob4", State="CANCELLED", ExitCode="0:0", Start="None",
               ReqCPUS="32", ReqMem="128G", ElapsedRaw="0")
    actual = c.record(111566,row,None,None)
    assert c.bound(actual,None,111566,{},{},{})==("R962a","not_started",None)
    with pytest.raises(ValueError):
        c.record(111566,dict(row,Start="time"),None,None)


def test_withdrawn_reader_not_started():
    raw = dict(JobName="oh-r922qfo",State="CANCELLED by user",ExitCode="0:0",Start="None",
               ReqCPUS="1",ReqMem="24G",ElapsedRaw="0")
    actual = c.record(111337,raw,None,None)
    assert c.bound(actual,None,111337,{},{},{})==("R922a","not_started",None)
    for fields in (dict(Start="time"),dict(State="FAILED"),dict(ElapsedRaw="7"),dict(JobName="oh-r922bqfo")):
        with pytest.raises(ValueError):
            c.record(111337,dict(raw,**fields),None,None)
    with pytest.raises(ValueError):
        c.bound(actual,"log",111337,{},{},{})


def test_signal_requires_declared_failure(tmp_path,monkeypatch):
    log = tmp_path/"failed.log"
    log.write_text("Command terminated by signal 11\nExit status: 0\n")
    monkeypatch.setattr(c,"HERE",tmp_path)
    c.table(tmp_path/"R851_failure.tsv",[dict(run="R851",job=312,signal=11,printed_status=0,
                                             sha256=c.digest(log))])
    row = dict(state="FAILED",exit_signal="11:0")
    good = dict(id="R851",decision="failed",wall_s="R851_failure")
    def status(**kw):
        c.table(tmp_path/"EXPERIMENTS.tsv",[dict(good,**kw)])
    status()
    assert c.bound(row,log,312,{},{},{})==("R851","signal_11",c.digest(log))
    history = dict(row,log_sha256=c.digest(log))
    assert c.bound(history,log,311,{},{},{311:history})==("R655","historical",c.digest(log))
    for bad in (dict(decision="verified"),dict(wall_s="R851_jobs")):
        status(**bad)
        with pytest.raises(ValueError,match="Missing interrupted"):
            c.bound(row,log,312,{},{},{})


def test_interrupted_is_never_a_success(tmp_path):
    path = tmp_path/"failed.log"
    path.write_text("Command terminated by signal 2\nExit status: 0\n")
    proof = dict(signal="2", printed_status="0", sha256=c.digest(path))
    row = dict(state="FAILED", exit_signal="2:0")
    assert c.interrupted(path, proof, row) == "signal_2"
    for wrong in (dict(proof, signal="1"), dict(proof, printed_status="2"), dict(proof, sha256="")):
        with pytest.raises(ValueError):
            c.interrupted(path, wrong, row)
    for wrong in (dict(row, state="COMPLETED"),dict(row, exit_signal="0:0")):
        with pytest.raises(ValueError):
            c.interrupted(path, proof, wrong)
    path.write_text("Exit status: 0\n")
    with pytest.raises(ValueError):
        c.interrupted(path, dict(proof, sha256=c.digest(path)), row)


def test_separate_wrapper_and_native_failure():
    row = dict(state="FAILED", exit_signal="1:0")
    launches = {12:dict(job="12", run="R708", exit=-11, source="sha")}
    assert c.bound(row, None, 12, {}, launches, {}) == ("R708", "-11", "sha")
    for wrong in (dict(row, state="COMPLETED"),dict(row, exit_signal="11:0")):
        with pytest.raises(ValueError):
            c.bound(wrong, None, 12, {}, launches, {})


def test_status_and_log_binding():
    row = dict(state="COMPLETED", exit_signal="0:0", log_sha256="abc")
    std = {13:dict(runs="R715", exit=0, log_sha256="abc")}
    assert c.bound(row, None, 13, std, {}, {}) == ("R715", "0", "abc")
    for wrong in (dict(row, state="FAILED"),dict(row, exit_signal="1:0"),dict(row, log_sha256="no")):
        with pytest.raises(ValueError):
            c.bound(wrong, None, 13, std, {}, {})
    with pytest.raises(ValueError):
        c.bound(row, None, 14, std, {}, {})
    assert c.bound(row, None, 14, std, {}, {14:row}) == ("R655", "historical", "abc")


def test_preview_does_not_close_unpaired_job(monkeypatch):
    monkeypatch.setattr(c, "rows", lambda _: [])
    monkeypatch.setattr(c, "production", lambda: [])
    monkeypatch.setattr(c, "collect", lambda _: [])
    monkeypatch.setattr(c, "bindings", lambda _: {14:None})
    monkeypatch.setattr(c, "EXTRA", set())
    monkeypatch.setattr(c, "scheduled", lambda ids: [(14,dict(State="COMPLETED"))])
    monkeypatch.setattr(c, "record", lambda *args: dict(job=14, state="COMPLETED"))
    assert c.audit(14, preview=True) == []
    with pytest.raises(ValueError, match="Unclassified"):
        c.audit(14)
