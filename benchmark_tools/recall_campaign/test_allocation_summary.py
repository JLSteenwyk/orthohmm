import pytest

import allocation_summary as a


def entry(job, status="COMPLETED", **fields):
    row = dict(job=str(job), task="r1ob", started="True", requested_cpus="32",
               allocation_s="100", requested_ram="128G", R647_runs="NA",
               state=status, exit_signal="0:0", log_sha256="a"*64)
    return {**row, **fields}


def test_one_allocation_may_have_two_bindings():
    old = entry(10)
    cancelled = entry(11, "CANCELLED", started="False", log_sha256="NA")
    overlap = dict(old, runs="R541A", command="0", source="b"*64)
    launch = dict(run="R541A", job="10", exit="0", source="b"*64)
    table = a.reconcile([old, cancelled], [], [overlap], [launch], [])
    assert table[-1]["allocations"] == 2
    assert table[-1]["new"] == 0 and table[-1]["rebound"] == 1
    assert table[-1]["started"] == table[0]["monitored_cli"] == 1
    for bad in (dict(overlap, allocation_s="99"), dict(overlap, source="c"*64)):
        with pytest.raises(ValueError):
            a.reconcile([old], [], [bad], [launch], [])
    with pytest.raises(ValueError):
        a.reconcile([old, old], [], [overlap], [launch], [])


def test_exit_and_signal_are_not_exchangeable():
    child = entry(12, "FAILED", runs="R708", command="-11", exit_signal="1:0", source="b"*64)
    launch = dict(run="R708", job="12", exit="-11", source="b"*64)
    harness = entry(13, "FAILED", runs="R851", command="signal_11",
                    exit_signal="11:0", source="a"*64)
    signal = dict(job="13", run="R851", signal="11", printed_status="0", sha256="a"*64)
    checked = a.reconcile([], [], [child, harness], [launch], [signal])
    assert checked[1]["allocations"] == 2 and not checked[0]["allocations"]
    with pytest.raises(ValueError):
        a.reconcile([], [], [child, harness], [launch], [])
    with pytest.raises(ValueError):
        a.reconcile([], [], [child, dict(harness, command="0")], [launch], [signal])


@pytest.mark.parametrize("job,task,run,cpu,ram",[(111337,"r922qfo","R922a","1","24G"),
                                               (111566,"r962ob4","R962a","32","128G")])
def test_late_cancellation_is_not_a_command(job,task,run,cpu,ram):
    row = entry(job,"CANCELLED",task=task,runs=run,command="not_started",started="False",
                requested_cpus=cpu,requested_ram=ram,allocation_s="0",source="NA",log_sha256="NA")
    out = a.reconcile([],[],[row],[],[])[-1]
    assert out["allocations"]==1 and not out["commands"] and not out["started"]
    for key,value in (("started","True"),("command","0"),("task","r922bqfo"),("job","111338"),
                      ("state","COMPLETED"),("log_sha256","c"*64),("requested_ram","1G")):
        with pytest.raises(ValueError):
            a.reconcile([],[],[{**row,key:value}],[],[])


def test_historical_logs_and_exits_match():
    row = entry(14, R647_runs="R008")
    initial = dict(job="14", runs="R008", log_sha256=row["log_sha256"], exit="0")
    assert a.reconcile([row], [initial], [], [], [])[-1]["commands"] == 1
    with pytest.raises(ValueError):
        a.reconcile([row], [], [], [], [])
    with pytest.raises(ValueError):
        a.reconcile([row], [dict(initial, exit="1")], [], [], [])
    regular = entry(15, runs="R800", command="0", source="a"*64)
    with pytest.raises(ValueError):
        a.reconcile([row], [initial], [dict(regular, log_sha256="b"*64)], [], [])
