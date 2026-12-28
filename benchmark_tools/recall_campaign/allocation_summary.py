"""R918. Count each archived allocation once, including nonexecuting jobs.

This is a check of exported evidence, not a query to the scheduler.
A zero exit status alone does not confer scientific eligibility.
"""
from collections import Counter
import re

from common import HERE
from report import table
from validation_register import records


FIELDS = ("job", "task", "state", "exit_signal", "started", "requested_cpus",
          "requested_ram", "allocation_s", "R647_runs", "log_sha256")
STATES = ("COMPLETED", "FAILED", "CANCELLED", "TIMEOUT")
WITHDRAWALS = {"111337": ("r922qfo","R922a","1","24G"),
               "111566": ("r962ob4","R962a","32","128G")}


def unique(rows):
    data = {}
    for r in rows:
        job = r["job"]
        if not job.isdigit() or job in data:
            raise ValueError("Invalid or duplicate allocation ID")
        data[job] = r
    return data


def check(r, old=False, withdrawal=False):
    ok = r["state"] == "COMPLETED"
    started = r["started"] == "True"
    if (r["state"] not in STATES or r["started"] not in ("True", "False")
            or not re.fullmatch(r"\d+:\d+", r["exit_signal"])
            or not re.fullmatch(r"r\d+\w*", r["task"])
            or ok and r["exit_signal"] != "0:0"
            or not started and r["state"] != "CANCELLED"
            or int(r["requested_cpus"]) <= 0 or int(r["allocation_s"]) < 0
            or not (re.fullmatch("[a-f0-9]{64}", r["log_sha256"])
                    or (old or withdrawal) and not ok and r["log_sha256"] == "NA")):
        raise ValueError(("Invalid scheduler record", r["job"]))


def reconcile(initial, commands, extension, launches, signals):
    earlier, logged, late = map(unique, (initial, commands, extension))
    special, interrupted = map(unique, (launches, signals))
    if (not logged.keys() <= earlier.keys() or late.keys() & logged.keys()
            or special.keys() & interrupted.keys()
            or not (special.keys() | interrupted.keys()) <= late.keys()):
        raise ValueError("Unexpected source overlap or omission")
    for j, row in earlier.items():
        check(row, old=True)
        if j in logged:
            v = logged[j]
            if (row["R647_runs"] != v["runs"] or row["log_sha256"] != v["log_sha256"]
                    or row["exit_signal"] != v["exit"]+":0"
                    or (row["state"] == "COMPLETED") != (v["exit"] == "0")):
                raise ValueError(("Original command conflict", j))
        elif row["R647_runs"] != "NA":
            raise ValueError("Missing original command")
    for j, r in late.items():
        withdrawn = j in WITHDRAWALS
        check(r,withdrawal=withdrawn)
        if (r["R647_runs"] != "NA" or (j in earlier and
                any(earlier[j][k] != r[k] for k in FIELDS))):
            raise ValueError(("Changed prior allocation", j))
        if withdrawn:
            observed = tuple(r[k] for k in ("task","runs","state","started","command","exit_signal",
                                           "allocation_s","requested_cpus","requested_ram","log_sha256","source"))
            task,run,cores,ram = WITHDRAWALS[j]
            if (j in earlier or j in special or j in interrupted or observed!=(
                    task,run,"CANCELLED","False","not_started","0:0","0",cores,ram,"NA","NA")):
                raise ValueError("Incorrect withdrawal")
            continue
        zero = r["command"] == "0"
        if (r["state"] != ("COMPLETED" if zero else "FAILED") or not r["runs"]
                or not re.fullmatch("[a-f0-9]{64}", r["source"])):
            raise ValueError("Command not classified")
        if j in special:
            v = special[j]
            # A failed monitored command can be signalled while the monitor itself exits 1.
            if ((r["runs"], r["command"], r["source"]) != (v["run"], v["exit"], v["source"])
                    or r["exit_signal"] != ("0:0" if zero else "1:0")):
                raise ValueError(("CLI receipt conflict", j))
        elif j in interrupted:
            v = interrupted[j]
            if (r["runs"] != v["run"] or v["signal"] == "0"
                    or r["command"] != "signal_"+v["signal"]
                    or r["exit_signal"] != v["signal"]+":0"
                    or r["source"] != v["sha256"] or r["log_sha256"] != v["sha256"]):
                raise ValueError(("Interrupted job conflict", j))
        elif (not r["command"].isdigit() or r["exit_signal"] != r["command"]+":0"
              or r["source"] != r["log_sha256"]):
            raise ValueError(("Unmatched command or log", j))

    counts = Counter()
    jobs = {**earlier, **late}
    for j, r in jobs.items():
        state = r["state"]
        counts[state, "allocations"] += 1
        counts[state, "prior"] += j in earlier
        counts[state, "new"] += j not in earlier
        counts[state, "rebound"] += j in earlier and j in late
        counts[state, "started"] += r["started"] == "True"
        counts[state, "archived_log"] += r["log_sha256"] != "NA"
        counts[state, "monitored_cli"] += j in special
        counts[state, "interrupted_harness"] += j in interrupted
        counts[state, "commands"] += j in logged or (j in late and late[j]["command"]!="not_started")
    fields = ("allocations", "prior", "new", "rebound", "started", "archived_log",
              "monitored_cli", "interrupted_harness", "commands")
    result = [dict(state=s, **{k:counts[s, k] for k in fields}) for s in STATES]
    result.append(dict(state="total", **{k:sum(r[k] for r in result) for k in fields}))
    if (result[-1]["allocations"] != len(jobs) or result[-1]["prior"] != len(earlier)
            or result[-1]["new"]+result[-1]["rebound"] != len(late)):
        raise ValueError("Allocation total mismatch")
    return result


def run():
    launches = []
    guard, = records("R962_launch")
    if guard["run"]!="R962-ob4" or guard["commands"]!="2" or guard["dataset"]!="ob4":
        raise ValueError("One guard allocation, two CLIs")
    launches.append(dict(job=guard["job"], run=guard["run"], exit="0", source=guard["receipt"]))
    for code, n in (("R542", 8), ("R615", 9), ("R1009", 16)):
        group = records(code+"_records")
        if len(group) != n or len({r["run"] for r in group}) != n or len(unique(group))!=n:
            raise ValueError("Need all original launches")
        for r in group:
            launches.append(dict(job=r["job"], run=r["run"], exit="0", source=r["receipt"]))
    for name, col in (("R708", "signal"), ("R767", "status")):
        x, = records(name+"_checks")
        code = ("-" if col == "signal" else "")+x[col]
        launches.append(dict(job=x["failed_job"], run=name, exit=code, source=x["cost"]))
    signals = records("R851_failure")+records("R768c_failure")
    earlier, commands = records("R655_attempts"), records("R647_status")
    if len(earlier) != 1863 or len(commands) != 1596 or len(signals) != 2:
        raise ValueError("Changed historical scope")
    late = records("R917_extension")
    if not WITHDRAWALS.keys() <= unique(late).keys():
        raise ValueError("Missing withdrawal")
    result = reconcile(earlier, commands, late, launches, signals)
    table(HERE/"R918_dispositions.tsv", result)


if __name__ == "__main__":
    run()
