"""Join the immutable R647/R655 snapshots to subsequent command and allocation records."""
import argparse
from collections import Counter
import re

from allocation_audit import EXTRA, EXTRACTS, WITHDRAWN, bindings, record, scheduled
from common import HERE, REC, digest, read
import direct_receipts
from panel import rows
from report import table
from status_audit import collect, outcome


def unique(data):
    out = {}
    for row in data:
        job = int(row["job"])
        if job in out:
            raise ValueError(("Repeated attempt", job))
        out[job] = row
    return out


def same(a, b):
    return {k: str(v) if v is not None else "NA" for k, v in a.items()} == b


def interrupted(path, proof, actual):
    raw = path.read_text(errors="replace")
    signals = re.findall(r"Command terminated by signal (\d+)", raw)
    printed = re.findall(r"Exit status: (\d+)", raw)
    if (digest(path) != proof["sha256"] or signals != [proof["signal"]] or
            printed != [proof["printed_status"]] or proof["signal"] == "0" or
            actual["state"] != "FAILED" or actual["exit_signal"] != proof["signal"] + ":0"):
        raise ValueError("Unmatched interrupted process")
    return "signal_" + proof["signal"]


def production():
    plan = HERE/"R1009_plan.tsv"
    sha = digest(plan)
    for row in rows(plan):
        folder = REC/"production"/row["run"]
        if (folder/"direct.json").is_file():
            yield direct_receipts.small_run(folder,row,sha)
    if (REC/"results/R962-ob4/verified.json").is_file():
        launch,_ = direct_receipts.guard()
        yield dict(run=launch["run"],job=launch["job"],exit=0,source=launch["receipt"])
    for name in ("R540_plan", "R614_plan"):
        for r in rows(HERE/f"{name}.tsv"):
            folder = REC/"production"/r["run"]
            ticket = folder/"verified.json"
            if not ticket.exists():
                continue
            proof = read(ticket)
            manifest = read(folder/"manifest.json")
            if (manifest["job"] != proof["job"] or read(folder/"resources.json")["exit"] != 0 or
                    any(manifest[key] != r[key] or proof[key] != r[key] for key in ("dataset", "mode")) or
                    manifest["freeze_sha"] != r["freeze"] or manifest["runner"] != r["runner"] or
                    not {"resources.json", "manifest.json", "native.log", "validation.json"} <= proof["files"].keys() or
                    any(digest(folder/f) != h for f, h in proof["files"].items())):
                raise ValueError(("Invalid end-to-end launch", r["run"]))
            yield dict(run=r["run"], job=proof["job"], exit=0, source=digest(ticket))
    for name in ("R708", "R767"):
        r, = rows(HERE/f"{name}_checks.tsv")
        job = r["failed_job"]
        folder = REC/f"production/failed_{job}_R541C-qfo-seq"
        code = -int(r["signal"]) if "signal" in r else int(r["status"])
        if (not code or read(folder/"resources.json")["exit"] != code or
                read(folder/"manifest.json")["job"] != job or (folder/"verified.json").exists() or
                any(digest(folder/f) != r[k] for f,k in (("resources.json", "cost"),
                     ("manifest.json", "manifest"), ("samples.jsonl", "samples"), ("native.log", "log")))):
            raise ValueError(("Unmatched failed launch", job))
        yield dict(run=name, job=job, exit=code, source=r["cost"])


def bound(actual, log, job, standard, launches, previous):
    if job in WITHDRAWN:
        task,run = WITHDRAWN[job]
        trial, = (r for r in rows(HERE/"EXPERIMENTS.tsv") if r["id"]==run)
        if (log or actual["started"] or actual["task"]!=task or actual["state"]!="CANCELLED"
                or actual["exit_signal"]!="0:0" or actual["allocation_s"] or actual["log_sha256"]
                or job in standard or job in launches or job in previous
                or trial["decision"]!="cancelled" or str(job) not in trial["configuration"].split()):
            raise ValueError(("Invalid withdrawal",job))
        return run, "not_started", None
    if job in standard:
        proof = standard[job]
        if (actual["log_sha256"] != proof["log_sha256"] or
                actual["exit_signal"] != str(proof["exit"]) + ":0" or
                (actual["state"] == "COMPLETED") != (proof["exit"] == 0)):
            raise ValueError(("Scheduler/command conflict", job))
        return proof["runs"], str(proof["exit"]), proof["log_sha256"]
    if job in launches:
        proof = launches[job]
        # The child can exit by signal while its monitor raises an exception.
        if ((actual["state"], actual["exit_signal"]) !=
                (("FAILED", "1:0") if proof["exit"] else ("COMPLETED", "0:0"))):
            raise ValueError(("Scheduler/monitor conflict", job))
        return proof["run"], str(proof["exit"]), proof["source"]
    # The original ledger already binds every field for its interrupted jobs.
    if (job not in previous and actual.get("state")=="FAILED" and log
            and "Command terminated by signal" in log.read_text(errors="replace")):
        proof, = (r for path in HERE.glob("R*_failure.tsv") for r in rows(path)
                  if r.get("job")==str(job) and "signal" in r)
        run = proof["run"]
        trial, = (r for r in rows(HERE/"EXPERIMENTS.tsv") if r["id"]==run)
        if not trial["decision"].startswith("failed") or trial["wall_s"]!=run+"_failure":
            raise ValueError("Missing interrupted harness")
        return run, interrupted(log, proof, actual), proof["sha256"]
    if job == 109557:
        if (outcome(log.read_text()) != 1 or actual["state"] != "FAILED" or
                actual["exit_signal"] != "1:0"):
            raise ValueError("Changed R657 probe")
        return "R657", "1", digest(log)
    if job in previous:
        return "R655", "historical", previous[job]["log_sha256"]
    raise ValueError(("Unclassified attempt", job))


def audit(last, preview=False):
    logs = bindings(last)
    previous = unique(rows(HERE/"R655_attempts.tsv"))
    first = unique(rows(HERE/"R647_status.tsv"))
    standard = unique(collect(last))
    launches = unique(production())
    ids = set(logs) | EXTRA | {j for j in WITHDRAWN if j<=last}
    if (not previous.keys() <= ids or not launches.keys() <= ids or
            not standard.keys() <= ids or standard.keys() & launches.keys() or
            not first.keys() <= standard.keys() or
            any(not same(standard[j], r) for j, r in first.items())):
        raise ValueError("Missing or altered command records")
    extension, states, skipped = [], Counter(), Counter()
    for job, row in scheduled(sorted(ids)):
        if preview and job not in previous and job not in launches and job not in standard:
            if row["State"] in ("RUNNING", "PENDING", "COMPLETING"):
                skipped["in flight"] += 1
                continue
            if row["State"] == "COMPLETED":
                skipped["awaiting collection"] += 1
                continue
        actual = record(job, row, logs.get(job), first.get(job))
        if job in previous and not same(actual, previous[job]):
            raise ValueError(("R655 history changed", job))
        runs, status, source = bound(actual, logs.get(job), job, standard, launches, previous)
        states[actual["state"]] += 1
        if job not in previous or runs != "R655" and job not in first:
            extension.append(dict(**actual, runs=runs, command=status, source=source,
                                  working_tree=EXTRACTS.get(job, "archive")))
    if sum(states.values()) + sum(skipped.values()) != len(ids):
        raise ValueError("Lost allocation")
    print("allocations", dict(states), "deferred", dict(skipped), "R647", len(first),
          "R655", len(previous), "commands", len(standard), "production", len(launches))
    return sorted(extension, key=lambda r:r["job"])


def run(label, last):
    table(HERE/f"{label}_extension.tsv", audit(last))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("last", type=int)
    p.add_argument("--label", help="Strict closure and export; omit for interim counts only")
    args = p.parse_args()
    if args.label:
        run(args.label, args.last)
    else:
        audit(args.last, preview=True)
