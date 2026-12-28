"""R970. Repeat the targeted R896 T/RT trials with one additional crossed factor."""
from itertools import product
import os
import sys
from unittest.mock import patch

from common import HERE, digest, read, task_cpus, write
from report import table
from validation_register import records
import tree_order as test


runs = test.runs
tie = test.tie
WORKER = HERE/"tree_order_worker.py"
CODES = {"control":"T", "recovery":"RT"}


def checked(run):
    folder = runs.BASE/(run+"-all")
    row, = records(run+"_jobs")
    result = read(folder/"verified.json")
    if (digest(folder/"verified.json") != row["sha256"] or result["job"] != row["job"]
            or any(digest(folder/k) != v for k, v in result["files"].items())):
        raise ValueError("Unverified job")
    return result, row["sha256"]


def signature():
    return test.canonical([tie.signature(), *(digest(p) for p in
              (WORKER, __file__, test.__file__, test.LOCK, HERE/"R969_grid.tsv", HERE/"R969_cases.tsv",
               HERE/"R969_plans.tsv", HERE/"R969_jobs.tsv", HERE/"R897_artifacts.tsv"))])


def inputs():
    meta, stamp = checked("R969")
    if (meta["script"] != digest(test.__file__) or meta["plan"] != digest(test.LOCK)
            or meta["original"] != tie.signature() or meta["shams"] != digest(HERE/"R897_artifacts.tsv")):
        raise ValueError("Changed R969 design")
    orders = read(runs.BASE/"R969-all"/"orders.json")
    asked = {r["case"] for r in records("R969_cases") if r["discordant"] == "1"}
    if set(orders) != asked or len(asked) != 3:
        raise ValueError("Changed case scope")
    entries = {(runs.rep.identity(r), r["kind"]):r for p in range(10) for r in runs.panel(p)
               if runs.rep.identity(r) in asked and r["kind"] in test.KINDS}
    if set(entries) != set(product(asked, test.KINDS)):
        raise ValueError("Both label orders required")
    return entries, orders, stamp


def program(source, child, n, mode, arm):
    args = tie.program(source, child, n, mode, arm)
    return [*args[:2], str(WORKER), *args[3:]]


def run(label, expected):
    from fresh_cli import timing
    if task_cpus() != 4 or signature() != expected:
        raise ValueError("Unexpected runtime or driver")
    entries, orders, stamp = inputs()
    folder = runs.BASE/label
    folder.mkdir()
    setup = runs.stock.environment(folder)
    cores = list(timing.pin_cores(4))
    output = []
    for (case, kind), row in sorted(entries.items()):
        source, _, _ = runs.rep.audit(row, runs.BASE, runs.INPUTS)
        original = runs.rep.load(runs.rep.source(row, runs.BASE))
        mapping = runs.rep.mapping(original, "genes")["genes"]
        for arm, code in CODES.items():
            child = runs.path(folder, row, "phy", arm)
            child.mkdir(parents=True)
            write(child/"ties.json", tie.plan(mapping, kind, "phy", arm, code))
            write(child/"orders.json", orders[case][arm][kind])
            with patch.object(runs.src, "command", program):
                trial = runs.run_one(folder, row, source, "phy", arm, setup, cores)
            if trial["status"] != "complete" or runs.rep.footprint(source) != row["observed"]:
                raise ValueError("Incomplete or changed input")
            output.append(dict(**trial, switch=code, plan=digest(child/"ties.json"),
                               contrast=digest(child/"contrast.json"), orders=digest(child/"orders.json"),
                               applied=digest(child/"applied.json")))
        table(folder/"attempts.tsv", output)
    if signature() != expected or len(output) != 12:
        raise ValueError("Changed signature or coverage")
    write(folder/"verified.json", dict(dataset="all", job=os.environ["SLURM_JOB_ID"], driver=expected,
          design=stamp, installation=digest(runs.stock.APP/"verified.json"),
          files={"attempts.tsv":digest(folder/"attempts.tsv")}))


if __name__ == "__main__":
    run(*sys.argv[1:])
