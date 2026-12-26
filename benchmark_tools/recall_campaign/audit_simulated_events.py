"""R176. Trace event retention without changing frozen predictions or scores."""
import argparse
import os
import numpy as np

from common import REC, WORKING, BUILD, digest, timed, labels, read_groups, read, write
from simulation_errors import PANELS
from simulation_report import case_inputs, audit
from orthohmm.accuracy import load_accuracy_checkpoint
from report import table
import root_events


def encode(rows, ids):
    n = len(ids)
    return np.array(sorted(min(ids[a],ids[b])*n + max(ids[a],ids[b]) for a,b in rows), np.int64)


def record(stage):
    control, treatment, package = PANELS[stage]
    for row in read(REC / f"simulation/{stage}/verified.json")["datasets"]:
        prepared = case_inputs(row, stage)
        name, truth, _, owners, _ = prepared
        for arm, label, build in (("control", control, BUILD), ("candidate", treatment, REC/package)):
            directory, = (REC/"results").glob(f"{label}p[0-9]*-{stage}/{name}")
            entry, calls, _ = audit(directory.parent, prepared, "phy", build)
            info = dict(panel=stage, condition=row["condition"], seed=row["seed"],
                        run=label, arm=arm, status=entry["status"])
            if calls is None:
                yield info
                continue
            out = directory / "phy/out"
            names, sp, *_ = load_accuracy_checkpoint(out / WORKING / "high_sensitivity_checkpoint")
            ids = {name:i for i,name in enumerate(names)}
            if set(ids) != set(owners):
                raise ValueError("Unvalidated label")
            cand = labels(read_groups(out/WORKING/"phylogeny_candidate_superfamilies.txt", ids), len(ids))
            g = labels(read_groups(out/"orthohmm_orthogroups.txt", ids, named=True), len(ids))
            result = root_events.audit(out, ids, np.array(sp, np.int32), cand, g,
                                       encode(calls, ids), encode(truth["ortholog_pairs"], ids))
            yield dict(**info, **result)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("stage", choices=PANELS)
    p.add_argument("run")
    args = p.parse_args()
    dest = REC / "results" / args.run
    dest.mkdir()
    clock = {}
    with timed(clock, "trace"):
        table(dest / "events.tsv", list(record(args.stage)))
    write(dest / "verified.json", dict(dataset=args.stage, clock=clock, job=os.environ["SLURM_JOB_ID"],
          source=digest(__file__), audit=digest(root_events.__file__),
          files={"events.tsv":digest(dest / "events.tsv")}))
