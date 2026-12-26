"""R173. Measure the predeclared R170 contrast on the R172 simulations."""
import argparse
import os
from pathlib import Path

import numpy as np
import orthohmm.orthohmm as app
import leidenalg._c_leiden as leiden

from common import HERE, PHY, PIN, REC, SPEED, WORKING, digest, labels, read, read_groups, task_cpus, timed, write
from report import table
from simulate_divergence import evidence, trial
from fresh_verify import projected_groups, checked_projection
import sim_cli
import root_events

ARMS = ("previous_one_margin", "log_excess_1.25_one")
STAGE = "stress"
NO_MARKERS = ("orthohmm.phylogeny.PhylogenyConfigurationError: Cannot infer a species tree: "
              "no multi-species single-copy candidate families passed the occupancy filter.")


def classify_failure(status, log, fallback):
    if status == 1 and [line for line in log.splitlines() if "Error:" in line] == [NO_MARKERS]:
        return dict(status="no_eligible_markers", reason=NO_MARKERS)
    return fallback(status, log)


def project(root, prepared, score):
    _, truth, _, owners, _ = prepared
    out = root / "out"
    names, sp, x, y, s = trial.load_accuracy_checkpoint(out / WORKING / "high_sensitivity_checkpoint")
    ids = {name: i for i, name in enumerate(names)}
    n = len(ids)
    sp = np.array(sp, np.int32)
    if set(owners) != set(ids) or len(np.unique(sp)) != 16:
        raise ValueError("Wrong input universe")
    candidates = labels(read_groups(out / WORKING / "phylogeny_candidate_superfamilies.txt", ids), n)
    groups = projected_groups(root, ids)
    native = trial.native_pairs(out / PHY / "orthohmm_pairwise_orthologs.tsv", ids, sp)
    truth_keys = np.array(sorted(min(ids[a], ids[b])*n + max(ids[a], ids[b])
                                 for a, b in truth["ortholog_pairs"]), np.int64)
    events = root_events.audit(out, ids, sp, candidates, groups, native, truth_keys)
    write(root / "events.json", events)
    a, b = np.divmod(native, n)
    checked_projection(out, ids, sp, groups, native[groups[a] == groups[b]])
    # Recovery only combines intact sources. Their intersection with the
    # final root partition recovers the pre-join roots used by the model.
    _, prior = np.unique(groups.astype(np.int64) * n + candidates, return_inverse=True)
    leaders = trial.rec.evidence.leaders(sp, (x, y, s))
    proposals, total, supported = evidence(root, sp, candidates, prior, native, leaders)
    if not np.all(np.isin(proposals[ARMS[1]], proposals[ARMS[0]])):
        raise ValueError("Unexpected non-nested proposals")
    # Neither arm uses the HMM winner vote, only the event, quartet and rate.
    base = trial.summary(native, truth_keys)
    if any(score[k] != v for k, v in base.items() if k in ("tp", "fp", "fn")):
        raise ValueError("Different score from official simulation scorer")
    values = []
    for tag in ARMS:
        keys = proposals[tag]
        updated = trial.summary(np.sort(np.r_[native, keys]), truth_keys)
        source = np.isin(keys, truth_keys)
        a, b = np.divmod(keys, n)
        table_rows = [dict(first=names[i], second=names[j], correct=int(t))
                      for i, j, t in zip(a, b, source)]
        if table_rows:
            table(root / (tag + ".tsv"), table_rows)
        values.append(dict(experiment=tag, withheld=total, usable=supported,
                           genes=n, **updated, **{"d_"+k: v-base[k] for k, v in updated.items()}))
    return values


def validate():
    build = REC / "frozen01"
    freeze = REC / "frozen01.json"
    lib = read(SPEED / "head35/verify36/transfer.json")["runtimes"]["new"]
    if (Path(app.__file__).resolve().parent != build / "orthohmm"
            or digest(freeze) != PIN["production_candidate"]["freeze_sha256"]
            or read(freeze)["files"] != sim_cli.identity(build)
            or digest(leiden.__file__) != lib["sha256"]):
        raise ValueError("Require frozen R138 and pinned Leiden")
    return build


def run(dest, index, sha):
    if task_cpus() != 4:
        raise ValueError("Require four physical CPUs")
    cores = sim_cli.sim.pin_cores(4)
    build = validate()
    manifest = REC / "simulation/stress/verified.json"
    if digest(manifest) != sha:
        raise ValueError("Input receipt changed")
    data = read(manifest)
    rows = data["datasets"]
    if data["stage"] != STAGE or len(rows) != 20 or len(data["history"]) != 10:
        raise ValueError("Need paired panel")
    dest.mkdir(parents=True)
    write(dest / "inputs.json", dict(job=os.environ["SLURM_JOB_ID"], cpus=cores,
          script=digest(__file__), inference=digest(sim_cli.__file__), build=str(build),
          model=digest(HERE / "relative_divergence.py"), contrast=digest(HERE / "simulate_divergence.py"),
          events=digest(root_events.__file__), manifest=sha, index=index))
    failure = sim_cli.sim.failure
    sim_cli.sim.failure = lambda status, log: classify_failure(status, log, failure)
    clock = {}
    scores, attempts = [], []
    for row in rows[index::4]:
        prepared = sim_cli.case_inputs(row, STAGE)
        folder = dest / prepared[0]
        base = dict(condition=row["condition"], seed=row["seed"])
        with timed(clock, "phy_" + prepared[0]):
            native = sim_cli.run_arm(folder, "phy", prepared, build)
            attempts.append(dict(**base, **native))
            write(folder / "status.json", attempts[-1])
        if native["status"] != "complete":
            continue
        with timed(clock, "contrast_" + prepared[0]):
            scores.extend(dict(**base, **r) for r in project(folder, prepared, native))
    validate()
    table(dest / "attempts.tsv", attempts)
    if scores:
        table(dest / "scores.tsv", scores)
    write(dest / "verified.json", dict(job=os.environ["SLURM_JOB_ID"], stage=STAGE, clock=clock,
          files={p.name: digest(p) for p in dest.iterdir() if p.is_file()}))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("index", type=int, choices=range(4))
    p.add_argument("sha")
    p.add_argument("--run", default="R173b")
    args = p.parse_args()
    run(REC / f"results/{args.run}p{args.index}-stress", args.index, args.sha)
