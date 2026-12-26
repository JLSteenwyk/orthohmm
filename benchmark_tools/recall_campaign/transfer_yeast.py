"""R368/R385. Score a fixed eligible prediction on YGOB once, never select here."""
import os
import sys

import numpy as np
import context_replication as context
import track_review as tracks
import rival_yeast as scoring
from common import REC, digest, read, timed, write
from combined_yeast import groups
from panel import rows
from partial_review import source
from report import table

PRIOR = {"R368": "R367-replica", "R385": "R384-transfer"}


def allowed(label, records):
    if label == "R368":
        return (len(records) == 2 and {int(r["taxa"]) for r in records} == {20, 48}
                and all(r["eligible"] == "True" and r["needs_review"] == "False"
                        and int(r["active"]) >= 2 and int(r["pairs"]) >= 4
                        and float(r["minimum"]) >= 0 and int(r["subset_precision_declines"]) == 0
                        for r in records))
    if label != "R385":
        raise ValueError("Unknown experiment")
    expected = {(n, ep) for n in (12, 20) for ep in ("native", "ancestral")}
    return (len(records) == 4 and {(int(r["taxa"]), r["endpoint"]) for r in records} == expected
            and all(r["passed"] == "True" and r["preserves"] == "True"
                    and int(r["attempted"]) == 60 and int(r["pairs"]) >= 4
                    and int(r["tp"]) > 0 for r in records))


def binding(label, reviewed):
    prior = REC / "results" / PRIOR[label]
    receipt = source(prior, reviewed)
    if not allowed(label, list(rows(prior / "gate.tsv"))):
        raise ValueError("Not eligible. No yeast data accessed.")
    if label == "R368":
        policy = context.release()
        predictor = context.study.decision.lock()
    else:
        policy = tracks.cli.lock()
        predictor = policy["rule"]
        if receipt["source"] != digest(tracks.__file__):
            raise ValueError("Changed verifier")
    if receipt["lock"] != policy:
        raise ValueError("Changed selection")
    return dict(parent=reviewed, label=label, policy=policy, predictor=predictor,
                scoring=digest(scoring.__file__), code=digest(__file__))


def project(label, root, dest):
    receipt = scoring.inputs(root)
    if (receipt["dataset"], receipt["mode"]) != ("ygob", "phy"):
        raise ValueError("Wrong arm")
    layout = dest / "replay_input"
    layout.mkdir()
    for key in ("input", "out", "metrics.json"):
        (layout / key).symlink_to(root / key)
    manifest = read(root / "manifest.json")["inputs"]
    write(layout / "command.json", dict(inputs={"input/" + k: v for k, v in manifest.items()},
          source=digest(root / "manifest.json"), receipt=receipt))
    output = dest / "overlay"
    if label == "R368":
        ids, native, base, new, extra, report = context.study.decision.project(layout, output)
    else:
        ids, native, extra, report = tracks.cli.prediction(layout, output)
        with np.load(output / "placements.npz") as result:
            base, new = result["original"], result["final"]
            if not np.array_equal(native, result["native"]) or not np.array_equal(extra, result["extra"]):
                raise ValueError("Pair-set persistence failure")
    if (list(ids.values()) != list(range(len(ids))) or len(new) != len(ids)
            or np.intersect1d(native, extra).size or np.any(np.diff(extra) <= 0)):
        raise ValueError("Incoherent placement")
    candidates = {"recovery": groups(list(ids), base), "challenger": groups(list(ids), new)}
    reference = scoring.yc.groups(root, "phy")
    if set(map(frozenset, reference.values())) != set(map(frozenset, candidates["recovery"].values())):
        raise ValueError("Changed group projection")
    np.savez_compressed(dest / "calls.npz", original=base, final=new, native=native, extra=extra)
    return candidates, dict(**report, old_native=len(native), extra_native=len(extra),
                            receipt=receipt["receipt"], manifest=digest(layout / "command.json"))


def run(label, folder, reviewed):
    proof = binding(label, reviewed)
    dest = REC / "results" / folder
    dest.mkdir()
    clock = {}
    with timed(clock, "policy"):
        candidates, meta = project(label, scoring.ROOT, dest)
        table(dest / "projection.tsv", [meta])
    with timed(clock, "reference"):
        scores = scoring.score(candidates, dest)
    with timed(clock, "uncertainty"):
        measures = list(scoring.contrast(scores))
        keys = {(r["baseline"], r["metric"]) for r in measures}
        if keys != {(b, k) for b in ("control", "recovery") for k in ("precision", "recall", "f1")}:
            raise ValueError("Missing endpoint")
        table(dest / "contrast.tsv", measures)
    if proof != binding(label, reviewed):
        raise ValueError("Method changed")
    write(dest / "verified.json", dict(dataset="ygob", job=os.environ["SLURM_JOB_ID"], clock=clock,
          lock=proof, files={p.name: digest(p) for p in dest.iterdir() if p.is_file()}))


if __name__ == "__main__":
    run(*sys.argv[1:])
