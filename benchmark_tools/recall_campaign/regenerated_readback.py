"""R716: compare native text readbacks with the freshly regenerated R715 histories."""
from collections import Counter
import csv
import json
import os
import sys

import simulate_check as sim
from reserve_panel import REC, digest, read
import synthetic_pairs as pairs


def check_spectrum(observed, expected):
    keys = {f"true_{i:03b}" for i in range(8)} | {f"false_{i:03b}" for i in range(1, 8)}
    if set(observed) - keys or any(observed.get(k, 0) != int(expected[k]) for k in keys):
        raise ValueError("Inconsistent joint error spectrum")


def predictions(case, phase, mode, ref):
    name = f"{case['condition']}_{case['seed']}"
    for arm, run in zip(pairs.ARMS, (*pairs.RUNS[phase], "R653"), strict=True):
        row = pairs.lookup(run + "_scores", case["seed"], case["condition"], mode)
        if arm == "orthofinder":
            out = REC / "results" / row["batch"] / name / "out"
        else:
            directory, = [p for p in (REC / "results").glob(run + "p*-" + phase) if (p / name).is_dir()]
            out = directory / name / mode / "out"
        groups, calls, stamp = pairs.infer(out, ref[0], arm, mode)
        score = pairs.score(calls, groups, ref)
        if stamp != row.get("output_sha256") or score["calls"] != row.get("calls", score["calls"]):
            raise ValueError(("Changed outputs", name, mode, arm))
        for key, value in score.items():
            if key != "calls" and abs(float(row[key]) - value) > 1e-12:
                raise ValueError((name, mode, arm, key, row[key], value))
        yield dict(phase=phase, seed=case["seed"], condition=case["condition"],
                   mode=mode, arm=arm, **score), calls


def readback(phase):
    folder = REC / "results" / ("R715-" + phase)
    proof = read(folder / "verified.json")
    if (proof["dataset"] != phase or proof["files"]["cases.tsv"] != digest(folder / "cases.tsv") or
            proof["targets"] != digest(sim.HERE / "R714_cases.tsv")):
        raise ValueError("Invalid regeneration")
    output = []
    for case in sim.verify(folder, phase):
        ref = pairs.labels(folder, case)
        for mode in ("seq", "phy"):
            runs = list(predictions(case, phase, mode, ref))
            universe = set(ref[1]).union(*(calls for _, calls in runs))
            spectra = Counter(("true_" if p in ref[1] else "false_") +
                              "".join(str(int(p in calls)) for _, calls in runs) for p in universe)
            expected = pairs.lookup("R653_overlap", case["seed"], case["condition"], mode)
            check_spectrum(spectra, expected)
            output.extend(entry for entry, _ in runs)
    return output


def run(name):
    dest = REC / "results" / name
    dest.mkdir()
    rows = [row for phase in pairs.RUNS for row in readback(phase)]
    if len(rows) != 480:
        raise ValueError("Incomplete readback")
    path = dest / "counts.tsv"
    with path.open("x", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    with (dest / "verified.json").open("x") as f:
        json.dump(dict(dataset="all", job=os.environ["SLURM_JOB_ID"], files={path.name: digest(path)},
                       sources={m.__name__: digest(m.__file__) for m in (pairs, sim, sys.modules[__name__])}),
                  f, sort_keys=True, indent=2)
    print("Verified", len(rows), "inferences")


if __name__ == "__main__":
    run(sys.argv[1])
