"""R919. Taxon incidence of the labels used in the original five scores."""
from collections import Counter
import os
import sys

import numpy as np

import matched_calls as cli
from common import HERE, REC, digest, task_cpus, write
from recall_origins import checked
from report import table
from taxon_sensitivity import ARMS


def grid(ref, outcomes):
    if set(outcomes) != set(ARMS) or any(o.ref is not ref for o in outcomes.values()):
        raise ValueError("Inconsistent comparison universe")
    ob = ref.name == "OrthoBench"

    def key(a, b, family):
        if min(a, b) < 0:
            raise ValueError("Unmapped scored label")
        x, y = int(ref.sp[a]), int(ref.sp[b])
        return (int(family) if ob or ref.macro else 0, min(x, y), max(x, y))

    def indexed(i):
        return key(ref.x[i], ref.y[i], ref.fi[i])

    def negative(fp):
        if ref.macro:
            return indexed(fp)
        if ob:
            return key(fp[1], fp[2], fp[0])
        return key(*fp, 0)

    columns = {"positive": Counter(indexed(i) for i in np.flatnonzero(ref.positive))}
    for label, o in outcomes.items():
        columns[label+"_tp"] = Counter(indexed(i) for i in np.flatnonzero(o.tp))
        columns[label+"_fp"] = Counter(map(negative, o.fp))
    for h in sorted(set().union(*columns.values())):
        i, x, y = h
        yield dict(endpoint=ref.name, unit=i, x=x, y=y, divisor=len(ref.groups[i])-1 if ob else 1,
                   **{name: cells[h] for name, cells in columns.items()})


def run(label):
    if task_cpus() != 1:
        raise ValueError("One scorer only")
    _, ds = label.split("-")
    target = REC/"results"/label
    target.mkdir()
    d = cli.Dataset(ds)
    series = {}
    for mode in cli.OUR:
        for arm, ep, result, source in cli.ours(d, mode):
            checked(result.ref, mode, arm, source, result)
            series[ep, mode, arm] = result
    (product, path), = ((v, p) for v, p in cli.arms(ds) if v["configuration"] == "OrthoFinder-Phy")
    peer, _ = cli.predictions(d, product, path)
    labels = []
    for ref in d.refs:
        e = ref.name
        checked(ref, "OrthoFinder-Phy", "external", product["sha256"], peer[e])
        series[e, "OrthoFinder-Phy", "external"] = peer[e]
        labels.extend(grid(ref, {tag: series.pop((e, *v)) for tag, v in ARMS.items()}))
    if series:
        raise ValueError("Unused results")
    out = target/"counts.tsv"
    table(out, labels)
    write(target/"verified.json", dict(dataset=ds, job=os.environ["SLURM_JOB_ID"], code=digest(__file__),
          parser=digest(cli.__file__), scores=digest(HERE/"R668_scores.tsv"), files={out.name: digest(out)}))


if __name__ == "__main__":
    run(sys.argv[1])
