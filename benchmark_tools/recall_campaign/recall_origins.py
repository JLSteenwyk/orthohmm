"""R729. Intersect R005 positive histories with two native Phy readbacks."""
import os
import sys

import numpy as np

import matched_calls as cli
from common import HERE, REC, digest, task_cpus, write
from observed_rescue import original
from report import table
from screen_combine import cache
from validation_register import records


def intersections(units, reference, parts, recovered, comparator):
    """All masks are intersected with positives, never the unlabelled universe."""
    assigned = np.zeros_like(reference)
    for reason, mask in parts:
        if (assigned & mask).any() or (mask & ~reference).any():
            raise ValueError("Overlapping categories or non-positive label")
        assigned |= mask
        # Index 0 = missed by both, 1 = OrthoFinder only, 2 = OrthoHMM2 only.
        state = recovered[mask].astype(int) * 2 + comparator[mask]
        counts = np.bincount(4 * units[mask] + state)
        for i in np.unique(units[mask]):
            n = np.pad(counts[4*i:4*i+4], (0,max(0,4*(i+1)-len(counts))))
            yield dict(index=int(i), reason=reason, both=int(n[3]), oh_only=int(n[2]),
                       of_only=int(n[1]), neither=int(n[0]))
    if not np.array_equal(reference, assigned):
        raise ValueError("Incomplete history")


def checked(ref, key, arm, source, outcome):
    record, = records("R668_scores", endpoint=ref.name, configuration=key, arm=arm)
    if (outcome.ref is not ref or source != record["source"] or
            any(outcome.summary[k]!=int(record[k]) for k in ("tp","fp","fn"))):
        raise ValueError("Different products or label counts")
    cli.matched(ref.name, outcome.score, tuple(float(record[k]) for k in cli.PRF))


def run(label):
    if task_cpus()!=1:
        raise ValueError("One scorer only")
    _, ds = label.split("-")
    dest = REC/"results"/label
    dest.mkdir()
    trace, = records("TRACE_inventory", experiment="R005", dataset=ds)
    if digest(REC/"results"/("R005-"+ds)/trace["receipt"]) != trace["sha256"]:
        raise ValueError("Different support evidence")
    d = cli.Dataset(ds)
    (item,path), = ((v,p) for v,p in cli.arms(ds) if v["configuration"]=="OrthoFinder-Phy")
    peer,_ = cli.predictions(d,item,path)
    ours = {(e,a):(v,h) for a,e,v,h in cli.ours(d,"OrthoHMM2-Phy")}
    output = []
    for r in d.refs:
        for a in ("control","recovery"):
            state,stamp = ours[r.name,a]
            checked(r,"OrthoHMM2-Phy",a,stamp,state)
        checked(r,"OrthoFinder-Phy","external",item["sha256"],peer[r.name])
        before = ours[r.name,"control"][0]
        after = ours[r.name,"recovery"][0]
        ev = cache(d,"R005",r.name)
        if (not np.array_equal(before.pred,ev["final"]) or
                any(not np.array_equal(getattr(r,k),ev[k]) for k in ("positive","x","y","fi"))):
            raise ValueError("Unmatched reference positions or calls")
        units = np.zeros_like(r.fi) if r.name=="VGNC" else r.fi
        parts = [("control_hit",before.tp), *original(ev,r)]
        records_ = list(intersections(units,r.positive,parts,after.tp,peer[r.name].tp))
        output.extend(dict(endpoint=r.name,**v) for v in records_)
    target = dest/"labels.tsv"
    table(target,output)
    write(dest/"verified.json",dict(dataset=ds,job=os.environ["SLURM_JOB_ID"],driver=digest(__file__),
          reader=digest(cli.__file__),trace=trace["sha256"],peer=item["sha256"],
          scores=digest(HERE/"R668_scores.tsv"),files={target.name:digest(target)}))


if __name__ == "__main__":
    run(sys.argv[1])
