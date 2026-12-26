"""R461. Conditional one-shot R457 YGOB pillar evaluation, no selection."""
import os
import sys

import numpy as np
import lineage_transfer as selected
import lineage_real as empirical
import lineage_review as audit
import rival_yeast as scoring
from combined_yeast import groups
from common import HERE,REC,digest,read,timed,write
from panel import rows
from partial_review import source
from report import table


def eligible(records,taxa):
    return (len(records)==len(taxa) and {int(r["taxa"]) for r in records}==set(taxa) and
            all(r["qualified"]=="True" and r["eligible"]=="True" and int(r["pairs"])>=4 and
                int(r["active"])>=2 and r["needs_review"]=="False" and float(r["minimum"])>=0
                for r in records))


def binding():
    proof = selected.lock()
    parents = {}
    for label,sizes in [("R459",selected.prev.SIZES),("R463",selected.controls.design.SEEDS)]:
        folder = REC/f"results/{label}-transfer"
        row, = rows(HERE/(label+"_jobs.tsv"))
        receipt = source(folder,row["sha256"])
        if (receipt["code"]!=digest(audit.__file__) or receipt["choice"]!=proof or
                not eligible(list(rows(folder/"gates.tsv")),sizes)):
            raise ValueError("Prior transfer gates failed; no yeast projection")
        parents[label] = row["sha256"]
    prior = {}
    for r in rows(HERE/"R460_jobs.tsv"):
        name = r["dataset"]
        path = REC/f"results/R460-{name}"
        receipt = source(path,r["sha256"])
        if receipt["code"]!=digest(empirical.__file__) or receipt["choice"]!=proof:
            raise ValueError("Changed empirical screen")
        prior[name] = r["sha256"]
    if set(prior)!={"ob","three","qfo"}:
        raise ValueError("Missing primary confirmation")
    return dict(policy=proof,transfer=parents,real=prior,scoring=digest(scoring.__file__),code=digest(__file__))


def project(dest,clock):
    root = scoring.ROOT
    with timed(clock,"control"):
        receipt = scoring.inputs(root)
        if (receipt["dataset"],receipt["mode"])!=("ygob","phy"):
            raise ValueError("Unexpected reference")
        layout = dest/"replay_input"
        layout.mkdir()
        for key in ("input","out","metrics.json"):
            (layout/key).symlink_to(root/key)
        manifest = read(root/"manifest.json")["inputs"]
        write(layout/"command.json",dict(inputs={"input/"+k:v for k,v in manifest.items()},
              source=digest(root/"manifest.json"),receipt=receipt))
    with timed(clock,"families"):
        path = dest/"trees"/"ygob"
        selected.controls.prepare(layout,path,[])
    with timed(clock,"projection"):
        ids,native,g,new,extra,stats = selected.predict(layout,path,dest/"prediction")
        if (list(ids.values())!=list(range(len(ids))) or len(g)!=len(ids) or
                np.intersect1d(native,extra).size or np.any(np.diff(extra)<=0)):
            raise ValueError("Invalid placement")
        candidates = {"recovery":groups(list(ids),g),"challenger":groups(list(ids),new)}
        reference = scoring.yc.groups(root,"phy")
        if set(map(frozenset,reference.values()))!=set(map(frozenset,candidates["recovery"].values())):
            raise ValueError("Wrong group projection")
        table(dest/"projection.tsv",[dict(**stats,old_native=len(native),extra_native=len(extra),
                                         control_sha=receipt["receipt"],manifest=digest(layout/"command.json"))])
    return candidates


def run(dest):
    seal = binding()
    dest.mkdir()
    clock = {}
    candidates = project(dest,clock)
    with timed(clock,"score"):
        effects = scoring.score(candidates,dest)
    with timed(clock,"bootstrap"):
        intervals = list(scoring.contrast(effects))
        if {(v["baseline"],v["metric"]) for v in intervals}!={
            (b,k) for b in ("control","recovery") for k in ("precision","recall","f1")}:
            raise ValueError("Incomplete assessment")
        table(dest/"contrast.tsv",intervals)
    if seal!=binding():
        raise ValueError("Method changed")
    write(dest/"verified.json",dict(dataset="ygob",job=os.environ["SLURM_JOB_ID"],lock=seal,clock=clock,
          files={str(f.relative_to(dest)):digest(f) for f in dest.rglob("*")
                 if f.is_file() and not f.is_symlink()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
