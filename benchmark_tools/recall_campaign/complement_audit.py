"""R411: independent set-level score reconstruction for the fixed two-source rule."""
from collections import defaultdict
import os
import sys

import numpy as np
import complement_transfer as trial
from combined_review import partition,groups_to_pairs,from_encoded
from common import HERE,REC,WORKING,read,read_groups,digest,timed,write
from panel import rows
from partial_review import source
from report import table

study = trial.controls
audit = study.audit
panel = audit.panel


def tag(item):
    return dict(taxa=item["taxa"],condition=item["condition"],seed=item["seed"],case=item["parent"])


def validate(g,after,before,new,groups,prior,joins):
    old = groups_to_pairs(groups)
    actual = partition(after)
    seen = partition(g)
    size = len(g)
    explicit = from_encoded(new,size)
    if (seen!=old or not old<=actual or prior!=from_encoded(before,size) or
            not explicit<=actual-old or prior&explicit or len(groups)-len(set(after))!=joins):
        raise ValueError("Missing or non-additive prediction")
    return actual,explicit


def details(dest,root,item):
    path = root/item["parent"]/"phy"
    prepared = audit.study.sim_cli.case_inputs(item,"bursts")
    name,truth,_,owners,_ = prepared
    control = read(path/"status.json")
    _,native = audit.audit(path,"phy",control,prepared)
    check, = (r for r in rows(dest/"attempts.tsv") if r["case"]==name)
    if check["status"]!=control["status"]:
        raise ValueError("Attempt not paired")
    if native is None:
        return dict(**tag(item),status=control["status"],active=False),[]
    cp = path/"out"/WORKING/"high_sensitivity_checkpoint"
    names = (cp/"gene_names.txt").read_text().splitlines()
    ids = {g:i for i,g in enumerate(names)}
    history = read(panel.ROOT/str(item["seed"])/"histories.json")
    kind = {g:ev["kind"] for ev in history for g in ev["origins"]}
    labeled = {tuple(p) for ev in history for p in panel.independent(ev["tree"])[1]}
    if (labeled!=set(map(tuple,truth["ortholog_pairs"])) or set(ids)!=set(kind)
            or set(ids)!=set(owners) or len(names)!=len(ids)):
        raise ValueError("Wrong underlying genealogy")
    indices = lambda v:{tuple(sorted((ids[a],ids[b]))) for a,b in v}
    matches,goal = indices(native),indices(labeled)
    groups = list(read_groups(path/"out/orthohmm_orthogroups.txt",ids,named=True))
    reference = [[ids[g] for g in family] for family in truth["families"].values()]
    with np.load(dest/name/"projection.npz") as z:
        merged,extra = validate(z["original"],z["final"],z["native"],z["extra"],groups,matches,int(z["joins"]))
        if int(z["joins"])!=int(check["joins"]) or len(extra)!=int(check["added"]):
            raise ValueError("Different join count")
        sources = defaultdict(list)
        for i,j in enumerate(z["final"]):
            sources[int(j)].append(i)
        final = list(sources.values())
    before,after = [audit.fragmentation(v,reference) for v in (groups,final)]
    score = []
    for endpoint,a,b,t in (("native",matches,matches|extra,goal),
                    ("ancestral",groups_to_pairs(groups),merged,groups_to_pairs(reference))):
        row, = (r for r in rows(dest/"scores.tsv") if r["case"]==name and r["endpoint"]==endpoint)
        for r in audit.changes(a,b,t,[kind[g] for g in names]):
            if r["block"]=="all" and any(abs(r[k]-float(row[k]))>1e-14 for k in
                                        ("tp","fp","fn",*audit.MEASURES,"d_tp","d_fp","d_fn")):
                raise ValueError("Independent counts differ")
            score.append(dict(**tag(item),endpoint=endpoint,**r))
    return dict(**tag(item),status="complete",active=bool(extra),parents=int(check["parents"]),
              added=len(extra),joins=int(check["joins"]),d_fragments=after["fragments"]-before["fragments"],
              d_mergers=after["mergers"]-before["mergers"]),score


def run(dest,label):
    proof = trial.bind()
    dest.mkdir()
    inputs,clock,attempts,scores = {},{},[],[]
    for i in range(6):
        path = REC/f"results/{label}-p{i}"
        with timed(clock,f"p{i}"):
            rec, = (r for r in rows(HERE/f"{label}_jobs.tsv") if r["dataset"]==f"p{i}")
            data = source(path,rec["sha256"])
            if data["lock"]!=proof:
                raise ValueError("Selection mismatch")
            inputs[str(i)] = rec["sha256"]
            for size in trial.SIZES:
                cases,root,stamp = trial.inputs(size,i)
                if data["controls"][str(size)]!=stamp:
                    raise ValueError("Different control receipt")
                for item in cases:
                    a,v = details(path,root,item)
                    attempts.append(a)
                    scores.extend(v)
    intervals = list(audit.summarize(scores,attempts))
    seeds = {**panel.SEEDS,**study.SEEDS}
    if set(seeds)!=set(trial.SIZES):
        raise ValueError("Not the four design sizes")
    gates = list(study.gate(attempts,intervals,seeds,True))
    for stem,values in (("audited",attempts),("scores",scores),("intervals",intervals),("gates",gates)):
        table(dest/(stem+".tsv"),values)
    write(dest/"verified.json",dict(dataset="transfer",job=os.environ["SLURM_JOB_ID"],clock=clock,inputs=inputs,
           lock=proof,source=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1],sys.argv[2])
