"""R413. Fixed-channel attribution on exposed simulations; never select from these outcomes."""
from collections import Counter
import os
import sys

import numpy as np

import complement_transfer as trial
from common import HERE,REC,WORKING,digest,read,timed,write
from panel import rows
from partial_review import source
from report import table


def classify(a,b):
    locus,x,i,p = a
    other,y,j,q = b
    if x==y:
        raise ValueError("Within-species prediction")
    if locus!=other:
        return "between",False
    if i!=j:
        return "ancient",False
    if p==q:
        return ("ordinary" if p is None else "same_track"),True
    if p is None or q is None:
        return "outgroup",True
    return "different_track",False


def partition(projection):
    added = projection["extra"]
    c = np.intersect1d(added,projection["calibrated"])
    d = np.intersect1d(added,projection["parsimony"])
    if not np.array_equal(np.sort(np.r_[c,d]),added):
        raise ValueError("Not a mutually exclusive decomposition")
    return {"calibrated":c,"parsimony":d}


def audit(p,root,item,split):
    case = item["parent"]
    target = read(item["truth"])
    events = read(trial.controls.panel.ROOT/str(item["seed"])/"histories.json")
    origin = {g:(ev["index"],*entry) for ev in events for g,entry in ev["origins"].items()}
    names = (root/case/"phy/out"/WORKING/"high_sensitivity_checkpoint/gene_names.txt").read_text().splitlines()
    truth = set(map(tuple,target["ortholog_pairs"]))
    if set(names)!=set(origin):
        raise ValueError("Label mismatch")
    counts = Counter()
    with np.load(p/case/"projection.npz") as z:
        for channel,keys in partition(z).items():
            for i,j in zip(*np.divmod(keys,len(names)),strict=True):
                a,b = names[i],names[j]
                kind,positive = classify(origin[a],origin[b])
                if positive!=(tuple(sorted((a,b))) in truth):
                    raise ValueError("History mismatch")
                counts[channel,kind,positive] += 1
    control, = (r for r in rows(p/"scores.tsv") if r["case"]==case and r["endpoint"]=="native")
    if any(sum(v for k,v in counts.items() if k[2]==target)!=int(control[col])
             for target,col in [(True,"d_tp"),(False,"d_fp")]):
        raise ValueError("Did not reproduce score")
    for channel in ("calibrated","parsimony"):
        metrics = {k:counts[channel,k,k in ("ordinary","same_track","outgroup")]
                   for k in ("ordinary","same_track","outgroup","different_track","ancient","between")}
        yield dict(case=case,split=split,taxa=item["taxa"],condition=item["condition"],seed=item["seed"],
                   method=channel,tp=sum(v for (x,_,b),v in counts.items() if x==channel and b),
                   fp=sum(v for (x,_,b),v in counts.items() if x==channel and not b),**metrics)


def run(dest):
    proof = trial.bind()
    dest.mkdir()
    output,clock = [],{}
    with timed(clock,"audit"):
        for i in range(6):
            label = f"p{i}"
            j, = (q for q in rows(HERE/"R410_jobs.tsv") if q["dataset"]==label)
            p = REC/f"results/R410-{label}"
            previous = source(p,j["sha256"])
            for size in trial.SIZES:
                items,root,stamp = trial.inputs(size,i)
                if previous["lock"]!=proof or previous["controls"][str(size)]!=stamp:
                    raise ValueError("Selection changed")
                role = ("LG" if size in trial.controls.SEEDS else "WAG_fit" if i<4 else "WAG_threshold")
                for item in items:
                    output.extend(audit(p,root,item,role))
        if len(output)!=96:
            raise ValueError("Partial attribution")
    table(dest/"attribution.tsv",output)
    write(dest/"verified.json",dict(dataset="transfer",job=os.environ["SLURM_JOB_ID"],clock=clock,
          source=digest(__file__),inputs=digest(HERE/"R410_jobs.tsv"),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
