"""R446. Held-back heterogeneous histories with JTT+G4 draws and fragmentary sequences."""
import os
import random
import sys
from unittest.mock import patch

import numpy as np
import contrast_review as review
from common import HERE,REC,digest,read,timed,write
from panel import rows
from partial_review import source
from report import table

panel = review.quality.panel
SEEDS = {18:tuple(range(73264101,73264107)),52:tuple(range(73264201,73264207))}
AUDIT = "7204192bf93fd5061159172dc4e52d56834a654b64e83021c23d782caa342528"


def ready():
    stamp = review.trial.lock()
    path = REC/"results/R444-transfer"
    data = source(path,AUDIT)
    results = list(rows(path/"gates.tsv"))
    if (data["lock"]!=stamp or data["code"]!=digest(review.__file__)
            or sorted(int(r["taxa"]) for r in results)!=sorted(review.trial.SIZES)
            or any(r["qualified"]!="True" or r["needs_review"]!="False" for r in results)):
        raise ValueError("Missing approval from exposed trials")
    verified = {}
    for name in ("ob","three","qfo"):
        job, = (r for r in rows(HERE/"R445_jobs.tsv") if r["dataset"]==name)
        check = source(REC/f"results/R445-{name}",job["sha256"])
        if check["lock"]!=stamp:
            raise ValueError("Incomplete direct replay")
        verified[name] = job["sha256"]
    return dict(lock=stamp,replay=verified,prior=AUDIT,generator=digest(__file__),
                origin=digest(panel.__file__))


def edits(labels,sites,seed):
    # Isolate the deletion stream from the evolutionary-rate draw.
    rng = random.Random(int(seed)*1009+61125)
    result = {}
    for gene in sorted(labels):
        value = rng.random()
        if value<.10:
            width = int(round(sites*rng.uniform(.10,.30)))
            start = rng.choice((0,sites-width))
        elif value<.20:
            width = int(round(sites*rng.uniform(.05,.15)))
            start = rng.randint(1,sites-width-1)
        else:
            continue
        result[gene] = start,start+width
    return result


def incomplete(root,sites,rate,seed):
    pyvolve = panel.pyvolve
    before = np.random.get_state()
    try:
        np.random.seed(np.random.SeedSequence([seed,61125]).generate_state(1))
        model = pyvolve.Model("jtt",alpha=.75,num_categories=4)
        if len(model.rate_probs)!=4 or np.any(np.diff(model.rate_factors)<=0):
            raise ValueError("Evolutionary model changed")
        compartment = pyvolve.Partition(models=model,size=sites)
        tree = pyvolve.read_tree(tree=panel.newick(root),scale_tree=rate)
        sample = pyvolve.Evolver(partitions=compartment,tree=tree)
        sample(seqfile=False,infofile=False,ratefile=False,seed=seed)
        records = sample.get_sequences()
    finally:
        np.random.set_state(before)
    if set(records)!=set(panel.leaves(root)) or any(len(x)!=sites for x in records.values()):
        raise ValueError("Incomplete simulation")
    for gene,(a,b) in edits(records,sites,seed).items():
        seq = records[gene]
        records[gene] = seq[:a]+seq[b:]
    return records


def generate(dest,size,i):
    policy = ready()
    dest.mkdir()
    seed = SEEDS[size][i]
    place = panel.ROOT/str(seed)
    clock = {}
    with patch.object(panel,"simulate",incomplete):
        cases = panel.materialize(place,size,seed,clock)
    review.trial.trial.controls.study.paired(*(read(r["truth"]) for r in cases))
    summary = []
    for r in read(place/"histories.json"):
        n = r["sites"]
        changes = edits(r["origins"],n,seed*100+r["index"])
        terminal = sum(a==0 or b==n for a,b in changes.values())
        summary.append(dict(locus=r["index"],genes=len(r["origins"]),sites=n,kind=r["kind"],
                internal=len(changes)-terminal,terminal=terminal,residues=sum(b-a for a,b in changes.values())))
    table(dest/"deletions.tsv",summary)
    table(dest/"studies.tsv",[{k:v for k,v in r.items() if k not in ("input","truth")} for r in cases])
    write(dest/"verified.json",dict(dataset=f"x{size}p{i}",job=os.environ["SLURM_JOB_ID"],policy=policy,
              cases=cases,clock=clock,model="JTT+G4",shape=.75,pyvolve=panel.pyvolve.__version__,
              dendropy=panel.dendropy.__version__,numpy=np.__version__,files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    generate(REC/"results"/sys.argv[1],int(sys.argv[2]),int(sys.argv[3]))
