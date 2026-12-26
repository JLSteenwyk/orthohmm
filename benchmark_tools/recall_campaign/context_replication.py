"""R367. Conditional replication of R351 with novel LG+G4 draws and species counts."""
from collections import Counter
import os
import sys
from unittest.mock import patch

import numpy as np
import burst_audit as audit
from common import HERE,REC,digest,read,write,timed,task_cpus
from panel import rows
from partial_review import source
from report import table
from screen_report import cost

study = audit.study
panel = study.panel
SEEDS = {20:tuple(range(73263401,73263407)),48:tuple(range(73263501,73263507))}
TRIGGER = REC/"results/R372-bursts"
REVIEW = REC/"results/R386-bursts"
REVIEW_SHA = "f3c626d8a34dea7137d65c20bdf7ce0e04ae83ff0bb94627b9b79e1978ec0ee2"
CONDITIONS = tuple(panel.RATES)


def gate(attempts,intervals,sizes,require_pairs=False):
    for size in sizes:
        attempts_ = [r for r in attempts if int(r["taxa"])==size]
        n = Counter(int(r["seed"]) for r in attempts_ if r["status"]=="complete")
        if (len(attempts_)!=12 or len({(r["condition"],int(r["seed"])) for r in attempts_})!=12 or
            any({int(r["seed"]) for r in attempts_ if r["condition"]==c}!=set(sizes[size]) for c in CONDITIONS)):
            raise ValueError("Wrong history denominator")
        active = {r["seed"] for r in attempts_ if str(r["active"])=="True"}
        ok = len(active)>=2 and (not require_pairs or sum(v==2 for v in n.values())>=4)
        ok &= all(int(r["d_fragments"])<=0 for r in attempts_ if r["status"]=="complete")
        def select(block):
            return [r for r in intervals if int(r["taxa"])==size and r["block"]==block]
        general = select("all")
        keys = {(cond,e,m) for cond in CONDITIONS for e in ("native","ancestral") for m in audit.MEASURES}
        if len(general)!=len(keys) or keys!={(r["condition"],r["endpoint"],r["metric"]) for r in general}:
            raise ValueError("Missing stratum")
        minimum = min(float(r["mean"]) for r in general)
        drops = sum(float(r["mean"])<0 for b in ("single","ancient","burst") for r in select(b)
                    if r["metric"]=="precision")
        yield dict(taxa=size,complete=sum(n.values()),pairs=sum(v==2 for v in n.values()),active=len(active),
             minimum=minimum,subset_precision_declines=drops,eligible=ok and minimum>=0,needs_review=drops>0)


def release():
    outcome = source(TRIGGER)
    tests = list(gate(list(rows(TRIGGER/"attempts.tsv")),list(rows(TRIGGER/"intervals.tsv")),panel.SEEDS))
    if outcome["source"]!=digest(audit.__file__) or not all(r["eligible"] for r in tests):
        raise ValueError("R372 not eligible")
    # R386 attributes the single negative stratum to competing copies.
    # Allow independent testing of this exact decision, not its adoption.
    if (source(REVIEW,REVIEW_SHA)["inputs"]!=digest(TRIGGER/"verified.json") or
        sum(r["subset_precision_declines"] for r in tests)!=1):
        raise ValueError("Expected the reviewed R372 subgroup analysis")
    return dict(review=REVIEW_SHA,prerequisite=digest(TRIGGER/"verified.json"),choice=digest(HERE/"R351_screen.tsv"),
                audit=digest(audit.__file__),panel=digest(panel.__file__),inference=digest(study.__file__),
                rule=digest(study.decision.__file__),source=digest(__file__))


def lg_gamma(root,sites,rate,seed):
    # Pyvolve Partition draws rate-class counts before Evolver handles its seed.
    pyvolve = panel.pyvolve
    previous = np.random.get_state()
    try:
        np.random.seed(np.random.SeedSequence([seed,61125]).generate_state(1))
        model = pyvolve.Model("lg",alpha=1.,num_categories=4)
        if len(model.rate_probs)!=4 or not np.all(np.diff(model.rate_factors)>0):
            raise ValueError("Expected four variable-rate categories")
        part = pyvolve.Partition(models=model,size=sites)
        tree = pyvolve.read_tree(tree=panel.newick(root),scale_tree=rate)
        draw = pyvolve.Evolver(partitions=part,tree=tree)
        draw(seqfile=False,infofile=False,ratefile=False,seed=seed)
        outputs = draw.get_sequences()
    finally:
        np.random.set_state(previous)
    if set(outputs)!=set(panel.leaves(root)) or any(len(v)!=sites for v in outputs.values()):
        raise ValueError("Incorrect draw")
    return outputs


def generate(dest,size,index):
    proof = release()
    seed = SEEDS[size][index]
    clock = {}
    dest.mkdir()
    with patch.object(panel,"simulate",lg_gamma):
        items = panel.materialize(panel.ROOT/str(seed),size,seed,clock)
    study.paired(*(read(v["truth"]) for v in items))
    table(dest/"studies.tsv",[{k:v for k,v in r.items() if k not in ("input","truth")} for r in items])
    write(dest/"verified.json",dict(dataset=f"x{size}p{index}",model="LG+G4",shape=1,
        job=os.environ["SLURM_JOB_ID"],lock=proof,pyvolve=panel.pyvolve.__version__,
        dendropy=panel.dendropy.__version__,numpy=np.__version__,cases=items,clock=clock,
        files={"studies.tsv":digest(dest/"studies.tsv")}))


def inputs(size,index):
    origin = REC/f"results/R367a-x{size}p{index}"
    verified = source(origin)
    seed = SEEDS[size][index]
    cases = verified["cases"]
    work = panel.ROOT/str(seed)
    if (verified["lock"]!=release() or [r["condition"] for r in cases]!=list(CONDITIONS) or
        verified["model"]!="LG+G4" or verified["shape"]!=1):
        raise ValueError("Wrong model")
    for r in cases:
        if (r["seed"]!=seed or r["taxa"]!=size or r["history"]!=digest(work/"histories.json") or
            r["tree"]!=digest(work/"species.nwk") or digest(r["truth"])!=r["truth_sha256"] or
            r["parent"]!=f"{r['condition']}_{seed}"):
            raise ValueError("Changed data")
    study.paired(*(read(v["truth"]) for v in cases))
    return cases,digest(origin/"verified.json")


def infer(dest,size,index):
    if task_cpus()!=4:
        raise ValueError("Expected four cores")
    cores = study.sim_cli.sim.pin_cores(4)
    build = study.validate()
    policy = study.decision.lock()
    cases,sha = inputs(size,index)
    dest.mkdir()
    meta = dict(dataset=f"x{size}p{index}",job=os.environ["SLURM_JOB_ID"],cores=cores,
                source=digest(__file__),policy=policy,inputs=sha)
    write(dest/"inputs.json",meta)
    clock,attempts,scores = {},[],[]
    for item in cases:
        trials,results = study.launch(dest/item["parent"],item,build,clock)
        attempts.extend(trials)
        scores.extend(results)
    if (build!=study.validate() or policy!=study.decision.lock() or (cases,sha)!=inputs(size,index)
        or len(scores)!=2*sum(r["mode"]=="phy" and r["status"]=="complete" for r in attempts)):
        raise ValueError("Changed input or failed reproduction")
    table(dest/"attempts.tsv",attempts)
    if scores:
        table(dest/"scores.tsv",scores)
    write(dest/"verified.json",dict(**meta,clock=clock,
          files={p.name:digest(p) for p in dest.iterdir() if p.is_file()}))


def check(dest):
    dest.mkdir()
    clock,attempts,arms,scores,resources = {},[],[],[],[]
    policy = study.decision.lock()
    for size,seeds in SEEDS.items():
        for i in range(len(seeds)):
            tag = f"x{size}p{i}"
            folder = REC/f"results/R367b-{tag}"
            meta = source(folder)
            cases,sha = inputs(size,i)
            if (meta["source"]!=digest(__file__) or meta["inputs"]!=sha or meta["policy"]!=policy
                    or len(set(meta["cores"]))!=4):
                raise ValueError("Provenance drift")
            resources.append(dict(shard=tag,**cost(folder/"verified.json")))
            for item in cases:
                with timed(clock,item["parent"]):
                    outcome,results,totals = audit.verify(folder,item)
                    attempts.extend(outcome)
                    scores.extend(results)
                    arms.extend(totals)
    intervals = list(audit.summarize(scores,attempts))
    qualified = list(gate(attempts,intervals,SEEDS,True))
    for name,data in (("attempts",attempts),("arms",arms),("scores",scores),("resources",resources),
                      ("intervals",intervals),("gate",qualified)):
        table(dest/(name+".tsv"),data)
    write(dest/"verified.json",dict(dataset="replica",job=os.environ["SLURM_JOB_ID"],lock=release(),
           clock=clock,files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    action,folder,*rest = sys.argv[1:]
    {"generate":generate,"infer":infer,"check":check}[action](REC/"results"/folder,*map(int,rest))
