"""R702 lock and R703 generation of nested, post-selection founder histories."""
import os
from pathlib import Path
import random
import sys
from unittest.mock import patch

import founder_panel as founder
import order_panel as subset
import order_controls as cli
import sim_competitor as peer
from common import HERE, REC, digest, read, task_cpus, timed, write
from panel import rows
from partial_review import source
from report import table


ROOT = REC/"simulation/broad"
MODEL = founder.panel
SIZES = (48,49,50,51)
SEEDS = tuple(range(73265301,73265309))
SCALE = .85
PARENT = REC/"results/R702-all"
DRIVERS = ("BROAD_PROTOCOL.md","broad_panel.py","broad_cli.py","founder_panel.py",
           "order_panel.py","burst_panel.py","order_controls.py","founder_controls.py",
           "fragment_runs.py","stress_cli.py","sim_cli.py","sim_competitor.py","synteny_run.py")


def roster(names,seed):
    if len(set(names)) != 51 or len(names) != 51:
        raise ValueError("Require 51 unique labels")
    order = sorted(names)
    random.Random(seed+61128).shuffle(order)
    return {str(n):sorted(order[:n]) for n in SIZES}


def order(index):
    # Two rotations through each ordering, with the second cycle reversed.
    levels = SIZES[::-1] if index>=4 else SIZES
    shift = index%4
    return levels[shift:]+levels[:shift]


def protocol():
    return dict(size=list(SIZES),seeds=list(SEEDS),scale=SCALE,loci=list(founder.DESIGN),
                method="WAG",dendropy=MODEL.dendropy.__version__,numpy=MODEL.np.__version__,
                pyvolve=MODEL.pyvolve.__version__,drivers={k:digest(HERE/k) for k in DRIVERS})


def lock():
    if ROOT.exists() or MODEL is not subset.model or task_cpus()!=1:
        raise ValueError("Unexpected archive or model")
    PARENT.mkdir()
    cli.cli.builds()
    stamp = protocol()
    original, = rows(HERE/"R650_jobs.tsv")
    info = source(REC/"results/R650-all",original["sha256"])
    if peer.tools(PARENT)[2]!=info["tool"]:
        raise ValueError("OrthoFinder identity differs")
    plan = []
    for i,seed in enumerate(SEEDS):
        for j,n in enumerate(order(i)):
            for rank,(mode,arm) in enumerate(cli.sequence(i,j)):
                plan.append(dict(index=i,seed=seed,context=j,taxa=n,position=rank,
                                 mode=mode,arm=arm))
            for offset,mode in enumerate(cli.MODES if (i+j)%2==0 else cli.MODES[::-1]):
                plan.append(dict(index=i,seed=seed,context=j,taxa=n,position=offset,
                                 mode=mode,arm="of"))
    if len(plan)!=192:
        raise ValueError("Incomplete design")
    table(PARENT/"plan.tsv",plan)
    write(PARENT/"verified.json",dict(dataset="all",job=os.environ["SLURM_JOB_ID"],
        tool=info["tool"],protocol=stamp,script=digest(__file__),
        files={"plan.tsv":digest(PARENT/"plan.tsv")}))


def check(cases,folder,seed):
    if [r["taxa"] for r in cases]!=list(SIZES):
        raise ValueError("Inconsistent design")
    history = read(folder/"histories.json")
    if len(history)!=len(founder.DESIGN):
        raise ValueError("Incomplete history")
    loci = list(founder.verify(history))
    template = read(cases[-1]["truth"])
    universe = {g:v[0] for record in history for g,v in record["origins"].items()}
    selection = roster(template["species"],seed)
    full = subset.inputs(cases[-1])
    target = {r["path"]:r["sha256"] for r in template["prepared_inputs"]}
    if (len(universe)!=sum(r["genes"] for r in loci) or
            sum(r["pairs"] for r in loci)!=len(template["ortholog_pairs"]) or
            MODEL.newick(MODEL.tree(51,random.Random(seed)))!=(folder/"species.nwk").read_text().strip()):
        raise ValueError("Inconsistent original truth")
    for item in cases:
        n = item["taxa"]
        selected = selection[str(n)]
        recorded = read(item["truth"])
        seqs = subset.inputs(item)
        retained = {g for sp in selected for g,_ in full[sp]}
        cohort = subset.restrict(template,selected,retained,recorded["prepared_inputs"])
        if (item["seed"]!=seed or item["parent"]!=f"dense{n}_{seed}" or
                set(seqs)!=set(selected) or set(recorded["species"])!=set(selected) or
                set(retained)!={g for g,s in universe.items() if s in selected} or
                any(full[s]!=seqs[s] for s in selected) or
                any(target[r["path"]]!=r["sha256"] for r in recorded["prepared_inputs"]) or
                len(retained)!=item["genes"] or len(cohort["ortholog_pairs"])!=item["pairs"] or
                len(cohort["families"])!=item["families"] or cohort["families"]!=recorded["families"] or
                [list(v) for v in cohort["ortholog_pairs"]]!=recorded["ortholog_pairs"] or
                item["history"]!=digest(folder/"histories.json") or item["tree"]!=digest(folder/"species.nwk")):
            raise ValueError(("Non-nested input or changed label",n))
    return selection,loci


def manifest(index,stamp):
    data = source(PARENT,stamp)
    if data["protocol"]!=protocol() or index not in range(len(SEEDS)):
        raise ValueError("Protocol changed")
    return [r for r in rows(PARENT/"plan.tsv") if int(r["index"])==index],data["tool"]


def generate(name,index,stamp):
    if task_cpus()!=1 or name.split("-")[1]!=f"p{index}":
        raise ValueError("One planned generator")
    manifest(index,stamp)
    seed = SEEDS[index]
    folder = ROOT/str(seed)
    dest = REC/"results"/name
    dest.mkdir()
    timing = {}
    with patch.object(MODEL,"LOCI",founder.DESIGN), patch.object(MODEL,"history",founder.history), \
            patch.object(MODEL,"RATES",{"dense51":SCALE}):
        full, = MODEL.materialize(folder,51,seed,timing)
    seqs = subset.inputs(full)
    selection = roster(seqs,seed)
    truth = read(full["truth"])
    full["context"] = "dense"
    with timed(timing,"nested"), patch.object(subset,"ROOT",ROOT):
        cases = [subset.derive(seed,n,"dense",truth,seqs,selection[str(n)],set()) for n in SIZES[:-1]]
        cases.append(full)
        _,loci = check(cases,folder,seed)
    table(dest/"loci.tsv",[dict(seed=seed,**r) for r in loci])
    columns = ("taxa","seed","condition","genes","families","pairs","truth_sha256","tree","history")
    table(dest/"studies.tsv",[{k:r[k] for k in columns} for r in cases])
    write(dest/"verified.json",dict(dataset=f"p{index}",job=os.environ["SLURM_JOB_ID"],
          script=digest(__file__),clock=timing,protocol=stamp,selection=selection,cases=cases,
          files={k:digest(dest/k) for k in ("loci.tsv","studies.tsv")}))


if __name__=="__main__":
    if sys.argv[1:]==["lock"]:
        lock()
    else:
        generate(sys.argv[1],int(sys.argv[2]),sys.argv[3])
