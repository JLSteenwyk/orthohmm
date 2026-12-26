"""R260. Replay R138 reconciliations with fixed gene trees, changing species markers only."""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import hashlib
import multiprocessing as mp
import os

import numpy as np

from marker_resample import LABELS,pp,validate
from orthohmm import family_recovery as rec
from common import HERE,REC,WORKING,PHY,digest,read,write,timed,equivalent,task_cpus
from teacher_data import Input
from reference import contains
from screen_combine import cache
from candidate import extra_pairs
from report import table

STATE = None


def plan(d):
    h = cache(d,"R201","prior")
    leaders = rec.evidence.Leaders(*(h[k] for k in ("offset","target","score","runner")))
    trace = REC/f"results/R003-{d.name}/trace.npz"
    if digest(trace)!=read(trace.parent/"verified.json")["trace"]:
        raise ValueError("Changed sequence trace")
    lengths = np.load(trace)["lengths"]
    return rec.RecoveryPlan.prepare(d.sp,d.pre,d.can,lengths,leaders,phylogenetic=True)


def recover(d,model,base,raw):
    groups,_ = model.recover(base)
    new = extra_pairs(d.n,base,groups,d.sp,np.arange(d.n))
    keys = np.sort(np.r_[raw,new])
    a,b = np.divmod(keys,d.n)
    if (np.any(np.diff(keys)<=0) or np.any(a>=b) or np.any(d.sp[a]==d.sp[b])
            or np.any(groups[a]!=groups[b])):
        raise ValueError("Invalid calls")
    return groups,keys


def settings(d,labels):
    folder = REC/f"results/R259-{d.name}"
    receipt = read(folder/"verified.json")
    if (receipt["code"]!=digest(HERE/"marker_resample.py") or receipt["dataset"]!=d.name
            or any(digest(folder/f)!=v for f,v in receipt["files"].items())):
        raise ValueError("Changed resampling evidence")
    if digest(folder/"control.nwk")!=digest(d.out/PHY/"species_tree.rooted.nwk"):
        raise ValueError("Different species tree control")
    files = sorted(p.name for p in (d.root/"input").iterdir())
    trees = [pp.parse_species_tree(folder/(label+".nwk"),files).tree for label in labels]
    species = pp._load_sequence_data(str(d.root/"input"),files)[1]
    fam = pp._read_clusters(d.out/WORKING/"phylogeny_candidate_superfamilies.txt")
    families = [(f"Family{i:07d}",genes) for i,genes in enumerate(fam)]
    merges = read(d.out/WORKING/"phylogeny_candidate_merges.json")
    if not merges:
        raise ValueError("Requires nonempty production satellite trace")
    constraints = pp._local_constraints(families,merges)
    active = []
    for i,(_,genes) in enumerate(families):
        if pp.family_requires_reconciliation(genes,species):
            active.append(i)
    if len(active)!=len(list((d.out/PHY/"gene_trees").glob("*.raw.nwk"))):
        raise ValueError("Inconsistent tree inventory")
    config = pp.PhylogenyConfig(mode="reconcile",root_duplication_rule="species_overlap",
                               pair_orthology_rule="positive_paralogy",species_tree_rooting="min_variance")
    return (d,trees,species,families,constraints,config),active


def outcome(d,genes,out):
    owner = {k:min(d.ids[g] for g in part) for part in out.root_groups for k in part}
    group = np.array([owner[g] for g in genes],np.int32)
    pairs = []
    # All experimental panels have a nonempty global satellite pass. Even families
    # without local constraints go through its within-root pair filter.
    for a,b in out.ortholog_pairs:
        if owner[a]==owner[b]:
            x,y = sorted((d.ids[a],d.ids[b]))
            pairs.append(x*d.n+y)
    return group,np.array(sorted(pairs),np.int64)


def worker(i):
    d,trees,species,families,constraints,config = STATE
    name,genes = families[i]
    raw = (d.out/PHY/"gene_trees"/(name+".raw.nwk")).read_text()
    ids = np.array([d.ids[k] for k in genes],np.int32)
    if np.any(d.can[ids]!=i):
        raise ValueError("Different candidate order")
    lookup = {k:species[k] for k in genes}
    rules = constraints.get(name,())
    choices,outputs = [],[]
    for tree in trees:
        _,out = pp._choose_reconciliation(raw,name,genes,tree,lookup,config,True,False,rules)
        choices.append(out.root_choice)
        if rules:
            out = pp.apply_satellite_membership_constraints([out],rules,config.satellite_membership_rule)[0][0]
        outputs.append(outcome(d,genes,out))
    return ids,outputs,choices,hashlib.sha256(raw.encode()).digest()


def classes(outputs):
    seen = {}
    return [seen.setdefault((a.tobytes(),b.tobytes()),i) for i,(a,b) in enumerate(outputs)]


def reconcile(d,labels,active,base):
    covered = np.zeros(d.n,bool)
    previous = base["groups"]
    # Canonical representatives avoid collisions between variable and bypass groups.
    canonical = np.full(previous.max()+1,d.n,np.int32)
    np.minimum.at(canonical,previous,np.arange(d.n,dtype=np.int32))
    groups = [canonical[previous] for _ in labels]
    keys = [[] for _ in labels]
    votes = np.zeros((len(labels),d.can.max()+1),np.int8)
    roots = [Counter() for _ in labels]
    h = hashlib.sha256()
    with ProcessPoolExecutor(max_workers=task_cpus(),mp_context=mp.get_context("fork")) as pool:
        for j,(index,item) in enumerate(zip(active,pool.map(worker,active,chunksize=4),strict=True)):
            genes,outputs,choices,sha = item
            h.update(sha)
            covered[genes] = True
            votes[:,index] = classes(outputs)
            for i,(g,calls) in enumerate(outputs):
                groups[i][genes] = g
                keys[i].append(calls)
                roots[i][choices[i]] += 1
            if j%1000==0:
                print(j,len(active),flush=True)
    fixed = base["keys"][~covered[base["keys"]//d.n]]
    return groups,[np.sort(np.concatenate(c+[fixed])) for c in keys],votes,roots,h.hexdigest()


def run(name,dest,labels):
    global STATE
    validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"load"):
        d = Input(name)
        STATE,active = settings(d,labels)
        base = cache(d,"R033c","control")
        old = read(REC/f"results/R033c-{name}/verified.json")
        if (old["tree"]!=digest(d.out/PHY/"species_tree.rooted.nwk") or
                old["trace"]!=digest(d.out/WORKING/"phylogeny_candidate_merges.json")):
            raise ValueError("Original tree inputs changed")
    with timed(clock,"reconcile"):
        groups,keys,votes,choices,signature = reconcile(d,labels,active,base)
        if signature!=old["gene_trees"]:
            raise ValueError("Changed raw gene trees")
        STATE = None
    with timed(clock,"plan"):
        model = plan(d)
        control = cache(d,"R135","phy")
        if not equivalent(groups[0],base["groups"]):
            raise ValueError("Altered original partition")
    records = []
    np.save(dest/"votes.npy",votes)
    for i,(label,g,raw) in enumerate(zip(labels,groups,keys,strict=True)):
        with timed(clock,"project_"+label):
            new,calls = recover(d,model,g,raw)
            if i==0 and (not equivalent(new,control["groups"]) or not np.array_equal(calls,control["keys"])):
                raise ValueError(("Failed full production parity",len(np.setxor1d(calls,control["keys"]))))
            changed = votes[i]!=0
            records.append(dict(experiment=label,trees=len(active),changed=int(changed.sum()),
                                affected=int(changed[d.can].sum()),regrouped=int((g!=groups[0]).sum()),
                                references=choices[i]["reference"],midpoints=choices[i]["midpoint"],
                                unresolved=choices[i]["reference_unresolved_midpoint"],
                                before=len(raw),after=len(calls),
                                added=int((~contains(control["keys"],calls)).sum()),
                                lost=int((~contains(calls,control["keys"])).sum())))
            np.savez_compressed(dest/(label+".npz"),base=g,raw=raw,groups=new,keys=calls)
    table(dest/"sensitivity.tsv",records)
    validate()
    write(dest/"verified.json",dict(dataset=d.name,job=os.environ["SLURM_JOB_ID"],labels=labels,clock=clock,
          source=digest(REC/f"results/R259-{name}/verified.json"),genes=signature,code=digest(__file__),
          files={f.name:digest(f) for f in dest.iterdir()}))


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("dataset")
    p.add_argument("run")
    p.add_argument("--control",action="store_true")
    args = p.parse_args()
    run(args.dataset,REC/"results"/args.run,LABELS[:1] if args.control else LABELS)
