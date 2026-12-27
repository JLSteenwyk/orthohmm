"""R788. Cross-reference actual calls with eligibility, restricted to the original 48 species."""
from hashlib import sha256
import argparse
import os

import numpy as np

from common import REC,digest,read,write,task_cpus,timed
from dense_readback import verify
from validation_register import records
import dense_pairs as panel
from report import table
from standalone_check import GROUPS,PAIRS,WORK
from synthetic_pairs import infer


ROOT = REC/"results"


def observe(population,reference,control,recovery):
    if len(population)!=2:
        raise ValueError("Expected normal and no-large co-memberships")
    union = np.unique(np.concatenate([*population,reference,control,recovery]))
    truth = np.isin(union,reference,assume_unique=True,kind="sort")
    state = np.zeros(len(union),dtype=np.uint8)
    for bit,values in enumerate((*population,control,recovery)):
        if len(np.unique(values))!=len(values):
            raise ValueError("Duplicate label")
        state[np.searchsorted(union,values)] |= 1<<bit
    for label,mask in (("positive",truth),("negative",~truth)):
        for code,value in enumerate(np.bincount(state[mask],minlength=16)):
            yield dict(label=label,partition=code&3,native=code>>2,n=int(value))


def subset(order,calls):
    n = len(order)
    codes = np.fromiter((order[a]*n+order[b] for a,b in calls if a in order and b in order),np.int64)
    if np.any(codes//n>=codes%n):
        raise ValueError("Non-canonical pair")
    return np.sort(codes)


def co_membership(path,order,owners):
    n = len(order)
    blocks,seen = [],set()
    with path.open() as f:
        for line in f:
            retained = sorted(g for g in line.split() if g in order)
            if seen.intersection(retained) or len(set(retained))!=len(retained):
                raise ValueError("Overlapping groups")
            seen.update(retained)
            if len(retained)<2:
                continue
            where = np.array([order[g] for g in retained])
            species = np.array([owners[g] for g in retained])
            a,b = np.triu_indices(len(where),1)
            eligible = species[a]!=species[b]
            blocks.append(where[a[eligible]]*n+where[b[eligible]])
    if seen!=set(order):
        raise ValueError("Incomplete coverage")
    return np.sort(np.concatenate(blocks)) if blocks else np.empty(0,np.int64)


def checked(code,tag):
    parent = code+"-"+tag
    row, = records(code+"_jobs",dataset=tag)
    if digest(ROOT/parent/"verified.json")!=row["sha256"]:
        raise ValueError("Changed inputs")
    return ROOT/parent,verify(ROOT,parent)


def history(i,replay):
    seed = panel.panel.SEEDS[i]
    tag = f"p{i}"
    original,proof = checked("R704",tag)
    regenerated,reg = checked("R751",tag)
    if seed!=reg["seed"]:
        raise ValueError("Wrong simulated history")
    anchor,truth,_ = panel.reference(regenerated/"raw",seed,48)
    order = {g:j for j,g in enumerate(sorted(anchor))}
    positive = subset(order,truth)
    results = []
    for taxa in (50,51):
        case = f"dense{taxa}_{seed}"
        owners,entire,_ = panel.reference(regenerated/"raw",seed,taxa)
        if not anchor.items()<=owners.items() or not np.array_equal(positive,subset(order,entire)):
            raise ValueError("Not the same biological sample")
        for mode,stage in (("seq","refined"),("phy","candidates")):
            keys = []
            for name in ("broad","no_large"):
                root = replay/case/name
                path = (root/"refined.txt" if mode=="seq" else
                        root/WORK/"phylogeny_candidate_superfamilies.txt")
                observed = co_membership(path,order,anchor)
                target, = records("R786_layers",seed=str(seed),taxa=str(taxa),stage=stage,policy=name)
                if sha256(observed).hexdigest()!=target["pairs_sha"]:
                    raise ValueError("Different R786 partition or reference key")
                keys.append(observed)
            calls = []
            for arm in ("control","recovery"):
                label = arm+"_"+mode
                src = original/case/label
                _,raw,sha = infer(src/"out",owners,arm,mode)
                report = read(src/"audit.json")
                if (digest(src/"audit.json")!=proof["proofs"][case][label]["audit"]
                        or report["outputs"][(GROUPS if mode=="seq" else PAIRS).name]!=sha):
                    raise ValueError("Different original output")
                calls.append(subset(order,raw))
            if mode=="seq" and not np.array_equal(keys[0],calls[0]):
                raise ValueError("Original membership differs")
            results.extend(dict(seed=seed,taxa=taxa,mode=mode,**r) for r in observe(keys,positive,*calls))
    return results


def run(name):
    if task_cpus()!=1:
        raise ValueError("Use one CPU")
    dest = ROOT/name
    dest.mkdir()
    clock,rows = {},[]
    replay,_ = checked("R786","all")
    for i in range(len(panel.panel.SEEDS)):
        with timed(clock,str(i)):
            rows.extend(history(i,replay))
    table(dest/"bins.tsv",rows)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset="all",script=digest(__file__),
          paired=digest(replay/"verified.json"),clock=clock,files={"bins.tsv":digest(dest/"bins.tsv")}))


def main(args=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("name")
    run(parser.parse_args(args).name)


if __name__=="__main__":
    main()
