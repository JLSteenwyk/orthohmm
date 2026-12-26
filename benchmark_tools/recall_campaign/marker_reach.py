"""R288. A masked marker alternative is considered only when the normal route failed."""
from collections import Counter
import os
import sys

import numpy as np

from partial_markers import roster,load_accuracy_checkpoint
from orthohmm import phylogeny_pipeline as pipeline
from common import ARCHIVE,HERE,REC,WORKING,digest,labels,read,read_groups,timed,write
from panel import rows
from report import table
from stress_cli import validate


COHORT = {"dev":("R034_scores","R034?-dev",70),
          "validation":("R102_scores","R102p*-validation",35),
          "stress":("R173_attempts","R173bp*-stress",20),
          "stress_combined":("R215_attempts","R215-p?",20),
          "copy_challenge":("R253_attempts","R253-p?",20)}


def locate(stage,case):
    choices = (REC/"results").glob(f"{COHORT[stage][1]}/{case}")
    small = stage in ("dev","validation")
    root, = (p for p in choices if (p/("phy.json" if small else "status.json")).is_file())
    status = read(root/("phy.json" if small else "status.json"))
    return (root/"phy" if small else root),status


def cases():
    seen = set()
    for stage,(tag,_,n) in COHORT.items():
        attempts = [r for r in rows(HERE/(tag+".tsv")) if r["mode"]=="phy"]
        if len(attempts)!=n:
            raise ValueError("Input count")
        for a in attempts:
            case = a["case"]
            root,status = locate(stage,case)
            if a["status"]!=status["status"] or case in seen:
                raise ValueError("Inconsistent attempts")
            seen.add(case)
            yield stage,case,a,root


def load(root):
    cp = root/"out"/WORKING
    path = cp/"phylogeny_candidate_superfamilies.txt"
    files = sorted(p.name for p in (root/"input").iterdir())
    cmd = read(root/"command.json")
    if cmd["inputs"]!={"input/"+name:digest(root/"input"/name) for name in files}:
        raise ValueError("Changed inputs")
    seqs,species = pipeline._load_sequence_data(str(root/"input"),files)
    names,sp,*_ = load_accuracy_checkpoint(cp/"high_sensitivity_checkpoint")
    sp = np.asarray(sp,np.int32)
    ids = {v:i for i,v in enumerate(names)}
    if len(ids)!=len(names) or set(names)!=set(seqs):
        raise ValueError("Wrong universe")
    groups = list(read_groups(path,ids))
    labels(groups,len(ids))
    families = [(f"Family{i:07d}",tuple(sorted(names[k] for k in m))) for i,m in enumerate(groups)]
    taxa = sorted(pipeline.canonical_species_name(name) for name in files)
    owners = [species[k] for k in names]
    if (np.unique(sp).size!=len(files) or sorted(set(owners))!=taxa or
            len(set(zip(owners,sp)))!=len(taxa)):
        raise ValueError("Taxa differ")
    return files,seqs,species,families,taxa,list(names),sp,groups,digest(path)


def alternative(groups,names,sp,seqs):
    length = np.array([len(seqs[k]) for k in names],np.int32)
    sets,stat = roster(groups,sp,length,True)
    chosen = [[names[i] for i in part] for part in sets]
    return chosen,stat


def select(families,species,seqs,taxa):
    try:
        return pipeline.select_species_tree_families(families,species,seqs,taxa)
    except pipeline.PhylogenyConfigurationError as exc:
        if not str(exc).startswith("Cannot infer a species tree"):
            raise
        return []


def run(dest):
    validate()
    dest.mkdir()
    output,clock = [],{}
    for stage,case,a,root in cases():
        with timed(clock,case):
            files,seqs,species,families,taxa,names,sp,groups,src = load(root)
            control = select(families,species,seqs,taxa)
            if bool(control)!=(a["status"]=="complete"):
                raise ValueError("Strict route not reproduced")
            markers,stat = alternative(groups,names,sp,seqs)
            if stage=="copy_challenge":
                folder, = (REC/"results").glob("R266-p?/"+case+".json")
                old = read(folder)
                if markers!=old["markers"] or src!=old["source"]:
                    raise ValueError("R266 not reproduced")
            unchanged = bool(control) and sorted(sorted(v) for _,v in control)==sorted(sorted(v) for v in markers)
            path = dest/(case+".json")
            write(path,markers)
            output.append(dict(stage=stage,case=case,condition=a["condition"],seed=a["seed"],taxa=len(taxa),
                 genes=len(seqs),status=a["status"],strict=len(control),**stat,
                 rescue=not control and stat["admissible"],same_markers=unchanged,
                 marker_list=digest(path),source=src))
    table(dest/"reach.tsv",output)
    print(Counter((r["stage"],r["status"],r["admissible"]) for r in output))
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset="exposed",clock=clock,
        source=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
