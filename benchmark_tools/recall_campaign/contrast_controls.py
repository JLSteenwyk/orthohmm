"""R447. Fresh reference CLI and site-rule predictions on every new case."""
import os
import shutil
import sys
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

import contrast_challenge as design
from common import REC,WORKING,PHY,digest,labels,read,task_cpus,timed,write
from partial_review import source
from report import table
from stress_cli import classify_failure,validate

choice = design.review.trial
trial = choice.trial
prior = choice.prior
tree = trial.tree
study = trial.controls.study
sim_cli = study.sim_cli


def inputs(size,i):
    label = f"x{size}p{i}"
    folder = REC/f"results/R446-{label}"
    stamp = source(folder)
    seed = design.SEEDS[size][i]
    root = design.panel.ROOT/str(seed)
    cases = stamp["cases"]
    if (stamp["dataset"]!=label or stamp["policy"]!=design.ready() or stamp["model"]!="JTT+G4"
          or stamp["shape"]!=.75 or [r["condition"] for r in cases]!=list(design.panel.RATES)):
        raise ValueError("Unknown materialization")
    for item in cases:
        if (item["seed"]!=seed or item["taxa"]!=size or item["history"]!=digest(root/"histories.json")
              or item["tree"]!=digest(root/"species.nwk") or item["truth_sha256"]!=digest(item["truth"])
              or item["parent"]!=f"{item['condition']}_{seed}"):
            raise ValueError("Invalid ancestry")
    study.paired(*(read(r["truth"]) for r in cases))
    return cases,digest(folder/"verified.json")


def prepare(root,dest,records):
    files,seqs,species,_,_,names,sp,part,_ = prior.load(root)
    n = len(names)
    ids = {g:i for i,g in enumerate(names)}
    out = root/"out"
    work = out/WORKING
    g = prior.projected_groups(root,ids)
    native = prior.native_pairs(out/PHY/"orthohmm_pairwise_orthologs.tsv",ids,sp)
    can = labels(part,n)
    identifiers,taxa,*hits = prior.trial.load_accuracy_checkpoint(work/"high_sensitivity_checkpoint")
    if list(identifiers)!=names or not np.array_equal(taxa,sp):
        raise ValueError("Different hit universe")
    (dest/"out"/WORKING).mkdir(parents=True)
    (dest/"metrics.json").symlink_to(root/"metrics.json")
    (dest/"out"/WORKING/"orthohmm_edges.txt").symlink_to(work/"orthohmm_edges.txt")
    pre,_ = prior.primary(dest,names,sp,hits)
    families = tree.isolated(pre,can,sp,1000)
    write(dest/"records.json",families)
    d = SimpleNamespace(n=n,names=names,sp=sp,root=root,out=out,ids=ids,can=can,pre=pre)
    if families:
        guide = tree.parse_species_tree(out/PHY/"species_tree.rooted.nwk",files)
        manifest = read(REC/"results/R349-qfo/verified.json")
        aligner,builder = manifest["aligner"],shutil.which("FastTree")
        if digest(aligner)!=manifest["aligner_sha"] or digest(builder)!=manifest["builder_sha"]:
            raise ValueError("Wrong tree tools")
        config = tree.PhylogenyConfig(mode="reconcile",species_tree=str(guide.path),aligner=aligner,
                    tree_builder=builder,root_duplication_rule="species_overlap",pair_orthology_rule="positive_paralogy")
        stats = tree.job(config,"R442",dest,guide,species,d,seqs,families,task_cpus())
        if stats["n_cached"] or stats["n_families"]!=len(families):
            raise ValueError("Cached or incomplete tree inference")
        write(dest/"tree_counts.json",stats)
    np.savez_compressed(dest/"projection.npz",original=g,native=native)
    records.append(dict(case=dest.name,parents=len(families),genes=n,eligible=sum(map(len,families))))
    table(dest.parent/"attempts.tsv",records)


def exercise(place,item,build,clock,created):
    prepared = sim_cli.case_inputs(item,"bursts")
    name = item["parent"]
    path = place/name/"phy"
    path.parent.mkdir()
    fallback = sim_cli.sim.failure
    with timed(clock,"cli_"+name),patch.object(sim_cli.sim,"failure",
            lambda code,log:classify_failure(code,log,fallback)):
        control = sim_cli.run_arm(path,"phy",prepared,build)
        write(path/"status.json",control)
    details = choice.predecessor.previous.audit.tag(item)
    progress = dict(**details,status=control["status"],wall_s=control["wall_s"],cpu_s=control["cpu_s"],
                    max_process_kib=control["max_process_kib"],sha=digest(path/"status.json"),
                    command=digest(path/"command.json"),log=digest(path/"native.log"))
    if control["status"]!="complete":
        return progress,[]
    with timed(clock,"trees_"+name):
        prepare(path,place/"trees"/name,created)
    with timed(clock,"decision_"+name):
        values = choice.predict(path,place/"trees"/name,place/name)
    progress.update(values[-1])
    return progress,[dict(**details,**r) for r in trial.previous.score(values,item,control)]


def run(dest,size,i):
    if task_cpus()!=4:
        raise ValueError("Expected four CPUs")
    cores = sim_cli.sim.pin_cores(4)
    build = validate()
    cases,stamp = inputs(size,i)
    dest.mkdir()
    clock,attempts,scores,created = {},[],[],[]
    for item in cases:
        a,b = exercise(dest,item,build,clock,created)
        attempts.append(a)
        scores.extend(b)
    if (cases,stamp)!=inputs(size,i) or validate()!=build:
        raise ValueError("Upstream change")
    table(dest/"attempts.tsv",attempts)
    if scores:
        table(dest/"scores.tsv",scores)
    files = {str(f.relative_to(dest)):digest(f) for f in dest.rglob("*") if f.is_file()
             and not f.is_symlink() and (len(f.relative_to(dest).parts)<=2 or
             f.name in ("calls.npz","projection.npz","records.json","status.json","tree_counts.json"))}
    write(dest/"verified.json",dict(dataset=f"x{size}p{i}",job=os.environ["SLURM_JOB_ID"],clock=clock,
          cores=cores,code=digest(__file__),source=stamp,choice=choice.lock(),files=files))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1],int(sys.argv[2]),int(sys.argv[3]))
