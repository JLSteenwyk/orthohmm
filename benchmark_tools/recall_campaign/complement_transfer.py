"""R410. Exercise the prespecified combination on actual inferred, not true, families."""
import os
import shutil
import sys
from types import SimpleNamespace

import numpy as np

# Legacy benchmark imports alter sys.path; keep marker code from this campaign.
import context_replication as controls
import complement_replay as method
from common import HERE,REC,PHY,WORKING,digest,labels,read,task_cpus,timed,write
from panel import rows
from partial_review import source
from report import table

previous = controls.study.decision
prior = previous.prior
tree = method.tree
SIZES = (16,20,48,56)


def bind():
    proof = method.lock()
    jobs = list(rows(HERE/"R409_jobs.tsv"))
    if sorted(r["dataset"] for r in jobs)!=["ob","qfo","three"]:
        raise ValueError("Incomplete replay")
    for r in jobs:
        path = REC/f"results/R409-{r['dataset']}"
        if source(path,r["sha256"])["lock"]!=proof:
            raise ValueError("Lock changed")
    return dict(replay=proof,receipts=digest(HERE/"R409_jobs.tsv"),code=digest(__file__),
                controls=digest(controls.__file__),protocol=digest(controls.study.__file__))


def inputs(size,i):
    tag = f"x{size}p{i}"
    if size in controls.SEEDS:
        label = "R367b"
        items,proof = controls.inputs(size,i)
        key = "inputs"
    else:
        label = "R371"
        items = controls.study.check(size,i)
        proof = digest(REC/f"results/R370-{tag}/verified.json")
        key = "generation"
    job, = (r for r in rows(HERE/f"{label}_jobs.tsv") if r["dataset"]==tag)
    folder = REC/f"results/{label}-{tag}"
    data = source(folder,job["sha256"])
    if data[key]!=proof:
        raise ValueError("Different histories")
    return items,folder,job["sha256"]


def predict(root,dest):
    files,seqs,species,_,_,names,sp,groups,_ = prior.load(root)
    n = len(names)
    ids = {x:i for i,x in enumerate(names)}
    out = root/"out"
    work = out/WORKING
    g = prior.projected_groups(root,ids)
    native = prior.native_pairs(out/PHY/"orthohmm_pairwise_orthologs.tsv",ids,sp)
    can = labels(groups,n)
    identifiers,taxa,*hits = prior.trial.load_accuracy_checkpoint(work/"high_sensitivity_checkpoint")
    if list(identifiers)!=names or not np.array_equal(taxa,sp):
        raise ValueError("Different search")
    (dest/"out"/WORKING).mkdir(parents=True)
    (dest/"metrics.json").symlink_to(root/"metrics.json")
    (dest/"out"/WORKING/"orthohmm_edges.txt").symlink_to(work/"orthohmm_edges.txt")
    pre,_ = prior.primary(dest,names,sp,hits)
    records = tree.isolated(pre,can,sp,1000)
    write(dest/"records.json",records)
    d = SimpleNamespace(n=n,names=names,sp=sp,root=root,out=out,ids=ids,can=can,pre=pre)
    meta = dict(genes=n,parents=len(records),selected=sum(map(len,records)))
    if records:
        guide = tree.parse_species_tree(out/PHY/"species_tree.rooted.nwk",files)
        toolchain = read(REC/"results/R349-qfo/verified.json")
        aligner,builder = toolchain["aligner"],shutil.which("FastTree")
        if digest(aligner)!=toolchain["aligner_sha"] or digest(builder)!=toolchain["builder_sha"]:
            raise ValueError("Wrong aligner or tree builder")
        config = tree.PhylogenyConfig(mode="reconcile",species_tree=str(guide.path),aligner=aligner,
                 tree_builder=builder,root_duplication_rule="species_overlap",pair_orthology_rule="positive_paralogy")
        stats = tree.job(config,method.RULE,dest,guide,species,d,seqs,records,task_cpus())
        if stats["n_cached"] or stats["n_families"]!=len(records):
            raise ValueError("Unexpected family reuse")
    result = method.project(d,seqs,species,[(dest,records)],g,native,hits)
    meta.update(method.record(dest,g,native,result))
    after,extra = result[:2]
    return ids,native,g,after,extra,meta


def run(dest,index):
    policy = bind()
    clock,attempts,results,receipts,files = {},[],[],{},[]
    dest.mkdir()
    for size in SIZES:
        items,folder,stamp = inputs(size,index)
        receipts[str(size)] = stamp
        for item in items:
            name = item["parent"]
            root = folder/name/"phy"
            control = read(root/"status.json")
            tag = dict(taxa=size,condition=item["condition"],seed=item["seed"],case=name)
            attempts.append(dict(**tag,status=control["status"]))
            if control["status"]!="complete":
                continue
            work = dest/name
            with timed(clock,name):
                outcome = predict(root,work)
                attempts[-1].update(outcome[-1])
                results.extend(dict(**tag,**r) for r in previous.score(outcome,item,control))
            files.extend(str(p.relative_to(dest)) for p in work.iterdir() if p.is_file() and not p.is_symlink())
    if bind()!=policy or len(attempts)!=8:
        raise ValueError("Incomplete transfer panel")
    table(dest/"attempts.tsv",attempts)
    table(dest/"scores.tsv",results)
    write(dest/"verified.json",dict(dataset=f"p{index}",job=os.environ["SLURM_JOB_ID"],clock=clock,
            lock=policy,controls=receipts,files={f:digest(dest/f) for f in [*files,"attempts.tsv","scores.tsv"]}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1],int(sys.argv[2]))
