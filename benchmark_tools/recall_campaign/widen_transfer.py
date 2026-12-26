"""R472. Unchanged Seq nomination on the 24- and 40-taxon turnover controls."""
import os
import sys

import numpy as np
import widen_stress as driver
import complete_panel as large
import signed_panel as medium
from common import HERE,REC,WORKING,digest,equivalent,labels,read,read_groups,task_cpus,timed,write
from copy_method import primary
from panel import rows
from partial_review import source
from report import table
from spaced_review import counts,partition

trial,sim,study = driver.trial,driver.sim,driver.study
model = study.model
CHOICE = "192:winner_0.75_any:congruent"


def lock():
    active, = (r for r in rows(HERE/"R470_decisions.tsv") if r["selected"]=="True")
    if (active["mode"]!="seq" or active["experiment"]!=CHOICE or active["advance"]!="True" or
            float(active["min_P"])<0 or float(active["d_mean"])<.002):
        raise ValueError("Unrecognized nomination")
    proofs = {}
    for tag in ("R470","R471"):
        for r in rows(HERE/(tag+"_jobs.tsv")):
            path = REC/f"results/{tag}-{r['dataset']}"
            rec = source(path,r["sha256"])
            if (rec["policy"]!=digest(model.__file__) or
                (rec["code"] if tag=="R470" else rec["screen"])!=digest(study.__file__)):
                raise ValueError("Changed policy")
            if tag=="R471" and (rec["source"]!=digest(driver.__file__) or
                       rec["scoring"]!=digest(driver.scoring.__file__)):
                raise ValueError("Changed simulation")
            proofs[r["dataset"]] = r["sha256"]
    if set(proofs)!={"ob","three","qfo","dev"}:
        raise ValueError("Incomplete screen")
    return dict(choice=CHOICE,source=digest(__file__),policy=digest(model.__file__),
                proofs=proofs,decision=digest(HERE/"R470_decisions.tsv"),lib=digest(REC/"spaced1.so"))


def select(g,sp,f,z):
    no_rival = (f["ratio"]>=.75)&(f["gap"]>0.)
    i = np.flatnonzero(no_rival)
    loc = model.lookup({"keys":z["k"]},f["key"][i])
    take = np.zeros(len(i),bool)
    take[:] = (z["peak"][loc]>=.15)&(z["conflict"][loc]==0)
    use = np.zeros(len(no_rival),bool)
    use[i[take]] = True
    sizes,_,_,masks = model.composition(g,sp)
    return model.match.assemble(f,use,False,g,sizes,masks)


def predict(root,dest):
    work = root/"out"/WORKING
    names,sp,*hits = trial.load_accuracy_checkpoint(work/"high_sensitivity_checkpoint")
    ids = {x:i for i,x in enumerate(names)}
    sp = np.asarray(sp,np.int32)
    store = trial.SequenceStore.from_fasta_directory(root/"input",sorted(p.name for p in (root/"input").iterdir()))
    lengths = np.zeros(len(ids),np.int32)
    for _,gene,n in store.get_gene_lengths():
        lengths[ids[gene]] = n
    if len(ids)!=len(names) or np.min(lengths)<1:
        raise ValueError("Wrong universe")
    (dest/"out"/WORKING).mkdir(parents=True)
    (dest/"metrics.json").symlink_to(root/"metrics.json")
    (dest/"out"/WORKING/"orthohmm_edges.txt").symlink_to(work/"orthohmm_edges.txt")
    raw,seq = primary(dest,names,sp,hits)
    hit,prior = sim.inputs(root,seq,sp,lengths)
    h = trial.rec.evidence.leaders(sp,*prior)
    plan = trial.rec.RecoveryPlan.prepare(sp,raw,seq,lengths,h,phylogenetic=False)
    combined,_ = plan.recover(seq)
    g = sim.compact(trial.cores.separate_cores(combined,sp,h))
    ctl = labels(read_groups(root/"out"/"orthohmm_orthogroups.txt",ids,named=True),len(ids))
    if not equivalent(ctl,g):
        raise ValueError("Control not reproduced")
    sizes,_,_,masks = model.composition(g,sp)
    f = sim.model.features(sp,g,sim.admissible(g,raw,seq,seq),masks,sizes,lengths,hit,prior)
    _,pairs = driver.scoring.links(g,sp,f)
    scores = driver.scoring.score(driver.previous.sequences(root,lengths),sp,np.sort(pairs),task_cpus(),(192,))
    z = model.extract(g,sp,f,[*prior,tuple(hit[k] for k in ("x","y","score"))],scores,192)
    new,_,count,joins = select(g,sp,f,z)
    path = dest/"placements.npz"
    np.savez_compressed(path,control=g,challenger=new)
    return ids,sp,g,new,dict(extra=count,joins=joins,products=len(pairs),projection=digest(path))


def score(root,dest,ctl,item,size):
    ids,sp,g,new,stats = predict(root,dest)
    if len(np.unique(sp))!=size or digest(item["truth"])!=item["truth_sha256"]:
        raise ValueError("Wrong input dimension or truth")
    truth = read(item["truth"])
    target = {tuple(sorted((ids[a],ids[b]))) for a,b in truth["ortholog_pairs"]}
    if len(target)!=truth["ortholog_pair_count"]:
        raise ValueError("Missing targets")
    before,after = partition(g,sp),partition(new,sp)
    if not before<=after or len(after-before)!=stats["extra"]:
        raise ValueError("Unexpected change")
    old,candidate = counts(before,target),counts(after,target)
    if any(abs(float(ctl[k])-v)>1e-14 for k,v in old.items()):
        raise ValueError("Control does not match")
    return dict(taxa=size,condition=ctl["condition"],seed=ctl["seed"],**candidate,**stats,
                **{"d_"+k:v-old[k] for k,v in candidate.items()})


def parent(i,size):
    if size==24:
        row, = (r for r in rows(HERE/"R265_jobs.tsv") if int(r["block"])==i)
        prior,guard = "R265",medium
    else:
        row, = (r for r in rows(HERE/"R316b_resources.tsv") if r["stage"]==f"p{i}")
        prior,guard = "R316",large
    path = REC/f"results/{prior}-p{i}"
    source(path,row["sha256"])
    manifest = read(path/"inputs.json")
    cases = guard.checked(manifest["binding"])
    if (len(cases)!=20 or manifest["index"]!=i or manifest["lib"]!=digest(REC/"spaced1.so")):
        raise ValueError("Changed generation")
    return path,row["sha256"],{r["parent"]:r for r in cases}


def run(dest,i):
    proof = lock()
    driver.scoring.validate()
    dest.mkdir()
    out,clock,parents = [],{},{}
    for size in (24,40):
        folder,stamp,items = parent(i,size)
        parents[str(size)] = stamp
        for ctl in rows(folder/"attempts.tsv"):
            name = ctl["case"]
            r = items.pop(name)
            if (r["seed"]!=int(ctl["seed"]) or r["condition"]!=ctl["condition"] or
                ctl["status"]!="complete" or ctl["mode"]!="seq" or
                digest(folder/name/"audit.json")!=ctl["audit"]):
                raise ValueError("Control or treatment changed")
            with timed(clock,name):
                out.append(score(folder/name,dest/name,ctl,r,size))
    if len(out)!=10 or proof!=lock():
        raise ValueError("Changed eligibility")
    table(dest/"scores.tsv",out)
    write(dest/"verified.json",dict(dataset=f"p{i}",job=os.environ["SLURM_JOB_ID"],clock=clock,
          lock=proof,parents=parents,files={"scores.tsv":digest(dest/"scores.tsv")}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1],int(sys.argv[2]))
