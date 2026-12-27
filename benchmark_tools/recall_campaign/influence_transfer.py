"""R580. Locked Seq perturbations on heterogeneous, previously exposed large histories."""
import os
import sys
import time

import numpy as np

import simulate_influence as si
import widen_transfer as histories
from common import HERE,REC,WORKING,digest,equivalent,labels,read,read_groups,timed,write
from panel import rows
from report import table

trial,ti = si.trial,si.ti
CODES = {"rank1":"rank1.drop.primary.all", "cheap":"targeted.drop.only.all"}


def protocol():
    proof = {}
    for source,experiment in (("rank1","R575"),("cheap","R579")):
        path = REC/f"results/{experiment}-dev"
        stamp = digest(path/"verified.json")
        data = read(path/"verified.json")
        entry, = rows(HERE/f"{experiment}_jobs.tsv")
        if (entry["sha256"]!=stamp or data["policies"]!={"seq":CODES[source]}
                or si.locked(source)!=data["policies"] or data["code"]!=digest(si.__file__)
                or any(digest(path/k)!=v for k,v in data["files"].items())):
            raise ValueError("Nomination changed")
        summary = list(rows(path/"strata.tsv"))
        if (len(summary)!=14 or any(v["passed"]!="True" for v in summary)
                or {v["stage"] for v in summary if int(v["active"])}!={"dev","validation"}):
            raise ValueError("Exposed history guard failed")
        proof[experiment] = stamp
    return proof


def prior(root,dest):
    directory = root/"out"/WORKING
    names,taxa,*hits = trial.load_accuracy_checkpoint(directory/"high_sensitivity_checkpoint")
    initial = tuple(np.asarray(v) for v in hits)
    sp = np.asarray(taxa,np.int32)
    ids = {x:i for i,x in enumerate(names)}
    store = trial.SequenceStore.from_fasta_directory(root/"input",sorted(p.name for p in (root/"input").iterdir()))
    length = np.zeros(len(names),np.int32)
    for _,gene,n in store.get_gene_lengths():
        length[ids[gene]] = n
    if len(ids)!=len(names) or np.min(length)<1:
        raise ValueError("Incomplete gene space")
    (dest/"out"/WORKING).mkdir(parents=True)
    (dest/"metrics.json").symlink_to(root/"metrics.json")
    (dest/"out"/WORKING/"orthohmm_edges.txt").symlink_to(directory/"orthohmm_edges.txt")
    raw,seq = histories.primary(dest,names,sp,initial)
    genes,masks = trial.rec.representatives(seq,sp,length)
    targeted,_ = trial.mt.search(store,ids,sp,genes,masks,"BLOSUM62",1e-4,si.task_cpus())
    h = trial.rec.evidence.leaders(sp,initial,targeted)
    plan = trial.rec.RecoveryPlan.prepare(sp,raw,seq,length,h,phylogenetic=False)
    combined,_ = plan.recover(seq)
    g = ti.compact(trial.cores.separate_cores(combined,sp,h))
    ctl = labels(read_groups(root/"out"/"orthohmm_orthogroups.txt",ids,named=True),len(ids))
    if not equivalent(g,ctl):
        raise ValueError("Control not reproduced")
    return ids,sp,g,seq,h,length


def predict(root,dest,fn):
    ids,sp,g,seq,h,length = prior(root,dest)
    proposal = {"control":g}
    stats = {}
    for name,code in CODES.items():
        domain = code.split(".")[0]
        initial,hits,cost = si.signals(domain,root,seq,sp,length,h,fn)
        wall,cpu = time.monotonic(),time.process_time()
        after = si.infer(code,"seq",sp,g,seq,seq,initial,hits)
        if not ti.stable(after,g).all():
            raise ValueError("Non-additive intervention")
        proposal[name] = after
        stats[name] = dict(**cost,project_wall=time.monotonic()-wall,project_cpu=time.process_time()-cpu)
    np.savez_compressed(dest/"groups.npz",**proposal)
    return ids,sp,proposal,stats


def contrast(base,new,target):
    if not base<=new:
        raise ValueError("Lost a control pair")
    counts = histories.counts
    before,after = counts(base,target),counts(new,target)
    extra = new-base
    tp,fp = len(extra&target),len(extra-target)
    if tp!=after["tp"]-before["tp"] or fp!=after["fp"]-before["fp"]:
        raise ValueError("Mismatched call increments")
    return dict(**after,added_tp=tp,added_fp=fp,lost_tp=0,removed_fp=0,
           marginal=tp/(tp+fp) if tp+fp else None,**{"d_"+k:v-before[k] for k,v in after.items()})


def run(dest,i):
    ti.validate()
    lock = protocol()
    fn = si.bind()
    dest.mkdir()
    output,parents,clock = [],{},{}
    for size in (24,40):
        folder,stamp,items = histories.parent(i,size)
        parents[str(size)] = stamp
        for ctl in rows(folder/"attempts.tsv"):
            name = ctl["case"]
            r = items.pop(name)
            path = folder/name
            if (r["seed"]!=int(ctl["seed"]) or r["condition"]!=ctl["condition"]
                    or ctl["status"]!="complete" or ctl["mode"]!="seq" or digest(path/"audit.json")!=ctl["audit"]):
                raise ValueError("Unmatched roster")
            with timed(clock,name):
                ids,sp,data,cost = predict(path,dest/name,fn)
                if len(np.unique(sp))!=size or digest(r["truth"])!=r["truth_sha256"]:
                    raise ValueError("Unmatched sample")
                truth = read(r["truth"])
                target = {tuple(sorted((ids[a],ids[b]))) for a,b in truth["ortholog_pairs"]}
                base = histories.partition(data["control"],sp)
                original = histories.counts(base,target)
                if len(target)!=truth["ortholog_pair_count"] or any(abs(v-float(ctl[k]))>1e-14 for k,v in original.items()):
                    raise ValueError("Incorrect control")
                for code in CODES:
                    scores = contrast(base,histories.partition(data[code],sp),target)
                    output.append(dict(taxa=size,condition=ctl["condition"],seed=ctl["seed"],policy=code,
                        **scores,**cost[code],projection=digest(dest/name/"groups.npz")))
    if len(output)!=20 or len(clock)!=10 or protocol()!=lock:
        raise ValueError("Control challenge incomplete")
    table(dest/"cases.tsv",output)
    ti.validate()
    write(dest/"verified.json",dict(dataset=f"p{i}",job=os.environ["SLURM_JOB_ID"],clock=clock,
          lock=lock,parents=parents,code=digest(__file__),files={"cases.tsv":digest(dest/"cases.tsv")}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1],int(sys.argv[2]))
