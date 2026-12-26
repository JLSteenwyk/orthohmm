"""R315. Locked R314 overlay on full R265 cases with control readbacks."""
import os
from statistics import mean
import sys

import numpy as np

import complete_bridge as method
import signed_transfer as old
from common import HERE,REC,WORKING,digest,read,write,timed,equivalent
from family_space import admissible
from panel import rows
from report import table
from signed_review import case as verify_case
from stress_cli import validate

CANDIDATE = "bridge_complete"
SHA = "b40e5eccd1ffedc1c6bda217bd42150660f17a6e1223b885b54ba5994514c787"


def eligible():
    selected = [r for r in rows(HERE/"R314_screen.tsv") if r["advance"]=="True"]
    if len(selected)!=1 or selected[0]["experiment"]!=CANDIDATE or selected[0]["split_lost_tp"]!="0":
        raise ValueError("Did not pass real screen")
    for name in ("ob","three","qfo"):
        f = REC/f"results/R314-{name}/verified.json"
        if read(f)["source"]!=digest(method.__file__):
            raise ValueError("Changed experiment")


def evaluate(root,raw,seq,g,prepared,control,*,bridge=None):
    cp = root/"out"/WORKING/"high_sensitivity_checkpoint"
    names,sp,*_ = old.trial.load_accuracy_checkpoint(cp)
    sp = np.asarray(sp,np.int32)
    ids = {k:i for i,k in enumerate(names)}
    if set(ids)!=set(prepared[3]) or len(ids)!=len(names):
        raise ValueError("Incomplete gene universe")
    store = old.trial.SequenceStore.from_fasta_directory(root/"input",sorted(p.name for p in (root/"input").iterdir()))
    lengths = np.zeros(len(g),np.int32)
    for _,k,v in store.get_gene_lengths():
        lengths[ids[k]] = v
    if np.any(lengths<1):
        raise ValueError("Missing lengths")
    hits,prior = old.inputs(root,seq,sp,lengths)
    h = old.trial.rec.evidence.leaders(sp,*prior)
    original = old.trial.rec.RecoveryPlan.prepare(sp,raw,seq,lengths,h,phylogenetic=False)
    united,_ = original.recover(seq)
    if not equivalent(old.trial.cores.separate_cores(united,sp,h),g):
        raise ValueError("Not a control")
    sizes,_,_,masks = old.composition(g,sp)
    f = method.parent.bridge.features(sp,g,admissible(g,raw,seq,seq),masks,sizes,lengths,hits,prior)
    comp = method.components(g,sp,h)
    plans = {tag:(groups,stats) for tag,groups,stats in method.factorial(g,sp,h,f,comp)}
    merged = plans["bridge_unsplit"][0]
    if bridge is not None and not np.array_equal(merged,bridge):
        raise ValueError("Changed bridge")
    new,meta = plans[CANDIDATE]
    test = (names,sp,(g,merged,new),dict(joins=meta["joins"],extra=meta["extra_pairs"],
                 splits=meta["splits"],projection="not_archived"))
    results = [dict(r,experiment=CANDIDATE if r["experiment"]==old.CHOICE else r["experiment"])
               for r in old.evaluate(test,prepared,control)]
    for row in results:
        row.pop("projection")
    return results,plans


def batch(index,items,clock):
    root = REC/f"results/R265-p{index}"
    meta = read(root/"verified.json")
    settings = read(root/"inputs.json")
    if (settings["binding"]!=SHA or settings["source"]!=digest(old.__file__)
            or settings["lib"]!=digest(REC/"spaced1.so") or settings["index"]!=index
            or any(digest(root/k)!=v for k,v in meta["files"].items())):
        raise ValueError("Wrong controls")
    controls = list(rows(root/"attempts.tsv"))
    scores = list(rows(root/"scores.tsv"))
    output = []
    for item,control in zip(items,controls,strict=True):
        name = item["parent"]
        folder = root/name
        path = root/("overlay_"+name)
        if name!=control["case"] or digest(folder/"audit.json")!=control["audit"]:
            raise ValueError("Unexpected labels")
        with timed(clock,name):
            prepared = old.sim_cli.case_inputs(item,old.ROOT.name)
            scores_here = {r["experiment"]:r for r in scores if r["seed"]==str(item["seed"])
                           and r["condition"]==item["condition"]}
            verify_case(folder,path,item,control,scores_here)
            with np.load(path/"projection.npz") as p:
                result,_ = evaluate(folder,p["pre"],p["primary"],p["control"],prepared,control,bridge=p["bridge"])
            expected = scores_here["bridge"]
            for k in ("tp","fp","fn","added_tp","added_fp"):
                if result[0][k]!=int(expected[k]):
                    raise ValueError("Changed bridge calls")
            output.extend(dict(seed=item["seed"],condition=item["condition"],**r) for r in result)
    return output


def summarize(scores):
    stats = []
    for condition in ("turnover","divergent_turnover"):
        for method_name in ("bridge",CANDIDATE):
            part = [r for r in scores if r["condition"]==condition and r["experiment"]==method_name]
            if len(part)!=10 or len({r["seed"] for r in part})!=10:
                raise ValueError("Missing histories")
            means = {k:mean(r[k] for r in part) for k in ("precision","recall","f1","d_precision","d_recall","d_f1")}
            counts = {k:sum(r[k] for r in part) for k in ("joins","splits","added_tp","added_fp","removed_fp","lost_tp")}
            stats.append(dict(condition=condition,experiment=method_name,complete=len(part),**means,**counts,
                         split_active=sum(r["splits"]>0 for r in part),bridge_active=sum(r["joins"]>0 for r in part),
                         protected=min(means[k] for k in ("d_precision","d_recall","d_f1"))>=0))
    return stats


def run(dest):
    eligible()
    validate()
    data = old.checked(SHA)
    dest.mkdir()
    clock,scores = {},[]
    for i in range(4):
        scores.extend(batch(i,data[i::4],clock))
    stats = summarize(scores)
    candidate = [r for r in stats if r["experiment"]==CANDIDATE]
    qualified = all(r["protected"] for r in candidate) and any(r["splits"] for r in candidate)
    table(dest/"scores.tsv",scores)
    table(dest/"summary.tsv",[dict(r,qualified=qualified and r["experiment"]==CANDIDATE) for r in stats])
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],clock=clock,dataset="stress",
          source=digest(__file__),policy=digest(method.__file__),inputs=SHA,
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
