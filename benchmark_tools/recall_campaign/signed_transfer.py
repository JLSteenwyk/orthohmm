"""R265. Fresh R138 Seq outputs, bridge and one preselected signed contrast."""
import os
import sys

import numpy as np

from signed_panel import ROOT,CHOICE,TAXA,checked,sealed
from signed_small import proposals,screen,inputs,trial
from common import HERE,REC,WORKING,digest,equivalent,labels,read,read_groups,task_cpus,timed,write
from copy_method import primary
from family_space import compact,admissible
from report import table
from scores import group_stats
from scope import composition
from stress_cli import validate
import sim_cli


def predict(root,dest,taxa):
    dest.mkdir()
    clock = {}
    with timed(clock,"replay"):
        work = root/"out"/WORKING
        names,sp,*hits = trial.load_accuracy_checkpoint(work/"high_sensitivity_checkpoint")
        ids = {g:i for i,g in enumerate(names)}
        sp = np.asarray(sp,np.int32)
        if not np.array_equal(np.unique(sp),np.arange(taxa)) or len(ids)!=len(names):
            raise ValueError("Changed coordinates")
        store = trial.SequenceStore.from_fasta_directory(root/"input",sorted(p.name for p in (root/"input").iterdir()))
        lengths = np.zeros(len(ids),np.int32)
        for _,name,size in store.get_gene_lengths():
            lengths[ids[name]] = size
        if np.any(lengths<=0):
            raise ValueError("Missing lengths")
        # No writes inside the original inference directory.
        (dest/"out"/WORKING).mkdir(parents=True)
        (dest/"metrics.json").symlink_to(root/"metrics.json")
        (dest/"out"/WORKING/"orthohmm_edges.txt").symlink_to(work/"orthohmm_edges.txt")
        raw,seq = primary(dest,names,sp,hits)
        original = labels(read_groups(root/"out/orthohmm_orthogroups.txt",ids,named=True),len(ids))
    with timed(clock,"query"):
        hit,prior = inputs(root,seq,sp,lengths)
        h = trial.rec.evidence.leaders(sp,*prior)
        original_plan = trial.rec.RecoveryPlan.prepare(sp,raw,seq,lengths,h,phylogenetic=False)
        combined,_ = original_plan.recover(seq)
        g = compact(trial.cores.separate_cores(combined,sp,h))
        if not equivalent(g,original):
            raise ValueError("Failed to reproduce the recovered partition")
    with timed(clock,"bridge"):
        sizes,_,_,masks = composition(g,sp)
        f = screen.bridge.features(sp,g,admissible(g,raw,seq,seq),masks,sizes,lengths,hit,prior)
        (use,veto), = [(a,b) for tag,a,b in screen.bridge.policies(f) if tag==screen.JOIN]
        joined,touched,extra,count = screen.bridge.assemble(f,use,veto,g,sizes,masks)
    with timed(clock,"signed"):
        details = proposals(g,sp,h)
        selection, = [(tag,k) for tag,k in screen.choices(details) if "bridge_"+tag==CHOICE]
        (_,candidate,stats), = screen.partitions(g,details["signs"],joined,touched,[selection])
    path = dest/"projection.npz"
    np.savez_compressed(path,pre=raw,primary=seq,control=g,bridge=joined,signed=candidate,**details)
    record = dict(clock=clock,joins=count,extra=extra,**stats,choice=CHOICE,projection=digest(path),
                  source=digest(__file__),metrics=digest(root/"metrics.json"),evidence=digest(REC/"spaced1.so"))
    write(dest/"projection.json",record)
    return names,sp,(g,joined,candidate),record


def pairs(g,sp):
    grouped = np.argsort(g,kind="stable")
    boundaries = np.flatnonzero(np.diff(g[grouped]))+1
    result = []
    for item in np.split(grouped,boundaries):
        if len(item)>1:
            x,y = np.triu_indices(len(item),1)
            a,b = item[x],item[y]
            ok = sp[a]!=sp[b]
            result.append(a[ok]*len(g)+b[ok])
    return np.sort(np.concatenate(result+[np.empty(0,np.int64)]))


def evaluate(data,prepared,control):
    names,sp,(g,joined,candidate),stats = data
    ids = {v:i for i,v in enumerate(names)}
    n = len(ids)
    _,truth,_,owners,_ = prepared
    if set(ids)!=set(owners):
        raise ValueError("Wrong labels")
    target = np.array(sorted(min(ids[a],ids[b])*n+max(ids[a],ids[b]) for a,b in truth["ortholog_pairs"]),np.int64)
    before = pairs(g,sp)
    bridge = pairs(joined,sp)
    after = pairs(candidate,sp)
    if (len(bridge)-len(before)!=stats["extra"] or not np.isin(before,bridge).all()
            or not np.isin(after,bridge).all() or not np.isin(np.setdiff1d(bridge,before),after).all()):
        raise ValueError("Violation of split boundaries")
    base = trial.summary(before,target)
    if any(abs(float(control[k])-v)>1e-14 for k,v in base.items()):
        raise ValueError("Failed independent baseline")
    for label,new,calls in (("bridge",joined,bridge),(CHOICE,candidate,after)):
        metrics = trial.summary(calls,target)
        added,lost = np.setdiff1d(calls,before),np.setdiff1d(before,calls)
        tp,miss = int(np.isin(added,target).sum()),int(np.isin(lost,target).sum())
        if metrics["tp"]!=base["tp"]+tp-miss:
            raise ValueError("Incorrect transfer counts")
        yield dict(experiment=label,joins=stats["joins"],splits=stats["splits"] if label==CHOICE else 0,
                   added_tp=tp,added_fp=len(added)-tp,lost_tp=miss,removed_fp=len(lost)-miss,
                   marginal_precision=tp/len(added) if len(added) else None,**group_stats(new,sp),
                   **metrics,**{"control_"+k:v for k,v in base.items()},
                   **{"d_"+k:v-base[k] for k,v in metrics.items()},projection=stats["projection"])


def pilot(dest):
    validate()
    sealed()
    prior = REC/"results/R196c-pilot"
    original = read(prior/"verified.json")
    row = read(REC/"simulation/stress/verified.json")["datasets"][0]
    if row["seed"]!=73261701 or original["seed"]!=row["seed"]:
        raise ValueError("Only earlier development data")
    data = predict(prior,dest,16)
    old = prior/"projection.npz"
    if digest(old)!=original["projection"]["projection"]:
        raise ValueError("Previous results changed")
    with np.load(old) as p:
        if not equivalent(data[2][1],p["trial"]):
            raise ValueError("R196c bridge mismatch")
    records = list(evaluate(data,sim_cli.case_inputs(row,"stress"),original["primary"]))
    table(dest/"scores.tsv",records)
    write(dest/"verified.json",dict(dataset="pilot",job=os.environ["SLURM_JOB_ID"],source=digest(__file__),
          files={p.name:digest(p) for p in dest.iterdir() if p.is_file() and not p.is_symlink()}))


def run(index,sha):
    if task_cpus()!=4:
        raise ValueError("Four cores per block required")
    cpus = sim_cli.sim.pin_cores(4)
    build = validate()
    subset = checked(sha)[index::4]
    dest = REC/f"results/R265-p{index}"
    dest.mkdir()
    write(dest/"inputs.json",dict(job=os.environ["SLURM_JOB_ID"],index=index,cpus=cpus,binding=sha,
                     source=digest(__file__),rule=CHOICE,lib=digest(REC/"spaced1.so")))
    clock = {}
    attempts,results = [],[]
    for r in subset:
        prepared = sim_cli.case_inputs(r,ROOT.name)
        name = prepared[0]
        root = dest/name
        case = dict(seed=r["seed"],condition=r["condition"])
        with timed(clock,"seq_"+name):
            ctl = sim_cli.run_arm(root,"seq",prepared,build)
            attempts.append(dict(**case,**ctl,audit=digest(root/"audit.json")))
        with timed(clock,"projection_"+name):
            model = predict(root,dest/("overlay_"+name),TAXA)
        with timed(clock,"score_"+name):
            results.extend(dict(**case,**k) for k in evaluate(model,prepared,ctl))
    table(dest/"attempts.tsv",attempts)
    table(dest/"scores.tsv",results)
    validate()
    checked(sha)
    write(dest/"verified.json",dict(dataset=f"p{index}",job=os.environ["SLURM_JOB_ID"],
          clock=clock,files={p.name:digest(p) for p in dest.iterdir() if p.is_file()}))


if __name__=="__main__":
    if sys.argv[1]=="pilot":
        pilot(REC/"results"/sys.argv[2])
    else:
        run(int(sys.argv[1]),sys.argv[2])
