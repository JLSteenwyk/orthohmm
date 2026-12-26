"""R293-4. Transfer frozen C+N onto exposed yeast and independently audited marker rescues."""
import os
from pathlib import Path
import shutil
import sys
from types import SimpleNamespace

import numpy as np
import consensus_corner as cc
from consensus_corner import cm
from combined_yeast import groups
from common import ARCHIVE,REC,WORKING,PHY,read,write,digest,task_cpus,timed
from copy_yeast import inputs,yc
from large_corners import trial,paired,source,verified,SHARDS
from panel import rows
from report import table


def launch():
    cm.driver.validate()
    cm.set_num_threads(task_cpus())
    receipt = {}
    for name in ("ob","three","qfo"):
        folder = REC/f"results/R292-{name}"
        value = source(folder)
        if (value["source"]!=digest(cc.__file__) or value["binary"]!=digest(os.environ["MCL_BIN"])
                or value["dataset"]!=name):
            raise ValueError("Not the verified C+N workflow")
        receipt[name] = digest(folder/"verified.json")
    return receipt


def prior(d,files,g,seq,hits):
    active = (np.bincount(d.can)[d.can]==1)&(np.bincount(d.pre)[d.pre]>1)
    if not active.any():
        return None
    db = cm.data(list(d.ids),d.root)
    store = cm.trial.SequenceStore.from_fasta_directory(d.root/"input",files)
    genes,masks = cm.trial.rec.representatives(seq,d.sp,db.lengths)
    extra,count = cm.trial.mt.search(store,d.ids,d.sp,genes,masks,"BLOSUM62",1e-4,task_cpus())
    metrics = read(d.root/"metrics.json")["counts"]
    if (metrics["recovery_candidates"]!=count or metrics["recovery_significant_hits"]!=len(extra[0])):
        raise ValueError("Recovery scan differs")
    return cm.trial.rec.evidence.leaders(d.sp,hits,extra)


def infer(d,plan,folder,files):
    if not plan:
        return None,0
    seqs,species = cm.pipeline._load_sequence_data(str(d.root/"input"),files)
    tree = cm.pipeline.parse_species_tree(d.out/PHY/"species_tree.rooted.nwk",files)
    famsa = ARCHIVE.parent.parent/"SOFTWARE/famsa_v2.5.2/famsa"
    builder = Path(shutil.which("FastTree"))
    previous = read(REC/"results/R219-qfo/inputs.json")
    if previous["aligner"]!=digest(famsa) or previous["builder"]!=digest(builder):
        raise ValueError("Different tree tools")
    config = cm.pipeline.PhylogenyConfig(mode="reconcile",species_tree=str(tree.path),aligner=str(famsa),
            tree_builder=str(builder),root_duplication_rule="species_overlap",
            pair_orthology_rule="positive_paralogy",species_tree_rooting="min_variance")
    write(folder/"roster.json",plan)
    count,trees = cm.driver.infer(d,plan,folder,config,tree,seqs,species,task_cpus(),("C2",))
    if count!=len(plan):
        raise ValueError("Inconsistent count")
    return dict(np.load(folder/"C2.npz")),trees


def project(root,path,stamp,folder):
    folder.mkdir()
    if digest(path)!=stamp:
        raise ValueError("Projection changed")
    out = root/"out"
    names,sp,*hits = cm.trial.load_accuracy_checkpoint(out/WORKING/"high_sensitivity_checkpoint")
    ids = {k:i for i,k in enumerate(names)}
    with np.load(path) as z:
        cc.agree(names,z["names"],"gene labels")
        if len(ids)!=len(names):
            raise ValueError("Repeated labels")
        g,native,seq = z["original"],z["native"],z["sequence"]
        d = SimpleNamespace(ids=ids,n=len(ids),out=out,root=root,sp=np.asarray(sp,np.int32),
                            can=z["candidate"],pre=z["previous"])
    cc.agree(g,cm.projected_groups(root,ids),"membership")
    cc.agree(native,cm.trial.native_pairs(out/PHY/"orthohmm_pairwise_orthologs.tsv",ids,d.sp),"pairs")
    files = sorted(k.name for k in (root/"input").iterdir())
    h = prior(d,files,g,seq,hits)
    plan,detail = cc.partition(d,g,h,folder)
    tree,count = infer(d,plan,folder,files)
    pred,arms,stats = cc.decide(g,native,d.sp,h,tree,cc.mapping(d))
    result = folder/"cn.npz"
    np.savez_compressed(result,groups=pred,**arms)
    info = dict(parent=stamp,projection=digest(result),genes=d.n,trees=count,**detail,**stats,
                **{k+"_calls":len(v) for k,v in arms.items()})
    return names,g,native,pred,arms,info


def intervals(dest,scores):
    boot = yc.paired_bootstrap(scores,baseline="recovery",replicates=20000,seed=61125)
    results = []
    for key,result in boot["comparisons"]["CN"].items():
        a,b = (scores[t]["metrics"][key] for t in ("recovery","CN"))
        if abs(result["difference_percentage_points"]/100-(b-a))>1e-14:
            raise ValueError("Inconsistent bootstrap")
        lo,hi = result["paired_95_percent_ci"]
        results.append(dict(experiment="CN",metric=key,control=a,candidate=b,delta=b-a,
                            low=lo/100,high=hi/100,nonnegative=b>=a))
    if len(results)!=3:
        raise ValueError("Missing metrics")
    table(dest/"contrast.tsv",results)
    return all(r["nonnegative"] for r in results)


def yeast(dest,clock):
    root = REC/"confirmation/R140-ygob-phy"
    saved = REC/"results/R255-ygob"
    with timed(clock,"predict"):
        receipt = inputs(root)
        manifest = source(saved)
        if read(saved/"inputs.json")["receipt"]!=receipt:
            raise ValueError("Mismatched input")
        name = "copy_projection.npz"
        names,g,_,pred,arms,info = project(root,saved/name,manifest["files"][name],dest/"ygob")
    with timed(clock,"score"):
        _,_,_,_,pillars,universe = yc.ygob.preflight(ARCHIVE)
        ref = REC/"results/R158-ygob"
        prev = ref/"phy_pillars.json"
        if digest(prev)!=read(ref/"verified.json")["files"][prev.name]:
            raise ValueError("Prior results changed")
        known = yc.membership(pillars)
        truth = yc.projected(pillars,universe)
        before = yc.projected(groups(names,g),known)
        data,scores = [],{}
        for key,assignment in (("recovery",g),("CN",pred)):
            calls = groups(names,assignment)
            result = yc.score_groups(calls,pillars,universe)
            if (yc.ygob.assess(calls,pillars,universe)!={k:v for k,v in result.items() if k!="records"}
                    or set(yc.membership(calls))!=universe):
                raise ValueError("Inconsistent score")
            gain = yc.change(truth,before,yc.projected(calls,known))
            if gain["lost_tp"] or gain["removed_fp"]:
                raise ValueError("Not additive")
            scores[key] = result
            data.append(dict(experiment=key,**result["metrics"],**result["counts"],groups=len(calls),
                             singletons=sum(len(v)==1 for v in calls.values()),**gain))
        if scores["recovery"]!=read(prev)["recovery"]:
            raise ValueError("Wrong control")
        table(dest/"scores.tsv",data)
        write(dest/"pillars.json",scores)
    with timed(clock,"bootstrap"):
        passed = intervals(dest,scores) and len(arms["C"])>0
        table(dest/"checks.tsv",[dict(case="ygob",**info,passed=passed)])
    return dict(projection=digest(saved/"verified.json"),baseline=digest(prev),passed=passed)


def evaluate(record,ref,names,native,arms,old):
    if digest(record["truth"])!=record["truth_sha256"]:
        raise ValueError("Changed simulation reference")
    truth = read(record["truth"])
    n = len(names)
    ids = {k:i for i,k in enumerate(names)}
    target = np.array(sorted({min(ids[a],ids[b])*n+max(ids[a],ids[b]) for a,b in truth["ortholog_pairs"]}),np.int64)
    if len(target)!=truth["ortholog_pair_count"]:
        raise ValueError("Inconsistent reference")
    baseline = trial.summary(native,target)
    if any(float(ref["control_"+k])!=v for k,v in baseline.items()):
        raise ValueError("Wrong conditional control")
    for tag,extra in arms.items():
        calls = np.sort(np.r_[native,extra])
        score = trial.summary(calls,target)
        if tag=="N" and any(float(old[k])!=v for k,v in score.items()):
            raise ValueError("Wrong N activation")
        if np.any(np.diff(calls)<=0) or score["tp"]+score["fp"]!=len(calls):
            raise ValueError("Non-additive calls")
        yield dict(case=record["parent"],condition=ref["condition"],seed=ref["seed"],experiment=tag,
                   **score,**{"d_"+k:v-baseline[k] for k,v in score.items()},added=len(extra))


def summarize(data):
    result = []
    for cond in sorted({r["condition"] for r in data}):
        test = [r for r in data if r["condition"]==cond]
        seeds = {t["seed"] for t in test}
        counts = {k:sum(t["experiment"]==k and t["added"]>0 for t in test) for k in ("C","N","CN")}
        for k in counts:
            sel = [t for t in test if t["experiment"]==k]
            if len(sel)!=len(seeds) or {t["seed"] for t in sel}!=seeds:
                raise ValueError("Not paired")
            summary = paired(k,cond,sel)
            d = {r["metric"]:r["delta"] for r in summary}
            ok = (k=="CN" and all(counts.values()) and min(r["d_f1"] for r in sel)>=-.005
                  and d["precision"]>=0 and d["recall"]>0 and d["f1"]>0)
            result.extend(dict(**s,active=counts[k],qualified=ok) for s in summary)
    return result


def partial(dest,clock,sha):
    records = {r["parent"]:r for r in verified(sha)}
    parent = REC/"results/R285-partial"
    source(parent)
    saved = {r["case"]:r for r in rows(parent/"scores.tsv") if r["experiment"]=="N"}
    scores,checks,seen,stamps = [],[],set(),{}
    for i in range(SHARDS):
        ref = REC/f"results/R268-p{i}"
        audit = source(ref)
        root = REC/f"results/R267-p{i}"
        source(root,audit["parent"])
        if audit["sha"]!=sha:
            raise ValueError("Unbound projection")
        stamps[str(i)] = digest(ref/"verified.json")
        for a in rows(root/"attempts.tsv"):
            case = a["case"]
            if case in seen:
                raise ValueError("Repeated case")
            seen.add(case)
            if a["status"]!="complete":
                continue
            tree, = (t for t in rows(ref/"trees.tsv") if t["case"]==case)
            row, = (r for r in rows(root/"scores.tsv") if r["condition"]==a["condition"]
                    and r["seed"]==a["seed"] and r["experiment"]=="W" and r["endpoint"]=="native")
            folder = root/case
            if (tree["topology_gate"]!="True"
                    or digest(folder/"out"/PHY/"species_tree.rooted.nwk")!=tree["estimated_tree"]):
                raise ValueError("Unverified topology")
            with timed(clock,case):
                names,_,prior,_,arms,info = project(folder,folder/"copy_projection.npz",row["projection"],dest/case)
                scores.extend(evaluate(records[case],row,names,prior,arms,saved[case]))
                checks.append(dict(case=case,**info))
    if seen!=set(records) or not scores or {r["case"] for r in scores}!=set(saved):
        raise ValueError("Incomplete transfer")
    summary = summarize(scores)
    table(dest/"scores.tsv",scores)
    table(dest/"summary.tsv",summary)
    table(dest/"checks.tsv",checks)
    passed = all(r["qualified"] for r in summary if r["experiment"]=="CN")
    return dict(sha=sha,stamps=stamps,n=digest(parent/"verified.json"),passed=passed)


def run(mode,dest,sha=None):
    validated = launch()
    dest.mkdir()
    clock = {}
    if mode=="ygob":
        data = yeast(dest,clock)
    elif mode=="partial":
        data = partial(dest,clock,sha)
    else:
        raise ValueError(mode)
    if validated!=launch():
        raise ValueError("Changed method")
    write(dest/"verified.json",dict(dataset=mode,clock=clock,job=os.environ["SLURM_JOB_ID"],
          source=digest(__file__),evidence=validated,method=digest(cc.__file__),**data,
          files={p.name:digest(p) for p in dest.iterdir() if p.is_file()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2],*sys.argv[3:])
