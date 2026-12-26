"""R423. A single locked Seq transfer. Pillars test memberships, never the pair complement."""
import os
import sys

import numpy as np

import signed_transfer as old
from seq_dual import RULE,dual
from seq_partners import policies,proposals
from common import HERE,REC,ARCHIVE,WORKING,equivalent,digest,read,timed,write,labels,read_groups
from family_space import admissible
from fresh_verify import inputs
from panel import rows
from report import table
from scores import group_stats
from signed_yeast import calls,checked,pillars
from scope import composition
from stress_cli import validate

POLICY = "guard:0.00"
PRIOR = REC/"results/R275-ygob"
SOURCE = ("seq_ambiguity.py","seq_partners.py","seq_dual.py","seq_transfer.py","seq_pair_score.py",
          "seq_yeast.py","signed_yeast.py","simulate_spaced.py","spaced_search.py","spaced_bridge.py",
          "R138_frozen.json","R421_comparison.tsv","R422_summary.tsv")


def eligible(point,exposed):
    fixed = [r for r in point if r["policy"] in ("closure",POLICY)]
    if len(fixed)!=2 or {r["policy"] for r in fixed}!={"closure",POLICY}:
        return False
    if not all(r["pass_points"]=="True" for r in fixed):
        return False
    for label in ("closure",POLICY):
        series = [r for r in exposed if r["policy"]==label]
        if (len(series)!=14 or len({(r["stage"],r["condition"]) for r in series})!=14 or
                sum(int(r["cases"]) for r in series)!=105 or
                not all(r["eligible"]=="True" for r in series)):
            return False
    return True


def lock():
    if not eligible(list(rows(HERE/"R421_comparison.tsv")),list(rows(HERE/"R422_summary.tsv"))):
        raise ValueError("Failed exposed tests")
    return {k:digest(HERE/k) for k in SOURCE}


def project(root,pre,seq,g,ntaxa):
    trial = old.trial
    names,sp,*_ = trial.load_accuracy_checkpoint(root/"out"/WORKING/"high_sensitivity_checkpoint")
    ids = {k:i for i,k in enumerate(names)}
    sp = np.asarray(sp,np.int32)
    if not np.array_equal(np.unique(sp),np.arange(ntaxa)) or len(ids)!=len(sp):
        raise ValueError("Unverified labels")
    store = trial.SequenceStore.from_fasta_directory(root/"input",sorted(p.name for p in (root/"input").iterdir()))
    lengths = np.zeros(len(ids),np.int32)
    for _,k,v in store.get_gene_lengths():
        lengths[ids[k]] = v
    if lengths.min()<1:
        raise ValueError("Invalid lengths")
    original = labels(read_groups(root/"out/orthohmm_orthogroups.txt",ids,named=True),len(ids))
    hit,source = old.inputs(root,seq,sp,lengths)
    h = trial.rec.evidence.leaders(sp,*source)
    plan = trial.rec.RecoveryPlan.prepare(sp,pre,seq,lengths,h,phylogenetic=False)
    merged,_ = plan.recover(seq)
    if not equivalent(original,g) or not equivalent(trial.cores.separate_cores(merged,sp,h),g):
        raise ValueError("R138 control")
    n,_,_,masks = composition(g,sp)
    f = old.screen.bridge.features(sp,g,admissible(g,pre,seq,seq),masks,n,lengths,hit,source)
    joint,added,count = dual(g,sp,f)
    stats = group_stats(joint,sp)
    if group_stats(g,sp)["cross_pairs"]+added!=stats["cross_pairs"]:
        raise ValueError("Changed baseline")
    keys,confidence,_ = proposals(joint,sp,source[0],stats)
    veto, = (keys[mask] for label,mask in policies(confidence) if label==POLICY)
    return names,sp,joint,veto,dict(joins=count,extra=added,removed=len(veto),native=stats["cross_pairs"]-len(veto))


def transfer(names,control,joint,root,dest):
    _,_,_,_,truth,universe = pillars.ygob.preflight(ARCHIVE)
    known = set(pillars.membership(truth))
    if set(names)!=set(universe):
        raise ValueError("Different YGOB inventory")
    benchmark = pillars.projected(truth,known)
    reference = pillars.groups(root,"seq")
    if pillars.projected(reference,known)!=pillars.projected(calls(names,control),known):
        raise ValueError("Different CLI relationships")
    scores,data = {},[]
    before = pillars.projected(reference,known)
    for tag,pred in (("recovery",reference),("challenger",calls(names,joint))):
        value = pillars.score_groups(pred,truth,universe)
        if pillars.ygob.assess(pred,truth,universe)!={k:v for k,v in value.items() if k!="records"}:
            raise ValueError("Different YGOB scorer")
        if tag=="recovery" and value!=read(checked(REC/"results/R158-ygob","seq_pillars.json"))[tag]:
            raise ValueError("Different R158 control")
        scores[tag] = value
        projected = pillars.projected(pred,known)
        delta = pillars.change(benchmark,before,projected)
        if delta["lost_tp"] or delta["removed_fp"]:
            raise ValueError("Not additive")
        assignment = pillars.membership(pred)
        owners = pillars.membership(truth)
        data.append(dict(experiment=tag,**value["metrics"],**value["counts"],**delta,
                    groups=len(pred),singletons=sum(len(p)==1 for p in pred.values()),
                    exact=value["exact_reference_groups"],
                    fragmented=sum(len({assignment[x] for x in p})>1 for p in truth.values()),
                    merged=sum(len({owners[x] for x in p if x in known})>1 for p in pred.values())))
    table(dest/"scores.tsv",data)
    audit = pillars.paired_bootstrap(scores,baseline="recovery",replicates=20000,seed=61125)
    result = []
    for metric,info in audit["comparisons"]["challenger"].items():
        a,b = [v["metrics"][metric] for v in scores.values()]
        if abs(b-a-info["difference_percentage_points"]/100)>1e-14:
            raise ValueError("Different bootstrap point")
        lo,hi = info["paired_95_percent_ci"]
        result.append(dict(metric=metric,control=a,challenger=b,delta=b-a,
                           low=lo/100,high=hi/100,point_gate=b>=a if metric=="precision" else b>a))
    table(dest/"contrast.tsv",result)
    write(dest/"bootstrap.json",audit)


def run(dest):
    validate()
    binding = lock()
    dest.mkdir()
    clock = {}
    root = REC/"confirmation/R141-ygob-seq"
    with timed(clock,"predict"):
        original = read(PRIOR/"verified.json")
        prior = PRIOR/"overlay/projection.npz"
        if (inputs(root)["dataset"]!="ygob" or original["application"]!=digest(root/"verified.json") or
                original["projection"]["projection"]!=digest(prior)):
            raise ValueError("Changed transfer inputs")
        with np.load(prior) as p:
            pre,seq,g = (p[k] for k in ("pre","primary","control"))
        names,sp,joint,veto,stats = project(root,pre,seq,g,16)
        np.savez_compressed(dest/"native.npz",control=g,groups=joint,removed=veto)
    with timed(clock,"pillars"):
        transfer(names,g,joint,root,dest)
    if binding!=lock():
        raise ValueError("Changed lock")
    write(dest/"verified.json",dict(dataset="ygob",clock=clock,job=os.environ["SLURM_JOB_ID"],
          code=digest(__file__),policy=POLICY,binding=binding,bridge=RULE,stats=stats,
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
