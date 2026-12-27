"""R789. QfO high-copy diagnostics. Never assign a pair from an altered candidate set."""
from collections import Counter
from hashlib import sha256
import os
from pathlib import Path
import shutil
import sys
from unittest.mock import patch

import numpy as np

import branch_replay as branch
from common import HERE,REC,SPEED,WORKING,digest,frozen,read,write,timed,verify,task_cpus
from validation_register import records
from report import table
from scores import group_stats


# Four bit positions in the contingency table, in this exact order.
OPTIONS = {"observed":{}, "no_large":{"copy_split_min_size":0},
           "no_medium":{"panel_copy_split_min_size":0},
           "neither":{"copy_split_min_size":0,"panel_copy_split_min_size":0}}


def replay_inputs():
    proof, = records("TRACE_inventory",experiment="R001",dataset="qfo")
    link, = records("R767_checks",dataset="qfo")
    dest = REC/"results/R001-qfo"
    source = dest/proof["receipt"]
    meta = read(source)
    if (digest(source)!=proof["sha256"] or not meta["membership_verified"] or
            any(digest(SPEED/"head35"/k)!=v for k,v in meta["inputs"].items())):
        raise ValueError("Changed R001 sources")
    work = frozen("qfo","seq")/"out"/WORKING
    names,sp,*hits = branch.load_accuracy_checkpoint(work/"high_sensitivity_checkpoint")

    def read_array(key):
        if digest(dest/key)!=meta["files"][key]:
            raise ValueError(key)
        return np.load(dest/key,allow_pickle=False)

    def edges(tag):
        with read_array(tag+".npz") as data:
            return branch.IndexedEdges(names,data["x"],data["y"],data["weight"])

    ids = {gene:j for j,gene in enumerate(names)}
    pre = read_array("pre_refine.npy")
    membership = np.split(np.argsort(pre,kind="stable"),np.cumsum(np.bincount(pre))[:-1])
    combined = branch.app.combine_edges(edges("rbnh"),edges("expansion"))
    graph = branch.app.combine_edges(combined,edges("last_singletons"))
    del combined
    if (len(graph)!=int(link["edges"]) or len(names)!=int(link["genes"]) or
            len(ids)!=len(names) or len(hits[0])!=int(link["hits"]) or sp.max()+1!=78):
        raise ValueError("Changed gene or edge inventory")
    # Match write_indexed_edges without persisting another copy.
    output = sha256()
    for a,b,v in zip(graph.sources,graph.targets,graph.weights,strict=True):
        output.update(f"{names[int(a)]}\t{names[int(b)]}\t{float(v)}\n".encode())
    if output.hexdigest()!=link["network"] or digest(work/branch.CLUSTERS)!=link["refined"]:
        raise ValueError("Graph or refined output differs")
    return ids,sp,hits,graph,membership,read_array("seq.npy")


def evidence(d):
    from recall_origins import checked,cli
    (spec,path), = ((s,p) for s,p in cli.arms("qfo") if s["configuration"]=="OrthoFinder-Phy")
    peer,_ = cli.predictions(d,spec,path)
    oh = {(e,a):(v,h) for a,e,v,h in cli.ours(d,"OrthoHMM2-Phy")}
    calls = {}
    for r in d.refs:
        for arm in ("control","recovery"):
            state,stamp = oh[r.name,arm]
            checked(r,"OrthoHMM2-Phy",arm,stamp,state)
        checked(r,"OrthoFinder-Phy","external",spec["sha256"],peer[r.name])
        calls[r.name] = (oh[r.name,"control"][0],oh[r.name,"recovery"][0],peer[r.name])
    return calls


def incidence(positive,negative,true,false):
    if (len(positive)!=4 or len(negative)!=4 or len(true)!=3 or len(false)!=3 or
            any(x.dtype!=bool or x.shape!=positive[0].shape for x in (*positive,*true))):
        raise ValueError("Different incidence universes")
    state = sum(mask.astype(int)<<j for j,mask in enumerate((*positive,*true)))
    counts = Counter({("positive",i):int(v) for i,v in enumerate(np.bincount(state)) if v})
    # Only union negatives are known to be present in a compared set, not all non-calls.
    codes = Counter()
    for j,items in enumerate((*negative,*false)):
        for key in items:
            codes[key] |= 1<<j
    counts.update(("negative",v) for v in codes.values())
    return [dict(label=k,partition=i&15,native=i>>4,n=count) for (k,i),count in sorted(counts.items())]


def inspect(dest,clock):
    with timed(clock,"restore"):
        ids,sp,hits,graph,groups,original = replay_inputs()
    stats = []
    for policy,settings in OPTIONS.items():
        with timed(clock,policy):
            with patch.object(branch,"settings",return_value=(True,dict(settings))):
                digests,output,counts = branch.evaluate(dest,policy,78,groups,ids,sp,hits,graph)
            if policy=="observed":
                if (not np.array_equal(output["refined"],original) or
                        any(digest(frozen("qfo")/"out"/WORKING/f)!=digests[f] for f in branch.SIDE)):
                    raise ValueError("Unexpected unmodified QfO partition")
            for stage,y in output.items():
                stats.append(dict(stage=stage,policy=policy,**counts,**group_stats(y,sp),
                                  partition=digests[branch.CLUSTERS if stage=="refined" else branch.SUPER],
                                  sources=digests[branch.SIDE[1]],merges=digests[branch.SIDE[2]]))
    return stats


def classify(source):
    from recall_origins import cli
    from common import read_groups,labels
    from panel import rows
    d = cli.Dataset("qfo")
    calls = evidence(d)
    entries,matrices = [],{}
    for item in rows(source/"layers.tsv"):
        stage,policy = item["stage"],item["policy"]
        out = source/policy
        target = out/("refined.txt" if stage=="refined" else WORKING+"/"+branch.SUPER)
        if digest(target)!=item["partition"]:
            raise ValueError("Changed assignment")
        y = labels(read_groups(target,d.ids),d.n)
        if any(float(item[k])!=v for k,v in group_stats(y,d.sp).items()):
            raise ValueError("Changed co-membership counts")
        pos = {}
        for r in d.refs:
            match = r.prediction(groups=y)
            pos[r.name] = (match[r.positive],r.false_positives(match,groups=y))
        matrices[stage,policy] = pos
    if len(matrices)!=8:
        raise ValueError("Missing partition")
    for stage in ("refined","candidates"):
        for r in d.refs:
            cols = calls[r.name]
            plus,minus = zip(*(matrices[stage,p][r.name] for p in OPTIONS))
            raw = incidence(plus,minus,[a.tp[r.positive] for a in cols],[a.fp for a in cols])
            entries.extend(dict(stage=stage,endpoint=r.name,**row) for row in raw)
    return entries


def run(name,parent=None):
    if task_cpus()!=1 or shutil.disk_usage(REC).free<200*2**30:
        raise ValueError("Resource check")
    dest = REC/"results"/name
    dest.mkdir()
    clock = {}
    if parent is None:
        pins = verify()
        key = "layers.tsv"
        table(dest/key,inspect(dest,clock))
    else:
        import orthohmm.recovery_evidence as recovery
        source = REC/"results"/parent
        stamp = source/"verified.json"
        receipt, = records(parent.split("-")[0]+"_jobs",dataset="qfo")
        proof = read(stamp)
        frozen_build = read(HERE/"R138_frozen.json")
        if (digest(stamp)!=receipt["sha256"] or proof["script"]!=digest(__file__)
                or proof["files"]["layers.tsv"]!=digest(source/"layers.tsv")
                or Path(recovery.__file__).parent!=REC/frozen_build["build"]/"orthohmm"
                or any(digest(REC/frozen_build["build"]/"orthohmm"/k)!=v
                       for k,v in frozen_build["files"].items())):
            raise ValueError("Changed interpreter or research receipt")
        pins = dict(parent=digest(stamp),reader=digest(HERE/"R138_frozen.json"))
        key = "incidence.tsv"
        with timed(clock,"labels"):
            table(dest/key,classify(source))
    write(dest/"verified.json",dict(dataset="qfo",job=os.environ["SLURM_JOB_ID"],script=digest(__file__),
          pins=pins,clock=clock,replay=digest(branch.__file__),prior=digest(HERE/"R668_scores.tsv"),
          files={key:digest(dest/key)}))


if __name__=="__main__":
    run(*sys.argv[1:])
