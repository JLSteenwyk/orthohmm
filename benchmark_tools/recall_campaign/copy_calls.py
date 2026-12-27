"""R800. Score complete native products and trace losses within each original candidate region."""
import os
import sys

import numpy as np

import expansion_outcomes as study
import expansion_layers as events
import expansion_guide as guide
import copy_phy as source
from common import REC, WORKING, PHY, digest, labels, read, read_groups, task_cpus, timed, verify, write
from report import table
from scores import Outcome
from validation_register import records, check


BITS = {"observed":1, "no_large":2, "no_medium":4, "neither":8}
KEYS = {"R661":"observed", **source.RUNS}
PANEL = ("precision","recall","f1","tp","fp","fn")


def readback(d, job, cell):
    policy = KEYS[cell]
    branch = policy if policy!="observed" else "expanded"
    script = source.__file__ if policy!="observed" else study.phy.__file__
    folder = REC/"results"/f"{job}-qfo"/"out"
    path = folder/PHY
    post, pairs, receipt = study.read_phy(d,job,branch,script)
    r, = records("R795_plans", policy=policy)
    raw = source.demand.checked("R789")/policy/WORKING/study.src.CANDIDATES
    info = read(path/"provenance_manifest.json")
    if digest(raw)!=r["partition"] or info["input_cluster_sha256"]!=r["partition"]:
        raise ValueError("Changed candidate input")
    candidate = labels(read_groups(raw,d.ids),d.n)
    a, b = np.divmod(pairs,d.n)
    if (np.any(candidate[a]!=candidate[b]) or np.any(post[a]!=post[b])
            or len(pairs)!=info["results"]["ortholog_pairs"]):
        raise ValueError("Calls cross candidate or final groups")
    return folder, raw, info, candidate, post, pairs, receipt


def movement(old_group, new_group, original, estimates):
    if not original<=old_group or any(not s<=new_group for s in estimates.values()):
        raise ValueError("Ineligible relationships")
    for name, available in (("joint",old_group & new_group),
                            ("lost",old_group - new_group), ("new",new_group - old_group)):
        before = original & available
        values = {k:len(v & available) for k,v in estimates.items()}
        after = estimates["delivered"] & available
        yield dict(region=name, eligible=len(available), before=len(before), **values,
                   retained=len(before & after), added=len(after-before), removed=len(before-after))


def subset(s, positive):
    return set(np.flatnonzero(s.tp)) if positive else s.fp


def score(d, policy, original, revised, baseline, calls):
    metrics, units, flows = [],[],[]
    for r in d.refs:
        before = Outcome(r, pairs=baseline)
        fixed, = records("R668_scores", configuration="OrthoHMM2-Phy", arm="control", endpoint=r.name)
        for k in PANEL:
            check(before.summary[k],fixed[k],k)
        old = Outcome(r, groups=original)
        new = Outcome(r, groups=revised)
        stages = {k:Outcome(r,pairs=pairs) for k,pairs in calls.items()}
        if policy=="observed":
            for k,v in stages.items():
                record, = records("R756_scores",dataset="qfo",cell="expanded_phy",endpoint=r.name,layer=k)
                for col in PANEL:
                    check(record[col],v.summary[col],col)
        for stage, result in {"candidate":new, **stages}.items():
            metrics.append(dict(policy=policy,endpoint=r.name,layer=stage,**result.summary,
                                **result.change(before)))
            if r.name=="SwissTrees":
                units.extend(dict(policy=policy,layer=stage,unit=i,tp=int(tp),fp=int(fp),fn=int(fn))
                             for i,(tp,fp,fn) in enumerate(result.counts))
        for label in ("positive","negative"):
            positive = label=="positive"
            parts = {k:subset(v,positive) for k,v in stages.items()}
            old_calls = subset(before,positive)
            raw = records("R789b_incidence", stage="candidates",endpoint=r.name,label=label)
            for row in movement(subset(old,positive),subset(new,positive),old_calls,parts):
                def included(item):
                    mask = int(item["partition"])
                    x,y = bool(mask&1),bool(mask&BITS[policy])
                    return {"joint":x and y, "new":y and not x, "lost":x and not y}[row["region"]]
                same = [item for item in raw if included(item)]
                if (sum(int(t["n"]) for t in same)!=row["eligible"]
                        or sum(int(t["n"]) for t in same if int(t["native"])&1)!=row["before"]):
                    raise ValueError("Changed R789b eligibility")
                flows.append(dict(policy=policy,endpoint=r.name,label=label,**row))
    return metrics, units, flows


def run(name, job, cell):
    tag = name.split("-")[1]
    policy = KEYS[cell]
    if task_cpus()!=1 or tag!=policy:
        raise ValueError("Wrong allocation or cell")
    pins = verify()
    dest = REC/"results"/name
    dest.mkdir()
    clock = {}
    with timed(clock,"readback"):
        d = study.dataset("qfo")
        _, baseline, _ = study.ep.parse(d,"phy",None)
        path = study.frozen("qfo")/"out"/WORKING/study.src.CANDIDATES
        if digest(path)!=study.phy.spec("qfo")["candidate_sha"]:
            raise ValueError("Changed control")
        original = labels(read_groups(path,d.ids),d.n)
        out, starting, info, candidate, final, actual, parent = readback(d,job,cell)
        if policy=="observed" and not np.array_equal(actual,baseline):
            raise ValueError("Changed native calls")
    with timed(clock,"guide"):
        import orthohmm.phylogeny_pipeline as pp
        files = [e["filename"] for e in info["input_proteomes"]]
        path = out/PHY
        trees = guide.compare(pp.parse_species_tree(study.frozen("qfo")/"out"/PHY/guide.GUIDE,files).tree,
                              pp.parse_species_tree(path/guide.GUIDE,files).tree)
    with timed(clock,"events"):
        pre,raw,stats = events.replay(path/study.phy.FILES[3],starting,d)
        audit,matched = events.policy(True,pre,final,raw,actual,stats,info)
        if policy=="observed":
            record, = records("R756_policy",dataset="qfo",cell="expanded_phy")
            if any(str(v)!=record[k] for k,v in audit.items()):
                raise ValueError("Original event audit differs")
        stages = dict(events=raw,root_only=matched,delivered=actual)
        metrics,units,flows = score(d,policy,original,candidate,baseline,stages)
    summary = dict(policy=policy,job_id=job,sha=parent,input_sha=digest(starting),pairs_sha=digest(path/study.phy.FILES[1]),
                   guide=digest(path/guide.GUIDE),**trees,**audit)
    keep = {}
    for k,items in (("scores",metrics),("units",units),("flows",flows),("audit",[summary])):
        table(dest/(k+".tsv"),items)
        keep[k+".tsv"] = digest(dest/(k+".tsv"))
    write(dest/"verified.json",dict(dataset=tag,job=os.environ["SLURM_JOB_ID"],script=digest(__file__),
          pins=pins,cell=cell,source=job,receipt=parent,files=keep,clock=clock))


if __name__=="__main__":
    run(*sys.argv[1:])
