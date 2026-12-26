"""R372. Independent pair and family readback; report each mechanism, including inactivity."""
from collections import defaultdict
import os
import sys

import numpy as np
# Resolve the recall marker module before legacy speed helpers alter sys.path.
from marker_contrast import interval
import burst_calls as study
from combined_review import groups_to_pairs,partition,from_encoded,counts
from common import REC,digest,read,read_groups,WORKING,write,timed
from fragment_runs import audit
from panel import rows
from partial_review import source
from report import table
from screen_report import cost

panel = study.panel
CATEGORIES = ("all","single","burst","ancient","between")
MEASURES = ("precision","recall","f1")


def types(pairs,which):
    parts = {k:set() for k in CATEGORIES}
    for x,y in pairs:
        parts[which[x] if which[x]==which[y] else "between"].add((x,y))
    if sum(map(len,parts.values()))!=len(pairs):
        raise ValueError("Overlap")
    parts["all"] = pairs
    return parts


def changes(old,new,goal,which):
    a,b,t = (types(p,which) for p in (old,new,goal))
    if not old<=new or t["between"]:
        raise ValueError("Incomplete additive design")
    for k in CATEGORIES:
        add = b[k]-a[k]
        gain = dict(block=k,added_tp=len(add&t[k]),added_fp=len(add-t[k]))
        if not t[k]:
            yield dict(**gain,control_fp=len(a[k]),fp=len(b[k]))
            continue
        before,after = counts(a[k],t[k]),counts(b[k],t[k])
        yield dict(**gain,**after,**{"control_"+m:v for m,v in before.items()},
                   **{"d_"+m:v-before[m] for m,v in after.items()})


def fragmentation(pred,truth):
    owner = {x:i for i,p in enumerate(pred) for x in p}
    root = {x:i for i,p in enumerate(truth) for x in p}
    if set(owner)!=set(root) or len(owner)!=sum(map(len,pred)):
        raise ValueError("Different partition universes")
    return dict(groups=len(pred),singletons=sum(len(p)==1 for p in pred),
             fragments=sum(len({owner[x] for x in p})>1 for p in truth),
             mergers=sum(len({root[x] for x in p})>1 for p in pred))


def verify(folder,item):
    prepared = study.sim_cli.case_inputs(item,"bursts")
    case,truth,_,owners,_ = prepared
    path = folder/case
    name = dict(taxa=item["taxa"],condition=item["condition"],seed=item["seed"],case=case)
    events = read(panel.ROOT/str(item["seed"])/"histories.json")
    tag = {g:r["kind"] for r in events for g in r["origins"]}
    labeled = {tuple(link) for r in events for link in panel.independent(r["tree"])[1]}
    if labeled!={tuple(p) for p in truth["ortholog_pairs"]} or set(tag)!=set(owners):
        raise ValueError("Failed simulated truth")
    ctl = read(path/"phy/status.json")
    values = []
    g = None
    successes = []
    for mode in ("seq","phy"):
        origin = path/mode
        result = read(origin/"status.json")
        evidence,calls = audit(origin,mode,result,prepared)
        if result["status"]!="complete":
            return [dict(**name,status=result["status"],active=False)],[],values
        if successes and successes[0]!=evidence["hits"]:
            raise ValueError("Inconsistent search evidence")
        successes.append(evidence["hits"])
        cp = origin/"out"/WORKING/"high_sensitivity_checkpoint"
        names = (cp/"gene_names.txt").read_text().splitlines()
        ids = {x:i for i,x in enumerate(names)}
        if set(ids)!=set(tag) or len(ids)!=len(names):
            raise ValueError("Gene identity")
        g = list(read_groups(origin/"out/orthohmm_orthogroups.txt",ids,named=True))
        roots = [[ids[x] for x in p] for p in truth["families"].values()]
        values.append(dict(**name,mode=mode,**fragmentation(g,roots),**counts(calls,labeled)))
    n = len(ids)
    which = [tag[t] for t in names]
    pairs = lambda ls:{tuple(sorted((ids[x],ids[y]))) for x,y in ls}
    native,target = pairs(calls),pairs(labeled)
    groups = groups_to_pairs(g)
    ancestry = groups_to_pairs(roots)
    record, = (r for r in rows(folder/"scores.tsv") if r["condition"]==item["condition"]
               and r["endpoint"]=="native")
    output = path/"overlay/projection.npz"
    additional,merged,after_groups = set(),groups,g
    if output.exists():
        with np.load(output) as z:
            if (native!=from_encoded(z["native"],n) or groups!=partition(z["original"])
                    or int(record["parents"])<1):
                raise ValueError("Control changed")
            additional = from_encoded(z["extra"],n)
            merged = partition(z["final"])
            represented = defaultdict(list)
            for i,j in enumerate(z["final"]):
                represented[int(j)].append(i)
            after_groups = list(represented.values())
    elif int(record["parents"]):
        raise ValueError("Missing replay")
    if not additional<=merged-groups or native&additional or not groups<=merged:
        raise ValueError("Non-additive inference")
    result = []
    for endpoint,a,b,t in (("native",native,native|additional,target),("ancestral",groups,merged,ancestry)):
        details, = (r for r in rows(folder/"scores.tsv") if r["condition"]==item["condition"]
                    and r["endpoint"]==endpoint)
        for r in changes(a,b,t,which):
            if r["block"]=="all" and any(abs(float(details[k])-r[k])>1e-14 for k in
                                            ("tp","fp","fn",*MEASURES,"d_tp","d_fp","d_fn")):
                raise ValueError("Not the R371 score")
            result.append(dict(**name,endpoint=endpoint,**r))
    values.append(dict(**name,mode="context",**fragmentation(after_groups,roots),**counts(native|additional,target)))
    if int(record["joins"])!=len(g)-len(after_groups):
        raise ValueError("Wrong group count")
    attempts = [dict(**name,status=ctl["status"],active=bool(additional),
               parents=int(record["parents"]),joins=int(record["joins"]),additional=len(additional),
               d_fragments=values[-1]["fragments"]-values[-2]["fragments"],
               d_mergers=values[-1]["mergers"]-values[-2]["mergers"])]
    return attempts,result,values


def summarize(scores,attempts):
    rng = np.random.default_rng(61125)
    groups = defaultdict(list)
    for r in scores:
        groups[r["taxa"],r["condition"],r["endpoint"],r["block"]].append(r)
    for (taxa,condition,kind,block),subset in sorted(groups.items()):
        selected = [r for r in attempts if r["taxa"]==taxa and r["condition"]==condition]
        if (len({r["seed"] for r in selected})!=6 or len(selected)!=6 or
                {r["seed"] for r in subset}!={r["seed"] for r in selected if r["status"]=="complete"}):
            raise ValueError("Denominator")
        meta = dict(taxa=taxa,condition=condition,endpoint=kind,block=block,attempts=len(selected),
               complete=len(subset),active=sum(r["active"] for r in selected),
               added_tp=sum(r["added_tp"] for r in subset),added_fp=sum(r["added_fp"] for r in subset))
        if block=="between":
            yield dict(**meta,metric="fp",increase=meta["added_fp"])
            continue
        for k in MEASURES:
            yield dict(**meta,metric=k,control=np.mean([r["control_"+k] for r in subset]),
               candidate=np.mean([r[k] for r in subset]),**interval([r["d_"+k] for r in subset],rng))


def run(dest,label):
    study.decision.lock()
    dest.mkdir()
    trials,jobs,clock,scores,totals = [],[],{},[],[]
    for taxa in panel.SEEDS:
        for i in range(6):
            tag = f"x{taxa}p{i}"
            folder = REC/f"results/{label}-{tag}"
            check = source(folder)
            if (check["source"]!=digest(study.__file__) or check["policy"]!=study.decision.lock()
                or len(set(check["cores"]))!=4):
                raise ValueError("Drift")
            jobs.append(dict(shard=tag,**cost(folder/"verified.json")))
            for item in study.check(taxa,i):
                with timed(clock,item["parent"]):
                    audit_rows,detail,arms = verify(folder,item)
                    trials.extend(audit_rows)
                    scores.extend(detail)
                    totals.extend(arms)
    if len({r["case"] for r in trials})!=24 or len(trials)!=24:
        raise ValueError("Incomplete panel")
    for name,data in (("attempts",trials),("scores",scores),("resources",jobs),("arms",totals),
                      ("intervals",list(summarize(scores,trials)))):
        table(dest/(name+".tsv"),data)
    write(dest/"verified.json",dict(dataset="bursts",job=os.environ["SLURM_JOB_ID"],clock=clock,
           source=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1],sys.argv[2])
