"""R435. Recreate both prediction products as sets and classify additions by true history."""
from collections import Counter,defaultdict
import os
import sys

import numpy as np
import disjoint_transfer as job
from combined_review import groups_to_pairs,from_encoded
from common import HERE,REC,WORKING,digest,read,read_groups,timed,write
from complement_errors import classify
from panel import rows
from partial_review import source
from report import table

prior = job.previous
check = prior.audit
audit = check.audit
panel = audit.panel


def validate(proj,groups,prior_set,attempt):
    n = len(proj["original"])
    merged,a = check.validate(proj["original"],proj["final"],proj["native"],proj["external"],
                              groups,prior_set,int(proj["joins"]))
    b = from_encoded(proj["internal"],n)
    if (not b<=groups_to_pairs(groups) or b&prior_set or a&b or from_encoded(proj["extra"],n)!=a|b or
            any(int(attempt[k])!=v for k,v in (("used_a",len(a)),("used_b",len(b)),
                ("added",len(a)+len(b)),("joins",int(proj["joins"]))))):
        raise ValueError("Invalid within-root effect")
    return merged,dict(A=a,B=b)


def classify_channels(methods,goal,names,origin):
    for method,extra in methods.items():
        kinds,errors = Counter(),Counter()
        for a,b in extra:
            left,right = origin[names[a]],origin[names[b]]
            event,ok = classify(left,right)
            if ok!=((a,b) in goal):
                raise ValueError("Truth/track disagreement")
            kinds[event] += 1
            if not ok:
                errors[left[0]] += 1
        yield dict(method=method,tp=len(extra&goal),fp=len(extra-goal),error_parents=len(errors),
                   max_parent_error=max(errors.values(),default=0),
                   **{k:kinds[k] for k in ("between","ancient","ordinary","same_track","outgroup","different_track")})


def verify(dest,folder,item):
    name = item["parent"]
    path = folder/name/"phy"
    prepared = audit.study.sim_cli.case_inputs(item,"bursts")
    case,truth,_,owners,_ = prepared
    control = read(path/"status.json")
    _,native = audit.audit(path,"phy",control,prepared)
    row, = (r for r in rows(dest/"attempts.tsv") if r["case"]==name)
    if row["status"]!=control["status"] or native is None or case!=name:
        raise ValueError("Control incomplete")
    names = (path/"out"/WORKING/"high_sensitivity_checkpoint/gene_names.txt").read_text().splitlines()
    ids = {g:i for i,g in enumerate(names)}
    events = panel.ROOT/str(item["seed"])/"histories.json"
    history = read(events)
    kind = {g:ev["kind"] for ev in history for g in ev["origins"]}
    origins = {g:(ev["index"],*v) for ev in history for g,v in ev["origins"].items()}
    positive = {tuple(pair) for ev in history for pair in panel.independent(ev["tree"])[1]}
    if (positive!=set(map(tuple,truth["ortholog_pairs"])) or set(ids)!=set(kind) or
            set(ids)!=set(owners) or len(ids)!=len(names) or digest(events)!=item["history"]):
        raise ValueError("Wrong history")
    indices = lambda v:{tuple(sorted((ids[a],ids[b]))) for a,b in v}
    matches,goal = indices(native),indices(positive)
    groups = list(read_groups(path/"out/orthohmm_orthogroups.txt",ids,named=True))
    reference = [[ids[g] for g in family] for family in truth["families"].values()]
    with np.load(dest/name/"projection.npz") as z:
        merged,channels = validate(z,groups,matches,row)
        members = defaultdict(list)
        for i,j in enumerate(z["final"]):
            members[int(j)].append(i)
        final = list(members.values())
    before,after = [audit.fragmentation(v,reference) for v in (groups,final)]
    score = []
    extra = channels["A"]|channels["B"]
    base = check.tag(item)
    for endpoint,a,b,t in (("native",matches,matches|extra,goal),
                            ("ancestral",groups_to_pairs(groups),merged,groups_to_pairs(reference))):
        data, = (r for r in rows(dest/"scores.tsv") if r["case"]==name and r["endpoint"]==endpoint)
        for delta in audit.changes(a,b,t,[kind[g] for g in names]):
            if delta["block"]=="all" and any(abs(delta[k]-float(data[k]))>1e-14 for k in
                                        ("tp","fp","fn",*audit.MEASURES,"d_tp","d_fp","d_fn")):
                raise ValueError("Independent set mismatch")
            score.append(dict(**base,endpoint=endpoint,**delta))
    exposure = dict(**base,status="complete",active=bool(extra),parents=int(row["parents"]),added=len(extra),
                    joins=int(row["joins"]),d_fragments=after["fragments"]-before["fragments"],
                    d_mergers=after["mergers"]-before["mergers"])
    return exposure,score,[dict(**base,**row) for row in classify_channels(channels,goal,names,origins)]


def run(dest):
    method = job.lock()
    dest.mkdir()
    clock,inputs,attempts,scores,origins = {},{},[],[],[]
    with timed(clock,"audit"):
        for i in range(6):
            record, = (r for r in rows(HERE/"R434_jobs.tsv") if r["dataset"]==f"p{i}")
            folder = REC/f"results/R434-p{i}"
            receipt = source(folder,record["sha256"])
            if receipt["lock"]!=method:
                raise ValueError("Wrong choice")
            inputs[str(i)] = record["sha256"]
            upstream = source(REC/f"results/R410-p{i}",receipt["receipt"])
            for size in panel.SEEDS:
                cases,root,stamp = job.trial.inputs(size,i)
                if upstream["controls"][str(size)]!=stamp:
                    raise ValueError("Different controls")
                for item in cases:
                    a,b,c = verify(folder,root,item)
                    attempts.append(a)
                    scores.extend(b)
                    origins.extend(c)
    with timed(clock,"paired"):
        intervals = list(audit.summarize(scores,attempts))
        gates = list(prior.gates(attempts,intervals,scores))
        for stem,data in (("audit",attempts),("strata",scores),("intervals",intervals),
                          ("gates",gates),("origins",origins)):
            table(dest/(stem+".tsv"),data)
    write(dest/"verified.json",dict(dataset="transfer",job=os.environ["SLURM_JOB_ID"],clock=clock,
             lock=method,code=digest(__file__),inputs=inputs,files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
