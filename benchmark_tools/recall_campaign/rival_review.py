"""R355/R358. Independent explicit-set accounting for the fixed challenger transfer."""
from collections import Counter,defaultdict
import os
import sys
import numpy as np

import rival_stress as method
import rival_panel as panel
from combined_review import from_encoded,groups_to_pairs,partition,counts
from common import HERE,PHY,REC,WORKING,digest,read,read_groups,timed,write
from marker_reach import locate
from panel import rows
from partial_review import source
from report import table
from screen_report import cost

CONTROL = {"stress":"R173_attempts","stress_combined":"R215_attempts"}


def errors(add,truth,ancestry,old,new):
    if not truth<=ancestry or not add<=partition(new)-partition(old):
        raise ValueError("Invalid recovery")
    joined = defaultdict(Counter)
    for x,y in add:
        joined[int(new[x])]["tp" if (x,y) in truth else "fp" if (x,y) in ancestry else "cross"] += 1
    wrong = sorted((v["fp"]+v["cross"] for v in joined.values()),reverse=True)
    return dict(joined=len(joined),correct=sum(v["tp"] for v in joined.values()),
                paralogs=sum(v["fp"] for v in joined.values()),unrelated=sum(v["cross"] for v in joined.values()),
                error_groups=sum(v>0 for v in wrong),largest_wrong=max(wrong,default=0),
                mixed=sum(bool(v["tp"] and (v["fp"] or v["cross"])) for v in joined.values()))


def verify(root,path,record,control,score):
    if (digest(path)!=score["projection"] or digest(record["truth"])!=record["truth_sha256"] or
            record["truth_sha256"]!=control.get("truth",control.get("truth_sha256"))):
        raise ValueError("Corrupted projection or truth")
    raw = read(record["truth"])
    cp = root/"out"/WORKING/"high_sensitivity_checkpoint"
    ids = {x:i for i,x in enumerate((cp/"gene_names.txt").read_text().splitlines())}
    n = len(ids)
    sp = np.load(cp/"gene_to_species.npy")
    pairs = list(rows(root/"out"/PHY/"orthohmm_pairwise_orthologs.tsv"))
    native = {tuple(sorted((ids[r["gene_a"]],ids[r["gene_b"]]))) for r in pairs}
    group = groups_to_pairs(read_groups(root/"out/orthohmm_orthogroups.txt",ids,named=True))
    target = {tuple(sorted((ids[x],ids[y]))) for x,y in raw["ortholog_pairs"]}
    ancestry = groups_to_pairs([list(map(ids.__getitem__,v)) for v in raw["families"].values()])
    with np.load(path) as z:
        before,after = z["original"],z["final"]
        added = from_encoded(z["extra"],n)
        if (len(sp)!=n or len(pairs)!=len(native) or from_encoded(z["native"],n)!=native or
                len(target)!=raw["ortholog_pair_count"] or group!=partition(before)
                or not group<=partition(after) or native&added or any(sp[x]==sp[y] for x,y in native|added)):
            raise ValueError("Invalid membership")
    audit = errors(added,target,ancestry,before,after)
    if int(score["joins"])!=audit["joined"] or audit["correct"]!=int(score["d_tp"]) or (
            audit["paralogs"]+audit["unrelated"]!=int(score["d_fp"])):
        raise ValueError("Changed outcomes")
    out = []
    for endpoint,x,y,truth in (("native",native,native|added,target),
                               ("ancestral",group,partition(after),ancestry)):
        old,new = counts(x,truth),counts(y,truth)
        diff = {"d_"+k:v-old[k] for k,v in new.items()}
        if endpoint=="native":
            for data,reference in ((old,control),(new,score),(diff,score)):
                if any(abs(float(reference[k])-v)>1e-14 for k,v in data.items()):
                    raise ValueError("Unreproduced metrics")
        out.append(dict(endpoint=endpoint,**new,**diff))
    return out,audit


def records(prior,resources):
    if prior:
        root = REC/"results/R339-exposed"
        source(root)
        scored = {(r["stage"],r["condition"],int(r["seed"])):r for r in rows(root/"scores.tsv")}
        for stage,f in CONTROL.items():
            ctl = {r["case"]:r for r in rows(HERE/(f+".tsv")) if r["mode"]=="phy"}
            for item in read(REC/"simulation"/stage/"verified.json")["datasets"]:
                key = f"{item['condition']}_{item['seed']}"
                folder,_ = locate(stage,key)
                yield stage,item,folder,root/(stage+"_"+key),ctl.pop(key),scored.pop(
                    (stage,item["condition"],item["seed"]),None)
            if ctl:
                raise ValueError("Missing control")
        if scored:
            raise ValueError("Extra result")
    else:
        for taxa in panel.SIZES:
            folder,_ = panel.design(taxa)
            expected = {}
            for i in range(4):
                base = REC/f"results/R354-n{taxa}p{i}"
                source(base)
                resources.append(dict(phase="inference",taxa=taxa,index=i,**cost(base/"verified.json")))
                bind = read(base/"inputs.json")
                if bind["policy"]["rule"]!=panel.RULE or bind["generation"]!=panel.lock():
                    raise ValueError("Changed choice")
                if i==0:
                    resources.append(dict(phase="generate",taxa=taxa,index=-1,**cost(folder/"verified.json")))
                    data = panel.checked(taxa,bind["receipt"])
                    expected = {r["parent"]:r for r in data}
                if bind["receipt"]!=digest(folder/"target.json"):
                    raise ValueError("Mismatched target")
                file = base/"scores.tsv"
                scores = {(v["condition"],v["seed"]):v for v in rows(file)} if file.exists() else {}
                for ctl in rows(base/"attempts.tsv"):
                    key = ctl["case"]
                    item = expected.pop(key)
                    if (key!=f"{ctl['condition']}_{ctl['seed']}" or
                        digest(base/key/"native.log")!=ctl["log"] or ctl["stage"]!=folder.name):
                        raise ValueError("Changed attempt")
                    yield folder.name,item,base/key,base/("overlay_"+key),ctl,scores.pop(
                           (ctl["condition"],ctl["seed"]),None)
                if scores:
                    raise ValueError("Unpaired scores")
            if expected:
                raise ValueError("Missing histories")


def gates(scores,attempts):
    if len(attempts)!=40 or len({(r["condition"],r["seed"]) for r in attempts})!=40:
        raise ValueError("Wrong population")
    for stage in sorted({r["stage"] for r in attempts}):
        admitted = [r for r in scores if r["stage"]==stage and r["endpoint"]=="native"]
        if len(admitted)!=sum(r["stage"]==stage and r["status"]=="complete" for r in attempts):
            raise ValueError("Mismatched successful cases")
        summary = list(method.intervals(admitted))
        paired = [r["seeds"] for r in summary if r["condition"]=="both"]
        point = len(summary)==9 and min(r["delta"] for r in summary)>=0
        observations = sum(r["d_tp"] for r in admitted)
        yield dict(stage=stage,attempted=sum(r["stage"]==stage for r in attempts),complete=len(admitted),
                   pairs=max(paired,default=0),preserves_means=point,extra_tp=observations,
                   extra_fp=sum(r["d_fp"] for r in admitted),declines=sum(r["d_precision"]<0 for r in admitted),
                   passed=bool(point and min(paired,default=0)>=4 and observations>0))


def run(dest,prior):
    method.lock()
    dest.mkdir()
    resources,attempts,scores,mistakes,clock = [],[],[],[],{}
    for stage,row,root,overlay,ctl,result in records(prior,resources):
        key = dict(stage=stage,condition=row["condition"],seed=row["seed"])
        attempts.append(dict(**key,status=ctl["status"],truth=row["truth_sha256"]))
        if (result is None)!=(ctl["status"]!="complete"):
            raise ValueError("Missing result")
        if result is not None:
            with timed(clock,stage+"_"+row["parent"]):
                out,stats = verify(root,overlay/"placements.npz",row,ctl,result)
                scores.extend(dict(**key,**r) for r in out)
                mistakes.append(dict(**key,d_precision=result["d_precision"],**stats))
    decisions = list(gates(scores,attempts))
    intervals = [dict(endpoint=e,**r) for e in ("native","ancestral")
                 for r in method.intervals([r for r in scores if r["endpoint"]==e])]
    if len(decisions)!=2:
        raise ValueError("Incomplete populations")
    for name,data in (("scores",scores),("intervals",intervals),("gate",decisions),
                      ("errors",mistakes),("attempts",attempts),("resources",resources)):
        if data:
            table(dest/(name+".tsv"),data)
    write(dest/"verified.json",dict(dataset="exposed" if prior else "transfer",
        job=os.environ["SLURM_JOB_ID"],source=digest(__file__),clock=clock,
        files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1],sys.argv[2]=="exposed")
