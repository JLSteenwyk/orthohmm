"""R274. Reconstruct gene pairs independently; distinguish additions from pruning."""
from collections import Counter
import sys

import numpy as np

from common import HERE,REC,WORKING,digest,equivalent,labels,read,read_groups
from panel import rows
from report import table
from screen_report import cost
from signed_panel import CHOICE,ROOT,SEEDS,checked
from spaced_review import partition,counts
from stress_report import CONDITIONS,paired


def events(prior,now,target):
    added,removed = now-prior,prior-now
    shared = prior&now
    return dict(added_tp=len(added&target),added_fp=len(added-target),
           lost_tp=len(removed&target),removed_fp=len(removed-target),
           retained_tp=len(shared&target),retained_fp=len(shared-target))


def case(root,path,item,ctl,scores):
    data = read(item["truth"])
    cp = root/"out"/WORKING/"high_sensitivity_checkpoint"
    names = (cp/"gene_names.txt").read_text().splitlines()
    ids = {name:i for i,name in enumerate(names)}
    sp = np.load(cp/"gene_to_species.npy")
    target = {tuple(sorted((ids[a],ids[b]))) for a,b in data["ortholog_pairs"]}
    family = {ids[g]:k for k,genes in data["families"].items() for g in genes}
    if len(family)!=len(sp) or len(target)!=data["ortholog_pair_count"] or len(ids)!=len(sp):
        raise ValueError("Incomplete truth")
    stored = labels(read_groups(root/"out"/"orthohmm_orthogroups.txt",ids,named=True),len(ids))
    native = partition(stored,sp)
    old = counts(native,target)
    for k,v in old.items():
        if abs(float(ctl[k])-v)>1e-14:
            raise ValueError("Wrong control readback")
    stamp = read(path/"projection.json")
    if (stamp["choice"]!=CHOICE or digest(path/"projection.npz")!=stamp["projection"] or
            stamp["metrics"]!=digest(root/"metrics.json") or stamp["source"]!=digest(HERE/"signed_transfer.py")):
        raise ValueError("Changed projection")
    out = []
    with np.load(path/"projection.npz") as p:
        if not equivalent(p["control"],stored):
            raise ValueError("Changed control")
        for method,tag in (("bridge","bridge"),(CHOICE,"signed")):
            row = scores[method]
            pred = partition(p[tag],sp)
            now = counts(pred,target)
            if row["projection"]!=stamp["projection"] or int(row["cross_pairs"])!=len(pred):
                raise ValueError("Invalid pair count")
            for k,v in now.items():
                if (float(row[k])!=v or float(row["control_"+k])!=old[k]
                          or float(row["d_"+k])!=v-old[k]):
                    raise ValueError("Contrast changed")
            change = events(native,pred,target)
            if any(int(row[k])!=change[k] for k in ("added_tp","added_fp","lost_tp","removed_fp")):
                raise ValueError("Unreproduced pair turnover")
            if method=="bridge":
                if not native<=pred:
                    raise ValueError("Bridge removed prior pairs")
                bridge = pred
            elif not pred<=bridge or not (bridge-native)<=pred:
                raise ValueError("Misapplied split")
            false = (pred-native)-target
            dropped = (native-pred)-target
            out.append(dict(experiment=method,**change,added_fp_within=sum(family[a]==family[b] for a,b in false),
                removed_fp_within=sum(family[a]==family[b] for a,b in dropped),
                changed_vs_bridge=len(bridge-pred),reference_pairs=len(target),genes=len(ids)))
    return out,stamp["clock"]


def summarize(data):
    expected = Counter((str(seed),cond,tag) for seed in SEEDS for cond in CONDITIONS for tag in ("bridge",CHOICE))
    if Counter((str(r["seed"]),r["condition"],r["experiment"]) for r in data)!=expected:
        raise ValueError("Missing, duplicate, or unexpected comparison")
    results = []
    for tag in ("bridge",CHOICE):
        for group in (*CONDITIONS,"both"):
            subset = [r for r in data if r["experiment"]==tag and (group=="both" or r["condition"]==group)]
            records = paired(tag,group,subset)
            shifts = {r["metric"]:r["delta"] for r in records}
            worst = min(float(r["d_f1"]) for r in subset)
            active = sum(int(r["splits"])>0 for r in subset)
            gate = (shifts["precision"]>=0 and min(shifts["recall"],shifts["f1"])>0 and worst>=-.005
                    and (active>0 or tag=="bridge"))
            actual = {k:sum(int(r[k]) for r in subset) for k in ("added_tp","added_fp","lost_tp","removed_fp")}
            add = actual["added_tp"]+actual["added_fp"]
            for row in records:
                if (row.pop("tp_added")!=actual["added_tp"]-actual["lost_tp"]
                       or row.pop("fp_added")!=actual["added_fp"]-actual["removed_fp"]):
                    raise ValueError("Inconsistent net vs gross")
                row["marginal_precision"] = actual["added_tp"]/add if add else None
                results.append(dict(**row,**actual,active_cases=active,min_df=worst,point_gate=gate))
    return results


def review(sha):
    data = checked(sha)
    jobs,observations,outcomes,inventory,clocks = [],[],[],[],[]
    for i in range(4):
        folder = REC/f"results/R265-p{i}"
        meta = read(folder/"verified.json")
        for k,v in meta["files"].items():
            if digest(folder/k)!=v:
                raise ValueError("Changed evidence")
        config = read(folder/"inputs.json")
        if (config["binding"]!=sha or config["rule"]!=CHOICE or config["index"]!=i
              or config["job"]!=meta["job"] or len(set(config["cpus"]))!=4 or
              config["lib"]!=digest(REC/"spaced1.so") or config["source"]!=digest(HERE/"signed_transfer.py")):
            raise ValueError("Unregistered configuration")
        jobs.append(dict(run="R265",block=i,**cost(folder/"verified.json")))
        ctl = list(rows(folder/"attempts.tsv"))
        scores = list(rows(folder/"scores.tsv"))
        if len(ctl)!=5 or len(scores)!=10:
            raise ValueError("Number of cases")
        observations.extend(ctl)
        outcomes.extend(scores)
        for item,attempt in zip(data[i::4],ctl,strict=True):
            name = item["parent"]
            root = folder/name
            if (attempt["case"]!=name or digest(root/"audit.json")!=attempt["audit"]
                  or attempt["status"]!="complete"):
                raise ValueError("Invalid attempt")
            same = {r["experiment"]:r for r in scores if int(r["seed"])==item["seed"]
                       and r["condition"]==item["condition"]}
            details,times = case(root,folder/("overlay_"+name),item,attempt,same)
            inventory.extend(dict(case=name,**r) for r in details)
            clocks.extend(dict(case=name,stage=k,**v) for k,v in times.items())
    summary = summarize(outcomes)
    for p,d in (("R265_jobs",jobs),("R265_attempts",observations),("R265_scores",outcomes),
                ("R274_summary",summary),("R274_events",inventory),("R274_stages",clocks)):
        table(HERE/(p+".tsv"),d)
    print("all gates:",all(v["point_gate"] for v in summary if v["experiment"]==CHOICE))


if __name__=="__main__":
    review(sys.argv[1])
