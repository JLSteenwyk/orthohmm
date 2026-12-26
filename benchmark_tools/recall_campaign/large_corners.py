"""R285. Conditional activation of a fixed two-path rule, not a new configuration."""
import os
import sys
from types import SimpleNamespace

import numpy as np

import cross_corners
from common import REC,WORKING,PHY,digest,read,write,timed
from panel import rows
from partial_review import validate,source,verified,SHARDS
from reference import contains
from report import table
from screen_graft import mapping
from separate_large import paired,trial


def additions(g,sp,prior,w,tree):
    x,y = np.divmod(prior,len(sp))
    active = prior[g[x]==g[y]]
    data,detail = cross_corners.propose(sp,tree,active,np.empty(0,np.int64))
    extra = data["key"][data["separate"]]
    a,b = np.divmod(extra,len(sp))
    u,v = np.divmod(w,len(sp))
    if (np.any(g[a]!=g[b]) or np.any(g[u]==g[v]) or contains(prior,extra).any()
            or contains(prior,w).any() or np.any(sp[a]==sp[b])):
        raise ValueError("Not disjoint")
    return {"N":extra,"W":w,"WN":np.sort(np.r_[extra,w])},detail


def evaluate(root,r,record,tree):
    path = root/"copy_projection.npz"
    cp = root/"out"/WORKING/"high_sensitivity_checkpoint"
    if (digest(path)!=r["projection"] or digest(record["truth"])!=record["truth_sha256"]
       or digest(root/"out"/PHY/"species_tree.rooted.nwk")!=tree["estimated_tree"]):
        raise ValueError("Changed inputs")
    with np.load(path) as z:
        ids = {k:i for i,k in enumerate(z["names"].tolist())}
        if (cp/"gene_names.txt").read_text().splitlines()!=list(ids):
            raise ValueError("Mismatched index")
        sp = np.load(cp/"gene_to_species.npy")
        lca = mapping(SimpleNamespace(root=root,out=root/"out",ids=ids,sp=sp))
        prior = z["native"]
        options,detail = additions(z["original"],sp,prior,z["W_pairs"],lca)
    truth = read(record["truth"])
    n = len(ids)
    target = np.array(sorted({min(ids[a],ids[b])*n+max(ids[a],ids[b])
                              for a,b in truth["ortholog_pairs"]}),np.int64)
    if len(target)!=truth["ortholog_pair_count"]:
        raise ValueError("Unverified count")
    baseline = trial.summary(prior,target)
    out = []
    for name,extra in options.items():
        calls = np.sort(np.r_[prior,extra])
        score = trial.summary(calls,target)
        if any(float(r["control_"+k])!=v or (name=="W" and float(r[k])!=score[k])
               for k,v in baseline.items()):
            raise ValueError("Failed to recover existing contrasts")
        if score["tp"]+score["fp"]!=len(calls) or np.any(np.diff(calls)<=0):
            raise ValueError("Duplicate or missing pair")
        out.append(dict(case=root.name,condition=r["condition"],seed=r["seed"],experiment=name,
            **score,**{"d_"+k:v-baseline[k] for k,v in score.items()},
            added=len(extra),eligible=int(tree["topology_gate"]=="True"),**detail))
    return out


def run(dest,sha):
    validate()
    dest.mkdir()
    clock,results,seen = {},[],set()
    records = {r["parent"]:r for r in verified(sha)}
    stamps = {}
    for i in range(SHARDS):
        verified_path = REC/f"results/R268-p{i}"
        audit = source(verified_path)
        root = REC/f"results/R267-p{i}"
        source(root,audit["parent"])
        if audit["sha"]!=sha:
            raise ValueError("Unbound projection")
        stamps[str(i)] = digest(verified_path/"verified.json")
        attempts = list(rows(root/"attempts.tsv"))
        for a in attempts:
            if a["case"] in seen:
                raise ValueError("Repeated case")
            seen.add(a["case"])
            if a["status"]!="complete":
                continue
            case = a["case"]
            tree, = (t for t in rows(verified_path/"trees.tsv") if t["case"]==case)
            row, = (r for r in rows(root/"scores.tsv") if r["condition"]==a["condition"]
                    and r["seed"]==a["seed"] and r["experiment"]=="W" and r["endpoint"]=="native")
            with timed(clock,case):
                results.extend(evaluate(root/case,row,records[case],tree))
    if seen!=set(records) or not results:
        raise ValueError("Missing attempts")
    contrasts = []
    for condition in sorted({r["condition"] for r in results}):
        for arm in ("N","W","WN"):
            data = [r for r in results if r["condition"]==condition and r["experiment"]==arm]
            summaries = paired(arm,condition,data)
            v = {r["metric"]:r["delta"] for r in summaries}
            threshold = all(r["eligible"] and r["d_f1"]>=-.005 for r in data)
            active = sum(r["added"]>0 for r in data)
            ok = active>0 and threshold and v["precision"]>=0 and v["recall"]>0 and v["f1"]>0
            contrasts.extend(dict(**s,active=active,qualified=arm=="N" and ok) for s in summaries)
    table(dest/"scores.tsv",results)
    table(dest/"summary.tsv",contrasts)
    write(dest/"verified.json",dict(dataset="partial",job=os.environ["SLURM_JOB_ID"],clock=clock,
        source=digest(__file__),method=digest(cross_corners.__file__),inputs=stamps,
        files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1],sys.argv[2])
