"""R268. Independent set and topology audit for eligible R253 failures only."""
import argparse
from collections import Counter
import os

from partial_challenge import verified,roster,ROOT,SHARDS
from common import HERE,PHY,REC,read,write,digest,timed
from marker_tree import splits,rooted
from copy_report import summarize,verify
from separate_large import one,lock,LOCKED,CONDITIONS,paired
from stress_cli import validate
from panel import rows
from report import table
from screen_report import cost


def topology(reference,estimate):
    actual = rooted_taxa(reference)
    ref,obs = [splits(path,actual) for path in (reference,estimate)]
    r,a = [rooted(path,actual) for path in (reference,estimate)]
    if not ref or not r:
        raise ValueError("Missing true branches")
    return dict(taxa=len(actual),true_splits=len(ref),estimated_splits=len(obs),
                shared_splits=len(ref&obs),rf=len(ref^obs),split_recall=len(ref&obs)/len(ref),
                topology_gate=5*len(ref&obs)>=4*len(ref),true_clades=len(r),estimated_clades=len(a),
                shared_clades=len(r&a),rooted_rf=len(r^a),clade_recall=len(r&a)/len(r),
                truth_tree=digest(reference),estimated_tree=digest(estimate))


def rooted_taxa(path):
    import dendropy
    tree = dendropy.Tree.get(path=str(path),schema="newick",preserve_underscores=True)
    return {t.taxon.label for t in tree.leaf_node_iter()}


def source(base,stamp=None):
    p = base/"verified.json"
    value = read(p)
    if (stamp is not None and digest(p)!=stamp or any(digest(base/k)!=v for k,v in value["files"].items())):
        raise ValueError("Changed source")
    return value


def run(index,sha):
    validate()
    gate = lock()
    records = {r["parent"]:r for r in verified(sha)[index::SHARDS]}
    opts = REC/f"results/R266-p{index}"
    candidates = roster(opts,index,sha)
    folder = REC/f"results/R267-p{index}"
    data = source(folder)
    meta = read(folder/"inputs.json")
    if (meta["index"]!=index or meta["sha"]!=sha or meta["parent"]!=digest(opts/"verified.json")
            or any(digest(HERE/k)!=v for k,v in meta["sources"].items())):
        raise ValueError("Wrong build")
    dest = REC/f"results/R268-p{index}"
    dest.mkdir()
    clock = {}
    attempts = list(rows(folder/"attempts.tsv")) if "attempts.tsv" in data["files"] else []
    scores = list(rows(folder/"scores.tsv")) if "scores.tsv" in data["files"] else []
    if Counter(r["case"] for r in attempts)!=Counter(candidates.keys()):
        raise ValueError("Unaccounted failed inputs")
    topology_scores,pair_controls,changes,mistakes = [],[],[],[]
    for r in attempts:
        name = r["case"]
        case = records[name]
        root = folder/name
        info = candidates[name]
        if not info["details"][-1]["admissible"]:
            if r["status"]!="insufficient_redundancy" or root.exists():
                raise ValueError("Incorrect abstention")
            continue
        if (read(root/"status.json")["status"]!=r["status"] or
                read(folder/(name+".markers.json"))!=info["markers"]):
            raise ValueError("Wrong input")
        if r["status"]!="complete":
            continue
        with timed(clock,name):
            truth = ROOT/"native"/name/"T/ExtantTree.nwk"
            measured = root/"out"/PHY/"species_tree.rooted.nwk"
            topology_scores.append(dict(case=name,condition=case["condition"],seed=case["seed"],
                     **topology(truth,measured),log=digest(root/"native.log"),audit=digest(root/"audit.json")))
            assignments = {(v["experiment"],v["endpoint"]):v for v in scores
                           if v["condition"]==r["condition"] and v["seed"]==r["seed"]}
            calls,errors = verify(root,case,r,assignments)
            changes.extend(calls)
            mistakes.extend(errors)
            pair_controls.extend(one(root,case,{k:v for (k,e),v in assignments.items() if e=="native"}))
    summarize(scores,attempts)
    for tag,values in (("trees",topology_scores),("components",changes),
                       ("mistakes",mistakes),("supported",pair_controls)):
        if values:
            table(dest/(tag+".tsv"),values)
    validate()
    write(dest/"verified.json",dict(code=digest(__file__),gate=gate,clock=clock,sha=sha,
            methods={f:digest(HERE/f) for f in ("copy_report.py","separate_large.py")},
            dataset=f"p{index}",job=os.environ["SLURM_JOB_ID"],parent=digest(folder/"verified.json"),
            files={p.name:digest(p) for p in dest.iterdir()}))


def report(sha):
    meta = verified(sha)
    output = {}
    for i in range(SHARDS):
        base = REC/f"results/R268-p{i}"
        audit = source(base)
        if (audit["sha"]!=sha or audit["code"]!=digest(__file__) or audit["gate"]!=lock()
                or any(v!=digest(HERE/k) for k,v in audit["methods"].items())):
            raise ValueError("Changed report")
        for tag in ("R266","R267","R268"):
            path = REC/f"results/{tag}-p{i}"
            data = source(path,audit["parent"] if tag=="R267" else None)
            output.setdefault(tag+"_jobs",[]).append(dict(dataset=f"p{i}",**cost(path/"verified.json")))
            for name in data["files"]:
                if name.endswith(".tsv"):
                    output.setdefault(tag+"_"+name[:-4],[]).extend(rows(path/name))
    primary = list(rows(HERE/"R253_attempts.tsv"))
    cases = output.get("R267_attempts",[])
    if (len(primary)!=len(meta) or Counter(r["case"] for r in primary if r["status"]!="complete")
            !=Counter(r["case"] for r in cases)):
        raise ValueError("Unexplained outcomes")
    output["R268_clusters"] = summarize(output.get("R267_scores",[]),cases)
    conditional = output.get("R268_supported",[])
    if len(conditional)!=2*sum(r["status"]=="complete" for r in cases):
        raise ValueError("Unscored predictions")
    output["R268_strict"] = [s for c in (*CONDITIONS,"both") for label in LOCKED
            for s in paired(label,c,[r for r in conditional if r["experiment"]==label
                                     and (c=="both" or c==r["condition"])])]
    for tag,results in output.items():
        if results:
            table(HERE/(tag+".tsv"),results)
    print("original",Counter(r["status"] for r in primary))
    print("conditional",Counter(r["status"] for r in cases))


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("sha")
    p.add_argument("--index",type=int,choices=range(SHARDS))
    args = p.parse_args()
    if args.index is not None:
        run(args.index,args.sha)
    else:
        report(args.sha)
