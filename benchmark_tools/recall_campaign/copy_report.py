"""R254. Independent explicit-set audit on paired 52-taxon histories."""
import argparse
from collections import Counter

import numpy as np

from copy_challenge import ROOT,SHARDS,verified
from copy_method import ORDER
from copy_yeast import check_priority
from combined_review import (ENDPOINTS,groups_to_pairs,partition,from_encoded,classify,
                             counts,CONDITIONS,paired)
from common import HERE,PHY,WORKING,REC,digest,read,read_groups
from panel import rows
from report import table
from screen_report import cost


def summarize(scores,attempts):
    expected = Counter((r["seed"],r["condition"],x,k) for r in attempts if r["status"]=="complete"
                       for x in ORDER for k in ENDPOINTS)
    observed = Counter((r["seed"],r["condition"],r["experiment"],r["endpoint"]) for r in scores)
    if expected!=observed or any(v!=1 for v in observed.values()):
        raise ValueError("Incorrect assignments or incomplete outcomes")
    summary = []
    for label in ORDER:
        for k in ENDPOINTS:
            current = [r for r in scores if r["experiment"]==label and r["endpoint"]==k]
            for condition in (*CONDITIONS,"both"):
                case = [r for r in current if condition=="both" or r["condition"]==condition]
                for r in paired(label,condition,case):
                    summary.append(dict(endpoint=k,**r,nonnegative=r["delta"]>=0))
    return summary


def assess(original,target,final,row,attempt):
    previous = counts(original,target)
    now = counts(final,target)
    for key,v in previous.items():
        if ((row["endpoint"]=="native" and float(attempt[key])!=v) or float(row["control_"+key])!=v
                or float(row[key])!=now[key] or float(row["d_"+key])!=now[key]-v):
            raise ValueError("Independently reconstructed scores differ")


def verify(path,record,attempt,result):
    truth=read(record["truth"])
    output=path/"copy_projection.npz"
    saved=np.load(output)
    names=saved["names"].tolist()
    ids={g:i for i,g in enumerate(names)}
    n=len(ids)
    out=path/"out"
    cp=out/WORKING/"high_sensitivity_checkpoint"
    sp=np.load(cp/"gene_to_species.npy")
    if (digest(record["truth"])!=record["truth_sha256"] or
            (cp/"gene_names.txt").read_text().splitlines()!=names or n!=len(names)
            or any(r["projection"]!=digest(output) for r in result.values())):
        raise ValueError("Input or output changed")
    ancestry=groups_to_pairs([[ids[g] for g in family] for family in truth["families"].values()])
    ortho={tuple(sorted((ids[a],ids[b]))) for a,b in truth["ortholog_pairs"]}
    if not ortho<=ancestry or len(ortho)!=truth["ortholog_pair_count"]:
        raise ValueError("Incomplete truth")
    raw=set()
    for r in rows(out/PHY/"orthohmm_pairwise_orthologs.tsv"):
        pair=tuple(sorted((ids[r["gene_a"]],ids[r["gene_b"]])))
        if pair in raw or sp[pair[0]]==sp[pair[1]]:
            raise ValueError("Duplicate or same-species native pair")
        raw.add(pair)
    groups=groups_to_pairs(read_groups(out/"orthohmm_orthogroups.txt",ids,named=True))
    if raw!=from_encoded(saved["native"],n) or partition(saved["original"])!=groups:
        raise ValueError("Baseline mismatch")
    crossing = {(x,y) for x,y in raw if saved["original"][x]!=saved["original"][y]}
    protected = {int(saved["original"][i]) for pair in crossing for i in pair}
    baseline = {"native":raw,"ancestral":groups}
    target = {"native":ortho,"ancestral":ancestry}
    extra = {}
    changes,errors = [],[]
    origins = {ids[g]:f for f,family in truth["families"].items() for g in family}
    if len(origins)!=n:
        raise ValueError("Incomplete ancestry")
    for label in ORDER:
        new = partition(saved[label])
        add = from_encoded(saved[label+"_pairs"],n)
        r = result[label,"native"]
        if (not add<=new-groups or add&raw or len(add)!=int(r["added"]) or
                len(protected)!=int(r["protected"]) or len(crossing)!=int(r["crossing"])
                or any(sp[i]==sp[j] for i,j in add)
                or any(saved["original"][i] in protected or saved["original"][j] in protected
                       for i,j in new-groups)):
            raise ValueError("Invalid group or pair interaction")
        for endpoint,after in (("native",raw|add),("ancestral",new)):
            before = baseline[endpoint]
            extra[label,endpoint] = after-before
            assess(before,target[endpoint],after,result[label,endpoint],attempt)
            info = dict(condition=attempt["condition"],seed=attempt["seed"],experiment=label,endpoint=endpoint)
            changes.append(dict(**info,**classify(before,after,target[endpoint],ancestry,sp)))
            for a,b in sorted(after-before-target[endpoint]):
                errors.append(dict(**info,a=a,b=b,same_family=int(origins[a]==origins[b]),
                                   same_species=int(sp[a]==sp[b])))
    for endpoint in ENDPOINTS:
        check_priority(set(),*(extra[label,endpoint] for label in ORDER))
    return changes,errors


def audit(sha,run="R253",report="R254"):
    data = verified(sha)
    inputs = {(str(r["seed"]),r["condition"]):r for r in data}
    attempts,scores,jobs,changes,errors,times = [],[],[],[],[],[]
    for i in range(SHARDS):
        path = REC/f"results/{run}-p{i}"
        receipt = path/"verified.json"
        files = read(receipt)["files"]
        meta = read(path/"inputs.json")
        sources = dict(source="copy_challenge.py",method="copy_method.py",replay="copy_replay.py",
                       score="combined_challenge.py",cli="sim_cli.py")
        if (meta["index"]!=i or sha!=meta["sha"] or read(receipt)["dataset"]!=f"p{i}" or
                any(meta[k]!=digest(HERE/file) for k,file in sources.items()) or
                any(digest(path/f)!=v for f,v in files.items())):
            raise ValueError("Changed run")
        jobs.append(dict(dataset=f"p{i}",target=sha,**cost(receipt)))
        local = list(rows(path/"scores.tsv")) if "scores.tsv" in files else []
        scores.extend(local)
        for r in rows(path/"attempts.tsv"):
            record = inputs.pop((r["seed"],r["condition"]))
            root = path/r["case"]
            status = read(root/"status.json")
            if (status["status"]!=r["status"] or r["case"]!=f"{r['condition']}_{r['seed']}"
                    or status["case"]!=r["case"] or record not in data[i::SHARDS]):
                raise ValueError("Changed assignment")
            complete = r["status"]=="complete"
            attempts.append(dict(**r,truth=record["truth_sha256"],log=digest(root/"native.log"),
                                 audit=digest(root/"audit.json") if complete else None))
            if complete:
                case = {(s["experiment"],s["endpoint"]):s for s in local if
                        (s["condition"],s["seed"])==(r["condition"],r["seed"])}
                c,e = verify(root,record,r,case)
                changes.extend(c)
                errors.extend(e)
                info = read(root/"projection_cost.json")
                if info["code"]!=meta["method"]:
                    raise ValueError("Inconsistent code")
                for phase,v in info["clock"].items():
                    times.append(dict(seed=r["seed"],condition=r["condition"],stage=phase,**v))
            print(r["case"],r["status"],flush=True)
    if inputs:
        raise ValueError("Missing simulations")
    summary = summarize(scores,attempts)
    for label,values in (("attempts",attempts),("jobs",jobs),("scores",scores),("clusters",summary),
                         ("components",changes),("errors",errors),("times",times)):
        if values:
            key = run if label in ("attempts","jobs","scores") else report
            table(HERE/(key+"_"+label+".tsv"),values)
    print(Counter(r["status"] for r in attempts))
    for r in summary:
        if r["metric"]=="precision" and r["experiment"]=="WP":
            print(r["endpoint"],r["condition"],r["cases"],r["tp_added"],r["fp_added"],r["delta"])


def preflight():
    root = REC/"results/R253p-prior"
    origin = REC/"results/R215-p0/turnover_73261901"
    control = read(origin/"status.json")
    manifest = read(REC/"simulation/stress_combined/verified.json")
    case, = [r for r in manifest["datasets"] if r["condition"]=="turnover" and r["seed"]==73261901]
    source = root/"scores.tsv"
    if digest(source)!=read(root/"verified.json")["files"][source.name]:
        raise ValueError("Prior scores changed")
    result = {(s["experiment"],s["endpoint"]):s for s in rows(source)}
    c,e = verify(root,case,control,result)
    print(c,e)


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--sha")
    p.add_argument("--preflight",action="store_true")
    args = p.parse_args()
    if args.preflight:
        preflight()
    elif args.sha:
        audit(args.sha)
    else:
        p.error("Require --sha for full run")
