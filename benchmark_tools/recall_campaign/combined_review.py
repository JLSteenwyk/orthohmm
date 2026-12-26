"""R216. Verify calls by explicit set accounting, independently of the replay scorers."""
from collections import Counter,defaultdict
from itertools import combinations

import numpy as np

from combined_panel import ROOT,CHOICE,SEEDS,lock
from common import HERE,PHY,WORKING,REC,digest,read,read_groups
from panel import rows
from report import table
from screen_report import cost
from spaced_review import counts
from stress_report import CONDITIONS,paired

ENDPOINTS=("native","ancestral")


def groups_to_pairs(groups):
    return {tuple(sorted(p)) for clan in groups for p in combinations(clan,2)}


def partition(labels):
    families=defaultdict(list)
    for i,k in enumerate(labels):
        families[k].append(i)
    return groups_to_pairs(families.values())


def from_encoded(keys,n):
    pairs=set()
    for k in keys:
        x,y=divmod(int(k),n)
        if x<0 or y>=n or x>=y or (x,y) in pairs:
            raise ValueError("Invalid pair")
        pairs.add((x,y))
    return pairs


def classify(before,after,target,ancestral,sp):
    if not before.issubset(after):
        raise ValueError("Non-additive")
    added=after-before
    false=added-target
    return dict(additions=len(added),true=len(added&target),false=len(false),
                within_family_false=len(false&ancestral),cross_family_false=len(false-ancestral),
                same_species=sum(int(sp[i]==sp[j]) for i,j in added))


def verify(path,record,attempt,result):
    truth=read(record["truth"])
    output=path/"projection.npz"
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
    m=partition(saved["m"])
    l=partition(saved["l"])
    t=from_encoded(saved["events"],n)
    links=from_encoded(saved["links"],n)
    assigned=partition(saved["final"])
    updated=raw|t|links
    if (assigned!=m|l or (l-groups)&(m-groups) or (t|links)&raw or t&links
            or not t<=groups or not links<=l-groups
            or any(sp[i]==sp[j] for i,j in t|links)):
        raise ValueError("Unexpected interaction")
    base={"native":raw,"ancestral":groups}
    final={"native":updated,"ancestral":assigned}
    goal={"native":ortho,"ancestral":ancestry}
    for k in ENDPOINTS:
        previous=counts(base[k],goal[k])
        now=counts(final[k],goal[k])
        r=result[k]
        for key,val in previous.items():
            if ((k=="native" and float(attempt[key])!=val) or float(r["control_"+key])!=val or
                    float(r[key])!=now[key] or float(r["d_"+key])!=now[key]-val):
                raise ValueError("Score not reproducible")
    components=[]
    mistakes=[]
    for label,k,new in (("M","ancestral",m),("L","ancestral",l),
                        ("L","native",raw|links),("T","native",raw|t)):
        info=dict(condition=attempt["condition"],seed=attempt["seed"],component=label,endpoint=k)
        components.append(dict(**info,**classify(base[k],new,goal[k],ancestry,sp)))
        for a,b in sorted(new-base[k]-goal[k]):
            mistakes.append(dict(**info,a=a,b=b,common_origin=int((a,b) in ancestry),
                           same_species=int(sp[a]==sp[b]),family_a=sum(a in p for p in ancestry)+1,
                           family_b=sum(b in p for p in ancestry)+1))
    return components,mistakes


def summary(scores,attempts):
    expected=Counter((r["seed"],r["condition"],k) for r in attempts if r["status"]=="complete"
                     for k in ENDPOINTS)
    got=Counter((r["seed"],r["condition"],r["endpoint"]) for r in scores)
    if expected!=got or any(v!=1 for v in got.values()):
        raise ValueError("Missing outcome or duplicate")
    summary=[]
    for k in ENDPOINTS:
        for label in (*CONDITIONS,"both"):
            sub=[r for r in scores if r["endpoint"]==k and (label=="both" or r["condition"]==label)]
            for r in paired(CHOICE,label,sub):
                summary.append(dict(endpoint=k,**r,nonnegative=r["delta"]>=0))
    return summary


def audit():
    generation=read(ROOT/"verified.json")
    inputs={(str(r["seed"]),r["condition"]):r for r in generation["datasets"]}
    binding=read(ROOT/"target.json")
    if (set(inputs)!={(str(s),c) for s in SEEDS for c in CONDITIONS} or binding["method"]!=lock()
            or binding["panel"]!=digest(ROOT/"binding.json")
            or read(ROOT/"binding.json")["verified"]!=digest(ROOT/"verified.json")
            or generation["manifest"]!=digest(ROOT/"manifest.json")):
        raise ValueError("Wrong simulation")
    attempts=[]
    scores=[]
    jobs=[]
    changes=[]
    mistakes=[]
    for i in range(4):
        directory=REC/f"results/R215-p{i}"
        receipt=directory/"verified.json"
        files=read(receipt)["files"]
        meta=read(directory/"inputs.json")
        if (meta["index"]!=i or meta["choice"]!=CHOICE or meta["source"]!=digest(HERE/"combined_challenge.py")
                or meta["sha"]!=digest(ROOT/"target.json") or read(receipt)["dataset"]!=f"p{i}"
                or any(digest(directory/f)!=v for f,v in files.items())):
            raise ValueError("Incorrect batch")
        jobs.append(dict(dataset=f"p{i}",target=meta["sha"],**cost(receipt)))
        local=list(rows(directory/"scores.tsv")) if "scores.tsv" in files else []
        scores.extend(local)
        for r in rows(directory/"attempts.tsv"):
            case=inputs.pop((r["seed"],r["condition"]))
            folder=directory/r["case"]
            status=read(folder/"status.json")
            if (status["status"]!=r["status"] or r["case"]!=f"{r['condition']}_{r['seed']}"
                    or status["case"]!=r["case"]):
                raise ValueError("Unexpected status")
            complete=r["status"]=="complete"
            attempts.append(dict(**r,truth=case["truth_sha256"],log=digest(folder/"native.log"),
                                 audit=digest(folder/"audit.json") if complete else None))
            if complete:
                values={s["endpoint"]:s for s in local if (s["condition"],s["seed"])==(r["condition"],r["seed"])}
                diffs,errors=verify(folder,case,r,values)
                changes.extend(diffs)
                mistakes.extend(errors)
    if inputs or any(r["experiment"]!=CHOICE for r in scores):
        raise ValueError("Incomplete evaluation")
    summary_rows=summary(scores,attempts)
    for label,values in (("R215_attempts",attempts),("R215_jobs",jobs),("R215_scores",scores),
                         ("R216_clusters",summary_rows),("R216_components",changes),("R216_errors",mistakes)):
        if values:
            table(HERE/(label+".tsv"),values)
    print(Counter(r["status"] for r in attempts))
    for r in summary_rows:
        if r["metric"]=="precision":
            print(r["endpoint"],r["condition"],r["cases"],r["tp_added"],r["fp_added"],r["delta"])


if __name__=="__main__":
    audit()
