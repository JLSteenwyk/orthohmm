"""R289b. Validate every strict, conditional and counterfactual guide against its history."""
from collections import defaultdict
import os
import sys

import numpy as np

import marker_topology as mt
from common import REC,PHY,digest,write,timed
from panel import rows
from partial_review import source,topology
from report import table


def expected(r):
    strict = r["status"]=="complete"
    masked = r["admissible"]=="True"
    if (strict!=(int(r["strict"])>0) or masked!=(int(r["minimum_cut"])>=3)
            or (r["rescue"]=="True")!=(masked and not strict)):
        raise ValueError("Inconsistent gate")
    return tuple(k for k,v in (("strict",strict),("mask",masked)) if v)


def verify(root,r,method,observed):
    stage,case = r["stage"],r["case"]
    folder = root/case
    if any(r[k]!=observed[k] for k in ("status","stage","condition","case","seed","rescue","taxa")):
        raise ValueError("Metadata mismatch")
    if digest(mt.truth_path(r))!=observed["source"]:
        raise ValueError("Wrong history")
    if method=="strict":
        base = mt.locate(stage,case)[0]/"out"/PHY
    elif stage=="copy_challenge":
        base, = (REC/"results").glob(f"R267-p?/{case}/out/{PHY}")
    else:
        base = folder
    metrics = topology(folder/"truth.nwk",base/"species_tree.rooted.nwk")
    if any(str(v)!=observed[k] for k,v in metrics.items()):
        raise ValueError("Different branch sets")
    return metrics


def detail(r,actual):
    if set(actual)!=set(expected(r)):
        raise ValueError("Missing or unregistered estimate")
    policy = "strict" if "strict" in actual else "mask" if "mask" in actual else "none"
    common = set(actual)=={"strict","mask"}
    out = dict(stage=r["stage"],condition=r["condition"],case=r["case"],seed=r["seed"],taxa=int(r["taxa"]),
               active=policy,paired=common,minimum_cut=int(r["minimum_cut"]))
    for k in ("strict","mask"):
        for field in ("topology_gate","split_recall","clade_recall","rf","rooted_rf"):
            out[k+"_"+field] = actual.get(k,{}).get(field)
    for key in ("split_recall","clade_recall"):
        out["delta_"+key] = actual["mask"][key]-actual["strict"][key] if common else None
    return out


def summarize(records):
    if not records or len(set(r["case"] for r in records))!=len(records):
        raise ValueError("Expected unique cases")
    counts = defaultdict(list)
    for r in records:
        for k in ("all",str(r["taxa"]),r["stage"]):
            counts[k].append(r)
    def avg(values):
        return float(np.mean(values)) if values else None
    for key,items in sorted(counts.items()):
        strict = [r for r in items if r["active"]=="strict"]
        rescue = [r for r in items if r["active"]=="mask"]
        paired = [r for r in items if r["paired"]]
        abstain = [r for r in items if r["active"]=="none"]
        if len(strict)+len(rescue)+len(abstain)!=len(items):
            raise ValueError("Wrong denominator")
        result = dict(stratum=key,attempted=len(items),strict=len(strict),rescue=len(rescue),
                      abstain=len(abstain),paired=len(paired),initial=len(strict)/len(items),
                      conditional=(len(strict)+len(rescue))/len(items))
        for tag,sub,method in (("strict",strict,"strict"),("rescue",rescue,"mask"),
                               ("counterfactual",paired,"mask")):
            result[tag+"_failures"] = sum(not r[method+"_topology_gate"] for r in sub)
            for metric in ("split_recall","clade_recall"):
                vals = [r[method+"_"+metric] for r in sub]
                result[tag+"_"+metric] = avg(vals)
                result[tag+"_min_"+metric] = min(vals,default=None)
        for metric in ("split_recall","clade_recall"):
            vals = [r["delta_"+metric] for r in paired]
            result["paired_"+metric] = avg(vals)
            result["declines_"+metric] = sum(v<0 for v in vals)
        yield result


def run(dest):
    mt.validate()
    dest.mkdir()
    stage = REC/"results/R288-exposed"
    source(stage)
    roster = list(rows(stage/"reach.tsv"))
    rows_out,clock,proof = [],{},{}
    for i in range(mt.SHARDS):
        base = REC/f"results/R289-p{i}"
        receipt = source(base)
        if (receipt["source"]!=digest(mt.__file__) or receipt["parent"]!=digest(stage/"verified.json")
                or receipt["dataset"]!=f"p{i}"):
            raise ValueError("Changed panel")
        proof[str(i)] = digest(base/"verified.json")
        estimates = list(rows(base/"trees.tsv"))
        observed = {(r["case"],r["method"]):r for r in estimates}
        if len(observed)!=len(estimates):
            raise ValueError("Duplicates")
        with timed(clock,str(i)):
            for r in roster[i::mt.SHARDS]:
                actual = {k:verify(base,r,k,observed.pop((r["case"],k))) for k in expected(r)}
                rows_out.append(detail(r,actual))
            if observed:
                raise ValueError("Unassigned trees")
    summary = list(summarize(rows_out))
    total, = (r for r in summary if r["stratum"]=="all")
    passed = total["rescue"]>0 and not total["rescue_failures"] and not total["counterfactual_failures"]
    table(dest/"panel.tsv",rows_out)
    table(dest/"summary.tsv",summary)
    print(total,passed)
    write(dest/"verified.json",dict(dataset="exposed",job=os.environ["SLURM_JOB_ID"],clock=clock,
          inputs=proof,source=digest(__file__),passed=passed,files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
