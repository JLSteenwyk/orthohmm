"""R316b. Read back each projection, count gross and net calls and resample paired histories."""
from collections import Counter
import os
import sys

import complete_transfer as trial
from common import REC,digest,read,timed,write
from panel import rows
from report import table
from screen_report import cost
from stress_report import CONDITIONS,paired

panel = trial.panel
JOINT = panel.CHOICE
SPLIT = "split_vs_bridge"


def contrast(base,combined):
    if (base["experiment"]!="bridge" or combined["experiment"]!=JOINT or
            any(base[k]!=combined[k] for k in ("seed","condition","added_tp","added_fp","joins"))):
        raise ValueError("Unpaired split")
    diff = {"d_"+v:float(combined[v])-float(base[v]) for v in ("precision","recall","f1")}
    diff.update({"d_"+v:int(combined[v])-int(base[v]) for v in ("tp","fp")})
    if diff["d_tp"]!=-int(combined["lost_tp"]) or diff["d_fp"]!=-int(combined["removed_fp"]):
        raise ValueError("Unaccounted split")
    return {**combined,**diff,"experiment":SPLIT,"added_tp":0,"added_fp":0}


def summary(scores):
    seeds = panel.design(panel.TAXA)[1]
    if Counter((int(r["seed"]),r["condition"],r["experiment"]) for r in scores)!=Counter(
              (s,c,t) for s in seeds for c in CONDITIONS for t in trial.ARMS):
        raise ValueError("Incomplete paired histories")
    by_id = {(int(r["seed"]),r["condition"],r["experiment"]):r for r in scores}
    splits = [contrast(by_id[s,c,"bridge"],by_id[s,c,JOINT]) for s in seeds for c in CONDITIONS]
    data = []
    ok = True
    for method in ("bridge",JOINT,SPLIT):
        for condition in (*CONDITIONS,"both"):
            part = [r for r in (splits if method==SPLIT else scores)
                    if (condition=="both" or r["condition"]==condition) and r["experiment"]==method]
            effects = paired(method,condition,part)
            counts = {k:sum(int(r[k]) for r in part) for k in ("added_tp","added_fp","lost_tp","removed_fp")}
            added = counts["added_tp"]+counts["added_fp"]
            joins = sum(int(r["joins"])>0 for r in part)
            cuts = sum(int(r["splits"])>0 for r in part)
            if method==JOINT:
                if condition=="both":
                    ok &= joins>0 and cuts>0
                else:
                    ok &= min(r["delta"] for r in effects)>=0
            for line in effects:
                if (line.pop("tp_added")!=counts["added_tp"]-counts["lost_tp"] or
                    line.pop("fp_added")!=counts["added_fp"]-counts["removed_fp"] or
                        line["seeds"]!=10):
                    raise ValueError("Inconsistent resampling inputs")
                line["marginal_precision"] = counts["added_tp"]/added if added else None
                worst = min(float(r["d_"+line["metric"]]) for r in part)
                data.append(dict(**line,**counts,bridge_cases=joins if method!=SPLIT else 0,
                                 split_cases=cuts,worst=worst))
    return [dict(**r,eligible=ok and r["experiment"]==JOINT) for r in data]


def run(dest,sha):
    trial.validate()
    cases = panel.checked(sha)
    dest.mkdir()
    clock,scores,attempts = {},[],[]
    expected = {r["parent"]:r for r in cases}
    tip = panel.ROOT/"target.json"
    jobs = [dict(stage="generate",**cost(tip))]
    for index in range(4):
        root = REC/f"results/R316-p{index}"
        receipt = root/"verified.json"
        meta = read(receipt)
        if any(digest(root/k)!=v for k,v in meta["files"].items()):
            raise ValueError("Altered files")
        inputs = read(root/"inputs.json")
        if (inputs["job"]!=meta["job"] or inputs["binding"]!=sha or inputs["index"]!=index or
                inputs["choice"]!=JOINT or inputs["source"]!=digest(trial.__file__) or
                inputs["lib"]!=digest(REC/"spaced1.so")):
            raise ValueError("Unexpected settings")
        jobs.append(dict(stage=f"p{index}",**cost(receipt)))
        score = list(rows(root/"scores.tsv"))
        attempted = list(rows(root/"attempts.tsv"))
        if len(score)!=10 or len(attempted)!=5:
            raise ValueError("Missing observations")
        for item in attempted:
            name = item["case"]
            case = expected.pop(name)
            if (int(item["seed"])!=case["seed"] or item["condition"]!=case["condition"] or
                    item["status"]!="complete" or item["mode"]!="seq"):
                raise ValueError("Incorrect run")
            with timed(clock,name):
                mount = root/name
                projection = root/("overlay_"+name)/"placements.npz"
                if digest(mount/"audit.json")!=item["audit"] or digest(projection)!=item["projection"]:
                    raise ValueError("Changed predictions")
                truth = trial.old.sim_cli.case_inputs(case,panel.ROOT.name)[1]
                part = [r for r in score if r["seed"]==item["seed"] and r["condition"]==item["condition"]]
                trial.readback(projection,mount,truth,item,part)
                attempts.append(item)
                scores.extend(part)
    if expected:
        raise ValueError("Missing pairs")
    table(dest/"summary.tsv",summary(scores))
    for label,data in (("resources",jobs),("scores",scores),("attempts",attempts)):
        table(dest/(label+".tsv"),data)
    write(dest/"verified.json",dict(dataset="stress",job=os.environ["SLURM_JOB_ID"],clock=clock,
        target=sha,driver=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1],sys.argv[2])
