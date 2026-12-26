"""R303. Paired CLI replays, retaining the clean e5c controls and every abstention."""
import os
from pathlib import Path
import sys
from unittest.mock import patch

import fragment_panel as panel
from fragment_panel import cli,CONDITIONS,SEEDS,SHARDS,FROZEN
from common import BUILD,REC,WORKING,digest,read,task_cpus,timed,write
from panel import rows
from report import table

PARENT = REC/"results/R302-dev"
ARMS = ("control","recovery")
CONTEXT = ("clean","censored")


def classify_failure(status,log,fallback):
    # This controller runs under e5c, which predates the R138 imports of stress_cli.
    none = ("orthohmm.phylogeny.PhylogenyConfigurationError: Cannot infer a species tree: "
            "no multi-species single-copy candidate families passed the occupancy filter.")
    if status==1 and [s for s in log.splitlines() if "Error:" in s]==[none]:
        return dict(status="no_eligible_markers",reason=none)
    return fallback(status,log)


def manifest(sha):
    receipt = PARENT/"verified.json"
    proof = read(receipt)
    if (digest(receipt)!=sha or proof["tools"]!=panel.identity() or
            any(digest(PARENT/k)!=v for k,v in proof["files"].items())):
        raise ValueError("Panel not verified")
    return read(PARENT/"manifest.json")


def prepare(r,meta):
    original = cli.case_inputs(r,"dev")
    name = original[0]
    seed = int(r["seed"])
    damaged,mask,_ = panel.derive(original,seed,PARENT/name,True)
    exact = dict(condition=r["condition"],seed=seed,truth=r["truth_sha256"],mask=mask,
                 inputs={f["path"]:f["sha256"] for f in damaged[2]})
    if meta[name]!=exact:
        raise ValueError("Different observations")
    return dict(clean=original,censored=damaged)


def hits(path):
    cp = path/"out"/WORKING/"high_sensitivity_checkpoint"
    return {name:digest(cp/name) for name in ("gene_names.txt","gene_to_species.npy","hit_queries.npy",
                                            "hit_scores.npy","hit_targets.npy")}


def audit(path,mode,result,prepared):
    name,truth,entries,owners,species = prepared
    source = {Path(v["path"]).name:v["sha256"] for v in entries}
    if {f.name:digest(f) for f in (path/"input").iterdir()}!=source or result["case"]!=name or result["mode"]!=mode:
        raise ValueError("Different input")
    record = dict(status=result["status"],log=digest(path/"native.log"),command=digest(path/"command.json"),
                  elapsed=digest(path/"elapsed.txt"),hits=hits(path))
    if result["status"]!="complete":
        if mode!="phy" or result["status"] not in ("no_connected_markers","no_eligible_markers"):
            raise ValueError("Unregistered failure")
        return record,None
    pred,files = cli.load_predictions(cli.sim.METHOD if mode=="phy" else cli.sim.SEQUENCE_METHOD,
                                      path/"out",owners,species)
    score = cli.score_pairs(pred,truth["ortholog_pairs"],owners)
    audit = read(path/"audit.json")
    hashed = {k:v for k,v in record["hits"].items() if k.startswith("hit_")}
    output = {**hashed,**{p.name:digest(p) for p in files}}
    if (score!=audit["result"] or output!=audit["outputs"] or digest(path/"metrics.json")!=audit["metrics"]
            or any(float(result[k])!=score[k] for k in ("tp","fp","fn","predicted_pairs","precision","recall","f1"))):
        raise ValueError("Changed scientific result")
    record["audit"] = digest(path/"audit.json")
    return record,{tuple(sorted((a,b))) for a,b in pred}


def original(name,mode):
    root, = [p for p in (REC/"results").glob("R034?-dev") if (p/name/(mode+".json")).is_file()]
    manifest = read(root/"verified.json")
    if any(digest(root/k)!=v for k,v in manifest["files"].items()):
        raise ValueError("Changed clean control")
    score = read(root/name/(mode+".json"))
    expected, = (r for r in rows(root/"scores.tsv") if r["case"]==name and r["mode"]==mode)
    if any(str(v)!=expected[k] for k,v in score.items() if v is not None):
        raise ValueError("Different control metrics")
    return root/name/mode,score


def validate_clean(name,mode,result):
    folder = REC/"results/R133-dev"
    path = folder/"scores.tsv"
    if read(folder/"verified.json")["files"][path.name]!=digest(path):
        raise ValueError("Changed R133")
    tag = "unrestricted" if mode=="seq" else "few_and_unseen"
    expected = [r for r in rows(path) if r["stage"]=="dev" and r["mode"]==mode and
                r["experiment"]==tag and f"{r['condition']}_{r['seed']}"==name]
    if result["status"]=="complete":
        if len(expected)!=1 or any(result[k]!=int(expected[0][k]) for k in ("tp","fp","fn")):
            raise ValueError("Changed R133 result")
    elif expected or result["status"]!=original(name,mode)[1]["status"]:
        raise ValueError("Clean failure not reproduced")


def folder(root,context,arm,mode):
    return root/f"{context}_{arm}_{mode}"


def run_one(dest,inputs,clock):
    name = inputs["clean"][0]
    root = dest/name
    root.mkdir()
    scores,receipts,first = [],{},{}
    for context in CONTEXT:
        prepared = inputs[context]
        for arm in ARMS:
            for mode in ("seq","phy"):
                key = f"{context}_{arm}_{mode}"
                reused = (context,arm)==("clean","control")
                with timed(clock,name+"_"+key):
                    if reused:
                        path,result = original(name,mode)
                    else:
                        path = folder(root,context,arm,mode)
                        build = BUILD if arm=="control" else FROZEN
                        fallback = cli.sim.failure
                        with patch.object(cli.sim,"failure",lambda s,t: classify_failure(s,t,fallback)):
                            result = cli.run_arm(path,mode,prepared,build)
                        write(root/(key+".json"),result)
                    receipt,_ = audit(path,mode,result,prepared)
                    if receipt["hits"]!=first.setdefault(context,receipt["hits"]):
                        raise ValueError("Initial sequence search changed")
                    if context=="clean" and arm=="recovery":
                        validate_clean(name,mode,result)
                    scores.append(dict(**result,context=context,arm=arm,reused=reused))
                    receipts[key] = receipt
    write(root/"checks.json",receipts)
    return [dict(**s,checks=digest(root/"checks.json")) for s in scores]


def run(dest,index,sha):
    if not 0<=index<SHARDS or task_cpus()!=4:
        raise ValueError("Require R303 shard, 4 cores")
    cpus = cli.sim.pin_cores(4)
    meta = manifest(sha)
    cases = panel.cases()
    dest.mkdir()
    summaries,clock = [],{}
    write(dest/"inputs.json",dict(index=index,parent=sha,tools=panel.identity(),cpus=cpus,source=digest(__file__)))
    for seed in SEEDS[index::SHARDS]:
        for condition in CONDITIONS:
            row = cases[condition,seed]
            prepared = prepare(row,meta)
            results = run_one(dest,prepared,clock)
            summaries.extend(dict(condition=condition,seed=seed,**{k:v for k,v in r.items()
                                  if k not in ("seed","condition")}) for r in results)
            table(dest/f"{condition}_{seed}/results.tsv",results)
    if manifest(sha)!=meta:
        raise ValueError("Changed build")
    table(dest/"scores.tsv",summaries)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=f"p{index}",parent=sha,
          clock=clock,files={p.name:digest(p) for p in dest.iterdir() if p.is_file()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1],int(sys.argv[2]),sys.argv[3])
