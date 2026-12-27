"""R897. Verify blinded switches first; score only after each roster is present."""
from collections import defaultdict
import os
import sys
from unittest.mock import patch

from common import HERE, digest, read, task_cpus, write
from endpoint_tables import keyed
from report import table
import representation_scores as score
import tie_runs as design
from tie_worker import encoding

runs,rep = design.runs, design.runs.rep
src = runs.src
KEY = ("case","kind","mode","arm")
ARM = ("case","mode","arm")
PIN = ("switch","plan","contrast")


def exposure(path, trial, row, plan):
    file = path/"contrast.json"
    if (read(path/"ties.json")!=plan or trial["plan"]!=digest(path/"ties.json")
            or trial["contrast"]!=digest(file)):
        raise ValueError("Changed trial files")
    data = read(file)
    roots,queries = data["roots"],data["queries"]
    counters = read(path/"metrics.json")["counts"]
    if (data["plan"]!=encoding(plan) or len(queries)!=int(row["arm"]=="recovery")
            or len(roots)!=counters.get("phylogeny_reconciled_families",0)
            or len({r[0] for r in roots})!=len(roots)):
        raise ValueError("Changed intervention population")
    switch = plan["switch"]
    t = sum(ref!=used for _,ref,used in roots)
    if t and "T" not in switch:
        raise ValueError("Unrequested root change")
    q = queries[0] if queries else None
    if q and (q["requests"]!=counters["recovery_representatives"]
              or q["used"]!=q["new" if "R" in switch else "old"]
              or bool(q["exchanged"])!=(q["old"]!=q["new"])):
        raise ValueError("Wrong representative switch")
    return dict(trees=len(roots),switched_roots=t,reps=q["requests"] if q else 0,
                exchangeable=len(q["exchanged"]) if q else 0,
                old_roots=encoding([k[:2] for k in roots]),
                new_roots=encoding([(k[0],k[2]) for k in roots]),
                old_queries=q["old"] if q else "NA",new_queries=q["new"] if q else "NA")


def one(folder,trial,entry,ref,sham):
    source,owners,remap = rep.audit(entry,runs.BASE,runs.INPUTS)
    mapping = rep.mapping(rep.load(rep.source(entry,runs.BASE)),"genes")["genes"]
    row = {k:v for k,v in trial.items() if k not in PIN}
    mode,arm,code = row["mode"],row["arm"],trial["switch"]
    path = runs.path(folder/code,entry,mode,arm)
    plan = design.plan(mapping,entry["kind"],mode,arm,code)
    with patch.object(src,"command",design.program):
        if not score.attempt(path,row,source,entry):
            raise ValueError("Failed intervention")
    x = exposure(path,trial,row,plan)
    out = path/"out"
    products = src.products(out,mode,arm)
    groups,calls,_ = rep.pairs.infer(out,owners,arm,mode)
    art,back,mapped = score.keyed.recover(out,mode,remap,owners,groups,calls)
    art.update(files=str(products["file_count"]),raw=products["scientific_files"],
               recovery=products["evidence"])
    clustered = [r.split() for r in (out/src.WORK/"orthohmm_edges_clustered.txt").read_text().splitlines()]
    if score.keyed.partition(clustered,{v:k for k,v in remap["genes"].items()})!=art["partition"]:
        raise ValueError("Work and final partitions differ")
    counts = rep.pairs.score(mapped,back,ref)
    fixed = ("hits","edges","candidates","guide","aligned","unrooted")
    if "T" not in code:
        fixed += ("rooted","events")
    if code=="sham":
        fixed = tuple(art)
    if any(art.get(k,"NA")!=sham[k] for k in fixed) or art["calls"]!=counts["calls"]:
        raise ValueError("Upstream change or nonidentical sham: "+str(path))
    key = {k:row[k] for k in ("phase","seed","condition",*KEY)}
    return dict(**key,switch=code,**counts),dict(**key,switch=code,**x,**art),mapped


def compare(cell,native,opposite):
    before = native^opposite
    moved = native^cell
    return dict(original=len(before),switched=len(moved),resolved=len(before&moved),
                induced=len(moved-before),remaining=len(cell^opposite))


def summarize(data,options):
    scores,artifacts,distances = [],[],[]
    for kind in design.KINDS:
        opposite = next(k for k in design.KINDS if k!=kind)
        _,base,native = data[kind,"sham"]
        other = data[opposite,"sham"][2]
        for code in options:
            score_,art,calls = data[kind,code]
            expected = data[kind,"T" if "T" in code else "sham"][1]
            if (any(art[k]!=base[k] for k in ("trees","reps","old_queries","new_queries",
                                               "exchangeable","old_roots"))
                    or any(art[k]!=expected[k] for k in ("switched_roots","new_roots","rooted","events")
                           if k in art)):
                raise ValueError("Changed fixed boundary")
            scores.append(score_)
            artifacts.append(art)
            distances.append(dict(**{k:art[k] for k in (*KEY,"switch")},
                                  **compare(calls,native,other)))
    return scores,artifacts,distances


def run(label,parent,signature):
    if task_cpus()!=1 or signature!=design.signature():
        raise ValueError("Changed signatures or resources")
    module = runs.BASE/parent
    part = int(parent.split("-p")[1])
    receipt = read(module/"verified.json")
    if (receipt["driver"]!=signature or digest(module/"attempts.tsv")!=receipt["files"]["attempts.tsv"]
            or receipt["source"]!=digest(runs.INPUTS/"verified.json")
            or receipt["installation"]!=digest(runs.stock.APP/"verified.json")):
        raise ValueError("Missing attempt roster")
    dest = runs.BASE/label
    dest.mkdir()
    panel = runs.panel(part)
    eligible = {(rep.identity(r),r["kind"]):r for r in panel if r["kind"] in design.KINDS}
    trials = keyed(list(runs.src_file(module/"attempts.tsv")),*KEY,"switch")
    original = keyed(runs.sim.rows("R783_artifacts"),*KEY)
    prior = keyed(runs.sim.rows("R783_scores"),*KEY)
    outputs = defaultdict(list)
    for case in sorted({k[0] for k in eligible}):
        if receipt["pilot"] and case!=receipt["pilot"]:
            continue
        row = eligible[case,"matched"]
        ref = rep.pairs.labels(rep.root(row,runs.BASE),row)
        for mode,arm,options in design.CELLS:
            data = {}
            for kind in design.KINDS:
                key = case,kind,mode,arm
                entry = eligible[case,kind]
                for code in options:
                    trial = trials.pop((*key,code))
                    data[kind,code] = one(module,trial,entry,ref,original[key])
                if any(str(v)!=prior[key][k] for k,v in data[kind,"sham"][0].items() if k!="switch"):
                    raise ValueError("Different sham score")
            for target,rows in zip(("scores","artifacts","distances"),summarize(data,options),strict=True):
                outputs[target].extend(rows)
        print(case,len(outputs["scores"]),flush=True)
    if trials or len(outputs)!=3:
        raise ValueError("Unexamined contrasts")
    for name,items in outputs.items():
        table(dest/(name+".tsv"),items)
    write(dest/"verified.json",dict(driver=digest(__file__),job=os.environ["SLURM_JOB_ID"],
          dataset=f"p{part}",parent=digest(module/"verified.json"),protocol=signature,
          files={p.name:digest(p) for p in dest.glob("*.tsv")}))


if __name__=="__main__":
    run(*sys.argv[1:])
