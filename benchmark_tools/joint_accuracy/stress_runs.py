"""J016. Frozen R138 controls for shifted developmental histories."""
import argparse
from importlib.metadata import version
import os
from pathlib import Path
import shutil

import joint_runs as jr
from common import REC, SPEED, digest, read, task_cpus, timed, write
from report import table
import joint_scores as scores
from joint_evidence import base, code, finish
import stress_history as sh


def reference(item, owners):
    path = Path(item["truth"])
    history = path.with_name("history.json")
    truth = read(path)
    if digest(path)!=item["truth_sha256"] or digest(history)!=truth["history"]:
        raise ValueError("Truth receipt changed")
    origins,kinds,pairs = {},{},set()
    for i,loc in enumerate(read(history)["loci"]):
        if i!=loc["index"]:
            raise ValueError("Duplicate or missing locus")
        if "excluded" in loc:
            if len(loc["tips"])>1:
                raise ValueError("Unexpected exclusion")
            continue
        ids,new = sh.independent(loc["tree"])
        if (ids!=loc["tips"].keys() or ids & origins.keys()
                or any(owners[g]!=loc["tips"][g][0] for g in ids)):
            raise ValueError("Lineage differs from input")
        for g in ids:
            origins[g] = (i,loc["tips"][g][1])
            kinds[g] = loc["kind"]
        pairs.update(new)
    if (owners.keys()!=origins.keys() or sorted(pairs)!=list(map(tuple,truth["ortholog_pairs"]))
            or len(pairs)!=truth["ortholog_pair_count"]
            or any(origins[x]!=origins[y] or owners[x]==owners[y] for x,y in pairs)):
        raise ValueError("Reference inconsistent")
    return scores.Case(owners,origins,kinds,pairs)


def summarize(item, case):
    meta = read(Path(item["truth"]).with_name("history.json"))["loci"]
    lengths = {}
    for f in Path(item["input"]).glob("*.fasta"):
        with f.open() as source:
            lengths.update({seq.id:len(seq) for seq in jr.SeqIO.parse(source,"fasta")})
    if lengths.keys()!=case.owners.keys() or min(lengths.values())<20:
        raise ValueError("Missing or short input")
    cofamily = scores.grouped(case.origins,case.owners)
    return dict(genes=len(lengths), min_length=min(lengths.values()), max_length=max(lengths.values()),
        varying=sum(len({lengths[g] for g in loc["tips"]})>1
                    for loc in meta if "excluded" not in loc),
        loci=len(meta), excluded=sum("excluded" in loc for loc in meta),
        duplications=sum(loc["duplications"] for loc in meta),
        losses=sum(loc["losses"] for loc in meta),
        unobserved=sum(loc["unobserved"] for loc in meta),
        orthologs=len(case.truth),postroot_paralogs=len(cofamily-case.truth))


def order(key):
    return ("seq","phy") if int(key[1:]) in (0,3,5,6) else ("phy","seq")


def driver():
    return {**jr.scripts(), **code(__file__,sh,scores)}


def verify_trial(path, rec, case):
    if rec["status"]!="complete":
        raise ValueError("No complete control; keep attempt")
    groups,calls = scores.production_evidence(path,rec["mode"],"R138",case.owners)
    m = scores.measures(calls,case.truth,case.owners)
    if any(rec[k]!=m[k] for k in ("tp","fp","fn","precision","recall","f1","coverage","predicted_pairs")):
        raise ValueError("Different independent scores")
    return dict(**case.partition_counts(groups),**case.strata(calls))


def run(output, key):
    spec = sh.design(key)
    if (task_cpus()!=4 or Path(output).name!=output or not output.startswith(f"J016-{key}")
            or shutil.disk_usage(base()).free<200*1024**3):
        raise ValueError("Unexpected allocation or storage")
    cpus = jr.cli.sim.pin_cores(4)
    builds = jr.identities()
    src = driver()
    dest = base()/output
    dest.mkdir()
    env = dict(job=os.environ["SLURM_JOB_ID"],spec=spec,cpus=cpus,driver=src,
               dependencies={m:version(m) for m in ("dendropy","pyvolve","biopython","numpy","scipy")},
               tools={m:digest(shutil.which(m)) for m in ("mafft","FastTree")},
               base=digest(SPEED/"head35/panel/freeze.json"),recovery=digest(REC/"frozen01.json"))
    write(dest/"launch.json",env)
    (dest/"tmp").mkdir()
    os.environ["TMPDIR"] = str(dest/"tmp")
    clock = {}
    with timed(clock,"generate"):
        item = sh.generate(dest/"panel",spec)
        write(dest/"inputs.json",[item])
        prepared = jr.case_inputs(item)
        case = reference(item,prepared[3])
        summary = summarize(item,case)
        write(dest/"summary.json",summary)
    trials = []
    for i,mode in enumerate(order(key)):
        name = f"stress-{mode}-R138"
        with timed(clock,name):
            rec = jr.run_arm(dest/name,mode,"R138",prepared,builds)
        print(key,mode,rec["status"], rec["precision"],rec["recall"],flush=True)
        stats = verify_trial(dest/name,rec,case)
        trials.append(dict(key=key,position=i,view="stress",**rec,**stats))
    if (trials[0]["hit_key"]!=trials[1]["hit_key"] or jr.identities()!=builds
            or driver()!=src or jr.case_inputs(item)!=prepared):
        raise ValueError("Input, inference or primary scores changed")
    table(dest/"runs.tsv",trials)
    finish(dest,clock,{},src,spec=spec,history=digest(dest/"panel/history.json"))


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("output")
    ap.add_argument("key",choices=sh.KEYS)
    args = ap.parse_args()
    run(args.output,args.key)
