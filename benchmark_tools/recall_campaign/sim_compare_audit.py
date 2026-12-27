"""R653: paired recovery and comparator sets on all eighty post-lock histories."""
from collections import Counter
import os
import sys

import sim_competitor as plan
import simulation_report as native
from common import BUILD,HERE,REC,digest,read,write
from panel import rows
from report import table
from screen_report import cost
from synteny_check import from_groups,native as reverse,prior
from synteny_score import NAMES
from benchmark_tools.audit_ob_orthofinder_provenance import read_groups

SHA = "3f217eba6c2330238c598ee34381c4f89b4bad4a938c98e7668ab16ce0f37b67"
OH = {"final":("R149","R150"),"additional_large":("R151","R152")}
KEYS = ("tp","fp","fn","precision","recall","f1","predicted_pairs","coverage",
        "false_positive_rate","false_negative_rate","groups","fragmented","merged","singletons")


def stored():
    verified = {}
    for stage,labels in OH.items():
        for run in labels:
            for r in rows(HERE/(run+"_jobs.tsv")):
                base = plan.ROOT/r["run"]
                receipt = prior(base,r["sha256"])
                m = read(base/"inputs.json")
                if (m["job"]!=r["job"] or receipt["job"]!=r["job"] or m["stage"]!=stage
                        or len(m["cpus"])!=4 or len(m["cases"])!=receipt["count"]):
                    raise ValueError("Incorrect OrthoHMM2 receipt")
                for cond,seed,stamp in m["cases"]:
                    k = run,cond,int(seed)
                    if k in verified:
                        raise ValueError("Repeated OrthoHMM2 case")
                    verified[k] = dict(base=base,truth=stamp,scores={})
            for r in rows(HERE/(run+"_scores.tsv")):
                d = verified[run,r["condition"],int(r["seed"])]
                if r["mode"] in d["scores"] or d["truth"]!=r["truth_sha256"]:
                    raise ValueError("Wrong OrthoHMM2 cohort")
                d["scores"][r["mode"]] = r
    if len(verified)!=160 or any(set(d["scores"])!=set(plan.FAMILIES) for d in verified.values()):
        raise ValueError("Missing OrthoHMM2 runs")
    return verified


def reference(source,prep,record):
    _,truth,_,_,_ = prep
    for build,run in zip((BUILD,REC/"frozen01"),OH[record["phase"]],strict=True):
        meta = source[run,record["condition"],int(record["seed"])]
        entry,pairs,extra = native.audit(meta["base"],prep,record["mode"],build)
        metrics = dict(entry,**extra)
        prior_scores = meta["scores"][record["mode"]]
        if (pairs is None or meta["truth"]!=record["truth"] or
            any(str(metrics[k])!=prior_scores[k] for k in (*KEYS,"output_sha256","group_sha256")) or
            metrics["tp"]+metrics["fn"]!=len(truth["ortholog_pairs"])):
            raise ValueError("Control inputs or score changed")
        yield pairs


def structure(groups,families,owners):
    def indexes(cells):
        cells = list(cells)
        labels = {g:i for i,cell in enumerate(cells) for g in cell}
        if (not all(cells) or sum(map(len,cells))!=len(owners) or labels.keys()!=owners.keys()):
            raise ValueError("Incomplete or duplicated inventory")
        return labels
    # Extinct founders have an empty descendant set in the simulation truth.
    surviving = [family for family in families if family]
    assignment,ref = indexes(groups),indexes(surviving)
    n = sum(len(g)==1 for g in groups)
    return dict(groups=len(groups),singletons=n,singleton_fraction=n/len(owners),
        n_families=len(families),empty_founders=len(families)-len(surviving),
        fragmented=sum(len({assignment[x] for x in f})>1 for f in families),
        merged=sum(len({ref[x] for x in g})>1 for g in groups))


def relations(dest,mode,prepared,checked):
    _,truth,_,owners,species = prepared
    true = native.pair_set(truth["ortholog_pairs"])
    raw,_ = plan.sim.load_predictions(NAMES[True,mode],dest/"out",owners,species)
    score = plan.sim.score_pairs(raw,truth["ortholog_pairs"],owners)
    ids = {g:i for i,g in enumerate(sorted(owners))}
    groups_file, = (dest/"out").glob("Results_*/Orthogroups/Orthogroups.txt")
    if mode=="seq":
        check,_ = from_groups(groups_file,ids,owners)
        duplicates = 0
    else:
        check,duplicates = reverse(dest,"of",ids,owners)
        if len(check)!=checked["distinct_pairs"]:
            raise ValueError("Inconsistent native count")
    pairs = native.pair_set(raw)
    independent = {min(ids[a],ids[b])*len(ids)+max(ids[a],ids[b]) for a,b in pairs}
    cross = (len(owners)**2-sum(x*x for x in Counter(owners.values()).values()))//2
    if (len(pairs)!=len(check) or set(check)!=independent or score["undefined_ratios"] or
        len(pairs&true)!=score["tp"] or len(pairs-true)!=score["fp"] or len(true-pairs)!=score["fn"]
            or len(raw)-len(pairs)!=score["duplicate_prediction_rows"]):
        raise ValueError("Group projection or pair readback mismatch")
    groups = list(read_groups(groups_file,True))
    structural = structure(groups,list(truth["families"].values()),owners)
    if structural["groups"]!=checked["groups"]:
        raise ValueError("Different orthogroup count")
    stats = dict(**structural,genes=len(owners),taxa=len(species),cross_species=cross,
             coverage=score["pair_endpoint_coverage"],false_negative_rate=1-score["recall"],
             false_positive_rate=score["fp"]/(cross-len(true)),reverse_duplicates=duplicates,
             calls=plan.compact_hash(sorted(pairs)),**{k:v for k,v in score.items()
             if k in KEYS or k in ("eligible_true_pairs","duplicate_prediction_rows")})
    return stats,pairs,true


def overlap(true,a,b,c):
    """Disjoint truth x observed membership patterns: a=original, b=recovery, c=OF."""
    delta = {}
    universe = true|a|b|c
    for state,subset in (("true",true),("false",universe-true)):
        for bits in range(8):
            remain = subset
            for bit,arm in zip((4,2,1),(a,b,c),strict=True):
                remain = remain & arm if bits & bit else remain - arm
            if bits or state=="true":
                delta[state+"_"+format(bits,"03b")] = len(remain)
    if sum(delta.values())!=len(universe):
        raise ValueError("Non-exhaustive intersection")
    return delta


def one(record,doc,source,stamp):
    prepared,expected = plan.materialize(record,doc)
    name,mode = prepared[0],record["mode"]
    dest = plan.ROOT/record["batch"]/name
    receipt = prior(dest,stamp)
    exe,info,tool = plan.tools(dest)
    cmd = read(dest/"command.json")
    if (receipt["case"]!=name or receipt["status"]!=0 or receipt["mode"]!=mode or
            receipt["inputs"]!=record["input_digest"] or receipt["truth"]!=record["truth"] or
            cmd!=dict(case=name,cmd=plan.command(dest,mode,exe),tool=tool,inputs=expected,env=info["environment"])):
        raise ValueError("Unverified OF3 execution")
    plan.of.check_files(dest,expected,info)
    validated = plan.of.tools.validate(dest,"of-"+mode)
    if validated!=read(dest/"validation.json"):
        raise ValueError("Native replay differs")
    stats,of,true = relations(dest,mode,prepared,validated)
    a,b = reference(source,prepared,record)
    tag = {k:record[k] for k in ("batch","index","phase","condition","seed","mode","truth","input_digest")}
    scores = dict(**tag,case=name,receipt=stamp,**read(dest/"clock.json"),**stats)
    return scores,dict(**tag,**overlap(true,a,b,of))


def batch_receipt(batch):
    root = plan.ROOT/batch
    locked,items = plan.selected(batch,SHA)
    receipt = root/"verified.json"
    job = cost(receipt)
    v = prior(root,job["sha256"])
    manifest = read(root/"manifest.json")
    if (manifest["selected"]!=[row for row,_ in items] or v["job"]!=manifest["job"] or
        len(set(manifest["cores"]))!=4 or manifest["tool"]!=locked["tool"] or
        manifest["code"]!=digest(plan.__file__) or v["source"]!=SHA or manifest["source"]!=SHA
        or v["batch"]!=batch or manifest["batch"]!=batch):
        raise ValueError("Incorrect comparator batch")
    return dict(run=batch,dataset=items[0][0]["phase"],**job),items,list(rows(root/"cases.tsv"))


def run(dest):
    dest.mkdir()
    source = stored()
    jobs,scores,sets = [],[],[]
    for label in plan.FAMILIES.values():
        for n in range(8):
            batch = label+"p"+str(n)
            job,items,entries = batch_receipt(batch)
            jobs.append(job)
            for (record,doc),case in zip(items,entries,strict=True):
                row,events = one(record,doc,source,case["receipt"])
                if any(str(row[k])!=value for k,value in case.items()):
                    raise ValueError("Clock or identity changed")
                scores.append(row)
                sets.append(events)
            print(batch,"verified",len(entries),flush=True)
    if len({(r["index"],r["mode"]) for r in scores})!=160 or len({r["job"] for r in jobs})!=16:
        raise ValueError("Incomplete comparison")
    for name,records in (("jobs",jobs),("scores",scores),("overlap",sets)):
        table(dest/f"{name}.tsv",records)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset="all",code=digest(__file__),
             lock=SHA,files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(plan.ROOT/sys.argv[1])
