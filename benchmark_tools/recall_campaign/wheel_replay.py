"""R658: cross-check installed CPU wheels against R150/R152, without tuning."""
import os
from pathlib import Path
import shutil
import subprocess
import sys

import sim_compare_audit as prior
import wheel_build as wheel
from common import PHY, HERE, REC, WORKING, digest, read, task_cpus, write
from paired_timing import both, upstream
from panel import rows
from report import table
from timed_results import fingerprint

BUILDS = REC/"results/R657b-all"
RECEIPT = "888f387bf3b3426fe90bc4019d490940b8ac0e4e2fc5d1add99727096c21c445"
PROFILES = {"avx4":("native",4,True), "avx1":("native",1,True),
            "scalar4":("baseline",4,True), "scalar1nojit":("baseline",1,False)}
CASES = (("divergent",73261201),("turnover",73261201),("turnover",73261301))
TREES = ("orthohmm_pairwise_orthologs.tsv","orthohmm_pairwise_orthologs_confidence.tsv",
    "orthohmm_hierarchical_orthogroups.tsv","orthohmm_root_hogs.tsv","orthohmm_recovery.tsv",
    "orthohmm_reconciliation_nodes.tsv","species_tree.rooted.nwk")


def verified_root(dest,target,threads,jit):
    receipt = BUILDS/"verified.json"
    if (digest(receipt)!=RECEIPT or digest(wheel.__file__)!=read(receipt)["script"]
            or digest(BUILDS/"builds.tsv")!=read(receipt)["files"]["builds.tsv"]):
        raise ValueError("Build evidence mismatch")
    selected, = [r for r in rows(BUILDS/"builds.tsv") if r["target"]==target]
    data = BUILDS/target
    package = data/"site"
    probe = data/"probe.json"
    whl, = (data/"wheels").glob("*.whl")
    if (digest(probe)!=selected["probe"] or digest(whl)!=selected["wheel"]
            or selected["commit"]!=wheel.release()["app"]):
        raise ValueError("Incorrect wheel provenance")
    env = wheel.environ(package,dest,threads,jit)
    result, files = wheel.probe(package,dest,env,target,jit)
    if read(probe)!=dict(probe=dict(result,jit=True),files=files):
        raise ValueError("Changed wheel contents")
    return package, env, selected


def check_products(d, ref, mode, threads):
    expected = fingerprint(ref)
    if fingerprint(d)!=expected:
        raise ValueError("Changed HMM scores, hits or gene labels")
    match = upstream(d,ref,mode)
    names = [Path("orthohmm_orthogroups.txt"),Path(WORKING)/"orthohmm_edges_clustered.txt"]
    if mode=="phy":
        names.extend(Path(PHY)/f for f in TREES)
    for f in names:
        match[f.name] = both(d/"out"/f,ref/"out"/f)
    meta = read(d/"metrics.json")
    if (not meta["metadata"]["family_recovery"] or meta["metadata"]["cpu_budget"]!=threads
            or meta["metadata"]["search_threads_per_worker"]!=threads
            or any(x not in meta["stages"] for x in ("family_recovery","missing_taxon_search"))
            or ("phylogeny" in meta["stages"]) != (mode=="phy")):
        raise ValueError("Missing stages or wrong CPU budget")
    return dict(fingerprint=expected,products=prior.plan.compact_hash(match),
                groups=match[names[0].name],edges=match["orthohmm_edges.txt"],
                pairs=match.get(TREES[0],"NA"),reconciliation=match.get(TREES[5],"NA"),
                scores=meta["counts"]["significant_hits"],n_groups=meta["counts"]["orthogroups"])


def replay_case(d, prep, inventory, meta, source, mode, threads, env):
    case,truth,files,owners,species = prep
    d.mkdir(parents=True)
    (d/"input").mkdir()
    (d/"out").mkdir()
    for r in files:
        f = Path(r["absolute_path"])
        shutil.copyfile(f,d/"input"/f.name)
    cmd = prior.plan.sim.command_for("new-"+mode,d,sys.executable,"mafft")
    for key in ("-c", "--threads_per_worker"):
        cmd[cmd.index(key)+1] = str(threads)
    cmd.append("--family_recovery")
    write(d/"command.json",dict(cmd=cmd,inputs=inventory))
    print("START",d.name,case,flush=True)
    with (d/"native.log").open("x") as log:
        subprocess.run(cmd,cwd=d,env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
    if inventory!={p.name:digest(p) for p in (d/"input").iterdir()}:
        raise ValueError("Input mismatch")
    ref = source["base"]/case/mode
    old, calls, groups = prior.native.audit(source["base"],prep,mode,REC/"frozen01")
    if calls is None or source["truth"]!=meta["truth"]:
        raise ValueError("Invalid control")
    matches = check_products(d,ref,mode,threads)
    for name in ("precision","recall","f1","tp","fp","fn"):
        if str(old[name])!=source["scores"][mode][name]:
            raise ValueError("Unexpected original prediction")
    sim = prior.plan.sim
    predictions,_ = sim.load_predictions(sim.sim.METHOD if mode=="phy" else sim.sim.SEQUENCE_METHOD,
                                        d/"out",owners,species)
    actual = sim.score_pairs(predictions,truth["ortholog_pairs"],owners)
    if (len(predictions)!=len(calls) or prior.native.pair_set(predictions)!=calls
            or any(actual[k]!=old[k] for k in ("precision","recall","f1","tp","fp","fn"))):
        raise ValueError("Scientific outputs changed")
    return dict(case=case,mode=mode,input_digest=meta["input_digest"],command=digest(d/"command.json"),
                original=digest(ref/"audit.json"),**matches,**{k:actual[k] for k in
                ("precision","recall","f1","tp","fp","fn")})


def run(label):
    profile = label.split("-")[1]
    target,threads,jit = PROFILES[profile]
    if task_cpus()!=threads:
        raise ValueError("Wrong allocation")
    cores = prior.plan.sim.sim.pin_cores(threads)
    dest = REC/"results"/label
    dest.mkdir()
    root, env, wheel_info = verified_root(dest,target,threads,jit)
    source = prior.stored()
    sources = {(r["condition"],int(r["seed"])):(r,doc) for r,doc in zip(*prior.plan.inputs(),strict=True)}
    result = []
    for key in CASES:
        meta, doc = sources[key]
        prep, inventory = prior.plan.materialize(meta,doc)
        run = prior.OH[meta["phase"]][1]
        for mode in ("seq","phy"):
            row = replay_case(dest/prep[0]/mode,prep,inventory,meta,source[(run,*key)],mode,threads,env)
            result.append(dict(target=target,threads=threads,jit=jit,reference=run,**row))
    if wheel.inventory(root/"orthohmm")!=read(root.parent/"probe.json")["files"]:
        raise ValueError("Runtime changed")
    table(dest/"replay.tsv",result)
    write(dest/"verified.json",dict(dataset=profile,cores=cores,job=os.environ["SLURM_JOB_ID"],
        wheel=wheel_info["wheel"],build=RECEIPT,script=digest(__file__),files={"replay.tsv":digest(dest/"replay.tsv")}))


if __name__ == "__main__":
    run(sys.argv[1])
