"""R360. Research-only replacement of the missing species-guide step, not a CLI benchmark."""
import os
import sys
from unittest.mock import patch

import guide_transfer as estimate
from common import HERE,PHY,REC,WORKING,digest,read,task_cpus,timed,write
from guide_child import SOURCE
from panel import rows
from partial_review import source
from report import table
from timed_results import fingerprint

cli = estimate.cli
SHARDS = 8


def lock():
    cli.validate()
    entries = []
    owner = {}
    for i in range(4):
        folder = REC/f"results/R359-p{i}"
        binding = source(folder)["lock"]
        if binding["code"]!=digest(estimate.__file__):
            raise ValueError("Changed guide estimation")
        for r in rows(folder/"trees.tsv"):
            entries.append(r)
            owner[r["case"],r["method"]] = folder/r["case"]/(r["method"]+".nwk")
    name = estimate.choice(entries)
    if name!="observed":
        raise ValueError("Not the registered dense guide")
    active = [r for r in entries if r["method"]==name and r["status"]!="complete"]
    return [(r,owner[r["case"],name]) for r in sorted(active,key=lambda r:(int(r["taxa"]),r["case"]))]


def controls(r):
    stage = REC/"simulation"/r["stage"]
    info, = (a for a in read(stage/"verified.json")["datasets"] if a["parent"]==r["case"])
    item = cli.sim_cli.case_inputs(info,stage.name)
    strict, = (REC/"results").glob(f"R291-x{r['taxa']}p?/strict/{r['case']}")
    if read(strict/"status.json")["status"]!=r["status"]:
        raise ValueError("Not a failed strict case")
    return strict,item


def adapt(original,path,sha):
    def call(*args):
        cmd = original(*args)
        if cmd[:3]!=[sys.executable,"-m","orthohmm"] or "--species_tree" in cmd:
            raise ValueError("Unexpected upstream")
        return [sys.executable,str(HERE/"guide_child.py"),str(REC/"frozen01/orthohmm"),
                 str(path),sha,*cmd[3:]]
    return call


def verify(r,path,root,strict):
    tree = root/"out"/PHY
    proof = read(tree/"provenance_manifest.json")
    if (proof["species_tree_source"]!=SOURCE or
        proof["species_tree_inference"]!=read(tree/"research_guide.json") or
        proof["species_tree_sha256"]!=r["estimated_tree"] or digest(path)!=r["estimated_tree"]
        or digest(tree/"species_tree.rooted.nwk")!=r["estimated_tree"]):
        raise ValueError("Not the R359 inference")
    cfg = read(root/"metrics.json")["metadata"]
    if (not cfg["family_recovery"] or cfg["species_tree_mode"]!="infer" or
        cfg["phylogeny"]!="reconcile" or cfg["cpu_budget"]!=4 or fingerprint(root)!=fingerprint(strict)):
        raise ValueError("Component mismatch")
    for key in ("phylogeny_candidate_superfamilies.txt","phylogeny_candidate_merges.json","orthohmm_edges.txt"):
        if digest(root/"out"/WORKING/key)!=digest(strict/"out"/WORKING/key):
            raise ValueError("Changed upstream: "+key)


def run(dest,i):
    if not 0<=i<SHARDS or task_cpus()!=4:
        raise ValueError("Wrong resources")
    cpu = cli.sim_cli.sim.pin_cores(4)
    build = cli.validate()
    items = lock()[i::SHARDS]
    dest.mkdir()
    clock,attempts = {},[]
    meta = dict(job=os.environ["SLURM_JOB_ID"],source=digest(__file__),child=digest(HERE/"guide_child.py"),
                index=i,cpu=cpu,dataset=f"p{i}")
    write(dest/"inputs.json",meta)
    for r,path in items:
        name = r["case"]
        strict,prepared = controls(r)
        root = dest/name
        call = adapt(cli.sim_cli.command_for,path,r["estimated_tree"])
        with timed(clock,"infer_"+name),patch.object(cli.sim_cli,"command_for",call):
            result = cli.sim_cli.run_arm(root,"phy",prepared,build)
            write(root/"status.json",result)
        with timed(clock,"verify_"+name):
            if result["status"]!="complete":
                raise ValueError("Incomplete guided inference")
            verify(r,path,root,strict)
            cli.audit(root,"phy",result,prepared)
            attempts.append(dict(taxa=r["taxa"],condition=r["condition"],seed=r["seed"],
                    tree=r["estimated_tree"],source=SOURCE,**result))
    if build!=cli.validate():
        raise ValueError("Modified build")
    table(dest/"attempts.tsv",attempts)
    write(dest/"verified.json",dict(**meta,clock=clock,
          files={p.name:digest(p) for p in dest.iterdir() if p.is_file()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1],int(sys.argv[2]))
