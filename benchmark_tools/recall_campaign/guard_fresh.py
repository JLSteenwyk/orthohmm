"""R962. Fresh compact-path implementation check; not a new timing panel."""
import fcntl
import os
import shutil
import sys
from types import SimpleNamespace

from common import HERE,REC,SPEED,digest,read,task_cpus,timed,write
import fresh_cli
import guard_types as guard
import paired_timing as paired
from report import table
from validation_register import records


TARGET = {"seq":"R179A02-ob4-seq","phy":"R179A03-ob4-phy"}
SAME = ("genes","groups","search_data","partition","output","native","tree","events",
        "scientific_files","evidence","edges","candidates","gene_trees","alignments")


def matches(entry,reference):
    if (entry["mode"]!=reference["mode"] or entry["dataset"]!="ob4"
            or not entry["recovery"] or reference["recovery"]!="True" or entry["pilot"]):
        raise ValueError("Wrong execution")
    for field in SAME:
        if str(entry[field])!=reference[field]:
            raise ValueError("Different compact product: "+field)


def audit(path,stamp,receipt,mode):
    data = paired.record(path,pilot=False,freeze=stamp)
    root = REC/"production"/TARGET[mode]
    ref, = records("R179_records",run=root.name)
    if digest(root/"verified.json")!=ref["receipt"]:
        raise ValueError("Earlier receipt")
    plan = dict(arm="candidate",dataset="ob4",size=4,mode=mode,freeze=stamp)
    base = read(paired.PANEL/"freeze.json")
    ext = read(SPEED/"head35/verify36/transfer.json")["runtimes"]["new"]
    m,v,cost = (read(path/name) for name in ("manifest.json","validation.json","resources.json"))
    paired.audit_manifest(path,m,plan,receipt,base,ext)
    paired.panel.recheck_resources(path,cost,m)
    main,_ = paired.products(path,v,mode,True)
    paired.panel.recheck(path,m["method"],m["inputs"],main)
    paired.panel.check_timing_settings(path,m)
    before = paired.upstream(path,root,mode)
    data.update(events=v.get("events","NA"),evidence=v.get("recovery_sha256","NA"),
                scientific_files=v["scientific_files"],edges=before["orthohmm_edges.txt"],
                candidates=before.get("phylogeny_candidate_superfamilies.txt","NA"),
                gene_trees=before.get("gene_trees","NA"),alignments=before.get("alignments","NA"))
    matches(data,ref)
    # Dataset is stored by the parent collector, not the individual CLI.
    data.pop("dataset")
    return dict(prior=root.name,**data,prior_receipt=ref["receipt"],samples=cost["samples_sha256"])


def run(label,name,stamp):
    if (task_cpus()!=32 or label!="R962-ob4" or shutil.disk_usage(REC).free<180*2**30 or
            digest(HERE/"R961_frozen.json")!=stamp or digest(fresh_cli.__file__)!=paired.RUNNER):
        raise ValueError("Resources, launch or freeze")
    receipt = guard.build(name,stamp)
    if receipt["status"]!="frozen":
        raise ValueError("Uncommitted release")
    dest = REC/"results"/label
    dest.mkdir()
    clock = {}
    rows = []
    with (REC/"production/.timing.lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        for mode in TARGET:
            args = SimpleNamespace(dataset="ob4",mode=mode,pilot=False,receipt=name+".json",
                                   freeze_sha=stamp,unmodified=False,min_free_gib=180)
            path = dest/("R962-ob4-"+mode)
            with timed(clock,mode):
                fresh_cli.run(args,path)
            with timed(clock,mode+"_checks"):
                rows.append(audit(path,stamp,receipt,mode))
    guard.build(name,stamp)
    table(dest/"products.tsv",rows)
    write(dest/"verified.json",dict(dataset="ob4",job=os.environ["SLURM_JOB_ID"],build=stamp,
          source=digest(__file__),clock=clock,driver=paired.RUNNER,
          files={"products.tsv":digest(dest/"products.tsv")},runs={r["run"]:r["receipt"] for r in rows}))


if __name__=="__main__":
    run(*sys.argv[1:])
