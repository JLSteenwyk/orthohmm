"""R708-709. Verify the last completed QfO checkpoint and isolate the second search.

These are readback and component tests. Never resume a primary timing from them.
"""
import faulthandler
import os
from pathlib import Path
import sys

import numpy as np
from orthohmm import orthohmm as app
from orthohmm import recovery_pipeline as pipeline
from orthohmm.accuracy import load_accuracy_checkpoint
from orthohmm.search import missing_taxa
from orthohmm.search.sequences import SequenceStore
from orthohmm.metrics import PipelineMetrics
from common import HERE,REC,WORKING,digest,read,write,task_cpus,timed
from release_check import roster,verify_package
from report import table
from timed_results import fingerprint


PRIOR = REC/"confirmation/R144-qfo-seq"
ORIGINAL = REC/"production/failed_109282_R541C-qfo-seq"
TRACE = REC/"results/R001-qfo"
PATH = ORIGINAL/"out"/WORKING
CHECK = PATH/"high_sensitivity_checkpoint"
PART = "orthohmm_edges_clustered.txt"


def check():
    ref = roster()["qfo","seq"]
    old = read(PRIOR/"verified.json")
    build = read(HERE/"R540_frozen.json")
    verify_package(build)
    case = read(ORIGINAL/"manifest.json")
    cost = read(ORIGINAL/"resources.json")
    if (Path(app.__file__).parent!=REC/build["build"]/"orthohmm" or case["job"]!="109282" or
        cost["exit"]!=-11 or cost["oom_kills"] or cost["affinity_violations"] or
        digest(ORIGINAL/"samples.jsonl")!=cost["samples_sha256"] or
        case["freeze_sha"]!=digest(HERE/"R540_frozen.json") or case["code"]!=build["files"] or
        digest(PRIOR/"verified.json")!=ref["execution"] or
        any(digest(PRIOR/k)!=v for k,v in old["files"].items()) or
        case["inputs"]!=read(PRIOR/"manifest.json")["inputs"] or
        {p.name:digest(p) for p in (ORIGINAL/"input").iterdir()}!=case["inputs"]):
        raise ValueError("Invalid provenance")
    search = read(CHECK/"manifest.json")
    old_chk = PRIOR/"out"/WORKING/CHECK.name
    if (not search["complete"] or fingerprint(ORIGINAL)!=ref["search"] or
        digest(CHECK/"manifest.json")!=digest(old_chk/"manifest.json")):
        raise ValueError("QfO primary search changed")
    return ref,cost,search


def initial():
    ref,cost,search = check()
    edge = digest(PATH/"orthohmm_edges.txt")
    if edge!=ref["edges"]:
        raise ValueError("Final network not reached")
    stages = read(TRACE/"replay.json")
    for name in ("pre_refine.npy","seq.npy"):
        if digest(TRACE/name)!=stages["files"][name]:
            raise ValueError("Old labels changed")
    labels = pipeline.read_labels(PATH/PART,(CHECK/"gene_names.txt").read_text().splitlines())
    if not np.array_equal(labels,np.load(TRACE/"seq.npy")):
        raise ValueError("Refined groups differ")
    return dict(failed_job=109282,signal=11,wall_s=cost["wall_s"],cpu_s=cost["cpu_s"],
            peak_rss_bytes=cost["peak_rss_bytes"],oom_kills=cost["oom_kills"],
            affinity_violations=cost["affinity_violations"],genes=len(labels),hits=search["hits"],
            edges=stages["counts"]["network_edges"],groups=len(np.bincount(labels)),
            search=ref["search"],network=edge,refined=digest(PATH/PART),
            previous=stages["files"]["pre_refine.npy"],reference=ref["execution"],
            manifest=digest(ORIGINAL/"manifest.json"),cost=digest(ORIGINAL/"resources.json"),
            log=digest(ORIGINAL/"native.log"),samples=cost["samples_sha256"])


def replay(dest,parent,clock):
    with timed(clock,"verify"):
        p = REC/"results/R708-qfo/verified.json"
        if digest(p)!=parent or read(p)["script"]!=digest(__file__):
            raise ValueError("Unknown parent")
        ref,cost,search = check()
        saved = read(p)["result"]
        if saved["refined"]!=digest(PATH/PART) or digest(TRACE/"pre_refine.npy")!=saved["previous"]:
            raise ValueError("Partition drift")
        names,sp,q,t,s = load_accuracy_checkpoint(CHECK)
        if len(q)!=saved["hits"]:
            raise ValueError("Wrong hit count")
        ids = {k:i for i,k in enumerate(names)}
        folder = str(ORIGINAL/"input")
        files = app.fetch_fasta_files(folder)
        raw = app.get_sequence_lengths(folder,files)
        order = np.argsort(np.asarray([str(r["name"]) for r in raw]),kind="stable")
        lengths = raw[order]
        if names!=[str(r["name"]) for r in lengths]:
            raise ValueError("Gene inventory differs")
        store = SequenceStore.from_fasta_directory(folder,list(files))
        sequence = pipeline.read_labels(PATH/PART,names)
        previous = np.load(TRACE/"pre_refine.npy")
        metrics = read(PRIOR/"metrics.json")
        meta = metrics["metadata"]
        if not meta["family_recovery"] or not missing_taxa.engine.is_c_available():
            raise ValueError("Not production settings")
    with timed(clock,"recovery"), PipelineMetrics(str(dest/"metrics.json")) as counters:
        pipeline.recover_families(previous=previous,sequence=sequence,cluster_path=dest/PART,
               gene_names=names,gene_ids=ids,sp=sp,lengths=lengths["length"],store=store,hits=(q,t,s),
               matrix=meta["substitution_matrix"],threshold=meta["evalue_threshold"],threads=task_cpus(),
               phylogenetic=False,metrics=counters)
    data = read(dest/"metrics.json")
    expected = {k:v for k,v in metrics["counts"].items() if k.startswith("recovery_")}
    result = digest(dest/PART)
    if (len(expected)!=8 or data["counts"]!=expected or result!=digest(PRIOR/"out"/WORKING/PART)):
        raise ValueError("Recovery stage differs")
    return dict(cpus=task_cpus(),prior_job=ref["job"],before=saved["groups"],
            recovered=int(ref["orthogroups"]),final=result,parent=parent,**expected,
            **{k+"_wall":v["wall_s"] for k,v in data["stages"].items()})


def run(name,parent=None):
    faulthandler.enable()
    dest = REC/"results"/name
    dest.mkdir()
    clock = {}
    if parent is None:
        with timed(clock,"initial"):
            result = initial()
    else:
        result = replay(dest,parent,clock)
    table(dest/"checks.tsv",[result])
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=name.split("-")[1],
            script=digest(__file__),clock=clock,result=result,
            files={p.name:digest(p) for p in dest.iterdir() if p.is_file()}))


if __name__=="__main__":
    run(*sys.argv[1:])
