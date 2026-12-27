"""R742-743. Check real graphs with the stock installation, NOT production timings."""
from hashlib import sha256
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

import numpy as np

from common import HERE,REC,digest,read,task_cpus,timed,write
from report import table
from singleton_check import counts
import standalone_check as src
import stock_replay as stock
from timed_results import fingerprint
from validation_register import records


WORKER = HERE/"stock_worker.py"
EXCLUDE = {"singletons","phylogeny_checkpoint_hits"}


def original(ds,mode):
    inputs,ref = src.reference(ds,mode,"recovery")
    source = ref["source"]
    if ds=="ob4":
        r, = records("R179_records",run=source)
        stamp = r["receipt"]
        root = REC/"production"/source
    else:
        r, = records("R222_ledger",experiment=source,dataset=ds,mode=mode)
        stamp = r["execution"]
        root = REC/("production" if ds=="qfo" and mode=="phy" else "confirmation")/f"{source}-{ds}-{mode}"
    proof = root/"verified.json"
    if (digest(proof)!=stamp or digest(root/"manifest.json")!=ref["manifest"]
            or fingerprint(root)!=ref["search"] or any(
                digest(root/k)!=read(proof)["files"][k] for k in ("manifest.json","metrics.json"))):
        raise ValueError("Changed source")
    src.inputs(root/"input",inputs)
    return root,ref,inputs


def stages(rows,ds):
    if [r["phase"] for r in rows]!=["initial","multipass","profile","pre_refine"]:
        raise ValueError("Missing graph")
    if ds in ("ob4","ygob"):
        return [dict(**row,comparison="between_modes") for row in rows]
    control = REC/"results"/("R001-"+ds)
    receipt = control/"replay.json"
    prior, = records("TRACE_inventory",dataset=ds,experiment="R001")
    if digest(receipt)!=prior["sha256"]:
        raise ValueError("Changed diagnostic run")
    source = read(receipt)
    for row in rows:
        phase = row["phase"]
        data = control/(phase+".npy")
        if (digest(data)!=source["files"][data.name] or
                sha256(np.load(data,allow_pickle=False)).hexdigest()!=row["membership"]
                or any(source["stages"][phase][v]!=row[v] for v in ("edges","groups"))):
            raise ValueError("Different stock partition: "+phase)
    return [dict(**row,comparison="R001_and_between_modes") for row in rows]


def counters(earlier,current,actual,phy):
    a,b = earlier["counts"],current["counts"]
    if (earlier["status"]!="complete" or current["status"]!="complete"
            or current["metadata"]["family_recovery"] is not True
            or a.keys()!=b.keys() or any(a[k]!=b[k] for k in a.keys()-EXCLUDE)
            or any(b[k]!=v for k,v in actual.items())):
        raise ValueError("Different biological counters")
    if phy and (a["phylogeny_checkpoint_hits"] or b["phylogeny_species_tree_checkpoint_hit"]
               or b["phylogeny_remapped_checkpoint_hits"] or
               b["phylogeny_checkpoint_hits"]!=b["phylogeny_reconciled_families"]):
        raise ValueError("Wrong tree reuse")
    return b


def products(out,source,ref):
    """R696's exact inventory; recover only reused gene FASTAs and MSAs from the source."""
    if ref["mode"]=="seq":
        src.validate(out,ref)
        return 0,int(ref["file_count"])
    phy = src.PHY
    work = src.WORK
    files = [src.GROUPS,src.EDGES,work/"orthohmm_edges_clustered.txt",src.CHECKPOINT/"gene_names.txt"]
    files.extend(src.CHECKPOINT/(k+".npy") for k in src.SEARCH)
    files.extend(work/k for k in ("phylogeny_candidate_merges.json","phylogeny_candidate_seeds.tsv",
                                  "phylogeny_candidate_superfamilies.txt"))
    files.extend([src.PAIRS,src.EVENTS,src.TREE,phy/"orthohmm_hierarchical_orthogroups.tsv",
                  phy/"orthohmm_pairwise_orthologs_confidence.tsv",phy/"orthohmm_root_hogs.tsv"])
    marker = phy/"species_tree_inference"
    files.extend(src.families(out,marker,trees=False))
    files.extend([marker/"species_tree_alignment.faa",marker/"species_tree.raw.nwk"])
    archive = source/"out"
    inputs = set(src.families(archive,phy,trees=False))
    if any(next((out/phy/k).glob("*.faa"),None) for k in ("candidate_fastas","alignments")):
        raise ValueError("Unexpected new alignments")
    stems = {p.stem for p in inputs}
    gene = phy/"gene_trees"
    names = {stem+"."+suffix+".nwk" for stem in stems for suffix in ("raw","rooted","reconciled")}
    if names!={p.name for p in (out/gene).glob("*.nwk")}:
        raise ValueError("Missing gene trees")
    files.extend(gene/name for name in names)
    current = len(files)
    files.extend(inputs)
    h = sha256()
    for path in sorted(files,key=lambda p:p.as_posix()):
        root = archive if path in inputs else out
        h.update(json.dumps([path.as_posix(),digest(root/path)],separators=(",",":")).encode()+b"\n")
    if (h.hexdigest()!=ref["scientific_files"] or len(files)!=int(ref["file_count"]) or
            digest(out/src.EVIDENCE)!=ref["evidence"]):
        raise ValueError("Changed scientific outputs")
    return len(stems),current


def evaluate(parent,ds,mode,cores,setup):
    path,ref,files = original(ds,mode)
    folder = parent/mode
    (folder/"out").mkdir(parents=True)
    exe,env,audit = setup
    env = dict(env,OMP_NUM_THREADS=str(cores),NUMBA_NUM_THREADS=str(cores),
               NUMBA_CACHE_DIR=str(folder/"cache"),PYTHONFAULTHANDLER="1")
    args = src.command(path/"input",folder,cores,mode,"recovery")[3:]
    args[args.index("--threads_per_worker")+1] = str(cores)
    plan = dict(source=str(path),phy=mode=="phy",stock=audit["leiden"],args=args,
                scope="postsearch_stock_cached_unrooted_only",worker=digest(WORKER))
    write(folder/"replay.json",plan)
    with (folder/"replay.log").open("xb") as log:
        subprocess.run([exe,"-B","-c",WORKER.read_text()],cwd=folder,env=env,stdout=log,
                       stderr=subprocess.STDOUT,check=True)
    src.inputs(path/"input",files)
    observed = read(folder/"observed.json")
    if (observed["stock"]!=plan["stock"] or plan["worker"]!=digest(WORKER)
            or observed["raw_tree_reads"]!=int(mode=="phy") or observed["search_reads"]!=1):
        raise ValueError("Wrong installation or worker")
    passes = stages(observed["passes"],ds)
    actual = counts(folder)
    result = counters(read(path/"metrics.json"),read(folder/"metrics.json"),actual,mode=="phy")
    trees,current = products(folder/"out",path,ref)
    if (trees!=result.get("phylogeny_checkpoint_hits",0) or
            current+2*trees!=int(ref["file_count"]) or fingerprint(folder)!=ref["search"]):
        raise ValueError("Cache boundary")
    detail = dict(mode=mode,source=ref["source"],stock=plan["stock"],scope=plan["scope"],
                  checkpoints=trees,read_from_source=2*trees,local_files=current,
                  **actual,**{k:ref[k] for k in ("scientific_files","search","edges","membership",
                                                "pairs","events","tree","evidence")})
    return detail,passes


def run(label):
    _,ds = label.split("-")
    cores = task_cpus()
    if ds not in ("ob4","ob","three","qfo","ygob") or cores not in (1,2,4):
        raise ValueError("Unexpected panel or allocation")
    if shutil.disk_usage(REC).free<220*1024**3:
        raise ValueError("Insufficient reserve")
    dest = REC/"results"/label
    dest.mkdir()
    setup = stock.environment(dest)
    results,layers,clock = [],[],{}
    for mode in ("seq","phy"):
        with timed(clock,mode):
            item,passes = evaluate(dest,ds,mode,cores,setup)
            results.append(item)
            if layers and passes!=layers:
                raise ValueError("Different order, groups or edge count between modes")
            layers = passes
        table(dest/"replay.tsv",results)
        table(dest/"layers.tsv",layers)
    write(dest/"verified.json",dict(dataset=ds,job=os.environ["SLURM_JOB_ID"],cores=cores,clock=clock,
          driver=digest(__file__),worker=digest(WORKER),stock=digest(stock.APP / "verified.json"),
          references=digest(HERE/"R696_products.tsv"),
          files={str(p.relative_to(dest)):digest(p) for p in (
              *dest.glob("*.tsv"),*dest.glob("*/*.json"),*dest.glob("*/*.log"))}))


if __name__=="__main__":
    run(sys.argv[1])
