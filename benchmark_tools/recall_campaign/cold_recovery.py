"""R322. Stage-level small-input diagnostics, not whole-panel runtime estimates."""
import hashlib
import os
import sys
import time
from collections import defaultdict
from contextlib import ExitStack
from pathlib import Path
from unittest.mock import patch

import numpy as np
from orthohmm import family_recovery as recovery
from orthohmm.accuracy import load_accuracy_checkpoint
from orthohmm.recovery_pipeline import read_labels
from orthohmm.search import missing_taxa as mt
from orthohmm.search.sequences import SequenceStore
from common import REC,WORKING,digest,read,write,timed,task_cpus
from stress_cli import validate
from report import table


def ready():
    roots = [REC/f"production/R179A0{i}-ob4-seq" for i in (1,2)]
    for folder in roots:
        meta = read(folder/"verified.json")
        if any(digest(folder/f)!=sha for f,sha in meta["files"].items()):
            raise ValueError("Changed timing receipt")
    prior,trial = roots
    work = prior/"out"/WORKING
    chk = work/"high_sensitivity_checkpoint"
    for f in ("gene_names.txt","gene_to_species.npy","hit_queries.npy","hit_targets.npy","hit_scores.npy"):
        if digest(chk/f)!=digest(trial/"out"/WORKING/chk.name/f):
            raise ValueError("Changed search evidence")
    names,sp,*_ = load_accuracy_checkpoint(chk)
    sp = np.asarray(sp,np.int32)
    seq = read_labels(work/"orthohmm_edges_clustered.txt",names)
    ids = {k:i for i,k in enumerate(names)}
    folder = prior/"input"
    store = SequenceStore.from_fasta_directory(folder,sorted(f.name for f in folder.iterdir()))
    lengths = np.zeros(len(ids),np.int32)
    for _,name,ln in store.get_gene_lengths():
        lengths[ids[name]] = ln
    if min(lengths)<=0 or len(np.unique(sp))!=4 or len(ids)!=len(names):
        raise ValueError("Invalid proteomes")
    return (seq,sp,lengths,ids,store),read(trial/"metrics.json")["counts"]


def fingerprint(values):
    stream = hashlib.sha256()
    for value in values:
        a = np.ascontiguousarray(value)
        stream.update(str((a.dtype,a.shape)).encode())
        stream.update(memoryview(a).cast("B"))
    return stream.hexdigest()


def probe(inputs,reference,cpu):
    seq,sp,lengths,ids,store = inputs
    traces,indices = [],[]
    def measured(fn,label):
        def run(*args,**kwargs):
            w,c = time.monotonic(),time.process_time()
            data = fn(*args,**kwargs)
            traces.append((label,time.monotonic()-w,time.process_time()-c))
            if label=="coherent_targets":
                indices.append(data)
            return data
        return run

    with ExitStack() as stack:
        for obj,name in ((mt,"_database"),(mt.secondary,"_gather"),
                 (mt.prefilter,"_remap_flat"),(mt.secondary,"_limited_index"),
                 (mt.secondary,"coherent_targets"),(mt.engine,"multiple_database_evalues"),
                 (mt,"_score")):
            stack.enter_context(patch.object(obj,name,measured(getattr(obj,name),name)))
        w,c = time.monotonic(),time.process_time()
        reps,masks = measured(recovery.representatives,"representatives")(seq,sp,lengths)
        (x,y,s),count = mt.search(store,ids,sp,reps,masks,"BLOSUM62",1e-4,cpu)
        traces.append(("total",time.monotonic()-w,time.process_time()-c))
    if (len(reps)!=reference["recovery_representatives"] or count!=reference["recovery_candidates"]
          or len(x)!=reference["recovery_significant_hits"] or len(indices)!=4):
        raise ValueError("Not the matched recovery workload")
    return traces,fingerprint([reps,masks,*indices,x,y,s])


def profile(inputs,control,cpu,tag):
    rows = []
    for cycle in range(3):
        record,sha = probe(inputs,control,cpu)
        if not cycle:
            first = sha
        if sha!=first:
            raise ValueError("Changed candidates or score")
        seen = defaultdict(int)
        for label,wall,core in record:
            rows.append(dict(arm=tag,cycle=cycle,stage=label,occurrence=seen[label],
                             wall_s=wall,cpu_s=core,cpus=cpu,signature=sha))
            seen[label]+=1
    return rows


def run(dataset,dest):
    validate()
    cache = Path(os.environ["NUMBA_CACHE_DIR"])
    if list(cache.rglob("*.nbc")):
        raise ValueError("JIT cache not fresh")
    dest.mkdir()
    clock = {}
    with timed(clock,"read"):
        inputs,counts = ready()
    with timed(clock,"probe"):
        data = profile(inputs,counts,task_cpus(),"R138")
    table(dest/"stages.tsv",data)
    write(dest/"verified.json",dict(dataset=dataset,job=os.environ["SLURM_JOB_ID"],clock=clock,
        driver=digest(__file__),code=digest(mt.__file__),files={"stages.tsv":digest(dest/"stages.tsv")}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
