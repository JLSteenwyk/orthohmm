"""R347. Full real and within-protein composition control HMM matrices on exposed cases."""
import os
import sys

import numpy as np
import marker_profiles as prior
from common import REC,WORKING,digest,task_cpus,timed,write
from marker_null import shuffled
from panel import rows
from partial_review import source
from report import table
from rescue_search import en
from stress_cli import validate

PARENT = REC/"results/R342-exposed"
DRIFT = 73262893
BATCH = 2**18
SHARDS = 4


def all_scores(profiles,target,threads,block=BATCH):
    n = target.num_sequences
    if not en.is_c_available() or n<1 or n>12000 or len(profiles[-1])!=n:
        raise ValueError("Wrong matrix or CPU backend")
    result = np.empty(n*n,dtype=np.int32)
    for first in range(0,len(result),block):
        index = np.arange(first,min(first+block,len(result)),dtype=np.int32)
        pairs = np.column_stack(np.divmod(index,n))
        result[first:first+len(pairs)] = en.batch_viterbi_multipair_c(
            *profiles,target.flat_sequences,target.offsets,target.lengths,pairs,64,n_threads=threads)
    if np.any(result<0) or result.max()>np.iinfo(np.int16).max:
        raise ValueError("Refuse to compress unsafe score")
    return result.reshape(n,n).astype(np.int16)


def checkpoint_scores(raw,x,y,lengths):
    denom = np.sqrt(lengths[x].astype(np.float64)*lengths[y].astype(np.float64))
    return raw[x,y].astype(np.float64)/np.where(denom==0,1.,denom)


def one(row,dest,clock,threads):
    key = row["case"]
    with timed(clock,key+"_prepare"):
        root,status = prior.parent.parent.locate(row["stage"],key)
        work = root/"out"/WORKING
        if (status["status"]=="complete" or digest(work/"phylogeny_candidate_superfamilies.txt")!=row["source"]
            or row["advance"]!="False"):
            raise ValueError("Ineligible case")
        names,sp,x,y,s = prior.parent.parent.load_accuracy_checkpoint(work/"high_sensitivity_checkpoint")
        sp = np.asarray(sp,np.int32)
        target = prior.data(names,root)
        # Seed depends only on a fixed replicate and matrix dimensions.
        null = shuffled(target,np.random.default_rng([DRIFT,len(names),len(np.unique(sp))]))
        if not np.array_equal(target.lengths,null.lengths) or not np.array_equal(
            np.bincount(target.flat_sequences,minlength=256),np.bincount(null.flat_sequences,minlength=256)):
            raise ValueError("Composition drift")
        profiles = en.build_profiles_batch(target,en.get_matrix("BLOSUM62"),en.get_background_freqs("BLOSUM62"))
    with timed(clock,key+"_full"):
        observed = all_scores(profiles,target,threads)
        if not np.array_equal(checkpoint_scores(observed,x,y,target.lengths),s) or np.any(observed.diagonal()<=0):
            raise ValueError("Frozen directional HMM mismatch")
    with timed(clock,key+"_null"):
        control = all_scores(profiles,null,threads)
    with timed(clock,key+"_save"):
        path = dest/(key+".npz")
        np.savez_compressed(path,observed=observed,control=control,sp=sp,lengths=target.lengths,
              x=np.asarray(x,np.int32),y=np.asarray(y,np.int32))
    return dict(**{k:row[k] for k in ("case","stage","seed","condition","taxa","source")},
        proteins=len(sp),scores=observed.size,overlap=len(s),observed_max=int(observed.max()),
        null_max=int(control.max()),sha256=digest(path),bytes=path.stat().st_size)


def run(dest,shard):
    validate()
    if not 0<=shard<SHARDS or source(PARENT)["method"]!=digest(prior.parent.__file__):
        raise ValueError("Changed admissions")
    dest.mkdir()
    cpu = task_cpus()
    records = list(rows(PARENT/"coverage.tsv"))
    if len(records)!=23:
        raise ValueError("Changed panel")
    clock = {}
    data = [one(r,dest,clock,cpu) for r in records[shard::SHARDS]]
    table(dest/"inventory.tsv",data)
    write(dest/"verified.json",dict(dataset=f"p{shard}",job=os.environ["SLURM_JOB_ID"],clock=clock,
       code=digest(__file__),engine=digest(en.__file__),parent=digest(PARENT/"verified.json"),
       files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1],int(sys.argv[2]))
