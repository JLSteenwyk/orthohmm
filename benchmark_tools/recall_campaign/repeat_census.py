"""R945. Where did repeated HMM hits rank in the verified QfO replay?"""
from collections import Counter
import os
import shutil
import sys

import numpy as np

from common import HERE, REC, digest, read, task_cpus, timed, write
from overlap_probe import identify
import recovery_replay as original
from report import table
from validation_register import records


def material():
    source = REC/"results/R769b-qfo"
    receipt = source/"verified.json"
    ref, = records("R771_ranking")
    counts, = records("R769b_joins")
    if (digest(receipt)!=ref["source"] or
            any(digest(source/f)!=sha for f,sha in read(receipt)["files"].items())):
        raise ValueError("Changed R769b evidence")
    original.check()
    _,sp,*hits = original.load_accuracy_checkpoint(original.CHECK)
    added = tuple(np.load(source/(k+".npy"),mmap_mode="r") for k in ("q","t","s"))
    if (identify(hits)!=counts["primary"] or identify(added)!=counts["supplement"]
            or len(sp)!=int(ref["genes"]) or counts["same"]!=ref["duplicates"]
            or len(hits[0])!=int(counts["first"]) or len(added[0])!=int(counts["second"])
            or int(counts["different"])):
        raise ValueError("Different primary or additional hits")
    return sp,tuple(hits),added,ref


def overlap(sp,hits,added,batch=1<<20):
    n = len(sp)
    x,y,w = added
    keys = x.astype(np.int64)*n+y
    queries = x.astype(np.int64)*n+sp[y]
    if len(np.unique(queries))!=len(x) or not len(x) or np.any(w<=0) or np.any(x==y):
        raise ValueError("Expected one positive candidate per representative and missing taxon")
    order = np.argsort(keys)
    selected = keys[order]
    repeated = np.zeros(len(keys),bool)
    q,t,s = hits
    for start in range(0,len(q),batch):
        sl = slice(start,start+batch)
        values = q[sl].astype(np.int64)*n+t[sl]
        at = np.searchsorted(selected,values).clip(max=len(keys)-1)
        i, = np.where(selected[at]==values)
        j = order[at[i]]
        if len(np.unique(j))!=len(j) or repeated[j].any() or not np.array_equal(w[j],s[start+i]):
            raise ValueError("Score disagreement or duplicate primary")
        repeated[j] = True
    return repeated


def ranked_classes(sp,added,repeated,h):
    # At most one supplemental hit per query/taxon. For a repeat,
    # adding that same hit cannot alter the primary ranking in its bin.
    x,y,w = added
    ix, = np.where(repeated)
    q = np.repeat(np.arange(len(sp),dtype=np.int64),np.diff(h.offsets))
    buckets = q*len(sp)+sp[h.target]
    if np.any(np.diff(buckets)<=0):
        raise ValueError("Unordered ranking")
    wanted = x[ix].astype(np.int64)*len(sp)+sp[y[ix]]
    at = np.searchsorted(buckets,wanted)
    if np.any(at>=len(buckets)) or not np.array_equal(buckets[at],wanted):
        raise ValueError("Absent ranking")
    first = h.target[at]==y[ix]
    high,second = h.score[at],h.runner_up[at]
    if (np.any(high<second) or np.any(first & (w[ix]!=high))
            or np.any(~first & (w[ix]>second))):
        raise ValueError("Impossible score hierarchy")
    classes = np.full(len(w),"novel",dtype="<U12")
    classes[ix] = np.select([first,w[ix]==high,w[ix]==second],
                            ["winner","tied","runner_up"],default="lower")
    return classes


def classify(added,classes,observations):
    x,y,w = added
    observed = {(int(r["query"]),int(r["target"])):r for r in observations}
    if len(observed)!=len(observations):
        raise ValueError("Nonunique observation")
    sig = {k for k,r in observed.items() if int(r["significant"])}
    changes = Counter()
    for i in np.flatnonzero(np.isin(x,[q for q,t in observed])):
        key = int(x[i]),int(y[i])
        if key not in observed:
            continue
        r = observed[key]
        if (key not in sig or w[i]!=float(r["reference"]) or
                int(r["conflict"])!=int(classes[i]!="novel")):
            raise ValueError("Unmatched R889b observation")
        sig.remove(key)
        changes[classes[i]] += 1
    if sig:
        raise ValueError("Absent changed hit")
    return changes


def run(label):
    if task_cpus()!=1 or shutil.disk_usage(REC).free<200*2**30:
        raise ValueError("Resources")
    dest = REC/"results"/label
    dest.mkdir()
    clock = {}
    with timed(clock,"evidence"):
        sp,hits,added,ref = material()
        before = identify((sp,*hits,*added))
    with timed(clock,"rank"):
        h = original.pipeline.leaders(sp,hits,added)
        if (identify(h)!=ref["digests"] or len(h.score)!=int(ref["ranked"]) or
                np.count_nonzero(h.score==h.runner_up)!=int(ref["ties"])):
            raise ValueError("R771 mismatch")
    with timed(clock,"census"):
        repeat = overlap(sp,hits,added)
        if repeat.sum()!=int(ref["duplicates"]):
            raise ValueError("Wrong overlap count")
        labels = ranked_classes(sp,added,repeat,h)
        moved = classify(added,labels,records("R889b_details"))
        counts, = records("R889b_counts")
        if (sum(moved.values())!=int(counts["significant"]) or
                sum(moved.values())-moved["novel"]!=int(counts["duplicate_conflict"]) or
                before!=identify((sp,*hits,*added))):
            raise ValueError("Observation or input changed")
        table(dest/"census.tsv",[dict(position=k,accepted=int(np.count_nonzero(labels==k)),
              changed_in_failed_replay=moved[k]) for k in ("winner","tied","runner_up","lower","novel")])
    write(dest/"verified.json",dict(dataset="qfo",job=os.environ["SLURM_JOB_ID"],clock=clock,
          script=digest(__file__),source=ref["source"],inputs=before,ranks=ref["digests"],
          files={"census.tsv":digest(dest/"census.tsv")}))


if __name__=="__main__":
    run(sys.argv[1])
