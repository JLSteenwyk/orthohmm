"""R771. Rebuild the full ranked hit index with NumPy, no production grouping code."""
import faulthandler
import os
import sys

import numpy as np
from numba import config

from common import REC,digest,read,task_cpus,timed,write
from report import table
from overlap_probe import identify
import recovery_replay as rr
from orthohmm.recovery_evidence import leaders


def distinct(value):
    if not len(value):
        return np.empty(0,np.int64)
    return np.r_[0,np.flatnonzero(value[1:]!=value[:-1])+1]


def rank_slice(n,sp,q,t,s):
    valid = (q!=t)&(s>0)
    q,t,s = q[valid],t[valid],s[valid]
    key = q.astype(np.int64)*n+t
    repeated = np.argsort(key,kind="stable")
    dup = key[repeated[:-1]]==key[repeated[1:]]
    if not np.array_equal(s[repeated[:-1][dup]],s[repeated[1:][dup]]):
        raise ValueError("Disagreement between repeated scores")
    first = np.ones(len(key),bool)
    first[repeated[1:][dup]] = False
    q,t,s = q[first],t[first],s[first]
    bucket = q.astype(np.int64)*n+sp[t]
    # lexsort is stable. With equal scores first observation wins.
    order = np.lexsort((-s,bucket))
    boundaries = distinct(bucket[order])
    best = order[boundaries]
    runner = np.zeros(len(best),np.float64)
    at = np.diff(np.r_[boundaries,len(order)])>1
    runner[at] = s[order[boundaries[at]+1]]
    return q[best],t[best],s[best],runner,int(dup.sum())


def verify(sp,hits,added,ranks,step=16384):
    n = len(sp)
    if len(ranks.offsets)!=n+1 or ranks.offsets[0]!=0:
        raise ValueError("Wrong query count")
    both = [np.concatenate((a,b)) for a,b in zip(hits,added,strict=True)]
    order = np.argsort(both[0],kind="stable")
    ranges = np.searchsorted(both[0][order],np.arange(0,n+step,step))
    ties = repeated = entries = 0
    for start,(low,high) in enumerate(zip(ranges[:-1],ranges[1:])):
        first = start*step
        end = min(n,first+step)
        ix = order[low:high]
        q,t,s,runner,duplicates = rank_slice(n,sp,*(x[ix] for x in both))
        offset = np.searchsorted(q,np.arange(first,end+1))
        sl = slice(entries,entries+len(t))
        if (not np.array_equal(ranks.offsets[first:end+1],entries+offset)
                or not np.array_equal(ranks.target[sl],t)
                or not np.array_equal(ranks.score[sl],s)
                or not np.array_equal(ranks.runner_up[sl],runner)):
            raise ValueError("Incorrect ranking in block starting at "+str(first))
        entries += len(t)
        ties += int(np.count_nonzero(s==runner))
        repeated += duplicates
    if any(len(x)!=entries for x in ranks[1:]):
        raise ValueError("Inconsistent number of rows")
    return dict(genes=n,ranked=entries,ties=ties,duplicates=repeated,digests=identify(ranks))


def run(label,parent):
    faulthandler.enable()
    dest = REC/"results"/label
    dest.mkdir()
    clock = {}
    if config.BOUNDSCHECK!=1 or task_cpus()!=1:
        raise ValueError("Enable bounds checks and allocate one core")
    with timed(clock,"inputs"):
        prev = REC/"results"/parent
        stamp = prev/"verified.json"
        if any(digest(prev/k)!=v for k,v in read(stamp)["files"].items()):
            raise ValueError("Unverified readback")
        rr.check()
        _,sp,*hits = rr.load_accuracy_checkpoint(rr.CHECK)
        extra = tuple(np.load(prev/(k+".npy"),allow_pickle=False) for k in ("q","t","s"))
        src = read(prev/"overlap.json")
        if (identify(extra)!=src["supplement"] or identify(hits)!=src["primary"] or src["different"]):
            raise ValueError("Mismatched overlap")
    with timed(clock,"readonly"):
        result = leaders(sp,hits,extra)
    with timed(clock,"oracle"):
        metrics = verify(sp,hits,extra,result)
        if metrics["duplicates"]!=src["same"]:
            raise ValueError("Unexplained duplicate")
    with timed(clock,"writable"):
        copies = [np.array(a,copy=True) for a in hits]
        writable = leaders(np.array(sp,copy=True),copies,extra)
        if (identify(writable)!=metrics["digests"] or identify(copies)!=src["primary"]
              or identify(extra)!=src["supplement"]):
            raise ValueError("Different in-memory result")
    table(dest/"ranking.tsv",[dict(**metrics,source=digest(stamp),bounds=1)])
    write(dest/"verified.json",dict(dataset=label.split("-")[1],job=os.environ["SLURM_JOB_ID"],
          script=digest(__file__),clock=clock,files={"ranking.tsv":digest(dest/"ranking.tsv")}))


if __name__=="__main__":
    run(*sys.argv[1:])
