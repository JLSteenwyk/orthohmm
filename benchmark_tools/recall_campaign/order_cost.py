"""R984. Hold the ranking code and input constant, vary only pair validation."""
from itertools import permutations
import os
import resource
import shutil
import sys
from time import perf_counter, process_time
from unittest.mock import patch

import numpy as np

from common import REC, digest, task_cpus, write
from overlap_probe import identify
import repeat_alternate as alternate
import repeat_cost as bench
from report import table


def stable(n, query, target, score):
    key = query.astype(np.int64)
    key *= n
    key += target
    order = np.argsort(key, kind="stable")
    pairs = key[order]
    repeats = np.flatnonzero(pairs[:-1] == pairs[1:])
    if np.any(score[order[repeats]] != score[order[repeats + 1]]):
        raise ValueError("Inconsistent score for repeated HMM hit")


def packed(n, query, target, score):
    key = query.astype(np.int64)
    key *= n
    key += target
    if n <= 2**20 and len(key) <= 2**23:
        # 40 bits for a directed pair and 23 for the original row.
        key <<= 23
        key |= np.arange(len(key), dtype=np.int64)
        key.sort()
        same = np.flatnonzero((key[:-1] ^ key[1:]) < 2**23)
        left = key[same] & (2**23 - 1)
        right = key[same + 1] & (2**23 - 1)
    else:
        order = np.argsort(key)
        pairs = key[order]
        same = np.flatnonzero(pairs[:-1] == pairs[1:])
        left, right = order[same], order[same + 1]
    if np.any(score[left] != score[right]):
        raise ValueError("Inconsistent score for repeated HMM hit")


def verify(check):
    for n in (2,2**20,2**20+1,2**21):
        q = np.array([n-1,0,n-1,n-1],np.int32)
        t = np.array([0,n-1,0,n-2],np.int32)
        s = np.array([7.,8.,7.,7. if n==2 else 8.])
        check(n,q,t,s)
        s[2] = np.nextafter(7.,0.)
        try:
            check(n,q,t,s)
        except ValueError as exc:
            if str(exc)!="Inconsistent score for repeated HMM hit":
                raise
        else:
            raise ValueError("Missed repeat")


def run(label):
    if task_cpus()!=1 or shutil.disk_usage(REC).free<200*2**30:
        raise ValueError("Resource budget")
    out = REC/"results"/label
    out.mkdir()
    with patch.object(bench,"CANDIDATE",alternate.CANDIDATE):
        module = bench.modules()["new"]
    compact = sys.modules[module.__package__+".compact_recovery"]
    proposal = dict(pair=compact._check_scores,stable=stable,packed=packed)
    sp,hits,extra,truth = bench.compact()
    before = identify((sp,*hits,*extra))

    def execute(name):
        with patch.object(compact,"_check_scores",proposal[name]):
            t,c = perf_counter(),process_time()
            leaders = module.leaders(sp,hits,extra)
            w,u = perf_counter()-t,process_time()-c
        rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        if (identify(leaders)!=truth["digests"] or identify((sp,*hits,*extra))!=before
                or len(leaders.target)!=int(truth["ranked"])):
            raise ValueError("Incorrect ranked result")
        return dict(wall_s=w,cpu_s=u,cumulative_process_kib=rss,inputs=before,
                    ranks=truth["digests"],ranked=truth["ranked"])

    for name,check in proposal.items():
        verify(check)
        execute(name)
    records = []
    for i,order in enumerate(permutations(proposal),1):
        for j,name in enumerate(order,1):
            records.append(dict(block=i,position=j,method=name,**execute(name)))
    table(out/"runs.tsv",records)
    write(out/"verified.json",dict(dataset="all",job=os.environ["SLURM_JOB_ID"],
          script=digest(__file__),candidate=alternate.CANDIDATE,template=digest(bench.__file__),
          adapter=digest(alternate.__file__),files={"runs.tsv":digest(out/"runs.tsv")}))


if __name__=="__main__":
    run(sys.argv[1])
