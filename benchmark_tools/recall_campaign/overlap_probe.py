"""R768+. Log overlap before the actual production ranking, with no score changes.

These instrumented replays cannot supply end-to-end timings or primary evidence.
"""
import faulthandler
from hashlib import sha256
import os
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np

from common import HERE,REC,WORKING,digest,read,timed,task_cpus,write
from report import table
import recovery_replay as rr
import retry_readback as retry
from standalone_check import command
from stock_worker import SavedHits


def identify(arrays):
    return ":".join(sha256(a).hexdigest() for a in arrays)


def compare(n, primary, added, block=2**20):
    """Independent join on ordered (query,target), not on the best hit alone."""
    q,t,s = primary
    a,b,z = added
    keys = a.astype(np.int64)*n+b
    idx = np.argsort(keys)
    keys = keys[idx]
    if np.any(np.diff(keys)==0):
        raise ValueError("Repeated supplemental pair")
    equal = different = 0
    details = []
    if len(idx):
        for start in range(0,len(q),block):
            sl = slice(start,start+block)
            pair = q[sl].astype(np.int64)*n+t[sl]
            loc = np.searchsorted(keys,pair).clip(max=len(keys)-1)
            matched, = np.where(keys[loc]==pair)
            earlier = matched+start
            later = idx[loc[matched]]
            bad, = np.where(s[earlier]!=z[later])
            different += len(bad)
            equal += len(later)-len(bad)
            for j in bad[:16-len(details)]:
                i,k = earlier[j],later[j]
                details.append([int(q[i]),int(t[i]),s[i].item(),z[k].item()])
    return dict(first=len(q),second=len(a),same=equal,different=different,
                conflicts=details,primary=identify(primary),supplement=identify(added))


def audit(dest, reference):
    original = rr.pipeline.leaders

    def observed(sp,hits,extra):
        print("Observe primary and additional hits",flush=True)
        for k,a in zip(("q","t","s"),extra):
            np.save(dest/(k+".npy"),a,allow_pickle=False)
        data = compare(len(sp),hits,extra)
        data["memory_matches_primary"] = data["primary"]==reference
        write(dest/"overlap.json",data)
        print(data,flush=True)
        # The original guard still runs even if the independent comparison fails.
        result = original(sp,hits,extra)
        if data["different"] or not data["memory_matches_primary"]:
            raise ValueError("Independent score mismatch")
        print("Ranking complete",flush=True)
        return result
    return observed


def downstream(dest,threads):
    from orthohmm.search import engine
    session = SavedHits(retry.ROOT)
    reference = identify(session.hits)
    session.hits = tuple(np.array(a,copy=True) for a in session.hits)
    session.scores = session.hits[-1]
    args = command(retry.ROOT/"input",dest,threads,"seq","recovery")[3:]
    with patch.object(engine,"execute_builtin_search",session.load), \
         patch.object(rr.app,"_collect_search_hit_arrays",session.collect), \
         patch.object(rr.pipeline,"leaders",audit(dest,reference)), \
         patch.object(sys,"argv",["orthohmm",*args]):
        try:
            rr.app.main()
        except SystemExit as e:
            if e.code not in (0,None):
                raise
    if session.calls!=1 or session.collections!=1:
        raise ValueError("Unexpected checkpoint usage")
    return dest/"out"/WORKING/rr.PART


def component(dest,parent):
    expected = identify(rr.load_accuracy_checkpoint(retry.CHECK)[2:])
    originals = rr.load_accuracy_checkpoint

    def in_memory(*args):
        names,sp,*hits = originals(*args)
        return (names,sp,*(np.array(a,copy=True) for a in hits))

    with patch.object(rr,"load_accuracy_checkpoint",in_memory), \
         patch.object(rr.pipeline,"leaders",audit(dest,expected)):
        rr.replay(dest,parent,{})
    return dest/rr.PART


def run(label,mode):
    faulthandler.enable()
    dest = REC/"results"/label
    dest.mkdir()
    os.chdir(dest)
    clock = {}
    with timed(clock,"verify"):
        parent = REC/"results/R767-qfo/verified.json"
        source = read(parent)
        if (source["script"]!=digest(retry.__file__) or retry.check()!=source["result"]
                or mode not in ("component","downstream")):
            raise ValueError("Unexpected source")
    with timed(clock,mode):
        final = (downstream(dest,task_cpus()) if mode=="downstream"
                 else component(dest,source["result"]["source"]))
    observed = read(dest/"overlap.json")
    counters = read(dest/"metrics.json")["counts"]
    previous = read(rr.PRIOR/"metrics.json")["counts"]
    if (digest(final)!=digest(rr.PRIOR/"out"/WORKING/rr.PART) or
            any(counters.get(k)!=v for k,v in previous.items() if k.startswith("recovery_")) or
            not observed["same"] or observed["different"] or not observed["memory_matches_primary"]):
        raise ValueError("Different result")
    table(dest/"joins.tsv",[dict(scope=mode,threads=task_cpus(),final=digest(final),**observed)])
    write(dest/"verified.json",dict(dataset=label.split("-")[1],job=os.environ["SLURM_JOB_ID"],
          script=digest(__file__),clock=clock,source=digest(parent),
          files={p.name:digest(p) for p in dest.iterdir() if p.is_file()}))


if __name__=="__main__":
    run(*sys.argv[1:])
