"""R218d. Verify completed whole-graph MCL partitions against sharded invocations."""
import os
import sys
import numpy as np

import flow_parts as flow
from common import REC,digest,read,write,timed
from report import table
from screen_combine import cache


def check(d,out):
    out.mkdir()
    clock={}
    base=REC/f"results/R218-{d.name}"
    original=REC/f"results/R001-{d.name}"
    output=[]
    with timed(clock,"input"):
        checks=read(original/"replay.json")["files"]
        if digest(original/"pre_refine.npy")!=checks["pre_refine.npy"]:
            raise ValueError("Wrong graph input")
        pre=np.load(original/"pre_refine.npy")
        can=d.groups("candidate")
        active=(np.bincount(can)[can]==1)&(np.bincount(pre)[pre]>1)
        current=cache(d,"R218b","parts")
        other=cache(d,"R218c","parts")
        if any(not np.array_equal(active,z["shattered"]) for z in (current,other)):
            raise ValueError("Different candidate populations")
    for code in ("G","H"):
        with timed(clock,code):
            graph=(flow.network(pre,active,original,checks) if code=="G" else
                    flow.leaders(pre,active,cache(d,"R201","prior")))
            nodes=np.unique(np.r_[graph[0],graph[1]])
            for t in flow.INFLATION:
                label=f"{code}{t:g}"
                raw=base/(label+".out")
                log=base/(label+".log")
                lines=log.read_text()
                if f"output is in {raw}" not in lines or "clusters found" not in lines:
                    raise ValueError("Incomplete first pass")
                first=flow.read_part(raw,pre,active,nodes)
                latter=(current if t==2 else other)[label]
                changed=int(np.count_nonzero(first!=latter))
                clusters=len(np.unique(first[nodes]))
                if changed or f"] {clusters} clusters found" not in lines:
                    raise ValueError("Inconsistent partition")
                output.append(dict(arm=label,original_job=107469,independent_job=107475 if t==2 else 107510,
                      nodes=len(nodes),clusters=clusters,changed=changed,sha_original=digest(raw),
                      sha_completed_log=digest(log)))
    table(out/"partitions.tsv",output)
    write(out/"verified.json",dict(dataset=d.name,clock=clock,job=os.environ["SLURM_JOB_ID"],
           code=digest(__file__),flow=digest(flow.__file__),files={p.name:digest(p) for p in out.iterdir()}))


if __name__=="__main__":
    from reference import Dataset
    if sys.argv[1]!="qfo":
        raise ValueError("The non-QfO comparisons are checked inside R218b")
    check(Dataset(sys.argv[1]),REC/"results"/sys.argv[2])
