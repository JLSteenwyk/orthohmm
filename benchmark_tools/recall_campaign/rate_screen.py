"""R495. Relative loss rather than topology for disjoint native links."""
import os
import sys
from unittest.mock import patch

import numpy as np
import guide_screen as reference
import rate_pairs as method
from common import HERE,REC,digest,read,timed,write
from panel import rows
from partial_review import source
from report import table
from screen_combine import cache
from screen_islands import controls

BASES=reference.BASES
COUNT=7+19*len(BASES)


def load(d):
    row,=(r for r in rows(HERE/"R494_jobs.tsv") if r["dataset"]==d.name)
    proof=source(REC/f"results/R494-{d.name}",row["sha256"])
    if proof["code"]!=digest(method.__file__) or proof["kernel"]!=digest(method.probe.__file__):
        raise ValueError("Unverified relative rates")
    z=cache(d,"R494","details")
    data={tag:{k[len(tag)+1:]:x for k,x in z.items() if k.startswith(tag+"_")}
            for tag in ("retained",*BASES)}
    if sum(map(len,data.values()))!=len(z):
        raise ValueError("Unexpected label")
    return data,row["sha256"]


def vetoes(z):
    for channel in ("fast","shrink"):
        v=z["excess_"+channel]
        for limit in (1.25,1.5,2.):
            yield f"{channel}_{limit:g}",v>limit,v<=limit


def variants(data):
    empty=np.empty(0,np.int64)
    z=data["retained"]
    yield "retained:original",None,None,empty
    stop={}
    for label,mask,_ in vetoes(z):
        stop[label]=np.unique(z["parent"][mask])
        yield "retained:"+label,None,None,stop[label]
    for name in BASES:
        item=data[name]
        yield name+":original",item,np.ones(len(item["a"]),bool),empty
        for tag,drop,affirm in vetoes(item):
            yield name+":new_"+tag,item,~drop,empty
            yield name+":affirm_"+tag,item,affirm,empty
            yield name+":both_"+tag,item,~drop,stop[tag]


def components(name):
    base,kind=name.split(":")
    if kind.startswith("both_"):
        rule=kind[len("both_"):]
        return ["retained:"+rule,base+":new_"+rule]
    return []


def run(name,dest):
    method.probe.validate()
    dest.mkdir()
    clock={}
    with timed(clock,"input"):
        d=reference.Dataset(name)
        data,stamp=load(d)
        arm=cache(d,"R135","phy")
        _,_,_,prior,before=controls(d)
    with timed(clock,"effects"):
        # Reuse the vetted projection and independent materialization checks.
        with patch.object(reference,"variants",variants):
            results=list(reference.trial(d,arm,prior,before["phy"],data))
        if len(results)!=COUNT*len(d.refs):
            raise ValueError("Incomplete decisions")
        original=REC/f"results/R186-{name}"
        if digest(original/"scores.tsv")!=read(original/"verified.json")["files"]["scores.tsv"]:
            raise ValueError("Old projections changed")
        table(dest/"scores.tsv",results)
        reference.check(rows(original/"scores.tsv"),[r for r in rows(dest/"scores.tsv")
                if not r["experiment"].startswith("retained:")])
    write(dest/"verified.json",dict(dataset=name,job=os.environ["SLURM_JOB_ID"],clock=clock,
          source=stamp,code=digest(__file__),projection=digest(reference.__file__),
          files={"scores.tsv":digest(dest/"scores.tsv")}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
