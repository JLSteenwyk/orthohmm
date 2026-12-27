"""R641. Check inclusion hierarchy and capacity of dropout-stable assertions."""
import os
import sys

import numpy as np
import robust_clades as b
from common import REC,digest,read,timed,write
from panel import rows
from report import table

m,c,ti = b.m,b.c,b.ti
prior = c.t.s.prior


def sources(d):
    folder,proof = prior("R640",d.name)
    header = read(folder/"verified.json")
    stamp,ix,lca,old,good,data = m.inputs(d)
    if digest(b.__file__)!=header["code"] or header["source"]!=stamp:
        raise ValueError("Changed robustness analysis")
    counts = {(r["layer"],r["level"]):r for r in rows(folder/"census.tsv")}
    return ix,lca,old,good,data,counts,proof


def permissions(before,current):
    if np.any(current & ~before):
        raise ValueError("Robustness added a contact")
    return int((current&before).sum())


def run(ds,dest):
    ti.validate()
    dest.mkdir()
    clock,capacity = {},[]
    with timed(clock,"inputs"):
        d = c.f.cl.Input(ds)
        ix,lca,old,good,data,census,proof = sources(d)
        folder,receipt = prior("R636",ds)
        full = {(r["rule"],r["endpoint"]):r for r in rows(folder/"capacity.tsv") if r["scope"]=="all"}
        g = ti.compact(old["groups"])
        panel = c.t.s.judge(d,g,old)
        nt = int(d.sp.max())+1
    for source in c.NAMES[1:]:
        compare = {}
        for level in ("original",*b.LEVELS):
            with timed(clock,source+"_"+level):
                if level=="original":
                    labels = data[source]
                else:
                    labels = ti.cache(d,"R640",source+"_"+level)["labels"]
                block,size,extra,limited = m.summarize(ix,labels,g,good,nt)
                if level!="original":
                    ref = census[source,level]
                    if (int(ref["calls"])!=extra.sum() or int(ref["limited"])!=extra[limited].sum()):
                        raise ValueError("Changed costs")
                for r,before in panel:
                    hit = m.lookup(r,ix,labels,lca,block)
                    if level=="original":
                        current = full[source,r.name]
                        ideal = ti.ceiling(r,before,hit)
                        if int(current["calls"])!=extra.sum() or float(current["max_gain"])!=ideal["max_gain"]:
                            raise ValueError("Changed R636")
                    else:
                        permissions(compare[r.name],hit)
                        for scope,mask in (("all",size>0),("limited",limited)):
                            ideal = ti.ceiling(r,before,hit&mask[block[r.x]])
                            active = mask & (extra>0)
                            capacity.append(dict(source=source,level=level,scope=scope,
                                   endpoint=r.name,calls=int(extra[active].sum()),blocks=int(active.sum()),
                                   largest=int(size[active].max(initial=0)),**ideal))
                    compare[r.name] = hit
    table(dest/"capacity.tsv",capacity)
    ti.validate()
    write(dest/"verified.json",dict(dataset=ds,job=os.environ["SLURM_JOB_ID"],
        source=proof,prior=receipt,clock=clock,code=digest(__file__),
        files={"capacity.tsv":digest(dest/"capacity.tsv")}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
