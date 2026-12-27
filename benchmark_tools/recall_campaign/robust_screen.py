"""R642. Directly close and score each feasible set of robust decisions."""
from collections import defaultdict
from itertools import product
import os
import sys
from time import process_time,monotonic

import numpy as np
from common import HERE,REC,digest,read,timed,write
import meet_projection as p
from panel import ENDPOINTS,rows
from report import table
import robust_capacity as r

m,c,ti = r.m,r.c,r.ti


def opportunities(sheet):
    grouped = defaultdict(dict)
    for z in sheet:
        key = z["source"],z["level"],z["scope"]
        entries = grouped[key]
        if (z["endpoint"] in entries or not 0<=float(z["max_gain"])<=1
                or not 0<=int(z["available"]) or int(z["calls"])<0):
            raise ValueError("Invalid opportunity")
        entries[z["endpoint"]] = z
    if (set(grouped)!=set(product(c.NAMES[1:],r.b.LEVELS,("all","limited"))) or
            any(set(k)!=set(ENDPOINTS) for k in grouped.values())):
        raise ValueError("Eligibility is missing a point")
    return {k:v for k,v in grouped.items() if max(int(z["calls"]) for z in v.values())<=p.LIMIT
            and sum(float(z["max_gain"]) for z in v.values())/len(ENDPOINTS)>=.002}


def trial(key,expected,d,g,block,extra,use,add,panel,n):
    veto = p.guards(g,block,d.sp,d.can,add,use)
    at = block[add//d.n]
    for arm,mask in veto.items():
        start,cpu = monotonic(),process_time()
        new = p.installed(g,block,mask)
        native = add[mask[at]]
        joins = int(g.max()+1-len(np.unique(new)))
        costs = dict(joins=joins,components=int(mask.sum()),
                     project_s=monotonic()-start,project_cpu_s=process_time()-cpu)
        if (np.any(new[native//d.n]!=new[native%d.n])
                or extra[mask].sum()!=len(native)):
            raise ValueError("Inconsistent native product")
        for row in p.assess(key+"."+arm,new,native,costs,d,panel,n):
            check = expected[row["endpoint"]]
            if arm=="open" and (len(native)!=int(check["calls"]) or
                                row["vs_selected_added_tp"]!=int(check["available"])):
                raise ValueError("Changed availability")
            yield row


def run(ds,dest):
    ti.validate()
    dest.mkdir()
    clock,result = {},[]
    with timed(clock,"inputs"):
        d = c.f.cl.Input(ds)
        ix,lca,old,good,_,_,proof = r.sources(d)
        _,receipt = r.prior("R641",ds)
        cfg = read(REC/f"results/R641-{ds}/verified.json")
        if cfg["source"]!=proof or cfg["code"]!=digest(r.__file__):
            raise ValueError("Unverified opportunity")
        registry = HERE/"R641_capacity.tsv"
        selected = opportunities(rows(registry))
        if not selected:
            raise ValueError("Insufficient opportunity")
        g = ti.compact(old["groups"])
        panel = p.controls(d,g,old)
        nt = int(d.sp.max())+1
    for item,expected in selected.items():
        source,level,scope = item
        key = ".".join(item)
        with timed(clock,key):
            labels = ti.cache(d,"R640",source+"_"+level)["labels"]
            block,size,extra,limit = m.summarize(ix,labels,g,good,nt)
            use = (extra>0)&((scope=="all")|limit)
            add = p.validate(ix,labels,block,d.sp,lca,g,good,extra,use)
            result.extend(trial(key,expected,d,g,block,extra,use,add,panel,len(old["keys"])))
    if len(result)!=len(selected)*len(panel)*5:
        raise ValueError("Incomplete comparisons")
    table(dest/"scores.tsv",result)
    ti.validate()
    write(dest/"verified.json",dict(dataset=ds,job=os.environ["SLURM_JOB_ID"],
        receipt=receipt,reach=digest(registry),clock=clock,code=digest(__file__),
        files={"scores.tsv":digest(dest/"scores.tsv")}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
