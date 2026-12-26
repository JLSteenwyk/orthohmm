"""R189. Project lineage checks onto the disjoint R186 Phy trial pairs."""
import os
import sys
import time
import numpy as np
import lineage_bridge as model

from candidate import extra_pairs
from common import REC, read, digest, timed, write
from family_space import compact
from panel import rows
from reference import Dataset
from scope import composition
from screen_combine import cache
from screen_graft import mapping
from screen_islands import controls
from screen_outgroup import score


def variants(d,selected,features,lca,sizes,masks):
    g=selected["groups"]
    for base in model.BASES:
        details=model.describe(base,g,d.sp,lca,selected["keys"],features,sizes,masks)
        for label,take in model.policies(details).items():
            t,c=time.monotonic(),time.process_time()
            membership,changed,n=model.projection(g,details,take)
            extra=extra_pairs(len(g),g,membership,d.sp,np.flatnonzero(changed))
            if n!=len(extra):
                raise ValueError("Unverified projection")
            yield base+":"+label,membership,np.sort(extra),int(take.sum()),dict(
                        wall_s=time.monotonic()-t,cpu_s=time.process_time()-c)


def check(original,current):
    ref={}
    for r in original:
        if r["mode"]=="phy" and r["experiment"] in model.BASES:
            ref[r["experiment"],r["endpoint"]]=r
    if not ref:
        raise ValueError("Missing base proposals")
    for r in current:
        tag,policy=r["experiment"].split(":")
        if policy=="original":
            previous=ref.pop((tag,r["endpoint"]))
            for k in ("tp","fp","fn","precision","recall","f1","groups","joins","extra_pairs","native"):
                if r[k]!=previous[k]:
                    raise ValueError("Changed R186 projection: "+k)
    if ref:
        raise ValueError("Missing endpoint")


def screen(dataset,dest):
    dest.mkdir()
    clock={}
    with timed(clock,"inputs"):
        d=Dataset(dataset)
        selected=cache(d,"R135","phy")
        selected["groups"]=compact(selected["groups"])
        lca=mapping(d)
        sizes,_,_,masks=composition(selected["groups"],d.sp)
        features=cache(d,"R186","phy")
        old=controls(d)[-1]["phy"]
    with timed(clock,"lineage"):
        score(d,dest,selected,old,variants(d,selected,features,lca,sizes,masks))
    parent=REC/f"results/R186-{dataset}"
    if read(parent/"verified.json")["files"]["scores.tsv"]!=digest(parent/"scores.tsv"):
        raise ValueError("Changed R186 record")
    check(rows(parent/"scores.tsv"),rows(dest/"scores.tsv"))
    write(dest/"verified.json",dict(dataset=dataset,job=os.environ["SLURM_JOB_ID"],clock=clock,
          code=digest(__file__),method=digest(model.__file__),files={"scores.tsv":digest(dest/"scores.tsv")}))


if __name__=="__main__":
    screen(sys.argv[1],REC/"results"/sys.argv[2])
