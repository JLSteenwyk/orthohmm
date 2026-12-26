"""R212: how dependent are the locked factorial gains on individual taxa and families?"""
import os
import sys
import numpy as np
import orthohmm.orthohmm
import leidenalg._c_leiden
from common import REC,digest,write,timed
from combinations_panel import factorial
from panel import rows
from reference import Dataset
from report import table
from screen_combine import cache
from scores import Outcome,group_stats
import sensitivity as check


def slices(r,old,new):
    for sp in np.unique(r.sp):
        if r.name!="OrthoBench" and not (np.any(r.sp[r.x]==sp) or np.any(r.sp[r.y]==sp)):
            continue
        yield dict(subset="drop_taxon",index=sp,**check.scores(check.withhold(r,old,sp),check.withhold(r,new,sp)))
    for name,keep in check.blocks(r):
        yield dict(subset=name,index="all",**check.scores(check.block_score(old,keep),check.block_score(new,keep)))
    if r.name in ("OrthoBench","SwissTrees","Three Kingdoms"):
        for k in range(len(r.families)):
            keep=np.arange(len(r.families))!=k
            yield dict(subset="drop_family",index=k,**check.scores(check.block_score(old,keep),check.block_score(new,keep)))
    if r.name=="VGNC":
        size,a,b=check.vgnc_units(r,old,new)
        if not np.array_equal(a.sum(axis=0),old.counts[0]) or not np.array_equal(b.sum(axis=0),new.counts[0]):
            raise ValueError("Unit counts disagree")
        for k in np.flatnonzero((a!=b).any(axis=1)):
            yield dict(subset="drop_changed_component",index=k,
                       **check.scores(check.flatten(r,old.counts-a[k]),check.flatten(r,new.counts-b[k])))


def audit(d,dest):
    dest.mkdir()
    clock={}
    data=[]
    with timed(clock,"input"):
        base=cache(d,"R135","phy")
        g=base["groups"]
        z=cache(d,"R211","overlay")
        variants=factorial(g,z["groups"],z["assigned"],z["links"],z["events"])
        _,new,extra=next(v for v in variants if v[0]=="M1L1T1")
        expected=[r for r in rows(REC/f"results/R211-{d.name}/scores.tsv") if r["experiment"]=="M1L1T1"]
        pairs=np.sort(np.r_[base["keys"],extra])
    with timed(clock,"sensitivity"):
        for r in d.refs:
            old=Outcome(r,pairs=base["keys"]) if r.qfo else Outcome(r,groups=g)
            current=Outcome(r,pairs=pairs) if r.qfo else Outcome(r,groups=new)
            ref,=(row for row in expected if row["endpoint"]==r.name)
            if any(current.summary[k]!=float(ref[k]) for k in check.METRICS):
                raise ValueError("Combined result changed")
            data.extend(dict(endpoint=r.name,**row) for row in slices(r,old,current))
    effects=[]
    with timed(clock,"membership"):
        # Native pair calls and the much wider set of memberships are
        # not interchangeable. Never count unasserted pairs as orthologs.
        for label,right in (("base",g),("M",z["groups"]),("L",z["assigned"]),("combined",new)):
            changed=np.bincount(g)[g]!=np.bincount(right)[right]
            effects.append(dict(method=label,changed_genes=int(changed.sum()),
                   original_groups=len(np.unique(g[changed])),parents=len(np.unique(right[changed])),
                   native=len(base["keys"])+(len(z["links"]) if label in ("L","combined") else 0)
                      +(len(z["events"]) if label=="combined" else 0),**group_stats(right,d.sp)))
    table(dest/"contributions.tsv",data)
    table(dest/"membership.tsv",effects)
    write(dest/"verified.json",dict(dataset=d.name,job=os.environ["SLURM_JOB_ID"],clock=clock,
          source=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    audit(Dataset(sys.argv[1]),REC/"results"/sys.argv[2])
