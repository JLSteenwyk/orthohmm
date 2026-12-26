"""R236. Test third-taxon witnesses on intact-source trees without adding inferred closure."""
import sys
import os
import time

import numpy as np

from flow_compatibility import merge
from common import REC,write,digest,timed
from reference import Dataset
from screen_combine import cache
from screen_islands import controls
from screen_outgroup import score
from stress_cli import validate


def filters(g,keys,count):
    direct,same,external,reciprocal,triangle,different,counter,oriented,outside=count.T
    mutual=direct==2
    clean=counter==0
    corroborated=(same>different)&(same>=2)
    a,b=g[keys//len(g)],g[keys%len(g)]
    codes=np.minimum(a,b).astype(np.int64)*len(g)+np.maximum(a,b)
    _,ix=np.unique(codes,return_inverse=True)
    def linked(rule):
        return np.bincount(ix,weights=rule.astype(float))[ix]>0
    certified=linked(mutual&clean)
    direct_copy=linked(mutual&(triangle>0)&clean)
    pair_clean=~linked(counter>0)
    defend=~linked(oriented>0)
    independent=~linked(outside>0)
    yield "strict",mutual
    yield "oriented",mutual&(oriented==0)
    yield "clean",mutual&clean
    yield "coherent",mutual&corroborated
    yield "tri",mutual&(triangle>0)
    yield "strict_linked",certified&defend
    yield "clean_linked",certified&pair_clean
    yield "tri_linked",direct_copy&pair_clean
    yield "one_nomination",certified&clean&(direct>0)
    yield "independent",certified&independent&(direct>0)
    yield "anchor",certified&defend&((direct>0)|(reciprocal>0))
    yield "assisted",mutual|((direct>0)&(triangle>0)&clean)
    yield "paired",mutual|((direct>0)&(reciprocal>0)&(same>different)&clean)
    yield "decisive",mutual|((direct>0)&(external>=2)&(different==0))
    yield "two_extras",mutual|((triangle>=2)&clean)
    yield "third_excess",mutual|((triangle>0)&corroborated&independent)
    yield "third_graph",pair_clean&((triangle>0)|mutual)
    yield "graph",defend&((triangle>=2)|(mutual&clean))


def projections(g,z,data):
    all_local=z["local"].any(axis=1)
    keys=data["keys"]
    if not np.array_equal(z["keys"][all_local],keys):
        raise ValueError("Keys changed")
    for kind in ("local","global_ok"):
        votes=z[kind][all_local]
        for scope,mask in (("C",votes[:,2]),("H",votes[:,1]),("majority",votes.sum(axis=1)>=2),
                           ("union",votes.any(axis=1))):
            active=keys[mask]
            count=data["counts"][mask]
            for label,take in filters(g,active,count):
                t=time.monotonic(),time.process_time()
                chosen=active[take]
                new,keep,joins=merge(g,chosen)
                cost=dict(wall_s=time.monotonic()-t[0],cpu_s=time.process_time()-t[1],
                          oversized=int((~keep).sum()))
                yield kind+"_"+scope+"_"+label,new,chosen[keep],joins,cost


def run(d,dest):
    validate()
    dest.mkdir()
    clock={}
    with timed(clock,"input"):
        before=controls(d)[-1]["phy"]
        src=cache(d,"R135","phy")
        z=cache(d,"R224","evidence")
        data=cache(d,"R235","witness")
    with timed(clock,"score"):
        score(d,dest,src,before,projections(src["groups"],z,data))
    write(dest/"verified.json",dict(dataset=d.name,job=os.environ["SLURM_JOB_ID"],clock=clock,
          code=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(Dataset(sys.argv[1]),REC/"results"/sys.argv[2])
