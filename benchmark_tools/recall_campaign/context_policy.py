"""R351. Native-consistent additions from intact gene trees with assigned context."""
import os
import sys
from time import monotonic,process_time

import numpy as np
from numba import njit
import orthohmm.orthohmm
import leidenalg._c_leiden
from orthohmm.recovery_evidence import Leaders,_find
import context_contrast as parent
from common import REC,digest,timed,write
from flow_compatibility import merge
from partial_review import source
from reference import Dataset,contains
from screen_combine import cache
from screen_islands import controls
from screen_outgroup import score
from stress_cli import validate


@njit(cache=True)
def anchors(keys,sp,g,h):
    n = len(sp)
    agree = np.zeros(len(keys),np.uint8)
    oppose = np.zeros(len(keys),np.uint8)
    for i,k in enumerate(keys):
        x,y = k//n,k%n
        for a,b in ((x,y),(y,x)):
            pos = _find(sp,h,a,sp[b])
            if pos>=0:
                t = h.target[pos]
                agree[i] += t==b
                oppose[i] += g[t]!=g[b]
    return agree,oppose


def support(g,native,can,full,old,sp,h):
    n = len(sp)
    links = full["pairs"]
    roots = full["roots"]
    family = full["family"]
    absent = native[~contains(links,native)]
    a,b = np.divmod(absent,n)
    # Only a pair actually examined in a common source tree can be refuted.
    missing = (family[a]>=0)&(family[a]==family[b])
    hurt = np.zeros(n,bool)
    hurt[a[missing]] = hurt[b[missing]] = True
    node = np.arange(n)
    node[g] = roots
    bad = np.zeros(n,bool)
    bad[g[(node[g]!=roots)|hurt]] = True
    reported = family>=0
    failed = np.zeros(n,bool)
    failed[family[reported&bad[g]]] = True
    x,y = np.divmod(links,n)
    select = (g[x]!=g[y])&~contains(native,links)&(roots[x]==roots[y])
    keys = links[select]
    x,y = x[select],y[select]
    if not np.all((family[x]>=0)&(family[x]==family[y])&(sp[x]!=sp[y])):
        raise ValueError("Unexpected reassignment")
    isolated = np.bincount(can)[can]==1
    voters,rivals = anchors(keys,sp,g,h)
    return dict(keys=keys,confidence=full["high"][select],repeated=contains(old,keys),
                loose=~(hurt[x]|hurt[y]),source=~(bad[g[x]]|bad[g[y]]),
                parent=~failed[family[x]],free=isolated[x].astype(np.int8)+isolated[y],
                votes=voters,rivals=rivals)


def policies(z):
    votes,clean = z["votes"],z["rivals"]==0
    free = z["free"]
    positive = z["confidence"]|z["repeated"]
    evidence = (("all",votes>=0),("confidence",z["confidence"]),("either_tree",positive),
                ("leader",votes>=1),("unopposed",clean),("reciprocal",votes==2),
                ("profile_tree",clean&(positive|(votes>0))))
    masks = (("recruit",free==1),("assigned",free==0),("context",free<2),
             ("concordant",(free<2)|z["repeated"]),("anchored",(free<2)|(votes==2)),
             ("full",free<=2))
    for site,ok in (("open",free>=0),*((k,z[k]) for k in ("loose","source","parent"))):
        for eligible,included in masks:
            for channel,take in evidence:
                yield f"{site}:{eligible}:{channel}",ok&included&take


def variants(g,z):
    for name,take in policies(z):
        start = monotonic(),process_time()
        keys = z["keys"][take]
        new,keep,joins = merge(g,keys,cap=parent.tree.LIMIT)
        yield name,new,keys[keep],joins,dict(discarded=int((~keep).sum()),
             wall_s=monotonic()-start[0],cpu_s=process_time()-start[1])


def run(name,dest):
    validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"evidence"):
        d = parent.tree.inputs(name)
        full,_,_ = parent.current(d)
        tag = "R350c" if name=="ob" else "R350"
        check = source(REC/f"results/{tag}-{name}")
        old = cache(d,tag,"prior")["keys"]
        if check["source"]!=digest(parent.__file__):
            raise ValueError("Wrong comparison script")
        control = cache(d,"R135","phy")
        h = cache(d,"R201","prior")
        leader = Leaders(*(h[k] for k in ("offset","target","score","runner")))
        z = support(control["groups"],control["keys"],d.can,full,old,d.sp,leader)
        np.savez_compressed(dest/"channels.npz",**z)
    with timed(clock,"scores"):
        panel = Dataset(name)
        if d.ids!=panel.ids or not np.array_equal(panel.sp,d.sp):
            raise ValueError("Wrong genes")
        score(panel,dest,control,controls(panel)[-1]["phy"],variants(control["groups"],z))
    write(dest/"verified.json",dict(dataset=name,job=os.environ["SLURM_JOB_ID"],clock=clock,
          driver=digest(__file__),parent=digest(REC/f"results/{tag}-{name}/verified.json"),
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
