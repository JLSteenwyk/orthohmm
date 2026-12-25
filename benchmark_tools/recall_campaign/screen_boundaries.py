"""R041: can intact subtrees participate even when sibling clades were separated?"""
import argparse
import os
import time

import numpy as np
from numba import njit

from common import REC,digest,timed,write
from bridge import composition,direct
from screen_bridge import get_hits
from screen_sparse import read_extra,augment,tests
from screen_support import coalesce
from screen_graft import plus
from screen_islands import controls
from reference import Dataset
from report import table
from scores import Outcome


@njit(cache=True)
def ancestor_masks(groups,candidate,sp):
    """Use all ancestral taxa during joining; distinct descendants cannot reconnect."""
    n=groups.max()+1
    orig=np.full(n,-1,np.int32)
    size=np.zeros(n,np.int32)
    full=np.zeros(candidate.max()+1,np.int32)
    for i in range(len(groups)):
        g,c=groups[i],candidate[i]
        if orig[g]!=-1 and orig[g]!=c:
            raise ValueError("Root group spans two candidates")
        orig[g]=c
        size[g]+=1
        full[c]+=1
    return orig,size,full


def disallow(mask,groups,edges):
    left,right=groups[edges["x"]],groups[edges["y"]]
    return ~np.any(mask[left]&mask[right],axis=1)


def modes(g,pre,can,sp,data,masks):
    orig,size,full=ancestor_masks(g,can,sp)
    a,b=g[data["x"]],g[data["y"]]
    x,y=orig[a],orig[b]
    whole=(size[a]==full[x])&(size[b]==full[y])
    ancestor=composition(can,sp)[3][orig]
    # If two candidate ancestral taxon sets overlap, the two links may
    # be alternative copies/satellites. Reject even through transitive links.
    protected=disallow(ancestor,g,data)
    unique=x!=y
    yield "intact",whole,masks
    yield "ancestral",protected,ancestor
    # Keep the leading group and suppress every other prior sibling,
    # with a stable tie break. There can be no indirect sister re-join.
    winner=np.zeros(len(full),np.int32)
    eligible=np.flatnonzero(orig>=0)
    np.maximum.at(winner,orig[eligible],size[eligible])
    top=eligible[size[eligible]==winner[orig[eligible]]]
    best=np.full(len(full),len(size),np.int32)
    np.minimum.at(best,orig[top],top)
    head=(a==best[x])&(b==best[y])
    yield "leading",unique&head,masks
    yield "majority",unique&head&(size[a]*2>full[x])&(size[b]*2>full[y]),masks


def run(d,dest,clock):
    with timed(clock,"prepare"):
        pre,seq,can,g,before=controls(d)
        size,taxa,_,mask=composition(g,d.sp)
        lengths=np.load(REC/f"results/R003-{d.name}/trace.npz")["lengths"]
        extra=read_extra(d,"R025")
        hits=get_hits(d)
    rows=[]
    for reps in (1,3):
        with timed(clock,f"data_{reps}"):
            h=augment(extra,hits,reps)
            data=direct(g,pre,d.sp,h,allow_multiple=True)
            del h
            np.savez(dest/f"full{reps}.npz",**data)
        with timed(clock,f"rules_{reps}"):
            for kind,allowed,protected in modes(g,pre,can,d.sp,data,mask):
                edges={k:v[allowed] for k,v in data.items()}
                for p in tests():
                    start,cpu=time.monotonic(),time.process_time()
                    joined,changed,n,delta=coalesce(g,protected,size,taxa,edges,lengths,p)
                    elapsed,c=time.monotonic()-start,time.process_time()-cpu
                    label=f"{reps}:{kind}:{p.name}"
                    results=[]
                    for r,origin in zip(d.refs,before["phy"]):
                        after=plus(r,origin,g,joined,changed) if r.qfo else Outcome(r,groups=joined)
                        diff=after.change(origin)
                        if diff["lost_tp"] or diff["removed_fp"]:
                            raise ValueError("Lost calls")
                        results.append((diff["added_tp"],diff["added_fp"]))
                        rows.append(dict(experiment=label,mode="phy",endpoint=r.name,**after.summary,**diff,
                            new_pairs=n,affected=int(changed.sum()),group_delta=-delta,wall_s=elapsed,cpu_s=c))
                    print(label,n,results,flush=True)
        del data
    table(dest/"scores.tsv",rows)
    write(dest/"verified.json",dict(dataset=d.name,job=os.environ["SLURM_JOB_ID"],clock=clock,
          code=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("dataset")
    p.add_argument("run")
    args=p.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    clock={}
    with timed(clock,"load"):
        d=Dataset(args.dataset)
    run(d,dest,clock)
