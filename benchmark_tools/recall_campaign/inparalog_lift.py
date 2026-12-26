"""R059: can a putative recent within-lineage duplication inherit its anchor's calls?"""
import argparse
import os
import time

import numpy as np

from common import REC,digest,timed,write
from bridge import leaders
from reference import Dataset,contains,packed,group_pairs
from report import table
from screen_bridge import get_hits
from screen_islands import controls
from scores import Outcome
from stages import checked


def nominees(g,pre,sp,first,second,best,lengths):
    """Use original rank, including competitors and conspecifics outside the proposed family."""
    size=np.bincount(g)[g]
    ids=np.flatnonzero(size==1)
    v=best[ids,sp[ids]]
    ok=(v>=0)&(size[v]>=2)&(g[ids]!=g[v])
    x=ids[ok]
    y=v[ok]
    tax=sp[x]
    s=first[x,tax]
    gap=1-second[x,tax]/s
    reverse=best[y,tax]==x
    f=np.where(np.arange(first.shape[1])!=tax[:,None],first[x],0.)
    t=np.where(np.arange(first.shape[1])!=tax[:,None],first[y],0.)
    stronger=np.maximum(f.max(axis=1),t.max(axis=1))
    common=(f>0)&(t>0)
    same=common&(best[x]==best[y])
    diff=common&~same
    agree=same.sum(axis=1)
    covered=common.sum(axis=1)
    conflict=diff.sum(axis=1)
    ratio=np.minimum(lengths[x],lengths[y])/np.maximum(lengths[x],lengths[y])
    return dict(x=x,y=y,score=s,gap=gap,mutual=reverse,copy=s/np.maximum(1.e-10,stronger),
                agreement=agree,conflict=conflict,both=covered,length=ratio,
                separated=np.bincount(pre)[pre[x]]>1)


def policies(e):
    strict=(e["agreement"]>=1)&(e["conflict"]==0)
    weak=e["agreement"]>e["conflict"]
    share=e["length"]>=.75
    for r in (0.,.8,1.,1.2):
        for name,use in (("unrestricted",e["copy"]>0),("balanced",weak),("same",strict),
                         ("conserved",weak&share),("mutual",e["mutual"]),
                         ("clear",strict&share&(e["gap"]>=.15)),("paired",weak&e["mutual"]),
                         ("pure",strict&e["mutual"]),("diverse",strict&(e["agreement"]>=2)),
                         ("orphan",~e["separated"]),("cross",weak&~e["separated"]),
                         ("unique",weak&share&(e["gap"]>=.15)&e["mutual"])):
            yield name+str(r),use&(e["copy"]>=r)


def transferred(ref,base,proxies,new,old,native):
    transfer=packed(proxies[ref.x],proxies[ref.y],ref.n)
    pred=ref.eligible&contains(native,transfer)
    if ref.macro:
        return Outcome(ref,pred=pred)
    possible=[(a,b) for a,b in group_pairs(new,ref.selected) if old[a]!=old[b]]
    eligible=ref.vgnc_negatives(possible)
    if not eligible:
        return Outcome(ref,pred=pred,fp=base.fp)
    pairs=np.array(sorted(eligible))
    key=packed(proxies[pairs[:,0]],proxies[pairs[:,1]],ref.n)
    return Outcome(ref,pred=pred,fp=base.fp|set(map(tuple,pairs[contains(native,key)])))


def run(d,dest,clock):
    with timed(clock,"base"):
        pre,seq,can,phy,before=controls(d)
        native=checked(REC/f"results/R002-{d.name}","pairs.npy","pair_keys_sha")
        lengths=np.load(REC/f"results/R003-{d.name}/trace.npz")["lengths"]
        f,s,w,_,_=leaders(seq,d.sp,get_hits(d))
    rows=[]
    for mode,g,initial in (("phy",phy,can),("seq",seq,seq)):
        with timed(clock,mode+"_prepare"):
            e=nominees(initial,pre,d.sp,f,s,w,lengths)
            np.savez(dest/(mode+".npz"),**e)
        with timed(clock,mode+"_screen"):
            for name,include in policies(e):
                t,c=time.monotonic(),time.process_time()
                proxies=np.arange(d.n,dtype=np.int32)
                proxies[e["x"][include]]=e["y"][include]
                new=g[proxies]
                if np.any(d.sp!=d.sp[proxies]) or np.any(proxies!=proxies[proxies]):
                    raise ValueError("Invalid duplication")
                if not np.all(new[e["x"][include]]!=g[e["x"][include]]):
                    raise ValueError("Existing membership")
                results=[]
                for ref,base in zip(d.refs,before[mode]):
                    if mode=="phy" and ref.qfo:
                        after=transferred(ref,base,proxies,new,g,native)
                    else:
                        after=Outcome(ref,groups=new)
                    diff=after.change(base)
                    if diff["lost_tp"] or diff["removed_fp"]:
                        raise ValueError("Lost a prior call")
                    results.append((diff["added_tp"],diff["added_fp"]))
                    rows.append(dict(experiment=name,mode=mode,endpoint=ref.name,**after.summary,**diff,
                                genes=int(include.sum()),wall_s=time.monotonic()-t,cpu_s=time.process_time()-c))
                print(mode,name,results,flush=True)
    table(dest/"scores.tsv",rows)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=d.name,clock=clock,
          code=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("dataset")
    p.add_argument("run")
    args=p.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    clock={}
    with timed(clock,"dataset"):
        d=Dataset(args.dataset)
    run(d,dest,clock)
