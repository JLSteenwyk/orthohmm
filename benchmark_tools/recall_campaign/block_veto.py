"""R195. Does a coherent speciation veto competition from outside the whole block?"""
import os
import sys
import time

import numpy as np

from common import REC, digest, timed, write, PHY
from copy_clock import project
from core_repair import top_hits
from reference import Dataset, contains, packed
from report import table
from scores import Outcome
from screen_bridge import get_hits
from screen_combine import cache
from screen_graft import mapping
from screen_islands import controls
from screen_outgroup import score
from speciation_blocks import expand


def source(d,groups,f):
    lca=mapping(d)
    tree_sha=digest(d.out/PHY/"species_tree.rooted.nwk")
    rows,links=[],[]
    for base in (("R010","R036") if d.name=="qfo" else ("R010",)):
        split,pairs,_=expand(d,base,None,lca,tree_sha)
        rows.extend(split)
        links.extend(pairs)
    if any(not np.array_equal(f[k],[r[k] for r in rows])
           for k in ("richness","parallel","size","extends","area","clean")):
        raise ValueError("Changed speciation ordering")
    keys=np.concatenate(links)
    idx=np.repeat(np.arange(len(rows)),f["area"])
    x,y=np.divmod(keys,len(groups))
    keep=groups[x]!=groups[y]
    order=np.argsort(keys[keep])
    if (not np.array_equal(keys[keep][order],f["keys"])
            or not np.array_equal(idx[keep][order],f["idx"])):
        raise ValueError("Changed proposal")
    return keys,idx


def competition(sp,g,n,keys,idx,h):
    x,y=np.divmod(keys,len(sp))
    genes=np.unique(np.r_[x,y])
    local=np.full(len(sp),-1,np.int32)
    local[genes]=np.arange(len(genes))
    width=int(sp.max()+1)
    best,second,target=top_hits(*h,sp,local,genes,width)
    # Summarize each (split, gene, opposite taxon) cell once even if several
    # descendants on the opposite side represent the same taxon.
    a,b=np.r_[x,y],np.r_[y,x]
    part=np.r_[idx,idx]
    cell=(part*len(sp)+a)*width+sp[b]
    unique,pos,index=np.unique(cell,return_index=True,return_inverse=True)
    q=local[a[pos]]
    s=sp[b[pos]]
    first=best[q,s]
    runner=second[q,s]
    available=first>0
    clear=available&(runner<=.95*first)
    lead=target[q,s]
    matches=np.bincount(index[b==lead[index]],minlength=len(unique))>0
    internal=np.bincount(index[g[a]==g[b]],minlength=len(unique))>0
    # The pre-existing recovery islands are single-copy cliques. Count
    # retained targets outside even when no direct hit was stored.
    group_tax=np.unique(g.astype(np.int64)*width+sp)
    prior=contains(group_tax,g[a[pos]].astype(np.int64)*width+s)
    if np.any(internal&~prior):
        raise ValueError("Missing previous assignment")
    def count(mask):
        return np.bincount(part[pos[mask]],minlength=n)
    def active(mask):
        ids=np.unique(unique[mask]//width)
        return np.bincount(ids//len(sp),minlength=n)
    return dict(cells=count(unique>=0),external=count(prior&~internal),inside=count(internal),
       contested=count(available&~matches),conflict=count(clear&~matches),
       matched=count(available&matches),strong=count(clear&matches),
       occupied=active(available&matches),opposed=active(clear&~matches))


def policies(f,c):
    valid=f["famsa"]&(f["new"]>0)
    both=valid&(f["aligned"]>0)&f["mafft"] if "mafft" in f else valid
    clean=c["external"]==0
    strong=clean&(c["conflict"]==0)
    all_hits=clean&(c["contested"]==0)
    unanimous=strong&(c["occupied"]==f["size"])
    supported=c["strong"]>0
    prior=c["inside"]>0
    core=f["seed"]>0
    for label,mask in (("primary",valid),("agreed",both)):
        if label=="agreed" and "mafft" not in f:
            continue
        for suffix,ok in (
            ("existing",clean),("no_conflict",strong),("no_rival",all_hits),
            ("all_genes",unanimous),("all_cells",clean&(c["matched"]==c["cells"])),
            ("distributed",strong&supported&(2*c["occupied"]>=f["size"])),
            ("net",clean&(c["strong"]>0)&(c["matched"]>=4*c["contested"])),
            ("no_unexplained",clean&(c["occupied"]==f["size"])&(c["opposed"]==0)),
            ("unopposed_core",all_hits&core),("prior",prior&clean),
            ("prior_no_conflict",prior&strong),("prior_no_rival",prior&all_hits),
            ("prior_all_genes",prior&unanimous),("anchor",core&clean),
            ("anchor_no_conflict",core&strong),("reciprocal",strong&(f["reciprocal"]>0)),
            ("covered",strong&(c["matched"]*2>=c["cells"])),
            ("well_supported",strong&(f["support"]>=.9))):
            yield label+":"+suffix,mask&ok


def variants(g,f,c):
    for label,mask in policies(f,c):
        t,p=time.monotonic(),time.process_time()
        keys=f["keys"][mask[f["idx"]]]
        new,n=project(g,keys)
        yield label,new,keys,n,dict(wall_s=time.monotonic()-t,cpu_s=time.process_time()-p)


def targets(d,reference,f):
    keys,idx=f["keys"],f["idx"]
    n=len(f["area"])
    extra=Outcome(reference,pairs=keys)
    tp=reference.keys[extra.tp]
    if reference.macro:
        fp=reference.keys[np.array(sorted(extra.fp),np.int64)]
    else:
        a,b=np.array(sorted(extra.fp),np.int64).reshape(-1,2).T
        fp=packed(a,b,d.n)
    def freq(events):
        i=np.searchsorted(keys,events)
        if not np.array_equal(keys[i],events):
            raise ValueError("Missing labeled pair")
        return np.bincount(idx[i],minlength=n)
    return freq(tp),freq(fp)


def diagnostic(d,f,c):
    if not all(r.qfo for r in d.refs):
        return []
    valid=(f["new"]>0)&f["famsa"]
    truth=[targets(d,r,f) for r in d.refs]
    risky=sum(fp for _,fp in truth)>0
    rows=[]
    for name,take in dict(any=valid,conflict=c["conflict"]>0,prior=c["external"]>0,
           covered=c["occupied"]==f["size"],anchor=f["seed"]>0,agreed=f["aligned"]>0,
           prior_inside=c["inside"]>0,clean=f["clean"]>0).items():
        for value in [True,False]:
            active=valid&(take==value)
            for r,(tp,fp) in zip(d.refs,truth):
                rows.append(dict(endpoint=r.name,feature=name,value=value,blocks=int(active.sum()),
                    tp=int(tp[active].sum()),fp=int(fp[active].sum()),with_fp=int((active&(fp>0)).sum()),
                    max_fp=int(fp[active].max(initial=0)),tp_optimistic_no_fp=int(tp[active&~risky].sum())))
    return rows


def run(name,dest,source_id):
    dest.mkdir()
    clock={}
    with timed(clock,"inputs"):
        d=Dataset(name)
        f=cache(d,source_id,"blocks")
        chosen=cache(d,"R135","phy")
        g=chosen["groups"]
        control=controls(d)[-1]["phy"]
    with timed(clock,"local"):
        keys,idx=source(d,g,f)
        c=competition(d.sp,g,len(f["area"]),keys,idx,get_hits(d))
        if np.any(c["occupied"]>f["size"]):
            raise ValueError("Invalid occupancy")
        np.savez(dest/"veto.npz",**c)
    with timed(clock,"score"):
        score(d,dest,chosen,control,variants(g,f,c))
        rows=diagnostic(d,f,c)
        if rows:
            table(dest/"risk.tsv",rows)
    write(dest/"verified.json",dict(dataset=name,job=os.environ["SLURM_JOB_ID"],clock=clock,
          source=digest(__file__),features=source_id,files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2],sys.argv[3])
