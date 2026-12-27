"""R638. Count marginal evidence for whole closure components, including giants.

Only annotate fixed predictions for upper bounds. No inference code reads
these files. Avoid the Cartesian product on unscored genes.
"""
from collections import Counter
import os
import sys

import numpy as np
from numba import njit

import closure_meet as m
from common import REC,digest,read,timed,write
import offer_counts as a
from panel import rows
from report import table

ti = m.ti


@njit(cache=True)
def vgnc_cross(indices,labels,present,block,sp,guide,rank,offset,lo,maps):
    n = len(sp)
    result = np.zeros(n,np.int64)
    first = len(guide)-len(lo)
    for i in range(len(indices)):
        x = indices[i]
        for j in range(i+1,len(indices)):
            y = indices[j]
            if block[y]!=block[x]:
                break
            if sp[x]==sp[y] or labels[i]==labels[j]:
                continue
            if present[sp[x],labels[j]] and present[sp[y],labels[i]]:
                node = guide[sp[x],sp[y]]-first
                start = offset[node]-lo[node]
                if maps[start+rank[x]]==maps[start+rank[y]]:
                    result[block[x]] += 1
    return result


def negatives(r,before,block,ix,lca,maps):
    genes = np.fromiter(r.vgnc,np.int64)
    ids = {v:i for i,v in enumerate(dict.fromkeys(r.vgnc.values()))}
    present = np.zeros((int(r.sp.max())+1,len(ids)),bool)
    for gene,v in r.vgnc.items():
        present[r.sp[gene],ids[v]] = True
    genes = genes[np.argsort(block[genes],kind="stable")]
    labels = np.array([ids[r.vgnc[x]] for x in genes],np.int64)
    count = vgnc_cross(genes,labels,present,block,r.sp,lca,ix.rank,ix.offset,ix.span[:,0],maps)
    # The clean map omits previously dirty components. Keep their predictions;
    # subtract only old errors included in this independently counted map.
    if before.fp:
        x,y = np.array(list(before.fp),np.int64).T
        repeated = m.c.available(ix,maps,r.sp,lca,x,y)
        np.add.at(count,block[x[repeated]],-1)
    return count


def charges(r,before,block,ix,lca,maps,hit):
    novel = hit & ~before.pred
    true = novel & r.positive
    if r.macro:
        code,back = np.unique(block[r.x[novel]].astype(np.int64)*len(r.families)+r.fi[novel],
                              return_inverse=True)
        tp = np.bincount(back[r.positive[novel]],minlength=len(code))
        i,k = np.divmod(code,len(r.families))
        return a.compact(i,k,tp,np.bincount(back)-tp)
    if r.name=="OrthoBench":
        n = len(block)
        prior = Counter((k,int(block[x])) for k,x,_ in before.fp)
        size = np.bincount(block,minlength=n)
        parts = []
        for k,genes in r.groups.items():
            units,count = np.unique(block[list(genes)],return_counts=True)
            skip = np.bincount(block[list(genes|r.excluded[k])],minlength=n)
            tp = np.bincount(block[r.x[true & (r.fi==k)]],minlength=n)[units]
            fp = count*(size[units]-skip[units])-np.array([prior[k,j] for j in units])
            parts.append(a.compact(units,np.full_like(units,k),tp,fp))
        return {k:np.concatenate([part[k] for part in parts]) for k in parts[0]}
    tp = np.bincount(block[r.x[true]],minlength=len(block))
    if r.name=="VGNC":
        fp = negatives(r,before,block,ix,lca,maps)
    elif r.name=="Three Kingdoms":
        n = np.bincount(block[list(r.selected)],minlength=len(block))
        fp = n*(n-1)//2-np.bincount(block[r.x[hit]],minlength=len(block))
        np.add.at(fp,[block[x] for x,_ in before.fp],-1)
    else:
        raise ValueError("Unexpected endpoint")
    return a.compact(np.arange(len(block)),np.zeros(len(block),np.int32),tp,fp)


def run(ds,dest):
    ti.validate()
    clock,stats = {},[]
    dest.mkdir()
    with timed(clock,"sources"):
        d = m.c.f.cl.Input(ds)
        proof,ix,lca,old,good,data = m.inputs(d)
        g = ti.compact(old["groups"])
        panel = m.c.t.s.judge(d,g,old)
        folder,receipt = m.c.t.s.prior("R636",ds)
        meta = read(folder/"verified.json")
        if meta["code"]!=digest(m.__file__) or meta["parent"]!=proof:
            raise ValueError("Changed parent")
        bound = {(r["rule"],r["scope"],r["endpoint"]):r for r in rows(folder/"capacity.tsv")}
        taxa = int(d.sp.max())+1
    for rule in m.ROSTER:
        name = ".".join(rule)
        with timed(clock,name):
            maps = m.grouped(ix,data,rule)
            block,size,extra,limited = m.summarize(ix,maps,g,good,taxa)
            for r,before in panel:
                hits = m.lookup(r,ix,maps,lca,block)
                b = charges(r,before,block,ix,lca,maps,hits)
                if np.any(extra[b["i"]]==0):
                    raise ValueError("Charges outside active components")
                start = a.foundation(r,before)
                for scope,use in (("limited",limited),("all",size>0)):
                    p,z,f,tp,fp,fn = a.reassemble(r,start["before"],b,use)
                    prev = bound[name,scope,r.name]
                    active = use[b["i"]]
                    credit = int(b["tp"][active].sum())
                    if (credit!=int(prev["available"]) or tp!=credit+before.summary["tp"]
                            or fp!=b["fp"][active].sum()+before.summary["fp"]
                            or int(extra[use].sum())!=int(prev["calls"])):
                        raise ValueError("Marginals disagree with capacity")
                    stats.append(dict(rule=name,endpoint=r.name,scope=scope,tp=tp,fp=fp,fn=fn,
                            precision=p,recall=z,f1=f,charged=len(np.unique(b["i"][active])),
                            marginal_tp=credit,marginal_fp=fp-before.summary["fp"],
                            ideal_f1=prev["max_f1"]))
                np.savez_compressed(dest/f"{name}_{r.name}.npz",limited=limited[b["i"]],**start,**b)
    table(dest/"costs.tsv",stats)
    ti.validate()
    write(dest/"verified.json",dict(dataset=ds,job=os.environ["SLURM_JOB_ID"],
        sources=receipt,clock=clock,code=digest(__file__),
        files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
