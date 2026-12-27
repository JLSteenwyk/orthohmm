"""R637. Evaluate closed multi-source blocks; never apply a per-pair veto."""
import os
import sys
from time import monotonic,process_time

import numpy as np
from numba import njit

import closure_meet as m
from common import REC,HERE,digest,read,timed,write
from context_score import join
from forced_projection import controls,assess
from panel import rows,ENDPOINTS
from report import table

ti,f = m.ti,m.c.f
LIMIT = 12_000_000


def eligibility(records):
    result = {}
    for r in records:
        if r["scope"]!="limited" or r["rule"]=="control":
            continue
        name = r["rule"]
        ep = r["endpoint"]
        current = result.setdefault(name,{})
        if ep in current or not 0<=float(r["max_gain"])<=1 or int(r["calls"])<0:
            raise ValueError("Invalid bound")
        current[ep] = r
    if (set(result)!={".".join(t) for t in m.ROSTER}
            or any(set(r)!=set(ENDPOINTS) for r in result.values())):
        raise ValueError("Incomplete preflight")
    return {name:values for name,values in result.items()
            if max(int(r["calls"]) for r in values.values())<=LIMIT and
            sum(float(r["max_gain"]) for r in values.values())/len(ENDPOINTS)>=.002}


@njit(cache=True)
def enumerate_cross(ix,labels,block,use,n_pairs):
    n = len(block)
    head = np.full(n,-1,np.int32)
    nxt = np.empty(n,np.int32)
    out = np.empty(n_pairs,np.int64)
    used = 0
    for s in range(len(ix.span)):
        lo,mid,hi = ix.span[s]
        off = ix.offset[s]-lo
        for j in range(lo,mid):
            x = ix.order[j]
            if use[block[x]]:
                label = labels[off+j]
                nxt[x] = head[label]
                head[label] = x
        for j in range(mid,hi):
            y = ix.order[j]
            if use[block[y]]:
                x = head[labels[off+j]]
                while x>=0:
                    if block[x]!=block[y] or used>=n_pairs:
                        raise ValueError("Bad projected block")
                    out[used] = np.int64(min(x,y))*n+max(x,y)
                    used += 1
                    x = nxt[x]
        for j in range(lo,mid):
            head[labels[off+j]] = -1
    if used!=n_pairs:
        raise ValueError("Incomplete pair products")
    return out


def installed(g,block,active):
    first = np.full(len(g),len(g),np.int32)
    np.minimum.at(first,block,g)
    return np.where(active[block],first[block],g)


def validate(ix,labels,block,sp,lca,g,good,extra,use):
    n = len(sp)
    count = int(extra[use].sum())
    if count>LIMIT:
        raise ValueError("Unsafe expansion")
    old = good[use[block[good//n]]]
    projected = enumerate_cross(ix,labels,block,use,count+len(old))
    projected.sort()
    if not ti.contains(projected,old).all():
        raise ValueError("Prior contact removed")
    complete,_,_,_ = f.cl.complete(sp,lca,projected,len(projected))
    if not np.array_equal(complete,projected):
        raise ValueError("Not closed")
    add = projected[~ti.contains(old,projected)]
    x,y = g[add//n],g[add%n]
    inter = x!=y
    computed,_ = join(g,x[inter],y[inter])
    reported = installed(g,block,use)
    if (len(add)!=count or not np.array_equal(computed,reported)
            or not np.array_equal(np.bincount(block[add//n],minlength=n),np.where(use,extra,0))):
        raise ValueError("Membership not supported by implied edges")
    return add


def guards(g,block,sp,can,add,use):
    n = len(sp)
    x,y = np.divmod(add,n)
    intact = ti.at_source(g,can)[g]
    roots = use.copy()
    roots[block[~intact]] = False
    roots[block[x[g[x]==g[y]]]] = False
    disjoint = use.copy()
    keys = block.astype(np.int64)*(int(sp.max())+1)+sp
    order = np.argsort(keys,kind="stable")
    u,v = order[:-1],order[1:]
    repeated = (keys[u]==keys[v]) & (g[u]!=g[v])
    disjoint[block[u[repeated]]] = False
    touched = np.zeros(n,bool)
    touched[x] = touched[y] = True
    covered = use.copy()
    covered[block[~touched]] = False
    return dict(open=use,roots=roots,disjoint=disjoint,covered=covered,
                all=roots&disjoint&covered)


def run(ds,dest):
    ti.validate()
    clock,result = {},[]
    dest.mkdir()
    with timed(clock,"sources"):
        d = m.c.f.cl.Input(ds)
        source,ix,lca,old,good,data = m.inputs(d)
        g = ti.compact(old["groups"])
        directory,receipt = m.c.t.s.prior("R636",ds)
        meta = read(directory/"verified.json")
        ledger = HERE/"R636_capacity.tsv"
        if meta["code"]!=digest(m.__file__) or meta["parent"]!=source:
            raise ValueError("Unverified prior")
        accepted = eligibility(rows(ledger))
        if not accepted:
            raise ValueError("Insufficient opportunity")
        panel = controls(d,g,old)
        taxa = int(d.sp.max())+1
    for name,capacity in accepted.items():
        with timed(clock,name):
            labels = m.grouped(ix,data,name.split("."))
            block,_,extra,limit = m.summarize(ix,labels,g,good,taxa)
            use = limit & (extra>0)
            add = validate(ix,labels,block,d.sp,lca,g,good,extra,use)
            veto = guards(g,block,d.sp,d.can,add,use)
            at = block[add//d.n]
            for arm,accept in veto.items():
                start,cpu = monotonic(),process_time()
                new = installed(g,block,accept)
                native = add[accept[at]]
                joins = int(g.max()+1-len(np.unique(new)))
                cost = dict(joins=joins,components=int(accept.sum()),
                            project_s=monotonic()-start,project_cpu_s=process_time()-cpu)
                if np.any(new[native//d.n]!=new[native%d.n]):
                    raise ValueError("Pair outside output")
                for row in assess(name+"-"+arm,new,native,cost,d,panel,len(old["keys"])):
                    check = capacity[row["endpoint"]]
                    if arm=="open" and (len(native)!=int(check["calls"]) or
                            row["vs_selected_added_tp"]!=int(check["available"])):
                        raise ValueError("Mismatch in predicted opportunity")
                    result.append(row)
    if len(result)!=5*len(accepted)*len(panel):
        raise ValueError("Missing result")
    table(dest/"scores.tsv",result)
    ti.validate()
    write(dest/"verified.json",dict(dataset=ds,job=os.environ["SLURM_JOB_ID"],
        sources=receipt,reach=digest(ledger),clock=clock,code=digest(__file__),
        files={"scores.tsv":digest(dest/"scores.tsv")}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
