"""R628. Label-blind characterization of conditional products, then reach."""
import os
import sys

import numpy as np
import forced_links as f
import screen_margins as guards
from common import REC, digest, read, timed, write
from reference import packed
from report import table

ti = f.sync_reach.ti
prior = f.verification.prior


def sources(d):
    proof = {}
    for k in ("R351","R406","R544b","R544c","R545","R558"):
        _,proof[k] = prior(k,d.name)
    a = guards.corroboration(d)
    b = ti.cache(d,"R351","channels")["keys"]
    c = ti.cache(d,"R406","weak90_d1")
    cc = c["keys"][c["flags"]>=3]
    for keys in (a,b,cc):
        if np.any(np.diff(keys)<=0):
            raise ValueError("Duplicate evidence")
    return (a,b,cc),proof


def total(values,counts):
    if np.any(counts<=0) or len(values)!=counts.sum():
        raise ValueError("Incorrect count vector")
    return np.add.reduceat(values,np.cumsum(counts)-counts,dtype=np.int64)


def touched(keys,counts,n):
    # Count distinct genes in each product without a dense incidence array.
    label = np.repeat(np.arange(len(counts),dtype=np.int64),counts)
    ids = np.r_[label*n+keys//n,label*n+keys%n]
    return np.bincount(np.unique(ids)//n,minlength=len(counts))


def inventory(m,dirty,g,can,proposal,anchors,prior_keys,evidence,trees):
    n = len(g)
    if not np.array_equal(g[m.atom],g) or not np.array_equal(dirty[m.atom],dirty):
        raise ValueError("Component mixes statuses")
    x,y,count = (proposal[k] for k in ("x","y","implied"))
    a,b = m.atom[x],m.atom[y]
    u,v = g[a],g[b]
    groups = np.minimum(u,v),np.maximum(u,v)
    if np.any(dirty[a]|dirty[b]) or np.any(np.diff(packed(a,b,n))<=0):
        raise ValueError("Dirty or repeated component product")
    raw = f.expand(m,proposal)
    order = np.argsort(raw)
    ordered = raw[order]
    if (np.any(np.diff(ordered)<=0) or np.any(ti.contains(prior_keys,ordered))
            or np.any(m.sp[ordered//n]==m.sp[ordered%n])):
        raise ValueError("Invalid native extension")
    def support(reference):
        result = np.empty(len(ordered),bool)
        result[order] = ti.contains(reference,ordered)
        return result
    proposed = support(anchors)
    tree = support(trees)
    hit = support(evidence)
    if not np.array_equal(total(proposed,count),proposal["votes"]):
        raise ValueError("Lost assertion")
    size,_,high,mask = ti.composition(g,m.sp)
    ok = ti.at_source(g,can)
    covered = touched(raw,count,n)
    full = size[u]+size[v]*(u!=v)
    if np.any(covered>full):
        raise ValueError("Unknown group member")
    out = dict(**proposal,atom_a=a,atom_b=b,u=groups[0],v=groups[1],
        intact=ok[u]&ok[v],overlap=np.any(mask[u]&mask[v],axis=1),
        single=(high[u]==1)&(high[v]==1),whole=covered==full,
        participants=covered,members=full,
        tree=total(tree,count),anchored=total(hit,count),
        confirmed=total(tree&proposed,count),explained=total(tree|hit,count))
    return out,ordered,np.repeat(np.arange(len(x),dtype=np.int32),count)[order]


def scopes(z):
    inter = z["u"]!=z["v"]
    return dict(all=inter|~inter,within=~inter,intact=(~inter)|z["intact"],
        disjoint=~z["overlap"],complete=z["whole"],
        supported=z["tree"]>0,corroborated=z["confirmed"]>0,
        tree=z["tree"]==z["implied"],direct=z["anchored"]==z["implied"],
        explained=z["explained"]==z["implied"])


def capacity(ref,before,g,z,selected,extra):
    if ref.qfo:
        selected_ref = ref.eligible & ti.contains(extra,ref.keys)
        union = ti.addition(ref,before,extra)
        delta = union.change(before)
        if delta["lost_tp"] or delta["removed_fp"]:
            raise ValueError("Not additive")
        actual = dict(union_precision=union.score[0],union_f1=union.score[2],
                      union_added_fp=delta["added_fp"])
    else:
        u,v = z["u"],z["v"]
        use = selected & (u!=v)
        eligible = np.unique(packed(u[use],v[use],len(g)))
        selected_ref = ti.contains(eligible,packed(g[ref.x],g[ref.y],len(g)))
        actual = dict(union_precision="NA",union_f1="NA",union_added_fp="NA")
    ideal = ti.ceiling(ref,before,selected_ref)
    if ref.qfo and delta["added_tp"]!=ideal["available"]:
        raise ValueError("Reach changed")
    return dict(**ideal,**actual)


def state(d):
    m,dirty,stamps = f.setup(d)
    old = ti.cache(d,"R135","phy")
    g = ti.compact(old["groups"])
    return m,dirty,stamps,old,g


def judge(d,g,old):
    panel = ti.Dataset(d.name)
    if d.ids!=panel.ids or not np.array_equal(d.sp,panel.sp):
        raise ValueError("Unmatched universe")
    return [(r,ti.Outcome(r,pairs=old["keys"]) if r.qfo else ti.Outcome(r,groups=g))
            for r in panel.refs]


def run(ds,dest):
    ti.validate()
    clock,stats = {},[]
    dest.mkdir()
    with timed(clock,"source"):
        d = f.cl.Input(ds)
        m,dirty,stamps,old,g = state(d)
        folder,stamps["links"] = prior("R627",ds)
        check = read(folder/"verified.json")
        if (check["code"]!=digest(f.__file__) or
                any(check["parents"][k]!=s for k,s in stamps.items() if k!="links")):
            raise ValueError("Changed products")
        contexts,stamps["trees"] = sources(d)
        trees = np.unique(np.concatenate(contexts))
        maps = list(f.maps(ds))
        if any(ticket!=check["parents"]["maps"] for _,_,ticket in maps):
            raise ValueError("Changed maps")
        hits = np.unique(np.concatenate([keys for _,keys,_ in maps]))
    for name,anchors,_ in maps:
        with timed(clock,"inventory_"+name):
            links = ti.cache(d,"R627",name)
            z,keys,offer = inventory(m,dirty,g,d.can,links,anchors,old["keys"],hits,trees)
            np.savez_compressed(dest/f"{name}.npz",**z)
            masks = scopes(z)
        with timed(clock,"capacity_"+name):
            truth = judge(d,g,old)
            for scope,mask in masks.items():
                added = keys[mask[offer]]
                for r,before in truth:
                    result = capacity(r,before,g,z,mask,added)
                    stats.append(dict(layer=name,scope=scope,endpoint=r.name,
                                 offers=int(mask.sum()),pairs=len(added),**result))
    table(dest/"capacity.tsv",stats)
    ti.validate()
    write(dest/"verified.json",dict(dataset=ds,clock=clock,job=os.environ["SLURM_JOB_ID"],
            code=digest(__file__),parents=stamps,files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
