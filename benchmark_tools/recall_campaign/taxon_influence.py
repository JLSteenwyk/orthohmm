"""R570. Restore two early HMM projections on their original and current partitions."""
import os
import sys

import numpy as np

import orthohmm.orthohmm
import leidenalg._c_leiden
import bridge
import graft
import screen_graft
from candidate import extra_pairs
from common import REC, HERE, digest, read, timed, write
from family_space import compact
from flow_capacity import ceiling
from global_capacity import stable
from panel import rows
from reference import Dataset,contains
from report import table
from scope import composition
from scores import Outcome
from screen_combine import cache
from screen_inparalogs import addition
from screen_islands import controls
from stress_cli import validate


def link_rule(mode):
    arm, = (e for e in graft.variants(mode=="phy") if e.name=="single_overlap")
    if arm.separate or arm.subset or arm.evidence!=bridge.Join("all",False,avoid_split=False):
        raise ValueError("Unexpected admission logic")
    return arm


def at_source(old,previous):
    """Admit entire groups only when all source families are still intact."""
    split = ~stable(old,previous)
    ok = np.ones(int(old.max())+1,bool)
    ok[old[split]] = False
    return ok


def project(evidence,g,original,candidate,mask):
    x,y = evidence["x"],evidence["y"]
    a,b = g[x],g[y]
    ok = at_source(g,original) & at_source(g,candidate)
    use = ((a!=b) & ok[a] & ok[b] & ~np.any(mask[a]&mask[b],axis=1))
    joined = np.minimum(a,b).astype(np.int64)*len(ok)+np.maximum(a,b)
    return dict(pair=joined[use],**{k:evidence[k][use] for k in ("x","y","score","gap","reciprocal","copy")})


def read_evidence(ds,mode,layer):
    label = f"R018{layer}"
    item, = (r for r in rows(HERE/f"{label}_jobs.tsv") if r["dataset"]==ds.name)
    folder = REC/f"results/{label}-{ds.name}"
    stamp = folder/"verified.json"
    meta = read(stamp)
    if (digest(stamp)!=item["sha256"] or meta["dataset"]!=ds.name or meta["extra"]!=layer
            or meta["script"]!=digest(screen_graft.__file__)):
        raise ValueError("Unverified nominations")
    return cache(ds,label,mode),digest(stamp)


def comparisons(dataset,mode,layer,endpoints):
    label = f"R018{layer}"
    name = link_rule(mode).name
    base = REC/f"results/{label}-{dataset}"
    if digest(base/"scores.tsv")!=read(base/"verified.json")["files"]["scores.tsv"]:
        raise ValueError("Stale R018 scores")
    # Archived summary has one column for the endpoint, not the dataset.
    expected = [r for r in rows(HERE/f"{label}_scores.tsv")
                if r["endpoint"] in endpoints and r["mode"]==mode and r["experiment"]==name]
    original = [r for r in rows(base/"scores.tsv") if r["mode"]==mode and r["experiment"]==name]
    if len(expected)!=len(endpoints) or len(original)!=len(expected):
        raise ValueError("Incomplete score records")
    for r in original:
        item, = (v for v in expected if v["endpoint"]==r["endpoint"])
        if item["run"]!=label or any(r[k]!=item[k] for k in r):
            raise ValueError("Inconsistent archived records")
    return expected


def check_original(d,mode,original,control,layer,raw):
    rule = link_rule(mode)
    expected = comparisons(d.name,mode,layer,{r.name for r in d.refs})
    size,_,_,mask = composition(original,d.sp)
    x,y = original[raw["x"]],original[raw["y"]]
    packed = np.minimum(x,y).astype(np.int64)*len(size)+np.maximum(x,y)
    if not np.array_equal(raw["pair"],packed):
        raise ValueError("Different source encoding")
    predicted,changed,count,delta = graft.extend(original,mask,size,raw,rule)
    extra = np.sort(extra_pairs(d.n,original,predicted,d.sp,np.flatnonzero(changed)))
    if len(extra)!=count or np.any(np.diff(extra)<=0):
        raise ValueError("Inconsistent constraints")
    for r,before in zip(d.refs,control,strict=True):
        run = addition(r,before,extra) if mode=="phy" and r.qfo else Outcome(r,groups=predicted)
        item, = (v for v in expected if v["endpoint"]==r.name)
        if (any(float(item[k])!=run.summary[k] for k in ("precision","recall","f1","tp","fp","fn"))
                or len(extra)!=int(item["new_pairs"]) or delta!=-int(item["group_delta"])
                or changed.sum()!=int(item["affected"])):
            raise ValueError(("Unexpected original scores",mode,layer,r.name))
        yield dict(mode=mode,layer=layer,endpoint=r.name,**run.summary,added=len(extra),merges=delta)


def opportunity(d,mode,layer,selected,original,candidate,raw):
    g = compact(selected["groups"])
    size,_,_,mask = composition(g,d.sp)
    votes = project(raw,g,original,candidate,mask)
    new,affected,count,joins = graft.extend(g,mask,size,votes,link_rule(mode))
    owner = np.full(len(size),-1,np.int32)
    owner[g] = new
    if np.any(owner[g]!=new) or np.any(owner<0):
        raise ValueError("Lost prior groups")
    extra = np.sort(extra_pairs(d.n,g,new,d.sp,np.flatnonzero(affected)))
    if (len(extra)!=count or np.any(np.diff(extra)<=0)
            or (mode=="phy" and contains(selected["keys"],extra).any())):
        raise ValueError("Non-additive reach")
    output = []
    for ref in d.refs:
        if mode=="phy" and ref.qfo:
            before = Outcome(ref,pairs=selected["keys"])
            after = addition(ref,before,extra)
        else:
            before = Outcome(ref,groups=g)
            after = Outcome(ref,groups=new)
        diff = after.change(before)
        if diff["lost_tp"] or diff["removed_fp"]:
            raise ValueError("Not an additive projection")
        output.append(dict(mode=mode,layer=layer,endpoint=ref.name,added=len(extra),
                      anchors=len(votes["x"]),merges=joins,**after.summary,**diff,**ceiling(ref,before,after.tp)))
    return dict(owner=owner,groups=g,**votes),output


def run(ds,dest):
    validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"inputs"):
        d = Dataset(ds)
        _,seq,can,phy,prior = controls(d)
        evidence,original,bounds = {},[],[]
    for mode,baseline,candidates in (("seq",seq,seq),("phy",phy,can)):
        selected = cache(d,"R135",mode)
        for layer in (0,1):
            name = f"{mode}{layer}"
            with timed(clock,name):
                raw,stamp = read_evidence(d,mode,layer)
                evidence[name] = stamp
                original.extend(check_original(d,mode,baseline,prior[mode],layer,raw))
                data,items = opportunity(d,mode,layer,selected,baseline,candidates,raw)
                bounds.extend(items)
                np.savez_compressed(dest/(name+".npz"),**data)
                print(name,len(data["x"]),items[0]["added"],flush=True)
                del data,raw
    table(dest/"replay.tsv",original)
    table(dest/"capacity.tsv",bounds)
    validate()
    write(dest/"verified.json", dict(dataset=ds,job=os.environ["SLURM_JOB_ID"],clock=clock,
        controls=evidence,code=digest(__file__),source=digest(REC/f"results/R135-{ds}/verified.json"),
        methods={m.__name__:digest(m.__file__) for m in (bridge,graft,screen_graft)},
        files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
