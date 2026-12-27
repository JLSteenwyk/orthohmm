"""R598. Audit unlabelled nominations against directed scores; attribution after scoring."""
import os
import sys

import numpy as np

import relay_search as search
from common import HERE, REC, digest, read, timed, write
from panel import rows
from report import table
from stages import checked

rc,vs = search.rc,search.vs
pair = rc.pair


def oriented(n,t,e):
    k = t["x"].astype(np.int64)*n+t["y"]
    a = e["keys"]
    i = np.searchsorted(a,k)
    active = (i<len(a))&(a[np.minimum(i,len(a)-1)]==k) if len(a) else np.zeros(len(k),bool)
    u = i[active]
    x,y = t["x"][active],t["y"][active]
    size = t["lengths"]
    norm = t["raw"][active]/np.sqrt(size[x].astype(float)*size[y])
    if (not np.array_equal(e["evalue"][u],t["evalue"][active]) or
        not np.array_equal(e["score"][u],norm) or np.any(t["found"][active]>0)):
        raise ValueError("Changed HMM evidence")
    h = len(k)//2
    if (not np.array_equal(t["x"][:h],t["y"][h:]) or
        not np.array_equal(t["y"][:h],t["x"][h:]) or
        not np.array_equal(active[:h],active[h:]) or np.any(np.diff(k[:h])<=0)):
        raise ValueError("Unpaired directions")
    sig = active & (t["evalue"]<1e-4)
    rank0,rank1 = np.zeros((2,h),np.int8)
    b = active[:h]
    f = np.searchsorted(e["undirected"],k[:h][b])
    if not np.array_equal(e["undirected"][f],k[:h][b]):
        raise ValueError("Changed pair index")
    rank0[b],rank1[b] = e["ranks"][f].T
    return dict(proposed=b,passed=sig[:h]|sig[h:],two_pass=sig[:h]&sig[h:],
                mutual=(rank0>0)&(rank1>0),first=(rank0==1)|(rank1==1))


def overlaps(d,e):
    known = {}
    totals = []
    for name,f in (("R011","novel.npz"),("R053","novel.npz"),("R185","hits.npz")):
        folder,_ = rc.prior(name,d.name)
        with np.load(folder/f) as old:
            common = vs.verify_overlap(d.n,e,old)
        if np.any(e["evalue"][common]>=1e-4):
            raise ValueError("Loss of significance in "+name)
        known[name] = mask = np.zeros(len(e["keys"]),bool)
        mask[common] = True
        if name=="R053" and not np.array_equal(mask,e["old"]):
            raise ValueError("Different R053 overlap")
        totals.append(dict(source=name,scored=len(mask),passing=int((e["evalue"]<1e-4).sum()),
                           matches=int(mask.sum())))
    any_prior = np.logical_or.reduce(list(known.values()))
    totals.append(dict(source="union",scored=len(any_prior),passing=totals[0]["passing"],
                        matches=int(any_prior.sum())))
    return totals


def diagnose(d,c,t,relay):
    supplementary,_ = rc.supplemental(d,t)
    result = []
    control = pair.strata.controls(d)
    native = pair.native(d) if d.name=="qfo" else None
    old = {k:pair.cache(d,"R135",k) for k in ("seq","phy")}
    claimed = {(r["endpoint"],r["mode"]):r for r in rows(HERE/"R330_scores.tsv") if r["dataset"]==d.name}
    expected = {(r["endpoint"],r["scope"],r["channel"]):r for r in rows(HERE/"R596_support.tsv") if r["dataset"]==d.name}
    n = len(relay["passed"])
    keys = t["x"][:n].astype(np.int64)*d.n+t["y"][:n]
    for r in d.refs:
        x,y = r.x,r.y
        idx = np.searchsorted(keys,r.keys)
        if not np.array_equal(keys[idx],r.keys):
            raise ValueError("Invalid probe keys")
        f = rc.collapse(t,supplementary,idx,n)
        out = c.can[x]!=c.can[y]
        same = c.pre[x]==c.pre[y]
        passed = relay["passed"][idx]
        if np.any(passed&~f["recoverable"]):
            raise ValueError("Outside reach")
        for mode,arm in old.items():
            if r.qfo and mode=="phy":
                oh,of = pair.Outcome(r,pairs=arm["keys"]),pair.Outcome(r,pairs=native)
            else:
                oh = pair.Outcome(r,groups=arm["groups"])
                label = "OF3_MCL" if mode=="seq" else "OF3_Orthogroups"
                of = pair.Outcome(r,groups=control[label])
            for scope,take in rc.rs.masks(r,oh,of,claimed.pop((r.name,mode))):
                novel = passed & take & f["after_prior"]
                new = novel & f["after_all"]
                if mode=="phy":
                    for s,z in (("after_prior",novel),("after_all",new)):
                        claimed_n = int(expected[r.name,scope,s]["cross_eligible"])
                        if np.sum(z&r.eligible)>claimed_n:
                            raise ValueError("Exceeds opportunity")
                result.append(dict(endpoint=r.name,mode=mode,scope=scope,total=int(take.sum()),
                      nominated=int((take&relay["proposed"][idx]).sum()),
                      significant=int((take&passed).sum()),after_targeted=int(novel.sum()),
                      first=int((novel&relay["first"][idx]).sum()),
                      reciprocal_proposal=int((novel&relay["mutual"][idx]).sum()),
                      both_pass=int((novel&relay["two_pass"][idx]).sum()),
                      outside_candidate=int((novel & out).sum()),
                      outside_parent=int((novel & ~same).sum()),
                      after_all=int(new.sum()),after_all_outside=int((new&out).sum())))
    return result


def run(ds,dest):
    vs.validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"input"):
        d,c = pair.Dataset(ds),pair.Input(ds)
        folder,proof = rc.prior("R597",ds)
        root = REC/f"results/R003-{ds}"
        t = checked(root,"trace.npz","trace")
        if (d.ids!=c.ids or not np.array_equal(d.sp,c.sp) or
            read(root/"verified.json")["checkpoint"]!=read(folder/"verified.json")["primary"]):
            raise ValueError("Different gene order")
        with np.load(folder/"rescored.npz") as data:
            e = dict(data)
    with timed(clock,"verify"):
        relay = oriented(d.n,t,e)
        sources = overlaps(d,e)
        table(dest/"overlap.tsv",sources)
        print(sources,flush=True)
    with timed(clock,"diagnose"):
        result = diagnose(d,c,t,relay)
        table(dest/"reach.tsv",result)
    write(dest/"verified.json",dict(dataset=ds,clock=clock,job=os.environ["SLURM_JOB_ID"],
         parent=proof,code=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
