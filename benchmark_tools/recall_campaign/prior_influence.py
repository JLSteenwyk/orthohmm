"""R576. Rebuild and perturb groups from primary or already available targeted scores."""
import os
import sys

import numpy as np

import screen_influence as si
from common import REC, WORKING, digest, read, timed, write, labels, read_groups
from report import table
from screen_sparse import read_extra
from teacher_data import Input

pi,ti = si.pi,si.ti


def combined(initial,extra):
    if len(initial)!=3 or len(extra)!=3 or len({len(x) for x in extra})!=1:
        raise ValueError("Wrong input channel")
    return tuple(np.concatenate((left,right)) for left,right in zip(initial,extra,strict=True))


def rebuild(mode,sp,previous,can,g,hits):
    raw = ti.bridge.direct(previous,previous,sp,hits,allow_multiple=True)
    if mode=="phy":
        full = np.bincount(can)[can]==np.bincount(previous)[previous]
        use = full[raw["x"]]&full[raw["y"]]
        raw = {k:v[use] for k,v in raw.items()}
    elif mode!="seq":
        raise ValueError(mode)
    size,_,_,mask = ti.composition(g,sp)
    votes = ti.project(raw,g,previous,can,mask)
    new,_,count,merges = ti.graft.extend(g,mask,size,votes,ti.link_rule(mode))
    owner = np.full(len(size),-1,np.int32)
    owner[g] = new
    if np.any(owner<0) or np.any(owner[g]!=new):
        raise ValueError("Changed baseline partition")
    return dict(owner=owner,groups=g,**votes),dict(added=count,joins=merges,contacts=len(votes["x"]))


def verify(new,archived):
    if set(new)!=set(archived) or any(not np.array_equal(new[k],v) for k,v in archived.items()):
        raise ValueError("Changed primary evidence")


def influence(mode,votes,alt,sp,scope):
    if scope not in {"primary","targeted","rank1"}:
        raise ValueError("Unknown channel")
    if not len(votes["x"]):
        if not np.array_equal(votes["owner"],np.arange(len(alt))):
            raise ValueError("Changed group without votes")
        return {"full.only":votes["owner"]},[]
    features,measure = pi.pg.sample(mode,votes,alt,sp)
    roster = pi.alternatives(features,votes["owner"],alt,int(sp.max())+1)
    kept = {name:owner for name,owner in roster if scope!="primary" or name.endswith(".only")}
    return kept,measure


def source(d):
    r = REC/f"results/R001-{d.name}"
    if digest(r/"seq.npy")!=read(r/"replay.json")["files"]["seq.npy"]:
        raise ValueError("Changed Seq control")
    seq = np.load(r/"seq.npy")
    phy = labels(read_groups(d.out/"orthohmm_orthogroups.txt",d.ids,named=True),d.n)
    root = d.out/WORKING/"high_sensitivity_checkpoint"
    initial = tuple(np.load(root/f"hit_{field}.npy",mmap_mode="r") for field in ("queries","targets","scores"))
    targeted = read_extra(d,"R053")
    if not (targeted["representative"]<3).all():
        raise ValueError("Incorrect secondary nomination")
    return seq,phy,initial,tuple(targeted[k] for k in ("x","y","score"))


def run(ds,dest):
    ti.validate()
    dest.mkdir()
    clock,changes,census = {},[],[]
    with timed(clock,"read"):
        d = Input(ds)
        seq,phy,initial,targeted = source(d)
        stamp = digest(REC/f"results/R570b-{ds}/verified.json")
    for domain in ("primary","targeted"):
        hits = initial if domain=="primary" else combined(initial,targeted)
        for mode,prior,candidates in (("seq",seq,seq),("phy",phy,d.can)):
            name = mode+"_"+domain
            with timed(clock,name):
                archived = ti.cache(d,"R570b",mode+"0")
                g = archived["groups"]
                projected,metrics = rebuild(mode,d.sp,prior,candidates,g,hits)
                if domain=="primary":
                    verify(projected,archived)
                versions,records = influence(mode,projected,archived["owner"],d.sp,domain)
                if len(versions)!=(4 if domain=="primary" else 8):
                    raise ValueError("Incomplete intervention panel")
                changes.extend(dict(domain=domain,**r) for r in records)
                census.append(dict(mode=mode,domain=domain,records=len(hits[0]),**metrics))
                np.savez_compressed(dest/(name+".npz"),**versions)
                np.savez_compressed(dest/(name+"_votes.npz"),**projected)
                print(name,metrics,flush=True)
    table(dest/"changes.tsv",changes)
    table(dest/"census.tsv",census)
    ti.validate()
    write(dest/"verified.json",dict(dataset=ds,job=os.environ["SLURM_JOB_ID"],clock=clock,
        source=stamp,secondary=digest(REC/f"results/R053-{ds}/verified.json"),code=digest(__file__),
        method=digest(pi.pg.__file__),partition=digest(pi.__file__),
        files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
