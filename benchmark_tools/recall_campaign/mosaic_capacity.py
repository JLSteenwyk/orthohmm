"""R307. Reference-aided upper bounds, never for inference or selecting partners."""
import os
import sys

import numpy as np

import copy_mosaic as model
from common import REC,read,write,digest,timed
from report import table
from reference import Dataset,contains
from screen_islands import controls
from screen_combine import cache
from screen_conflicts import remove
from scores import Outcome


def opportunities(g,x,y,active,edges):
    n = len(g)
    a,b = g[x].astype(np.int64),g[y].astype(np.int64)
    outside = (a!=b)&(active[a]|active[b])
    neighbor = (active[a]&contains(edges,a*n+b))|(active[b]&contains(edges,b*n+a))
    return {"observed":outside&neighbor,"anywhere":outside}


def run(name,dest):
    model.validate()
    dest.mkdir()
    clock = {}
    parent = REC/f"results/R306-{name}"
    with timed(clock,"inputs"):
        proof = read(parent/"verified.json")
        if (proof["model"]!=digest(model.__file__) or proof["dataset"]!=name or
                any(digest(parent/f)!=s for f,s in proof["files"].items())):
            raise ValueError("Changed R306")
        d = Dataset(name)
        *_,primary,_ = controls(d)
        origin = cache(d,"R135","phy")
        g,native = origin["groups"],origin["keys"]
        with np.load(parent/"opposition.npz") as saved:
            keys = saved["keys"]
            stats = {k:saved[k] for k in model.CHANNELS}
        if not np.array_equal(keys,native[primary[native//d.n]!=primary[native%d.n]]):
            raise ValueError("Different innovations")
        old = [Outcome(r,pairs=native) if r.qfo else Outcome(r,groups=g) for r in d.refs]
    out = []
    with timed(clock,"bound"),np.load(parent/"edges.npz") as edges:
        for tag,active,drop in model.choices(g,keys,origin["islands"],stats):
            if not tag.endswith("_all_any"):
                continue
            channel = tag[0]
            adjacency = edges[channel]
            pred = model.project(primary,g,active)
            for r,before in zip(d.refs,old,strict=True):
                filtered = remove(r,before,drop) if r.qfo else Outcome(r,groups=pred)
                if not filtered.fp<=before.fp:
                    raise ValueError("Not a withdrawal")
                for policy,eligible in opportunities(g,r.x,r.y,active,adjacency).items():
                    available = r.positive&~before.pred&r.eligible&eligible
                    ceiling = Outcome(r,pred=before.pred|available,fp=filtered.fp)
                    if ceiling.score[2]<before.score[2]:
                        raise ValueError("Invalid upper bound")
                    out.append(dict(channel=channel,endpoint=r.name,policy=policy,
                         active=int(active.sum()),candidates=int(available.sum()),
                         removed_fp=len(before.fp-filtered.fp),max_f1=ceiling.score[2],
                         max_gain=ceiling.score[2]-before.score[2]))
        table(dest/"bounds.tsv",out)
    write(dest/"verified.json",dict(dataset=name,job=os.environ["SLURM_JOB_ID"],clock=clock,
          source=digest(__file__),parent=digest(parent/"verified.json"),files={"bounds.tsv":digest(dest/"bounds.tsv")}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
