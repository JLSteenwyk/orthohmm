"""R454. Uncapped reach of descendant blocks; distinguish closure from native calls."""
import os
import sys

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

import lineage_blocks as stage
from common import REC,HERE,digest,write,timed
from flow_capacity import ceiling
from panel import rows
from partial_review import source
from reference import Dataset,contains
from report import table
from scores import Outcome
from screen_combine import cache
from screen_inparalogs import addition
from stress_cli import validate


def load(d,prior):
    folder = REC/f"results/R453-{d.name}"
    row, = (r for r in rows(HERE/"R453_jobs.tsv") if r["dataset"]==d.name)
    meta = source(folder,row["sha256"])
    if meta["code"]!=digest(stage.__file__) or meta["solver"]!=digest(stage.tree_replay.__file__):
        raise ValueError("Wrong block policy")
    with np.load(folder/"evidence.npz") as f:
        z = dict(f)
    keys = z["keys"]
    a,b = np.divmod(keys,d.n)
    keep = prior["groups"][a]!=prior["groups"][b]
    if (np.any(d.sp[a]==d.sp[b]) or np.any(a>=b) or np.any(np.diff(keys)<=0)
            or contains(prior["keys"],keys[keep]).any() or not np.all(np.isfinite(z["raw"]))
            or np.any((z["raw"]<=1.e-10)&(z["centered"]<=1.e-10))):
        raise ValueError("Unusable decisions")
    return {k:v[keep] for k,v in z.items()}


def questions(z):
    a,b = z["raw"]>1.e-10,z["centered"]>1.e-10
    yield "all",a|b
    yield "raw",a
    yield "centered",b
    yield "both",a&b
    yield "one_side",~z["rivals"]
    yield "centered_only",b&~a
    yield "raw_opposed",a&~b&z["rivals"]
    yield "prior",z["prior"]
    yield "novel",~z["prior"]
    yield "block_prior",z["block_prior"]>0
    yield "replicated",z["smaller"]>=2
    yield "expanded",z["larger"]>=2
    yield "block_hit",z["block_direct"]>0
    yield "block_rbh",z["block_rbh"]>0
    yield "block_unanimous",z["block_prior"]==z["members"]
    yield "dual_rbh",a&b&(z["block_rbh"]>0)
    yield "dual_prior",a&b&z["prior"]
    yield "direct",z["direct"]
    yield "reciprocal",z["rbh"]


def partition(g,keys):
    a,b = np.divmod(keys,len(g))
    m = int(g.max())+1
    graph = csr_matrix((np.ones(len(a),bool),(g[a],g[b])),shape=(m,m))
    return connected_components(graph,directed=False)[1][g]


def summarize(d,prior,z):
    for ref in d.refs:
        g = prior["groups"]
        base = Outcome(ref,pairs=prior["keys"]) if ref.qfo else Outcome(ref,groups=g)
        for label,mask in questions(z):
            keys = z["keys"][mask]
            after = addition(ref,base,keys) if ref.qfo else Outcome(ref,groups=partition(g,keys))
            upper = ceiling(ref,base,after.pred)
            change = after.change(base)
            if change["added_tp"]!=upper["available"] or change["lost_tp"] or change["removed_fp"]:
                raise ValueError("Optimistic reach and actual additions differ")
            yield dict(endpoint=ref.name,channel=label,claims=len(keys),edges=len(np.unique(z["edge"][mask])),
                       actual_f1=base.score[2],**upper,**after.summary,**change)


def run(name,dest):
    validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"load"):
        d = Dataset(name)
        prior = cache(d,"R135","phy")
        z = load(d,prior)
    with timed(clock,"outcomes"):
        table(dest/"bounds.tsv",list(summarize(d,prior,z)))
    write(dest/"verified.json",dict(dataset=name,clock=clock,job=os.environ["SLURM_JOB_ID"],
          source=digest(HERE/"R453_jobs.tsv"),code=digest(__file__),
          files={"bounds.tsv":digest(dest/"bounds.tsv")}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
