"""R460. Recompute the nominated projected pairs from each real tree and HMM hit graph."""
import os
import sys

import numpy as np
from numba import set_num_threads

import lineage_transfer as selected
from common import REC,HERE,digest,timed,write,task_cpus
from panel import rows
from report import table
from reference import Dataset
from screen_combine import cache
from scores import Outcome

stage = selected.stage
recipe = selected.recipe


def full(d,graph,g):
    order = stage.guide.postorder(graph["lca"],int(d.sp.max())+1)
    path,depth = selected.prev.predecessor.paths(d,graph["lca"])
    parts,records = [],[]
    stream = stage.tree_replay.forest(d.name,graph,d.names,depth)
    for meta,tree,_,genes,old in stream:
        root = REC/f"results/{meta['tag']}-{d.name}"
        data = selected.family(d,root,meta["index"],genes,tree,old,graph,g,order,path)
        card = dict(source=meta["tag"],index=meta["index"],pairs=len(old),anchor=0,lineage=0)
        if data is not None:
            parts.append(data)
            card.update(anchor=int(data["a"].sum()),lineage=int(data["l"].sum()))
        records.append(card)
    return selected.resolve(g,d.sp,parts),records


def run(name,dest):
    stamp = selected.lock()
    set_num_threads(task_cpus())
    dest.mkdir()
    clock = {}
    with timed(clock,"direct_inputs"):
        d = stage.Input(name)
        d.names = list(d.ids)
        sha,z = stage.guide.inputs(name)
        current = cache(d,"R135","phy")
        if not np.array_equal(d.sp,z["sp"]):
            raise ValueError("Incorrect genes")
    g = current["groups"]
    with timed(clock,"direct_calls"):
        (new,extra,count,lineage),inventory = full(d,z,g)
        np.savez_compressed(dest/"calls.npz",groups=new,extra=extra,lineage=lineage)
        table(dest/"inventory.tsv",inventory)
    with timed(clock,"independent_screen"):
        earlier,blocks = recipe.prepare(d,current)
        match = next(t for t in recipe.tiers(earlier,blocks) if t[0]==selected.POLICY)
        _,keys,n,_ = match
        predicted,links,joins = recipe.projection(g,d.sp,keys)
        if (count!=joins or not np.array_equal(new,predicted) or not np.array_equal(extra,links) or
                not np.array_equal(np.intersect1d(keys[n:],links),lineage)):
            raise ValueError("Wrong A+L decisions")
        scores = []
        panel = Dataset(name)
        calls = np.sort(np.r_[current["keys"],extra])
        if np.any(np.diff(calls)<=0):
            raise ValueError("Overlapping calls")
        for ref in panel.refs:
            effect = Outcome(ref,pairs=calls) if ref.qfo else Outcome(ref,groups=new)
            control, = (r for r in rows(HERE/"R457_scores.tsv") if
                    r["experiment"]==selected.POLICY and r["endpoint"]==ref.name)
            if (len(extra)!=int(control["extra_pairs"]) or count!=int(control["joins"]) or
                    any(float(control[k])!=v for k,v in effect.summary.items())):
                raise ValueError("Different reference scores")
            scores.append(dict(endpoint=ref.name,joins=count,extra=len(extra),lineage=len(lineage),
                               **effect.summary))
        table(dest/"scores.tsv",scores)
    write(dest/"verified.json",dict(dataset=name,clock=clock,job=os.environ["SLURM_JOB_ID"],choice=stamp,
          input=sha,code=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
