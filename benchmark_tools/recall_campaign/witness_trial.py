"""R949. Reuse a verified reciprocal graph, then evaluate fixed donor additions."""
import os
import shutil
import sys

import numpy as np

from common import HERE, REC, digest, task_cpus, timed, write
import donor_trial as src
from family_exchange import fingerprint
import path_trial
from report import table
from second_opportunities import verified
from validation_register import records
import witness_model as op


def budget(label,tag):
    if (label!=tag+"-qfo" or task_cpus()!=1 or shutil.disk_usage(REC).free<200*2**30
            or digest(HERE/"DUAL_WITNESSES.md")!=op.LOCK):
        raise ValueError("Allocation or protocol")
    src.src.validate_build()
    dest = REC/"results"/label
    dest.mkdir()
    return dest


def reciprocal(d,proof):
    path,stamp,received = verified("R934",d.name)
    _,base,original = verified("R930",d.name)
    graph, = records("R930_graph",dataset=d.name)
    first, = records("R934_counts",dataset=d.name)
    with np.load(path/"tracks.npz") as f:
        links = f["reciprocal"]
    # The stored list follows taxon order within a query, not gene order.
    top = op.restore(d.sp,np.sort(links))
    ref, = records("R222_ledger",dataset=d.name,mode="phy")
    dist,meta = path_trial.assignment(d,ref)
    leader = fingerprint(top)
    if (not leader==first["leader_hash"]==graph["leader_hash"]
            or not len(links)==int(graph["reciprocal"])==int(first["reciprocal"])
            or fingerprint(links)!=first["contacts"] or not base["hits"]==stamp["hits"]
            or stamp["hits"]["primary"]!=proof["primary"]
            or base["sources"]["distance"]!=fingerprint(dist)
            or base["sources"]["manifest"]!=meta or ref["tree"]!=proof["guide"]
            or stamp["sources"]["genes"]!=proof["genes"]
            or base["sources"]["species"]!=stamp["sources"]["taxonomy"]
            or stamp["sources"]["taxonomy"]!=fingerprint(d.sp)):
        raise ValueError("Graph, guide or index mismatch")
    proof.update(R930=original,R934=received,graph=leader)
    return links,top,dist


def run(label):
    dest = budget(label,"R949")
    clock = {}
    with timed(clock,"read"):
        d,a,b,lca,proof = src.origin()
        links,top,dist = reciprocal(d,proof)
    with timed(clock,"prepare"):
        raw,used,_ = src.op.initial(a,b,d.sp)
        vacant = raw[~used]
        direct = np.intersect1d(vacant,links,assume_unique=True)
        info = op.signals(direct,d.sp,top,dist)
        census = dict(proposals=len(raw),vacant=len(vacant),direct=len(direct),
                      occupied=int(used.sum()),vacancy=fingerprint(vacant),
                      witnesses=fingerprint(info))
        del raw,vacant,links,top
    with timed(clock,"compatibility"):
        sets,history,maximum = op.reduce_sets(a,d.sp,lca,direct,info)
        if tuple(sets)!=op.RULES:
            raise ValueError("Incomplete grid")
        np.savez_compressed(dest/"offers.npz",signals=info,**sets)
        table(dest/"rounds.tsv",history)
    audits,scores,units = [],[],[]
    with timed(clock,"confirmation"):
        old = src.design(a.groups,a.pairs,d.sp)
        for rule,extra in sets.items():
            state = src.op.combine(a,extra,d.sp)
            final = src.design(state.groups,state.pairs,d.sp)
            intra = np.count_nonzero(a.groups[extra//d.n]==a.groups[extra%d.n])
            if (final["groups"]>old["groups"] or final["singletons"]>old["singletons"]
                    or final["calls"]!=len(extra)+old["calls"]):
                raise ValueError("Invalid product")
            audits.append(dict(rule=rule,**census,largest_block=maximum,added=len(extra),within=intra,
                               between=len(extra)-intra,additions=fingerprint(extra),
                               membership=fingerprint(state.groups),pair_hash=fingerprint(state.pairs),
                               **final,**{"old_"+k:v for k,v in old.items()}))
        table(dest/"audit.tsv",audits)
    with timed(clock,"scores"):
        view = src.src.response.dataset(d.name)
        if view.ids!=d.ids or not np.array_equal(view.sp,d.sp):
            raise ValueError("Wrong references")
        for row in audits:
            rule = row["rule"]
            state = src.op.combine(a,sets[rule],d.sp)
            if row["pair_hash"]!=fingerprint(state.pairs):
                raise ValueError("Different product")
            for r in view.refs:
                score,detail = src.src.assess(r,a,state,row["added"])
                scores.append(dict(rule=rule,endpoint=r.name,**score))
                units.extend(dict(rule=rule,endpoint=r.name,**v) for v in detail)
        table(dest/"scores.tsv",scores)
        table(dest/"units.tsv",units)
    if sum(p.stat().st_size for p in dest.iterdir())>384*2**20:
        raise ValueError("Output limit")
    write(dest/"verified.json",dict(dataset=d.name,job=os.environ["SLURM_JOB_ID"],lock=op.LOCK,
          code=digest(__file__),algorithm=digest(op.__file__),prune=digest(src.op.__file__),
          receipts=proof,clock=clock,files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1])
