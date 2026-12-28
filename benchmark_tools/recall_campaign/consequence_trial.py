"""R1000. Propagate only necessary implications, then assess the resulting sets."""
import os
import shutil
import sys

import numpy as np

import bridge_read as scorer
from common import HERE, REC, digest, task_cpus, timed, write
import consequences as op
from exchange_qfo import design
from family_exchange import fingerprint
from report import table
from second_opportunities import verified
import unavoidable_check as check
import unavoidable_trial as src
from validation_register import records


def budget(label,run):
    if (label!=run+"-qfo" or task_cpus()!=1 or digest(HERE/"SUPPORTED_COMPLETION.md")!=op.LOCK
            or shutil.disk_usage(REC).free<=200*2**30):
        raise ValueError("Protocol or allocation")
    scorer.validate_build()
    dest = REC/"results"/label
    dest.mkdir()
    return dest


def finish(dest,**evidence):
    if sum(p.stat().st_size for p in dest.iterdir())>=512*2**20:
        raise ValueError("Storage")
    write(dest/"verified.json",dict(dataset="qfo",job=os.environ["SLURM_JOB_ID"],lock=op.LOCK,
          files={p.name:digest(p) for p in dest.iterdir()},**evidence))


def sources():
    d,a,lca,slots,_,evidence,original = src.inputs()
    base,prior,key = verified("R995",d.name)
    _,trace,proof = verified("R996",d.name)
    if (trace["R995"]!=key or trace["code"]!=digest(check.__file__)
            or trace["walks"]!=digest(check.explicit.__file__) or prior["sources"]!=original
            or prior["code"]!=digest(src.__file__) or prior["operator"]!=digest(src.op.__file__)
            or prior["lock"]!=src.op.LOCK or prior["graph"]!=digest(op.graph.__file__)):
        raise ValueError("Different intermediate or verification")
    with np.load(base/"offers.npz") as f:
        upper = f["tiered"]
        if not np.array_equal(upper,slots[f["steps"][2]==0]):
            raise ValueError("Not the same offers")
    path,_,witness = verified("R949",d.name)
    with np.load(path/"offers.npz") as f:
        direct = f["direct"]
    if not np.array_equal(np.intersect1d(direct,evidence["clear"]),evidence["clear"]):
        raise ValueError("Not nested")
    rows = records("R996_checks",rule="tiered")
    if (len(rows)!=3 or any(r["additions"]!=fingerprint(upper) or r["checked"]!=str(len(upper))
            or r["incompatible"]!="0" for r in rows)):
        raise ValueError("Not verified")
    return d,a,lca,upper,direct,evidence,dict(R995=key,R996=proof,R949=witness,inputs=original)


def generate(d,a,upper,sets):
    before = design(a.groups,a.pairs,d.sp)
    audit = []
    for name,extra in sets.items():
        state = op.graph.combine(a,extra,d.sp)
        after = design(state.groups,state.pairs,d.sp)
        if (after["groups"]>before["groups"] or after["singletons"]>before["singletons"]
                or after["calls"]-before["calls"]!=len(extra)):
            raise ValueError("Not an additive product")
        inside = np.count_nonzero(a.groups[extra//d.n]==a.groups[extra%d.n])
        audit.append(dict(rule=name,upper=len(upper),source=fingerprint(upper),added=len(extra),within=inside,
                          between=len(extra)-inside,additions=fingerprint(extra),
                          membership=fingerprint(state.groups),pair_hash=fingerprint(state.pairs),
                          **after,**{"old_"+k:v for k,v in before.items()}))
    return audit


def run(label):
    dest = budget(label,"R1000")
    clock = {}
    with timed(clock,"read"):
        d,a,lca,upper,direct,evidence,proof = sources()
        seeds = np.array([np.isin(upper,evidence[k],assume_unique=True) for k in op.SOURCES])
        opposed = np.isin(upper,direct,assume_unique=True)&~seeds[0]
    with timed(clock,"propagate"):
        sets,step,why,veto,log = op.compute(a,d.sp,lca,upper,seeds,opposed)
        if tuple(sets)!=op.RULES:
            raise ValueError("Rule order")
        np.savez_compressed(dest/"products.npz",step=step,why=why,veto=veto,**sets)
        table(dest/"rounds.tsv",log)
        audit = generate(d,a,upper,sets)
        table(dest/"audit.tsv",audit)
    with timed(clock,"score"):
        view = scorer.response.dataset(d.name)
        if d.ids!=view.ids or not np.array_equal(view.sp,d.sp):
            raise ValueError("Different QfO inputs")
        scores,units = [],[]
        for row in audit:
            name = row["rule"]
            state = op.graph.combine(a,sets[name],d.sp)
            if row["pair_hash"]!=fingerprint(state.pairs):
                raise ValueError("Different product")
            for ref in view.refs:
                summary,detail = scorer.assess(ref,a,state,row["added"])
                scores.append(dict(rule=name,endpoint=ref.name,**summary))
                units.extend(dict(rule=name,endpoint=ref.name,**v) for v in detail)
        table(dest/"scores.tsv",scores)
        table(dest/"units.tsv",units)
    finish(dest,code=digest(__file__),algorithm=digest(op.__file__),sources=proof,clock=clock)


if __name__=="__main__":
    run(sys.argv[1])
