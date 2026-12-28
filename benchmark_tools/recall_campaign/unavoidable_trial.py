"""R995. Bound impossible contacts, then test a predeclared order of withdrawal."""
import os
import shutil
import sys

import numpy as np

from common import HERE, REC, digest, task_cpus, timed, write
import donor_trial as src
from family_exchange import fingerprint
from report import table
from second_opportunities import verified
import unavoidable as op
import witness_check as previous


def budget(label,run):
    if (label!=run+"-qfo" or digest(HERE/"UNAVOIDABLE.md")!=op.LOCK or task_cpus()!=1 or
            shutil.disk_usage(REC).free<=200*2**30):
        raise ValueError("Resources or preregistration")
    src.src.validate_build()
    dest = REC/"results"/label
    dest.mkdir()
    return dest


def inputs():
    d,a,b,lca,proof = src.origin()
    slots,prior,read = previous.offerings(d,a,b,proof)
    path,producer,parent = verified("R949",d.name)
    _,check,stamp = verified("R950",d.name)
    if (check["R949"]!=parent or check["R939"]!=read or producer["lock"]!=previous.src.op.LOCK
            or producer["code"]!=digest(previous.src.__file__) or check["code"]!=digest(previous.__file__)
            or any(producer["receipts"][k]!=v for k,v in proof.items())):
        raise ValueError("Control lineage")
    with np.load(path/"offers.npz") as f:
        data = {k:f[k] for k in ("clear","one","quartet")}
    return d,a,lca,slots,prior,data,dict(R939=read,R950=stamp,source=proof)


def finish(dest,metadata):
    files = {p.name:digest(p) for p in dest.iterdir()}
    if sum(p.stat().st_size for p in dest.iterdir())>=512*2**20:
        raise ValueError("Storage limit")
    write(dest/"verified.json",dict(dataset="qfo",job=os.environ["SLURM_JOB_ID"],
          lock=op.LOCK,files=files,**metadata))


def run(label):
    dest = budget(label,"R995")
    clock = {}
    with timed(clock,"read"):
        d,a,lca,slots,prior,evidence,source = inputs()
        tiers = op.levels(slots,evidence)
    with timed(clock,"selection"):
        sets,steps,causes = op.select(a,d.sp,lca,slots,tiers)
        if len(np.setdiff1d(prior,sets["envelope"])):
            raise ValueError("Bound excludes a previous solution")
        np.savez_compressed(dest/"offers.npz",steps=steps,causes=causes,tiers=tiers,**sets)
        table(dest/"rounds.tsv",op.history(steps,causes,tiers))
    audits,scores,units = [],[],[]
    with timed(clock,"confirmation"):
        before = src.design(a.groups,a.pairs,d.sp)
        for rule,added in sets.items():
            state = src.op.combine(a,added,d.sp)
            after = src.design(state.groups,state.pairs,d.sp)
            if (after["groups"]>before["groups"] or after["singletons"]>before["singletons"] or
                    after["calls"]-before["calls"]!=len(added)):
                raise ValueError("Missing pairs or inappropriate groups")
            n = np.count_nonzero(a.groups[added//d.n]==a.groups[added%d.n])
            audits.append(dict(rule=rule,slots=len(slots),offers=fingerprint(slots),tiers=fingerprint(tiers),
                               added=len(added),within=n,between=len(added)-n,additions=fingerprint(added),
                               membership=fingerprint(state.groups),pair_hash=fingerprint(state.pairs),
                               **after,**{"old_"+k:v for k,v in before.items()}))
        table(dest/"audit.tsv",audits)
    with timed(clock,"score"):
        view = src.src.response.dataset(d.name)
        if d.ids!=view.ids or not np.array_equal(view.sp,d.sp):
            raise ValueError("Wrong references")
        for entry in audits:
            name = entry["rule"]
            state = src.op.combine(a,sets[name],d.sp)
            if entry["pair_hash"]!=fingerprint(state.pairs):
                raise ValueError("Different intervention")
            for ref in view.refs:
                score,rows = src.src.assess(ref,a,state,len(sets[name]))
                scores.append(dict(rule=name,endpoint=ref.name,**score))
                units.extend(dict(rule=name,endpoint=ref.name,**row) for row in rows)
        table(dest/"scores.tsv",scores)
        table(dest/"units.tsv",units)
    finish(dest,dict(code=digest(__file__),operator=digest(op.__file__),graph=digest(op.graph.__file__),
                     sources=source,clock=clock))


if __name__=="__main__":
    run(sys.argv[1])
