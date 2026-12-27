"""R938. Apply the preregistered topology checks, then open the QfO references."""
import os
import shutil
import sys

import numpy as np

import bridge_read as src
from common import HERE, PHY, REC, digest, frozen, task_cpus, timed, write
import donor_pruning as op
from exchange_qfo import design
from family_exchange import fingerprint
from report import table
from screen_graft import mapping
from speciation_closure import check_guide
from validation_register import records


def budget(label,step):
    if (label!=step+"-qfo" or task_cpus()!=1 or shutil.disk_usage(REC).free<200*2**30
            or digest(HERE/"DONOR_PRUNING.md")!=op.LOCK):
        raise ValueError("Protocol or available resources")
    src.validate_build()
    dest = REC/"results"/label
    dest.mkdir()
    return dest


def origin():
    d,(a,b),_,_,proof,_ = src.sources()
    d.root = frozen("qfo")
    d.out = src.demand.checked("R812")/"out"
    stamp, = records("R222_ledger",dataset=d.name,mode="phy")
    tree = d.out/PHY/"species_tree.rooted.nwk"
    if digest(tree)!=proof["guide"] or proof["guide"]!=stamp["tree"]:
        raise ValueError("Different frozen guide")
    lca = mapping(d)
    check_guide(lca,int(d.sp.max())+1)
    proof["lca"] = fingerprint(lca)
    return d,a,b,lca,proof


def run(label):
    dest = budget(label,"R938")
    clock = {}
    with timed(clock,"read"):
        d,a,b,lca,proof = origin()
    with timed(clock,"selection"):
        saved,history,census = op.fixed(a,b,d.sp,lca)
        np.savez_compressed(dest/"sets.npz",**saved)
        if (dest/"sets.npz").stat().st_size>384*2**20:
            raise ValueError("Storage limit")
        table(dest/"rounds.tsv",history)
    before = design(a.groups,a.pairs,d.sp)
    audits,scores,units = [],[],[]
    with timed(clock,"verification"):
        for rule,added in saved.items():
            state = op.combine(a,added,d.sp)
            final = design(state.groups,state.pairs,d.sp)
            inside = np.count_nonzero(a.groups[added//d.n]==a.groups[added%d.n])
            if (final["groups"]>before["groups"] or final["singletons"]>before["singletons"] or
                    final["calls"]-before["calls"]!=len(added)):
                raise ValueError("Coverage mismatch")
            audits.append(dict(rule=rule,**census,added=len(added),within=inside,between=len(added)-inside,
                               additions=fingerprint(added),membership=fingerprint(state.groups),
                               pair_hash=fingerprint(state.pairs),**final,**{"old_"+k:v for k,v in before.items()}))
    with timed(clock,"scoring"):
        view = src.response.dataset(d.name)
        if d.ids!=view.ids or not np.array_equal(d.sp,view.sp):
            raise ValueError("Different input")
        for audit in audits:
            rule = audit["rule"]
            state = op.combine(a,saved[rule],d.sp)
            if fingerprint(state.pairs)!=audit["pair_hash"]:
                raise ValueError("Different intervention")
            for ref in view.refs:
                summary,detail = src.assess(ref,a,state,audit["added"])
                scores.append(dict(rule=rule,endpoint=ref.name,**summary))
                units.extend(dict(rule=rule,endpoint=ref.name,**part) for part in detail)
    for key,data in (("audit",audits),("scores",scores),("units",units)):
        table(dest/(key+".tsv"),data)
    write(dest/"verified.json",dict(dataset=d.name,job=os.environ["SLURM_JOB_ID"],lock=op.LOCK,
          code=digest(__file__),algorithm=digest(op.__file__),sources=proof,clock=clock,
          files={f.name:digest(f) for f in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1])
