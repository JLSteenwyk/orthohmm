"""R950. Reproduce eligibility, vetoes and per-unit outcomes before comparing R938."""
import os
import sys

import numpy as np

from common import WORKING, digest, timed, write
import donor_check as read
import donor_trial as donor
from bridge_read import response
from endpoint_tables import values, keyed
from family_exchange import fingerprint
import path_trial
from report import table
from second_opportunities import verified
from validation_register import records
import witness_decode as decode
import witness_trial as src


def clean(d,path,proof):
    _,old,prior = verified("R930",d.name)
    d.checkpoint = d.root/"out"/WORKING/"high_sensitivity_checkpoint"
    batches = path_trial.search(d,old["hits"])
    top,ties,unique = decode.rebuild(d.sp,batches)
    del batches
    census, = records("R930_graph",dataset=d.name)
    if (int(census["tied"])!=ties or int(census["unique"])!=unique or
            fingerprint(top)!=census["leader_hash"] or old["hits"]["primary"]!=proof["primary"]):
        raise ValueError("Different ranking")
    _,_,first = verified("R934",d.name)
    proof.update(R930=prior,R934=first,graph=fingerprint(top))
    if path["receipts"]!=proof or path["lock"]!=src.op.LOCK or path["code"]!=digest(src.__file__) or (
            path["algorithm"]!=digest(src.op.__file__) or path["prune"]!=digest(donor.op.__file__)):
        raise ValueError("Different producer")
    return top


def offerings(d,a,b,proof):
    directory,info,receipt = verified("R938",d.name)
    _,checked,stamp = verified("R939",d.name)
    if (info["sources"]!=proof or info["lock"]!=donor.op.LOCK or checked["prior"]!=receipt
            or checked["code"]!=digest(read.__file__) or info["code"]!=digest(donor.__file__)
            or info["algorithm"]!=digest(donor.op.__file__)):
        raise ValueError("Wrong control")
    with np.load(directory/"sets.npz") as group:
        previous = {k:group[k] for k in group.files}
    read.verify_seeds(a,b,d.sp,previous)
    return previous["slots"],previous["vacant"],stamp


def compare(prior,proposed):
    kept = np.intersect1d(prior,proposed,assume_unique=True)
    old = np.setdiff1d(prior,kept,assume_unique=True)
    extra = np.setdiff1d(proposed,kept,assume_unique=True)
    if len(old)+len(kept)!=len(prior) or len(extra)+len(kept)!=len(proposed):
        raise ValueError("Duplicate or inconsistent counts")
    return dict(before=len(prior),joint=len(kept),only_before=len(old),only_after=len(extra),
                after=len(proposed),extra_hash=fingerprint(extra),only_old_hash=fingerprint(old))


def score(ref,rule,keys,row,unit,previous):
    now,n = read.incidence(ref,keys)
    old,m = previous
    result = read.rates(ref.name,now)
    if (values(row)!=result or n-m!=int(row["added_scored_keys"]) or len(keys)-n!=int(row["unscored"])):
        raise ValueError("Different endpoint score or coverage")
    for j,counts in enumerate(zip(old,now,strict=True)):
        cell = unit[rule,ref.name,str(j)]
        for prefix,x in zip(("old_",""),counts,strict=True):
            if tuple(int(cell[prefix+k]) for k in ("tp","fp","fn"))!=x:
                raise ValueError("Unit disagreement")
    return dict(endpoint=ref.name,scored=n-m,precision=result[0],recall=result[1],f1=result[2])


def check(d,a,lca,data,sizes,slots,control,extra):
    audits = keyed(records("R949_audit"),"rule")
    outcomes = keyed(records("R949_scores"),"rule","endpoint")
    units = keyed(records("R949_units"),"rule","endpoint","unit")
    if len(audits)!=8 or len(outcomes)!=24 or len(units)!=160:
        raise ValueError("Incomplete grid")
    view = response.dataset(d.name)
    if d.ids!=view.ids or not np.array_equal(d.sp,view.sp):
        raise ValueError("Wrong keys")
    prior = {r.name:read.incidence(r,a.pairs) for r in view.refs}
    checks,overlap = [],[]
    for label,added in data.items():
        audit = audits[label,]
        calls = np.union1d(a.pairs,added)
        _,g = np.unique(read.union(a.groups,added),return_inverse=True)
        g = g.reshape(-1)
        within = int((a.groups[added//d.n]==a.groups[added%d.n]).sum())
        fact = dict(direct=len(data["direct"]),vacant=len(slots),vacancy=fingerprint(slots),
                    witnesses=fingerprint(extra),within=within,between=len(added)-within,
                    added=len(added),additions=fingerprint(added),membership=fingerprint(g),
                    pair_hash=fingerprint(calls))
        fields = dict(**fact,**donor.design(g,calls,d.sp),
                      **{"old_"+k:v for k,v in sizes.items()})
        if (len(calls)!=len(a.pairs)+len(added) or any(audit[k]!=str(v) for k,v in fields.items())):
            raise ValueError("Product audit")
        topo = {}
        if label.startswith("pruned_"):
            topo = read.topology(d.sp,calls,added,lca,True)
            overlap.append(dict(rule=label,**compare(control,added)))
        for ref in view.refs:
            result = score(ref,label,calls,outcomes[label,ref.name],units,prior[ref.name])
            checks.append(dict(rule=label,**result,**fact,**topo))
    return checks,overlap


def run(label):
    dest = src.budget(label,"R950")
    clock = {}
    with timed(clock,"read"):
        d,a,b,lca,proof = donor.origin()
        base = donor.design(a.groups,a.pairs,d.sp)
        slots,prior,verify = offerings(d,a,b,proof)
        path,source,receipt = verified("R949",d.name)
    with timed(clock,"ranking"):
        top = clean(d,source,proof)
    with timed(clock,"check_offers"):
        extra,seeds = decode.find(d.sp,lca,top,slots)
        del top
        data = decode.reconstruct(a,d.sp,lca,seeds)
        with np.load(path/"offers.npz") as f:
            if (set(f.files)!=(set(data)|{"signals"}) or not np.array_equal(extra,f["signals"])
                    or not all(np.array_equal(f[name],codes) for name,codes in data.items())):
                raise ValueError("Algorithm disagreement")
    with timed(clock,"check_outcomes"):
        checks,overlap = check(d,a,lca,data,base,slots,prior,extra)
        table(dest/"checks.tsv",checks)
        table(dest/"overlap.tsv",overlap)
    write(dest/"verified.json",dict(dataset=d.name,job=os.environ["SLURM_JOB_ID"],code=digest(__file__),
          reader=digest(decode.__file__),clock=clock,R949=receipt,R939=verify,
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1])
