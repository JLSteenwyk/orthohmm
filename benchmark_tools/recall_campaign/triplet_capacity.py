"""R551. Measure how much room for recovery guide-conflicting triples expose."""
import os
import sys

import numpy as np

import species_triplets as trips
from common import HERE, REC, digest, read, timed, write
from flow_capacity import ceiling
from panel import rows
from reference import Dataset
from report import table
from scores import Outcome
from screen_combine import cache
from screen_inparalogs import addition


def groups(a, n):
    i, j = np.minimum(a[:,1], a[:,2]), np.maximum(a[:,1], a[:,2])
    if np.any(i < 0) or np.any(i >= j) or np.any(j >= 2*n):
        raise ValueError("Invalid module identifier")
    return i*(2*n) + j


def joins(a, scope, n):
    # Take the entire disjoint module pair even if only one of its dyads
    # has a witness. Opposite orders of sister modules have the same key.
    valid = a[:,3] != 0
    scope = valid & scope
    t = groups(a[valid], n)
    result = np.zeros(len(a),bool)
    result[valid] = np.isin(t, np.unique(t[scope[valid]]), kind="sort")
    return result


def missing_sets(a,n):
    clash = (a[:,6]+a[:,7]) > 0
    clean = clash & (a[:,5]==0)
    both = (a[:,6]>0) & (a[:,7]>0)
    disjoint = a[:,3] != 0
    alone = a[:,4] != 0
    yield "all",np.ones(len(a),bool)
    yield "conflict",clash
    yield "unopposed",clean
    yield "multi_taxon",a[:,10]+a[:,11]>=2
    yield "both",both
    yield "alone",alone
    yield "alone_conflict",alone & clash
    yield "alone_unopposed",alone & clean
    yield "disjoint",disjoint
    yield "disjoint_conflict",disjoint & clash
    yield "disjoint_unopposed",disjoint & clean
    yield "alone_or_disjoint",alone | disjoint
    for name,mask in (("conflict",clash),("unopposed",clean),("both",both)):
        yield "joined_"+name, joins(a,mask,n)


def existing_sets(roles):
    near,far = roles[:,1]>0, roles[:,2]>0
    yield "conflict",near | far
    yield "near_only",near & ~far
    yield "far_only",far & ~near
    yield "both",near & far
    yield "no_agreement",(near | far)&(roles[:,0]==0)
    yield "far_no_agreement",far & ~near & (roles[:,0]==0)


def verified(d):
    src = REC/f"results/R550-{d.name}"
    graph = REC/f"results/R548-{d.name}"
    note = read(src/"verified.json")
    if (note["dataset"] != d.name or note["code"] != digest(trips.__file__)
            or note["source"] != digest(graph/"verified.json")
            or read(graph/"verified.json")["source"] != digest(REC/f"results/R135-{d.name}/phy.npz")
            or any(digest(src/f)!=v for f,v in note["files"].items())):
        raise ValueError("Unverified triple data")
    old = cache(d,"R135","phy")
    data = cache(d,"R550","roles")
    base = {}
    for ref in d.refs:
        actual = Outcome(ref,pairs=old["keys"])
        row, = (r for r in rows(HERE/"R492_audit.tsv") if r["arm"]=="recovery"
                and r["mode"]=="phy" and r["endpoint"]==ref.name)
        if any(float(row[k])!=actual.summary[k] for k in ("tp","fp","fn","precision","recall","f1")):
            raise ValueError("R492 disagreement")
        base[ref.name] = actual
    return old,data,base


def run(ds,dest):
    if ds != "qfo":
        raise ValueError("Native-pair benchmarks only")
    dest.mkdir()
    clock = {}
    with timed(clock,"input"):
        d = Dataset(ds)
        old,data,base = verified(d)
    with timed(clock,"missing"):
        out = []
        missing = data["missing"]
        for label,mask in missing_sets(missing,d.n):
            keys = missing[mask,0]
            for ref in d.refs:
                before = base[ref.name]
                after = addition(ref,before,keys)
                changes = after.change(before)
                upper = ceiling(ref,before,after.tp)
                if upper["available"] != changes["added_tp"]:
                    raise ValueError("Ceiling disagreement")
                out.append(dict(endpoint=ref.name,scope=label,extra=len(keys),
                                **changes,**after.summary,**upper))
        table(dest/"capacity.tsv",out)
    with timed(clock,"native"):
        risk = []
        for label,mask in existing_sets(data["existing"]):
            keys = old["keys"][mask]
            for ref in d.refs:
                before = base[ref.name]
                active = Outcome(ref,pairs=keys)
                if active.fp - before.fp or np.any(active.tp & ~before.tp):
                    raise ValueError("Unexpected prediction")
                drop = Outcome(ref,pred=before.pred & ~active.pred,fp=before.fp-active.fp)
                risk.append(dict(endpoint=ref.name,scope=label,in_scope=len(keys),
                                 **drop.change(before),**drop.summary))
        table(dest/"risk.tsv",risk)
    write(dest/"verified.json",dict(dataset=ds,job=os.environ["SLURM_JOB_ID"],clock=clock,
          code=digest(__file__),source=digest(REC/f"results/R550-{ds}/verified.json"),
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
