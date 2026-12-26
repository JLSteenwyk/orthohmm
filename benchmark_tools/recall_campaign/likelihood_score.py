"""R390. Agreement with native orthology after changing only tree inference."""
import os
import sys

import numpy as np
from common import REC, HERE, digest, timed, write
from panel import rows
from partial_review import source
from reference import Dataset, contains
from report import table
from screen_combine import cache
from screen_inparalogs import addition
from flow_capacity import ceiling
from scores import Outcome
from stress_cli import validate


def channels(forest, native):
    fam, a, b = (forest[k] for k in ("family","control","alternative"))
    n = len(fam)
    for keys in (a,b,native):
        if (np.any(np.diff(keys)<=0) or np.any(keys//n >= keys%n)
                or np.any(keys<0) or np.any(keys>=n*n)):
            raise ValueError("Bad key space")
    if any(np.any((fam[k//n]<0) | (fam[k//n]!=fam[k%n])) for k in (a,b)):
        raise ValueError("Different parents")
    parent = fam[native//n]
    retained = native[(parent>=0) & (parent==fam[native%n])]
    old = a[~contains(native,a)]
    new = b[~contains(native,b)]
    shared = np.intersect1d(old,new,assume_unique=True)
    union = np.union1d(old,new)
    if len(shared)+len(union)!=len(old)+len(new):
        raise ValueError("Inconsistent calls")
    yield "fasttree", old
    yield "iqtree", new
    yield "either", union
    yield "both", shared
    yield "fasttree_only", old[~contains(shared,old)]
    yield "iqtree_only", new[~contains(shared,new)]
    ah = a[forest["control_high"]]
    bh = b[forest["alternative_high"]]
    yield "both_high", shared[contains(ah,shared) & contains(bh,shared)]
    reject = np.zeros(n,bool)
    for tag, support, calls in (("iqtree",b,new),("fasttree",a,old)):
        missing = retained[~contains(support,retained)]
        bad = np.zeros(n,bool)
        bad[missing//n] = bad[missing%n] = True
        reject |= bad
        yield tag+"_supported", calls[~(bad[calls//n]|bad[calls%n])]
    yield "both_supported", shared[~(reject[shared//n]|reject[shared%n])]


def run(dest, parent, stamp):
    validate()
    path = REC/("results/"+parent)
    proof = source(path, stamp)
    if proof["code"]!=digest(HERE/"likelihood_reconcile.py"):
        raise ValueError("Incompatible reconciliation")
    meta = list(rows(path/"families.tsv"))
    if not all(r["matched"]=="True" for r in meta):
        raise ValueError("Control drift")
    clock = {}
    dest.mkdir()
    with timed(clock,"load"):
        d = Dataset("qfo")
        g = cache(d,"R135","phy")
        with np.load(path/"forest.npz") as data:
            forest = dict(data)
        if len(forest["family"])!=d.n or len(forest["control"])!=sum(
            int(r["fasttree"]) for r in meta if r["complete"]=="True"):
            raise ValueError("Unverified tree coverage")
        base = {r.name:Outcome(r,pairs=g["keys"]) for r in d.refs}
        before = {r["endpoint"]:r for r in rows(HERE/"R135_scores.tsv") if r["mode"]=="phy"}
        for k,prior in base.items():
            if any(float(before[k][m])!=u for m,u in prior.summary.items() if u is not None):
                raise ValueError("Different reference: "+k)
    with timed(clock,"channels"):
        measures = []
        for tag,extra in channels(forest,g["keys"]):
            if np.any(d.sp[extra//d.n]==d.sp[extra%d.n]):
                raise ValueError("Within-species calls")
            for ref in d.refs:
                prior = base[ref.name]
                after = addition(ref,prior,extra)
                change = after.change(prior)
                hi = ceiling(ref,prior,contains(extra,ref.keys))
                if (hi["available"]!=change["added_tp"] or change["lost_tp"] or change["removed_fp"]):
                    raise ValueError("Error accounting failed")
                measures.append(dict(arm=tag,endpoint=ref.name,extra=len(extra),
                           eligible=len(meta),**after.summary,**change,**hi))
    table(dest/"scores.tsv", measures)
    write(dest/"verified.json",dict(dataset="qfo",parent=stamp,code=digest(__file__),
          job=os.environ["SLURM_JOB_ID"],clock=clock,files={"scores.tsv":digest(dest/"scores.tsv")}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1],*sys.argv[2:])
