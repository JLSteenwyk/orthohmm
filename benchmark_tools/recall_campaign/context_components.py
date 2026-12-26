"""R553: pivot from intact groups to native connected components within new trees."""
import os
import sys

import numpy as np

import context_evidence as evidence
from common import HERE, REC, digest, read, timed, write
from context_score import join
from flow_capacity import ceiling
from global_capacity import stable
from join_support import components
from panel import rows
from reference import Dataset, contains
from report import table
from root_challenge_trees import check_prior
from scores import Outcome
from screen_combine import cache
from screen_inparalogs import addition
from triplet_decisions import Verify


def atoms(g,keys):
    n = len(g)
    a,b = np.divmod(keys,n)
    check_prior(g,keys)
    parent = components(n,a,b,np.ones(len(keys),bool))
    if np.any(g[parent]!=g) or np.any(parent[a]!=parent[b]):
        raise ValueError("Original relation not partitioned")
    return parent


def restrictions(unit,prior,alt,roots,active):
    """A unit is eligible as a whole or not at all, regardless of its number of pairs."""
    n = len(unit)
    prior_count = check_prior(unit,prior)
    x,y = np.divmod(alt,n)
    present = contains(prior,alt)
    if np.any(unit[x[present]] != unit[y[present]]):
        raise ValueError("Prior links crossing units")
    kept = np.bincount(unit[x[present]],minlength=len(prior_count))
    internal = np.bincount(unit[x[unit[x]==unit[y]]],minlength=len(prior_count))
    if np.any(kept>prior_count) or np.any(kept>internal):
        raise ValueError("Call multiplicity mismatch")
    appropriate = stable(roots,unit) & active & stable(active.astype(np.int32),unit)
    superset = appropriate & (kept==prior_count)[unit]
    exact = superset & (kept==internal)[unit]
    return dict(contained=appropriate,retains=superset,identical=exact)


def merge(d):
    stamp = REC/f"results/R545-{d.name}/verified.json"
    info = read(stamp)
    if (info["code"]!=digest(evidence.__file__) or info["dataset"]!=d.name
            or info["roster"]!=digest(REC/f"results/R543-{d.name}/verified.json")
            or set(info["trees"])!={"R544b","R544c"}
            or any(digest(stamp.parent/k)!=sha for k,sha in info["files"].items())):
        raise ValueError("Missing or unverified R545")
    old = cache(d,"R135","phy")
    ctx = cache(d,"R543","roster")
    state = cache(d,"R545","state")
    roots = np.arange(d.n,dtype=np.int32)
    seen = np.zeros(d.n,bool)
    parts,bits = [],[]
    for label,sha in info["trees"].items():
        if digest(REC/f"results/{label}-{d.name}/verified.json") != sha:
            raise ValueError("Tree receipt changed")
        block = cache(d,label,"global")
        use = block["family"]>=0
        if np.any(use & seen):
            raise ValueError("Repeated gene")
        seen |= use
        roots[use] = block["roots"][use]
        parts.append(block["keys"])
        bits.append(block["high"])
    regime = ctx["regime"][ctx["block"]]
    alt,high = evidence.merge(parts,bits)
    check_prior(roots,alt)
    if (not np.array_equal(seen,np.isin(regime,[1,2])) or
            not np.array_equal(roots,state["roots"]) or
            not stable(ctx["block"],roots).all() or np.any(~seen[alt//d.n])):
        raise ValueError("Different roots or context")
    # Reconstruct exactly the guarded, intact cross-source part of R545.
    g = old["groups"]
    x,y = np.divmod(alt,d.n)
    test = state["intact"][x] & state["intact"][y] & (g[x]!=g[y])
    guarded = (state["tags"] & 2)!=0
    if (not np.array_equal(alt[test],state["keys"][guarded]) or
            not np.array_equal(high[test],(state["tags"][guarded]&8)!=0)):
        raise ValueError("Guarded calls changed")
    return old,roots,regime,alt,high,digest(stamp)


def features(d):
    old,roots,regime,alt,high,ref = merge(d)
    g,prior = old["groups"],old["keys"]
    unit = atoms(g,prior)
    row, = (r for r in rows(HERE/"R239_components.tsv") if r["dataset"]==d.name and r["scope"]=="native")
    if (int(row["components"])!=len(np.unique(unit)) or int(row["total_pairs"])!=len(prior)
            or int(row["roots"])!=len(np.unique(g))):
        raise ValueError("R239 disagreement")
    active = np.isin(regime,[1,2])
    saved = {}
    for name,labels in (("source",g),("atom",unit)):
        for gate,mask in restrictions(labels,prior,alt,roots,active).items():
            saved[name+"_"+gate] = mask
    new = ~contains(prior,alt)
    return old,unit,roots,regime,alt[new],high[new],saved,ref,alt


def grow(g,keys):
    a,b = np.divmod(keys,len(g))
    cross = g[a]!=g[b]
    return join(g,g[a[cross]],g[b[cross]])


def run(ds,dest):
    dest.mkdir()
    clock = {}
    with timed(clock,"input"):
        d = Dataset(ds)
        old,unit,roots,regime,extra,high,masks,ref,alt = features(d)
        g = old["groups"]
        bases = [Outcome(r,pairs=old["keys"]) if r.qfo else Outcome(r,groups=g) for r in d.refs]
    with timed(clock,"verify"):
        # R548 checks the old relation. Certify all proposed relations
        # here; their induced subgraphs must therefore be P4-free too.
        edited = Verify(dict(groups=roots,keys=np.empty(0,np.int64)),d.sp).check(alt)
        a,b = np.divmod(extra,d.n)
        if np.any(regime[a]!=regime[b]) or np.any(~np.isin(regime[a],[1,2])):
            raise ValueError("Unknown partner")
    with timed(clock,"eligibility"):
        report = []
        masks["all"] = np.isin(regime,[1,2])
        for name,mask in masks.items():
            for band in (0,1,2):
                use = mask[a] & mask[b] & ((regime[a]==band) if band else True)
                keys = extra[use]
                new,merges = grow(g,keys)
                for r,base in zip(d.refs,bases):
                    after = addition(r,base,keys) if r.qfo else Outcome(r,groups=new)
                    diff = after.change(base)
                    if diff["lost_tp"] or diff["removed_fp"]:
                        raise ValueError("Non-additive")
                    report.append(dict(endpoint=r.name,gate=name,regime=band,links=len(keys),
                            across=int((g[a[use]]!=g[b[use]]).sum()),high=int(high[use].sum()),
                            joins=merges,**after.summary,**diff,**ceiling(r,base,after.tp)))
        table(dest/"capacity.tsv",report)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=ds,clock=clock,
          code=digest(__file__),source=ref,verified_roots=edited,alternative=len(alt),
          files={"capacity.tsv":digest(dest/"capacity.tsv")}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
