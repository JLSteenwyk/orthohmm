"""R350. Same original families, with and without context provided by assigned copies."""
import os
import sys
import numpy as np

import intact_context as tree
from common import REC,digest,read,timed,write
from flow_capacity import ceiling
from partial_review import source
from reference import Dataset,contains,packed
from report import table
from scores import Outcome
from screen_inparalogs import addition
from screen_combine import cache


def current(d):
    path = REC/f"results/R349-{d.name}"
    receipt = source(path)
    meta = read(path/"binding.json")
    records,notes = tree.select(d.pre,d.can,d.sp)
    if (meta["source"]!=d.source or meta["method"]!=digest(tree.__file__) or
        meta["driver"]!=digest(tree.original.__file__) or meta["receipt"]!=digest(path/"verified.json")
        or meta["parents"]!=digest(path/"parents.tsv") or read(path/"records.json")!=records
        or receipt["stats"]["n_families"]!=len(records)):
        raise ValueError("Changed context")
    c = cache(d,"R349","calls")
    ids = np.full(d.n,-1,np.int32)
    for i,group in enumerate(records):
        ids[group] = i
    if np.any(np.diff(c["pairs"])<=0) or not np.array_equal(c["family"],ids):
        raise ValueError("Malformed result")
    return c,receipt,notes


def old_arms(d,full,receipt):
    prior = []
    selected = full["family"]>=0
    isolated = np.bincount(d.can)[d.can]==1
    groups = set()
    # The earlier 501..1000 extension was run only on QfO.
    for label in ["R010",*{"ob":["R350ctl"],"three":[],"qfo":["R036"]}[d.name]]:
        base = REC/f"results/{label}-{d.name}"
        stamp = source(base)
        for k in ("aligner_sha","builder_sha"):
            if stamp[k]!=receipt[k]:
                raise ValueError("Different tools")
        if stamp["stats"]["species_sha"]!=receipt["stats"]["species_sha"]:
            raise ValueError("Different species trees")
        a = cache(d,label,"calls")
        for i,genes in enumerate(read(base/"records.json")):
            if not selected[genes[0]]:
                continue
            key = int(d.pre[genes[0]])
            expected = np.flatnonzero((d.pre==key)&isolated)
            if (key in groups or sorted(genes)!=expected.tolist() or np.any(a["family"][genes]!=i)):
                raise ValueError("Isolates do not match")
            groups.add(key)
        x,y = np.divmod(a["pairs"],d.n)
        use = selected[x]
        if (not np.array_equal(use,selected[y]) or np.any(d.pre[x]!=d.pre[y])
                or not np.all(isolated[x]&isolated[y])):
            raise ValueError("Invalid control cross pairs")
        prior.append(a["pairs"][use])
    total = np.bincount(d.pre[selected&isolated],minlength=int(d.pre.max())+1)
    for k in np.flatnonzero(total):
        genes = (d.pre==k)&isolated
        if len(np.unique(d.sp[genes]))>1 and k not in groups:
            raise ValueError("Missing isolated control")
    keys = np.sort(np.concatenate(prior))
    if np.any(np.diff(keys)<=0):
        raise ValueError("Duplicate control claims")
    return keys


def compare(g,native,can,old,full):
    """All channels are evaluated as additions only, not replacement partitions."""
    n = len(g)
    isolated = np.bincount(can)[can]==1
    new = full["pairs"]
    x,y = np.divmod(new,n)
    both = isolated[x]&isolated[y]
    same = contains(old,new)
    if np.any(same&~both) or np.any(np.diff(new)<=0):
        raise ValueError("Invalid comparison universe")
    added = ~contains(native,new)
    data = {"prior":old[~contains(native,old)],"complete":new[added],
            "unchanged":new[added&same],"lost_by_tree":old[~contains(native,old)&~contains(new,old)],
            "both":new[added&both],"gained_by_tree":new[added&both&~same],
            "recruit":new[added&(isolated[x]^isolated[y])],"assigned":new[added&~(isolated[x]|isolated[y])],
            "inside":new[added&(g[x]==g[y])],"across":new[added&(g[x]!=g[y])],
            "high":new[added&full["high"]],"union":np.union1d(old[~contains(native,old)],new[added])}
    for total,parts in (("prior",("unchanged","lost_by_tree")),("both",("unchanged","gained_by_tree")),
                        ("complete",("both","recruit","assigned")),("complete",("inside","across"))):
        if not np.array_equal(data[total],np.sort(np.concatenate([data[p] for p in parts]))):
            raise ValueError("Accounting failed")
    return data


def quantitative(panel,g,native,actions):
    for r in panel.refs:
        before = Outcome(r,pairs=native) if r.qfo else Outcome(r,groups=g)
        tested = packed(r.x,r.y,panel.n)
        for label,extra in actions.items():
            capacity = ceiling(r,before,contains(extra,tested))
            record = dict(endpoint=r.name,channel=label,extra=len(extra),**capacity)
            if r.qfo:
                after = addition(r,before,extra)
                change = after.change(before)
                if change["added_tp"]!=capacity["available"]:
                    raise ValueError("Ceiling conflict")
                record.update(**after.summary,**change)
            yield record


def run(name,dest):
    dest.mkdir()
    clock = {}
    with timed(clock,"inputs"):
        d = tree.inputs(name)
        selected = cache(d,"R135","phy")
        g,native = selected["groups"],selected["keys"]
        full,receipt,notes = current(d)
        old = old_arms(d,full,receipt)
    with timed(clock,"projections"):
        actions = compare(g,native,d.can,old,full)
        active = full["family"]>=0
        x,y = np.divmod(native,d.n)
        within = active[x]&(d.pre[x]==d.pre[y])
        support = contains(full["pairs"],native[within])
        rejected = np.bincount(full["family"][x[within][~support]],minlength=len(full["times"]))
        seen = np.bincount(full["family"][x[within]],minlength=len(full["times"]))
        for r in notes:
            if r["index"] is not None:
                i = r["index"]
                r.update(prior=int(seen[i]),rejected=int(rejected[i]),
                         output=int(full["times"][i,3]),wall_s=float(full["times"][i,2]))
        table(dest/"parents.tsv",notes)
        np.savez_compressed(dest/"prior.npz",keys=old)
    with timed(clock,"score"):
        panel = Dataset(name)
        if panel.ids!=d.ids:
            raise ValueError("Mismatched assessment")
        table(dest/"capacity.tsv",list(quantitative(panel,g,native,actions)))
    write(dest/"verified.json",dict(dataset=name,job=os.environ["SLURM_JOB_ID"],clock=clock,
        source=digest(__file__),parent=digest(REC/f"results/R349-{name}/binding.json"),
        files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
