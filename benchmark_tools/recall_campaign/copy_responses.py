"""R816. Read native QfO outputs at fixed rooting, fixed joins and in combination."""
from collections import Counter
from hashlib import sha256
from itertools import combinations, groupby
import os
import sys

import numpy as np

from common import HERE, REC, PHY, digest, equivalent, read, task_cpus, timed, verify, write
import copy_calls as controls
import copy_design as protocol
import copy_frozen as runner
from expansion_outcomes import dataset, read_phy
from panel import rows
from reference import contains
from report import table
from scores import Outcome
from screen_report import cost
from validation_register import records, check

STAGES = ("base", "root", "join", "full")
TRANSITIONS = (("base","root"),("base","join"),("base","full"),("root","full"),("join","full"))


def signature(pairs):
    if pairs.ndim!=1 or np.any(pairs[1:]<=pairs[:-1]):
        raise ValueError("Duplicate or unsorted pairs")
    return sha256(np.asarray(pairs,np.int64)).hexdigest()


def crosses(keys, labels):
    a,b = np.divmod(keys,len(labels))
    return labels[a]!=labels[b]


def recover(d, candidates, final, data):
    n = d.n
    sizes = np.bincount(candidates)
    used, roots, counts, extra = set(), set(), Counter(), []
    for j,(name,part) in enumerate(groupby(data,key=lambda r:r["recovery_family"])):
        if name!=f"Recovery{j:07d}":
            raise ValueError("Unexpected family order")
        groups, modes = [], set()
        for r in part:
            idx = int(r["source_family"].removeprefix("Family"))
            ids = [d.ids[g] for g in r["genes"].split(",")]
            if (idx in used or idx<0 or idx>=len(sizes) or len(set(ids))!=len(ids)
                    or not ids or len(ids)!=sizes[idx] or np.any(candidates[ids]!=idx)):
                raise ValueError("Not an intact, disjoint source")
            used.add(idx)
            groups.append(ids)
            modes.add(r["evidence"])
        flat = [i for part in groups for i in part]
        mode, = modes
        root = final[flat[0]]
        if (len(groups)<2 or mode not in ("hmm_island","hmm_complement")
                or root in roots or np.any(final[flat]!=root)):
            raise ValueError("Mixed attachment or final group")
        roots.add(root)
        counts[mode] += 1
        for a,b in combinations(groups,2):
            for i in a:
                for k in b:
                    if d.sp[i]==d.sp[k]:
                        raise ValueError("Same-taxon join")
                    extra.append(min(i,k)*n+max(i,k))
    return np.sort(np.array(extra,np.int64)),counts,len(used)


def verify_confidence(d,candidates,detail,record):
    additions = [0]

    def within():
        for r in rows(detail):
            a,b = r["gene_a"],r["gene_b"]
            if candidates[d.ids[a]]==candidates[d.ids[b]]:
                yield a,b,r["confidence"]
            else:
                additions[0] += 1
                if r["confidence"]!="medium":
                    raise ValueError("Unexpected confidence on cross-family call")

    n,h = runner.pair_hash(within())
    if ((n,h) != (int(record["before_joins"]),record["within"]) or
            additions[0]!=int(record["additions"])):
        raise ValueError("Projection changed calls or confidence")


def stages(base, full, candidates, extras):
    cross = crosses(full,candidates)
    if np.any(crosses(base,candidates)) or not np.array_equal(full[cross],extras):
        raise ValueError("Unexplained cross-family call")
    return dict(base=base,root=full[~cross],join=np.sort(np.r_[base,extras]),full=full)


def submitted(policy):
    p = REC/"results"/f"R800-{policy}"
    proof = read(p/"verified.json")
    cost(p/"verified.json")
    if (proof["dataset"]!=policy or proof["script"]!=digest(controls.__file__)
            or any(digest(p/k)!=v for k,v in proof["files"].items())):
        raise ValueError("Wrong original readback")
    return {r["endpoint"]:r for r in rows(p/"scores.tsv") if r["layer"]=="delivered"}


def readback(d, policy, job):
    plan = protocol.get(policy)
    p = runner.demand.checked(job)
    v = read(p/"verified.json")
    before = plan["parent"]
    folder,_,_,candidates,groups,base,receipt = controls.readback(d,before,before)
    rec, = rows(p/"response.tsv")
    if (v["controls"] != [protocol.LOCK,protocol.ROOTS] or v["plan"]!=plan
            or v["parent"]!=receipt or rec["policy"]!=policy or rec["parent"]!=before
            or rec["guide"]!=digest(folder/PHY/runner.guide.GUIDE)):
        raise ValueError("Different matched cell")
    final,full,current = read_phy(d,job,policy,runner.__file__)
    path = p/"out"/PHY
    if np.any(crosses(full,final)):
        raise ValueError("Cross-root call after recovery")
    extra,counts,sources = recover(d,candidates,final,rows(path/runner.EXTRA))
    if (len(extra)!=int(rec["additions"]) or sources!=int(rec["source_families"])
            or sum(counts.values())!=int(rec["recovered_families"])
            or any(counts[k]!=int(rec[k]) for k in ("hmm_complement","hmm_island"))):
        raise ValueError("Different join census")
    # Refine each predicted root by its pre-join candidate ID to undo
    # all joins. The result must be the original constrained partition.
    key = final.astype(np.int64)*d.n+candidates
    split = np.unique(key,return_inverse=True)[1].reshape(-1)
    if not equivalent(split,groups):
        raise ValueError("Different within-candidate roots")
    verify_confidence(d,candidates,path/runner.tree.FILES[2],rec)
    data = stages(base,full,candidates,extra)
    original = protocol.reference()
    audit = []
    for stage,values in data.items():
        h = signature(values)
        if policy=="observed" and original[stage]!=(len(values),h):
            raise ValueError("R530 pair inventory differs")
        audit.append(dict(policy=policy, stage=stage, pairs=len(values), sha=h,
                          before=receipt,after=current))
    return data,extra,audit


def old_joins(d):
    ref, = records("R222_ledger",experiment="R139")
    group,full,_ = controls.study.ep.parse(d,"phy",ref)
    _,_,_,membership,_,base,_ = controls.readback(d,"R661","R661")
    extra = full[crosses(full,membership)]
    data = stages(base,full,membership,extra)
    if protocol.reference()!={k:(len(p),signature(p)) for k,p in data.items()}:
        raise ValueError("Changed R139 contrast")
    return data,extra


def changes(d,policy,data,extra,old,original):
    scores,units,contrasts,overlaps = [],[],[],[]
    parents = submitted(policy)
    def count(x):
        return dict(original_joins=len(original),new_joins=len(extra),
                    original_in_base=int(contains(x["base"],original).sum()),
                    original_in_root=int(contains(x["root"],original).sum()),
                    original_in_extra=int(contains(extra,original).sum()),
                    original_in_full=int(contains(x["full"],original).sum()))
    overlaps.append(dict(policy=policy,endpoint="all",label="unrestricted",**count(data)))
    for r in d.refs:
        all_out = {k:Outcome(r,pairs=p) for k,p in data.items()}
        start = {k:Outcome(r,pairs=p) for k,p in old.items()}
        for stage,z in all_out.items():
            positive = set(map(int,r.keys[z.tp]))
            if r.name=="VGNC":
                negative = {a*d.n+b for a,b in z.fp}
            else:
                negative = {int(r.keys[i]) for i in z.fp}
            if positive & negative:
                raise ValueError("Conflicting scored pair labels")
            unscored = len(data[stage])-len(positive)-len(negative)
            if unscored<0:
                raise ValueError("More scored calls than predictions")
            scores.append(dict(policy=policy,stage=stage,endpoint=r.name,**z.summary,
                               positive_keys=len(positive),negative_keys=len(negative),
                               unscored=unscored))
            if r.name=="SwissTrees":
                units.extend(dict(policy=policy,stage=stage,unit=i,tp=int(t),fp=int(f),fn=int(n))
                             for i,(t,f,n) in enumerate(z.counts))
            if stage=="base":
                for field in controls.PANEL:
                    check(z.summary[field],parents[r.name][field],field)
            if policy=="observed":
                mark = dict(base="0",root="8",join="7",full="15")[stage]
                anchor, = records("R530_scores",mode="phy",endpoint=r.name,mask=mark)
                for field in controls.PANEL:
                    check(z.summary[field],anchor[field],field)
                if stage in ("base","full"):
                    source, = records("R668_scores",configuration="OrthoHMM2-Phy",
                                      endpoint=r.name,arm="control" if stage=="base" else "recovery")
                    for field in controls.PANEL:
                        check(z.summary[field],source[field],field)
        for a,b in TRANSITIONS:
            contrasts.append(dict(policy=policy,endpoint=r.name,prior=a,stage=b,
                                  **all_out[b].change(all_out[a])))
        for k in STAGES:
            contrasts.append(dict(policy=policy,endpoint=r.name,prior="observed_"+k,stage=k,
                                  **all_out[k].change(start[k])))
        orig,extra_out = Outcome(r,pairs=original),Outcome(r,pairs=extra)
        for flag,label in ((True,"positive"),(False,"negative")):
            labels = {k:controls.subset(z,flag) for k,z in all_out.items()}
            a,b = controls.subset(orig,flag),controls.subset(extra_out,flag)
            overlaps.append(dict(policy=policy,endpoint=r.name,label=label,
                    original_joins=len(a),new_joins=len(b),original_in_base=len(a & labels["base"]),
                    original_in_root=len(a & labels["root"]),original_in_extra=len(a & b),
                    original_in_full=len(a & labels["full"])))
    return dict(scores=scores,units=units,changes=contrasts,overlap=overlaps)


def run(label,job):
    policy = label.split("-")[1]
    pins = verify()
    dest = REC/"results"/label
    dest.mkdir()
    if task_cpus()!=1:
        raise ValueError("Expected one scoring core")
    clock = {}
    with timed(clock,"verified_readback"):
        d = dataset("qfo")
        data,extra,audit = readback(d,policy,job)
        old,original = old_joins(d)
    with timed(clock,"local_scoring"):
        tables = changes(d,policy,data,extra,old,original)
        for name,values in dict(audit=audit,**tables).items():
            table(dest/(name+".tsv"),values)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=policy,source=job,
          script=digest(__file__),pins=pins,clock=clock,
          files={p.name:digest(p) for p in dest.glob("*.tsv")}))


if __name__=="__main__":
    run(*sys.argv[1:])
