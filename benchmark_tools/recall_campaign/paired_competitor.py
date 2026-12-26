"""R330. Re-score matched OrthoFinder3 calls and decompose the remaining recall gap."""
import os
from pathlib import Path
import sys

import numpy as np
from common import HERE, REC, digest, read, timed, write
from panel import load, rows
from reference import Dataset, accession
from report import table
from scores import Outcome, paired
from scope import composition
from screen_combine import cache
from sensitivity import dependency
import strata
from teacher_data import Input, validate

PROVENANCE = HERE.parent/"results/qfo_orthofinder_provenance_consolidated_20260926.json"
METRICS = ("precision","recall","f1")


def parse(stream,ids,sp,total):
    lookup = {accession(x):v for x,v in ids.items()}
    n = len(sp)
    if len(lookup)!=n:
        raise ValueError("Ambiguous accession")
    raw = np.empty(total,np.int64)
    count = 0
    for line in stream:
        x,y = line.rstrip().split("\t")
        a,b = lookup[x],lookup[y]
        if sp[a]==sp[b] or count>=total:
            raise ValueError("Invalid pair")
        raw[count] = min(a,b)*n+max(a,b)
        count+=1
    raw.sort()
    if count!=total or np.any(np.diff(raw)<=0):
        raise ValueError("Pair count mismatch or duplicate")
    return raw


def native(d):
    data = read(PROVENANCE)
    record, = (r for r in data["rows"] if r["key"]=="orthofinder_3_1_5_full")
    path = Path(record["pair_file"]["path"])
    if (data["version"]!="3.1.5" or record["retained_pairs"]!=data["native_pairs"]
            or record["semantics"]!="native phylogenetically inferred pairs"
            or digest(path)!=record["pair_file"]["sha256"]):
        raise ValueError("Incorrect native reference")
    with path.open() as stream:
        return parse(stream,d.ids,d.sp,data["native_pairs"])


def categorize(misses,eligible,inside,candidate,parent,shared,direct,profile,potential,mode):
    """Apply the same precedence as R135; no candidate-family stage for Seq."""
    tests = [("ineligible",~eligible)]
    if mode=="phy":
        tests += [("same_root",inside),("reconciliation",candidate)]
    tests += [("shattered",parent),("taxon_overlap",shared),("disjoint_direct",direct),
              ("disjoint_profile",profile),("disjoint_uncalled",potential),
              ("disjoint_weak",np.ones(len(misses),bool))]
    remaining = misses.copy()
    for name,flag in tests:
        yield name,remaining&flag
        remaining &= ~flag
    if remaining.any():
        raise ValueError("Unlabeled residual")


def diagnosis(d,mode,r,arm,ours,of,seq,reported,control):
    x,y = r.x,r.y
    g = arm["groups"]
    flags = cache(d,"R005",r.name)
    if not np.array_equal(x,flags["x"]) or not np.array_equal(y,flags["y"]):
        raise ValueError("Changed row orientation")
    masks = composition(g,d.sp)[3]
    categories = categorize(r.positive&~ours.tp,r.eligible,g[x]==g[y],control.can[x]==control.can[y],
       control.pre[x]==control.pre[y],np.any(masks[g[x]]&masks[g[y]],axis=1),
       flags["significant"],flags["profile_hit"],flags["would_pass"],mode)
    ref = {row["scope"]:int(row["n"]) for row in rows(HERE/"R135_remaining.tsv")
           if row["endpoint"]==r.name}
    accounted = 0
    for scope,missing in categories:
        if mode=="phy" and int(missing.sum())!=ref.pop(scope):
            raise ValueError(("R135 scope mismatch",scope))
        wins = missing & of.tp
        accounted += int(wins.sum())
        yield dict(endpoint=r.name,mode=mode,scope=scope,missed=int(missing.sum()),
              also_missing=int((missing&~of.tp).sum()),of_unique=int(wins.sum()),
              of_mcl_groups=int((missing&seq.tp).sum()),
              of_reported_groups=int((missing&reported).sum()),
              families=int(np.unique(r.fi[wins]).size),
              direct=int((wins&flags["significant"]).sum()),
              reciprocal=int((wins&flags["reciprocal"]).sum()),
              profile=int((wins&flags["profile_hit"]).sum()),
              potential=int((wins&flags["would_pass"]).sum()))
    if accounted!=int((of.tp&~ours.tp).sum()) or (mode=="phy" and ref):
        raise ValueError("Incomplete causes")


def scores(mode,r,oh,of,archived,selected):
    expected = archived["OrthoFinder-"+mode.capitalize()][r.name]
    if not np.allclose(expected,of.score,rtol=0,atol=1e-11):
        raise ValueError(("Comparator mismatch",mode,r.name,expected,of.score))
    for k in ("tp","fp","fn",*METRICS):
        if oh.summary[k]!=float(selected[k]):
            raise ValueError("Reference membership mismatch")
    change = oh.change(of)
    reverse = of.change(oh)
    if (change["lost_tp"]!=reverse["added_tp"] or change["removed_fp"]!=reverse["added_fp"] or
        change["added_tp"]+change["retained_tp"]!=oh.summary["tp"] or
        change["added_fp"]+change["retained_fp"]!=oh.summary["fp"]):
        raise ValueError("Failed pair audit")
    return dict(mode=mode,endpoint=r.name,**oh.summary,**change,
                of_only_precision=reverse["marginal_precision"],both_missed=int((r.positive&~of.tp&~oh.tp).sum()),
                **{"of_"+k:v for k,v in of.summary.items()})


def run(name,dest):
    validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"input"):
        d = Dataset(name)
        control = Input(name)
        if d.ids!=control.ids or not np.array_equal(d.sp,control.sp):
            raise ValueError("Mismatched gene order")
        archived = load()
        chosen = {(r["endpoint"],r["mode"]):r for r in rows(HERE/"R135_scores.tsv")}
        found = strata.controls(d)
        root = found["OF3_Orthogroups"]
        native_pairs = native(d) if name=="qfo" else None
        selected = {mode:cache(d,"R135",mode) for mode in ("seq","phy")}
    results,misses,intervals = [],[],[]
    for r in d.refs:
        with timed(clock,r.name):
            seq = Outcome(r,groups=found["OF3_MCL"])
            reported = r.prediction(groups=root)
            phy = Outcome(r,pairs=native_pairs) if r.qfo else Outcome(r,groups=root)
            for mode,of in (("seq",seq),("phy",phy)):
                arm = selected[mode]
                oh = (Outcome(r,pairs=arm["keys"]) if r.qfo and mode=="phy"
                      else Outcome(r,groups=arm["groups"]))
                results.append(scores(mode,r,oh,of,archived,chosen[r.name,mode]))
                misses.extend(diagnosis(d,mode,r,arm,oh,of,seq,reported,control))
                if r.name=="VGNC":
                    for item in dependency(r,mode,of,oh):
                        intervals.append(dict(unit="connected_label_omission",**item))
                else:
                    q = paired(r,of,oh)
                    for i,k in enumerate(METRICS):
                        intervals.append(dict(unit="family" if q else "pooled_no_interval",
                                  endpoint=r.name,mode=mode,metric=k,d_full=oh.score[i]-of.score[i],
                                  low=q[0][i] if q else None,high=q[1][i] if q else None))
    table(dest/"scores.tsv",results)
    table(dest/"causes.tsv",misses)
    table(dest/"uncertainty.tsv",intervals)
    inv = strata.RESULTS/"hillclimb_campaign_completion_audit_20261016/orthofinder_group_stage_memberships.json"
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=name,clock=clock,
          code=digest(__file__),source=digest(PROVENANCE),memberships=digest(inv),
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
