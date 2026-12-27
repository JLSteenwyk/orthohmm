"""R595. Joint direct evidence on R330's frozen prediction strata; no inference."""
import os
import sys

import numpy as np

import paired_competitor as pair
import search_contrast as contrast
from common import REC,HERE,digest,read,timed,write
from panel import rows
from report import table
from stages import checked

MODES = ("seq","phy")


def records(ds):
    proofs = {}
    for run in ("R330","R594"):
        folder = REC/f"results/{run}-{ds}"
        row, = (x for x in rows(HERE/f"{run}_jobs.tsv") if x["dataset"]==ds)
        manifest = read(folder/"verified.json")
        if (digest(folder/"verified.json")!=row["sha256"] or manifest["dataset"]!=ds or
               any(digest(folder/k)!=v for k,v in manifest["files"].items())):
            raise ValueError("Inconsistent experiment")
        proofs[run] = row["sha256"]
    if manifest["code"]!=digest(contrast.__file__) or tuple(manifest["binding"])!=contrast.SOURCE[ds]:
        raise ValueError("Different direct search")
    f = REC/f"results/R003-{ds}"
    trace = checked(f,"trace.npz","trace")
    if manifest["trace"]!=digest(f/"trace.npz"):
        raise ValueError("Different R003")
    with np.load(folder/"probes.npz") as probes:
        for k in ("x","y"):
            if not np.array_equal(trace[k],probes[k]):
                raise ValueError("Probe order")
        for k in ("rank","raw","ties","total","budget"):
            trace["other_"+k] = probes[k]
    return trace,proofs


def paired_flags(t,idx,n):
    """Pair-level tests. A passing HMM must have the stated evidence in one direction."""
    def either(mask):
        return mask[idx]|mask[idx+n]
    v = t["rank"]
    pass_hmm = t["evalue"]<.0001
    active = either(t["found"]>0)
    if not np.array_equal(either(pass_hmm & (v>0)&(v<=100)),active):
        raise ValueError("HMM reconstruction disagreement")
    rank = t["other_rank"]
    other = rank>0
    limit = t["other_budget"]
    opportunity = either(pass_hmm)
    unassigned = ~active & opportunity
    phase = {"reported":active}
    for name,test in (("truncated",v>100),("usable_unranked",t["usable"]>=4),
                      ("masked",t["shared"]>=4),("weak_seed",np.ones(len(v),bool))):
        phase[name] = unassigned & either(pass_hmm & test)
        unassigned &= ~phase[name]
    phase["fails_score"] = ~opportunity
    if not np.all(sum(k.astype(int) for k in phase.values())==1):
        raise ValueError("Classification incomplete")
    budget_hit = either(other & (rank<=limit))
    signals = dict(hmm=active,forced=opportunity,diamond=either(other),
         top100=either(other&(rank<=100)),matched_cap=budget_hit,
         no_capacity=(limit[idx]==0)&(limit[idx+n]==0),
         capacity_available=either(other&(limit>0)),both=active&either(other),
         hmm_only=active&~either(other),diamond_only=~active&either(other),
         neither=~active&~either(other),capped_both=active&budget_hit,
         capped_hmm_only=active&~budget_hit,capped_diamond_only=~active&budget_hit,
         capped_neither=~active&~budget_hit)
    return signals,phase


def filters(r,d,t,keys):
    if not r.present.all():
        raise ValueError("Incomplete input")
    ids = np.searchsorted(keys,r.keys)
    if not np.array_equal(keys[ids],r.keys):
        raise ValueError("Missing key")
    signals,phase = paired_flags(t,ids,len(keys))
    old = pair.cache(d,"R005",r.name)
    if any(not np.array_equal(a,b) for a,b in ((signals["hmm"],old["significant"]),
                                                (signals["forced"],old["would_pass"]),
                                                (r.x,old["x"]),(r.y,old["y"]))):
        raise ValueError("Not the R005 reference universe")
    return dict(**signals,edge=old["edge"],profile=old["profile_hit"],connected=old["connected"]),phase


def masks(ref,ours,of,ledger):
    for name,take,claim in (("both",ours.tp&of.tp,"retained_tp"),
                            ("orthohmm_only",ours.tp&~of.tp,"added_tp"),
                            ("orthofinder_only",~ours.tp&of.tp,"lost_tp"),
                            ("neither",ref.positive&~ours.tp&~of.tp,"both_missed")):
        if int(take.sum())!=int(ledger[claim]):
            raise ValueError("Different R330 contingency table")
        yield name,take


def calc(d,t,clock):
    calls = pair.strata.controls(d)
    native = pair.native(d) if d.name=="qfo" else None
    arms = {k:pair.cache(d,"R135",k) for k in MODES}
    n = len(t["x"])//2
    x,y = t["x"][:n],t["y"][:n]
    keys = x.astype(np.int64)*d.n+y
    if (not np.array_equal(x,t["y"][n:]) or not np.array_equal(y,t["x"][n:])
            or np.any(x>=y) or np.any(np.diff(keys)<=0)):
        raise ValueError("Not paired probes")
    totals,phases = [],[]
    old = {(v["endpoint"],v["mode"]):v for v in rows(HERE/"R330_scores.tsv") if v["dataset"]==d.name}
    for r in d.refs:
        with timed(clock,r.name):
            flags,classes = filters(r,d,t,keys)
            for mode in MODES:
                if r.qfo and mode=="phy":
                    first = pair.Outcome(r,pairs=arms[mode]["keys"])
                    second = pair.Outcome(r,pairs=native)
                else:
                    first = pair.Outcome(r,groups=arms[mode]["groups"])
                    second = pair.Outcome(r,groups=calls["OF3_MCL" if mode=="seq" else "OF3_Orthogroups"])
                rows_seen = np.zeros(len(r.x),int)
                for scope,mask in masks(r,first,second,old.pop((r.name,mode))):
                    rows_seen += mask
                    key = dict(endpoint=r.name,mode=mode,scope=scope)
                    inc = dict(n=int(mask.sum()),eligible=int((mask&r.eligible).sum()),
                          same_species=int(np.sum(mask&(d.sp[r.x]==d.sp[r.y]))))
                    totals.append(dict(**key,**inc,**{k:int(np.sum(mask&v)) for k,v in flags.items()}))
                    for stage,mark in classes.items():
                        cut = mark&mask
                        phases.append(dict(**key,phase=stage,n=int(cut.sum()),
                            **{k:int(np.sum(cut&flags[k])) for k in
                            ("diamond","top100","matched_cap","no_capacity","connected","profile")}))
                if not np.array_equal(rows_seen,r.positive.astype(int)):
                    raise ValueError("Not a partition")
    if old:
        raise ValueError("Omitted reference sets")
    return totals,phases


def run(ds,dest):
    pair.validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"frozen"):
        d = pair.Dataset(ds)
        trace,sources = records(ds)
    result,details = calc(d,trace,clock)
    table(dest/"joint.tsv",result)
    table(dest/"loss.tsv",details)
    write(dest/"verified.json",dict(dataset=ds,clock=clock,job=os.environ["SLURM_JOB_ID"],
       code=digest(__file__),parents=sources,files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
