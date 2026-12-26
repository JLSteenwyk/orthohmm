"""R339. One frozen R338 challenger rule. No transfer-set selection."""
from collections import Counter
import os
import sys

import numpy as np
import rival_real as selected
from common import HERE,PHY,REC,WORKING,digest,labels,read,read_groups,task_cpus,timed,write
from copy_method import primary
from family_space import admissible,compact,edge_keys
from fresh_verify import projected_groups
from marker_reach import cases,load
from panel import rows
from reference import contains,native_pairs
from report import table
from sim_cli import case_inputs
from sim_replay import summary
from simulate_consensus import data
from simulate_spaced import inputs,model,composition,trial
from stress_report import CONDITIONS,paired

RULE = "contiguous:dominant_0.5_any:original:observed:local"
BASE = RULE.split(":")[1]
PRIOR = ("stress","stress_combined")


def lock():
    selected.probe.validate()
    eligible = [r for r in rows(HERE/"R338_screen.tsv") if r["advance"]=="True"]
    best = max(float(r["d_mean"]) for r in eligible)
    top = [r["experiment"] for r in eligible if float(r["d_mean"])==best]
    if top!=[RULE] or len(eligible)!=26:
        raise ValueError("Different real-data lock")
    if RULE not in selected.approved():
        raise ValueError("No simulated eligibility")
    return dict(rule=RULE,table=digest(HERE/"R338_screen.tsv"),source=digest(__file__),
                trial=digest(selected.trial.__file__),method=selected.method.provenance(),
                search=digest(REC/"spaced1.so"),cpu=task_cpus())


def decide(g,sp,items,z):
    """Veto links, never add via a rival. Require coverage of every member."""
    (_,info,pairs), = (x for x in items if x[0]==BASE)
    pairs = np.sort(pairs)
    if not len(pairs):
        return g,pairs,0,0
    best,_ = selected.trial.competitors(g,sp,pairs,z)
    clean = ~np.isfinite(best).any(axis=0)
    left,right = np.divmod(pairs,len(g))
    code,ix = np.unique(edge_keys(g,left,right),return_inverse=True)
    if (not np.array_equal(code,info["a"]*len(g)+info["b"]) or
        not np.array_equal(np.bincount(ix),info["n"])):
        raise ValueError("Incomplete matching")
    seen = np.zeros(len(g),bool)
    seen[left[clean]] = seen[right[clean]] = True
    keep = np.ones(len(code),bool)
    keep[ix[~seen[left]|~seen[right]]] = False
    extra = pairs[keep[ix]&clean]
    new,touched,_ = selected.projection(g,info,keep)
    if (np.any(touched&~seen) or np.any(np.diff(extra)<=0) or
        not np.all(new[extra//len(g)]==new[extra%len(g)])):
        raise ValueError("Bad merged partition")
    return new,extra,int(keep.sum()),int((~clean).sum())


def search(g,sp,db,items):
    cpu = task_cpus()
    pool,slots,more,_ = selected.method.nominees(db,sp,items,cpu,widths=(5,))
    scored = np.union1d(pool,more[5])
    z = selected.probe.rescore(db,sp,scored,cpu) if len(scored) else {}
    new,extra,joins,vetoed = decide(g,sp,items,z)
    return new,extra,dict(joins=joins,vetoed=vetoed,pool=len(pool),slots=slots,scored=2*len(scored))


def predict(root,dest):
    *_,names,sp,groups,_ = load(root)
    n = len(names)
    ids = {x:i for i,x in enumerate(names)}
    out = root/"out"
    work = out/WORKING
    g = compact(projected_groups(root,ids))
    native = native_pairs(out/PHY/"orthohmm_pairwise_orthologs.tsv",ids,sp)
    can = labels(groups,n)
    # Recovery coarsens whole candidate roots only; intersect to invert it.
    phy = compact(g.astype(np.int64)*n+can)
    keys,taxa,*hits = trial.load_accuracy_checkpoint(work/"high_sensitivity_checkpoint")
    if list(keys)!=names or not np.array_equal(taxa,sp):
        raise ValueError("Input mismatch")
    (dest/"out"/WORKING).mkdir(parents=True)
    (dest/"metrics.json").symlink_to(root/"metrics.json")
    (dest/"out"/WORKING/"orthohmm_edges.txt").symlink_to(work/"orthohmm_edges.txt")
    raw,seq = primary(dest,names,sp,hits)
    prior = root/"projection.npz"
    if prior.exists():
        from common import equivalent
        with np.load(prior) as old:
            if not all(equivalent(v,old[k]) for k,v in (("pre",raw),("sequence",seq),
                ("candidate",can),("root",phy),("original",g))) or not np.array_equal(native,old["native"]):
                raise ValueError("R215 projection changed")
    db = data(names,root)
    hit,history = inputs(root,seq,sp,db.lengths)
    sizes,_,_,masks = composition(g,sp)
    f = model.features(sp,g,admissible(g,raw,can,phy),masks,sizes,db.lengths,hit,history)
    items = list(selected.probe.proposals(g,sp,f))
    new,extra,meta = search(g,sp,db,items)
    if np.any(contains(native,extra)) or np.any(sp[extra//n]==sp[extra%n]):
        raise ValueError("Non-additive or within-taxon call")
    path = dest/"placements.npz"
    np.savez_compressed(path,pre=raw,sequence=seq,root=phy,original=g,final=new,native=native,extra=extra)
    return ids,native,extra,dict(**meta,projection=digest(path),genes=n,taxa=len(np.unique(sp)))


def score(output,prepared,ctl):
    ids,native,extra,meta = output
    truth = prepared[1]
    target = {tuple(sorted((ids[x],ids[y]))) for x,y in truth["ortholog_pairs"]}
    keys = np.array(sorted(x*len(ids)+y for x,y in target),np.int64)
    old = summary(native,keys)
    if (set(ids)!=set(prepared[3]) or len(target)!=truth["ortholog_pair_count"] or
        any(abs(old[k]-float(ctl[k]))>1e-13 for k in old)):
        raise ValueError("Production mismatch")
    now = summary(np.sort(np.r_[native,extra]),keys)
    change = {"d_"+k:v-old[k] for k,v in now.items()}
    added = set(zip(*np.divmod(extra,len(ids))))
    if len(added&target)!=change["d_tp"] or len(added-target)!=change["d_fp"]:
        raise ValueError("Direct pair mismatch")
    return dict(**meta,**now,**change)


def intervals(scores):
    for stage in sorted({r["stage"] for r in scores}):
        for cond in (*CONDITIONS,"both"):
            block = [r for r in scores if r["stage"]==stage and cond in ("both",r["condition"])]
            for r in paired(RULE,cond,block):
                yield dict(stage=stage,**r)


def run(dest):
    receipt = lock()
    dest.mkdir()
    write(dest/"lock.json",receipt)
    scores,clock,attempts = [],{},[]
    roster = {f"{stage}_{r['condition']}_{r['seed']}":r for stage in PRIOR
              for r in read(REC/f"simulation/{stage}/verified.json")["datasets"]}
    if len(roster)!=40:
        raise ValueError("Stress cohort")
    for stage,case,r,root in cases():
        if stage not in PRIOR:
            continue
        tag = stage+"_"+case
        row = roster.pop(tag)
        pre = dict(stage=stage,condition=r["condition"],seed=r["seed"])
        if r.get("truth",r.get("truth_sha256"))!=row["truth_sha256"]:
            raise ValueError("Truth identity")
        attempts.append(dict(**pre,status=r["status"],truth=row["truth_sha256"]))
        if r["status"]!="complete":
            continue
        with timed(clock,tag):
            output = predict(root,dest/tag)
            audit = score(output,case_inputs(row,stage),r)
            scores.append(dict(**pre,**audit))
    if roster or Counter(r["stage"] for r in scores)!={"stress":16,"stress_combined":17} or receipt!=lock():
        raise ValueError("Unpaired input or changed context")
    table(dest/"attempts.tsv",attempts)
    table(dest/"scores.tsv",scores)
    table(dest/"intervals.tsv",list(intervals(scores)))
    write(dest/"verified.json",dict(dataset="exposed",job=os.environ["SLURM_JOB_ID"],clock=clock,
        source=digest(__file__),files={p.name:digest(p) for p in dest.iterdir() if p.is_file()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
