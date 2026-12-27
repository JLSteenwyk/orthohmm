"""R930. Bind each input to frozen Phy, construct a reference-free graph, then score."""
import os
import shutil
import sys

import numpy as np

from common import HERE, REC, PHY, digest, read, write, task_cpus, timed
from endpoint_audit import coverage, labelled, mixture, negative_counts, parse
from family_exchange import fingerprint
import path_quartets as alg
from reference import Dataset, contains
from report import table
from scores import Outcome
from search_contrast import checkpoint
from second_opportunities import verified
from validation_register import records


def assignment(d,record):
    run = record["experiment"]
    parent = REC/("production" if run=="R139" else "confirmation")/f"{run}-{d.name}-phy"
    tree = parent/"out"/PHY/"species_tree.rooted.nwk"
    provenance = tree.parent/"provenance_manifest.json"
    files = read(provenance)["input_proteomes"]
    if digest(tree)!=record["tree"] or len(files)!=int(d.sp.max())+1 or d.sp.min()!=0:
        raise ValueError("Unverified guide")
    # Recover species codes from the actual FASTA records, not directory order.
    taxon = [None]*len(files)
    mask = np.zeros(d.n,bool)
    for item in files:
        path = d.root/"input"/item["filename"]
        if digest(path)!=item["sha256"]:
            raise ValueError("Changed input file")
        with path.open() as f:
            genes = np.array([d.ids[line[1:].split()[0]] for line in f if line.startswith(">")],np.int64)
        sp, = np.unique(d.sp[genes])
        if mask[genes].any() or len(np.unique(genes))!=len(genes) or taxon[sp] is not None:
            raise ValueError("Multiple copies of input name")
        taxon[sp]=item["taxon"]
        mask[genes]=True
    if not mask.all() or None in taxon:
        raise ValueError("Unassigned proteins")
    return alg.distances(tree.read_text(),taxon),digest(provenance)


def baseline(ds):
    d = Dataset(ds)
    receipt, = records("R222_ledger",dataset=ds,mode="phy")
    g,pairs,proof = parse(d,"phy",receipt)
    dist,metadata = assignment(d,receipt)
    _,previous,source = verified("R842",ds)
    if (any(previous["sources"][k]!=v for k,v in proof.items())
            or np.any(g[pairs//d.n]!=g[pairs%d.n]) or len(pairs)!=int(receipt["packed_pairs"])):
        raise ValueError("Unmatched R138 starting point")
    return d,g,pairs,dist,dict(**proof,tree=receipt["tree"],manifest=metadata,prior=source,
                               species=fingerprint(d.sp),distance=fingerprint(dist)),previous["hits"]


def search(d,sources):
    primary = checkpoint(d.checkpoint,sources["primary"])
    secondary,_,extra = verified("R053",d.name)
    _,note,repeat = verified("R832",d.name)
    row, = records("R832_design",dataset=d.name)
    with np.load(secondary/"novel.npz") as store:
        novel = tuple(store[k] for k in ("x","y","score"))
    if (extra!=sources["secondary"] or repeat!=sources["repeat"] or note["source"]!=extra
            or len(novel[0])!=int(row["novel"])):
        raise ValueError("Different HMM evidence")
    # R053 removed repeated primary directions; reject any remaining duplication.
    directed = np.concatenate([u.astype(np.int64)*d.n+v for u,v,w in (primary,novel)])
    directed.sort()
    if (directed[1:]==directed[:-1]).any():
        raise ValueError("Residual repeated hit")
    del directed
    return primary,novel


def compared(r,g,pairs):
    return Outcome(r,pairs=pairs) if r.qfo else Outcome(r,groups=g)


def split(old,new,added,direct):
    """Keep individual scoring incidences separate from unique added pair IDs."""
    r = old.ref
    tp = r.keys[new.tp & ~old.tp]
    fp = new.fp-old.fp
    if r.macro:
        errors = r.keys[list(fp)]
    elif r.name=="OrthoBench":
        errors = np.array([min(a,b)*r.n+max(a,b) for _,a,b in fp],np.int64)
    else:
        errors = np.array([a*r.n+b for a,b in fp],np.int64)
    used = np.unique(np.r_[tp,errors])
    if not contains(added,used).all() or not contains(added,direct).all():
        raise ValueError("Change outside additions")
    good = int(contains(direct,tp).sum())
    bad = int(contains(direct,errors).sum())
    scored = int(contains(direct,used).sum())
    return dict(direct_tp=good,direct_fp=bad,induced_tp=len(tp)-good,induced_fp=len(errors)-bad,
                added_unscored=len(added)-len(used),added_scored=len(used),direct_scored=scored,
                induced_scored=len(used)-scored)


def endpoint(ref,old,g,calls,added,direct):
    before, = records("R668_scores",endpoint=ref.name,configuration="OrthoHMM2-Phy",arm="recovery")
    link, = records("R492_audit",endpoint=ref.name,mode="phy",arm="recovery")
    if any(old.summary[k]!=float(row[k]) for row in (before,link)
           for k in ("tp","fp","fn","precision","recall","f1")):
        raise ValueError("Displaced control")
    now = compared(ref,g,calls)
    move = now.change(old)
    detail = split(old,now,added,direct)
    if move["lost_tp"] or move["removed_fp"] or any(
            move["added_"+z]!=detail["direct_"+z]+detail["induced_"+z] for z in ("tp","fp")):
        raise ValueError("Not an additive intervention")
    description,kind = labelled(ref)
    row = dict(**now.summary,**move,**detail,**negative_counts(ref,len(now.fp)),
               reference_type=kind,**mixture(g,description))
    weights = ref.weights if ref.name!="VGNC" else np.ones(1)
    units = [dict(index=i,weight=w,tp=b[0],fp=b[1],fn=b[2],old_tp=a[0],old_fp=a[1],old_fn=a[2])
             for i,(a,b,w) in enumerate(zip(old.counts,now.counts,weights,strict=True))]
    return row,units


def run(label):
    _,ds = label.split("-")
    if (task_cpus()!=1 or shutil.disk_usage(REC).free<200*2**30
            or digest(HERE/"PATH_QUARTETS.md")!=alg.LOCK):
        raise ValueError("Protocol or budget")
    dest = REC/"results"/label
    dest.mkdir()
    clock = {}
    with timed(clock,"input"):
        d,g,prior,dist,proof,hits = baseline(ds)
        evidence = search(d,hits)
    with timed(clock,"graph"):
        top,meta = alg.neighbors(d.sp,evidence)
        graph,counters = alg.observations(g,d.sp,top,dist,meta["reciprocal"])
        pairs,link,info = graph
        verified_graph = dict(**counters,**meta,**{"agreements"+str(k):int((info[:,3]==k).sum()) for k in range(3)},
                              conflicts=int((info[:,1]>0).sum()),leader_hash=fingerprint(top),
                              pair_hash=fingerprint(pairs),link_hash=fingerprint(link),witness_hash=fingerprint(info))
        del top,evidence
    with timed(clock,"matching"):
        matches = list(alg.matches(d.n,*graph))
        saved = dict(contacts=pairs,groups=link,signals=info)
        for name,selected,direct,counts in matches:
            saved[name+"_groups"]=selected
            saved[name+"_support"]=direct
        np.savez_compressed(dest/"graph.npz",**saved)
    with timed(clock,"control"):
        control = coverage(g,d.sp,prior)
        old = {r.name:compared(r,g,prior) for r in d.refs}
    states,scores,units = [],[],[]
    for name,selected,direct,counts in matches:
        with timed(clock,name+"_product"):
            merged,calls,added = alg.combine(g,prior,d.sp,selected,direct)
            summary = coverage(merged,d.sp,calls)
            if (summary["pairs_outside_final_groups"] or control["groups"]-len(selected)!=summary["groups"]
                    or summary["cross_pairs"]-control["cross_pairs"]!=len(added)
                    or summary["all_pairs"]-control["all_pairs"]!=len(added)):
                raise ValueError("Wrong partition effect")
            states.append(dict(rule=name,**counts,added=len(added),induced=len(added)-len(direct),
                               **summary,**{"old_"+k:v for k,v in control.items()},
                               membership=fingerprint(merged),pairs=fingerprint(calls),joins=fingerprint(selected),
                               additions=fingerprint(added),support=fingerprint(direct)))
        with timed(clock,name+"_scores"):
            for r in d.refs:
                row,detail = endpoint(r,old[r.name],merged,calls,added,direct)
                scores.append(dict(rule=name,endpoint=r.name,**row))
                units.extend(dict(rule=name,endpoint=r.name,**p) for p in detail)
    for name,rows in (("graph",[verified_graph]),("audit",states),("scores",scores),("units",units)):
        table(dest/(name+".tsv"),rows)
    if sum(p.stat().st_size for p in dest.iterdir())>512*2**20:
        raise ValueError("Output budget")
    write(dest/"verified.json",dict(dataset=ds,job=os.environ["SLURM_JOB_ID"],sources=proof,hits=hits,
          lock=alg.LOCK,code=digest(__file__),method=digest(alg.__file__),clock=clock,
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1])
