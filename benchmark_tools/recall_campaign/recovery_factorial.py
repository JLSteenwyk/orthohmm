"""R530. Exact development factorial of the frozen recovery, not a selection screen."""
import hashlib
from itertools import product
import os
import sys

import numpy as np
from teacher_data import validate
from orthohmm import family_recovery as rec, reciprocal_cores

from candidate import extra_pairs, root
from common import REC, digest, equivalent, timed, write
from reference import Dataset
from report import table
from scores import Outcome, group_stats, fragmentation
from screen_bridge import get_hits
from screen_combine import cache
from screen_islands import controls
from screen_sparse import read_extra
from stages import checked


def separate(g,merged,island):
    if np.any(np.bincount(g)[g[island]]!=1) or not np.array_equal(
            np.bincount(merged)[merged[island]],
            np.bincount(merged[island])[merged[island]]):
        raise ValueError("Overlapping sources")
    if np.any(np.bincount(merged)[merged[island]]<2):
        raise ValueError("Missing restoration")
    for join,copy in product((0,1),repeat=2):
        use=np.where(island,bool(copy),bool(join))
        current=np.where(use,merged,g)
        # Label collisions would silently reunite unrelated components.
        if np.intersect1d(current[island],current[~island]).size:
            raise ValueError("Cross-module label collision")
        yield join,copy,current


def signature(a):
    return hashlib.sha256(np.ascontiguousarray(a,np.int64).view(np.uint8)).hexdigest()


def assess(d,mode,setup,aug,supplement,rootings,lengths,before,selected):
    pre,seq,can,phy,_=setup
    is_phy=mode=="phy"
    basis=can if is_phy else seq
    g=phy if is_phy else seq
    plan=rec.RecoveryPlan.prepare(d.sp,pre,basis,lengths,supplement,phylogenetic=is_phy)
    merged,island=plan.recover(g)
    stage=dict(links=len(plan.links.left),copy_links=len(plan.copies[0]),island_genes=int(island.sum()))
    for join,copy,raw in separate(g,merged,island):
        if is_phy:
            active=np.flatnonzero(np.bincount(g)[g]!=np.bincount(raw)[raw])
            extra=extra_pairs(d.n,g,raw,d.sp,active)
        for last in (0,1):
            flags=(aug,join,copy,last)
            mask=sum(v<<i for i,v in enumerate(flags))
            modules="".join(k for k,v in zip("HCIM" if is_phy else "HCIS",flags) if v) or "none"
            if is_phy:
                final=raw
                keys=np.sort(np.r_[rootings[last],extra])
                if np.any(np.diff(keys)<=0) or np.any(final[keys//d.n]!=final[keys%d.n]):
                    raise ValueError("Invalid native pair")
            else:
                final=reciprocal_cores.separate_cores(raw.copy(),d.sp,supplement) if last else raw
                keys=np.empty(0,np.int64)
            if mask==15 and (not np.array_equal(final,selected["groups"])
                              or not np.array_equal(keys,selected["keys"])):
                raise ValueError("Not the selected method")
            if mask==0 and not equivalent(final,g):
                raise ValueError("Different control")
            stats=group_stats(final,d.sp)
            common=dict(mode=mode,mask=mask,modules=modules,**stage,**stats,
                        native=len(keys) if is_phy else stats["cross_pairs"],
                        groups_hash=signature(final),pair_hash=signature(keys) if is_phy else "NA")
            for ref,prior in zip(d.refs,before):
                current=(Outcome(ref,pairs=keys) if is_phy and ref.qfo else Outcome(ref,groups=final))
                if mask==0 and (not np.array_equal(prior.pred,current.pred) or prior.fp!=current.fp):
                    raise ValueError("Control not exact")
                yield dict(endpoint=ref.name,**common,**current.summary,**current.change(prior),
                           **fragmentation(ref,final))


def run(ds,dest):
    validate()
    dest.mkdir()
    clock={}
    with timed(clock,"input"):
        d=Dataset(ds)
        setup=controls(d)
        lengths=checked(REC/f"results/R003-{ds}","trace.npz","trace")["lengths"]
        extra=read_extra(d,"R053")
        added=tuple(extra[k] for k in ("x","y","score"))
        primary=get_hits(d)
        selected={mode:cache(d,"R135",mode) for mode in ("seq","phy")}
        rr=[root(d,setup[2],setup[3],k) for k in ("original","equal")]
        baseline=checked(REC/f"results/R002-{ds}","pairs.npy","pair_keys_sha")
        if not np.array_equal(rr[0],baseline):
            raise ValueError("Control rooting")
        full=selected["phy"]["keys"]
        g=setup[3]
        if not np.array_equal(rr[1],full[g[full//d.n]==g[full%d.n]]):
            raise ValueError("Guard changed internal pairs")
    scores=[]
    for aug in (0,1):
        with timed(clock,"leaders_"+str(aug)):
            h=rec.evidence.leaders(d.sp,primary,added if aug else None)
        for mode in ("seq","phy"):
            with timed(clock,mode+str(aug)):
                scores.extend(assess(d,mode,setup,aug,h,rr,lengths,setup[-1][mode],selected[mode]))
    table(dest/"scores.tsv",scores)
    validate()
    write(dest/"verified.json",dict(dataset=ds,job=os.environ["SLURM_JOB_ID"],clock=clock,
          code=digest(__file__),method=digest(rec.__file__),files={"scores.tsv":digest(dest/"scores.tsv")}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
