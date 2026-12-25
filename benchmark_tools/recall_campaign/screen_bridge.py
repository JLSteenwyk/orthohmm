"""R013: benchmark disjoint single-copy bridges; compare baseline and new direct HMM evidence."""
import argparse
import os
import resource
import time

import numpy as np

from common import REC, digest, read, timed, write
from bridge import composition, direct, merge, settings
from reference import Dataset
from report import table
from scores import Outcome
from screen_islands import controls


def get_hits(d, extra=0):
    h = [np.load(d.checkpoint/f"hit_{k}.npy",mmap_mode="r") for k in ("queries","targets","scores")]
    if extra:
        base=REC/f"results/R011-{d.name}"
        if digest(base/"novel.npz")!=read(base/"verified.json")["files"]["novel.npz"]:
            raise ValueError("Changed extra hits")
        novel=np.load(base/"novel.npz")
        keep=novel["rank"]<=extra
        h=[np.concatenate([a,novel[k][keep]]) for a,k in zip(h,("x","y","score"))]
    return h


def restricted(r, before, new, mask):
    impacted = mask[r.x] & mask[r.y] & r.eligible
    predicted = before.pred | (impacted & (new[r.x]==new[r.y]))
    if r.macro:
        return Outcome(r,pred=predicted)
    if r.name!="VGNC":
        raise ValueError("Only for QfO")
    affected=np.arange(len(new),dtype=np.int64)
    affected[mask]=len(new)+new[mask]
    return Outcome(r,pred=predicted,fp=before.fp | r.false_positives(predicted,groups=affected))


def trial(d, mode, name, before, baseline, new, impacted, pairs, delta, wall, cpu):
    # Use group closure only in affected, single-copy components. All other
    # native pairs stay unchanged; the inferred species tree is held fixed.
    relabel = baseline.astype(np.int64)
    relabel[impacted]=new[impacted]+int(baseline.max())+1
    for r,original in zip(d.refs,before):
        after = (restricted(r,original,new,impacted) if r.qfo and mode=="phy"
                 else Outcome(r,groups=relabel))
        row = after.change(original)
        if row["lost_tp"] or row["removed_fp"]:
            raise AssertionError("Lost prior calls")
        yield dict(experiment=name,mode=mode,endpoint=r.name,**after.summary,**row,
                   new_pairs=pairs,affected=int(impacted.sum()),group_delta=-delta,
                   wall_s=wall,cpu_s=cpu,process_hwm_kib=resource.getrusage(0).ru_maxrss)


def screen(d, pre, seq, can, phy, before, hits, dest, clock):
    allrows=[]
    for mode, groups, final in (("seq",seq,seq),("phy",can,phy)):
        with timed(clock,mode+"_edges"):
            size,_,copies,masks = composition(groups,d.sp)
            data=direct(groups,pre,d.sp,hits)
            np.savez(dest/f"{mode}.npz",**data)
            print(mode,len(data["x"]),np.sum(data["reciprocal"]))
            if mode=="phy":
                single=copies[groups]==1
                if not (size[groups[single]]==np.bincount(final)[final[single]]).all():
                    raise ValueError("Single-copy family split")
        with timed(clock,mode+"_trials"):
            for rule in settings():
                start,cpu=time.monotonic(),time.process_time()
                out,changed,n,delta=merge(groups,masks,size,data,rule)
                rows = list(trial(d,mode,rule.name,before[mode],final,out,changed,n,delta,
                                  time.monotonic()-start,time.process_time()-cpu))
                print(mode,rule.name,n,[(r["added_tp"],r["added_fp"]) for r in rows],flush=True)
                allrows.extend(rows)
    return allrows


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset")
    parser.add_argument("run")
    parser.add_argument("--extra",type=int,default=0)
    args=parser.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    clock={}
    with timed(clock,"load"):
        d=Dataset(args.dataset)
        inputs=controls(d)
        hits=get_hits(d,args.extra)
    rows=screen(d,*inputs,hits,dest,clock)
    table(dest/"scores.tsv",rows)
    write(dest/"verified.json",dict(dataset=d.name,job=os.environ["SLURM_JOB_ID"],clock=clock,
        extra=args.extra,script=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))
