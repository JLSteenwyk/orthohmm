"""R572. Exact intersections of constrained HMM groupings under taxon perturbations."""
import os
import sys
import time

import numpy as np

import perturb_grouping as pg
from common import HERE, REC, digest, read, write, timed
from panel import rows
from report import table
from scores import group_stats, fragmentation

ti = pg.ti


def signatures(original,columns):
    """Map to the smallest source in each equivalence class across every column."""
    if not columns or any(len(c)!=len(original) for c in columns):
        raise ValueError("Different source rosters")
    if not len(original):
        return original.copy()
    pos = np.lexsort((original,*columns))
    diff = np.zeros(len(pos)-1,bool)
    for col in columns:
        diff |= np.diff(col[pos])!=0
    groups = np.r_[0,np.flatnonzero(diff)+1]
    out = np.empty_like(original)
    out[pos] = original[pos][groups][np.r_[0,np.cumsum(diff)]]
    return out


def alternatives(base,raw,alt,width):
    rows_used = np.flatnonzero(np.bincount(raw,minlength=len(raw))[raw]>1)
    x = base["source"]
    if (not np.array_equal(rows_used,x) or not np.array_equal(raw[x],base["owner"])
            or not np.array_equal(alt[x],base["primary"])
            or any(base[k].shape!=(len(x),width) for k in ("drop","boost"))):
        raise ValueError("Different intervention input")
    for action,features in (("full",()),("drop",("drop",)),("boost",("boost",)),("both",("drop","boost"))):
        for control in (False,True):
            columns = [base["owner"]]
            for k in features:
                columns.extend(base[k].T)
            if control:
                columns.append(base["primary"])
            result = np.arange(len(raw),dtype=raw.dtype)
            result[x] = signatures(x,columns)
            if not np.array_equal(result[result],result) or np.any(raw[result]!=raw):
                raise ValueError("A source escaped its original component")
            yield action+(".primary" if control else ".only"), result


def inputs(d,mode):
    data,alt,selected,control = pg.inputs(d,mode)
    receipt = REC/f"results/R571-{d.name}/verified.json"
    proof = read(receipt)
    if (proof["code"]!=digest(pg.__file__) or proof["source"]!=control
            or proof["capacity"]!=digest(HERE/"R570b_capacity.tsv")):
        raise ValueError("Different perturbations")
    base = ti.cache(d,"R571",mode)
    return data,alt,selected,base,digest(receipt)


def evaluation(d,mode,g,selected):
    return [ti.Outcome(r,pairs=selected["keys"]) if mode=="phy" and r.qfo else ti.Outcome(r,groups=g)
            for r in d.refs]


def metrics(d,mode,g,owner,selected,current,baseline):
    n = d.n
    new = owner[g]
    size = np.bincount(owner,minlength=len(owner))
    if np.any(owner[owner]!=owner):
        raise ValueError("Not partition representatives")
    count = len(owner)-np.count_nonzero(size)
    affected = size[new]>1
    extra = np.sort(ti.extra_pairs(n,g,new,d.sp,np.flatnonzero(affected)))
    if np.any(np.diff(extra)<=0) or (mode=="phy" and ti.contains(selected["keys"],extra).any()):
        raise ValueError("Not novel proposals")
    stats = group_stats(new,d.sp)
    if len(owner)-stats["groups"]!=count:
        raise ValueError("Mismatched union count")
    total = (len(selected["keys"])+len(extra)) if mode=="phy" else stats["cross_pairs"]
    for ref,old,orig in zip(d.refs,current,baseline[mode],strict=True):
        after = ti.addition(ref,old,extra) if mode=="phy" and ref.qfo else ti.Outcome(ref,groups=new)
        change = after.change(old)
        if change["lost_tp"] or change["removed_fp"]:
            raise ValueError("Unexpected loss")
        yield dict(endpoint=ref.name,mode=mode,**after.summary,**after.change(orig),**stats,
            **fragmentation(ref,new),native=total,joins=count,extra_pairs=len(extra),
            **{"vs_selected_"+k:v for k,v in change.items()},**ti.ceiling(ref,old,after.tp))


def recheck(item,expected,pair_key="added",join_key="merges"):
    if (int(expected[pair_key])!=item["extra_pairs"] or int(expected[join_key])!=item["joins"]
            or any(float(expected[k])!=item[k] for k in ("precision","recall","f1","tp","fp","fn","max_gain"))):
        raise ValueError("Changed control projection")


def run(ds,dest):
    ti.validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"inputs"):
        d = ti.Dataset(ds)
        baseline = ti.controls(d)[-1]
        raw = {(r["mode"],r["endpoint"]):r for r in rows(HERE/"R570b_capacity.tsv")
               if r["dataset"]==ds and r["layer"]=="1"}
        output = []
    for mode in ("seq","phy"):
        with timed(clock,mode):
            data,alt,selected,features,stamp = inputs(d,mode)
            g = data["groups"]
            current = evaluation(d,mode,g,selected)
            projections = {}
            t,cpu = time.monotonic(),time.process_time()
            for name,owner in alternatives(features,data["owner"],alt,int(d.sp.max())+1):
                costs = dict(wall_s=time.monotonic()-t,cpu_s=time.process_time()-cpu)
                projections[name] = owner
                for item in metrics(d,mode,g,owner,selected,current,baseline):
                    if name=="full.only":
                        recheck(item,raw[mode,item["endpoint"]])
                    output.append(dict(arm=name,**item,**costs))
                t,cpu = time.monotonic(),time.process_time()
            np.savez_compressed(dest/(mode+".npz"),**projections)
    table(dest/"capacity.tsv",output)
    ti.validate()
    write(dest/"verified.json",dict(dataset=ds,job=os.environ["SLURM_JOB_ID"],clock=clock,
          source=stamp,code=digest(__file__),
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
