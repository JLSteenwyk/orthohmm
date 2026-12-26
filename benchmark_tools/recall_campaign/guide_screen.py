"""R489. Test quartet vetoes on both the original forest and new join hypotheses."""
import os
import sys
import time
import numpy as np

import guide_quartet as design
from candidate import extra_pairs
from common import HERE,REC,digest,read,timed,write
from family_space import compact
from lineage_bridge import BASES,projection
from panel import rows
from partial_review import source
from reference import Dataset,contains
from report import table
from scores import Outcome,fragmentation,group_stats
from screen_combine import cache
from screen_islands import controls
from screen_lineage import check


def load(d):
    row, = (r for r in rows(HERE/"R488_jobs.tsv") if r["dataset"]==d.name)
    proof = source(REC/f"results/R488-{d.name}",row["sha256"])
    if proof["code"]!=digest(design.__file__) or proof["kernel"]!=digest(design.probe.__file__):
        raise ValueError("Unverified signals")
    z = cache(d,"R488","details")
    data = {tag:{k[len(tag)+1:]:x for k,x in z.items() if k.startswith(tag+"_")}
            for tag in ("retained",*BASES)}
    if sum(map(len,data.values()))!=len(z):
        raise ValueError("Unexpected label")
    return data,row["sha256"]


def guards(z):
    for label,suffix in (("all",""),("strong","_strong")):
        s,g,o = (z[k+suffix] for k in ("source","guide","other"))
        yield label+"_more",s>g
        yield label+"_any",s>0
        yield label+"_majority",s>g+o


def supplements(z):
    yield "original",np.ones(len(z["a"]),bool)
    for name,forbid in guards(z):
        yield name,~forbid
    for label,suffix in (("all",""),("strong","_strong")):
        s,g,o = (z[k+suffix] for k in ("source","guide","other"))
        yield label+"_affirm",g>s+o
        yield label+"_unanimous",(g>0)&(s+o==0)


def variants(data):
    z = data["retained"]
    yield "retained:original",None,None,np.array([],np.int64)
    for label,mask in guards(z):
        yield "retained:"+label,None,None,np.unique(z["parent"][mask])
    for name in BASES:
        item = data[name]
        for kind,take in supplements(item):
            yield name+":"+kind,item,take,np.array([],np.int64)
        # A guard on both stages must be the same predicate at both.
        for (a,stop),(b,drop) in zip(guards(item),guards(z),strict=True):
            if a!=b:
                raise ValueError("Mismatched veto")
            yield name+":both_"+a,item,~stop,np.unique(z["parent"][drop])


def apply(prior,g,sp,native,z,take,revert):
    n = len(g)
    touched = np.isin(g,revert)
    lost = np.sort(extra_pairs(n,prior,g,sp,np.flatnonzero(touched)))
    if not contains(native,lost).all():
        raise ValueError("Missing cross-source pairs")
    out,joins = g,0
    additions = np.empty(0,np.int64)
    if z is not None:
        # Disjoint one-edge matching; abstain on every proposal incident to a veto.
        allowed = take&~(np.isin(z["a"],revert)|np.isin(z["b"],revert))
        joins=int(allowed.sum())
        out,changed,count = projection(g,z,allowed)
        additions=np.sort(extra_pairs(n,g,out,sp,np.flatnonzero(changed)))
        if len(additions)!=count or np.any(changed&touched) or contains(native,additions).any():
            raise ValueError("Incorrect extension")
    if len(revert):
        out = np.where(touched,prior+n,out)
    if np.any(np.diff(additions)<=0) or np.any(np.diff(lost)<=0):
        raise ValueError("Nonunique pair")
    return out,lost,additions,joins


def contrast(ref,before,lost,additional):
    remove = Outcome(ref,pairs=lost)
    add = Outcome(ref,pairs=additional)
    if (remove.fp-before.fp or np.any(remove.pred&~before.pred)
        or add.fp&before.fp or np.any(add.pred&before.pred)):
        raise ValueError("Inconsistent change")
    return Outcome(ref,pred=(before.pred&~remove.pred)|add.pred,fp=(before.fp-remove.fp)|add.fp)


def trial(d,arm,prior,old,data):
    g,native = compact(arm["groups"]),arm["keys"]
    current = [Outcome(r,pairs=native) if r.qfo else Outcome(r,groups=g) for r in d.refs]
    links = design.retained(prior,g,arm["islands"])
    if not all(np.array_equal(data["retained"][k],v) for k,v in links.items()):
        raise ValueError("Different source groups")
    for name,z,take,revert in variants(data):
        w,c = time.monotonic(),time.process_time()
        out,lost,new,joins = apply(prior,g,d.sp,native,z,take,revert)
        wall,cpu = time.monotonic()-w,time.process_time()-c
        count = len(native)-len(lost)+len(new)
        stats = group_stats(out,d.sp)
        for ref,control,start in zip(d.refs,old,current,strict=True):
            final = contrast(ref,start,lost,new) if ref.qfo else Outcome(ref,groups=out)
            if ref.qfo and name.endswith(("original","both_all_more","both_strong_majority")):
                # Independently verify the incremental scored sets against full materialization.
                k = np.sort(np.r_[native[~contains(lost,native)],new])
                if len(k)!=count or np.any(out[k//d.n]!=out[k%d.n]):
                    raise ValueError("Invalid final membership")
                audit = Outcome(ref,pairs=k)
                if audit.fp!=final.fp or not np.array_equal(audit.tp,final.tp):
                    raise ValueError("Incorrect incremental scoring")
            yield dict(mode="phy",experiment=name,endpoint=ref.name,**final.summary,**stats,**fragmentation(ref,out),
                  **final.change(control),**{"vs_selected_"+k:v for k,v in final.change(start).items()},
                  joins=joins,extra_pairs=len(new),removed_pairs=len(lost),parents_reverted=len(revert),
                  native=count,wall_s=wall,cpu_s=cpu)


def run(name,dest):
    design.probe.validate()
    dest.mkdir()
    clock={}
    with timed(clock,"input"):
        d = Dataset(name)
        data,stamp = load(d)
        arm = cache(d,"R135","phy")
        _,_,_,prior,before = controls(d)
    with timed(clock,"effects"):
        results = list(trial(d,arm,prior,before["phy"],data))
        if len(results)!=58*len(d.refs):
            raise ValueError("Incomplete decisions")
        original = REC/f"results/R186-{name}"
        if digest(original/"scores.tsv")!=read(original/"verified.json")["files"]["scores.tsv"]:
            raise ValueError("Old projections changed")
        table(dest/"scores.tsv",results)
        check(rows(original/"scores.tsv"),[r for r in rows(dest/"scores.tsv")
                if not r["experiment"].startswith("retained:")])
    write(dest/"verified.json",dict(dataset=name,job=os.environ["SLURM_JOB_ID"],clock=clock,
          source=stamp,code=digest(__file__),files={"scores.tsv":digest(dest/"scores.tsv")}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
