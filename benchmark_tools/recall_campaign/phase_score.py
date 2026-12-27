"""R935. Per-gene verification, Seq scoring and optimistic exchange reach."""
import os
import shutil
import sys

import numpy as np

from common import HERE,REC,digest,write,task_cpus,timed
from endpoint_audit import coverage, labelled, mixture, negative_counts
from endpoint_tables import keyed
from family_exchange import fingerprint
import phase_graph as src
import phase_read as confirm
from reference import Dataset, contains, packed
from report import table
from scores import Outcome,group_stats
from validation_register import records


def verify(ds):
    folder,proof,sha = src.path_trial.verified("R934",ds)
    d,g,hits,source = src.inputs(ds)
    if (source!=proof["sources"] or hits!=proof["hits"] or digest(src.__file__)!=proof["code"]
            or digest(src.model.__file__)!=proof["model"] or digest(src.graph.__file__)!=proof["graph"]
            or digest(src.path_trial.__file__)!=proof["reader"] or src.model.LOCK!=proof["lock"]):
        raise ValueError("Different sequence evidence")
    r, = records("R934_counts",dataset=ds)
    control, = records("R930_graph",dataset=ds)
    # Compare only the reciprocal HMM graph, not phylogenetic outcomes.
    if any(control[k]!=r[k] for k in ("leader_hash","reciprocal","tied","unique")):
        raise ValueError("Different reciprocal graph")
    with np.load(folder/"tracks.npz") as store:
        data = {k:store[k] for k in store.files}
    if fingerprint(data["reciprocal"])!=r["contacts"]:
        raise ValueError("Different graph")
    top,nominated=confirm.restore(g,d.sp,data["reciprocal"],r["leader_hash"])
    confirm.verify_shapes(g,d.sp,nominated,data["context"])
    cells=confirm.inspect(g,d.sp,top,data)
    changes = {}
    for rule in src.model.RULES:
        chosen,partition=confirm.reconstruct(g,cells,rule)
        record, = records("R934_audit",dataset=ds,rule=rule)
        sizes = group_stats(partition,d.sp)
        if (not np.array_equal(chosen,data[rule]) or fingerprint(chosen)!=record["choices"]
                or fingerprint(partition)!=record["members"] or any(float(record[k])!=v for k,v in sizes.items())):
            raise ValueError("Different assignment")
        changes[rule]=partition
    return d,g,changes,data["context"],sha


def ends(r,fp):
    if r.macro:
        return int(r.x[fp]),int(r.y[fp])
    return fp[-2:]


def scored(result):
    r = result.ref
    keys = set(map(int,r.keys[result.tp]))
    for fp in result.fp:
        x,y = ends(r,fp)
        keys.add(min(x,y)*r.n+max(x,y))
    return keys


def budget(old,new,sp):
    shared = np.unique(old.astype(np.int64)*len(old)+new,return_inverse=True)[1].reshape(-1)
    both = group_stats(shared,sp)
    a,b = (coverage(g,sp,None) for g in (old,new))
    return a,b,{k:(b[k]-both[k],a[k]-both[k]) for k in ("all_pairs","cross_pairs")}


def limit(ref,groups,old,cases,split):
    """Upper limit on additive truth and error removal, without requiring a valid partition."""
    n = len(groups)
    a,b = np.divmod(cases,n)
    paired = cases[a!=b]
    touched = np.zeros(n,bool)
    active = (a!=b)|split
    touched[a[active]]=True
    touched[b[active]]=True
    possible = contains(paired,packed(groups[ref.x],groups[ref.y],n))
    gained = (possible & ref.eligible & ref.positive & (ref.sp[ref.x]!=ref.sp[ref.y]))
    retained = {f for f in old.fp if not touched[groups[ends(ref,f)[0]]]}
    mask = old.tp|gained
    if ref.macro:
        mask = mask.copy()
        mask[list(retained)] = True
    return Outcome(ref,pred=mask,fp=retained)


def solution(ref,old,parts,scopes):
    origin = scored(old)
    description,kind = labelled(ref)
    for rule,groups in parts.items():
        new = Outcome(ref,groups=groups)
        cap = scopes[rule in ("both","split")]
        if np.any(new.tp&~cap.tp) or not cap.fp<=new.fp:
            raise ValueError("Intervention exceeds optimistic exposure")
        marked = scored(new)
        yield rule,new,dict(scored_added=len(marked-origin),scored_lost=len(origin-marked),
                              reference_type=kind,**mixture(groups,description))
    yield "pair_limit",scopes[False],{}
    yield "all_limit",scopes[True],{}


def run(label):
    _,ds = label.split("-")
    if (task_cpus()!=1 or shutil.disk_usage(REC).free<200*2**30 or
            digest(HERE/"COPY_PHASE.md")!=src.model.LOCK):
        raise ValueError("Budget or plan")
    dest = REC/"results"/label
    dest.mkdir()
    clock,counts,scores,units = {},[],[],[]
    with timed(clock,"matching"):
        prior,g,changes,cases,proof = verify(ds)
        for rule,groups in changes.items():
            before,after,total = budget(g,groups,prior.sp)
            counts.append(dict(rule=rule,**after,**{"old_"+k:v for k,v in before.items()},
                               **{k+"_"+suffix:v[idx] for k,v in total.items()
                                  for idx,suffix in enumerate(("added","lost"))}))
        allocations = keyed(counts,"rule")
    with timed(clock,"labels"):
        d = Dataset(ds)
        if prior.ids!=d.ids or not np.array_equal(prior.sp,d.sp):
            raise ValueError("Different dataset")
        for r in d.refs:
            old = Outcome(r,groups=g)
            ctl, = records("R668_scores",configuration="OrthoHMM2-Seq",endpoint=r.name,arm="recovery")
            audit, = records("R492_audit",endpoint=r.name,mode="seq",arm="recovery")
            if (any(old.summary[k]!=float(line[k]) for k in ("precision","recall","f1","tp","fp","fn")
                    for line in (ctl,audit)) or audit["membership"]!=prior_hash(ds)):
                raise ValueError("Different baseline")
            caps = {z:limit(r,g,old,cases,z) for z in (False,True)}
            for rule,out,detail in solution(r,old,changes,caps):
                header = dict(rule=rule,endpoint=r.name)
                if detail:
                    key = "cross_pairs" if r.qfo else "all_pairs"
                    for action in ("added","lost"):
                        num = allocations[rule,][key+"_"+action]-detail["scored_"+action]
                        if num<0:
                            raise ValueError("Too many assayed pairs")
                        detail["unscored_"+action]=num
                scores.append(dict(**header,**out.summary,**out.change(old),
                                   **negative_counts(r,len(out.fp)),**detail))
                weights = r.weights if r.name!="VGNC" else np.ones(1)
                for i,(a,b,w) in enumerate(zip(old.counts,out.counts,weights,strict=True)):
                    units.append(dict(**header,index=i,weight=w,old_tp=a[0],old_fp=a[1],old_fn=a[2],
                                      tp=b[0],fp=b[1],fn=b[2]))
    for name,rows in (("coverage",counts),("scores",scores),("units",units)):
        table(dest/(name+".tsv"),rows)
    write(dest/"verified.json",dict(dataset=ds,job=os.environ["SLURM_JOB_ID"],clock=clock,prior=proof,
          code=digest(__file__),reader=digest(confirm.__file__),lock=src.model.LOCK,
          files={f.name:digest(f) for f in dest.iterdir()}))


def prior_hash(ds):
    r,=records("R222_ledger",mode="seq",dataset=ds)
    return r["membership"]


if __name__=="__main__":
    run(sys.argv[1])
