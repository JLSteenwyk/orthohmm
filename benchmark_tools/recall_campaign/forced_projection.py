"""R629. Disjoint conditional extensions with a unique mutual proposal."""
import os
import sys
from time import monotonic, process_time

import numpy as np
import forced_support as s
from common import REC,HERE,digest,read,timed,write
from context_score import join
from panel import ENDPOINTS,rows
from reference import packed
from report import table
from scores import group_stats,fragmentation

f,ti = s.f,s.ti


def opportunity(data):
    grouped = {}
    for r in data:
        if r["scope"]!="all":
            continue
        line = grouped.setdefault(r["layer"],{})
        if r["endpoint"] in line or not (0<=float(r["max_gain"])<=1):
            raise ValueError("Invalid capacity")
        line[r["endpoint"]] = float(r["max_gain"])
    if not grouped or any(set(line)!=set(ENDPOINTS) for line in grouped.values()):
        raise ValueError("Incomplete capacity")
    return max(sum(v.values())/len(v) for v in grouped.values())


def mutual(z,m):
    u,v,h,c = (z[k] for k in ("u","v","votes","implied"))
    if (np.any(u<0) or np.any(u>v) or np.any(v>=m) or np.any(h<=0)
            or np.any(c<h) or np.any(h>2**26)):
        raise ValueError("Invalid conditional proposal")
    score = h.astype(np.float64)**2/c
    best = np.zeros(m,np.float64)
    np.maximum.at(best,u,score)
    np.maximum.at(best,v,score)
    a,b = best[u]==score,best[v]==score
    count = np.bincount(u[a],minlength=m)+np.bincount(v[b&(u!=v)],minlength=m)
    ok = a & b & (count[u]==1) & (count[v]==1)
    if np.any(np.bincount(np.r_[u[ok],v[ok&(u!=v)]])>1):
        raise ValueError("Not a one-step extension")
    return ok


def certify(m,old,basis,z):
    # Test the largest simultaneous decision. Every vetoed subset is a
    # union of independent components of this solution and old components.
    add = f.expand(m,z)
    n = len(m.sp)
    assertions = packed(z["x"],z["y"],n)
    asked = np.sort(np.r_[old,assertions])
    expected = np.sort(np.r_[old,basis,add])
    observed,_,_,_ = f.cl.complete(m.sp,m.lca,asked,len(expected))
    if not np.array_equal(observed,expected):
        raise ValueError("Mismatch in guide-conditional extension")
    index = np.repeat(np.arange(len(z["x"])),z["implied"])
    order = np.argsort(add)
    return add[order],index[order]


def policies(z):
    same = z["u"]==z["v"]
    full = z["confirmed"]==z["votes"]
    explained = z["explained"]==z["implied"]
    for name,enter in (("open",~same | same), ("intact",same | z["intact"]),
                       ("disjoint",~z["overlap"]&z["intact"]),("whole",z["whole"])):
        for rule,mask in (("none",~same | same), ("some",z["confirmed"]>0),
                          ("all",full), ("covered",explained),
                          ("both",full&explained),("tree",z["tree"]==z["implied"])):
            yield name+"."+rule,enter&mask


def projection(g,z,add,index,mask):
    use = mask & (z["u"]!=z["v"])
    new,joins = join(g,z["u"][use],z["v"][use])
    extra = add[mask[index]]
    if (joins!=use.sum() or len(extra)!=z["implied"][mask].sum() or
            np.any(new[extra//len(g)]!=new[extra%len(g)])):
        raise ValueError("Projection invalid")
    return new,extra,dict(joins=joins,within=int(mask.sum())-joins)


def controls(d,g,old):
    panel = ti.Dataset(d.name)
    if d.ids!=panel.ids or not np.array_equal(d.sp,panel.sp):
        raise ValueError("Unexpected gene keys")
    selected = [ti.Outcome(r,pairs=old["keys"]) if r.qfo else ti.Outcome(r,groups=g)
                for r in panel.refs]
    return list(zip(panel.refs,selected,ti.controls(panel)[-1]["phy"],strict=True))


def assess(name,new,extra,costs,d,panel,previous):
    stats = group_stats(new,d.sp)
    for r,before,control in panel:
        after = ti.addition(r,before,extra) if r.qfo else ti.Outcome(r,groups=new)
        delta = after.change(before)
        if delta["lost_tp"] or delta["removed_fp"]:
            raise ValueError("Not additive")
        yield dict(experiment=name,mode="phy",endpoint=r.name,**after.summary,
                   **stats,**after.change(control),**fragmentation(r,new),**costs,
                   native=previous+len(extra),extra_pairs=len(extra),
                   **{"vs_selected_"+k:v for k,v in delta.items()})


def run(ds,dest):
    ti.validate()
    clock,scores = {},[]
    dest.mkdir()
    with timed(clock,"inputs"):
        d = f.cl.Input(ds)
        m,_,stamps,old,g = s.state(d)
        _,stamps["links"] = s.prior("R627",ds)
        _,stamps["trees"] = s.sources(d)
        folder,receipt = s.prior("R628",ds)
        meta = read(folder/"verified.json")
        summary = HERE/"R628_capacity.tsv"
        if (digest(s.__file__)!=meta["code"] or meta["parents"]!=stamps
                or opportunity(rows(summary))<.002):
            raise ValueError("Not authorized by prior measurements")
        basis = ti.cache(d,"R625","relation")["extra"]
        panel = controls(d,g,old)
    for layer in ("base","iter","stable"):
        with timed(clock,"mutual_"+layer):
            z = ti.cache(d,"R628",layer)
            best = mutual(z,int(g.max())+1)
            selected = {k:v[best] for k,v in z.items()}
            add,index = certify(m,old["keys"],basis,selected)
        with timed(clock,"projection_"+layer):
            for label,mask in policies(selected):
                start,cpu = monotonic(),process_time()
                new,extra,stats = projection(g,selected,add,index,mask)
                stats.update(project_s=monotonic()-start,project_cpu_s=process_time()-cpu)
                scores.extend(assess(layer+"."+label,new,extra,stats,d,panel,len(old["keys"])))
    if len(scores)!=72*len(panel):
        raise ValueError("Invalid roster")
    table(dest/"scores.tsv",scores)
    ti.validate()
    write(dest/"verified.json",dict(dataset=ds,clock=clock,job=os.environ["SLURM_JOB_ID"],
          code=digest(__file__),source=receipt,reach=digest(summary),
          files={"scores.tsv":digest(dest/"scores.tsv")}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
