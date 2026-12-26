"""R276. Add orthology calls only where pre-existing groups are kept intact."""
import os
import sys
import time

import numpy as np

from corner_capacity import model,backbone,witnesses,rec
import corner_policies as policies
from common import HERE,REC,digest,timed,write
from flow_compatibility import merge
from panel import rows
from reference import Dataset,contains
from report import table
from scores import Outcome,group_stats,fragmentation
from screen_combine import cache
from screen_graft import mapping
from screen_inparalogs import addition
from screen_islands import controls
from stress_cli import validate

NATIVE = "native_control_separate"
OUTER = ("none","S","W","C","union_SCT")


def choices(require_gain=False):
    valid = []
    for r in rows(HERE/"R270_screen.tsv"):
        name = r["experiment"]
        if name.split("_")[1]!="0" or r["advance" if require_gain else "point_gate"]!="True":
            continue
        if float(r["d_mean"])>0:
            valid.append((-float(r["mean_F1"]),name))
    return [k for _,k in sorted(valid)]


def inputs(g,prior,h,sp,lca,kind):
    a,b = np.divmod(prior,len(g))
    internal = prior[g[a]==g[b]]
    if kind=="native":
        seeds = np.empty(0,np.int64)
    else:
        x,y,gap = backbone(g,sp,h)
        k = model.pack(x,y,len(g))
        mask = {"strong":gap>=.05,"unique":gap>0}[kind]
        seeds = np.sort(k[mask&~contains(prior,k)])
    data,_ = model.propose(sp,lca,internal,seeds)
    x,y = np.divmod(data["key"],len(g))
    if not np.all(g[x]==g[y]):
        raise ValueError("Different groups")
    votes = witnesses(sp,g,h,data["key"])
    return dict(events=data,votes=votes)


def select(arms,provide):
    results = {}
    for kind in sorted({tag.split("_")[0] for tag in arms}):
        data = provide(kind)
        f = data["events"]
        if kind=="native":
            results[NATIVE] = f["key"][f["separate"]]
        else:
            results.update({name:x for name,x in policies.policies(kind,data) if name in arms})
    if set(results)!=set(arms):
        raise ValueError("Incomplete unperturbed policy")
    return results


def internal(d,source,tags):
    g,keys = source["groups"],source["keys"]
    p = cache(d,"R201","prior")
    h = rec.Leaders(*(p[k] for k in ("offset","target","score","runner")))
    lca = mapping(d)
    def provide(mode):
        f = inputs(g,keys,h,d.sp,lca,mode)
        if d.name=="qfo":
            archived = cache(d,"R269",mode)
            if any(not np.array_equal(value,archived[k]) for k,value in f.items()):
                raise ValueError("Different corner evidence")
        return f
    return select(tags,provide)


def cross(g,arms):
    for code in OUTER:
        if code=="none":
            yield code,g,np.empty(0,np.int64),0
            continue
        names = "SCT" if code=="union_SCT" else code
        keys = np.unique(np.concatenate([arms[t] for t in names]))
        pred,take,n = merge(g,keys)
        yield code,pred,keys[take],n


def additions(g,prior,membership,exterior,interior,sp):
    n = len(g)
    a,b = np.divmod(interior,n)
    x,y = np.divmod(exterior,n)
    if np.any(g[a]!=g[b]) or np.any(g[x]==g[y]):
        raise ValueError("Crossing sources")
    keys = np.sort(np.r_[exterior,interior])
    u,v = np.divmod(keys,n)
    if (np.any(np.diff(keys)<=0) or np.any(sp[u]==sp[v]) or np.any(membership[u]!=membership[v])
            or np.any(u>=v) or np.any(contains(prior,keys))):
        raise ValueError("Unexpected additional native pair")
    return keys


def screen(d,source,control,outer,inside):
    g,keys = source["groups"],source["keys"]
    base = [Outcome(r,pairs=keys) if r.qfo else Outcome(r,groups=g) for r in d.refs]
    for name,pred,external,joins in cross(g,outer):
        stats = group_stats(pred,d.sp)
        if stats["groups"]+joins!=len(np.unique(g)):
            raise ValueError("Inconsistent membership count")
        for tag,local in inside.items():
            t = time.monotonic(),time.process_time()
            extra = additions(g,keys,pred,external,local,d.sp)
            for r,original,previous in zip(d.refs,control,base):
                now = addition(r,previous,extra) if r.qfo else Outcome(r,groups=pred)
                change = now.change(previous)
                if change["lost_tp"] or change["removed_fp"]:
                    raise ValueError("Non-additive")
                yield dict(experiment=name+"+"+tag,mode="phy",endpoint=r.name,**now.summary,
                    **now.change(original),**stats,**fragmentation(r,pred),native=len(keys)+len(extra),
                    external=len(external),internal=len(local),joins=joins,
                    **{"vs_selected_"+k:v for k,v in change.items()},wall_s=time.monotonic()-t[0],
                    cpu_s=time.process_time()-t[1])


def verify(output,d,tags):
    outer = {(r["experiment"],r["endpoint"]):r for r in rows(HERE/"R272_scores.tsv")}
    local = {(r["experiment"],r["endpoint"]):r for r in rows(HERE/"R270_scores.tsv")}
    if len(output)!=len(OUTER)*len(d.refs)*(1+len(tags)):
        raise ValueError("Incomplete readback")
    for r in output:
        code,k = r["experiment"].split("+")
        if code!="none" and k=="0":
            target = outer[code,r["endpoint"]]
        elif d.name=="qfo" and k!="0" and code=="none":
            target = local[tags[k],r["endpoint"]]
        else:
            continue
        if any(r[name]!=float(target[name]) for name in ("native","tp","fp","fn","precision","recall","f1",
                                                        "groups","cross_pairs","singletons")):
            raise ValueError("Changed isolated treatment")


def run(d,dest):
    validate()
    dest.mkdir()
    tags = {"N":NATIVE}
    if choices():
        tags["I"] = choices()[0]
    clock = {}
    with timed(clock,"source"):
        s = cache(d,"R135","phy")
        outer = cache(d,"R272","arms")
        control = controls(d)[-1]["phy"]
    with timed(clock,"new"):
        calls = internal(d,s,list(tags.values()))
        inside = {"0":np.empty(0,np.int64),**{k:calls[v] for k,v in tags.items()}}
        np.savez_compressed(dest/"new.npz",**inside)
    with timed(clock,"outcomes"):
        data = list(screen(d,s,control,outer,inside))
        verify(data,d,tags)
        table(dest/"scores.tsv",data)
    write(dest/"verified.json",dict(dataset=d.name,clock=clock,job=os.environ["SLURM_JOB_ID"],tags=tags,
          source=digest(__file__),policy=digest(policies.__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(Dataset(sys.argv[1]),REC/"results"/sys.argv[2])
