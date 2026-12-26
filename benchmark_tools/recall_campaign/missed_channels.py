"""R331. Family versus direct evidence for disjoint misses on the fixed R330 panel."""
import os
import sys

import numpy as np

import paired_competitor as compare
from common import HERE,REC,digest,read,timed,write
from family_space import compact,edge_keys,between,admissible
from panel import rows
from reference import contains,packed
from report import table
from screen_bridge import get_hits
from screen_combine import cache
from screen_sparse import read_extra
from scores import Outcome


def scope(pool,r,z,control,g,masks):
    x,y = r.x,r.y
    separated = (g[x]!=g[y])&(control.can[x]!=control.can[y])&(control.pre[x]!=control.pre[y])
    separated &= ~np.any(masks[g[x]]&masks[g[y]],axis=1)
    if not np.array_equal(x,z["x"]) or not np.array_equal(y,z["y"]):
        raise ValueError("Mismatched labels")
    base = pool&separated&r.positive&r.eligible
    return dict(disjoint_direct=base&z["significant"],
        disjoint_profile=base&~z["significant"]&z["profile_hit"],
        disjoint_uncalled=base&~z["significant"]&~z["profile_hit"]&z["would_pass"],
        disjoint_weak=base&~z["significant"]&~z["profile_hit"]&~z["would_pass"])


def access(x,y,sp,seq,rep):
    # sp is zero based. A direct query is only offered to a missing taxon.
    n = int(sp.max())+1
    seen = np.unique(seq.astype(np.int64)*n+sp)
    def reachable(a,b):
        return rep[a]&~contains(seen,seq[a].astype(np.int64)*n+sp[b])
    return reachable(x,y)|reachable(y,x)


def inspected(d,control,official,g,arm):
    from sparse_search import representatives
    from stages import checked
    known = {(r["endpoint"],r["scope"]):r for r in rows(HERE/"R330_causes.tsv")
                 if r["mode"]=="phy" and r["dataset"]==d.name}
    ck = REC/f"results/R001-{d.name}"
    if digest(ck/"seq.npy")!=read(ck/"replay.json")["files"]["seq.npy"]:
        raise ValueError("Changed sequence partition")
    lengths = checked(REC/f"results/R003-{d.name}","trace.npz","trace")["lengths"]
    seq = np.load(ck/"seq.npy")
    rep = np.zeros(d.n,bool)
    rep[representatives(seq,d.sp,lengths,3)[0]] = True
    n,_,_,masks = compare.composition(g,d.sp)
    ok = admissible(g,control.pre,control.can,d.groups("phy"))
    for r in d.refs:
        ours = (Outcome(r,pairs=arm["keys"]) if r.qfo else Outcome(r,groups=g))
        z = cache(d,"R005",r.name)
        comp = official(r)
        for name,where in scope(~ours.tp,r,z,control,g,masks).items():
            ref = known[r.name,name]
            if int(where.sum())!=int(ref["missed"]) or int(comp[where].sum())!=int(ref["of_unique"]):
                raise ValueError("R330 mismatch")
            x,y = r.x[where],r.y[where]
            u,v = g[x],g[y]
            yield r.name,name,dict(of=comp[where],original=r.keys[where],edge=edge_keys(g,x,y),
               profile_edge=edge_keys(arm["groups"],x,y),shared=z["shared"][where],
               four=z["four"][where],shortlist=z["shortlist"][where],selected=z["selected"][where],
               offered=access(x,y,d.sp,seq,rep),intact=ok[u]&ok[v],
               length_ratio=np.minimum(lengths[x],lengths[y])/np.maximum(lengths[x],lengths[y]),
               single=(n[u]==1)&(n[v]==1),both=(n[u]>1)&(n[v]>1))


def channels(d,g,items,clock):
    unique = np.unique(np.concatenate([item["edge"] for _,_,item in items]))
    for k,run in enumerate(("primary","R053","R061","R185")):
        with timed(clock,run):
            if k==0:
                x,y = get_hits(d)[:2]
            else:
                data = read_extra(d,run) if k<3 else cache(d,run,"hits")
                x,y = data["x"],data["y"]
                individual = np.unique(packed(x,y,d.n))
            whole = between(g,unique,x,y)>0
            for _,kind,item in items:
                item[run] = whole[np.searchsorted(unique,item["edge"])]
                item["direct_"+run] = (contains(individual,item["original"]) if k else
                              np.full(len(item["of"]),kind=="disjoint_direct"))
                if np.any(item["direct_"+run]&~item[run]):
                    raise ValueError("Direct link absent in group")
    with timed(clock,"R230"):
        profiles = cache(d,"R230","features")
        if np.any(np.diff(profiles["key"])<=0):
            raise ValueError("Profile order changed")
        for _,_,item in items:
            item["R230"] = contains(profiles["key"][profiles["raw"]>=20],item["profile_edge"])


def summarize(items):
    for ep,name,info in items:
        for comparison,selected in (("all",np.ones(len(info["of"]),bool)),
                                   ("of_only",info["of"]),("common_miss",~info["of"])):
            exists = np.zeros(len(selected),bool)
            direct = np.zeros(len(selected),bool)
            count = lambda b:int((selected&b).sum())
            for run in ("primary","R053","R061","R185","R230"):
                prior = exists.copy()
                exists |= info[run]
                if run!="R230":
                    direct |= info["direct_"+run]
                if np.any(direct&~exists):
                    raise ValueError("Non-monotone evidence")
                yield dict(endpoint=ep,category=name,comparison=comparison,channel=run,
                     denominator=count(selected),gene_direct=count(direct),indirect=count(exists&~direct),
                     evidence_added=count(exists&~prior),unsupported=count(~exists),
                     pairs_of_groups=len(np.unique(info["edge"][selected&~exists])),
                     no_word=count(~exists&~info["shared"]),under_four=count(~exists&~info["four"]),
                     shortlist=count(~exists&info["shortlist"]),selected=count(~exists&info["selected"]),
                     representative=count(~exists&info["offered"]),intact=count(~exists&info["intact"]),
                     both_singletons=count(~exists&info["single"]),both_multigene=count(~exists&info["both"]),
                     similar_length=count(~exists&(info["length_ratio"]>=.5)))


def run(name,out):
    compare.validate()
    out.mkdir()
    clock = {}
    with timed(clock,"load"):
        d = compare.Dataset(name)
        control = compare.Input(name)
        if name=="qfo":
            pairs = compare.native(d)
            official = lambda ref:ref.prediction(pairs=pairs)
        else:
            reported = compare.strata.controls(d)["OF3_Orthogroups"]
            official = lambda ref:ref.prediction(groups=reported)
        arm = cache(d,"R135","phy")
        g = compact(arm["groups"])
        items = list(inspected(d,control,official,g,arm))
    channels(d,g,items,clock)
    table(out/"channels.tsv",list(summarize(items)))
    write(out/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=name,clock=clock,
        source=digest(HERE/"R330_causes.tsv"),code=digest(__file__),
        files={p.name:digest(p) for p in out.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
