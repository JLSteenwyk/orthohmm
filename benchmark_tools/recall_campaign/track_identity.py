"""R383. Single-channel HMM conflict rule, checked against the broad development screen."""
import os
import sys

import numpy as np
import track_panel as trial
from common import HERE,REC,WORKING,digest,timed,task_cpus,write
from family_space import compact
from panel import rows
from partial_review import source
from reference import packed,contains
from report import table
from screen_combine import cache
from sim_replay import summary

job,probe = trial.job,trial.probe
lookup = probe.prior.index


def policy():
    build = job.census.validate()
    choice = trial.lock()[1]
    if choice["winner"]!="contiguous:separated:any:moderate:once:join":
        raise ValueError("Unsupported policy")
    return build,choice


def warrants(db,sp,tr,z,cpu):
    """Use one directed ranking; tied leading scores do not establish a competitor."""
    x,y,a = tr
    n = len(sp)
    qslots,ix = np.unique(y*n+sp[a],return_inverse=True)
    query,taxa = np.divmod(qslots,n)
    w = np.full(len(query),-1,np.int64)
    sent = 0
    if len(query):
        rank = job.ranking.Rank(db,cpu)
        for t in np.unique(taxa):
            use = np.flatnonzero(taxa==t)
            nominees = rank(query[use],np.flatnonzero(sp==t),5)
            rows_,columns = np.where(nominees>=0)
            key = query[use[rows_]]*n+nominees[rows_,columns]
            loc = lookup(z["keys"],key)
            scores = np.full(nominees.shape,-np.inf)
            scores[rows_,columns] = z["score"][loc]
            top = scores.max(axis=1)
            unique = (scores==top[:,None]).sum(axis=1)==1
            keep = np.flatnonzero(unique&np.isfinite(top))
            w[use[keep]] = nominees[keep,scores[keep].argmax(axis=1)]
            sent += len(key)
    return w[ix],len(query),sent


def permitted(g,sp,tr,b,native,z):
    x,y,a = tr
    n = len(sp)
    keep = np.flatnonzero(b>=0)
    x,y,a,b = (p[keep] for p in (x,y,a,b))
    hit = lookup(z["keys"],y*n+b)
    reverse = lookup(z["keys"],b*n+y)
    test = (z["score"][hit]>z["score"][lookup(z["keys"],y*n+a)])
    test &= (np.minimum(z["evalue"][hit],z["evalue"][reverse])<.01)
    test &= ~(contains(native,packed(x,b,n))|contains(native,packed(y,a,n)))
    if np.any(a[test]==b[test]) or np.any(sp[a]!=sp[b]) or np.any(g[x]!=g[a]):
        raise ValueError("Incorrect local context")
    return tuple(k[test] for k in (x,y,a,b))


def conflicts(links,n,scores):
    x,y,a,b = links
    def affinity(k,l):
        return (scores["ratio"][lookup(scores["keys"],k*n+l)]+
                scores["ratio"][lookup(scores["keys"],l*n+k)])/2
    def significant(k,l):
        return (scores["evalue"][lookup(scores["keys"],k*n+l)]<.01)|(
                scores["evalue"][lookup(scores["keys"],l*n+k)]<.01)
    other = np.maximum.reduce([affinity(u,v) for u,v in ((x,y),(a,b),(x,b),(y,a))])
    strong = (affinity(x,a)>other)&(affinity(y,b)>other)
    strong &= significant(x,a)&significant(y,b)
    return np.unique(packed(x[strong],y[strong],n))


def apply(g,extra,veto):
    n = len(g)
    idx = lookup(extra,veto)
    x,y = np.divmod(extra,n)
    code = packed(g[x],g[y],n)
    banned = np.unique(code[idx])
    mask = ~contains(banned,code)
    a,b = np.divmod(np.unique(code[mask]),n)
    if len(np.unique(np.r_[a,b]))!=2*len(a):
        raise ValueError("Disjoint groups required")
    target = np.arange(n,dtype=np.int32)
    target[b] = a
    return target[g],extra[mask],len(a)


def refine(db,g,sp,extra,native,z,cpu):
    tr = job.triads(extra,native,g,sp)
    b,slots,candidates = warrants(db,sp,tr,z,cpu)
    if not len(b):
        links = (np.empty(0,np.int64),)*4
    else:
        links = permitted(g,sp,tr,b,native,z)
    edges = probe.prepare(links,len(g))
    scores = probe.score(db,sp,edges,cpu)
    if len(edges):
        _,before,after = np.intersect1d(z["keys"],scores["keys"],return_indices=True)
        if not all(np.array_equal(z[k][before],scores[k][after]) for k in ("score","evalue")):
            raise ValueError("New scores differ from R338")
    veto = conflicts(links,len(g),scores)
    new,add,k = apply(g,extra,veto)
    return new,add,dict(triples=len(b),slots=slots,nominees=candidates,
        quartets=len(links[0]),directions=len(scores["keys"]),conflicts=len(veto),
        unfiltered=len(extra),additions=len(add),joins=k)


def real(name,clock):
    root = REC/f"results/R379-{name}"
    if source(root)["lock"]!=policy()[1]:
        raise ValueError("Wrong choice")
    with timed(clock,"inputs"):
        d = trial.real.Input(name)
        cp,db,sp,_ = job.probe.prepare(name)
        if not np.array_equal(d.sp,sp) or list(db.ids)!=list(d.ids):
            raise ValueError("Bad ordering")
        control = cache(d,"R135","phy")
        g = compact(control["groups"])
        extra = cache(d,"R357","placements")["extra"]
        raw = cache(d,"R338","hits")
        z = job.ranking.subset(raw,np.union1d(raw["pool"],raw["contiguous"]),len(g))
    with timed(clock,"sparse"):
        new,add,meta = refine(db,g,sp,extra,control["keys"],z,task_cpus())
    previous = cache(d,"R379","winner")
    if not all(np.array_equal(a,previous[key]) for key,a in (("final",new),("original",g),("extra",add))):
        raise ValueError("Wrong real assignments")
    return [dict(case=name,**meta)]


def simulations(clock):
    root = REC/"results/R378-exposed"
    source(root)
    expected = {f"{v['stage']}_{v['condition']}_{v['seed']}":v for v in rows(root/"cases.tsv")
                if v["experiment"]==trial.CHOICE}
    exposures = [REC/f"results/R375-p{i}" for i in (0,1)]
    evidence = REC/"results/R377-exposed"
    for p in [*exposures,evidence]:
        source(p)
    results = []
    for i,(name,folder,g,_,sp,extra,native,target,_,_) in enumerate(job.census.panels()):
        key = f"{name['stage']}_{name['condition']}_{name['seed']}"
        with timed(clock,key):
            z = dict(np.load(exposures[i%2]/(key+".npz")))
            added,old,truth = (job.encode(p,len(g)) for p in (extra,native,target))
            saved = dict(np.load(evidence/(key+".npz")))
            initial = {k.split("_",1)[1]:v for k,v in saved.items() if k.startswith("contiguous_")}
            cp = folder/"out"/WORKING/"high_sensitivity_checkpoint"
            db = job.data((cp/"gene_names.txt").read_text().splitlines(),folder)
            final,add,meta = refine(db,g,sp,added,old,z,task_cpus())
            all_ = trial.study.policies(g,added,{"contiguous":initial})
            _,cover,keep,take = next(v for v in all_ if v[0]==trial.CHOICE)
            if not np.array_equal(add,added[take]) or not np.array_equal(final,cover.project(g,keep)):
                raise ValueError("Exposure changed")
            score = summary(np.sort(np.r_[old,add]),truth)
            trial.verify.check(expected.pop(key),dict(**score,joins=meta["joins"]))
            results.append(dict(case=key,**meta))
    if len(results)!=60 or expected:
        raise ValueError("Missing prior results")
    return results


def run(name,dest):
    bind = policy()
    dest.mkdir()
    clock = {}
    values = simulations(clock) if name=="exposed" else real(name,clock)
    if bind!=policy():
        raise ValueError("Changed lock")
    table(dest/"identity.tsv",values)
    write(dest/"verified.json",dict(dataset=name,job=os.environ["SLURM_JOB_ID"],clock=clock,
        choice=bind[1],code=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
