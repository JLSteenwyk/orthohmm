"""R379. Evaluate one exposed-simulation lock, with separate sensitivity arms."""
import os
import sys

import numpy as np
import copy_decision as study
import rival_identity as verify
from common import HERE,REC,digest,timed,write,task_cpus
from family_space import compact
from panel import rows
from partial_review import source
from reference import Dataset
from report import table
from screen_combine import cache

probe = study.probe
job = study.job
real = verify.real
CHOICE = "contiguous:separated:any:moderate:once:join"
SPARSE = tuple(job.WIDTHS.values())


def order(r):
    return int(r["declines"]),-float(r["worst_dp"]),-float(r["mean_d_f1"]),r["experiment"]


def lock():
    prior = REC/"results/R378-exposed"
    signed = source(prior)
    original = list(rows(prior/"screen.tsv"))
    local = list(rows(HERE/"R378_screen.tsv"))
    if (len(original)!=288 or signed["code"]!=digest(study.__file__) or
        local!=[dict(dataset="exposed",**r) for r in original]):
        raise ValueError("Changed policy set")
    usable = [r for r in original if r["feasible"]=="True"]
    picked = min(usable,key=order)["experiment"]
    allowed = {r["experiment"] for r in usable}
    if picked!=CHOICE or len(allowed)!=31 or any(k.split(":")[0] not in SPARSE for k in allowed):
        raise ValueError("Unexpected lock")
    return allowed,dict(winner=CHOICE,screen=digest(prior/"verified.json"),code=digest(__file__),
        quartet=digest(probe.__file__),ranking=digest(probe.prior.__file__),search=digest(job.__file__),
        policy=digest(study.__file__),method=job.ranking.provenance())


def evidence(db,g,sp,extra,native,base,cpu,clock,prefix=""):
    with timed(clock,prefix+"nominate"):
        tr = job.triads(extra,native,g,sp)
        _,parts,stats = job.channels(db,sp,tr,cpu,full=False)
        required = np.unique(np.concatenate([*parts.values(),tr[1]*len(g)+tr[2]]))
        probe.prior.index(base["keys"],required)
    with timed(clock,prefix+"quartets"):
        z = dict(**{k:base[k] for k in ("keys","score","evalue")},tr=tr,**parts)
        panels,details = probe.assess(db,sp,g,native,z,cpu,SPARSE)
    return panels,dict(triples=tr.shape[1],reused=len(required),**stats,**details)


def membership(cover,g):
    sizes = np.bincount(g)
    return dict(a=cover.start,b=cover.end,n=sizes[cover.start]*sizes[cover.end])


def evaluate(d,g,native,extra,original,panels,passed,dest):
    old = real.controls(d)[-1]["phy"]
    current = [real.Outcome(r,pairs=native) if r.qfo else real.Outcome(r,groups=g) for r in d.refs]
    prev = {r["endpoint"]:r for r in rows(HERE/"R338_scores.tsv") if r["experiment"]==verify.decision.RULE
                 and r["dataset"]==d.name}
    control = study.Cover(g,extra)
    info = membership(control,g)
    full = np.ones(len(control.start),bool)
    if not np.array_equal(original,control.project(g,full)):
        raise ValueError("Changed R338 joining")
    for row in real.score(d,old,current,g,native,info,full,extra,"control"):
        other = prev.pop(row["endpoint"])
        verify.check(other,{k:row[k] for k in ("precision","recall","f1","tp","fp","fn","groups","native")})
    pending = passed.copy()
    for key,cover,keep,take in study.policies(g,extra,panels):
        if key not in pending:
            continue
        pending.remove(key)
        if key==CHOICE:
            np.savez_compressed(dest/"winner.npz",original=g,final=cover.project(g,keep),extra=extra[take])
        yield from real.score(d,old,current,g,native,info,keep,extra[take],key)
    if prev or pending:
        raise ValueError("Unverified arms")


def run(name,dest):
    build = job.census.validate()
    passed,signature = lock()
    cpu = task_cpus()
    dest.mkdir()
    clock = {}
    with timed(clock,"inputs"):
        d = real.Input(name)
        cp,db,sp,_ = job.probe.prepare(name)
        if not np.array_equal(sp,d.sp) or len(db.ids)!=d.n or list(db.ids)!=list(d.ids):
            raise ValueError("Different sequence indexing")
        ctl = cache(d,"R135","phy")
        g,native = compact(ctl["groups"]),ctl["keys"]
        state = cache(d,"R357","placements")
        if not np.array_equal(g,state["original"]):
            raise ValueError("Wrong groups")
        extra = state["extra"]
        base = cache(d,"R338","hits")
    panels,account = evidence(db,g,sp,extra,native,base,cpu,clock)
    del db,base
    with timed(clock,"save"):
        np.savez_compressed(dest/"contrasts.npz",**{k+"_"+f:v for k,z in panels.items() for f,v in z.items()})
        table(dest/"account.tsv",[account])
    with timed(clock,"scoring"):
        panel = Dataset(name)
        if not np.array_equal(sp,panel.sp) or panel.ids!=d.ids:
            raise ValueError("Bad evaluation universe")
        output = list(evaluate(panel,g,native,extra,state["final"],panels,passed,dest))
        if len(output)!=len(passed)*len(panel.refs):
            raise ValueError("Missing contrasts")
        table(dest/"scores.tsv",output)
    if (passed,signature)!=lock() or build!=job.census.validate():
        raise ValueError("Lock drift")
    write(dest/"verified.json",dict(dataset=name,job=os.environ["SLURM_JOB_ID"],clock=clock,
        driver=digest(__file__),lock=signature,cpu=cpu,files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    if sys.argv[1]=="report":
        from followup import report
        report("R379",["ob","three","qfo"],guard=real.protect)
    else:
        run(sys.argv[1],REC/"results"/sys.argv[2])
