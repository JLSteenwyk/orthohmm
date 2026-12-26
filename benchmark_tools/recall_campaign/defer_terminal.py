"""R340. Trace only the selected outgoing query -> weighted profile paths."""
import os
import sys
import numpy as np
from numba import njit,prange,set_num_threads

import terminal_real as panel
from terminal_evidence import model
from common import HERE,REC,WORKING,digest,timed,task_cpus,write
from partial_review import source
from report import table
from scope import composition

LABEL = "all_general_base_best"
pe,rules = model.pe,panel.rules


@njit(cache=True,parallel=True)
def direct(emit,off,length,insert,trans,flat,starts,widths,q,p):
    info = np.zeros((len(q),6),np.int64)
    for i in prange(len(q)):
        a,b = q[i],p[i]
        gene = flat[starts[a]:starts[a]+widths[a]]
        info[i] = model.span._span_one(emit[off[b]:off[b]+length[b]],insert,trans,gene,0)
    return info


def shortlist(u,v,pl,ql,raw,e,overlap,count):
    # Overlapping candidates, including ineligible E-values below .05,
    # are still allowed to defeat a disjoint match. No shortcuts here.
    strength = raw.astype(np.int64)/np.sqrt(np.minimum(ql,pl))
    gap = rules.separation(u,v,strength,count,np.ones(len(v),bool))
    return np.flatnonzero((gap>0)&~overlap&(e<1e-4))


def predict(g,sp,h,db,cpu,clock,library):
    profiles,emissions = library
    length,off,trans = (profiles[k] for k in ("length","offset","transition"))
    insert = np.full(20,-1,np.int8)
    with timed(clock,"nominate"):
        proposals = model.candidates(g,sp,db,profiles,h)
    with timed(clock,"local"):
        q,p = proposals["q"],proposals["p"]
        raw = pe._score_profile_pairs(emissions,insert,trans,off,length,db,
                np.column_stack((p,q)),0,cpu) if len(q) else np.empty(0,np.int32)
        spaces = np.bincount(sp,weights=db.lengths)
        e = model.heuristic(raw,length[p],spaces[sp[q]])
        take = e<.05
        z = {k:v[take] for k,v in proposals.items()}
        q,p = z["q"],z["p"]
        raw = raw[take]
        u,v = g[q],profiles["source"][p]
        size,_,_,masks = composition(g,sp)
        if np.any(u==v):
            raise ValueError("Self candidate")
        z.update(src=u,target=v,ql=db.lengths[q],pl=length[p],e=e[take],
                 overlap=np.any(masks[u]&masks[v],axis=1),raw=raw)
    with timed(clock,"choose"):
        pick = shortlist(u,v,z["pl"],z["ql"],raw,z["e"],z["overlap"],len(size))
    with timed(clock,"span"):
        matches = direct(emissions,off,length,insert,trans,db.flat_sequences,db.offsets,
                         db.lengths,q[pick],p[pick])
        if not np.array_equal(raw[pick],matches[:,0]):
            raise ValueError("HMM and direct spans disagree")
        accept = pick[2*matches[:,5]>=np.minimum(z["ql"][pick],z["pl"][pick])]
    counts = dict(nominated=len(take),retained=len(p),traced=len(pick),joins=len(accept))
    return u[accept],v[accept],counts,(z,pick,matches)


def prove(folder,g,sp,db,u,v,counts,audit):
    z,pick,matches = audit
    with np.load(folder/"traced.npz") as files:
        old = dict(files)
    for name,value in z.items():
        if not np.array_equal(value,old["full"][:,0] if name=="raw" else old[name]):
            raise ValueError("Unmatched R313 feature: "+name)
    if not np.array_equal(matches,old["full"][pick]):
        raise ValueError("Unmatched spans")
    expected, = [(a,b) for label,a,b in rules.policy(g,sp,db.lengths,old) if label==LABEL]
    if not np.array_equal(expected,(u,v)):
        raise ValueError("Reordered or incorrect joins")
    row, = panel.rows(folder/"counts.tsv")
    if int(row["tested"])!=counts["nominated"] or int(row["traced"])!=counts["retained"]:
        raise ValueError("Wrong counts")


def run(name,dest):
    if LABEL not in panel.eligible():
        raise ValueError("Unapproved policy")
    folder = REC/f"results/R313-{name}"
    stamp = source(folder)
    bank = panel.bank
    bank.worker_check = panel.verify
    bank.check_spawn()
    build = panel.verify()
    if (stamp["driver"]!=digest(panel.__file__) or build!=stamp["build"] or
        stamp["method"]!=digest(model.__file__) or stamp["rules"]!=digest(rules.__file__)):
        raise ValueError("Parent drift")
    cpu = task_cpus()
    set_num_threads(cpu)
    dest.mkdir()
    clock = {}
    with timed(clock,"input"):
        d = panel.Input(name)
        cp,db,sp,_ = bank.prepare(name)
        if (digest(cp/"gene_names.txt")!=digest(d.out/WORKING/"high_sensitivity_checkpoint/gene_names.txt")
                or not np.array_equal(sp,d.sp)):
            raise ValueError("Different gene order")
        g = panel.compact(panel.cache(d,"R135","seq")["groups"])
        data = panel.cache(d,"R201","prior")
        h = panel.Leaders(*(data[k] for k in ("offset","target","score","runner")))
    with timed(clock,"weighted"):
        library = panel.profiles(g,sp,db,cpu)
    u,v,counts,audit = predict(g,sp,h,db,cpu,clock,library)
    del library
    with timed(clock,"proof"):
        prove(folder,g,sp,db,u,v,counts,audit)
        np.savez_compressed(dest/"joins.npz",left=u,right=v)
    baseline, = [float(r["baseline_cpu_s"]) for r in panel.rows(HERE/"R200_search.tsv")
                  if r["dataset"]==name and r["source"]=="R098"]
    stats = []
    for k in ("cpu_s","wall_s"):
        old = sum(stamp["clock"][t][k] for t in ("weighted","nominate","local","band","span"))
        new = sum(clock[t][k] for t in ("weighted","nominate","local","choose","span"))
        stats.append(dict(metric=k,original=old,deferred=new,ratio=old/new,
                          cpu_fraction=new/baseline if k=="cpu_s" else None,
                          threads=cpu,previous_threads=stamp["cpu"],**counts))
    table(dest/"cost.tsv",stats)
    table(dest/"stages.tsv",[dict(stage=k,**v) for k,v in clock.items()])
    if build!=panel.verify():
        raise ValueError("Build drift")
    write(dest/"verified.json",dict(dataset=name,job=os.environ["SLURM_JOB_ID"],clock=clock,
        driver=digest(__file__),method=digest(model.__file__),rules=digest(rules.__file__),
        parent=digest(folder/"verified.json"),build=build,policy=LABEL,
        files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
