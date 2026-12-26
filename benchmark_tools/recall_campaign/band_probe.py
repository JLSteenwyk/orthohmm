"""R468. Sequence-detectability diagnostic, never a production nomination list.

Compare the exact R003 reference trace to broader HMM scoring while retaining
the original database sizes. One composition-preserving permutation per target
controls for permissive scores, not for paralogy or the actual false-call rate.
"""
import os
import sys
import numpy as np
import orthohmm.orthohmm
import leidenalg._c_leiden
from orthohmm.search import engine

from check_secondary import prepare
from common import HERE, REC, digest, read, task_cpus, timed, write
from panel import rows
from reference import Dataset
from report import table
from scope import composition
from screen_combine import cache
from search_trace import directions, take
from stress_cli import validate


CONFIGS = (("BLOSUM62",64),("BLOSUM62",192),("BLOSUM62",0),("BLOSUM45",64),
           ("BLOSUM50",64),("BLOSUM80",64),("PAM240",64))


def detections(e):
    if e.ndim!=1 or len(e)%2 or np.isnan(e).any() or (e<0).any():
        raise ValueError("Invalid scores")
    passed = e.reshape(2,-1)<1.e-4
    return passed.any(axis=0),passed.all(axis=0)


def pack(db,active):
    seq = [db.get_sequence(i) for i in active]
    rng = np.random.default_rng(61125)
    return take(seq),take([rng.permutation(v) for v in seq])


def compare(q,t,links,bg,mat,band,cpus):
    params = engine.get_ka_params(mat)
    raw = engine._score_block(q,t,links,engine.get_matrix(mat),engine.get_background_freqs(mat),
                              band,cpus,False)
    x,y = links.T
    e = engine.multiple_database_evalues(raw,q.lengths[x],y,bg,*params)
    return raw,e


def strata(d,x,y,control):
    g = control["groups"]
    pre = np.load(REC/f"results/R001-{d.name}/pre_refine.npy")
    can = d.groups("candidate")
    masks = composition(g,d.sp)[3]
    prior = {(r["endpoint"],r["scope"]):int(r["n"]) for r in rows(HERE/"R135_remaining.tsv")}
    k = x*d.n+y
    for ref in d.refs:
        ev = cache(d,"R005",ref.name)
        pred = ref.prediction(pairs=control["keys"]) if ref.qfo else ref.prediction(groups=g)
        active = ref.positive&ref.eligible&~pred
        a,b = ref.x,ref.y
        categories = (("same_root",g[a]==g[b]),("reconciliation",can[a]==can[b]),
            ("shattered",pre[a]==pre[b]),("taxon_overlap",np.any(masks[g[a]]&masks[g[b]],axis=1)),
            ("disjoint_direct",ev["significant"]),("disjoint_profile",ev["profile_hit"]),
            ("disjoint_uncalled",ev["would_pass"]),("disjoint_weak",ref.positive))
        for label,use in categories:
            select = active&use
            keys = ref.keys[select]
            ix = np.searchsorted(k,keys)
            if (len(ix)!=prior[ref.name,label] or not np.array_equal(k[ix],keys)):
                raise ValueError("Missing or changed residual relationships")
            if len(ix):
                yield ref.name,label,ix
            active &= ~use
        if active.any():
            raise ValueError("Unaccounted errors")
        yield ref.name,"retained",np.searchsorted(k,ref.keys[ref.positive&ref.eligible&pred])
        if ref.macro:
            yield ref.name,"annotated_negative",np.searchsorted(k,ref.keys[ref.eligible&~ref.positive])


def summarize(groups,base,obs,shuffled,mat,band):
    before,both0 = detections(base)
    after,both = detections(obs)
    decoy,bothd = detections(shuffled)
    for endpoint,scope,ix in groups:
        def count(mask):
            return int(mask[ix].sum())
        yield dict(endpoint=endpoint,scope=scope,matrix=mat,band=band,n=len(ix),
                   baseline=count(before),pass_one=count(after),both=count(both),baseline_both=count(both0),
                   gained=count(after&~before),lost=count(before&~after),extra_both=count(both&~both0),
                   decoy=count(decoy),decoy_both=count(bothd))


def run(name,dest):
    validate()
    dest.mkdir()
    clock = {}
    cpus = task_cpus()
    with timed(clock,"inputs"):
        if not engine.is_c_available():
            raise ValueError("Require production kernel")
        d = Dataset(name)
        folder = REC/f"results/R003-{name}"
        trace = digest(folder/"trace.npz")
        if trace!=read(folder/"verified.json")["trace"]:
            raise ValueError("Changed trace")
        prev = dict(np.load(folder/"trace.npz"))
        _,db,sp,_ = prepare(name)
        x,y = directions(d)
        if not all(np.array_equal(a,b) for a,b in ((x,prev["x"]),(y,prev["y"]),(d.sp,sp),
                        (db.lengths,prev["lengths"]),(db.ids,d.names))):
            raise ValueError("Unmatched direction or target order")
        groups = list(strata(d,*[z[:len(x)//2] for z in (x,y)],cache(d,"R135","phy")))
        active = np.unique(x)
        query,decoy = pack(db,active)
        links = np.searchsorted(active,np.column_stack((x,y))).astype(np.int32)
        bg = np.bincount(sp,weights=db.lengths).astype(np.int64)[sp[active]]
    report = []
    arrays = {}
    for mat,band in CONFIGS:
        label = mat+"_"+str(band)
        with timed(clock,label):
            raw,obs = compare(query,query,links,bg,mat,band,cpus)
            junk,enull = compare(query,decoy,links,bg,mat,band,cpus)
        if mat=="BLOSUM62":
            if band==64 and (not np.array_equal(raw,prev["raw"]) or not np.array_equal(obs,prev["evalue"])):
                raise ValueError("Different original scores")
            if band!=64 and ((raw<last).any() or (junk<last_null).any()):
                raise ValueError("Widening lowered a score")
            last,last_null = raw,junk
        arrays[label] = raw
        arrays["null_"+label] = junk
        report.extend(summarize(groups,prev["evalue"],obs,enull,mat,band))
        print(label,clock[label],flush=True)
    table(dest/"detection.tsv",report)
    np.savez_compressed(dest/"raw.npz",**arrays)
    write(dest/"verified.json",dict(dataset=name,job=os.environ["SLURM_JOB_ID"],clock=clock,
          code=digest(__file__),trace=trace,cpus=cpus,engine=digest(engine.__file__),
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
