"""R377. Contrast whole competing-copy quartets rather than isolated top hits."""
import os
import sys

import numpy as np
import track_occupancy as prior
from common import REC,WORKING,timed,task_cpus,digest,write
from partial_review import source
from reference import contains,packed
from report import table

job = prior.job
probe = job.probe
CHANNELS = ("full",*job.WIDTHS.values())


def prepare(links,n):
    x,y,a,b = links[:4]
    return np.unique(np.concatenate([packed(i,j,n) for i,j in (
        (x,a),(y,b),(x,y),(a,b),(x,b),(y,a))]))


def score(db,sp,edges,cpu):
    """Same-species and diagonal scores are needed here, not just homolog calls."""
    n = len(sp)
    x,y = np.divmod(edges,n)
    if not len(edges):
        return {k:np.empty(0,np.int64 if k=="keys" else float)
                for k in ("keys","score","evalue","ratio")}
    if np.any(x>=y) or np.any(np.diff(edges)<=0) or edges[0]<0:
        raise ValueError("Noncanonical or repeated pair")
    nodes = np.unique(np.r_[x,y])
    keys = np.sort(np.r_[edges,y*n+x,nodes*(n+1)])
    q,t = np.divmod(keys,n)
    _,c = np.unique(q,return_counts=True)
    lengths = db.lengths[nodes]
    engine = probe.engine
    flat = probe.secondary._gather(db.flat_sequences,db.offsets[nodes],lengths)
    subset = probe.secondary.SpeciesSequences("quartet",range(len(nodes)),flat,
                                      np.cumsum(lengths,dtype=np.int64)-lengths,lengths)
    dbsize = np.bincount(sp,weights=db.lengths).astype(np.int64)[sp[nodes]]
    matrix = "BLOSUM62"
    hits = engine._score_candidates(subset,subset,np.searchsorted(nodes,t).astype(np.int32),
        np.r_[0,np.cumsum(c,dtype=np.int64)],engine.get_matrix(matrix),
        engine.get_background_freqs(matrix),*engine.get_ka_params(matrix),
        64,cpu,use_gpu=False,database_sizes=dbsize)
    if (not np.array_equal(nodes[hits.query_indices],q) or not np.array_equal(nodes[hits.target_indices],t)
        or not np.isfinite(hits.scores).all() or np.any(np.isnan(hits.evalues))):
        raise ValueError("HMM score order or range")
    scale = np.sqrt(db.lengths[q].astype(float)*db.lengths[t])
    raw = np.rint(scale*hits.scores)
    diagonal = raw[q==t]
    if (len(diagonal)!=len(nodes) or np.any(diagonal<=0) or np.any(raw<0)
        or not np.array_equal(raw/scale,hits.scores)):
        raise ValueError("Inexact raw HMM score")
    return dict(keys=keys,score=hits.scores,evalue=hits.evalues,ratio=raw/diagonal[hits.query_indices])


def estimate(xa,yb,xy,ab,xb,ya):
    # Sum models linear distances; the product order models negative log distances.
    # A zero product or any unresolved winning tie is deliberately not affirmative.
    a = (xa+yb>xy+ab)&(xa+yb>xb+ya)
    b = (xa*yb>xy*ab)&(xa*yb>xb*ya)
    strict = np.minimum(xa,yb)>np.maximum(xb,ya)
    return dict(linear=a,product=b,consistent=a&b,preference=(xa>xb)&(yb>ya),
        strict=strict,over_both=strict&(np.minimum(xa,yb)>np.maximum(xy,ab)))


def features(links,z,g,sp,native):
    x,y,a,b,ev = links
    n = len(sp)
    if (np.any(sp[a]!=sp[b]) or np.any(a==b) or np.any(sp[x]==sp[y])
        or np.any(sp[x]==sp[a]) or np.any(sp[y]==sp[a])
        or not np.all(contains(native,packed(x,a,n)))):
        raise ValueError("Not four distinct genes anchored by a native pair")
    def ix(u,v):
        return prior.index(z["keys"],u*n+v)
    def sim(u,v):
        return (z["ratio"][ix(u,v)]+z["ratio"][ix(v,u)])/2
    def value(u,v):
        return np.minimum(z["evalue"][ix(u,v)],z["evalue"][ix(v,u)])
    if not np.array_equal(ev,z["evalue"][ix(y,b)]):
        raise ValueError("Calibration changed")
    checks = estimate(*(sim(u,v) for u,v in ((x,a),(y,b),(x,y),(a,b),(x,b),(y,a))))
    return dict(link=packed(x,y,n),species=sp[a],side=x<y,outside=g[a]!=g[b],
        unpaired=~(contains(native,packed(x,b,n))|contains(native,packed(y,a,n))),
        anchor=value(x,a),alternative=value(y,b),**checks)


def assess(db,sp,g,native,evidence,cpu,channels=CHANNELS):
    proposed = {k:prior.proposals(evidence,sp,k) for k in channels}
    edges = np.unique(np.concatenate([prepare(v,len(sp)) for v in proposed.values()]))
    scores = score(db,sp,edges,cpu)
    a,old,new = np.intersect1d(evidence["keys"],scores["keys"],return_indices=True)
    if not all(np.array_equal(evidence[k][old],scores[k][new]) for k in ("score","evalue")):
        raise ValueError("Re-evaluated HMM hits changed")
    out = {k:features(v,scores,g,sp,native) for k,v in proposed.items()}
    return out,dict(directions=len(scores["keys"]),shared=len(a),quartets=sum(len(x[0]) for x in proposed.values()))


def run(dest):
    build = job.census.validate()
    srcs = [REC/f"results/R375-p{i}" for i in (0,1)]
    if any(source(p)["code"]!=digest(job.__file__) for p in srcs):
        raise ValueError("Changed search")
    dest.mkdir()
    records,clock = [],{}
    for i,(meta,folder,g,_,sp,extra,native,_,_,_) in enumerate(job.census.panels()):
        key = f"{meta['stage']}_{meta['condition']}_{meta['seed']}"
        with timed(clock,key):
            d = dict(np.load(srcs[i%2]/(key+".npz")))
            pairs = job.encode(native,len(g))
            if not np.array_equal(d["tr"],job.triads(job.encode(extra,len(g)),pairs,g,sp)):
                raise ValueError("Wrong proposals")
            cp = folder/"out"/WORKING/"high_sensitivity_checkpoint"
            names = (cp/"gene_names.txt").read_text().splitlines()
            panels,stats = assess(job.data(names,folder),sp,g,pairs,d,task_cpus())
            np.savez_compressed(dest/(key+".npz"),**{k+"_"+f:a for k,items in panels.items()
                                                     for f,a in items.items()})
            records.append(dict(**meta,**stats))
    if build!=job.census.validate() or len(records)!=60:
        raise ValueError("Changed arm")
    table(dest/"audit.tsv",records)
    write(dest/"verified.json",dict(dataset="exposed",code=digest(__file__),search=digest(job.__file__),
           ranking=digest(prior.__file__),clock=clock,job=os.environ["SLURM_JOB_ID"],
           files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
