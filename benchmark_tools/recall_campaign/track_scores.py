"""R375. Look for a second copy next to a native partner in a third species."""
import os
import sys

import numpy as np

import copy_witnesses as census
import rival_search as ranking
from common import HERE,REC,WORKING,digest,timed,task_cpus,write
from panel import rows
from reference import packed,contains
from report import table
from simulate_consensus import data

probe = ranking.probe
WIDTHS = {5:"contiguous",9:"spaced"}


def encode(pairs,n):
    return np.array(sorted(int(x)*n+int(y) for x,y in pairs),np.int64)


def triads(addition,native,g,sp):
    """x-y proposed, x-z native. Query y in z's species, or the reverse."""
    n = len(sp)
    if (len(g)!=n or np.any(np.diff(addition)<=0) or np.any(np.diff(native)<=0)
        or np.any(contains(native,addition))):
        raise ValueError("Invalid pair lists")
    a,b = np.divmod(addition,n)
    if np.any(a>=b) or np.any(g[a]==g[b]) or np.any(sp[a]==sp[b]):
        raise ValueError("Invalid additions")
    left,right = np.divmod(native,n)
    active = np.zeros(n,bool)
    active[a] = active[b] = True
    use = (active[left]|active[right])&(g[left]==g[right])
    partners = census.neighbors(zip(left[use].tolist(),right[use].tolist()))
    out = []
    for x,y in zip(a.tolist(),b.tolist()):
        for i,j in ((x,y),(y,x)):
            out.extend((i,j,k) for k in sorted(partners[i]) if sp[k]!=sp[j] and sp[k]!=sp[i])
    return np.asarray(out,np.int64).reshape(-1,3).T


def channels(db,sp,tr,cpu,full=True):
    x,y,z = tr
    n,taxa = len(sp),int(sp.max())+1
    q,t = np.divmod(np.unique(y*taxa+sp[z]),taxa)
    if np.any(sp[q]==t):
        raise ValueError("Within-species slot")
    parts = {a:[] for a in WIDTHS.values()}
    rank = ranking.Rank(db,cpu)
    seen = 0
    total = []
    for taxon in np.unique(t):
        queries = q[t==taxon]
        targets = np.flatnonzero(sp==taxon)
        for width,tag in WIDTHS.items():
            picked = rank(queries,targets,width)
            i,j = np.where(picked>=0)
            parts[tag].append(queries[i]*n+picked[i,j])
        if full:
            total.append(packed(np.repeat(queries,len(targets)),np.tile(targets,len(queries)),n))
        seen += len(queries)*len(targets)
    tags = {k:np.unique(np.concatenate([np.empty(0,np.int64),*v])) for k,v in parts.items()}
    short = [packed(*np.divmod(k,n),n) for k in tags.values()]
    forced = np.unique(np.r_[packed(x,y,n),packed(y,z,n),packed(x,z,n)])
    pool = np.unique(np.concatenate([forced,*short,*total]))
    return pool,tags,dict(slots=len(q),exhaustive=seen,shortlist=sum(map(len,tags.values())),
                          required=len(forced),scored=2*len(pool))


def recover(root,g,sp,extra,native,cpu):
    n = len(g)
    tr = triads(encode(extra,n),encode(native,n),g,sp)
    names,tax,x,y,s = census.load_accuracy_checkpoint(root/"out"/WORKING/"high_sensitivity_checkpoint")
    if not np.array_equal(tax,sp):
        raise ValueError("Species mismatch")
    db = data(names,root)
    pool,parts,meta = channels(db,sp,tr,cpu)
    z = (probe.rescore(db,sp,pool,cpu) if len(pool) else dict(keys=np.empty(0,np.int64),
         score=np.empty(0,np.float64),evalue=np.empty(0,np.float64)))
    seen = probe.verify_overlap(n,z,dict(x=x,y=y,score=s))
    if len(z["keys"])!=meta["scored"] or not np.isfinite(z["score"]).all():
        raise ValueError("Missing scores")
    return dict(tr=tr,**parts,**z),dict(triples=tr.shape[1],overlap=len(seen),**meta)


def run(dest,index):
    if index not in (0,1):
        raise ValueError("Two shards")
    build = census.validate()
    cpu = task_cpus()
    if not probe.engine.is_c_available():
        raise ValueError("Expected native")
    dest.mkdir()
    expected = {f"{v['stage']}_{v['condition']}_{v['seed']}":int(v["extra"])
                for v in rows(HERE/"R373b_cases.tsv")}
    clock,totals = {},[]
    for pos,(meta,root,g,_,sp,extra,native,_,_,_) in enumerate(census.panels()):
        key = f"{meta['stage']}_{meta['condition']}_{meta['seed']}"
        if expected.pop(key)!=len(extra):
            raise ValueError("Different proposals")
        if pos%2!=index:
            continue
        with timed(clock,key):
            evidence,stats = recover(root,g,sp,extra,native,cpu)
            np.savez_compressed(dest/(key+".npz"),**evidence)
        totals.append(dict(**meta,additions=len(extra),**stats))
    if build!=census.validate() or expected or len(totals)!=30:
        raise ValueError("Stage or provenance")
    table(dest/"coverage.tsv",totals)
    write(dest/"verified.json",dict(dataset=f"p{index}",job=os.environ["SLURM_JOB_ID"],clock=clock,
          code=digest(__file__),census=digest(census.__file__),worker=ranking.provenance(),
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1],int(sys.argv[2]))
