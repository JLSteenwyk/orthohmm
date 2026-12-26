"""R184. Separate absent evidence between whole fragments from endpoint-only search misses."""
import os
import sys
import numpy as np

from common import REC, timed, write, digest
from reference import Dataset
from report import table
from scope import composition
from scores import Outcome
from screen_bridge import get_hits
from screen_combine import cache
from screen_islands import controls
from screen_sparse import read_extra
from stages import checked


def edge_keys(g, a, b):
    x, y = g[a], g[b]
    return np.minimum(x,y).astype(np.int64)*len(g) + np.maximum(x,y)


def between(g, keys, source, target):
    if np.max(g) >= len(g) or np.min(g) < 0:
        raise ValueError("Label space")
    counts = np.zeros(len(keys),np.int64)
    if not len(keys):
        return counts
    if np.any(np.diff(keys)<=0):
        raise ValueError("Nonunique questions")
    for i in range(0,len(source),2**20):
        k = edge_keys(g,source[i:i+2**20],target[i:i+2**20])
        pos = np.searchsorted(keys,k).clip(max=len(keys)-1)
        np.add.at(counts,pos[keys[pos]==k],1)
    return counts


def admissible(g, pre, can, primary):
    # Only intact retained families, excluding refinement-shattered genes.
    broken = (np.bincount(primary)[primary]!=np.bincount(can)[can])
    broken |= (np.bincount(pre)[pre]>1) & (np.bincount(can)[can]==1)
    ok = np.ones(int(g.max())+1,bool)
    ok[g[broken]] = False
    return ok


def mean_length(g, length):
    return np.bincount(g,weights=length)/np.maximum(1,np.bincount(g))


def compact(labels):
    # Reciprocal-core splits can produce sparse labels above the gene count.
    return np.unique(labels,return_inverse=True)[1].astype(np.int32)


def split_data(d, mode, pre, seq, can, phy, lengths, prim, secondary):
    cfg = cache(d,"R135",mode)
    g = compact(cfg["groups"])
    ok = admissible(g,pre,can,phy) if mode=="phy" else admissible(g,pre,seq,seq)
    n,rich,copies,masks = composition(g,d.sp)
    avg = mean_length(g,lengths)
    records = []
    for r in d.refs:
        current = Outcome(r,pairs=cfg["keys"]) if mode=="phy" and r.qfo else Outcome(r,groups=g)
        x,y = r.x,r.y
        a,b = g[x],g[y]
        eligible = r.positive & r.eligible & ~current.tp & (a!=b)
        eligible &= ok[a]&ok[b]&~np.any(masks[a]&masks[b],axis=1)
        info = cache(d,"R005",r.name)
        if not np.array_equal(info["x"],x) or not np.array_equal(info["y"],y):
            raise ValueError("Different reference order")
        records.append((r,current,info,eligible,edge_keys(g,x[eligible],y[eligible])))
    unique = np.unique(np.concatenate([x[-1] for x in records]))
    primary = between(g,unique,*prim[:2])
    extra = between(g,unique,secondary["x"],secondary["y"])
    lengths_left = np.minimum(avg[unique//len(g)],avg[unique%len(g)])
    ratio = lengths_left/np.maximum(avg[unique//len(g)],avg[unique%len(g)])
    measurements = []
    for r,cur,evidence,pool,questions in records:
        idx = np.searchsorted(unique,questions)
        a,b = np.divmod(questions,len(g))
        any_hit = (primary[idx]+extra[idx])>0
        paired = np.minimum(rich[a],rich[b])>=2
        profile = np.maximum(rich[a],rich[b])>=2
        simple = np.maximum(copies[a],copies[b])==1
        length = ratio[idx] >= .60
        strong = evidence["would_pass"][pool]
        missing = ~any_hit
        if np.any(evidence["significant"][pool] & missing):
            raise ValueError("Missing significant family hit")
        selections = dict(all=np.ones(len(idx),bool),single_copy=simple,any_hit=any_hit,
               primary=primary[idx]>0,secondary_only=(primary[idx]==0)&any_hit,
               hit_free=missing,hit_free_viable=missing&strong,hit_free_weak=missing&~strong,
               hit_free_family=missing&profile,hit_free_both=missing&paired,
               simple_similar=length&simple,simple_hit_free=length&simple&missing,
               simple_free_profiles=length&simple&missing&profile,
               simple_free_both=length&simple&missing&paired,free_both_viable=missing&strong&paired,
               free_both_weak=missing&~strong&paired)
        for label,take in selections.items():
            pred = cur.pred.copy()
            pred[np.flatnonzero(pool)[take]] = True
            upper = Outcome(r,pred=pred,fp=cur.fp)
            if int(upper.tp.sum()-cur.tp.sum())!=int(take.sum()):
                raise ValueError("Grant not exclusive of selected")
            measurements.append(dict(mode=mode,endpoint=r.name,scope=label,remaining=cur.summary["fn"],
                  missed=int(take.sum()),source_pairs=len(np.unique(questions[take])),
                  strong=int((take&strong).sum()),profiles=int((take&profile).sum()),
                  both=int((take&paired).sum()),simple=int((take&simple).sum()),
                  families=int(ok.sum()-np.count_nonzero(ok & (n==0))),
                  upper_f1=upper.score[2],delta=upper.score[2]-cur.score[2]))
    return measurements


def run(name,dest):
    dest.mkdir()
    clock = {}
    with timed(clock,"load"):
        d = Dataset(name)
        current = controls(d)
        lengths = checked(REC/f"results/R003-{name}","trace.npz","trace")["lengths"]
        prim = get_hits(d)
        secondary = read_extra(d,"R053")
    output = []
    for mode in ("seq","phy"):
        with timed(clock,mode):
            output.extend(split_data(d,mode,*current[:-1],lengths,prim,secondary))
    table(dest/"space.tsv",output)
    write(dest/"verified.json",dict(dataset=name,job=os.environ["SLURM_JOB_ID"],clock=clock,
          source=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
