"""R252. Direct execution of the chosen W and P rules, with independent identity checks."""
import os
import sys

import numpy as np
from numba import njit,prange,set_num_threads

import flow_trees as driver
from flow_compatibility import compatible
from flow_score import rec
from flow_witness import witnesses
from joint_witness import reserve,retrieve
from profile_link import cross
from profile_window import margin
from profile_capacity import attributes
import profile_columns as col
from screen_combine import cache
from screen_graft import mapping
from copy_panel import P,W
from common import REC,read,write,digest,timed,task_cpus
from report import table


@njit(cache=True,parallel=True)
def consensus(seq,length,offset,pairs,matrix,width):
    """Pack (half-bit score, matched sites) into ordered signed integers, no floating DP."""
    result = np.zeros((len(pairs),2),np.int32)
    for i in prange(len(pairs)):
        a,b,center = pairs[i]
        n,m = length[a],length[b]
        x,y = offset[a],offset[b]
        radix = np.int64(min(n,m))+1
        gap,extend = 13*radix,3*radix
        best = np.int64(0)
        h = np.empty(m,np.int64)
        v = np.empty(m,np.int64)
        first = last = 0
        for r in range(n):
            lo = max(0,r+center-width)
            hi = min(m,r+center+width+1)
            if lo>=hi:
                continue
            left = horizontal = np.int64(0)
            diag = h[lo-1] if first<lo<=last else np.int64(0)
            for j in range(lo,hi):
                above = h[j] if first<=j<last else np.int64(0)
                vertical = v[j] if first<=j<last else np.int64(0)
                v[j] = max(vertical-extend,above-gap)
                horizontal = max(horizontal-extend,left-gap)
                cand = diag+radix*matrix[seq[x+r],seq[y+j]]+1
                value = max(cand,v[j],horizontal)
                left = value if value>=radix else np.int64(0)
                h[j] = left
                diag = above
                best = max(best,left)
            first,last = lo,hi
        result[i,0] = 64*(best//radix)
        result[i,1] = best%radix
    return result


def align(library,z):
    length = library["length"]
    offset = library["offset"]
    seq = library["seq"]
    selected = ~z["overlap"]
    candidates = col.pairs(z)[selected]
    if (length.ndim!=1 or offset.shape!=length.shape or np.any(length<=0)
            or np.any(length>2**20) or not np.array_equal(offset,np.r_[0,np.cumsum(length)[:-1]])
            or seq.dtype!=np.uint8 or seq.shape!=(int(length.sum()),) or np.any(seq>=20)
            or candidates.shape!=(selected.sum(),3) or candidates.dtype!=np.int32
            or np.any(candidates[:,:2]<0) or np.any(candidates[:,:2]>=len(length))
            or np.any(np.abs(candidates[:,2].astype(np.int64))>2**20)):
        raise ValueError("Invalid DP input")
    matrix = np.ascontiguousarray(col.get_matrix("BLOSUM62"))
    scores = consensus(seq,length,offset,candidates,matrix,col.WIDTH)
    return scores


def direct_profile(g,sp,lca,native,library,z,scores):
    if not len(scores):
        return np.empty(0,np.int64)
    active = ~z["overlap"]
    a,b = z["a"][active],z["b"][active]
    idx,ln = library["source"],library["length"]
    x,y = idx[a],idx[b]
    traits = attributes(g,sp,lca,native)
    if np.any(traits["masks"][x]&traits["masks"][y]):
        raise ValueError("Not disjoint")
    raw = scores[:,0]/128.
    normal = raw/np.sqrt(ln[a].astype(float)*ln[b])
    gap = margin(len(idx),a,b,normal,np.ones(len(a),bool)).min(axis=1)
    left,right = traits["loc"][x],traits["loc"][y]
    anc = lca[left,right]
    allow = ((traits["full"][x]&traits["full"][y])|((anc!=left)&(anc!=right)))
    good = (allow&(traits["size"][x]+traits["size"][y]<=300)&(raw>=20)
              &(scores[:,1]*2>=np.maximum(ln[a],ln[b]))&(gap>=.2))
    x,y = x[good],y[good]
    if len(np.unique(np.r_[x,y]))!=2*len(x):
        raise ValueError("Cannot reuse source")
    offsets = np.r_[0,np.cumsum(np.bincount(g))]
    return cross(x,y,np.argsort(g,kind="stable"),offsets)


def direct_w(g,sp,prior,leaders,tree):
    _,ok,_ = compatible(g,prior,tree)
    keys = tree["keys"][ok]
    votes = witnesses(sp,g,leaders,keys)
    direct,same,_,rep,_,different,counter,_,_ = votes.T
    return keys[(direct==2)|((direct>0)&(rep>0)&(same>different)&(counter==0))]


def run(name,dest):
    driver.validate()
    dest.mkdir()
    set_num_threads(task_cpus())
    clock = {}
    with timed(clock,"load"):
        d = driver.Input(name)
        plan = {"W":("R236",W),"P":("R231",P)}
        selected = cache(d,"R135","phy")
        g,old = selected["groups"],selected["keys"]
        controls = retrieve(d,selected,plan)
        data = cache(d,"R201","prior")
        h = rec.Leaders(*(data[k] for k in ("offset","target","score","runner")))
        tree = cache(d,"R223","H2")
        library,_ = col.bank.load(name)
        z = col.verified(name)
        lca = mapping(d)
        folder = REC/f"results/R229-{name}"
        file = folder/"scores.npy"
        if digest(file)!=read(folder/"verified.json")["files"]["scores.npy"]:
            raise ValueError("Bad control")
        expected = np.load(file)[~z["overlap"],4:]
    with timed(clock,"witness"):
        w = direct_w(g,d.sp,old,h,tree)
    with timed(clock,"consensus"):
        result = align(library,z)
        if not np.array_equal(result,expected):
            raise ValueError(("Different consensus alignment",np.sum(result!=expected,axis=0)))
    with timed(clock,"profile"):
        p = direct_profile(g,d.sp,lca,old,library,z,result)
    with timed(clock,"combine"):
        if not np.array_equal(w,controls["W"]) or not np.array_equal(p,controls["P"]):
            raise ValueError("Did not reconstruct WP exactly")
        new,extras,joins,dropped = reserve(g,[w,p])
        np.savez_compressed(dest/"wp.npz",W=w,P=p,WP=extras,groups=new)
    table(dest/"counts.tsv",[dict(alignments=len(result),identical=True,W=len(w),P=len(p),
         dropped=dropped,WP=len(extras),joins=joins,consensus_s=clock["consensus"]["wall_s"],
         consensus_cpu=clock["consensus"]["cpu_s"],worker_budget=task_cpus())])
    write(dest/"verified.json",dict(dataset=name,job=os.environ["SLURM_JOB_ID"],code=digest(__file__),
         clock=clock,reference=digest(file),evidence=digest(REC/f"results/R223-{name}/verified.json"),
         files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
