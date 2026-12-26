"""R439. Paired substitution differences on common sites, not site-independent tests."""
import os
import sys

import numpy as np
from numba import njit,prange,set_num_threads

from teacher_data import Input
from orthohmm.search.matrices import FULL_CHAR_TO_IDX,BLOSUM62
from calibration_real import LABELS
from common import HERE,REC,PHY,digest,read,task_cpus,timed,write
from panel import rows
from partial_review import source
from quartets import chars
from report import table
from screen_combine import cache
from stress_cli import validate


def scores():
    matrix = BLOSUM62.astype(np.int32)
    diag = np.diag(matrix)
    s = (2*matrix-diag[:,None]-diag[None,:])
    if not np.array_equal(s,s.T) or np.any(s>0):
        raise ValueError("Inconsistent score scale")
    return s


@njit(cache=True)
def scaled(s,s2,cross,n,n2,k):
    mean = s/n
    var = (s2-2*mean*cross+mean*mean*n2)*k/(k-1.)
    return s/np.sqrt(max(1.,var))


@njit(cache=True)
def triple(x,y,z,sim):
    # (XY-XZ), (YZ-XZ), (YZ-XY); preserve both paired covariance
    # and the number of comparable sites in each alignment block.
    n = n2 = k = 0
    p = q = r = pp = qq = rr = pn = qn = rn = 0.
    for start in range(0,len(x),32):
        s = t = u = 0.
        j = 0
        for col in range(start,min(len(x),start+32)):
            a,b,c = x[col],y[col],z[col]
            if a>=20 or b>=20 or c>=20:
                continue
            j += 1
            s += sim[a,b]
            t += sim[a,c]
            u += sim[b,c]
        if j:
            a1,b1,c1 = s-t,u-t,u-s
            n += j
            n2 += j*j
            k += 1
            p,q,r = p+a1,q+b1,r+c1
            pp,qq,rr = pp+a1*a1,qq+b1*b1,rr+c1*c1
            pn,qn,rn = pn+a1*j,qn+b1*j,rn+c1*j
    if n<48 or k<4:
        return n,False,0.,0.
    focal = scaled(p,pp,pn,n,n2,k)
    duplicate = min(scaled(q,qq,qn,n,n2,k),scaled(r,rr,rn,n,n2,k))
    return n,True,focal,max(focal,duplicate)


@njit(cache=True,parallel=True)
def all_pairs(matrix,sp,start,order,x,y,sim):
    result = np.empty((len(x),6),np.float32)
    for i in prange(len(x)):
        first,second = x[i],y[i]
        seen = usable = 0
        smallest = matrix.shape[1]
        direct = allow = 1.e9
        for direction in range(2):
            u,v = (first,second) if direction==0 else (second,first)
            t = sp[v]
            for p in range(start[t],start[t+1]):
                w = order[p]
                if w==v:
                    continue
                seen += 1
                n,valid,a,b = triple(matrix[u],matrix[v],matrix[w],sim)
                smallest = min(smallest,n)
                if valid:
                    usable += 1
                    direct = min(direct,a)
                    allow = min(allow,b)
        sites = 0
        for col in range(matrix.shape[1]):
            sites += int(matrix[first,col]<20 and matrix[second,col]<20)
        result[i,0] = seen
        result[i,1] = usable
        result[i,2] = smallest if seen else 0
        result[i,3] = sites
        result[i,4] = direct if usable else 0.
        result[i,5] = allow if usable else 0.
    return result


def evaluate(aligned,sp,x,y):
    if (aligned.ndim!=2 or len(sp)!=len(aligned) or len(sp)==0 or np.any(sp<0)
        or len(x)!=len(y) or np.any(x<0) or np.any(y<0) or np.any(sp[x]==sp[y])):
        raise ValueError("Bad family")
    table_ = np.array([FULL_CHAR_TO_IDX[i] for i in range(256)],np.uint8)
    order = np.argsort(sp,kind="stable")
    start = np.searchsorted(sp[order],np.arange(sp.max()+2))
    result = all_pairs(table_[aligned],sp,start,order,x,y,scores())
    if (not np.isfinite(result).all() or np.any(result[:,1]>result[:,0])
            or np.any(result[:,4]>result[:,5]) or np.any(result[:,2]>result[:,3])):
        raise ValueError("Unexpected block summaries")
    return result


def run_family(d,names,folder,i,genes,keys,record,required=None):
    genes = np.sort(genes)
    x,y = np.divmod(keys,d.n)
    u,v = np.searchsorted(genes,x),np.searchsorted(genes,y)
    if not np.array_equal(genes[u],x) or not np.array_equal(genes[v],y):
        raise ValueError("Outside alignment")
    filename = f"Family{i:07d}.faa"
    sha = digest(folder/"alignments"/filename)
    if required is not None and sha!=required:
        raise ValueError("Changed alignment")
    aligned = chars(folder,filename,genes,names)
    tests = evaluate(aligned,d.sp[genes],u,v)
    record.update(genes=len(genes),columns=aligned.shape[1],pairs=len(keys),opponents=int(tests[:,0].sum()),
                  comparisons=int(tests[:,1].sum()),sha256=sha)
    return tests


def assignment(keys,owners,n):
    if np.any(np.diff(keys)<=0) or not np.array_equal(owners[keys//n],owners[keys%n]):
        raise ValueError("Different families")
    groups = owners[keys//n]
    index = np.argsort(groups,kind="stable")
    units,offset,size = np.unique(groups[index],return_index=True,return_counts=True)
    return {int(i):index[j:j+k] for i,j,k in zip(units,offset,size,strict=True)}


def external(d,names,stats):
    ref = cache(d,"R424","rates")
    keys = ref["keys"]
    index = np.argsort(ref["source"],kind="stable")
    cases = [r for r in rows(HERE/"R424_families.tsv") if r["dataset"]==d.name]
    offset = np.searchsorted(ref["source"][index],np.arange(len(cases)+1))
    if offset[0]!=0 or offset[-1]!=len(keys) or np.any(np.diff(keys)<=0):
        raise ValueError("Coverage mismatch")
    output = np.empty((len(keys),6),np.float32)
    stored = {}
    if d.name=="qfo":
        base = REC/"results/R114b-qfo"
        source(base)
        stored = read(base/"hashes.json")
    inputs = {}
    for tag in LABELS[d.name]:
        base = REC/f"results/{tag}-{d.name}"
        item, = (r for r in rows(HERE/f"{tag}_jobs.tsv") if r["dataset"]==d.name)
        source(base,item["sha256"])
        inputs[tag] = base,read(base/"records.json")
    for j,case in enumerate(cases):
        tag,i = case["tag"],int(case["index"])
        block = index[offset[j]:offset[j+1]]
        if len(block)!=int(case["pairs"]):
            raise ValueError("Missing events")
        if not len(block):
            continue
        path,parts = inputs[tag]
        meta = dict(kind="external",source=tag,index=i)
        check = read(path/"checkpoints"/f"Family{i:07d}.json")
        if check["raw_tree_sha256"]!=case["raw"] or check["rooted_tree_sha256"]!=case["rooted"]:
            raise ValueError("Changed trees")
        sha = stored.get(f"{tag}_Family{i:07d}.faa")
        output[block] = run_family(d,names,path,i,parts[i],keys[block],meta,sha)
        stats.append(meta)
        if j%100==0:
            print("external",j,len(cases),flush=True)
    return dict(keys=keys,values=output)


def internal(d,names,stats):
    data = cache(d,"R430","resolutions")
    use = (data["unchanged"]==0)&np.logical_or.reduce([v>0 for k,v in data.items()
                                                        if k not in ("keys","unchanged")])
    keys = data["keys"][use]
    path = REC/"results/R119-qfo"
    source(path)
    hashes = read(path/"hashes.json")
    genes = np.argsort(d.can,kind="stable")
    offset = np.searchsorted(d.can[genes],np.arange(d.can.max()+2))
    output = np.empty((len(keys),6),np.float32)
    for j,(i,block) in enumerate(assignment(keys,d.can,d.n).items()):
        roster = genes[offset[i]:offset[i+1]]
        note = dict(kind="internal",source="R119",index=i)
        sha = hashes[f"Family{i:07d}.faa"]
        output[block] = run_family(d,names,d.out/PHY,i,roster,keys[block],note,sha)
        stats.append(note)
        if j%1000==0:
            print("internal",j,flush=True)
    return dict(keys=keys,values=output)


def run(name,dest):
    validate()
    set_num_threads(task_cpus())
    dest.mkdir()
    clock,stats = {},[]
    d = Input(name)
    names = list(d.ids)
    for k,fn in (("external",external),("internal",internal)):
        if k=="internal" and name!="qfo":
            continue
        with timed(clock,k):
            z = fn(d,names,stats)
            np.savez_compressed(dest/(k+".npz"),**z)
    table(dest/"alignment.tsv",stats)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],clock=clock,dataset=name,
           code=digest(__file__),source=["R424","R430","R114b","R119"],
           files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
