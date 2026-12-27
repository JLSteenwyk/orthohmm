"""R571. Counterfactual influence of taxon-specific evidence on constrained HMM unions."""
import os
import sys
import time

import numpy as np
import taxon_influence as ti
from common import HERE,REC,read,write,digest,timed
from panel import ENDPOINTS,rows
from report import table


def opportunity(mode):
    records = [r for r in rows(HERE/"R570b_capacity.tsv") if r["mode"]==mode and int(r["layer"])==1]
    if (len(records)!=len(ENDPOINTS) or {r["endpoint"] for r in records}!=set(ENDPOINTS)
            or any(not 0<=float(r["max_gain"])<=1 for r in records)):
        raise ValueError("Missing reachability check")
    return sum(float(r["max_gain"]) for r in records)/len(ENDPOINTS)


def inputs(d,mode):
    folder = REC/f"results/R570b-{d.name}"
    proof = read(folder/"verified.json")
    rec, = (v for v in rows(HERE/"R570b_jobs.tsv") if v["dataset"]==d.name)
    stamp = digest(folder/"verified.json")
    if (rec["sha256"]!=stamp or proof["code"]!=digest(ti.__file__)
            or proof["source"]!=digest(REC/f"results/R135-{d.name}/verified.json")
            or any(proof["methods"][m.__name__]!=digest(m.__file__)
                   for m in (ti.bridge,ti.graft,ti.screen_graft))):
        raise ValueError("Changed control")
    alt,data = [ti.cache(d,"R570b",mode+str(k)) for k in (0,1)]
    selected = ti.cache(d,"R135",mode)
    g = ti.compact(selected["groups"])
    if any(not np.array_equal(m["groups"],g) for m in (data,alt)):
        raise ValueError("Different frozen groups")
    return data,alt["owner"],selected,stamp


class Perturb:
    def __init__(self,mode,data,sp):
        g = data["groups"]
        self.size,_,_,self.mask = ti.composition(g,sp)
        self.n = int(sp.max())+1
        self.cap = ti.link_rule(mode).cap
        if not len(data["x"]):
            raise ValueError("No proposals")
        order = np.argsort(data["pair"],kind="stable")
        edges,self.start = np.unique(data["pair"][order],return_index=True)
        self.a,self.b = np.divmod(edges,len(self.size))
        self.u,self.v = sp[data["x"][order]],sp[data["y"][order]]
        self.weight = (data["score"]*(1.+data["gap"])*(1.+data["reciprocal"]))[order]
        self.divisor = np.sqrt(self.size[self.a]*self.size[self.b])
        if (np.any(self.u==self.v) or np.any(self.a>=self.b) or np.any(data["gap"]<0)
                or not np.all(np.isfinite(self.weight)&(self.weight>0))
                or np.any(self.mask[self.a]&self.mask[self.b])):
            raise ValueError("Not an admissible weighted roster")
        if not np.array_equal(self.project()[0],data["owner"]):
            raise ValueError("Original priorities not recovered")

    def project(self,k=None,weight=1.):
        if k is None:
            values = self.weight
        else:
            if weight not in (0.,2.) or k<0 or k>=self.n:
                raise ValueError("Unsupported perturbation")
            values = self.weight.copy()
            values[(self.u==k)|(self.v==k)] *= weight
        priority = np.add.reduceat(values,self.start)/self.divisor
        keep = np.flatnonzero(priority>0)
        order = keep[np.lexsort((self.b[keep],self.a[keep],-priority[keep]))]
        lab,_,pairs = ti.bridge.unite(self.a[order],self.b[order],self.size,self.mask,False,
                                      None,None,self.cap)
        return lab,pairs


def disagreements(left,right,size):
    """Directional losses/gains of induced pairs, not changes in numeric labels."""
    if not len(size) or len(left)!=len(size) or len(right)!=len(size):
        raise ValueError("Invalid group dimensions")
    common = np.unique(left.astype(np.int64)*len(size)+right,return_inverse=True)[1]
    def together(source):
        n = np.bincount(source,weights=size).astype(np.int64)
        return int(n@(n-1))//2
    both = together(common)
    return together(left)-both,together(right)-both


def sample(mode,data,alt,sp):
    model = Perturb(mode,data,sp)
    ref,total = model.project()
    size = model.size
    changed = np.flatnonzero(np.bincount(ref,minlength=len(size))[ref]>1)
    outputs = dict(source=changed,owner=ref[changed],primary=alt[changed])
    result = []
    for name,weight in (("drop",0.),("boost",2.)):
        panel = np.empty((len(changed),model.n),np.int32)
        for k in range(model.n):
            start,cpu=time.monotonic(),time.process_time()
            lab,count = model.project(k,weight)
            lost,gain = disagreements(ref,lab,size)
            if lost-gain!=total-count or min(lost,gain)<0:
                raise ValueError("Inconsistent active overlap")
            result.append(dict(mode=mode,action=name,taxon_index=k,control=total,after=count,
                    lost=lost,gained=gain,changed_pairs=lost+gain,retained=total-lost,
                    wall_s=time.monotonic()-start,cpu_s=time.process_time()-cpu))
            panel[:,k] = lab[changed]
        outputs[name] = panel
        print(name,mode,panel.shape,flush=True)
    return outputs,result


def run(ds,dest):
    ti.validate()
    dest.mkdir()
    clock = {}
    output = []
    with timed(clock,"inputs"):
        from teacher_data import Input
        d = Input(ds)
    for mode in ("seq","phy"):
        if opportunity(mode)<.002:
            raise ValueError("Insufficient support")
        with timed(clock,mode):
            data,alt,_,stamp = inputs(d,mode)
            features,results = sample(mode,data,alt,d.sp)
            output.extend(results)
            np.savez_compressed(dest/(mode+".npz"),**features)
    table(dest/"changes.tsv",output)
    ti.validate()
    write(dest/"verified.json",dict(dataset=ds,job=os.environ["SLURM_JOB_ID"],clock=clock,
        code=digest(__file__),source=stamp,capacity=digest(HERE/"R570b_capacity.tsv"),
        files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
