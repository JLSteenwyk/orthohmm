"""R337. Shortlist rivals for a directed group challenge; no new links from rival search."""
import ctypes as ct
import sys
from time import monotonic,process_time

import numpy as np
import slot_veto as trial
from common import HERE,REC,digest,write,task_cpus
from partial_review import source
from panel import rows
from reference import packed
from report import table

probe = trial.study.probe
search = trial.study.original.sim.search
NAMES = ("pool:","spaced:","contiguous:","union:")
LIB = REC/"rival1.so"


def provenance():
    return {"code":digest(__file__),"c":digest(HERE/"rival_kernel.c"),
            "base":digest(HERE/"spaced.c"),"lib":digest(LIB)}


class Rank:
    def __init__(self,db,cpu,lib=LIB):
        search.secondary._check_layout(db)
        reduced = search.reduced(db)
        matrix = np.ascontiguousarray(search.engine.get_matrix("BLOSUM62"))
        if (not 1<=cpu<=256 or matrix.shape!=(20,20) or matrix.dtype!=np.int8 or
            reduced.shape!=db.flat_sequences.shape or reduced.dtype!=np.uint8 or not reduced.flags.c_contiguous
            or db.num_sequences>=2**28 or db.lengths.max(initial=0)>2**20):
            raise ValueError("Invalid arrays")
        self.call = ct.CDLL(str(lib)).challengers
        p,i = ct.c_void_p,ct.c_int32
        self.call.argtypes = (i,p,i,p,p,p,p,p,p,i,i,p)
        self.call.restype = i
        self.store = db.flat_sequences,reduced,db.offsets,db.lengths,matrix
        self.n = db.num_sequences
        self.cpu = cpu

    def __call__(self,q,t,width):
        if width not in (5,9):
            raise ValueError("Unknown seed")
        for ids in (q,t):
            if (ids.ndim!=1 or ids.dtype.kind not in "iu" or
                len(ids) and (np.any(ids[1:]<=ids[:-1]) or ids[0]<0 or ids[-1]>=self.n)):
                raise ValueError("Require valid increasing indices")
        x,y = (np.ascontiguousarray(a,np.int32) for a in (q,t))
        output = np.empty((len(q),4),np.int32)
        if self.call(len(x),x.ctypes.data,len(y),y.ctypes.data,*(a.ctypes.data for a in self.store),
                     width,self.cpu,output.ctypes.data):
            raise MemoryError("Rival search index")
        if (np.any(output< -1) or np.any(output>=self.n)
                or not np.isin(output[output>=0],y).all()):
            raise ValueError("Unexpected rival")
        return output


def nominees(db,sp,items,cpu,widths=(9,5)):
    n = len(sp)
    pool = np.unique(np.concatenate([v for _,_,v in items]))
    q,t = np.divmod(pool,n)
    if len(pool) and (np.any(q>=t) or np.any(sp[q]==sp[t])):
        raise ValueError("Invalid proposal")
    x,y = np.r_[q,t],np.r_[t,q]
    targets = sp[y]
    rank = Rank(db,cpu)
    rivals = {k:[] for k in widths}
    slots = 0
    seconds = {w:np.array([0.,0.]) for w in widths}
    for taxon in np.unique(targets):
        send = np.unique(x[targets==taxon])
        receive = np.flatnonzero(sp==taxon)
        slots += len(send)
        for w in widths:
            start = monotonic(),process_time()
            ids = rank(send,receive,w)
            use,alt = np.where(ids>=0)
            rival = packed(send[use],ids[use,alt],n)
            rivals[w].append(rival)
            seconds[w] += np.subtract((monotonic(),process_time()),start)
    all_ = {w:np.setdiff1d(np.concatenate([np.empty(0,np.int64),*ls]),pool) for w,ls in rivals.items()}
    return pool,slots,all_,seconds


def channels(pool,alternatives):
    a,b = alternatives[9],alternatives[5]
    yield "pool:",pool
    yield "spaced:",np.union1d(pool,a)
    yield "contiguous:",np.union1d(pool,b)
    yield "union:",np.unique(np.r_[pool,a,b])


def subset(evidence,keys,n):
    both = np.sort(np.r_[keys,keys%n*n+keys//n])
    index = trial.path.lookup(evidence,both)
    if not np.array_equal(evidence["keys"][index],both):
        raise ValueError("Invalid scoring orientation")
    return {k:evidence[k][index] for k in ("keys","score","evalue")}


class Proposals:
    def __init__(self):
        self.records = []
        self.receipt = provenance()

    def __call__(self,key,root,lengths,g,sp,items,z):
        cpu = task_cpus()
        db = trial.study.original.sequences(root,lengths)
        n = len(sp)
        pool,slots,more,cost = nominees(db,sp,items,cpu)
        all_pairs = np.unique(np.r_[pool,more[9],more[5]])
        base = subset(z,all_pairs,n)
        start = monotonic(),process_time()
        if len(all_pairs):
            fresh = probe.rescore(db,sp,all_pairs,cpu)
            if any(not np.array_equal(fresh[k],v) for k,v in base.items()):
                raise ValueError("Exhaustive scores were not reproduced")
        wall,cput = np.subtract((monotonic(),process_time()),start)
        records = dict(case=key,pool=len(pool),slots=slots,spaced=len(more[9]),contiguous=len(more[5]),
             scored=2*len(all_pairs),full=len(z["keys"]),spaced_wall=cost[9][0],spaced_cpu=cost[9][1],
             contiguous_wall=cost[5][0],contiguous_cpu=cost[5][1],score_wall=wall,score_cpu=cput)
        for name,keys in channels(pool,more):
            data = subset(base,keys,n)
            covered = 0
            for _,info,pairs in items:
                full,origin = trial.competitors(g,sp,pairs,z)
                estimated,direct = trial.competitors(g,sp,pairs,data)
                if np.any(estimated>full) or not np.array_equal(origin,direct):
                    raise ValueError("Spurious competitor")
                covered += np.isfinite(estimated).any(axis=0).sum()
            records[name[:-1]+"_veto"] = int(covered)
            yield name,data
        self.records.append(records)

    def save(self,dest):
        if self.receipt!=provenance() or len(self.records)!=98:
            raise ValueError("Incomplete evidence")
        table(dest/"search.tsv",self.records)
        write(dest/"binding.json",self.receipt)


def run(dest):
    previous = REC/"results/R336-exposed"
    receipt = source(previous)
    if receipt["code"]!=digest(trial.__file__):
        raise ValueError("Unfrozen competition logic")
    survivors = [r for r in rows(previous/"summary.tsv") if r["advance"]=="True"]
    if len(survivors)!=108 or len({r["experiment"] for r in survivors})!=54:
        raise ValueError("R336 did not pass")
    trial.run(dest,NAMES,Proposals())


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
