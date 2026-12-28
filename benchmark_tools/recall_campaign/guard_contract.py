"""R959. Differential ranking tests with and without compilation."""
from collections import Counter
from hashlib import sha256
from pathlib import Path
import os
import shutil
import sys

import numpy as np
from numba import config
from orthohmm import compact_recovery, recovery_evidence as algorithm
from orthohmm.search import engine

from common import REC,digest,task_cpus,timed,write
import guard_types as src
from report import table


ERROR = "Inconsistent score for repeated HMM hit"
SEED = 61956


def oracle(sp,batches):
    slots = {}
    seen = {}
    for q,t,score in batches:
        for i,j,w in zip(q.tolist(),t.tolist(),score.tolist(),strict=True):
            if i==j or w<=0:
                continue
            if (i,j) in seen:
                if w!=seen[i,j]:
                    return None
                continue
            seen[i,j] = w
            slots.setdefault((i,sp[j]),[]).append((j,w))
    offsets = np.zeros(len(sp)+1,np.int64)
    best,scores,runner = [],[],[]
    for i,s in sorted(slots):
        entries = sorted(slots[i,s],key=lambda row:-row[1])
        offsets[i+1]+=1
        best.append(entries[0][0])
        scores.append(entries[0][1])
        runner.append(entries[1][1] if len(entries)>1 else 0.)
    return (offsets.cumsum(),np.asarray(best,np.int32),np.asarray(scores,float),np.asarray(runner,float))


def cases():
    rng = np.random.default_rng(SEED)
    for n,k in ((0,0),(1,1),(5,1),(12,4),(66,16),(128,128),(149,129)):
        for repeat in range(12):
            sp = np.arange(n,dtype=np.int32)%max(k,1)
            rng.shuffle(sp)
            dtype = (np.uint32,np.int32,np.int64)[repeat%3]
            number = min(8*n,n*n)
            keys = rng.choice(n*n,size=number,replace=False)
            items = [(int(v//n),int(v%n),float(1+rng.integers(4))) for v in keys]
            items = [p for p in items if (p[0],p[1]) not in {(0,1),(0,2),(1,0)}]
            second = items[::3]
            if n>=3:
                items.extend([(0,0,5.),(0,2,4.),(1,0,2.5),(0,1,-1.)])
                second.extend([(0,0,8.),(0,1,0.)])
            rng.shuffle(items)
            rng.shuffle(second)
            for source in (("none",) if n<3 else ("primary","secondary","both","single")):
                v = (1.,4.,4.25)[repeat%3]
                for differ in range(1+int(source!="none")):
                    other = np.nextafter(v,np.inf) if differ else v
                    primary = items.copy()
                    extra = second.copy()
                    if source!="none":
                        first = extra if source=="secondary" else primary
                        last = primary if source in ("primary","single") else extra
                        first.insert(len(first)//2,(0,1,v))
                        last.append((0,1,other))
                    batches = []
                    for bag in ([primary] if source=="single" else [primary,extra]):
                        pieces = []
                        for j in range(3):
                            a = np.asarray([row[j] for row in bag],dtype=dtype if j<2 else float)
                            if repeat%2:
                                pad = np.zeros(len(a)*2,dtype=a.dtype)
                                pad[::2] = a
                                a = pad[::2]
                            if repeat%4<2:
                                a.flags.writeable = False
                            pieces.append(a)
                        batches.append(tuple(pieces))
                    yield source,differ,sp,batches


def signify(arrays,include_layout=True):
    h = sha256()
    for a in arrays:
        h.update(repr((a.shape,a.dtype.str)).encode())
        if include_layout:
            h.update(repr((a.strides,a.flags.writeable)).encode())
        h.update(a.tobytes())
    return h.hexdigest()


def run_case(sp,batches,differ):
    expected = oracle(sp,batches)
    if (expected is None)!=bool(differ):
        raise ValueError("Wrong generated expectation")
    raw = (sp,*(x for b in batches for x in b))
    proof = signify(raw)
    compact = algorithm._compact
    try:
        routes = ["sparse"]
        if compact(sp):
            routes.insert(0,"compact")
        for route in routes:
            algorithm._compact = compact if route=="compact" else lambda _:False
            try:
                got = algorithm.leaders(sp,*batches)
            except ValueError as exc:
                if expected is not None or str(exc)!=ERROR:
                    raise
                result = "stopped"
            else:
                if expected is None or any(x.dtype!=y.dtype or not np.array_equal(x,y)
                                           for x,y in zip(got,expected,strict=True)):
                    raise ValueError("Ranking disagrees with reference")
                result = signify(got,include_layout=False)
            if signify(raw)!=proof:
                raise ValueError("Input metadata or data changed")
            yield route,proof,result
    finally:
        algorithm._compact = compact


def exercise():
    counts = Counter()
    fp = {}
    for source,differ,sp,batches in cases():
        for route,before,after in run_case(sp,batches,differ):
            key = (source,route,"conflict" if differ else "agree")
            counts[key]+=1
            fp.setdefault(key,sha256()).update((before+after).encode())
    for key in sorted(counts):
        yield dict(origin=key[0],route=key[1],case=key[2],comparisons=counts[key],proof=fp[key].hexdigest())


def run(label,build,stamp):
    mode = "fallback" if config.DISABLE_JIT else "jit"
    if (label!="R959-"+mode or task_cpus()!=1 or shutil.disk_usage(REC).free<200*2**30
            or not engine.is_c_available()):
        raise ValueError("Test environment")
    trial = src.build(build,stamp)
    for module in (algorithm,compact_recovery):
        if Path(module.__file__).parent!=REC/build/"orthohmm":
            raise ValueError("Wrong module")
    dest = REC/"results"/label
    dest.mkdir()
    clock = {}
    with timed(clock,"tests"):
        table(dest/"contract.tsv",list(exercise()))
        if not config.DISABLE_JIT and not algorithm._leaders.signatures:
            raise ValueError("No compilation")
    src.build(build,stamp)
    write(dest/"verified.json",dict(dataset=mode,job=os.environ["SLURM_JOB_ID"],clock=clock,
          source=digest(__file__),check=digest(src.__file__),build=stamp,app=trial["app"],
          files={"contract.tsv":digest(dest/"contract.tsv")}))


if __name__=="__main__":
    run(*sys.argv[1:])
