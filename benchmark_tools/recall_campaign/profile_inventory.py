"""R864. Compare batch profile arrays on every protein and supported scoring matrix."""
from hashlib import sha256
import os
import shutil
import sys
import time

import numpy as np

from common import HERE, REC, digest, task_cpus, write
import emission_pair as method
from report import table
import standalone_check as src
from orthohmm.search import engine, matrices
from orthohmm.search.sequences import SpeciesSequences


STUDIES = ("ob","ygob","three","qfo")


def equal(a,b):
    return (len(a)==len(b)==5 and all(u.shape==v.shape and u.dtype==v.dtype
            and u.flags.c_contiguous and v.flags.c_contiguous and np.array_equal(u.view(np.uint8),
            v.view(np.uint8)) for u,v in zip(a,b)))


def paired(query,matrix,index):
    sub,bg = matrices.get_matrix(matrix),matrices.get_background_freqs(matrix)
    funcs = (engine.build_profiles_batch,method.proposed)
    out,timing = {},{}
    for j in (index%2,1-index%2):
        start = time.perf_counter()
        cpu = time.process_time()
        out[j] = funcs[j](query,sub,bg)
        timing[j] = (time.perf_counter()-start,time.process_time()-cpu)
    if not equal(out[0],out[1]):
        raise ValueError("Different complete profile arrays")
    return out[0],timing


def inventory(ds):
    files,ref = src.reference(ds,"seq","recovery")
    root = REC/"confirmation"/f"{ref['source']}-{ds}-seq"
    if digest(root/"manifest.json")!=ref["manifest"] or src.inputs(root/"input",files)!=ref["input_sha"]:
        raise ValueError("Input inventory differs")
    if len(matrices.MATRICES)!=11:
        raise ValueError("Wrong matrix inventory")
    for i,filename in enumerate(sorted(files)):
        q = SpeciesSequences.from_fasta(str(root/"input"/filename),filename)
        plan = list(engine._query_blocks(q,np.zeros(q.num_sequences+1,np.int64),False))
        if (plan[0][0]!=0 or plan[-1][1]!=q.num_sequences or any(a>=b for a,b in plan) or
                any(p[1]!=n[0] for p,n in zip(plan,plan[1:]))):
            raise ValueError("Incomplete slice plan")
        flat = q.flat_sequences
        initial = sha256(flat).hexdigest()
        unknown = int(np.count_nonzero(flat>=20))
        print(ds,i,len(flat),unknown,flush=True)
        for j,name in enumerate(sorted(matrices.MATRICES)):
            state = sha256()
            timing = np.zeros((2,2))
            observed = first = 0
            for k,(a,b) in enumerate(plan):
                chunk = method.trial.sequence(q,a,b)
                data,elapsed = paired(chunk,name,i+j+k)
                first += (i+j+k)%2==0
                for t in elapsed:
                    timing[t] += elapsed[t]
                for array in data:
                    state.update(array)
                observed += len(data[0])
                del data
            if len(flat)!=observed or sha256(flat).hexdigest()!=initial:
                raise ValueError("Residue input changed")
            yield dict(study=ds,file=filename,source=files[filename],encoded=initial,
                       residues=observed,unknown=unknown,genes=q.num_sequences,
                       blocks=len(plan),matrix=name,stock_first=first,stock_wall=timing[0,0],
                       stock_cpu=timing[0,1],sentinel_wall=timing[1,0],sentinel_cpu=timing[1,1],
                       profiles=state.hexdigest())


def run(label):
    if task_cpus()!=1 or shutil.disk_usage(REC).free<220*2**30:
        raise ValueError("Insufficient resources")
    dest = REC/"results"/label
    dest.mkdir()
    data = []
    for ds in STUDIES:
        data.extend(inventory(ds))
        table(dest/"inventory.tsv",data)
    write(dest/"verified.json",dict(dataset="all",job=os.environ["SLURM_JOB_ID"],script=digest(__file__),
          inputs=digest(HERE/"R696_inputs.tsv"),products=digest(HERE/"R696_products.tsv"),
          prototype=digest(method.__file__),builder=digest(method.trial.__file__),
          files={"inventory.tsv":digest(dest/"inventory.tsv")}))


if __name__=="__main__":
    run(sys.argv[1])
