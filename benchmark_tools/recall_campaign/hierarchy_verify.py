"""R604. Sparsity must not change the previously measured isolated-copy lineages."""
import os
import sys

import numpy as np
import orthohmm.orthohmm
import leidenalg._c_leiden
from scipy.sparse import csr_matrix

from common import REC, digest, timed, write
import hierarchy as dense
import sparse_hierarchy as sh
import relay_capacity as rc
from report import table


def verify(model,archive):
    keys,event = sh.pairs(model)
    if not np.array_equal(model["lineage"],archive["lineage"]) or not np.array_equal(keys,archive["keys"]):
        raise ValueError("Different sparse assignments")
    result = {}
    for tag in ("gap","floor","affinity"):
        old,new = archive[tag],model[tag][event]
        if not np.allclose(old,new,atol=1e-12,rtol=1e-12):
            raise ValueError("Changed "+tag)
        result[tag+"_max_abs"] = float(np.max(np.abs(old-new),initial=0.))
    return dict(calls=len(keys),mergers=len(model["a"]),**result)


def run(ds,dest):
    dense.prior.validate()
    dest.mkdir()
    clock,out = {},[]
    with timed(clock,"restore"):
        folder,stamp = rc.prior("R401",ds)
        matrix,source = dense.inputs(ds)
        n = len(source["sp"])
        x,y = np.divmod(source["keys"],n)
        f = np.maximum(source["forward"],source["reverse"])
        half = csr_matrix((f,(x,y)),shape=(n,n))
        sym = half.maximum(half.T)
        sym.sort_indices()
        ordered = sh.buckets(source["sp"],source["lca"],sym)
    for method in dense.MODES:
        with timed(clock,method),np.load(folder/(method+".npz")) as old:
            inferred = sh.infer(source["sp"],ordered,method)
            out.append(dict(method=method,**verify(inferred,old)))
    table(dest/"identity.tsv",out)
    write(dest/"verified.json",dict(dataset=ds,clock=clock,job=os.environ["SLURM_JOB_ID"],
          code=digest(__file__),sparse=digest(sh.__file__),parent=stamp,input=matrix,
          files={"identity.tsv":digest(dest/"identity.tsv")}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
