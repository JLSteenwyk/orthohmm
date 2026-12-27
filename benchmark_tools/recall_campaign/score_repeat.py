"""R852: functional replay of the same 52 score slices in independent CPU configurations."""
import ctypes
import os
from pathlib import Path
import subprocess
import sys
from unittest.mock import patch
import zlib

import numpy as np

from orthohmm.search import viterbi
from common import REC,digest,task_cpus,write
from report import table
import secondary_layout as layout
from validation_register import records


OPTIONS = dict(release=None, small=["-O3","-DHMM_DISABLE_BATCH32=1"],
               shuffle=["-O3","-DHMM_DISABLE_VBMI=1"], moderate=["-O2"], serial=None)
FLAGS = ("-march=native","-fopenmp","-shared","-fPIC")
STEPS = 52


def configure(tag,folder):
    flags = OPTIONS[tag]
    packaged,ok = viterbi._load_c_hmm()
    if not ok:
        raise ValueError("Expected the packaged native scorer")
    file = Path(viterbi.__file__).parent/"csrc/hmm_viterbi.c"
    kernel = packaged
    path = file.with_suffix(".so")
    if flags is not None:
        path = folder/"hmm_viterbi.so"
        subprocess.run(["gcc",*flags,*FLAGS,str(file),"-o",str(path)],check=True)
        kernel = ctypes.CDLL(str(path))
        for key in ("hmm_set_num_threads","hmm_have_avx2","batch_hmm_viterbi_multipair_avx2_c"):
            fn = getattr(kernel,key)
            orig = getattr(packaged,key)
            fn.argtypes,fn.restype = orig.argtypes,orig.restype
    width = kernel.hmm_multipair_width()
    if width!=(16 if tag in ("small","shuffle") else 64):
        raise ValueError("Unexpected target ISA")
    return kernel,dict(width=width,flags=None if flags is None else [*flags,*FLAGS],
                       source=digest(file),binary=digest(path),
                       cc=subprocess.check_output(["gcc","--version"],text=True).splitlines()[0])


def sums(values):
    return {k:zlib.crc32(v) for k,v in values.items()}


def disagreement(ref,obs):
    if ref.keys()!=obs.keys():
        raise ValueError("Observation missing")
    return sorted(k for k in ref if ref[k]!=obs[k])


def inputs(model):
    order,taxa,width = layout.layouts("reverse",len(model["genes"]),model["taxa"])
    q,db,lookup = layout.material(model,order)
    sel = np.ix_(order,taxa[:width])
    arrays = {k:np.ascontiguousarray(model[k][sel]) for k in ("choice","norm","values")}
    chosen = arrays["choice"]
    pending = np.where(chosen<0,-1,lookup[chosen]).astype(np.int32)
    r,c = np.nonzero(pending>=0)
    scale = np.sqrt(q.lengths[r].astype(float)*db.lengths[pending[r,c]])
    expected = np.rint(arrays["norm"][r,c]*scale).astype(np.int32)
    ref, = records("R846_checks",layout="reverse",start="0")
    if (layout.parity.sha(scale)!=ref["scale"] or layout.parity.sha(expected)!=ref["raw"]
            or not np.array_equal(expected/scale,arrays["norm"][r,c])):
        raise ValueError("Wrong scoring context")
    arrays.update(pending=pending,scale=scale,expected=expected)
    return q,db,model["sizes"][model["ids"]],arrays


def trial(seq,data,threads,folder):
    engine = layout.engine
    native = engine.batch_viterbi_multipair_c
    q,db,sizes,arrays = data
    expected = arrays["expected"]
    pending = arrays["pending"]
    ref = sums(arrays)
    steps = []
    cursor = 0
    def check(label):
        changes = disagreement(ref,sums(arrays))
        if changes:
            print("changed",seq,len(steps),label,changes,flush=True)
            write(folder/"disagreement.json",dict(step=len(steps),repeat=seq,stage=label,changed=changes))
            raise ValueError("Data mismatch")
    def use(*args,**kwargs):
        nonlocal cursor
        step = len(steps)
        if kwargs["n_threads"]!=threads:
            raise ValueError("Thread request changed")
        pairs,tlen,qlen = args[8],args[7],args[4]
        length = len(pairs)
        print("start",seq,step,cursor,length,int(qlen.max()),int(tlen[pairs[:,1]].max()),flush=True)
        check("before")
        out = native(*args,**kwargs)
        check("after")
        if not np.array_equal(expected[cursor:cursor+length],out):
            raise ValueError("Integer scores differ")
        steps.append(dict(repeat=seq,step=step,start=cursor,count=length,raw=layout.parity.sha(out)))
        cursor += length
        return out
    with patch.object(engine,"batch_viterbi_multipair_c",use), \
            patch.object(engine,"batch_viterbi_c",side_effect=ValueError("Unexpected fallback")), \
            patch.object(engine,"batch_viterbi_score",side_effect=ValueError("Unexpected fallback")):
        out = layout.mt._score(q,db,"BLOSUM62",threads,sizes,pending)
    check("complete")
    r,c = np.nonzero(pending>=0)
    if (cursor!=len(expected) or len(steps)!=STEPS or not np.array_equal(r,out.query_indices)
            or not np.array_equal(pending[r,c],out.target_indices)
            or not np.array_equal(arrays["values"][r,c],out.evalues)
            or not np.array_equal(arrays["norm"][r,c],out.scores)):
        raise ValueError("Not a complete replay")
    return steps,dict(repeat=seq,steps=len(steps),tested=cursor,significant=int((out.evalues<1.e-4).sum()),
                      norm=layout.parity.sha(out.scores),evalue=layout.parity.sha(out.evalues))


def run(label):
    tag = label.split("-")[1]
    dest = REC/"results"/label
    dest.mkdir()
    threads = task_cpus()
    if threads!=(1 if tag=="serial" else 4):
        raise ValueError("Unexpected thread budget")
    kernel,config = configure(tag,dest)
    meta = dict(dataset=tag,job=os.environ["SLURM_JOB_ID"],threads=threads,**config,
                script=digest(__file__),layout=digest(layout.__file__))
    write(dest/"start.json",meta)
    model = layout.parity.canonical(layout.parity.design.Dataset("qfo"))
    data = inputs(model)
    rows,steps = [],[]
    with patch.object(viterbi,"_c_hmm_lib",kernel):
        for seq in range(3):
            blocks,row = trial(seq,data,threads,dest)
            steps.extend(blocks)
            rows.append(row)
            table(dest/"steps.tsv",steps)
            table(dest/"summary.tsv",rows)
            print(row,flush=True)
    write(dest/"verified.json",dict(**meta,anchor=model["native"],matrix=model["primary"],
          files={p.name:digest(p) for p in dest.iterdir() if p.suffix!=".so"}))


if __name__=="__main__":
    run(sys.argv[1])
