"""R889. Characterize the failed Phy trace; never splice scores or admit a failed run."""
import os
import shutil
import sys

import numpy as np

from common import REC,digest,task_cpus,write
from report import table
# Bind the recovery-aware package before the historical replay adapters.
import stock_nominations as n
import stock_parity as p
from stock_graph import original
from stock_worker import SavedHits
from validation_register import records


def integers(norm,query_length,target_length):
    scale = np.sqrt(query_length.astype(float)*target_length)
    raw = np.rint(norm*scale).astype(np.int32)
    if np.any(raw<0) or np.any(scale<=0) or not np.array_equal(raw/scale,norm):
        raise ValueError("Invalid normalized value")
    return raw


def rescore(model,block):
    ids = model["ids"]
    folder = REC/"results/R836-qfo/phy/trace"
    b = int(block["block"])
    base,_,_ = p.design.verified("R809","native")
    a = np.load(base/f"block-{b}-pending.npy",mmap_mode="r")
    pending = p.load(folder,"input-"+str(b))["pending"]
    if not np.array_equal(a,pending):
        raise ValueError("Changed proposal")
    result = p.load(folder,"output-"+str(b))
    row,col = np.nonzero(pending>=0)
    target = pending[row,col]
    raw_id = model["genes"][row]
    t_id = ids[target]
    norm = np.load(base/f"block-{b}-norm.npy")
    evalue = np.load(base/f"block-{b}-eval.npy")
    bad, = np.where(norm!=result["norm"])
    other, = np.where(evalue!=result["values"])
    if (len(bad)!=int(block["score_differences"]) or not np.array_equal(bad,other)
            or not np.array_equal(evalue<1.e-4,result["values"]<1.e-4)):
        raise ValueError("Different decision or value discrepancy")
    if not len(bad):
        return []
    d = model["lengths"]
    e = n.layout.engine
    queries,rev = np.unique(row[bad],return_inverse=True)
    q,db,_ = n.layout.material(model,queries)
    proposals = np.full((len(queries),a.shape[1]),-1,np.int32)
    proposals[rev,col[bad]] = target[bad]
    before = integers(norm[bad],d[raw_id[bad]],d[t_id[bad]])
    after = integers(result["norm"][bad],d[raw_id[bad]],d[t_id[bad]])
    for raw,ev in ((before,evalue),(after,result["values"])):
        calibrated = e.multiple_database_evalues(raw,d[raw_id[bad]],target[bad],model["sizes"][ids],
                                                  *e.get_ka_params("BLOSUM62"))
        if not np.array_equal(calibrated,ev[bad]):
            raise ValueError("Score and E-value are not internally consistent")
    def scalar(*args,**kwargs):
        return n.viterbi.batch_viterbi_c(*args,n_threads=1,xdrop=0,use_avx2=False)
    with n.patch.object(e,"batch_viterbi_multipair_c",scalar):
        trial = n.layout.mt._score(q,db,"BLOSUM62",1,model["sizes"][ids],proposals)
    if not np.array_equal(trial.target_indices,target[bad]) or not np.array_equal(trial.query_indices,rev):
        raise ValueError("Lost scalar identity")
    scalar_raw = integers(trial.scores,d[raw_id[bad]],d[t_id[bad]])
    data = []
    for i,index in enumerate(bad):
        gene,t = int(raw_id[index]),int(t_id[index])
        data.append(dict(block=b,index=int(index),row=int(row[index]),column=int(col[index]),
                    query=gene,target=t,ql=int(d[gene]),tl=int(d[t]),
                    nominal=int(before[i]),observed=int(after[i]),scalar=int(scalar_raw[i]),
                    reference=norm[index],score=result["norm"][index],
                    reference_e=evalue[index],observed_e=result["values"][index],
                    significant=int(evalue[index]<1.e-4),
                    proposals=int(np.sum(pending[row[index]]>=0))))
    return data


def join(n_genes,primary,extra):
    q,t,s = primary
    a,b,z = extra
    keys = a.astype(np.int64)*n_genes+b
    index = np.argsort(keys)
    keys = keys[index]
    if len(keys)==0 or np.any(keys[1:]==keys[:-1]):
        raise ValueError("Empty or repeated secondary evidence")
    same = 0
    conflicts = {}
    for k in range(0,len(q),2**20):
        take = slice(k,k+2**20)
        old = q[take].astype(np.int64)*n_genes+t[take]
        u = np.searchsorted(keys,old).clip(max=len(keys)-1)
        i, = np.where(keys[u]==old)
        j = index[u[i]]
        bad, = np.where(s[i+k]!=z[j])
        same += len(i)-len(bad)
        for l in bad:
            phase,added = k+i[l],j[l]
            key = (int(q[phase]),int(t[phase]))
            if key in conflicts:
                raise ValueError("Repeated primary conflict")
            conflicts[key] = (s[phase],z[added])
    return same,conflicts


def run(label):
    if task_cpus()!=1 or shutil.disk_usage(REC).free<220*2**30:
        raise ValueError("Resources")
    if not n.layout.engine.__file__.startswith(str(REC/"release01"/"orthohmm")+"/"):
        raise ValueError("Wrong installed package")
    folder = REC/"results"/label
    folder.mkdir()
    src = REC/"results/R836-qfo/phy"
    _,receipt,stamp = p.design.verified("R837b","qfo")
    ref, = records("R837b_parity")
    if (digest(src/"trace/hits.npz")!=ref["hits"] or receipt["scope"]!="phy"
            or int(ref["choices"]) or "Inconsistent score for repeated HMM hit" not in (src/"replay.log").read_text()):
        raise ValueError("Unexpected failure")
    root,_,_ = original("qfo","phy")
    saved = SavedHits(root)
    hits = p.load(src/"trace","hits")
    extra = tuple(hits[k] for k in ("query","target","score"))
    same,conflicts = join(len(saved.sp),tuple(saved.hits),extra)
    control, = records("R769b_joins")
    if same+len(conflicts)!=int(control["same"]) or not conflicts:
        raise ValueError("Unexpected overlap")
    print("matching",same,"different",len(conflicts),flush=True)
    d = p.design.Dataset("qfo")
    model = p.canonical(d)
    if receipt["native"]!=model["native"]:
        raise ValueError("Wrong reference")
    data = []
    for r in records("R837b_blocks"):
        data.extend(rescore(model,r))
    for item in data:
        key = (item["query"],item["target"])
        item["conflict"] = int(key in conflicts)
        if key in conflicts and (conflicts[key]!=(item["reference"],item["score"]) or
                                not item["significant"]):
            raise ValueError("Wrong discrepancy")
    if len(data)!=int(ref["score_differences"]) or sum(r["conflict"] for r in data)!=len(conflicts):
        raise ValueError("Missing conflicts")
    count = dict(compared=int(ref["tested"]),accepted=len(extra[0]),different=len(data),
                 queries=len({x["query"] for x in data}),targets=len({x["target"] for x in data}),
                 significant=sum(x["significant"] for x in data),duplicate_equal=same,
                 duplicate_conflict=len(conflicts),lower=sum(x["observed"]<x["nominal"] for x in data),
                 scalar_reference=sum(x["scalar"]==x["nominal"] for x in data),
                 scalar_replay=sum(x["scalar"]==x["observed"] for x in data))
    print(count,flush=True)
    table(folder/"counts.tsv",[count])
    table(folder/"details.tsv",data)
    write(folder/"verified.json",dict(dataset="qfo",job=os.environ["SLURM_JOB_ID"],
          source=digest(__file__),trace=stamp,native=model["native"],
          files={k:digest(folder/k) for k in ("counts.tsv","details.tsv")}))


if __name__=="__main__":
    run(sys.argv[1])
