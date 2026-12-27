"""R837. Compare the R836 stock search with R809, accounting for input permutations."""
from collections import Counter
import os
import sys

import numpy as np
import second_opportunities as design
import stock_observed as observer
from stock_capture import sha
from common import HERE,REC,digest,read,task_cpus,write
from report import table
from validation_register import records


def load(folder,stem):
    with np.load(folder/(stem+".npz"),allow_pickle=False) as handle:
        data = dict(handle)
    if read(folder/(stem+".json"))!={key:sha(v) for key,v in data.items()}:
        raise ValueError("Changed stock capture")
    return data


def order(expected, observed, n):
    if (expected.ndim!=1 or expected.shape!=observed.shape or len(np.unique(expected))!=len(expected)
            or expected.min()<0 or expected.max()>=n or not np.array_equal(np.sort(expected),np.sort(observed))):
        raise ValueError("Not a permutation")
    ix = np.full(n,-1,np.int32)
    ix[expected] = np.arange(len(expected),dtype=np.int32)
    return ix[observed]


def changes(expected,chosen,base_norm,base_eval,values,threshold=1e-4):
    scored = chosen>=0
    now = values["norm"]
    evalue = values["values"]
    if (expected.shape!=chosen.shape or expected.shape!=base_norm.shape or expected.shape!=base_eval.shape
            or np.any(chosen < -1) or np.any(expected < -1)
            or now.ndim!=1 or evalue.shape!=now.shape or len(now)!=int(scored.sum())
            or not np.all(np.isfinite(now)) or not np.all(np.isfinite(evalue))
            or np.any(evalue<0) or np.any(now<0)):
        raise ValueError("Invalid results")
    same = expected[scored]==chosen[scored]
    prev_p = base_eval[scored]
    significant = evalue<threshold
    previous = int(((expected>=0)&(base_eval<threshold)).sum())
    common = int((same & significant & (prev_p<threshold)).sum())
    # Different target IDs change the identity, not the score of a common pair.
    return dict(tested=len(now),matching=int(same.sum()),choices=int((expected!=chosen).sum()),
                score_differences=int((same & (base_norm[scored]!=now)).sum()),
                evalue_differences=int((same & (prev_p!=evalue)).sum()),
                passed=int(significant.sum()),shared=common,
                lost=previous-common,gained=int(significant.sum())-common)


def canonical(d):
    base, _, receipt = design.verified("R809","native")
    matrix, _, layout = design.verified("R832","qfo")
    anchor, = records("R810_parity",dataset="qfo")
    if anchor["native"]!=receipt or anchor["threshold"]!="0.0001":
        raise ValueError("Wrong component comparison")
    with np.load(matrix/"matrix.npz") as data:
        genes = data["genes"]
        choice = data["choice"]
        yes = data["accepted"]
    groups = np.load(design.artifact("R001","qfo","seq.npy"))
    lengths = np.load(design.artifact("R003","qfo","trace.npz"))["lengths"].astype(np.int32)
    store,ids,taxa = design.database(d,groups,lengths)
    reps,masks = design.families.representatives(groups,d.sp,lengths)
    if not np.array_equal(genes,reps):
        raise ValueError("R832 representatives moved")
    batches = list(store.species.values())
    residues = {str(t):sha(s.flat_sequences) for t,s in zip(taxa,batches,strict=True)}
    sizes = np.empty(d.n,np.int64)
    sizes[ids] = np.repeat([len(s.flat_sequences) for s in batches],[s.num_sequences for s in batches])
    flat = np.concatenate([s.flat_sequences for s in batches])
    offset = np.empty(d.n,np.int64)
    offset[ids] = np.cumsum(lengths[ids],dtype=np.int64)-lengths[ids]
    norm = np.zeros(choice.shape)
    values = np.full(choice.shape,np.inf)
    start = 0
    for i in range(int(anchor["blocks"])):
        pending = np.load(base/f"block-{i}-pending.npy",mmap_mode="r")
        columns = taxa[start:start+pending.shape[1]]
        q,j = np.nonzero(pending>=0)
        good = np.array(columns)[j]
        nominated = pending[q,j]
        if (int((choice[:,columns]>=0).sum())!=len(q) or
                not np.array_equal(choice[q,good],ids[nominated])):
            raise ValueError("R809 proposal changed")
        norm[q,good] = np.load(base/f"block-{i}-norm.npy",mmap_mode="r")
        values[q,good] = np.load(base/f"block-{i}-eval.npy",mmap_mode="r")
        start += pending.shape[1]
    if (start!=len(taxa) or not np.array_equal(yes,values<1e-4) or
            int(yes.sum())!=int(anchor["positive"]) or int((choice>=0).sum())!=int(anchor["proposals"])):
        raise ValueError("Different anchor")
    return dict(genes=genes,choice=choice,norm=norm,values=values,taxa=taxa,residues=residues,
                ids=ids,lengths=lengths,masks=masks,sizes=sizes,offset=offset,flat=flat,
                primary=layout,native=receipt)


def mode_check(folder,mode,d,model):
    trace = folder/mode/"trace"
    plan = read(folder/mode/"replay.json")
    if (plan["worker"]!=digest(observer.EXE) or plan["phy"]!=(mode=="phy") or
            read(trace/"taxa.json")!=model["residues"]):
        raise ValueError("Changed observer, mode or encoded target strings")
    request = load(trace,"requests")
    db = load(trace,"layout")
    taxa = db["taxa"]
    ids = db["ids"]
    genes = request["genes"]
    perm = order(model["genes"],genes,d.n)
    order(np.arange(d.n),ids,d.n)
    order(np.arange(len(model["taxa"])),taxa,len(taxa))
    qlen = model["lengths"][genes]
    query = design.mt.secondary._gather(model["flat"],model["offset"][genes],qlen)
    if (not np.array_equal(request["species"],d.sp) or
            not np.array_equal(request["masks"],model["masks"][perm]) or
            not np.array_equal(db["lengths"],model["lengths"][ids]) or
            not np.array_equal(db["sizes"],model["sizes"][ids]) or
            read(trace/"query.json")!=dict(residues=sha(query),lengths=sha(qlen))):
        raise ValueError("Wrong query or database")
    hits = load(trace,"hits")
    start = cursor = 0
    records_ = []
    for i in range(len(list(trace.glob("input-*.npz")))):
        pending = load(trace,f"input-{i}")["pending"]
        data = load(trace,f"output-{i}")
        end = start+pending.shape[1]
        cols = taxa[start:end]
        ix = np.ix_(perm,cols)
        chosen,yes,_,scores = design.decode((pending,data["values"],data["norm"]),ids,genes,
                                           cols,request["masks"],d.sp)
        shift = changes(model["choice"][ix],chosen,model["norm"][ix],model["values"][ix],data)
        q,j = np.nonzero(yes)
        selected = slice(cursor,cursor+len(q))
        if (not np.array_equal(hits["query"][selected],genes[q]) or
                not np.array_equal(hits["target"][selected],chosen[q,j]) or
                not np.array_equal(hits["score"][selected],scores)):
            raise ValueError("Different significance handoff")
        records_.append(dict(mode=mode,block=i,**shift))
        cursor += len(q)
        start = end
    if start!=len(taxa) or any(len(x)!=cursor for x in hits.values()):
        raise ValueError("Missing blocks or responses")
    total = Counter()
    for row in records_:
        total.update({k:v for k,v in row.items() if k not in ("mode","block")})
    return records_,dict(mode=mode,blocks=len(records_),**total,
                 reordered_queries=int((genes!=model["genes"]).sum()),
                 reordered_targets=int((taxa!=model["taxa"]).sum()),
                 reordered_rows=int((ids!=model["ids"]).sum()),hits=digest(trace/"hits.npz"))


def run(label, name="R836", partial=None):
    if task_cpus()!=1 or partial not in ("seq","phy",None):
        raise ValueError("Expected a single reader")
    dest = REC/"results"/label
    dest.mkdir()
    folder = REC/"results"/(name+"-qfo")
    if not partial:
        folder, _, receipt = design.verified(name,"qfo")
    else:
        receipt = None
    binding = read(folder/"observer.json")
    if (binding["driver"]!=digest(observer.__file__) or binding["worker"]!=digest(observer.WORKER)
            or (not partial and binding["job"]!=str(read(folder/"verified.json")["job"]))
            or binding["observer"]!=digest(observer.EXE) or binding["stock"]!=digest(observer.stock.__file__)
            or digest(folder/"stock_worker.py")!=binding["worker"]):
        raise ValueError("Source mismatch")
    d = design.Dataset("qfo")
    model = canonical(d)
    detail,total = [],[]
    for mode in ([partial] if partial else ["seq","phy"]):
        rows_, result = mode_check(folder,mode,d,model)
        print(result,flush=True)
        detail.extend(rows_)
        total.append(result)
    table(dest/"blocks.tsv",detail)
    table(dest/"parity.tsv",total)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset="qfo",script=digest(__file__),
          source=name,receipt=receipt,observed=binding,primary=model["primary"],native=model["native"],
          scope=partial or "both",files={p.name:digest(p) for p in dest.glob("*.tsv")}))


if __name__=="__main__":
    run(*sys.argv[1:])
