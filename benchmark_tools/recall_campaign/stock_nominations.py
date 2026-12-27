"""R858: independent replay of any discordant proposals in an otherwise matched trace."""
from collections import defaultdict
import os
import sys
from unittest.mock import patch

import numpy as np

import secondary_layout as layout
import stock_parity as parity
from common import REC, digest, task_cpus, write
from report import table
from validation_register import records
from orthohmm.search import prefilter,secondary,viterbi


def reduced(flat):
    # Collapse unknowns to an invalid class, retaining their positions.
    alphabet = bytes(prefilter.REDUCED_ALPHA) + bytes([20])*236
    return bytes(flat).translate(alphabet)


def support(query,target):
    # Do not use the application's k-mer index, ranking function or hash codes.
    words = [(j,query[j-5:j+1]) for j in range(5,len(query)) if max(query[j-5:j+1])<9]
    hits = {w:[] for _,w in words}
    for t,s in enumerate(target):
        for i in range(len(s)-5):
            slot = hits.get(s[i:i+6])
            if slot is not None and len(slot)<=32:
                slot.append((t,i))
    states = {}
    for j,w in words:
        if len(hits[w])>32:
            continue
        for t,i in hits[w]:
            previous,pos,matches,votes = states.get(t,(-1,-1,0,0))
            if previous==j:
                continue
            if previous>=0 and i>pos and abs(j-previous-i+pos)<=8:
                votes += 1
            states[t] = j,i,matches+1,votes
    return {t:(votes,matches,(4*votes+matches)**2/(len(target[t])+40.) if votes else 0.)
            for t,(_,_,matches,votes) in states.items()}


def winner(scores):
    return min((t for t in scores if scores[t][2]>0),key=lambda t:(-scores[t][2],t),default=-1)


def nominations(q,target):
    codes = np.frombuffer(reduced(q.flat_sequences),dtype=np.uint8).copy()
    full = reduced(target.flat_sequences)
    letters = [full[int(off):int(off+n)] for off,n in zip(target.offsets,target.lengths)]
    s = support(bytes(codes),letters)
    lib,ok = prefilter._load_c_prefilter()
    if not ok or not hasattr(lib,"coherent_reduced_targets_c"):
        raise ValueError("Missing compiled comparison")
    native, = secondary.coherent_targets(q,target,1,reduced_codes=codes)
    with patch.object(prefilter,"_load_c_prefilter",return_value=(None,False)):
        portable, = secondary.coherent_targets(q,target,1,reduced_codes=codes)
    if native!=winner(s) or portable!=native:
        raise ValueError("Different direct, compiled or portable rankings")
    return s


def score(q,db,ids,sizes):
    def scalar(*args,**kw):
        return viterbi.batch_viterbi_c(*args,n_threads=1,xdrop=0,use_avx2=False)
    with patch.object(layout.engine,"batch_viterbi_multipair_c",scalar):
        out = layout.mt._score(q,db,"BLOSUM62",1,sizes,np.array([ids],dtype=np.int32))
    if out.target_indices.tolist()!=list(ids):
        raise ValueError("Lost score correspondence")
    return out


def trace_pairs(folder,source,mode):
    r, = records(source+"_parity",mode=mode)
    if (int(r["reordered_queries"])+int(r["reordered_targets"])+int(r["reordered_rows"]) or
            digest(folder/"hits.npz")!=r["hits"]):
        raise ValueError("Unmatched observer or order")
    ref,_,_ = parity.design.verified("R809","native")
    count = offset = 0
    for i in range(int(r["blocks"])):
        p = parity.load(folder,"input-"+str(i))["pending"]
        a = np.load(ref/f"block-{i}-pending.npy")
        if p.shape!=a.shape or not np.array_equal(a>=0,p>=0):
            raise ValueError("Proposal availability changed")
        rows,cols = np.nonzero(a!=p)
        if len(rows):
            result = parity.load(folder,"output-"+str(i))
            positions = np.flatnonzero((p!=a)[a>=0])
            for x,y,h in zip(rows,cols,positions,strict=True):
                yield int(x),int(offset+y),int(a[x,y]),int(p[x,y]),result["norm"][h],result["values"][h]
                count += 1
        offset += p.shape[1]
    if offset!=78 or count!=int(r["choices"]):
        raise ValueError("Missing differences")


def one(model,d,item):
    row,column,a,b,norm,evalue = item
    taxon = model["taxa"][column]
    query,db,_ = layout.material(model,np.array([row]))
    ids = model["ids"]
    members = np.flatnonzero(d.sp[ids]==taxon)
    start = int(members[0])
    if (not np.array_equal(members,start+np.arange(len(members))) or not {a,b}<=set(members)
            or model["choice"][row,taxon]!=ids[a]):
        raise ValueError("Changed target IDs")
    lengths = db.lengths[members]
    begin = int(db.offsets[start])
    flat = db.flat_sequences[begin:begin+int(lengths.sum())]
    target = layout.SpeciesSequences("target",range(len(lengths)),flat,db.offsets[members]-begin,lengths)
    if parity.sha(flat)!=model["residues"][str(taxon)]:
        raise ValueError("Changed target sequences")
    scores = nominations(query,target)
    values = score(query,db,(a,b),model["sizes"][ids])
    if (not np.array_equal(values.scores,[model["norm"][row,taxon],norm])
            or not np.array_equal(values.evalues,[model["values"][row,taxon],evalue])):
        raise ValueError("Different scalar replay of discordant scores")
    best = winner(scores)
    rows = []
    for index,name,target_id in ((0,"reference",a),(1,"trace",b)):
        votes,matches,weight = scores.get(target_id-start,(0,0,0.))
        rows.append(dict(row=row,query=int(model["genes"][row]),length=int(query.lengths[0]),
                         column=column,taxon=taxon,side=name,target=int(ids[target_id]),
                         chosen=bool(best==target_id-start),coherent=votes,distinct=matches,
                         weight=weight,tied_best=bool(best!=-1 and scores[best][2]==weight),
                         normalized=values.scores[index],evalue=values.evalues[index],
                         significant=bool(values.evalues[index]<1.e-4)))
    return rows


def run(label,mode="seq",source="R837a"):
    if task_cpus()!=1:
        raise ValueError("Expected 1 CPU")
    dest = REC/"results"/label
    dest.mkdir()
    folder = REC/"results"/"R836-qfo"/mode/"trace"
    _,ticket,stamp = parity.design.verified(source,"qfo")
    d = parity.design.Dataset("qfo")
    model = parity.canonical(d)
    if ticket["native"]!=model["native"]:
        raise ValueError("Changed score anchor")
    data = []
    for item in trace_pairs(folder,source,mode):
        data.extend(one(model,d,item))
    if data:
        table(dest/"cases.tsv",data)
    total = dict(changes=len(data)//2,queries=len({r["row"] for r in data}),
                 reference=sum(r["chosen"] for r in data if r["side"]=="reference"),
                 trace=sum(r["chosen"] for r in data if r["side"]=="trace"),
                 trace_ties=sum(r["tied_best"] for r in data if r["side"]=="trace"),
                 significant=sum(r["significant"] for r in data))
    print(total,flush=True)
    table(dest/"counts.tsv",[total])
    write(dest/"verified.json",dict(dataset="qfo",job=os.environ["SLURM_JOB_ID"],script=digest(__file__),
          anchor=model["native"],reader=digest(parity.__file__),comparison=stamp,mode=mode,
          files={p.name:digest(p) for p in dest.glob("*.tsv")}))


if __name__=="__main__":
    run(*sys.argv[1:])
