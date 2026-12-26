"""R497. Localize order losses in the production pipeline, not just in direct scores."""
from collections import Counter
import os
import random
import sys

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

import order_review as order
import simulate_joins as sim
from common import REC,HERE,WORKING,digest,labels,read,read_groups,task_cpus,timed,write
from panel import rows
from partial_review import source
from reference import contains
from report import table

design=order.trial.design


def edge_graph(folder,index):
    path=folder/"out"/WORKING/"orthohmm_edges.txt"
    left,right=[],[]
    with path.open() as stream:
        for row in stream:
            x,y,w=row.split()
            if not np.isfinite(float(w)):
                raise ValueError("Non-finite edge")
            left.append(index[x])
            right.append(index[y])
    if read(folder/"metrics.json")["counts"]["network_edges"]!=len(left):
        raise ValueError("Wrong network")
    a,b=np.array(left,np.int64),np.array(right,np.int64)
    n=len(index)
    graph=coo_matrix((np.ones(len(a)),(a,b)),shape=(n,n)).tocsr()
    return np.unique(np.minimum(a,b)*n+np.maximum(a,b)),connected_components(graph,directed=False)[1],digest(path)


def hits(folder,keys,ids,sp,primary):
    lengths=np.empty(len(sp),np.int32)
    store=sim.trial.SequenceStore.from_fasta_directory(folder/"input",sorted(p.name for p in (folder/"input").iterdir()))
    for _,g,size in store.get_gene_lengths():
        lengths[ids[g]]=size
    db=sim.sequences(folder,lengths)
    if list(db.ids)!=list(ids):
        raise ValueError("Different order")
    evidence=sim.probe.rescore(db,sp,keys,task_cpus())
    n=len(sp)
    x,y=np.divmod(keys,n)
    src,dst,s=primary
    overlap=sim.probe.verify_overlap(n,evidence,dict(x=src,y=dst,score=s))
    called=np.zeros(2*len(keys),bool)
    called[overlap]=True
    use=np.asarray(evidence["evalue"])<1.e-4
    if (called&~use).any():
        raise ValueError("Different scoring gate")
    a,b=(np.searchsorted(evidence["keys"],k) for k in (keys,y*n+x))
    return dict(hmm_full=use[a]|use[b],hit=called[a]|called[b],
                bidirectional=called[a]&called[b]),len(overlap)


def profile(folder,receipt,item,expected):
    prep=order.trial.cli.cli.case_inputs(item,"order")
    case,truth,_,owners,_=prep
    known=set(map(tuple,truth["ortholog_pairs"]))
    root=folder/case
    phy=root/"control_phy"
    check=phy/"out"/WORKING/"high_sensitivity_checkpoint"
    names,sp,*initial=sim.trial.load_accuracy_checkpoint(check)
    ids={g:i for i,g in enumerate(names)}
    n=len(sp)
    if set(owners)!=ids.keys() or len(ids)!=n:
        raise ValueError("Different genes")
    pairs=np.array(sorted(min(ids[a],ids[b])*n+max(ids[a],ids[b]) for a,b in known),np.int64)
    x,y=np.divmod(pairs,n)
    all_masks,overlap=hits(phy,pairs,ids,np.asarray(sp,np.int32),initial)
    graph,cc,network=edge_graph(phy,ids)
    all_masks.update(edge=contains(graph,pairs),connected=cc[x]==cc[y])
    partition=phy/"out"/WORKING/"phylogeny_candidate_superfamilies.txt"
    g=labels(read_groups(partition,ids),n)
    all_masks["candidate"]=g[x]==g[y]
    artifacts=dict(case=case,seed=item["seed"],taxa=item["taxa"],context=item["context"],
                   truth=digest(item["truth"]),graph=network,candidate=digest(partition),overlap=overlap)
    errors={}
    for arm in order.ARMS:
        for mode in order.MODES:
            label=arm+"_"+mode
            loc=root/label
            proof=receipt["proofs"][case][label]
            if (digest(loc/"audit.json")!=proof["audit"] or any(
                    digest(loc/"out"/WORKING/"high_sensitivity_checkpoint"/f)!=v for f,v in proof["hits"].items())
                    or proof["hits"]!=receipt["proofs"][case]["control_phy"]["hits"]):
                raise ValueError("Changed input")
            called=order.pairs(loc,mode,owners)
            prior=expected.pop((item["seed"],item["taxa"],item["context"],mode,arm))
            summary=order.counts(called,known,owners)
            if any(float(prior[k])!=v for k,v in summary.items()):
                raise ValueError("Inconsistent scored pairs")
            errors[label]=called-known
            eligible=np.array(sorted(min(ids[a],ids[b])*n+max(ids[a],ids[b]) for a,b in called),np.int64)
            all_masks[label]=contains(eligible,pairs)
            if all_masks[label].sum()!=summary["tp"]:
                raise ValueError("Inconsistent reference")
    return names,x,y,all_masks,errors,artifacts


def movement(a,b):
    shared=int((a&b).sum())
    one,two=int(a.sum()),int(b.sum())
    return dict(plain=one,moved=two,retained=shared,lost=one-shared,gained=two-shared)


def loss_map(d,admitted):
    stages=(("outside_score",~d["hmm_full"]),("outside_prefilter",~d["hit"]),
            ("not_edge",~d["edge"]),("direct_edge",d["edge"]))
    states=(("no_candidate",~d["candidate"]),("candidate",d["candidate"]))
    output=Counter()
    todo=admitted.copy()
    for name,mask in stages:
        for code,state in states:
            take=todo&mask&state
            output[name+"_"+code]+=int(take.sum())
            todo[take]=False
    if todo.any() or sum(output.values())!=admitted.sum():
        raise ValueError("Incomplete assignment")
    return dict(output)


def compare(plain,moved,shifted,kind):
    names,x,y,a,fp,_=plain
    if list(names)!=list(moved[0]) or not np.array_equal(x,moved[1]) or not np.array_equal(y,moved[2]):
        raise ValueError("Different simulation pair keys")
    b,negative=moved[3:5]
    flag=np.array([g in shifted for g in names],np.int8)
    types=np.array([kind[g] for g in names])
    if np.any(types[x]!=types[y]):
        raise ValueError("Truth crosses designed origins")
    channel=flag[x]+flag[y]
    stages,losses,errors=[],[],[]
    for tag,subset in (("all",np.ones(len(x),bool)),("single",types[x]=="single"),
                       ("ancient",types[x]=="ancient"),("burst",types[x]=="burst")):
        for level in range(3):
            use=subset&(channel==level)
            if not use.any():
                continue
            base=dict(kind=tag,affected=level,pairs=int(use.sum()))
            for k in a:
                stages.append(dict(**base,stage=k,**movement(a[k][use],b[k][use])))
            for k in fp:
                lost=use&a[k]&~b[k]
                losses.append(dict(**base,product=k,missing=int(lost.sum()),
                                   also_lost_hit=int((lost&a["hit"]&~b["hit"]).sum()),**loss_map(b,lost)))
    for k in fp:
        x,y=fp[k],negative[k]
        errors.append(dict(product=k,plain_fp=len(x),moved_fp=len(y),retained_fp=len(x&y),
                           added_fp=len(y-x),removed_fp=len(x-y)))
    return stages,losses,errors


def run(dest,index):
    sim.probe.validate()
    dataset=f"x24p{index}"
    seed=design.SEEDS[index]
    folder=REC/f"results/R486-{dataset}"
    row,=(v for v in rows(HERE/"R486_jobs.tsv") if v["dataset"]==dataset)
    rc=source(folder,row["sha256"])
    cases,stamp=order.trial.inputs(24,index)
    if rc["source"]!=stamp:
        raise ValueError("Different source")
    tablefile=HERE/"R487_scores.tsv"
    exp={(seed,24 if r["scope"]=="full24" else 12,r["context"],r["mode"],r["arm"]):r for r in rows(tablefile)
         if int(r["seed"])==seed and r["scope"]!="shared12"}
    if len(exp)!=16:
        raise ValueError("Missing comparisons")
    hist=read(design.ROOT/str(seed)/"histories.json")
    moved,_=design.mark(design.model.tree(24,random.Random(seed)),hist,seed)
    kind={g:h["kind"] for h in hist for g in h["origins"]}
    dest.mkdir()
    clock,calls={},{}
    for item in cases:
        with timed(clock,item["parent"]):
            calls[item["taxa"],item["context"]]=profile(folder,rc,item,exp)
    if exp or len(calls)!=4:
        raise ValueError("Missing arm")
    table(dest/"sources.tsv",[c[-1] for c in calls.values()])
    results={name:[] for name in ("stages","losses","errors")}
    for n in (12,24):
        trial=compare(calls[n,"plain"],calls[n,"moved"],moved,kind)
        for key,part in zip(results,trial,strict=True):
            results[key].extend(dict(seed=seed,taxa=n,**z) for z in part)
    for name,values in results.items():
        table(dest/(name+".tsv"),values)
    write(dest/"verified.json",dict(dataset=dataset,job=os.environ["SLURM_JOB_ID"],clock=clock,
          code=digest(__file__),hmm=digest(sim.probe.__file__),input=row["sha256"],scores=digest(tablefile),
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1],int(sys.argv[2]))
