"""R491. Explain identifiability of existing R465 joins without tuning or reassigning any."""
from collections import Counter,defaultdict
from pathlib import Path
import os
import sys
from types import SimpleNamespace

from Bio import Phylo
import numpy as np

import simulate_joins as sim
import guide_quartet as design
import founder_trace as trace
from common import HERE,REC,PHY,WORKING,digest,read,timed,write,task_cpus
from graft import ancestral_table
from panel import rows
from report import table


def category(v,i,sizes):
    if min(sizes)<2:
        return "small"
    if not sum(v[k][i] for k in design.FIELDS[:7]):
        return "no_pair"
    if not sum(v[k][i] for k in design.FIELDS[2:7]):
        return "same_split" if v["same_split"][i] else "unresolved"
    a,b,c=(v[k][i] for k in ("guide","source","other"))
    if not a+b+c:
        return "no_score"
    if b>a:
        return "source"
    return "guide" if a>b else "even"


def observe(old,new,events,indices,sp,db,pairs,topologies):
    # R465 may use one source label across several roots. Only unsplit
    # sources can be joined. Collapse labels solely to recover the ledger.
    n=len(sp)
    names=sorted(indices,key=indices.get)
    if list(db.ids)!=names:
        raise ValueError("Different order")
    a=design.compact([old[k] for k in names])
    b=design.compact([new[k] for k in names])
    skipped=np.array([events.get(new[k])=="hmm_island" for k in names])
    native=np.array(sorted(min(indices[i],indices[j])*n+max(indices[i],indices[j])
                          for i,j in pairs),np.int64)
    empty=np.empty(0,np.int64)
    data,jobs,wanted=design.panels(a,b,sp,db.lengths,native,skipped,
                                   [("none",dict(a=empty,b=empty),empty)])
    scores=design.probe.rescore(db,sp,wanted,task_cpus()) if len(wanted) else {}
    signal=data["retained"]
    slots=defaultdict(list)
    for i,g in enumerate(names):
        slots[a[i]].append(g)
    assignments={}
    for tree,matrix in topologies.items():
        design.apply(data,jobs,wanted,sp,matrix,scores)
        calls={}
        for i,(x,y) in enumerate(zip(signal["a"],signal["b"],strict=True)):
            sizes=[len(set(sp[[indices[g] for g in slots[j]]])) for j in (x,y)]
            calls[x,y]=category(signal,i,sizes)
        assignments[tree]=calls
    return slots,assignments,len(wanted)


def attribute(slots,assignments,added,truth):
    sums=defaultdict(Counter)
    available=set(added)
    if assignments["inferred"].keys()!=assignments["actual"].keys():
        raise ValueError("Guide-dependent inclusion")
    for (x,y),pred in assignments["inferred"].items():
        counts=sums[pred,assignments["actual"][x,y]]
        counts["sources"]+=1
        for a in slots[x]:
            for b in slots[y]:
                key=tuple(sorted((a,b)))
                if key not in available:
                    raise ValueError("Unexpected source pair")
                available.remove(key)
                counts["tp" if key in truth else "fp"]+=1
    if available:
        raise ValueError("Unexplained call")
    return sums


def case(root,item,proof):
    phy=root/"phy"
    hist=Path(item["truth"]).parents[1]/"histories.json"
    guide=hist.with_name("species.nwk")
    if (digest(hist)!=item["history"] or digest(guide)!=item["tree"] or
            digest(item["truth"])!=item["truth_sha256"]):
        raise ValueError("History changed")
    origins={g:(h["index"],*v) for h in read(hist) for g,v in h["origins"].items()}
    ids,sp,*_=sim.trial.load_accuracy_checkpoint(phy/"out"/WORKING/"high_sensitivity_checkpoint")
    indices={v:i for i,v in enumerate(ids)}
    if indices.keys()!=origins.keys():
        raise ValueError("Different genes")
    sp=np.asarray(sp,np.int32)
    lengths=np.empty(len(ids),np.int32)
    species={}
    files=sorted(p.name for p in (phy/"input").iterdir())
    store=sim.trial.SequenceStore.from_fasta_directory(phy/"input",files)
    for _,g,length in store.get_gene_lengths():
        lengths[indices[g]]=length
        k=int(sp[indices[g]])
        if species.setdefault(k,origins[g][1])!=origins[g][1]:
            raise ValueError("Taxon order mismatch")
    db=sim.sequences(phy,lengths)
    old,new,events,_=trace.trace(root,origins)
    one,two=[trace.read_pairs(root,label,origins,proof[label]) for label in ("control","phy")]
    d=SimpleNamespace(ids=indices,out=phy/"out",root=phy,sp=sp)
    inferred=design.mapping(d)
    actual=ancestral_table(Phylo.read(guide,"newick"),species)
    slots,assignments,wanted=observe(old,new,events,indices,sp,db,two,
                                      dict(inferred=inferred,actual=actual))
    extra={(a,b) for a,b in two-one if old[a]!=old[b] and events[new[a]]=="hmm_complement"}
    truth={tuple(p) for p in read(item["truth"])["ortholog_pairs"]}
    return attribute(slots,assignments,extra,truth),wanted,digest(d.out/PHY/"species_tree.rooted.nwk")


def run(dest):
    design.probe.validate()
    job,=rows(HERE/"R484_jobs.tsv")
    raw=REC/"results/R484-challenge"
    panel=trace.verified(raw,job["sha256"])
    expected=defaultdict(Counter)
    for r in rows(raw/"attribution.tsv"):
        if r["direction"]=="added" and r["channel"]=="hmm_complement":
            for k in ("tp","fp"):
                expected[r["case"]][k]+=int(r[k])
    dest.mkdir()
    clock,results,sources={},{},[]
    for ds,stamp in sorted(panel["inputs"].items()):
        folder=REC/("results/R465-"+ds)
        ctl=trace.verified(folder,stamp)
        pre=trace.verified(REC/("results/R464-"+ds),ctl["source"])
        for item in pre["cases"]:
            name=item["parent"]
            tags=dict(case=name,taxa=item["taxa"],condition=item["condition"])
            with timed(clock,name):
                answer,count,sha=case(folder/name,item,ctl["proofs"][name])
            ref=expected.pop(name,Counter())
            if any(ref[k]!=sum(z[k] for z in answer.values()) for k in ("tp","fp")) or name in results:
                raise ValueError("Different founder count")
            sources.append(dict(**tags,guidesha=sha,actualsha=item["tree"],comparisons=count,
                                tp=ref["tp"],fp=ref["fp"]))
            results[name]=[dict(**tags,inferred=k[0],actual=k[1],sources=v["sources"],tp=v["tp"],fp=v["fp"])
                           for k,v in sorted(answer.items())]
    if expected or len(results)!=24:
        raise ValueError("Missing cases")
    table(dest/"categories.tsv",[v for part in results.values() for v in part])
    table(dest/"sources.tsv",sources)
    write(dest/"verified.json",dict(dataset="challenge",clock=clock,job=os.environ["SLURM_JOB_ID"],
          code=digest(__file__),quartets=digest(design.__file__),kernel=digest(design.probe.__file__),
          proof=job["sha256"],files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
