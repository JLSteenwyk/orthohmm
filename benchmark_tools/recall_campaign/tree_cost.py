"""R518..520. Cost and scientific signatures of R138 tree replay, no label input."""
from collections import Counter
import cProfile
import gc
import hashlib
import os
from pathlib import Path
import pstats
import sys
import time

import numpy as np
import tree_cross as cross
from orthohmm import phylogeny as lib
from common import REC,HERE,WORKING,PHY,read,write,digest,timed,task_cpus
from panel import rows
from report import table

pp=cross.phy


def inputs(ds):
    entry,=(r for r in rows(HERE/"R222_ledger.tsv") if r["dataset"]==ds and r["mode"]=="phy")
    root=REC/("production" if ds=="qfo" else "confirmation")/f'{entry["experiment"]}-{ds}-phy'
    folder=root/"out"/PHY
    path=folder/"species_tree.rooted.nwk"
    merges=root/"out"/WORKING/"phylogeny_candidate_merges.json"
    comp=merges.with_name("phylogeny_candidate_superfamilies.txt")
    for file,key in ((path,"tree"),(merges,"merges"),(comp,"candidate"),(root/"verified.json","execution")):
        if digest(file)!=entry[key]:
            raise ValueError("Different production records")
    files=sorted(f.name for f in (root/"input").iterdir())
    owners=pp._load_sequence_data(str(root/"input"),files)[1]
    tree=pp.parse_species_tree(path,files).tree
    families=[(f"Family{i:07d}",g) for i,g in enumerate(pp._read_clusters(comp))]
    rules=pp._local_constraints(families,read(merges))
    chosen={name:genes for name,genes in families if pp.family_requires_reconciliation(genes,owners)}
    if (len(chosen)!=int(entry["gene_trees"]) or
        set(chosen)!={p.name[:-8] for p in (folder/"gene_trees").glob("*.raw.nwk")}):
        raise ValueError("Incomplete tree archive")
    return entry,folder,tree,owners,rules,chosen


def examples(chosen,n=24):
    order=sorted(chosen,key=lambda k:(len(chosen[k]),k))
    if not order or n<2:
        raise ValueError("Need representative and large families")
    yield "base",[order[i] for i in np.linspace(0,len(order)-1,min(len(order),n),dtype=int)]
    yield "tail",order[-min(n,len(order)):]


def sha(s):
    return hashlib.sha256(s.encode()).hexdigest()


def prepare(name,data):
    entry,folder,tree,owners,rules,chosen=data
    genes=chosen[name]
    ck=read(folder/"checkpoints"/(name+".json"))
    raw=(folder/"gene_trees"/(name+".raw.nwk")).read_text()
    if (ck["status"]!="complete" or ck["family_id"]!=name or ck["genes"]!=list(genes)
        or ck["raw_tree_sha256"]!=sha(raw) or ck["species_tree_sha256"]!=entry["tree"]):
        raise ValueError("Raw tree provenance mismatch")
    args=raw,name,genes,tree,{g:owners[g] for g in genes},cross.CONFIG,True,False
    return ck,args,rules.get(name,())


def verify(label,rooted,out,ck):
    q=out.reconciliation
    if label=="protected" and (sha(rooted+"\n")!=ck["rooted_tree_sha256"]
        or sha(q.annotated_newick+"\n")!=ck["annotated_tree_sha256"] or ck["root_choice"]!=out.root_choice):
        raise ValueError(("Different R138 outcome",ck["family_id"]))
    if q.ortholog_pairs!=out.ortholog_pairs or q.root_groups!=out.root_groups or (
            q.ortholog_pair_confidence!=out.ortholog_pair_confidence):
        raise ValueError("Contradictory results")
    # Include exact floats, ordered pairs, Newick and all node records.
    return sha(repr((ck["raw_tree_sha256"],rooted,q.family_id,q.root_groups,q.nodes,
               q.ortholog_pairs,q.ortholog_pair_confidence,q.annotated_newick,q.duplication_count,
               q.speciation_count,q.uncertain_count,out.root_choice)))


def evaluate(items,label,profile=None):
    result=[]
    for name,(ck,args,rule) in items:
        if profile is not None:
            profile.enable()
        start=time.process_time_ns()
        wall=time.monotonic_ns()
        rooted,out=pp._choose_reconciliation(*args,rule if label=="protected" else None)
        elapsed=time.process_time_ns()-start
        delta=time.monotonic_ns()-wall
        if profile is not None:
            profile.disable()
        q=out.reconciliation
        sig=verify(label,rooted,out,ck)
        result.append(dict(name=name,n=len(args[2]),sha=sig,choice=out.root_choice,
               calls=len(q.ortholog_pairs),duplicates=q.duplication_count,
               requested_paralogs=len(q.paralog_pairs),cpu_ns=elapsed,wall_ns=delta))
        del q,out
        if len(result)%1000==0:
            print(label,len(result),flush=True)
            gc.collect()
    return result


def functions(label,profiler):
    for (file,line,fn),(_,calls,own,total,_) in pstats.Stats(profiler).stats.items():
        if Path(file).name not in ("phylogeny.py","phylogeny_pipeline.py") or fn.startswith("<"):
            continue
        yield dict(scope=label,file=Path(file).name,line=line,fn=fn,calls=calls,
                   own_s=own,cumulative_s=total)


def summary(scope,tag,result):
    counts=Counter(r["choice"] for r in result)
    add=lambda key:sum(item[key] for item in result)
    return dict(scope=scope,mode=tag,n=len(result),largest=max(r["n"] for r in result),
                proteins=add("n"),cpu_s=add("cpu_ns")*1e-9,wall_s=add("wall_ns")*1e-9,
                orthologs=add("calls"),paralogs=add("requested_paralogs"),
                duplications=add("duplicates"),midpoint=counts["midpoint"],
                sha=sha("".join(r["sha"] for r in result)))


def run(ds,dest,action):
    if task_cpus()!=1:
        raise ValueError("Single worker required")
    if action in ("profile","reference"):
        cross.source.validate()
    elif action!="comparison":
        raise ValueError("Unknown replay action")
    dest.mkdir()
    clock={}
    with timed(clock,"input"):
        data=inputs(ds)
    details=[]
    aggregate=[]
    if action=="profile":
        for scope,items in examples(data[-1]):
            with timed(clock,scope):
                ready=[(name,prepare(name,data)) for name in items]
                prof=cProfile.Profile()
                result=evaluate(ready,"protected",prof)
                details.extend(functions(scope,prof))
                aggregate.append(summary(scope,"protected",result))
        table(dest/"profile.tsv",details)
    else:
        for mode in ("reference","protected"):
            with timed(clock,mode):
                result=evaluate(((name,prepare(name,data)) for name in sorted(data[-1])),mode)
                aggregate.append(summary("all",mode,result))
                table(dest/(mode+".tsv"),result)
                if mode=="protected" and aggregate[-1]["midpoint"]!=int(data[0]["midpoint"]):
                    raise ValueError("Unexpected number of midpoint choices")
                if action=="comparison":
                    folder=REC/f"results/R519-{ds}"
                    path=folder/(mode+".tsv")
                    if read(folder/"verified.json")["files"][path.name]!=digest(path):
                        raise ValueError("Changed baseline")
                    if [(r["name"],r["sha"]) for r in result]!=[(r["name"],r["sha"]) for r in rows(path)]:
                        raise ValueError("Exact agreement failed")
    table(dest/"cost.tsv",aggregate)
    write(dest/"verified.json",dict(dataset=ds,job=os.environ["SLURM_JOB_ID"],clock=clock,action=action,
        entry=data[0],code=digest(__file__),build={Path(m.__file__).name:digest(m.__file__) for m in (lib,pp)},
        files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2],sys.argv[3])
