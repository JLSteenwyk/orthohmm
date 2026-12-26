"""Post-selection only: attribute changes to known histories, never infer settings from them."""
import argparse
from collections import Counter,defaultdict
import csv
from itertools import product
import os

from common import REC,HERE,BUILD,PHY,WORKING,read,digest,write,timed
from panel import rows
from report import table
from simulation_report import case_inputs,audit,pair_set
from benchmark_tools.zombi_truth import event_graph,xml_graph

PANELS={
    "validation":("R102","R108","trial10"),
    "recheck":("R111","R137","trial13"),
    "additional_large":("R151","R152","frozen01"),
    "final":("R149","R150","frozen01"),
}


def events(graph,keep,tips):
    """Classify by actual simulated event, not an event inferred by either method."""
    result={}
    def visit(node,older):
        event,children=graph[node]
        if event=="F":
            return {node:"none"} if node in keep else {}
        if event=="L":
            return {}
        taxon=node.rsplit("_",1)[0]
        age="stem" if taxon=="Root" else ("terminal" if taxon in tips else "internal")
        category=age if event=="D" else older
        a,b=[visit(child,category) for child in children]
        for x,y in product(a,b):
            if x.rsplit("_",1)[0]==y.rsplit("_",1)[0]:
                continue
            if event=="D":
                label=age+"_paralog"
            elif "internal" in (a[x],b[y]):
                label="later_internal_copy"
            elif "terminal" in (a[x],b[y]):
                label="later_terminal_copy"
            elif older!="none":
                label="earlier_duplication"
            else:
                label="simple_ortholog"
            result[tuple(sorted((x,y)))]=label
        descendants={**a,**b}
        if event=="D":
            return dict.fromkeys(descendants,age)
        return descendants
    if set(visit("Root_1","none"))!=keep:
        raise ValueError("Observed species or leaves differ")
    return result


def history(folder,truth):
    with (folder/"T/Events.tsv").open() as stream:
        tips={r["NODES"] for r in csv.DictReader(stream,delimiter="\t") if r["EVENT"]=="F"}
    inventory={}
    truth_keys=pair_set(truth["ortholog_pairs"])
    seen=set()
    norm=lambda g:{k:(e,sorted(c)) for k,(e,c) in g.items()}
    for family,members in truth["families"].items():
        graph=event_graph(folder/f"G/Gene_families/{family}_events.tsv")
        if norm(graph)!=norm(xml_graph(folder/f"G/Gene_trees/{family}_rec.xml")):
            raise ValueError("Different native histories")
        prefix=f"F{family}__"
        keep={gene.removeprefix(prefix) for gene in members}
        if {prefix+name for name in keep}!=set(members):
            raise ValueError("Unexpected family names")
        loss=any(event=="L" for event,_ in graph.values())
        for (a,b),kind in events(graph,keep,tips).items():
            key=prefix+a,prefix+b
            inventory[key]=(family,kind,loss)
            if not kind.endswith("_paralog"):
                seen.add(key)
    if seen!=truth_keys:
        raise ValueError(("History reconstruction mismatch",len(truth_keys-seen),len(seen-truth_keys)))
    return inventory,truth_keys


def provenance(directory):
    data={}
    with (directory/"out"/PHY/"orthohmm_recovery.tsv").open() as stream:
        for r in csv.DictReader(stream,delimiter="\t"):
            for gene in r["genes"].split(","):
                if gene in data:
                    raise ValueError("Multiple source families for one gene")
                data[gene]=r["recovery_family"],r["source_family"],r["evidence"]
    return data


def origin(kind,mode,a,b,source):
    if kind in ("retained","missed_both"):
        return "unchanged"
    if mode=="seq":
        return "core_split" if kind=="removed" else "membership_recovery"
    if kind=="removed":
        return "root_choice"
    if a in source and b in source:
        x,u,event=source[a]
        y,v,label=source[b]
        if x==y and u!=v:
            if event!=label:
                raise ValueError("Multiple relationship types")
            return label
    return "root_choice"


def sample(stage,reference,candidate,build):
    folder=REC/f"simulation/{stage}"
    differences={(r["condition"],int(r["seed"]),r["mode"]):r for r in rows(HERE/(candidate+"_paired.tsv"))}
    for row in read(folder/"verified.json")["datasets"]:
        ready=case_inputs(row,stage)
        name,truth,_,owners,_=ready
        if not any(differences[row["condition"],row["seed"],mode]["d_f1"]!="NA" for mode in ("phy","seq")):
            continue
        histories,orthologs=history(folder/"native"/row["parent"],truth)
        fids={g:f for f,genes in truth["families"].items() for g in genes}
        roots=[]
        for label in (reference,candidate):
            directory,=(REC/"results").glob(f"{label}p[0-9]*-{stage}/{name}")
            roots.append(directory)
        for mode in ("seq","phy"):
            diff=differences.pop((row["condition"],row["seed"],mode))
            if diff["d_f1"]=="NA":
                continue
            old,current=[audit(p.parent,ready,mode,package)[1] for p,package in zip(roots,(BUILD,REC/build))]
            if old is None or current is None:
                raise ValueError("Expected a matched result")
            if any(digest(roots[0]/mode/"out"/WORKING/f)!=digest(roots[1]/mode/"out"/WORKING/f)
                   for f in ["orthohmm_edges.txt",*["high_sensitivity_checkpoint/hit_"+tag+".npy"
                   for tag in ("queries","targets","scores")]]):
                raise ValueError("Initial graph or HMM scores changed")
            source=provenance(roots[1]/mode) if mode=="phy" else {}
            counts=read(roots[1]/mode/"metrics.json")["counts"]
            if mode=="seq" and old-current and not counts["recovery_core_splits"]:
                raise ValueError("Seq lost a pair without separating recurrent cores")
            changes=Counter()
            detailed=Counter()
            for kind,pairs in (("retained",current&old),("missed_both",orthologs-old-current),
                               ("added",current-old),("removed",old-current)):
                for key in pairs:
                    a,b=key
                    correct=key in orthologs
                    if fids[a]!=fids[b]:
                        cls=("multiple","unrelated_families","NA")
                    else:
                        cls=histories[key]
                    if correct!=(cls[1]!="unrelated_families" and not cls[1].endswith("_paralog")):
                        raise ValueError("Inconsistent truth")
                    channel=origin(kind,mode,a,b,source)
                    cls=(cls[0] if kind in ("added","removed") else "pooled",*cls[1:])
                    detailed[(*cls,channel,kind,int(correct))]+=1
                    changes[kind+("_tp" if correct else "_fp")]+=1
            for key in ("added_tp","added_fp","removed_tp","removed_fp"):
                if int(diff[key])!=changes[key]:
                    raise ValueError("Pair attribution differs from independent audit")
            for (family,event,loss,channel,kind,correct),n in detailed.items():
                yield dict(stage=stage,condition=row["condition"],seed=row["seed"],mode=mode,
                           family=family,history=event,family_with_loss=loss,channel=channel,
                           category=kind,ortholog=correct,relationships=n)
    if differences:
        raise ValueError("Skipped cases")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("dataset",choices=PANELS)
    p.add_argument("run")
    args=p.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    clock={}
    with timed(clock,"attribute"):
        data=list(sample(args.dataset,*PANELS[args.dataset]))
    table(dest/"history.tsv",data)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],code=digest(__file__),dataset=args.dataset,
          clock=clock,files={"history.tsv":digest(dest/"history.tsv")}))
