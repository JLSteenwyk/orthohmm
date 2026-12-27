"""R886: benchmark the distinction between the reported groups and root HOGs."""
import csv
from itertools import islice
import os
from pathlib import Path
import shutil
import sys

import numpy as np

from benchmark_tools.audit_orthofinder_group_stages import (
    load_sequence_ids, padded_hogs, species_ids, orthofinder_identifier
)
from common import HERE, REC, digest, frozen, task_cpus, write
import direct_groups as g
import direct_qfo as q
import group_feasibility
import matched_sources as s
import product_paths as p
from raw_rerun import tasks
from raw_score import Study, STUDIES, sufficient, summary
from raw_sources import roots
from report import table
import standalone_check as cli
from validation_register import records


def root_blocks(path):
    with path.open() as stream:
        reader = csv.reader(stream,delimiter="\t",quoting=csv.QUOTE_NONE)
        if next(reader)!=["root_hog","source_family","genes"]:
            raise ValueError("Different root HOG schema")
        for i,(name,parent,genes) in enumerate(reader):
            if name!=f"RootHOG{i:07d}" or not parent:
                raise ValueError("Missing source or inconsistent root HOG")
            yield genes.split(",")


def partition(groups,owners):
    members = {}
    for block in g.group_inventory(groups,owners,complete=True):
        members.update(dict.fromkeys(block,min(block)))
    return members


def official(data):
    if digest(s.OF)!=s.PINS[s.OF]:
        raise ValueError("Changed OF provenance")
    row = s.read(s.OF)["rows"][next(k for k,v in s.DATA.items() if v==data.study)]
    seq,species,hogs,_,groups = map(s.checked,row["checked"])
    mapping = load_sequence_ids(seq)
    if len(mapping)!=len(data.owners) or set(mapping.values())!=data.owners.keys():
        raise ValueError("OF input")
    restore = {orthofinder_identifier(x):x for x in data.owners}
    if len(restore)!=len(data.owners) or sum(k!=v for k,v in restore.items())!=row["identifiers_restored"]:
        raise ValueError("OF accessions")
    initial = ([restore[x] for x in block] for block in g.read_groups(groups,"of_native"))
    first = partition(initial,data.owners)
    later,blocks,padded = padded_hogs(hogs,mapping,species_ids(species))
    second = partition(later,data.owners)
    if (len(set(first.values()))!=row["official_groups"] or blocks!=row["latest_root_hog_rows"]
            or padded!=row["latest_root_hog_singleton_padding"] or
            len(set(second.values()))!=row["latest_root_hog_padded_groups"]):
        raise ValueError("OF partition")
    return first,second,dict(membership=digest(groups),root=digest(hogs),padding=padded)


def own(data,arm,path):
    _,row = cli.reference(data.study,"phy",arm)
    groups = path/cli.GROUPS
    hogs = path/cli.PHY/"orthohmm_root_hogs.tsv"
    if digest(groups)!=row["membership"] or any("," in x for x in data.owners):
        raise ValueError("Different groups or ambiguous delimiter")
    a = partition(g.read_groups(groups,"named"),data.owners)
    b = partition(root_blocks(hogs),data.owners)
    if len(set(a.values()))!=int(row["groups"]) or a!=b:
        raise ValueError("Distinct OrthoHMM2 root partition")
    return a,b,dict(membership=digest(groups),root=digest(hogs),padding=0)


def changed(a,b):
    if a.keys()!=b.keys() or not a:
        raise ValueError("Missing membership")
    parts = {}
    for gene,part in b.items():
        if parts.setdefault(part,a[gene])!=a[gene]:
            raise ValueError("Root membership crosses official groups")
    split = {a[g] for g in a if a[g]!=b[g]}
    return dict(official_groups=len(set(a.values())),root_groups=len(parts),split=len(split),
                affected=sum(parent in split for parent in a.values()))


def readback(data,members):
    if data.qfo:
        gene = data.qfo.genes
        return group_feasibility.score(data.qfo,{gene[k]:gene[v] for k,v in members.items()})
    bins = group_feasibility.members(members)
    refs = g.raw_refs(data.study,data.folder,data.manifest)
    result,_ = g.evaluate(data.study,list(refs),map(set,bins.values()))
    return {STUDIES[data.study]:result}


def anchors(data,arm,official_members):
    results = {}
    for endpoint,values in readback(data,official_members).items():
        tool = "OrthoFinder-Phy" if arm=="external" else "OrthoHMM2-Phy"
        if data.qfo:
            ref, = records("R883_scores",arm=arm,endpoint=endpoint,product="groups")
        else:
            ref, = records("R827_scores",arm=arm,endpoint=endpoint,configuration=tool)
        if ref["counts_sha"]!=sufficient(values) or any(
                str(v)!=ref[k] for k,v in summary(endpoint,values).items()):
            raise ValueError("Original endpoint disagrees")
        results[endpoint] = values
    return results


def over_root(panel,groups):
    key = "orthofinder_3_1_5_full"
    source = next(f for k,_,f,*_ in s.inventory("qfo") if k==key)
    ref, = records("R882_inventory",arm="external")
    file = s.checked(source)
    if source["sha256"]!=ref["pairs"]:
        raise ValueError("Different native product")
    with file.open() as f:
        keys = np.fromiter(q.native(f,False,panel.accessions,panel.sp),np.int64)
    inside = q.restrict(keys,panel.selected)
    ids = {panel.genes[g]:panel.genes[v] for g,v in groups.items()}
    outside,x,y,same = p.native_overlap(keys,ids,ids)
    if x or y or outside+same!=len(keys):
        raise ValueError("Pair scope")
    across = {k for k in inside if ids[k[0]]!=ids[k[1]]}
    summary_ = dict(native=len(keys),outside=outside,selected_outside=len(across))
    summary_["VGNC_tp"] = len(across & panel.vg.keys())
    summary_["VGNC_fp"] = sum(1 for _ in q.eligible_errors(across,panel.labels,panel.sp))
    for name,cases in panel.sets.items():
        counts = q.tree_counts(cases,lambda x,y:(x,y) in across)
        for k,col in enumerate(("tp","fp")):
            summary_[name+"_"+col] = sum(c[k] for c in counts)
    return summary_


def run(label):
    _,ds = label.split("-")
    if task_cpus()!=1 or shutil.disk_usage(REC).free<220*2**30:
        raise ValueError("Resources")
    folder = REC/"results"/label
    folder.mkdir()
    model = Study(ds,frozen(ds,"seq")/"input",roots()[ds])
    where = {arm:Path(v) for method,arm,v in islice(tasks(ds),4) if method=="OrthoHMM2-Phy"}
    inventory,units = [],[]
    for arm in ("control","recovery","external"):
        a,b,row = official(model) if arm=="external" else own(model,arm,where[arm])
        comparison = changed(a,b)
        if arm=="external":
            prior = s.read(s.OF)["rows"][next(k for k,v in s.DATA.items() if v==ds)]
            if comparison["affected"]!=prior["genes_in_changed_groups"]:
                raise ValueError("Wrong affected subset")
        else:
            if comparison["affected"]:
                raise ValueError("Unexpected root difference")
        item = dict(arm=arm,proteins=len(a),**comparison,**row)
        if ds=="qfo" and arm=="external":
            item.update(over_root(model.qfo,b))
        inventory.append(item)
        for product,stats in (("reported",anchors(model,arm,a)),("root",readback(model,b))):
            for endpoint,sample in stats.items():
                for i,(tp,fp,fn,wt) in enumerate(sample):
                    units.append(dict(arm=arm,product=product,endpoint=endpoint,unit=i,
                                      tp=tp,fp=fp,fn=fn,weight=wt))
        print(item,flush=True)
        del a,b
    table(folder/"inventory.tsv",inventory)
    table(folder/"units.tsv",units)
    write(folder/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=ds,script=digest(__file__),
          inputs=model.input_sha,refs=cli.stamp(model.manifest),group_manifest=digest(s.OF),
          files={k:digest(folder/k) for k in ("inventory.tsv","units.tsv")}))


if __name__=="__main__":
    run(sys.argv[1])
