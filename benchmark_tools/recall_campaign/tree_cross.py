"""R515/R517. Conditional reconciliation with one of two fixed species guides.

Research diagnostic only. Read the complete raw OF3 tree archive, not its
annotated outcome. No search, annotation, genome order or orthology labels
are involved in these calls.
"""
from collections import defaultdict
import gc
import os
import sys
import time
from unittest.mock import patch

import numpy as np
import tree_inventory as source
from orthohmm import phylogeny_pipeline as phy
from orthohmm.phylogeny import PhylogenyConfig
from common import HERE,REC,digest,read,timed,write,task_cpus,usage
from panel import rows
from report import table

CONFIG=PhylogenyConfig(mode="reconcile",root_duplication_rule="species_overlap",
                   pair_orthology_rule="positive_paralogy",species_tree_rooting="min_variance")


def evidence(ds):
    item,=(r for r in rows(HERE/"R514_jobs.tsv") if r["dataset"]==ds)
    prior=REC/f"results/R514-{ds}"
    check=read(prior/"verified.json")
    if (check["code"]!=digest(source.__file__) or item["sha256"]!=digest(prior/"verified.json")
        or any(digest(prior/k)!=v for k,v in check["files"].items())):
        raise ValueError("Archive changed")
    folder,names,sp,labels,token,_,_,of,oh,stamp=source.original(ds)
    if check["source"]!=stamp:
        raise ValueError("Inventory differs")
    meta=dict(np.load(prior/"source.npz"))
    trees={int(r["source"]):r for r in rows(prior/"trees.tsv")}
    incoming={idx:k for k,idx in token.items()}
    return folder,names,sp,labels,incoming,of,oh,meta,trees,item["sha256"]


def rooted(raw,token,owners,guide,conditional):
    genes=tuple(sorted(owners))
    # External files use OF3's integer identifiers. Change only the name
    # lookup so original branch lengths, order, tips and labels are untouched.
    if len(token)!=len(owners) or set(token.values())!=set(owners):
        raise ValueError("Different identifier table")
    with patch.object(phy,"_gene_tokens",lambda _:token):
        _,out=phy._choose_reconciliation(raw,"input",genes,guide,owners,CONFIG,False,False,
                                         () if conditional else None)
    return out


def reduce_calls(result,idx,n):
    who={}
    for group in result.root_groups:
        first=min(idx[v] for v in group)
        who.update((idx[g],first) for g in group)
    if len(who)!=len(result.genes):
        raise ValueError("Missing root")
    keys=np.fromiter((min(idx[x],idx[y])*n+max(idx[x],idx[y])
                      for x,y in result.ortholog_pairs),np.int64,count=len(result.ortholog_pairs))
    keys.sort()
    if np.any(np.diff(keys)<=0):
        raise ValueError("Repeated pair")
    return who,keys,result.root_choice


def family(raw,token,owners,guide,idx,n):
    if phy.family_requires_reconciliation(tuple(owners),owners):
        if not raw:
            raise ValueError("No tree available")
        a,k,_=reduce_calls(rooted(raw,token,owners,guide,False),idx,n)
        b,h,choice=reduce_calls(rooted(raw,token,owners,guide,True),idx,n)
        if a!=b or choice!="midpoint" and not np.array_equal(k,h):
            raise ValueError("Unstable guarded root")
        return a,k,h,choice
    if len(set(owners.values()))==1:
        label=min(idx[g] for g in owners)
        empty=np.empty(0,np.int64)
        return {idx[g]:label for g in owners},empty,empty,"single_taxon"
    a,k,_=reduce_calls(phy._bypass_family("input",tuple(owners),owners),idx,n)
    return a,k,k,"single_copy"


def raw_tree(folder,row):
    p=folder/"Trees_ids"/f'OG{int(row["tree"]):07d}.txt'
    if digest(p)!=row["sha"]:
        raise ValueError("Changed gene tree")
    return p.read_text()


def run(ds,dest,guide_name):
    source.validate()
    if task_cpus()!=1:
        raise ValueError("One worker required")
    clock={}
    dest.mkdir()
    with timed(clock,"read"):
        folder,names,sp,labels,incoming,of,oh,data,trees,prior=evidence(ds)
        guide={"of":of,"oh":oh}[guide_name]
        idx={g:i for i,g in enumerate(names)}
        size,rich,groups=data["size"],data["richness"],data["family"]
        needs,missing=source.classify(size,rich,data["numbers"])
        if missing.any():
            raise ValueError("Incomplete inventory")
        order=np.argsort(groups,kind="stable")
        start=np.r_[0,size.cumsum()]
        labels_out=np.full(len(order),-1,np.int32)
        n=len(names)
    tagged=[]
    a,b=[],[]
    results=defaultdict(lambda:defaultdict(int))
    with timed(clock,"reconciliation"):
        for i in range(len(size)):
            members=order[start[i]:start[i+1]]
            if not needs[i] and rich[i]==1:
                labels_out[members]=members[0]
                results["single_taxon"]["families"]+=1
                results["single_taxon"]["n"]+=len(members)
                continue
            begin=time.process_time()
            m={names[j]:labels[sp[j]] for j in members}
            token={incoming[j]:names[j] for j in members}
            raw=raw_tree(folder,trees[i]) if needs[i] else None
            group,keys,votes,choice=family(raw,token,m,guide,idx,n)
            if group.keys()!=set(members):
                raise ValueError("Wrong family")
            for item,label in group.items():
                labels_out[item]=label
            a.append(keys)
            b.append(votes)
            level=results[choice]
            level["families"]+=1
            level["n"]+=len(members)
            level["reference"]+=len(keys)
            level["guarded"]+=len(votes)
            level["changed"]+=int(not np.array_equal(keys,votes))
            if needs[i]:
                tagged.append(dict(source=i,choice=choice,n=len(members),richness=int(rich[i]),
                        roots=len(set(group.values())),reference=len(keys),guarded=len(votes),
                        equal=np.array_equal(keys,votes),cpu_s=time.process_time()-begin))
                if len(tagged)%1000==0 or len(members)>1000:
                    gc.collect()
                    print(i,len(tagged),len(members),choice,usage(),flush=True)
    with timed(clock,"store"):
        if np.any(labels_out<0) or len(tagged)!=int(needs.sum()):
            raise ValueError("Incomplete run")
        out={"groups":labels_out}
        for name,parts in (("reference",a),("guarded",b)):
            keys=np.concatenate(parts)
            keys.sort()
            x,y=np.divmod(keys,n)
            if np.any(np.diff(keys)<=0) or np.any(x>=y) or np.any(sp[x]==sp[y]) or np.any(groups[x]!=groups[y]):
                raise ValueError("Invalid tree output")
            out[name]=keys
        np.savez_compressed(dest/"predictions.npz",**out)
        table(dest/"trees.tsv",tagged)
        table(dest/"roots.tsv",[dict(guide=guide_name,choice=k,**results[k]) for k in sorted(results)])
    write(dest/"verified.json",dict(dataset=ds,guide=guide_name,job=os.environ["SLURM_JOB_ID"],clock=clock,
           source=prior,code=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2],sys.argv[3])
